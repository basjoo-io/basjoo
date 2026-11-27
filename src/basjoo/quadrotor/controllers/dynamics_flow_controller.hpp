/**
 * @file quadrotor/controllers/dynamics_flow_controller.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tracking controller of DynamicsModel minimizing a preview cost by Gauss-Newton.
 * @version 0.1
 * @date 2026-11-13
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <format>
#include <initializer_list>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/quadrotor/models/dynamics_model.hpp"

namespace basjoo::quadrotor {

/**
 * @brief Tracking controller of DynamicsModel that picks the four controls minimizing a tracking
 * cost over a preview horizon.
 *
 * control() returns the torques and the thrust that, held over the horizon tau, lower towards its
 * minimum within the bounds of the model the tracking cost
 *
 *     J = (w0 |Rr|^2 / L0^2 + w1 T0^2 |Rv|^2 / L0^2 + w2 |Rq|^2 + w3 T0^2 |Rw|^2) / 2,
 *
 * which compares a one step prediction of the plant over the horizon, the body drag of the model
 * included, against the target state. Lengths are measured in L0 = sqrt(J_xx / m), speeds in
 * L0 / T0 and angular velocities in 1 / T0, where T0 = sqrt(L0 / g), so every term is
 * dimensionless: L0 and T0 are the length and the time the mass, the roll inertia and gravity make
 * up, and L0 = g T0^2. Neither unit moves with the horizon. The prediction is the Taylor expansion
 * of the flow of DynamicsModel under the four controls held over the horizon, each residual taken
 * to the order at which every control that reaches it has appeared: the position to tau^4 and the
 * body velocity to tau^3, where the torques first tilt the thrust, the attitude to tau^2 and the
 * angular velocity to tau. The expansion is exact through those orders, the terms in which the
 * thrust multiplies a torque included, which leaves every residual affine in the thrust for given
 * torques and in the torques for a given thrust:
 *
 *     alpha = J^-1 (torque + N v - omega x J omega),
 *     alpha' = J^-1 (N v' - alpha x J omega - omega x J alpha),
 *     lift = thrust / m,   b = R^T e_z,   f = lift e_z - K v,
 *     A = R f - g e_z,   A' = R (omega x f - K v'),
 *     A'' = R (omega x (omega x f) + alpha x f - 2 omega x K v' - K v''),
 *     v' = -omega x v + lift e_z - g b - K v,
 *     v'' = -alpha x v - omega x v' + g omega x b - K v',
 *     v''' = -alpha' x v - 2 alpha x v' - omega x v'' + g alpha x b - g omega x (omega x b)
 *            - K v'',
 *     q' = q (omega, 0) / 2,   q'' = q (alpha, 0) / 2 - |omega|^2 q / 4,
 *     Rr = r - r_ref + tau R v + tau^2/2 A + tau^3/6 A' + tau^4/24 A'',
 *     Rv = v - v_ref + tau v' + tau^2/2 v'' + tau^3/6 v''',
 *     Rq = 2 (q + tau q' + tau^2/2 q'' - s q_ref),   Rw = omega - omega_ref + tau alpha.
 *
 * r is the position in the world frame, v the velocity in the body frame, q the attitude, a unit
 * quaternion, omega the angular velocity in the body frame, J the inertia tensor, K = D / m the
 * body drag of the model per unit mass, N = -h [e_z]x D the moment the drag exerts per unit body
 * velocity, acting at the height h of the rotor hubs, so that N v = h e_z x (-D v), and f the force
 * per unit mass that the thrust and the drag exert, in the body frame. The velocities are compared
 * field by field, in the body frames of the prediction and of the target. s, the sign of
 * q . q_ref, picks out of q_ref and -q_ref, one rotation either way, the one nearer the attitude,
 * so that Rq is the difference of two neighbouring quaternions, about the angle between them in
 * radians while that is small. The attitude of the target is taken as it comes, as an interpolated
 * one is off unit norm. Without drag, under a fixed attitude and a constant thrust the prediction
 * is exact outright; drag turns the velocity into an exponential decay, which the expansion follows
 * through its orders only.
 *
 * The residuals are therefore bilinear in the controls, R = c + B torque + b thrust +
 * thrust M torque, and exactly quadratic along any step d from the controls u,
 * R(u + alpha d) = R0 + alpha R1 + alpha^2 R2, which makes J a quartic in alpha. control() takes
 * kGaussNewtonIterations Gauss-Newton iterations from the initial control clamped into the bounds.
 * Every iteration minimizes over the box of the bounds the quadratic model of J that the Jacobian
 * of the residuals at u makes, by the primal active-set method on the Cholesky factor of its 4 x 4
 * Gauss-Newton Hessian. That Hessian is positive definite for a positive w3 and a positive w0 + w1
 * as long as the thrust reaches the position or the velocity, which only angular velocities of
 * about 3 / tau undo. The iteration then moves along the step d to that minimizer as far, alpha
 * within [0, 1], as J falls most, at the minimum of the quartic, found exactly. Large residuals
 * make a full Gauss-Newton step overshoot, which would raise J and leave successive calls swinging
 * between two controls; with the line search J never rises.
 *
 * In a closed loop the initial control is to be the result of the call before, which makes every
 * call one real-time iteration (Diehl, Bock and Schloeder, 2005): the iterations carry on from call
 * to call as the plant and the target move, and follow the minimizer as long as it moves little
 * between the calls. Repeated calls on one state and target, each starting from the result of the
 * one before, converge to the minimizer, and a call that starts at it stays there. The default
 * initial control, zero, is a poor start, as it puts the thrust on its lower bound: the first call
 * is better started from the hover thrust m g without torques.
 *
 * control() always returns controls within the bounds, which may be infinite on either side, and
 * cost() clamps the controls it is handed into them before it weighs the prediction they make.
 *
 * The target is the state the reference reaches at the time the prediction looks ahead to, t + tau
 * for a call at t. Waypoints sparser than the calls are to be interpolated at that time: the
 * nearest waypoint lies up to half their spacing off it, which shifts the target along track.
 */
template <std::floating_point T>
class DynamicsFlowController final {
  public:
    using value_type = T;
    using model_type = ::basjoo::quadrotor::DynamicsModel<value_type>;
    using state_type = model_type::state_type;
    using control_type = model_type::control_type;

    /**
     * @brief Gauss-Newton iterations every call of control() takes, each with an exact line
     * search.
     */
    static constexpr std::size_t kGaussNewtonIterations{1};

    DynamicsFlowController() noexcept = default;
    DynamicsFlowController(const DynamicsFlowController& other) noexcept = delete;
    auto operator=(const DynamicsFlowController& other) noexcept
        -> DynamicsFlowController& = delete;
    DynamicsFlowController(DynamicsFlowController&& other) noexcept = default;
    auto operator=(DynamicsFlowController&& other) noexcept -> DynamicsFlowController& = default;
    ~DynamicsFlowController() noexcept = default;

    /**
     * @brief Builds a controller from the plant model and the four cost weights.
     *
     * The model carries the mass, the height of the rotor hubs, the inertia, the body drag, the
     * hard bounds on the four controls and gravity, and model() hands it back. The weights weigh in
     * turn the position, body velocity, attitude and angular velocity residuals of the prediction
     * against the target. Every term is made dimensionless by the length L0 = sqrt(J_xx / m) and
     * the time T0 = sqrt(L0 / g) of the model before it is weighed, so the four weights are pure
     * numbers and directly comparable with each other, which is why gravity has to be positive. One
     * weight covers the three components of a vector together, which leaves the cost independent
     * of how the world frame is turned about its vertical. The weights have to be finite and
     * non-negative, that of the angular velocity positive and those of the position and the
     * velocity not both zero, which keeps the Gauss-Newton Hessian of J positive definite.
     */
    explicit DynamicsFlowController(
        model_type model, std::span<const value_type, 4> weights
    ) noexcept(!BASJOO_CHECK_PARAMS)
        : m_model{std::move(model)} {
        std::ranges::copy_n(weights.begin(), 4, m_weights.begin());
#if BASJOO_CHECK_PARAMS == 1
        const auto& [w0, w1, w2, w3]{m_weights};
        if (!(std::isfinite(w0) && w0 >= 0.0 && std::isfinite(w1) && w1 >= 0.0 &&
              std::isfinite(w2) && w2 >= 0.0 && std::isfinite(w3) && w3 >= 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::quadrotor::DynamicsFlowController "
                    "requires finite, non-negative weights: weights = [{0:f}, {1:f}, {2:f}, "
                    "{3:f}].",
                    w0, w1, w2, w3
                )
            );
        }
        if (!(w3 > 0.0 && w0 + w1 > 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::quadrotor::DynamicsFlowController "
                    "requires a positive weight on the angular velocity residual and weights on "
                    "the position and velocity residuals that are not both zero, which keep the "
                    "Gauss-Newton Hessian of the cost positive definite: weights = [{0:f}, {1:f}, "
                    "{2:f}, {3:f}].",
                    w0, w1, w2, w3
                )
            );
        }
        if (!(m_model.gravity() > 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::quadrotor::DynamicsFlowController "
                    "requires a model with a positive gravity, which the unit time of its cost "
                    "T0 = sqrt(L0 / g) is taken from: gravity = {0:f}.",
                    m_model.gravity()
                )
            );
        }
#endif
    }

    [[using gnu: pure, always_inline]]
    constexpr auto model() const noexcept -> const model_type& {
        return m_model;
    }

    [[using gnu: pure, always_inline]]
    auto weights() const noexcept -> std::span<const value_type> {
        return {m_weights.cbegin(), m_weights.cend()};
    }

    /**
     * @brief Controls that lower the cost J against the target over the horizon tau towards its
     * minimum within the bounds of the model, by kGaussNewtonIterations Gauss-Newton iterations
     * from initial_control.
     *
     * initial_control is clamped into the bounds first, and J of the result never exceeds J there.
     * In a closed loop it is to be the result of the call before (see the class documentation).
     * tau has to be positive and the attitude of the state a unit quaternion, while the target is
     * taken as it comes.
     */
    [[using gnu: flatten, leaf]]
    auto control(
        const state_type& state, const state_type& target_state, value_type tau,
        const control_type& initial_control = control_type{}
    ) const noexcept(!BASJOO_CHECK_PARAMS) -> control_type {
#if BASJOO_CHECK_PARAMS == 1
        if (!(std::isfinite(tau) && tau > 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::control() requires a finite, "
                    "positive horizon: tau = {0:f}.",
                    tau
                )
            );
        }
        // |q|^2 within sqrt(epsilon) of one, about half the digits.
        const value_type attitude_sqr{
            state.qx() * state.qx() + state.qy() * state.qy() + state.qz() * state.qz() +
            state.qw() * state.qw()
        };
        if (!(std::abs(attitude_sqr - static_cast<value_type>(1.0)) <=
              std::sqrt(std::numeric_limits<value_type>::epsilon()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::control() requires the attitude "
                    "of state to be a unit quaternion: |q|^2 = {0:f}.",
                    attitude_sqr
                )
            );
        }
        if (!(std::isfinite(initial_control.torque_x()) &&
              std::isfinite(initial_control.torque_y()) &&
              std::isfinite(initial_control.torque_z()) && std::isfinite(initial_control.thrust())))
            [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::control() requires a finite "
                    "initial_control: torque_x = {0:f}, torque_y = {1:f}, torque_z = {2:f}, "
                    "thrust = {3:f}.",
                    initial_control.torque_x(), initial_control.torque_y(),
                    initial_control.torque_z(), initial_control.thrust()
                )
            );
        }
#endif
        const control_type& lower{m_model.control_lower_bound()};
        const control_type& upper{m_model.control_upper_bound()};
        control_type controls{
            std::clamp(initial_control.torque_x(), lower.torque_x(), upper.torque_x()),
            std::clamp(initial_control.torque_y(), lower.torque_y(), upper.torque_y()),
            std::clamp(initial_control.torque_z(), lower.torque_z(), upper.torque_z()),
            std::clamp(initial_control.thrust(), lower.thrust(), upper.thrust())
        };
        for (std::size_t iteration{0}; iteration < kGaussNewtonIterations; ++iteration) {
            const Expansion expansion{expand(state, target_state, tau, controls)};
            const Residuals& r0{expansion.value};
            const Residuals& by_x{expansion.by_torque_x};
            const Residuals& by_y{expansion.by_torque_y};
            const Residuals& by_z{expansion.by_torque_z};
            const Residuals& by_t{expansion.by_thrust};
            const value_type h_xy{weigh(by_x, by_y)};
            const value_type h_xz{weigh(by_x, by_z)};
            const value_type h_xt{weigh(by_x, by_t)};
            const value_type h_yz{weigh(by_y, by_z)};
            const value_type h_yt{weigh(by_y, by_t)};
            const value_type h_zt{weigh(by_z, by_t)};
            const matrix_type hessian{weigh(by_x, by_x), h_xy, h_xz, h_xt, h_xy,
                                      weigh(by_y, by_y), h_yz, h_yt, h_xz, h_yz,
                                      weigh(by_z, by_z), h_zt, h_xt, h_yt, h_zt,
                                      weigh(by_t, by_t)};
            const vector_type gradient{
                weigh(r0, by_x), weigh(r0, by_y), weigh(r0, by_z), weigh(r0, by_t)
            };
            // The Gauss-Newton step d within the bounds and the residuals along it: R1 = A d, and
            // R2 = R(u + d) - R0 - R1 from the residuals at the end of the step.
            const control_type full{boxQp(hessian, gradient, controls, lower, upper)};
            const value_type dx{full.torque_x() - controls.torque_x()};
            const value_type dy{full.torque_y() - controls.torque_y()};
            const value_type dz{full.torque_z() - controls.torque_z()};
            const value_type dt{full.thrust() - controls.thrust()};
            const Residuals r1{
                .x = dx * by_x.x + dy * by_y.x + dz * by_z.x + dt * by_t.x,
                .y = dx * by_x.y + dy * by_y.y + dz * by_z.y + dt * by_t.y,
                .z = dx * by_x.z + dy * by_y.z + dz * by_z.z + dt * by_t.z,
                .u = dx * by_x.u + dy * by_y.u + dz * by_z.u + dt * by_t.u,
                .v = dx * by_x.v + dy * by_y.v + dz * by_z.v + dt * by_t.v,
                .w = dx * by_x.w + dy * by_y.w + dz * by_z.w + dt * by_t.w,
                .qx = dx * by_x.qx + dy * by_y.qx + dz * by_z.qx + dt * by_t.qx,
                .qy = dx * by_x.qy + dy * by_y.qy + dz * by_z.qy + dt * by_t.qy,
                .qz = dx * by_x.qz + dy * by_y.qz + dz * by_z.qz + dt * by_t.qz,
                .qw = dx * by_x.qw + dy * by_y.qw + dz * by_z.qw + dt * by_t.qw,
                .omega_x =
                    dx * by_x.omega_x + dy * by_y.omega_x + dz * by_z.omega_x + dt * by_t.omega_x,
                .omega_y =
                    dx * by_x.omega_y + dy * by_y.omega_y + dz * by_z.omega_y + dt * by_t.omega_y,
                .omega_z =
                    dx * by_x.omega_z + dy * by_y.omega_z + dz * by_z.omega_z + dt * by_t.omega_z
            };
            const Expansion at_full{expand(state, target_state, tau, full)};
            const Residuals& rf{at_full.value};
            const Residuals r2{
                .x = rf.x - r0.x - r1.x,
                .y = rf.y - r0.y - r1.y,
                .z = rf.z - r0.z - r1.z,
                .u = rf.u - r0.u - r1.u,
                .v = rf.v - r0.v - r1.v,
                .w = rf.w - r0.w - r1.w,
                .qx = rf.qx - r0.qx - r1.qx,
                .qy = rf.qy - r0.qy - r1.qy,
                .qz = rf.qz - r0.qz - r1.qz,
                .qw = rf.qw - r0.qw - r1.qw,
                .omega_x = rf.omega_x - r0.omega_x - r1.omega_x,
                .omega_y = rf.omega_y - r0.omega_y - r1.omega_y,
                .omega_z = rf.omega_z - r0.omega_z - r1.omega_z
            };
            const value_type alpha{stepLength(
                weigh(r0, r1), weigh(r1, r1) + kTwo * weigh(r0, r2), weigh(r1, r2), weigh(r2, r2)
            )};
            // The full step keeps the bounds boxQp() holds exact. A shorter one stays inside the
            // box, which is convex, but for rounding, and none at all leaves the controls as they
            // are.
            controls =
                alpha == kOne
                    ? full
                    : control_type{
                          std::clamp(
                              controls.torque_x() + alpha * dx, lower.torque_x(), upper.torque_x()
                          ),
                          std::clamp(
                              controls.torque_y() + alpha * dy, lower.torque_y(), upper.torque_y()
                          ),
                          std::clamp(
                              controls.torque_z() + alpha * dz, lower.torque_z(), upper.torque_z()
                          ),
                          std::clamp(controls.thrust() + alpha * dt, lower.thrust(), upper.thrust())
                      };
        }
        return controls;
    }

    /**
     * @brief Tracking cost J of the given controls against the target over the horizon tau.
     *
     * J compares the one step prediction over tau under the controls, clamped into the bounds of
     * the model, against the target state; the controls default to zero. The class documentation
     * lists its terms and the residuals they weigh. The arguments are held to what control()
     * requires.
     */
    [[using gnu: flatten, leaf]]
    auto cost(
        const state_type& state, const state_type& target_state, value_type tau,
        const control_type& control = control_type{}
    ) const noexcept(!BASJOO_CHECK_PARAMS) -> value_type {
#if BASJOO_CHECK_PARAMS == 1
        if (!(std::isfinite(tau) && tau > 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::cost() requires a finite, "
                    "positive horizon: tau = {0:f}.",
                    tau
                )
            );
        }
        // |q|^2 within sqrt(epsilon) of one, about half the digits.
        const value_type attitude_sqr{
            state.qx() * state.qx() + state.qy() * state.qy() + state.qz() * state.qz() +
            state.qw() * state.qw()
        };
        if (!(std::abs(attitude_sqr - static_cast<value_type>(1.0)) <=
              std::sqrt(std::numeric_limits<value_type>::epsilon()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::cost() requires the attitude of "
                    "state to be a unit quaternion: |q|^2 = {0:f}.",
                    attitude_sqr
                )
            );
        }
        if (!(std::isfinite(control.torque_x()) && std::isfinite(control.torque_y()) &&
              std::isfinite(control.torque_z()) && std::isfinite(control.thrust()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::quadrotor::DynamicsFlowController::cost() requires a finite control: "
                    "torque_x = {0:f}, torque_y = {1:f}, torque_z = {2:f}, thrust = {3:f}.",
                    control.torque_x(), control.torque_y(), control.torque_z(), control.thrust()
                )
            );
        }
#endif
        const Expansion expansion{expand(state, target_state, tau, control)};
        return kHalf * weigh(expansion.value, expansion.value);
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<2>;

    static constexpr std::size_t kNumControls{4};
    // The active-set method of boxQp() took three iterations at most on the tens of thousands of
    // problems it was tried on, which this cap leaves ample room above.
    static constexpr std::size_t kMaxActiveSetIterations{4 * kNumControls + 8};
    // Halvings of the bisection in stepLength(), which take an interval of length one down to
    // about the rounding of value_type.
    static constexpr std::size_t kBisections{std::same_as<value_type, float> ? 24 : 50};

    // The four controls torque_x, torque_y, torque_z and thrust as a vector, and a matrix over
    // them, stored row by row.
    using vector_type = std::array<value_type, kNumControls>;
    using matrix_type = std::array<value_type, kNumControls * kNumControls>;

    static constexpr value_type kHalf{static_cast<value_type>(0.5)};
    static constexpr value_type kQuarter{static_cast<value_type>(0.25)};
    static constexpr value_type kSixth{static_cast<value_type>(1.0 / 6.0)};
    static constexpr value_type kTwentyFourth{static_cast<value_type>(1.0 / 24.0)};
    static constexpr value_type kTwoThirds{static_cast<value_type>(2.0 / 3.0)};
    static constexpr value_type kOne{static_cast<value_type>(1.0)};
    static constexpr value_type kTwo{static_cast<value_type>(2.0)};
    static constexpr value_type kThree{static_cast<value_type>(3.0)};
    static constexpr value_type kSix{static_cast<value_type>(6.0)};

    /**
     * @brief One value per plant field: a residual of the prediction or a partial derivative of the
     * residuals.
     */
    struct Residuals final {
        value_type x{0.0};
        value_type y{0.0};
        value_type z{0.0};
        value_type u{0.0};
        value_type v{0.0};
        value_type w{0.0};
        value_type qx{0.0};
        value_type qy{0.0};
        value_type qz{0.0};
        value_type qw{0.0};
        value_type omega_x{0.0};
        value_type omega_y{0.0};
        value_type omega_z{0.0};
    };

    /**
     * @brief What expand() derives: the residuals at the horizon and their partial derivatives by
     * the four controls.
     */
    struct Expansion final {
        Residuals value{};
        Residuals by_torque_x{};
        Residuals by_torque_y{};
        Residuals by_torque_z{};
        Residuals by_thrust{};
    };

    /**
     * @brief Weighted inner product of two sets of residuals, lengths measured in L0 and times in
     * T0 of the model.
     *
     * weigh(R, R) is twice the cost J. Paired with a partial derivative of the residuals by a
     * control it is the matching partial derivative of J, and two such partial derivatives make up
     * the matching entry of the Gauss-Newton Hessian of J.
     */
    [[using gnu: pure, always_inline]]
    auto weigh(const Residuals& lhs, const Residuals& rhs) const noexcept -> value_type {
        const value_type m{m_model.mass()};
        const value_type jxx{m_model.inertia_xx()};
        const value_type g{m_model.gravity()};
        const value_type length{std::sqrt(jxx / m)};
        // 1 / L0^2 = m / J_xx, 1 / (L0 / T0)^2 = 1 / (g L0) and T0^2 = L0 / g.
        return m_weights[0] * m / jxx * (lhs.x * rhs.x + lhs.y * rhs.y + lhs.z * rhs.z) +
               m_weights[1] / (g * length) * (lhs.u * rhs.u + lhs.v * rhs.v + lhs.w * rhs.w) +
               m_weights[2] *
                   (lhs.qx * rhs.qx + lhs.qy * rhs.qy + lhs.qz * rhs.qz + lhs.qw * rhs.qw) +
               m_weights[3] * length / g *
                   (lhs.omega_x * rhs.omega_x + lhs.omega_y * rhs.omega_y +
                    lhs.omega_z * rhs.omega_z);
    }

    /**
     * @brief Residuals of the prediction over tau against the target and their partial derivatives
     * by the four controls, the controls clamped into the bounds.
     *
     * Every residual is a polynomial of degree four at most in tau whose coefficients are affine in
     * the thrust for given torques and in the torques for a given thrust, so its partial derivative
     * by a control follows from those of the coefficients, taken at the other controls. The
     * rotation and the plant flow are spelled out as DynamicsModel::tangent() spells them.
     */
    // NOLINTBEGIN(readability-function-size)
    [[using gnu: pure, always_inline]]
    auto expand(
        const state_type& state, const state_type& target_state, value_type tau,
        const control_type& control
    ) const noexcept -> Expansion {
        const value_type torque_x{std::clamp(
            control.torque_x(), m_model.control_lower_bound().torque_x(),
            m_model.control_upper_bound().torque_x()
        )};
        const value_type torque_y{std::clamp(
            control.torque_y(), m_model.control_lower_bound().torque_y(),
            m_model.control_upper_bound().torque_y()
        )};
        const value_type torque_z{std::clamp(
            control.torque_z(), m_model.control_lower_bound().torque_z(),
            m_model.control_upper_bound().torque_z()
        )};
        const value_type thrust{std::clamp(
            control.thrust(), m_model.control_lower_bound().thrust(),
            m_model.control_upper_bound().thrust()
        )};
        const value_type m{m_model.mass()};
        const value_type height{m_model.height()};
        const value_type jxx{m_model.inertia_xx()};
        const value_type jyy{m_model.inertia_yy()};
        const value_type jzz{m_model.inertia_zz()};
        // The body drag per unit mass, K = D / m, in 1 / s.
        const value_type drag_x{m_model.drag_xx() / m};
        const value_type drag_y{m_model.drag_yy() / m};
        const value_type drag_z{m_model.drag_zz() / m};
        // The moment of the drag per unit body velocity, N v = (moment_x v, moment_y u, 0), in
        // N s: the entries of N = -h [e_z]x D.
        const value_type moment_x{height * m_model.drag_yy()};
        const value_type moment_y{-height * m_model.drag_xx()};
        const value_type g{m_model.gravity()};
        const value_type qx{state.qx()};
        const value_type qy{state.qy()};
        const value_type qz{state.qz()};
        const value_type qw{state.qw()};
        const value_type r00{static_cast<value_type>(1.0) - kTwo * (qy * qy + qz * qz)};
        const value_type r01{kTwo * (qx * qy - qz * qw)};
        const value_type r02{kTwo * (qx * qz + qy * qw)};
        const value_type r10{kTwo * (qx * qy + qz * qw)};
        const value_type r11{static_cast<value_type>(1.0) - kTwo * (qx * qx + qz * qz)};
        const value_type r12{kTwo * (qy * qz - qx * qw)};
        const value_type r20{kTwo * (qx * qz - qy * qw)};
        const value_type r21{kTwo * (qy * qz + qx * qw)};
        const value_type r22{static_cast<value_type>(1.0) - kTwo * (qx * qx + qy * qy)};
        const value_type u{state.u()};
        const value_type v{state.v()};
        const value_type w{state.w()};
        const value_type omega_x{state.omega_x()};
        const value_type omega_y{state.omega_y()};
        const value_type omega_z{state.omega_z()};

        // The plant flow, as DynamicsModel::tangent() has it: the world velocity R v, the body
        // acceleration v', dq/dt = q', and the angular acceleration alpha. drag0 is K v, and the
        // moment of the drag N v enters alpha.
        const value_type vx{r00 * u + r01 * v + r02 * w};
        const value_type vy{r10 * u + r11 * v + r12 * w};
        const value_type vz{r20 * u + r21 * v + r22 * w};
        const value_type drag0_x{drag_x * u};
        const value_type drag0_y{drag_y * v};
        const value_type drag0_z{drag_z * w};
        const value_type v1_x{omega_z * v - omega_y * w - g * r20 - drag0_x};
        const value_type v1_y{omega_x * w - omega_z * u - g * r21 - drag0_y};
        const value_type v1_z{omega_y * u - omega_x * v + thrust / m - g * r22 - drag0_z};
        const value_type q1_x{
            static_cast<value_type>(0.5) * (qw * omega_x + qy * omega_z - qz * omega_y)
        };
        const value_type q1_y{
            static_cast<value_type>(0.5) * (qw * omega_y + qz * omega_x - qx * omega_z)
        };
        const value_type q1_z{
            static_cast<value_type>(0.5) * (qw * omega_z + qx * omega_y - qy * omega_x)
        };
        const value_type q1_w{
            static_cast<value_type>(-0.5) * (qx * omega_x + qy * omega_y + qz * omega_z)
        };
        const value_type alpha_x{(torque_x + (jyy - jzz) * omega_y * omega_z + moment_x * v) / jxx};
        const value_type alpha_y{(torque_y + (jzz - jxx) * omega_z * omega_x + moment_y * u) / jyy};
        const value_type alpha_z{(torque_z + (jxx - jyy) * omega_x * omega_y) / jzz};

        // alpha' under held torques: the derivative of the gyroscopic terms and of the moment of
        // the drag, N v'.
        const value_type alpha1_x{
            ((jyy - jzz) * (alpha_y * omega_z + omega_y * alpha_z) + moment_x * v1_y) / jxx
        };
        const value_type alpha1_y{
            ((jzz - jxx) * (alpha_z * omega_x + omega_z * alpha_x) + moment_y * v1_x) / jyy
        };
        const value_type alpha1_z{(jxx - jyy) * (alpha_x * omega_y + omega_x * alpha_y) / jzz};

        // The partial derivatives of the world acceleration A and of its derivatives by the thrust
        // are the world images of e_z, of omega x e_z - K e_z = (omega_y, -omega_x, -K_zz) and of
        // e2 = omega x (omega x e_z) + alpha x e_z - 2 omega x K e_z + K (omega x e_z) + K^2 e_z,
        // over m: c1 and c2 are the latter two.
        const value_type lift{thrust / m};
        const value_type e2_x{omega_x * omega_z + alpha_y + (drag_x - kTwo * drag_z) * omega_y};
        const value_type e2_y{omega_y * omega_z - alpha_x - (drag_y - kTwo * drag_z) * omega_x};
        const value_type e2_z{drag_z * drag_z - (omega_x * omega_x + omega_y * omega_y)};
        const value_type c1_x{r00 * omega_y - r01 * omega_x - drag_z * r02};
        const value_type c1_y{r10 * omega_y - r11 * omega_x - drag_z * r12};
        const value_type c1_z{r20 * omega_y - r21 * omega_x - drag_z * r22};
        const value_type c2_x{r00 * e2_x + r01 * e2_y + r02 * e2_z};
        const value_type c2_y{r10 * e2_x + r11 * e2_y + r12 * e2_z};
        const value_type c2_z{r20 * e2_x + r21 * e2_y + r22 * e2_z};

        // The body velocity: b = R^T e_z = (r20, r21, r22), and the cross products of v'' and v'''.
        // drag1 is K v' and drag2 is K v''.
        const value_type wb_x{omega_y * r22 - omega_z * r21};
        const value_type wb_y{omega_z * r20 - omega_x * r22};
        const value_type wb_z{omega_x * r21 - omega_y * r20};
        const value_type drag1_x{drag_x * v1_x};
        const value_type drag1_y{drag_y * v1_y};
        const value_type drag1_z{drag_z * v1_z};
        const value_type v2_x{
            -(alpha_y * w - alpha_z * v) - (omega_y * v1_z - omega_z * v1_y) + g * wb_x - drag1_x
        };
        const value_type v2_y{
            -(alpha_z * u - alpha_x * w) - (omega_z * v1_x - omega_x * v1_z) + g * wb_y - drag1_y
        };
        const value_type v2_z{
            -(alpha_x * v - alpha_y * u) - (omega_x * v1_y - omega_y * v1_x) + g * wb_z - drag1_z
        };
        const value_type drag2_x{drag_x * v2_x};
        const value_type drag2_y{drag_y * v2_y};
        const value_type drag2_z{drag_z * v2_z};
        const value_type v3_x{
            -(alpha1_y * w - alpha1_z * v) - kTwo * (alpha_y * v1_z - alpha_z * v1_y) -
            (omega_y * v2_z - omega_z * v2_y) + g * (alpha_y * r22 - alpha_z * r21) -
            g * (omega_y * wb_z - omega_z * wb_y) - drag2_x
        };
        const value_type v3_y{
            -(alpha1_z * u - alpha1_x * w) - kTwo * (alpha_z * v1_x - alpha_x * v1_z) -
            (omega_z * v2_x - omega_x * v2_z) + g * (alpha_z * r20 - alpha_x * r22) -
            g * (omega_z * wb_x - omega_x * wb_z) - drag2_y
        };
        const value_type v3_z{
            -(alpha1_x * v - alpha1_y * u) - kTwo * (alpha_x * v1_y - alpha_y * v1_x) -
            (omega_x * v2_y - omega_y * v2_x) + g * (alpha_x * r21 - alpha_y * r20) -
            g * (omega_x * wb_y - omega_y * wb_x) - drag2_z
        };

        // The world acceleration A = R f - g e_z and its derivatives A' = R f1 and A'' = R f2, from
        // the body force per unit mass f = lift e_z - K v, its derivative f' = -K v' and
        // f1 = omega x f + f', f2 = omega x f1 + alpha x f + omega x f' - K v''.
        const value_type f_x{-drag0_x};
        const value_type f_y{-drag0_y};
        const value_type f_z{lift - drag0_z};
        const value_type f1_x{omega_y * f_z - omega_z * f_y - drag1_x};
        const value_type f1_y{omega_z * f_x - omega_x * f_z - drag1_y};
        const value_type f1_z{omega_x * f_y - omega_y * f_x - drag1_z};
        const value_type f2_x{
            omega_y * f1_z - omega_z * f1_y + alpha_y * f_z - alpha_z * f_y -
            (omega_y * drag1_z - omega_z * drag1_y) - drag2_x
        };
        const value_type f2_y{
            omega_z * f1_x - omega_x * f1_z + alpha_z * f_x - alpha_x * f_z -
            (omega_z * drag1_x - omega_x * drag1_z) - drag2_y
        };
        const value_type f2_z{
            omega_x * f1_y - omega_y * f1_x + alpha_x * f_y - alpha_y * f_x -
            (omega_x * drag1_y - omega_y * drag1_x) - drag2_z
        };
        const value_type a0_x{r00 * f_x + r01 * f_y + r02 * f_z};
        const value_type a0_y{r10 * f_x + r11 * f_y + r12 * f_z};
        const value_type a0_z{r20 * f_x + r21 * f_y + r22 * f_z - g};
        const value_type a1_x{r00 * f1_x + r01 * f1_y + r02 * f1_z};
        const value_type a1_y{r10 * f1_x + r11 * f1_y + r12 * f1_z};
        const value_type a1_z{r20 * f1_x + r21 * f1_y + r22 * f1_z};
        const value_type a2_x{r00 * f2_x + r01 * f2_y + r02 * f2_z};
        const value_type a2_y{r10 * f2_x + r11 * f2_y + r12 * f2_z};
        const value_type a2_z{r20 * f2_x + r21 * f2_y + r22 * f2_z};

        // The attitude: q'' = q (alpha, 0) / 2 - |omega|^2 q / 4, and the sign of the target.
        const value_type omega_sqr{omega_x * omega_x + omega_y * omega_y + omega_z * omega_z};
        const value_type q2_x{
            kHalf * (qw * alpha_x + qy * alpha_z - qz * alpha_y) - kQuarter * omega_sqr * qx
        };
        const value_type q2_y{
            kHalf * (qw * alpha_y + qz * alpha_x - qx * alpha_z) - kQuarter * omega_sqr * qy
        };
        const value_type q2_z{
            kHalf * (qw * alpha_z + qx * alpha_y - qy * alpha_x) - kQuarter * omega_sqr * qz
        };
        const value_type q2_w{
            -kHalf * (qx * alpha_x + qy * alpha_y + qz * alpha_z) - kQuarter * omega_sqr * qw
        };
        const value_type alignment{
            qx * target_state.qx() + qy * target_state.qy() + qz * target_state.qz() +
            qw * target_state.qw()
        };
        const value_type sign{alignment < static_cast<value_type>(0.0) ? -kOne : kOne};

        // The partial derivatives of alpha by the torques are 1 / J_ii on the diagonal, and those
        // of alpha' follow from its gyroscopic products alone, as N v' does not depend on them.
        const value_type dalpha_x{kOne / jxx};
        const value_type dalpha_y{kOne / jyy};
        const value_type dalpha_z{kOne / jzz};
        const value_type dalpha1_y_by_torque_x{(jzz - jxx) * omega_z * dalpha_x / jyy};
        const value_type dalpha1_z_by_torque_x{(jxx - jyy) * omega_y * dalpha_x / jzz};
        const value_type dalpha1_x_by_torque_y{(jyy - jzz) * omega_z * dalpha_y / jxx};
        const value_type dalpha1_z_by_torque_y{(jxx - jyy) * omega_x * dalpha_y / jzz};
        const value_type dalpha1_x_by_torque_z{(jyy - jzz) * omega_y * dalpha_z / jxx};
        const value_type dalpha1_y_by_torque_z{(jzz - jxx) * omega_x * dalpha_z / jyy};

        // torque_x: dalpha = (dalpha_x, 0, 0), so dv'' = -dalpha x v = (0, dalpha_x w,
        // -dalpha_x v), dv''' = -dalpha' x v - 2 dalpha x v' - omega x dv'' + g dalpha x b - K dv''
        // and df2 = dalpha x f - K dv'', as neither v' nor f depends on the torques.
        const value_type dv2_y_by_torque_x{dalpha_x * w};
        const value_type dv2_z_by_torque_x{-dalpha_x * v};
        const value_type dv3_x_by_torque_x{
            -(dalpha1_y_by_torque_x * w - dalpha1_z_by_torque_x * v) -
            (omega_y * dv2_z_by_torque_x - omega_z * dv2_y_by_torque_x)
        };
        const value_type dv3_y_by_torque_x{
            -dalpha1_z_by_torque_x * u + kTwo * dalpha_x * v1_z - (-omega_x * dv2_z_by_torque_x) -
            g * dalpha_x * r22 - drag_y * dv2_y_by_torque_x
        };
        const value_type dv3_z_by_torque_x{
            dalpha1_y_by_torque_x * u - kTwo * dalpha_x * v1_y - (omega_x * dv2_y_by_torque_x) +
            g * dalpha_x * r21 - drag_z * dv2_z_by_torque_x
        };
        const value_type df2_y_by_torque_x{-dalpha_x * f_z - drag_y * dv2_y_by_torque_x};
        const value_type df2_z_by_torque_x{dalpha_x * f_y - drag_z * dv2_z_by_torque_x};
        // torque_y: dalpha = (0, dalpha_y, 0), so dv'' = (-dalpha_y w, 0, dalpha_y u).
        const value_type dv2_x_by_torque_y{-dalpha_y * w};
        const value_type dv2_z_by_torque_y{dalpha_y * u};
        const value_type dv3_x_by_torque_y{
            dalpha1_z_by_torque_y * v - kTwo * dalpha_y * v1_z - (omega_y * dv2_z_by_torque_y) +
            g * dalpha_y * r22 - drag_x * dv2_x_by_torque_y
        };
        const value_type dv3_y_by_torque_y{
            -(dalpha1_z_by_torque_y * u - dalpha1_x_by_torque_y * w) -
            (omega_z * dv2_x_by_torque_y - omega_x * dv2_z_by_torque_y)
        };
        const value_type dv3_z_by_torque_y{
            -dalpha1_x_by_torque_y * v + kTwo * dalpha_y * v1_x - (-omega_y * dv2_x_by_torque_y) -
            g * dalpha_y * r20 - drag_z * dv2_z_by_torque_y
        };
        const value_type df2_x_by_torque_y{dalpha_y * f_z - drag_x * dv2_x_by_torque_y};
        const value_type df2_z_by_torque_y{-dalpha_y * f_x - drag_z * dv2_z_by_torque_y};
        // torque_z: dalpha = (0, 0, dalpha_z), so dv'' = (dalpha_z v, -dalpha_z u, 0).
        const value_type dv2_x_by_torque_z{dalpha_z * v};
        const value_type dv2_y_by_torque_z{-dalpha_z * u};
        const value_type dv3_x_by_torque_z{
            -dalpha1_y_by_torque_z * w + kTwo * dalpha_z * v1_y - (-omega_z * dv2_y_by_torque_z) -
            g * dalpha_z * r21 - drag_x * dv2_x_by_torque_z
        };
        const value_type dv3_y_by_torque_z{
            dalpha1_x_by_torque_z * w - kTwo * dalpha_z * v1_x - (omega_z * dv2_x_by_torque_z) +
            g * dalpha_z * r20 - drag_y * dv2_y_by_torque_z
        };
        const value_type dv3_z_by_torque_z{
            -(dalpha1_x_by_torque_z * v - dalpha1_y_by_torque_z * u) -
            (omega_x * dv2_y_by_torque_z - omega_y * dv2_x_by_torque_z)
        };
        const value_type df2_x_by_torque_z{-dalpha_z * f_y - drag_x * dv2_x_by_torque_z};
        const value_type df2_y_by_torque_z{dalpha_z * f_x - drag_y * dv2_y_by_torque_z};

        const value_type tau2{tau * tau};
        const value_type tau4{tau2 * tau2};
        return Expansion{
            .value =
                {state.x() - target_state.x() +
                     tau * (vx + tau * (kHalf * a0_x +
                                        tau * (kSixth * a1_x + tau * kTwentyFourth * a2_x))),
                 state.y() - target_state.y() +
                     tau * (vy + tau * (kHalf * a0_y +
                                        tau * (kSixth * a1_y + tau * kTwentyFourth * a2_y))),
                 state.z() - target_state.z() +
                     tau * (vz + tau * (kHalf * a0_z +
                                        tau * (kSixth * a1_z + tau * kTwentyFourth * a2_z))),
                 u - target_state.u() + tau * (v1_x + tau * (kHalf * v2_x + tau * kSixth * v3_x)),
                 v - target_state.v() + tau * (v1_y + tau * (kHalf * v2_y + tau * kSixth * v3_y)),
                 w - target_state.w() + tau * (v1_z + tau * (kHalf * v2_z + tau * kSixth * v3_z)),
                 kTwo * (qx - sign * target_state.qx() + tau * (q1_x + tau * kHalf * q2_x)),
                 kTwo * (qy - sign * target_state.qy() + tau * (q1_y + tau * kHalf * q2_y)),
                 kTwo * (qz - sign * target_state.qz() + tau * (q1_z + tau * kHalf * q2_z)),
                 kTwo * (qw - sign * target_state.qw() + tau * (q1_w + tau * kHalf * q2_w)),
                 omega_x - target_state.omega_x() + tau * alpha_x,
                 omega_y - target_state.omega_y() + tau * alpha_y,
                 omega_z - target_state.omega_z() + tau * alpha_z},
            // The torques reach the position through A'' = R f2 alone, by R df2, which torque_z
            // leaves at zero unless the drag differs between the body x and y axes, and the
            // attitude through q (dalpha, 0) / 2 in q''.
            .by_torque_x =
                {tau4 * kTwentyFourth * (r01 * df2_y_by_torque_x + r02 * df2_z_by_torque_x),
                 tau4 * kTwentyFourth * (r11 * df2_y_by_torque_x + r12 * df2_z_by_torque_x),
                 tau4 * kTwentyFourth * (r21 * df2_y_by_torque_x + r22 * df2_z_by_torque_x),
                 tau2 * tau * kSixth * dv3_x_by_torque_x,
                 tau2 * (kHalf * dv2_y_by_torque_x + tau * kSixth * dv3_y_by_torque_x),
                 tau2 * (kHalf * dv2_z_by_torque_x + tau * kSixth * dv3_z_by_torque_x),
                 tau2 * kHalf * dalpha_x * qw, tau2 * kHalf * dalpha_x * qz,
                 -tau2 * kHalf * dalpha_x * qy, -tau2 * kHalf * dalpha_x * qx, tau * dalpha_x,
                 static_cast<value_type>(0.0), static_cast<value_type>(0.0)},
            .by_torque_y =
                {tau4 * kTwentyFourth * (r00 * df2_x_by_torque_y + r02 * df2_z_by_torque_y),
                 tau4 * kTwentyFourth * (r10 * df2_x_by_torque_y + r12 * df2_z_by_torque_y),
                 tau4 * kTwentyFourth * (r20 * df2_x_by_torque_y + r22 * df2_z_by_torque_y),
                 tau2 * (kHalf * dv2_x_by_torque_y + tau * kSixth * dv3_x_by_torque_y),
                 tau2 * tau * kSixth * dv3_y_by_torque_y,
                 tau2 * (kHalf * dv2_z_by_torque_y + tau * kSixth * dv3_z_by_torque_y),
                 -tau2 * kHalf * dalpha_y * qz, tau2 * kHalf * dalpha_y * qw,
                 tau2 * kHalf * dalpha_y * qx, -tau2 * kHalf * dalpha_y * qy,
                 static_cast<value_type>(0.0), tau * dalpha_y, static_cast<value_type>(0.0)},
            .by_torque_z =
                {tau4 * kTwentyFourth * (r00 * df2_x_by_torque_z + r01 * df2_y_by_torque_z),
                 tau4 * kTwentyFourth * (r10 * df2_x_by_torque_z + r11 * df2_y_by_torque_z),
                 tau4 * kTwentyFourth * (r20 * df2_x_by_torque_z + r21 * df2_y_by_torque_z),
                 tau2 * (kHalf * dv2_x_by_torque_z + tau * kSixth * dv3_x_by_torque_z),
                 tau2 * (kHalf * dv2_y_by_torque_z + tau * kSixth * dv3_y_by_torque_z),
                 tau2 * tau * kSixth * dv3_z_by_torque_z, tau2 * kHalf * dalpha_z * qy,
                 -tau2 * kHalf * dalpha_z * qx, tau2 * kHalf * dalpha_z * qw,
                 -tau2 * kHalf * dalpha_z * qz, static_cast<value_type>(0.0),
                 static_cast<value_type>(0.0), tau * dalpha_z},
            // The thrust: dv' = e_z / m, dv'' = -(omega x e_z + K e_z) / m and
            // dv''' = (omega x (omega x e_z) - 2 alpha x e_z + omega x K e_z + K (omega x e_z) +
            // K^2 e_z) / m; neither the attitude nor the angular velocity depends on it, as
            // N e_z = 0 leaves its share of v' out of alpha'.
            .by_thrust = {
                tau2 * (kHalf * r02 + tau * (kSixth * c1_x + tau * kTwentyFourth * c2_x)) / m,
                tau2 * (kHalf * r12 + tau * (kSixth * c1_y + tau * kTwentyFourth * c2_y)) / m,
                tau2 * (kHalf * r22 + tau * (kSixth * c1_z + tau * kTwentyFourth * c2_z)) / m,
                tau2 *
                    (-kHalf * omega_y +
                     tau * kSixth *
                         (omega_x * omega_z - kTwo * alpha_y + (drag_z + drag_x) * omega_y)) /
                    m,
                tau2 *
                    (kHalf * omega_x +
                     tau * kSixth *
                         (omega_y * omega_z + kTwo * alpha_x - (drag_z + drag_y) * omega_x)) /
                    m,
                tau * (kOne + tau * (-kHalf * drag_z + tau * kSixth * e2_z)) / m,
                static_cast<value_type>(0.0), static_cast<value_type>(0.0),
                static_cast<value_type>(0.0), static_cast<value_type>(0.0),
                static_cast<value_type>(0.0), static_cast<value_type>(0.0),
                static_cast<value_type>(0.0)
            }
        };
    }
    // NOLINTEND(readability-function-size)

    /**
     * @brief Minimizer of q(x) = x^T h x / 2 + g^T x, x the step from the origin, over the box
     * lower <= origin + x <= upper, by the primal active-set method from x = 0.
     *
     * h has to be symmetric positive definite and the origin has to lie in the box, either side of
     * which may be infinite. Every iteration minimizes q over the components no bound holds, those
     * held kept where they are, on the Cholesky factor of h with the rows and columns of the held
     * components replaced by those of the identity. It then moves towards that minimizer as far as
     * the box lets the free components go, and holds the one that blocks the move on its bound.
     * After a move that nothing blocks, the iterate minimizes q on its face, so the multipliers of
     * the held components, their entries of h x + g, decide: the one that points out of the box
     * most is freed, and with none left the iterate is the minimizer. That is Algorithm 16.3 of
     * Nocedal and Wright, Numerical Optimization, specialized to bounds, which checks the
     * multipliers once a move comes out at zero instead: here the full move that precedes that one
     * stands in for it, which takes no tolerance. A pivot of the factor that is not positive, which
     * the checks of the weights rule out short of angular velocities of about 3 / tau, ends the
     * method at the current iterate. The result is origin + x, a component held on a bound coming
     * out as that bound exactly, which origin + x need not round to.
     */
    // NOLINTBEGIN(readability-function-cognitive-complexity)
    [[using gnu: pure, always_inline]]
    static auto boxQp(
        const matrix_type& hessian, const vector_type& gradient, const control_type& origin,
        const control_type& lower, const control_type& upper
    ) noexcept -> control_type {
        // Subscripts go through pointers, as in the dense kernels, and every loop keeps its index
        // below kNumControls.
        const value_type* const h{hessian.data()};
        const value_type* const g{gradient.data()};
        // The box of the step, which holds zero.
        vector_type lower_step{};
        vector_type upper_step{};
        value_type* const lo{lower_step.data()};
        value_type* const up{upper_step.data()};
        for (std::size_t i{0}; i < kNumControls; ++i) {
            lo[i] = lower.data()[i] - origin.data()[i];
            up[i] = upper.data()[i] - origin.data()[i];
        }
        vector_type step{};
        value_type* const x{step.data()};
        // The bound that holds each component: 0 none, -1 the lower and 1 the upper one.
        std::array<int, kNumControls> holds{};
        int* const held{holds.data()};
        for (std::size_t iteration{0}; iteration < kMaxActiveSetIterations; ++iteration) {
            // h_FF x_F = -(g_F + h_FH x_H) for the free components F, the held ones H kept, by
            // the Cholesky factor l l^T and the two triangular solves.
            matrix_type factor{};
            value_type* const l{factor.data()};
            bool definite{true};
            for (std::size_t r{0}; definite && r < kNumControls; ++r) {
                for (std::size_t c{0}; definite && c <= r; ++c) {
                    value_type sum{
                        held[r] == 0 && held[c] == 0 ? h[r * kNumControls + c]
                                                     : static_cast<value_type>(r == c ? 1.0 : 0.0)
                    };
                    for (std::size_t k{0}; k < c; ++k) {
                        sum -= l[r * kNumControls + k] * l[c * kNumControls + k];
                    }
                    if (c < r) {
                        l[r * kNumControls + c] = sum / l[c * kNumControls + c];
                    } else if (sum > 0.0) {
                        l[r * kNumControls + r] = std::sqrt(sum);
                    } else {
                        definite = false;
                    }
                }
            }
            if (!definite) {
                break;
            }
            vector_type minimum{};
            value_type* const m{minimum.data()};
            for (std::size_t r{0}; r < kNumControls; ++r) {
                value_type sum{x[r]};
                if (held[r] == 0) {
                    sum = -g[r];
                    for (std::size_t j{0}; j < kNumControls; ++j) {
                        if (held[j] != 0) {
                            sum -= h[r * kNumControls + j] * x[j];
                        }
                    }
                }
                for (std::size_t k{0}; k < r; ++k) {
                    sum -= l[r * kNumControls + k] * m[k];
                }
                m[r] = sum / l[r * kNumControls + r];
            }
            for (std::size_t r{kNumControls}; r-- > 0;) {
                for (std::size_t k{r + 1}; k < kNumControls; ++k) {
                    m[r] -= l[k * kNumControls + r] * m[k];
                }
                m[r] /= l[r * kNumControls + r];
            }
            // Towards the minimizer as far as the box lets the free components go, which an
            // infinite bound never stops. A held component stays where it is.
            value_type alpha{1.0};
            std::size_t blocking{kNumControls};
            for (std::size_t i{0}; i < kNumControls; ++i) {
                if (held[i] == 0 && (m[i] > up[i] || m[i] < lo[i])) {
                    const value_type bound{m[i] > up[i] ? up[i] : lo[i]};
                    const value_type ratio{(bound - x[i]) / (m[i] - x[i])};
                    if (ratio < alpha) {
                        alpha = std::max(ratio, static_cast<value_type>(0.0));
                        blocking = i;
                    }
                }
            }
            for (std::size_t i{0}; i < kNumControls; ++i) {
                x[i] += alpha * (m[i] - x[i]);
            }
            if (blocking < kNumControls) {
                held[blocking] = m[blocking] > up[blocking] ? 1 : -1;
                x[blocking] = held[blocking] > 0 ? up[blocking] : lo[blocking];
                continue;
            }
            // The iterate minimizes q on its face. A lower bound holds rightly where the
            // multiplier (h x + g)_i is non-negative, an upper one where it is non-positive.
            std::size_t worst{kNumControls};
            value_type violation{0.0};
            for (std::size_t i{0}; i < kNumControls; ++i) {
                if (held[i] != 0) {
                    value_type multiplier{g[i]};
                    for (std::size_t j{0}; j < kNumControls; ++j) {
                        multiplier += h[i * kNumControls + j] * x[j];
                    }
                    const value_type outward{held[i] < 0 ? -multiplier : multiplier};
                    if (outward > violation) {
                        violation = outward;
                        worst = i;
                    }
                }
            }
            if (worst == kNumControls) {
                break;
            }
            held[worst] = 0;
        }
        control_type result{};
        for (std::size_t i{0}; i < kNumControls; ++i) {
            result.data()[i] =
                held[i] > 0 ? upper.data()[i]
                : held[i] < 0
                    ? lower.data()[i]
                    : std::clamp(origin.data()[i] + x[i], lower.data()[i], upper.data()[i]);
        }
        return result;
    }
    // NOLINTEND(readability-function-cognitive-complexity)

    /**
     * @brief Step length alpha within [0, 1] at which the quartic phi(alpha) = 2 J(u + alpha d) is
     * least, from its coefficients.
     *
     * Along a step d the residuals are R0 + alpha R1 + alpha^2 R2 exactly, so with c_ij the weighed
     * products of R_i and R_j and curvature = c11 + 2 c02,
     *
     *     phi(alpha) - phi(0) = alpha (2 c01 + alpha (curvature + alpha (2 c12 + alpha c22))),
     *     phi'(alpha) / 2 = c01 + alpha (curvature + alpha (3 c12 + 2 alpha c22)),
     *     phi''(alpha) / 2 = curvature + 6 alpha (c12 + alpha c22).
     *
     * The roots of phi'' inside (0, 1) cut the interval into pieces on each of which phi' is
     * monotone, so it has one root at most there, which bisection finds wherever phi' changes sign
     * across the piece. The least of phi at those roots and at alpha = 1 is the minimum, unless it
     * fails to fall below phi(0), when the step is not taken at all. c22 is never negative, and it
     * is divided by only where positive, as c12 only where not zero.
     */
    [[using gnu: const, always_inline]]
    static auto stepLength(
        value_type c01, value_type curvature, value_type c12, value_type c22
    ) noexcept -> value_type {
        // The ends of the pieces in increasing order, 0 first and 1 last. Subscripts go through a
        // pointer, as in boxQp().
        std::array<value_type, 4> storage{};
        value_type* const ends{storage.data()};
        std::size_t num_ends{1};
        if (c22 > 0.0) {
            // phi'' / 12 = c22 alpha^2 + c12 alpha + curvature / 6.
            const value_type discriminant{c12 * c12 - kTwoThirds * c22 * curvature};
            if (discriminant > 0.0) {
                const value_type root{std::sqrt(discriminant)};
                for (const value_type alpha :
                     {(-c12 - root) / (kTwo * c22), (-c12 + root) / (kTwo * c22)}) {
                    if (alpha > 0.0 && alpha < 1.0) {
                        ends[num_ends] = alpha;
                        ++num_ends;
                    }
                }
            }
        }
        if (c22 == 0.0 && c12 != 0.0) {
            // phi'' / 2 = curvature + 6 c12 alpha.
            const value_type alpha{-curvature / (kSix * c12)};
            if (alpha > 0.0 && alpha < 1.0) {
                ends[num_ends] = alpha;
                ++num_ends;
            }
        }
        ends[num_ends] = kOne;
        ++num_ends;
        value_type best{kOne};
        value_type best_fall{kTwo * c01 + curvature + kTwo * c12 + c22};
        for (std::size_t piece{0}; piece + 1 < num_ends; ++piece) {
            value_type low{ends[piece]};
            value_type high{ends[piece + 1]};
            const bool falling{
                c01 + low * (curvature + low * (kThree * c12 + kTwo * low * c22)) < 0.0
            };
            if (falling ==
                (c01 + high * (curvature + high * (kThree * c12 + kTwo * high * c22)) < 0.0)) {
                continue;
            }
            for (std::size_t bisection{0}; bisection < kBisections; ++bisection) {
                const value_type middle{kHalf * (low + high)};
                if ((c01 + middle * (curvature + middle * (kThree * c12 + kTwo * middle * c22)) <
                     0.0) == falling) {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            const value_type alpha{kHalf * (low + high)};
            const value_type fall{
                alpha * (kTwo * c01 + alpha * (curvature + alpha * (kTwo * c12 + alpha * c22)))
            };
            if (fall < best_fall) {
                best = alpha;
                best_fall = fall;
            }
        }
        return best_fall < 0.0 ? best : static_cast<value_type>(0.0);
    }

    model_type m_model{};
    std::array<value_type, 4> m_weights{
        static_cast<value_type>(1.0), static_cast<value_type>(1.0), static_cast<value_type>(1.0),
        static_cast<value_type>(1.0)
    };
};

} // namespace basjoo::quadrotor

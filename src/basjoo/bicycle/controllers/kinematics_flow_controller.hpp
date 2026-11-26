/**
 * @file kinematics_flow_controller.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tracking controller of KinematicsModel minimizing a preview cost by Gauss-Newton.
 * @version 0.1
 * @date 2026-09-16
 *
 * @copyright Copyright (c) 2026 basjoo development team.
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
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/bicycle/models/kinematics_model.hpp"

namespace basjoo::bicycle {

/**
 * @brief Tracking controller of KinematicsModel that picks the two controls minimizing a tracking
 * cost over a preview horizon.
 *
 * control() returns the longitudinal acceleration a and the steering rate omega that, held over the
 * horizon tau, minimize within the bounds of the model the tracking cost
 *
 *     J = (w0 (Rx^2 + Ry^2) / L^2 + w1 |Rz|^2 + w2 (tau Ru / L)^2 + w3 Rdelta^2) / 2,
 *
 * which compares a one step prediction of the plant over the horizon against the target state.
 * Every term is divided by the wheelbase L and by tau until it is dimensionless. The prediction is
 * the Taylor expansion of the flow of KinematicsModel under the two controls held over the horizon.
 * The position is taken exact through tau^2 and cut down at tau^3 to the terms at most linear in
 * the controls, which drops only the terms in which the steering rate multiplies the acceleration
 * or itself, and the heading to tau^2, the order at which both controls have reached it. That
 * leaves every residual affine in a and omega:
 *
 *     r = u tan(delta) / L,   v = l_r r,
 *     rdot = (a tan(delta) + u omega sec^2(delta)) / L,   vdot = l_r rdot,
 *     Vx + Vy i = z (u + v i),   Ax + Ay i = z (a + vdot i),
 *     Rx = x - x_ref + tau Vx + tau^2/2 (Ax - r Vy) + tau^3/6 (-r^2 Vx - 2 r Ay - rdot Vy),
 *     Ry = y - y_ref + tau Vy + tau^2/2 (Ay + r Vx) + tau^3/6 (-r^2 Vy + 2 r Ax + rdot Vx),
 *     Rz = z - z_ref + tau r i z + tau^2/2 (rdot i - r^2) z,
 *     Ru = u - u_ref + tau a,   Rdelta = delta - delta_ref + tau omega.
 *
 * z = cos_yaw + sin_yaw i is the heading of the state, a unit complex number, and z_ref that of the
 * target, taken as it comes, as an interpolated one is off unit norm. The headings are compared
 * field by field, in sin_yaw and cos_yaw: Rz is the difference of two neighbouring unit complex
 * numbers, about the angle between them in radians while that is small, and as a heading has but
 * one unit complex number, it never wraps. With the steering angle held, the prediction of the
 * position is therefore exact to third order in tau and that of the heading to second, which leaves
 * it off by about (tau r)^3 / 6 along a turn, and along a straight line under a constant
 * acceleration the prediction is exact outright.
 *
 * As the residuals are affine in the controls, J is a quadratic in them whose Hessian is the
 * Gauss-Newton one, positive definite as the u and delta terms reach a and omega alone and their
 * weights are positive. So a single Gauss-Newton step from the initial control lands on the
 * minimizer of J over the box of the bounds, whatever the initial control, up to rounding. The step
 * solves its box-constrained quadratic program exactly, by the primal active-set method on the
 * Cholesky factor of the 2 x 2 Hessian. control() always returns controls within the bounds, which
 * may be infinite on either side, and cost() clamps the controls it is handed into them before it
 * weighs the prediction they make.
 *
 * The target is the state the reference reaches at the time the prediction looks ahead to, t + tau
 * for a call at t. Waypoints sparser than the calls are to be interpolated at that time: the
 * nearest waypoint lies up to half their spacing off it, which shifts the target along track.
 */
template <std::floating_point T>
class KinematicsFlowController final {
  public:
    using value_type = T;
    using model_type = ::basjoo::bicycle::KinematicsModel<value_type>;
    using state_type = model_type::state_type;
    using control_type = model_type::control_type;

    KinematicsFlowController() noexcept = default;
    KinematicsFlowController(const KinematicsFlowController& other) noexcept = delete;
    auto operator=(const KinematicsFlowController& other) noexcept
        -> KinematicsFlowController& = delete;
    KinematicsFlowController(KinematicsFlowController&& other) noexcept = default;
    auto operator=(KinematicsFlowController&& other) noexcept
        -> KinematicsFlowController& = default;
    ~KinematicsFlowController() noexcept = default;

    /**
     * @brief Builds a controller from the plant model and the four cost weights.
     *
     * The model carries the geometry and the hard bounds on the two controls, and model() hands it
     * back. The weights weigh in turn the position, heading, u and delta residuals of the
     * prediction against the target. Every term is made dimensionless before it is weighed, so the
     * four weights are pure numbers and directly comparable with each other. One weight covers x
     * and y together, which leaves the cost independent of how the world frame is oriented. The
     * weights have to be finite and non-negative, and those of u and delta positive, which keeps
     * the Hessian of J positive definite.
     */
    explicit KinematicsFlowController(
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
                    "Invalid arguments detected! basjoo::bicycle::KinematicsFlowController "
                    "requires finite, non-negative weights: weights = [{0:f}, {1:f}, {2:f}, "
                    "{3:f}].",
                    w0, w1, w2, w3
                )
            );
        }
        if (!(w2 > 0.0 && w3 > 0.0)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::bicycle::KinematicsFlowController "
                    "requires positive weights on the u and delta residuals, which keep the "
                    "Hessian of the cost positive definite: weights[2] = {0:f} while weights[3] = "
                    "{1:f}.",
                    w2, w3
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
     * @brief Controls minimizing the cost J against the target over the horizon tau, within the
     * bounds of the model.
     *
     * The Gauss-Newton step starts from initial_control clamped into the bounds. J is quadratic in
     * the controls, so the step lands on its minimizer over the bounds wherever it starts, and the
     * result does not depend on initial_control beyond rounding. tau has to be positive, the
     * heading of the state a unit complex number and its steering angle within (-pi/2, pi/2), while
     * the target is taken as it comes.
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
                    "basjoo::bicycle::KinematicsFlowController::control() requires a finite, "
                    "positive horizon: tau = {0:f}.",
                    tau
                )
            );
        }
        // |z|^2 within sqrt(epsilon) of one, about half the digits.
        const value_type heading_sqr{
            state.sin_yaw() * state.sin_yaw() + state.cos_yaw() * state.cos_yaw()
        };
        if (!(std::abs(heading_sqr - static_cast<value_type>(1.0)) <=
              std::sqrt(std::numeric_limits<value_type>::epsilon()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::control() requires the heading "
                    "of state to be a unit complex number: |z|^2 = {0:f}.",
                    heading_sqr
                )
            );
        }
        if (!(std::abs(state.delta()) < std::numbers::pi_v<value_type> * 0.5)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::control() requires the "
                    "state.delta to lie in (-pi/2, pi/2): state.delta = {0:f}.",
                    state.delta()
                )
            );
        }
        if (!(std::isfinite(initial_control.a()) && std::isfinite(initial_control.omega())))
            [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::control() requires a finite "
                    "initial_control: initial_control.a = {0:f} while initial_control.omega = "
                    "{1:f}.",
                    initial_control.a(), initial_control.omega()
                )
            );
        }
#endif
        const control_type& lower{m_model.control_lower_bound()};
        const control_type& upper{m_model.control_upper_bound()};
        const control_type start{
            std::clamp(initial_control.a(), lower.a(), upper.a()),
            std::clamp(initial_control.omega(), lower.omega(), upper.omega())
        };
        const Expansion expansion{expand(state, target_state, tau, start)};
        const value_type cross{weigh(expansion.by_a, expansion.by_omega, tau)};
        const matrix_type hessian{
            weigh(expansion.by_a, expansion.by_a, tau), cross, cross,
            weigh(expansion.by_omega, expansion.by_omega, tau)
        };
        const vector_type gradient{
            weigh(expansion.value, expansion.by_a, tau),
            weigh(expansion.value, expansion.by_omega, tau)
        };
        return boxQp(hessian, gradient, start, lower, upper);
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
                    "basjoo::bicycle::KinematicsFlowController::cost() requires a finite, positive "
                    "horizon: tau = {0:f}.",
                    tau
                )
            );
        }
        // |z|^2 within sqrt(epsilon) of one, about half the digits.
        const value_type heading_sqr{
            state.sin_yaw() * state.sin_yaw() + state.cos_yaw() * state.cos_yaw()
        };
        if (!(std::abs(heading_sqr - static_cast<value_type>(1.0)) <=
              std::sqrt(std::numeric_limits<value_type>::epsilon()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::cost() requires the heading of "
                    "state to be a unit complex number: |z|^2 = {0:f}.",
                    heading_sqr
                )
            );
        }
        if (!(std::abs(state.delta()) < std::numbers::pi_v<value_type> * 0.5)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::cost() requires the state.delta "
                    "to lie in (-pi/2, pi/2): state.delta = {0:f}.",
                    state.delta()
                )
            );
        }
        if (!(std::isfinite(control.a()) && std::isfinite(control.omega()))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! "
                    "basjoo::bicycle::KinematicsFlowController::cost() requires a finite control: "
                    "control.a = {0:f} while control.omega = {1:f}.",
                    control.a(), control.omega()
                )
            );
        }
#endif
        const Expansion expansion{expand(state, target_state, tau, control)};
        return kHalf * weigh(expansion.value, expansion.value, tau);
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<2>;

    static constexpr std::size_t kNumControls{2};
    // The active-set method of boxQp() took three iterations at most on the tens of thousands of
    // problems it was tried on, which this cap leaves ample room above.
    static constexpr std::size_t kMaxActiveSetIterations{4 * kNumControls + 8};

    // The two controls a and omega as a vector, and a matrix over them, stored row by row.
    using vector_type = std::array<value_type, kNumControls>;
    using matrix_type = std::array<value_type, kNumControls * kNumControls>;

    static constexpr value_type kHalf{static_cast<value_type>(0.5)};
    static constexpr value_type kSixth{static_cast<value_type>(1.0 / 6.0)};
    static constexpr value_type kTwo{static_cast<value_type>(2.0)};

    /**
     * @brief One value per plant field: a residual of the prediction or a partial derivative of the
     * residuals.
     */
    struct Residuals final {
        value_type x{0.0};
        value_type y{0.0};
        value_type sin_yaw{0.0};
        value_type cos_yaw{0.0};
        value_type u{0.0};
        value_type delta{0.0};
    };

    /**
     * @brief What expand() derives: the residuals at the horizon and their partial derivatives by a
     * and omega.
     */
    struct Expansion final {
        Residuals value{};
        Residuals by_a{};
        Residuals by_omega{};
    };

    /**
     * @brief Weighted inner product of two sets of residuals at the horizon tau.
     *
     * weigh(R, R, tau) is twice the cost J. Paired with a partial derivative of the residuals by a
     * control it is the matching partial derivative of J, and two such partial derivatives make up
     * the matching entry of the Hessian of J.
     */
    [[using gnu: pure, always_inline]]
    auto weigh(const Residuals& lhs, const Residuals& rhs, value_type tau) const noexcept
        -> value_type {
        const value_type L{m_model.wheelbase()};
        return (m_weights[0] * (lhs.x * rhs.x + lhs.y * rhs.y) +
                m_weights[2] * tau * tau * lhs.u * rhs.u) /
                   (L * L) +
               m_weights[1] * (lhs.sin_yaw * rhs.sin_yaw + lhs.cos_yaw * rhs.cos_yaw) +
               m_weights[3] * lhs.delta * rhs.delta;
    }

    /**
     * @brief Residuals of the prediction over tau against the target and their partial derivatives
     * by the two controls, the controls clamped into the bounds.
     *
     * Every residual is a polynomial of degree three at most in tau whose coefficients are affine
     * in the two controls, so its partial derivatives by a and omega follow from those of the
     * coefficients and do not depend on the controls. The rotation and the plant flow are spelled
     * out as KinematicsModel::tangent() spells them.
     */
    [[using gnu: pure, always_inline]]
    auto expand(
        const state_type& state, const state_type& target_state, value_type tau,
        const control_type& control
    ) const noexcept -> Expansion {
        const value_type a{std::clamp(
            control.a(), m_model.control_lower_bound().a(), m_model.control_upper_bound().a()
        )};
        const value_type omega{std::clamp(
            control.omega(), m_model.control_lower_bound().omega(),
            m_model.control_upper_bound().omega()
        )};
        const value_type L{m_model.wheelbase()};
        const value_type lr{m_model.rear_wheelbase()};
        const value_type sin_yaw{state.sin_yaw()};
        const value_type cos_yaw{state.cos_yaw()};
        const value_type tan_delta{std::tan(state.delta())};
        const value_type cos_delta{std::cos(state.delta())};
        const value_type sec2_delta{static_cast<value_type>(1.0) / (cos_delta * cos_delta)};
        const value_type r{state.u() * tan_delta / L};
        const value_type v{lr * r};
        const value_type vx{state.u() * cos_yaw - v * sin_yaw};
        const value_type vy{state.u() * sin_yaw + v * cos_yaw};
        // dz/dt = r i z, its imaginary part first as the heading is stored.
        const value_type sin_yaw1{r * cos_yaw};
        const value_type cos_yaw1{-r * sin_yaw};
        const value_type rdot_by_a{tan_delta / L};
        const value_type rdot_by_omega{state.u() * sec2_delta / L};
        const value_type rdot{a * rdot_by_a + omega * rdot_by_omega};
        const value_type vdot{lr * rdot};
        const value_type ax{a * cos_yaw - vdot * sin_yaw};
        const value_type ay{a * sin_yaw + vdot * cos_yaw};
        const value_type x2{kHalf * (ax - r * vy)};
        const value_type x3{kSixth * (-r * r * vx - kTwo * r * ay - rdot * vy)};
        const value_type y2{kHalf * (ay + r * vx)};
        const value_type y3{kSixth * (-r * r * vy + kTwo * r * ax + rdot * vx)};
        // d^2z/dt^2 / 2 = (rdot i - r^2) z / 2, its imaginary part first.
        const value_type sin_yaw2{kHalf * (rdot * cos_yaw - r * r * sin_yaw)};
        const value_type cos_yaw2{kHalf * (-rdot * sin_yaw - r * r * cos_yaw)};
        const value_type ax_by_a{cos_yaw - lr * rdot_by_a * sin_yaw};
        const value_type ay_by_a{sin_yaw + lr * rdot_by_a * cos_yaw};
        const value_type ax_by_omega{-lr * rdot_by_omega * sin_yaw};
        const value_type ay_by_omega{lr * rdot_by_omega * cos_yaw};
        const value_type tau2{tau * tau};
        // The controls reach the heading through rdot i z / 2 in d^2z/dt^2 / 2 alone.
        return Expansion{
            .value =
                {state.x() - target_state.x() + tau * (vx + tau * (x2 + tau * x3)),
                 state.y() - target_state.y() + tau * (vy + tau * (y2 + tau * y3)),
                 sin_yaw - target_state.sin_yaw() + tau * (sin_yaw1 + tau * sin_yaw2),
                 cos_yaw - target_state.cos_yaw() + tau * (cos_yaw1 + tau * cos_yaw2),
                 state.u() - target_state.u() + tau * a,
                 state.delta() - target_state.delta() + tau * omega},
            .by_a =
                {tau2 * (kHalf * ax_by_a - tau * kSixth * (kTwo * r * ay_by_a + rdot_by_a * vy)),
                 tau2 * (kHalf * ay_by_a + tau * kSixth * (kTwo * r * ax_by_a + rdot_by_a * vx)),
                 tau2 * kHalf * rdot_by_a * cos_yaw, -tau2 * kHalf * rdot_by_a * sin_yaw, tau,
                 static_cast<value_type>(0.0)},
            .by_omega = {
                tau2 * (kHalf * ax_by_omega -
                        tau * kSixth * (kTwo * r * ay_by_omega + rdot_by_omega * vy)),
                tau2 * (kHalf * ay_by_omega +
                        tau * kSixth * (kTwo * r * ax_by_omega + rdot_by_omega * vx)),
                tau2 * kHalf * rdot_by_omega * cos_yaw, -tau2 * kHalf * rdot_by_omega * sin_yaw,
                static_cast<value_type>(0.0), tau
            }
        };
    }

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
     * the checks of the weights rule out, ends the method at the current iterate. The result is
     * origin + x, a component held on a bound coming out as that bound exactly, which origin + x
     * need not round to.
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

    model_type m_model{};
    std::array<value_type, 4> m_weights{
        static_cast<value_type>(1.0), static_cast<value_type>(1.0), static_cast<value_type>(1.0),
        static_cast<value_type>(1.0)
    };
};

} // namespace basjoo::bicycle

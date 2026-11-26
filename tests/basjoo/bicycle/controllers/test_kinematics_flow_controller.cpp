/**
 * @file test_kinematics_flow_controller.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit test of KinematicsFlowController.
 * @version 0.1
 * @date 2026-08-05
 *
 * @copyright Copyright (c) 2026 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/bicycle/controllers/kinematics_flow_controller.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

#include "cxxopts.hpp"
#include "matplot/matplot.h"
#include "zpp_bits.h"

#include "basjoo/bicycle/models/kinematics_model.hpp"
#include "basjoo/math/functions/piecewise_linear_function.hpp"
#include "basjoo/math/integrate_mode.hpp"

#define DOCTEST_CONFIG_IMPLEMENT
#include "doctest/doctest.h"

namespace {

bool plot_graph{false};

auto createFigureHandle() noexcept -> matplot::figure_handle {
    matplot::figure_handle fig = matplot::figure(true);
    fig->backend()->run_command("unset warnings");
    fig->size(1800, 1500);
    return fig;
}

/**
 * @brief The eight subplots of a figure on a 3 x 3 grid, in reading order: the path in the plane,
 * then the position, the yaw, delta and u of the plant and the two controls against time.
 *
 * The labels are gnuplot's enhanced text, in which ^ sets a superscript.
 */
auto createAxesHandles(matplot::figure_handle& fig) noexcept -> std::vector<matplot::axes_handle> {
    const std::array<std::pair<const char*, const char*>, 8> labels{
        {{"x [m]", "y [m]"},
         {"t [s]", "x [m]"},
         {"t [s]", "y [m]"},
         {"t [s]", "ψ [rad]"},
         {"t [s]", "δ [rad]"},
         {"t [s]", "u [m/s]"},
         {"t [s]", "a [m/s^2]"},
         {"t [s]", "ω [rad/s]"}}
    };
    std::vector<matplot::axes_handle> axes;
    axes.reserve(labels.size());
    for (std::size_t i = 0; i < labels.size(); ++i) {
        axes.emplace_back(fig->add_subplot(3, 3, i));
        axes[i]->grid(matplot::on);
        axes[i]->hold(matplot::on);
        axes[i]->font_size(12.0);
        axes[i]->x_axis().label_font_size(12.0);
        axes[i]->y_axis().label_font_size(12.0);
        axes[i]->xlabel(labels[i].first);
        axes[i]->ylabel(labels[i].second);
    }
    return axes;
}

} // namespace

namespace basjoo::bicycle {

namespace {

using ::basjoo::math::IntegrateMode;

template <std::floating_point T>
inline constexpr T kFrontWheelbase{static_cast<T>(1.2)};
template <std::floating_point T>
inline constexpr T kRearWheelbase{static_cast<T>(1.4)};
template <std::floating_point T>
inline constexpr T kWheelbase{kFrontWheelbase<T> + kRearWheelbase<T>};
template <std::floating_point T>
inline constexpr T kALo{static_cast<T>(-5.0)};
template <std::floating_point T>
inline constexpr T kAUp{static_cast<T>(3.0)};
template <std::floating_point T>
inline constexpr T kOmegaLo{static_cast<T>(-0.4)};
template <std::floating_point T>
inline constexpr T kOmegaUp{static_cast<T>(0.5)};
template <std::floating_point T>
inline constexpr T kInitialYaw{static_cast<T>(0.3)};
// The horizon the controller looks ahead over, and so how far past the last step a reference has
// to reach.
template <std::floating_point T>
inline constexpr T kHorizon{static_cast<T>(0.15)};
template <std::floating_point T>
inline constexpr T kH{static_cast<T>(0.01)};
// The mean spacing of the waypoints of a reference, ten steps of kH, from which every interval
// strays by up to half either way (see waypointTimesOf()).
inline constexpr double kWaypointSpacing{0.1};
/**
 * @brief Four cost weights that differ from each other and from one.
 *
 * A default constructed controller weighs every term by one, so it takes weights like these to
 * tell a weight that went missing, or landed on the wrong term, apart from one that did not.
 */
template <std::floating_point T>
inline constexpr std::array<T, 4> kWeights{
    static_cast<T>(1.2), static_cast<T>(0.9), static_cast<T>(0.8), static_cast<T>(1.1)
};

inline constexpr std::array<IntegrateMode, 2> kIntegrateModes{
    IntegrateMode::FORWARD_EULER, IntegrateMode::RUNGE_KUTTA
};

template <std::floating_point T>
using ModelState = KinematicsModelState<T>;
template <std::floating_point T>
using ModelControl = KinematicsModelControl<T>;
template <std::floating_point T>
using Controller = KinematicsFlowController<T>;
// A reference trajectory: target states at timestamped waypoints, interpolated linearly between.
template <std::floating_point T>
using Reference = ::basjoo::math::PiecewiseLinearFunction<ModelState<T>>;

/**
 * @brief A plant state and the two controls held from it: a case to weigh the cost in, or a sample
 * of a closed loop run, the controls being those the controller picks at the state.
 */
template <std::floating_point T>
struct Sample final {
    ModelState<T> state{};
    ModelControl<T> control{};
};

template <std::floating_point T>
[[nodiscard]] auto boundedModel() -> KinematicsModel<T> {
    return KinematicsModel<T>{
        kFrontWheelbase<T>, kRearWheelbase<T>, ModelControl<T>{kALo<T>, kOmegaLo<T>},
        ModelControl<T>{kAUp<T>, kOmegaUp<T>}
    };
}

template <std::floating_point T>
[[nodiscard]] auto unboundedModel() -> KinematicsModel<T> {
    return KinematicsModel<T>{kFrontWheelbase<T>, kRearWheelbase<T>};
}

template <std::floating_point T>
[[nodiscard]] auto controllerOf(
    const KinematicsModel<T>& model,
    const std::type_identity_t<std::array<T, 4>>& weights = kWeights<T>
) -> Controller<T> {
    return Controller<T>{model, std::span<const T, 4>{weights}};
}

/**
 * @brief A plant state heading the given yaw.
 */
template <std::floating_point T>
[[nodiscard]] auto stateOf(
    std::type_identity_t<T> x, std::type_identity_t<T> y, std::type_identity_t<T> yaw,
    std::type_identity_t<T> u, std::type_identity_t<T> delta
) noexcept -> ModelState<T> {
    return ModelState<T>{x, y, std::sin(yaw), std::cos(yaw), u, delta};
}

/**
 * @brief A vehicle turning left at speed, with both controls inside the bounds.
 */
template <std::floating_point T>
[[nodiscard]] auto startOf() noexcept -> Sample<T> {
    return Sample<T>{
        stateOf<T>(
            static_cast<T>(0.0), static_cast<T>(0.0), kInitialYaw<T>, static_cast<T>(8.0),
            static_cast<T>(0.15)
        ),
        ModelControl<T>{static_cast<T>(-0.6), static_cast<T>(0.03)}
    };
}

/**
 * @brief A target ahead of startOf(), off by enough in every residual that the controls the cost
 * is least at lie far from those of startOf().
 */
template <std::floating_point T>
[[nodiscard]] auto targetOf() noexcept -> ModelState<T> {
    return stateOf<T>(
        static_cast<T>(1.3), static_cast<T>(0.38), static_cast<T>(0.34), static_cast<T>(9.0),
        static_cast<T>(0.3)
    );
}

/**
 * @brief A target far out of reach of every state below, which drives both controls into their
 * bounds.
 */
template <std::floating_point T>
[[nodiscard]] auto distantOf() noexcept -> ModelState<T> {
    return stateOf<T>(
        static_cast<T>(40.0), static_cast<T>(-30.0), static_cast<T>(-1.0), static_cast<T>(30.0),
        static_cast<T>(-0.4)
    );
}

/**
 * @brief Turning left, turning right and reversing, each with both controls inside the bounds.
 */
template <std::floating_point T>
[[nodiscard]] auto samplesOf() noexcept -> std::array<Sample<T>, 3> {
    return {
        startOf<T>(),
        Sample<T>{
            stateOf<T>(
                static_cast<T>(3.0), static_cast<T>(-2.0), static_cast<T>(-1.1),
                static_cast<T>(5.0), static_cast<T>(-0.2)
            ),
            ModelControl<T>{static_cast<T>(1.2), static_cast<T>(-0.05)}
        },
        Sample<T>{
            stateOf<T>(
                static_cast<T>(-1.0), static_cast<T>(4.0), static_cast<T>(2.5),
                static_cast<T>(-3.0), static_cast<T>(0.1)
            ),
            ModelControl<T>{static_cast<T>(-0.4), static_cast<T>(0.2)}
        }
    };
}

/**
 * @brief Targets for the given state whose costs are least with none, one or both of the controls
 * on a bound: targetOf() and distantOf(), a target two metres straight ahead and 5 m/s faster,
 * which the acceleration cannot catch up with, and the state the plant reaches under controls well
 * inside the bounds held over kHorizon, whose minimizer lies near those controls.
 */
template <std::floating_point T>
[[nodiscard]] auto targetsOf(const ModelState<T>& state) -> std::array<ModelState<T>, 4> {
    return {
        targetOf<T>(), distantOf<T>(),
        stateOf<T>(
            state.x() + static_cast<T>(2.0) * state.cos_yaw(),
            state.y() + static_cast<T>(2.0) * state.sin_yaw(), state.yaw(),
            state.u() + static_cast<T>(5.0), state.delta()
        ),
        unboundedModel<T>().rungeKutta(
            state, ModelControl<T>{static_cast<T>(0.5), static_cast<T>(0.05)}, kHorizon<T>
        )
    };
}

/**
 * @brief A state and a target to minimize the cost between, and the controls to start from.
 */
template <std::floating_point T>
struct Problem final {
    ModelState<T> state{};
    ModelState<T> target{};
    ModelControl<T> initial_control{};
};

/**
 * @brief Every sample of samplesOf() against every target of targetsOf(), from zero, and three
 * problems in which the active-set method of control() has to free a bound it held first.
 *
 * In the three, the vehicle steers hard, so that the yaw rate rdot takes in the acceleration
 * through tan(delta) as well as the steering rate through u sec^2(delta), which couples the two
 * controls: with the steering rate held on a bound, the best acceleration lies on the bound across
 * from the one the method meets first, and in the second problem inside the bounds, which the
 * method meets from where it starts.
 */
template <std::floating_point T>
[[nodiscard]] auto problemsOf() -> std::vector<Problem<T>> {
    std::vector<Problem<T>> problems;
    for (const Sample<T>& sample : samplesOf<T>()) {
        for (const ModelState<T>& target : targetsOf(sample.state)) {
            problems.push_back(Problem<T>{sample.state, target, ModelControl<T>{}});
        }
    }
    const T zero{static_cast<T>(0.0)};
    problems.push_back(
        Problem<T>{
            stateOf<T>(
                zero, zero, static_cast<T>(1.863), static_cast<T>(7.179), static_cast<T>(-1.146)
            ),
            stateOf<T>(
                static_cast<T>(1.543), static_cast<T>(0.360), static_cast<T>(1.731),
                static_cast<T>(7.924), static_cast<T>(0.375)
            ),
            ModelControl<T>{}
        }
    );
    problems.push_back(
        Problem<T>{
            stateOf<T>(
                zero, zero, static_cast<T>(-0.725), static_cast<T>(8.134), static_cast<T>(-0.508)
            ),
            stateOf<T>(
                static_cast<T>(0.910), static_cast<T>(-1.101), static_cast<T>(-1.107),
                static_cast<T>(7.607), static_cast<T>(0.457)
            ),
            ModelControl<T>{static_cast<T>(1.646), static_cast<T>(-0.326)}
        }
    );
    problems.push_back(
        Problem<T>{
            stateOf<T>(
                zero, zero, static_cast<T>(1.589), static_cast<T>(8.990), static_cast<T>(1.247)
            ),
            stateOf<T>(
                static_cast<T>(-1.959), static_cast<T>(-0.286), static_cast<T>(1.883),
                static_cast<T>(6.478), static_cast<T>(0.212)
            ),
            ModelControl<T>{}
        }
    );
    return problems;
}

/**
 * @brief Times of the waypoints of a reference: zero, then on to the first at or past duration.
 *
 * The k-th interval spans kWaypointSpacing (0.5 + frac(k phi)), phi the golden ratio, which spreads
 * the intervals evenly over half to one and a half times the mean spacing without them ever
 * settling into a pattern. Only a multiply and a floor in double go into them, which every
 * platform rounds alike.
 */
template <std::floating_point T>
[[nodiscard]] auto waypointTimesOf(T duration) -> std::vector<T> {
    std::vector<T> ts{static_cast<T>(0.0)};
    double t{0.0};
    for (std::size_t k{1}; t < static_cast<double>(duration); ++k) {
        const double phase{static_cast<double>(k) * std::numbers::phi};
        t += kWaypointSpacing * (0.5 + (phase - std::floor(phase)));
        ts.push_back(static_cast<T>(t));
    }
    return ts;
}

/**
 * @brief A reference trajectory up to duration, starting at the origin at speed and steered by two
 * smooth open loop controls, handed over as waypoints at the uneven times of waypointTimesOf().
 *
 * Each interval is integrated in equal steps of at most kH that land on the waypoint closing it.
 * Every waypoint is a plant state, so that the reference interpolated at any time can be handed to
 * the controller as a target (see marchAlong()).
 */
template <std::floating_point T>
[[nodiscard]] auto referenceOf(const KinematicsModel<T>& model, T duration) -> Reference<T> {
    const std::vector<T> ts{waypointTimesOf(duration)};
    std::vector<ModelState<T>> waypoints;
    waypoints.reserve(ts.size());
    ModelState<T> plant{static_cast<T>(0.0),      static_cast<T>(0.0), std::sin(kInitialYaw<T>),
                        std::cos(kInitialYaw<T>), static_cast<T>(8.0), static_cast<T>(0.0)};
    waypoints.push_back(plant);
    for (std::size_t k{0}; k + 1 < ts.size(); ++k) {
        const T span{ts[k + 1] - ts[k]};
        const auto num_steps{static_cast<std::size_t>(std::ceil(span / kH<T>))};
        const T h{span / static_cast<T>(num_steps)};
        for (std::size_t i{0}; i < num_steps; ++i) {
            const T t{ts[k] + h * static_cast<T>(i)};
            plant = model.rungeKutta(
                plant,
                ModelControl<T>{
                    static_cast<T>(0.8) * std::sin(static_cast<T>(0.4) * t),
                    static_cast<T>(0.12) * std::cos(static_cast<T>(0.5) * t)
                },
                h
            );
        }
        waypoints.push_back(plant);
    }
    return Reference<T>{ts, waypoints};
}

/**
 * @brief Bound on the drift between two code paths that walk the same arithmetic.
 *
 * The compiler is free to fuse a multiply and an add into one FMA at one call site and not at
 * another, which moves the last bit or so of a result. Every defect a comparison against this bound
 * is meant to catch lands at least an order of magnitude above it, which the tests require
 * explicitly wherever that is not obvious.
 */
template <std::floating_point T>
[[nodiscard]] constexpr auto roundoffTolerance() noexcept -> T {
    return std::same_as<T, float> ? static_cast<T>(1.0e-5) : static_cast<T>(1.0e-12);
}

/**
 * @brief Relative tolerance between two computations of one quantity that round differently, such
 * as the cost and the residuals spelled out once more, with well over an order of magnitude of
 * headroom.
 */
template <std::floating_point T>
[[nodiscard]] constexpr auto derivativeTolerance() noexcept -> double {
    return std::same_as<T, float> ? 1.0e-4 : 1.0e-12;
}

/**
 * @brief Tolerance between controls the controller finds from different starts, or a minimizer
 * found otherwise, relative to the width of the bounds. They part by the rounding of the residuals
 * the steps are taken from, amplified by the condition of the Hessian, which the a term at
 * tau^4 / L^2 next to the omega term at tau^2 leaves in the hundreds.
 */
template <std::floating_point T>
[[nodiscard]] constexpr auto minimizerTolerance() noexcept -> T {
    return std::same_as<T, float> ? static_cast<T>(1.0e-3) : static_cast<T>(1.0e-12);
}

/**
 * @brief Largest per field difference between two states or two controls of the model.
 *
 * Written so that a NaN in either propagates into the result instead of being skipped over the way
 * std::max() would skip it, which would let a diverging run pass a check against zero.
 */
template <typename S>
[[nodiscard]] auto distanceOf(const S& lhs, const S& rhs) noexcept -> S::value_type {
    using T = S::value_type;
    T result{static_cast<T>(0.0)};
    for (std::size_t i{0}; i < S::size(); ++i) {
        const T difference{std::abs(lhs.data()[i] - rhs.data()[i])};
        if (!(difference <= result)) {
            result = difference;
        }
    }
    return result;
}

/**
 * @brief Largest difference between two samples, over the fields of the states and the controls
 * alike, a NaN propagating as in distanceOf().
 */
template <std::floating_point T>
[[nodiscard]] auto distanceOf(const Sample<T>& lhs, const Sample<T>& rhs) noexcept -> T {
    const T state_distance{distanceOf(lhs.state, rhs.state)};
    const T control_distance{distanceOf(lhs.control, rhs.control)};
    return !(control_distance <= state_distance) ? control_distance : state_distance;
}

/**
 * @brief Largest difference between two controls in units of the widths of the bounds, a NaN
 * propagating as in distanceOf().
 */
template <std::floating_point T>
[[nodiscard]] auto scaledDistanceOf(const ModelControl<T>& lhs, const ModelControl<T>& rhs) noexcept
    -> T {
    const T a{std::abs(lhs.a() - rhs.a()) / (kAUp<T> - kALo<T>)};
    const T omega{std::abs(lhs.omega() - rhs.omega()) / (kOmegaUp<T> - kOmegaLo<T>)};
    return !(omega <= a) ? omega : a;
}

/**
 * @brief Both controls within the bounds, which also fails on a NaN.
 */
template <std::floating_point T>
[[nodiscard]] auto isWithinBounds(const ModelControl<T>& control) noexcept -> bool {
    return kALo<T> <= control.a() && control.a() <= kAUp<T> && kOmegaLo<T> <= control.omega() &&
           control.omega() <= kOmegaUp<T>;
}

template <std::floating_point T>
[[nodiscard]] auto isSaturated(const ModelControl<T>& control) noexcept -> bool {
    return control.a() == kALo<T> || control.a() == kAUp<T> || control.omega() == kOmegaLo<T> ||
           control.omega() == kOmegaUp<T>;
}

template <std::floating_point T>
[[nodiscard]] auto stepWith(
    IntegrateMode mode, const KinematicsModel<T>& model, const ModelState<T>& state,
    const ModelControl<T>& control, std::type_identity_t<T> h
) -> ModelState<T> {
    switch (mode) {
    case IntegrateMode::FORWARD_EULER:
        return model.forwardEuler(state, control, h);
    case IntegrateMode::RUNGE_KUTTA:
        return model.rungeKutta(state, control, h);
    }
    std::unreachable();
}

/**
 * @brief Derivative of f along the given direction in the controls at the given ones, from the
 * central difference.
 *
 * The central difference is exact for quadratics, and the cost is quadratic in both controls, so
 * it recovers their derivatives up to rounding whatever the step, and a wide step keeps the
 * rounding small.
 */
template <std::floating_point T>
[[nodiscard]] auto derivativeOf(
    const auto& f, const ModelControl<T>& control, const ModelControl<T>& step
) -> T {
    return (f(control + step) - f(control - step)) / static_cast<T>(2.0);
}

/**
 * @brief Marches the closed loop num_steps steps of h along the reference from the initial state at
 * time zero, the controls sampled at the start of every step and held over it by one integrator of
 * the model.
 *
 * At t_i = i h the controller is handed the state and, as its target, the reference interpolated
 * between the two waypoints around t_i + kHorizon, the time its prediction looks ahead to, and
 * starts from the controls of the step before, initial_control at the first. Every sample of the
 * trace pairs a state with the controls picked there, the last state included, so the trace holds
 * num_steps + 1 samples and the reference has to reach kHorizon past the last step.
 */
template <std::floating_point T>
[[nodiscard]] auto marchAlong(
    IntegrateMode mode, const Controller<T>& controller, const ModelState<T>& initial_state,
    const ModelControl<T>& initial_control, const Reference<T>& reference, T h,
    std::size_t num_steps
) -> std::vector<Sample<T>> {
    REQUIRE_GE(reference.maxT(), h * static_cast<T>(num_steps) + kHorizon<T>);
    std::vector<Sample<T>> trace;
    trace.reserve(num_steps + 1);
    ModelState<T> state{initial_state};
    ModelControl<T> control{initial_control};
    for (std::size_t i{0}; i <= num_steps; ++i) {
        control = controller.control(
            state, reference(h * static_cast<T>(i) + kHorizon<T>), kHorizon<T>, control
        );
        trace.push_back(Sample<T>{state, control});
        if (i < num_steps) {
            state = stepWith(mode, controller.model(), state, control, h);
        }
    }
    return trace;
}

/**
 * @brief One closed loop run of every integrator, each trace led by the initial state so that it
 * lines up with ts and with the simultaneous points, the reference interpolated at the same times,
 * which the run is measured and plotted against.
 */
template <std::floating_point T>
struct ClosedLoop final {
    std::vector<T> ts;
    std::vector<ModelState<T>> simultaneous_points;
    std::array<std::vector<Sample<T>>, kIntegrateModes.size()> traces;

    [[nodiscard]] auto trace(IntegrateMode mode) const noexcept -> const std::vector<Sample<T>>& {
        return traces[static_cast<std::size_t>(mode)];
    }
};

/**
 * @brief Marches every integrator along the reference (see marchAlong()), each of the num_steps
 * steps to be measured against its simultaneous point, the reference at the time the step starts.
 */
template <std::floating_point T>
[[nodiscard]] auto runClosedLoop(
    const Controller<T>& controller, const ModelState<T>& initial_state,
    const ModelControl<T>& initial_control, const Reference<T>& reference, T h,
    std::size_t num_steps
) -> ClosedLoop<T> {
    ClosedLoop<T> loop;
    for (std::size_t i{0}; i <= num_steps; ++i) {
        const T t{h * static_cast<T>(i)};
        loop.ts.push_back(t);
        loop.simultaneous_points.push_back(reference(t));
    }
    for (const IntegrateMode mode : kIntegrateModes) {
        loop.traces[static_cast<std::size_t>(mode)] =
            marchAlong(mode, controller, initial_state, initial_control, reference, h, num_steps);
    }
    return loop;
}

/**
 * @brief Largest distance to the simultaneous points over the steps first through last, with a
 * NaN propagating into the result as in distanceOf().
 */
template <std::floating_point T>
[[nodiscard]] auto settledDistanceOf(
    const ClosedLoop<T>& loop, IntegrateMode mode, std::size_t first, std::size_t last
) noexcept -> T {
    const std::vector<Sample<T>>& trace{loop.trace(mode)};
    T result{static_cast<T>(0.0)};
    for (std::size_t i{first}; i <= last; ++i) {
        const ModelState<T>& simultaneous_point{loop.simultaneous_points[i]};
        const T distance{std::hypot(
            trace[i].state.x() - simultaneous_point.x(), trace[i].state.y() - simultaneous_point.y()
        )};
        if (!(distance <= result)) {
            result = distance;
        }
    }
    return result;
}

/**
 * @brief Yaw angles along a run of states, each within pi of the one before, so that a heading
 * that turns past pi plots as one continuous curve instead of jumping by 2 pi.
 */
auto unwrappedYawsOf(const std::vector<ModelState<double>>& states) -> std::vector<double> {
    std::vector<double> result;
    result.reserve(states.size());
    for (const ModelState<double>& state : states) {
        result.push_back(
            result.empty() ? state.yaw()
                           : result.back() +
                                 std::remainder(state.yaw() - result.back(), 2.0 * std::numbers::pi)
        );
    }
    return result;
}

/**
 * @brief Plots the path, the position, the yaw, delta and u of the plant and the two controls of
 * every integrator against time, the path and the plant over the reference. The yaw is unwrapped
 * along the run (see unwrappedYawsOf()). Every curve keeps its color across the eight subplots, so
 * that one legend across the top of the figure covers them all.
 */
auto plotClosedLoop(const std::string& title, const ClosedLoop<double>& loop) -> void {
    std::vector<double> reference_xs, reference_ys, reference_deltas, reference_us;
    const std::vector<double> reference_yaws{unwrappedYawsOf(loop.simultaneous_points)};
    for (const ModelState<double>& reference : loop.simultaneous_points) {
        reference_xs.push_back(reference.x());
        reference_ys.push_back(reference.y());
        reference_deltas.push_back(reference.delta());
        reference_us.push_back(reference.u());
    }
    const std::array<float, 4> reference_color{matplot::default_color(0)};
    const std::array<float, 4> last_reference_color{matplot::default_color(1)};
    const std::array<std::array<float, 4>, kIntegrateModes.size()> mode_colors{
        matplot::default_color(2), matplot::default_color(4)
    };

    matplot::figure_handle fig = createFigureHandle();
    fig->title(title);
    std::vector<matplot::axes_handle> axes = createAxesHandles(fig);
    for (std::size_t i{1}; i < axes.size(); ++i) {
        axes[i]->xlim({loop.ts.front(), loop.ts.back()});
    }
    axes[0]->plot(reference_xs, reference_ys, "-")->line_width(2.0).color(reference_color);
    axes[0]
        ->plot(
            std::vector<double>{reference_xs.back()}, std::vector<double>{reference_ys.back()}, "o"
        )
        ->line_width(2.0)
        .color(last_reference_color);
    axes[1]->plot(loop.ts, reference_xs, "-")->line_width(2.0).color(reference_color);
    axes[2]->plot(loop.ts, reference_ys, "-")->line_width(2.0).color(reference_color);
    axes[3]->plot(loop.ts, reference_yaws, "-")->line_width(2.0).color(reference_color);
    axes[4]->plot(loop.ts, reference_deltas, "-")->line_width(2.0).color(reference_color);
    axes[5]->plot(loop.ts, reference_us, "-")->line_width(2.0).color(reference_color);
    const std::array<const char*, kIntegrateModes.size()> line_specs{":", "--"};
    for (const IntegrateMode mode : kIntegrateModes) {
        std::vector<ModelState<double>> states;
        std::vector<double> xs, ys, deltas, us, accels, omegas;
        for (const Sample<double>& sample : loop.trace(mode)) {
            states.push_back(sample.state);
            xs.push_back(sample.state.x());
            ys.push_back(sample.state.y());
            deltas.push_back(sample.state.delta());
            us.push_back(sample.state.u());
            accels.push_back(sample.control.a());
            omegas.push_back(sample.control.omega());
        }
        const std::vector<double> yaws{unwrappedYawsOf(states)};
        const char* line_spec{line_specs[static_cast<std::size_t>(mode)]};
        const std::array<float, 4>& color{mode_colors[static_cast<std::size_t>(mode)]};
        axes[0]->plot(xs, ys, line_spec)->line_width(2.0).color(color);
        axes[1]->plot(loop.ts, xs, line_spec)->line_width(2.0).color(color);
        axes[2]->plot(loop.ts, ys, line_spec)->line_width(2.0).color(color);
        axes[3]->plot(loop.ts, yaws, line_spec)->line_width(2.0).color(color);
        axes[4]->plot(loop.ts, deltas, line_spec)->line_width(2.0).color(color);
        axes[5]->plot(loop.ts, us, line_spec)->line_width(2.0).color(color);
        axes[6]->plot(loop.ts, accels, line_spec)->line_width(2.0).color(color);
        axes[7]->plot(loop.ts, omegas, line_spec)->line_width(2.0).color(color);
    }
    axes[0]->axis(matplot::equal);

    // A matplot figure has no legend of its own, so the legend gets an axes to itself: a strip
    // across the top whose limits keep its curves out of sight, so that only their keys show.
    const matplot::axes_handle key{fig->add_axes({0.05F, 0.935F, 0.9F, 0.03F})};
    key->hold(matplot::on);
    const std::vector<double> out_of_sight{0.0, 1.0};
    key->plot(out_of_sight, out_of_sight, "-")->line_width(2.0).color(reference_color);
    key->plot(out_of_sight, out_of_sight, "o")->line_width(2.0).color(last_reference_color);
    for (const IntegrateMode mode : kIntegrateModes) {
        const auto m{static_cast<std::size_t>(mode)};
        key->plot(out_of_sight, out_of_sight, line_specs[m])->line_width(2.0).color(mode_colors[m]);
    }
    key->xlim({2.0, 3.0});
    key->ylim({2.0, 3.0});
    key->box(false);
    key->x_axis().visible(false);
    key->y_axis().visible(false);
    key->legend({"reference", "last reference", "forward Euler", "Runge–Kutta"});
    key->legend()->num_columns(kIntegrateModes.size() + 2);
    key->legend()->box(false);
    key->legend()->location(matplot::legend::general_alignment::center);
    key->legend()->font_size(12.0);
    fig->show();
}

} // namespace

TEST_CASE_TEMPLATE("ConstructorKeepsTheModelAndTheWeights", T, float, double) {
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    // The controller has no geometry or bounds of its own, so model() has to hand back the very
    // model it was built with.
    const KinematicsModel<T>& model{controller.model()};
    CHECK_EQ(model.front_wheelbase(), kFrontWheelbase<T>);
    CHECK_EQ(model.rear_wheelbase(), kRearWheelbase<T>);
    CHECK_EQ(model.control_lower_bound(), ModelControl<T>{kALo<T>, kOmegaLo<T>});
    CHECK_EQ(model.control_upper_bound(), ModelControl<T>{kAUp<T>, kOmegaUp<T>});
    // No two weights agree, so a shuffle cannot pass.
    CHECK(std::ranges::equal(controller.weights(), kWeights<T>));
}

TEST_CASE_TEMPLATE("ControllerSerializationRoundtrip", T, float, double) {
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    auto [data, in, out] = zpp::bits::data_in_out();
    REQUIRE(out(controller).code == std::errc{});
    // A default constructed controller has unit weights and a unit, unbounded model, neither of
    // which agrees with the original, so every field checked below has to have come through the
    // archive.
    Controller<T> restored{};
    REQUIRE(in(restored).code == std::errc{});
    CHECK_EQ(restored.model().front_wheelbase(), kFrontWheelbase<T>);
    CHECK_EQ(restored.model().rear_wheelbase(), kRearWheelbase<T>);
    CHECK_EQ(restored.model().control_lower_bound(), ModelControl<T>{kALo<T>, kOmegaLo<T>});
    CHECK_EQ(restored.model().control_upper_bound(), ModelControl<T>{kAUp<T>, kOmegaUp<T>});
    CHECK(std::ranges::equal(restored.weights(), kWeights<T>));
    // Same arithmetic along the same code path, so the restored controller has to reproduce the
    // cost and the controls of the original to within roundoff: the calls are inlined separately,
    // and the compiler may fuse them differently.
    const auto [state, control] = startOf<T>();
    CHECK_EQ(
        restored.cost(state, targetOf<T>(), kHorizon<T>, control),
        doctest::Approx(controller.cost(state, targetOf<T>(), kHorizon<T>, control))
            .epsilon(roundoffTolerance<T>())
    );
    CHECK_LE(
        scaledDistanceOf(
            restored.control(state, targetOf<T>(), kHorizon<T>),
            controller.control(state, targetOf<T>(), kHorizon<T>)
        ),
        minimizerTolerance<T>()
    );
}

TEST_CASE_TEMPLATE("CostIsHalfTheWeightedSumOfTheResiduals", T, float, double) {
    // The residuals are spelled out here once more, straight from the formulas documented with
    // KinematicsFlowController, the heading in std::complex. The two sides arrange the arithmetic
    // differently and round differently.
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    const ModelState<T> target{targetOf<T>()};
    const T tau{kHorizon<T>};
    const T L{kWheelbase<T>};
    const T lr{kRearWheelbase<T>};
    const T kTwo{static_cast<T>(2.0)};
    const T kSix{static_cast<T>(6.0)};
    const std::complex<T> i{static_cast<T>(0.0), static_cast<T>(1.0)};
    for (const auto& [state, control] : samplesOf<T>()) {
        const T s{state.sin_yaw()};
        const T c{state.cos_yaw()};
        const T tan_delta{std::tan(state.delta())};
        const T sec2_delta{
            static_cast<T>(1.0) / (std::cos(state.delta()) * std::cos(state.delta()))
        };
        const T r{state.u() * tan_delta / L};
        const T v{lr * r};
        const T r_dot{(control.a() * tan_delta + state.u() * control.omega() * sec2_delta) / L};
        const T v_dot{lr * r_dot};
        const T rx{
            state.x() - target.x() + tau * (state.u() * c - v * s) +
            tau * tau / kTwo * (control.a() * c - v_dot * s - r * (state.u() * s + v * c)) +
            tau * tau * tau / kSix *
                (-r * r * (state.u() * c - v * s) - kTwo * r * (control.a() * s + v_dot * c) -
                 r_dot * (state.u() * s + v * c))
        };
        const T ry{
            state.y() - target.y() + tau * (state.u() * s + v * c) +
            tau * tau / kTwo * (control.a() * s + v_dot * c + r * (state.u() * c - v * s)) +
            tau * tau * tau / kSix *
                (-r * r * (state.u() * s + v * c) + kTwo * r * (control.a() * c - v_dot * s) +
                 r_dot * (state.u() * c - v * s))
        };
        const std::complex<T> z{state.cos_yaw(), state.sin_yaw()};
        const std::complex<T> rz{
            z - std::complex<T>{target.cos_yaw(), target.sin_yaw()} + tau * r * i * z +
            tau * tau / kTwo * (r_dot * i - r * r) * z
        };
        const T ru{state.u() + tau * control.a() - target.u()};
        const T rdelta{state.delta() + tau * control.omega() - target.delta()};
        const T expected{
            (kWeights<T>[0] * (rx * rx + ry * ry) / (L * L) + kWeights<T>[1] * std::norm(rz) +
             kWeights<T>[2] * (tau * ru / L) * (tau * ru / L) + kWeights<T>[3] * rdelta * rdelta) /
            kTwo
        };
        CHECK_EQ(
            controller.cost(state, target, tau, control),
            doctest::Approx(expected).epsilon(derivativeTolerance<T>())
        );
        // The controls default to zero, and controls beyond the bounds weigh as the bounds they
        // are clamped to, which the cost of the controls handed in unclamped would be far off.
        CHECK_EQ(
            controller.cost(state, target, tau),
            doctest::Approx(controller.cost(state, target, tau, ModelControl<T>{}))
                .epsilon(roundoffTolerance<T>())
        );
        CHECK_EQ(
            controller.cost(
                state, target, tau, ModelControl<T>{static_cast<T>(50.0), static_cast<T>(-7.0)}
            ),
            doctest::Approx(
                controller.cost(state, target, tau, ModelControl<T>{kAUp<T>, kOmegaLo<T>})
            )
                .epsilon(roundoffTolerance<T>())
        );
    }
}

TEST_CASE_TEMPLATE("PredictionIsExactUnderAConstantAcceleration", T, float, double) {
    // Along a straight line under a constant acceleration the vehicle moves by a polynomial of
    // degree two in time, which the prediction takes in exactly, so every residual against where
    // the vehicle gets to vanishes. A target a centimetre off sets the scale the cost is held to.
    constexpr T kTau{static_cast<T>(0.6)};
    const Controller<T> controller{controllerOf<T>(unboundedModel<T>())};
    const T x{static_cast<T>(1.0)};
    const T y{static_cast<T>(-0.5)};
    const T yaw{static_cast<T>(0.4)};
    const T u{static_cast<T>(6.0)};
    const T a{static_cast<T>(1.5)};
    const ModelState<T> state{stateOf<T>(x, y, yaw, u, static_cast<T>(0.0))};
    const ModelControl<T> control{a, static_cast<T>(0.0)};
    const T distance{u * kTau + a * kTau * kTau / static_cast<T>(2.0)};
    const ModelState<T> target{stateOf<T>(
        x + distance * std::cos(yaw), y + distance * std::sin(yaw), yaw, u + a * kTau,
        static_cast<T>(0.0)
    )};
    ModelState<T> off{target};
    off.x() += static_cast<T>(0.01);
    const T off_cost{controller.cost(state, off, kTau, control)};
    REQUIRE_GT(off_cost, static_cast<T>(0.0));
    CHECK_LE(controller.cost(state, target, kTau, control), roundoffTolerance<T>() * off_cost);
}

TEST_CASE_TEMPLATE("PredictionErrorIsOfFourthOrderOnAConstantTurn", T, float, double) {
    // With both controls at zero the prediction is exact through tau^3, so along a constant turn
    // the position residual against where the vehicle gets to is of fourth order in the horizon:
    // halving the horizon divides it by sixteen. The target keeps u and delta, which leaves their
    // residuals at zero whatever they weigh, and the heading is not weighed, so the cost is half
    // the position residual squared over L^2.
    const Controller<T> controller{controllerOf<T>(
        unboundedModel<T>(),
        {static_cast<T>(1.0), static_cast<T>(0.0), static_cast<T>(1.0), static_cast<T>(1.0)}
    )};
    const T yaw{static_cast<T>(0.3)};
    const T delta{static_cast<T>(0.12)};
    const T u{static_cast<T>(8.0)};
    const T r{u * std::tan(delta) / kWheelbase<T>};
    const T v{kRearWheelbase<T> * r};
    const ModelState<T> state{stateOf<T>(static_cast<T>(0.0), static_cast<T>(0.0), yaw, u, delta)};
    const auto residual = [&](T tau) -> T {
        const T end_yaw{yaw + r * tau};
        const ModelState<T> target{stateOf<T>(
            (u * (std::sin(end_yaw) - std::sin(yaw)) + v * (std::cos(end_yaw) - std::cos(yaw))) / r,
            (v * (std::sin(end_yaw) - std::sin(yaw)) - u * (std::cos(end_yaw) - std::cos(yaw))) / r,
            end_yaw, u, delta
        )};
        return kWheelbase<T> * std::sqrt(static_cast<T>(2.0) * controller.cost(state, target, tau));
    };
    const T ratio{residual(static_cast<T>(0.8)) / residual(static_cast<T>(0.4))};
    CHECK_GT(ratio, static_cast<T>(15.0));
    CHECK_LT(ratio, static_cast<T>(17.0));
}

TEST_CASE_TEMPLATE("HeadingPredictionErrorIsOfThirdOrderOnAConstantTurn", T, float, double) {
    // The heading is predicted to tau^2 alone, so along a constant turn its residual against the
    // heading the vehicle gets to is of third order in the horizon, about (tau r)^3 / 6: halving
    // the horizon divides it by eight. The target keeps u and delta, which leaves their residuals
    // at zero whatever they weigh, and the position is not weighed, so the cost is half the
    // heading residual squared.
    const Controller<T> controller{controllerOf<T>(
        unboundedModel<T>(),
        {static_cast<T>(0.0), static_cast<T>(1.0), static_cast<T>(1.0), static_cast<T>(1.0)}
    )};
    const T yaw{static_cast<T>(0.3)};
    const T delta{static_cast<T>(0.12)};
    const T u{static_cast<T>(8.0)};
    const T r{u * std::tan(delta) / kWheelbase<T>};
    const ModelState<T> state{stateOf<T>(static_cast<T>(0.0), static_cast<T>(0.0), yaw, u, delta)};
    const auto residual = [&](T tau) -> T {
        const ModelState<T> target{
            stateOf<T>(static_cast<T>(0.0), static_cast<T>(0.0), yaw + r * tau, u, delta)
        };
        return std::sqrt(static_cast<T>(2.0) * controller.cost(state, target, tau));
    };
    const T coarse_tau{static_cast<T>(0.8)};
    const T coarse{residual(coarse_tau)};
    CHECK_EQ(
        coarse,
        doctest::Approx(r * r * r * coarse_tau * coarse_tau * coarse_tau / static_cast<T>(6.0))
            .epsilon(0.01)
    );
    const T ratio{coarse / residual(coarse_tau * static_cast<T>(0.5))};
    CHECK_GT(ratio, static_cast<T>(7.5));
    CHECK_LT(ratio, static_cast<T>(8.5));
}

TEST_CASE_TEMPLATE("ControlMinimizesTheCost", T, float, double) {
    // J is quadratic in the controls, J(u) = J(0) + g^T u + u^T H u / 2, so central differences of
    // cost() recover g and H up to rounding whatever the steps, through a controller without
    // bounds, which clamps nothing. The acceleration enters the residuals only through powers of
    // tau, so the cost hardly moves with it and its step has to be all the wider. Minimizing that
    // quadratic over every face of the box of the bounds, each control free or on either of its
    // bounds, and keeping the best of the feasible ones gives the minimizer over the box, which
    // control() has to land on from where it starts. The problems put none, one and both of the
    // controls on a bound (see targetsOf()), which the counts at the end require, and three of them
    // take the method through freeing a bound it held (see problemsOf()).
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    const Controller<T> unbounded{controllerOf<T>(unboundedModel<T>())};
    const ModelControl<T> a_step{static_cast<T>(10.0), static_cast<T>(0.0)};
    const ModelControl<T> omega_step{static_cast<T>(0.0), static_cast<T>(1.0)};
    constexpr T kFree{std::numeric_limits<T>::quiet_NaN()};
    const T tolerance{minimizerTolerance<T>()};
    std::array<std::size_t, 3> counts{};
    for (const auto& [state, target, initial_control] : problemsOf<T>()) {
        const auto cost = [&](const ModelControl<T>& u) -> T {
            return unbounded.cost(state, target, kHorizon<T>, u);
        };
        const ModelControl<T> zero{};
        const T g_a{derivativeOf(cost, zero, a_step) / a_step.a()};
        const T g_omega{derivativeOf(cost, zero, omega_step) / omega_step.omega()};
        const T h_aa{
            (derivativeOf(cost, a_step, a_step) - derivativeOf(cost, -a_step, a_step)) /
            (static_cast<T>(2.0) * a_step.a() * a_step.a())
        };
        const T h_omega_omega{
            (derivativeOf(cost, omega_step, omega_step) -
             derivativeOf(cost, -omega_step, omega_step)) /
            (static_cast<T>(2.0) * omega_step.omega() * omega_step.omega())
        };
        const T h_a_omega{
            (derivativeOf(cost, omega_step, a_step) - derivativeOf(cost, -omega_step, a_step)) /
            (static_cast<T>(2.0) * a_step.a() * omega_step.omega())
        };
        ModelControl<T> best{};
        T best_q{std::numeric_limits<T>::infinity()};
        for (const T a_face : {kFree, kALo<T>, kAUp<T>}) {
            for (const T omega_face : {kFree, kOmegaLo<T>, kOmegaUp<T>}) {
                // A free control lands where q is least on the face, given the other control.
                const bool a_free{std::isnan(a_face)};
                const bool omega_free{std::isnan(omega_face)};
                const T det{h_aa * h_omega_omega - h_a_omega * h_a_omega};
                const T a{
                    !a_free      ? a_face
                    : omega_free ? (h_a_omega * g_omega - h_omega_omega * g_a) / det
                                 : -(g_a + h_a_omega * omega_face) / h_aa
                };
                const T omega{
                    !omega_free ? omega_face
                    : a_free    ? (h_a_omega * g_a - h_aa * g_omega) / det
                                : -(g_omega + h_a_omega * a_face) / h_omega_omega
                };
                if (isWithinBounds(ModelControl<T>{a, omega})) {
                    const T q{
                        g_a * a + g_omega * omega +
                        (h_aa * a * a + static_cast<T>(2.0) * h_a_omega * a * omega +
                         h_omega_omega * omega * omega) /
                            static_cast<T>(2.0)
                    };
                    if (q < best_q) {
                        best_q = q;
                        best = ModelControl<T>{a, omega};
                    }
                }
            }
        }
        const ModelControl<T> minimizer{
            controller.control(state, target, kHorizon<T>, initial_control)
        };
        CHECK(isWithinBounds(minimizer));
        CHECK_LE(scaledDistanceOf(minimizer, best), tolerance);
        // The multipliers of the bounds have the signs of the KKT conditions: the gradient
        // vanishes along a free control and points into the box along a held one. It is
        // taken through the controller without bounds, whose cost goes on past them.
        const T at_a{derivativeOf(cost, minimizer, a_step) / a_step.a()};
        const T at_omega{derivativeOf(cost, minimizer, omega_step) / omega_step.omega()};
        // The gradient in units of the cost over the widths of the bounds, against that at
        // zero, which the minimizers here lie well away from.
        const T scale{std::max(
            std::abs(g_a) * (kAUp<T> - kALo<T>), std::abs(g_omega) * (kOmegaUp<T> - kOmegaLo<T>)
        )};
        const T a_slack{tolerance * scale / (kAUp<T> - kALo<T>)};
        const T omega_slack{tolerance * scale / (kOmegaUp<T> - kOmegaLo<T>)};
        if (minimizer.a() == kALo<T>) {
            CHECK_GE(at_a, -a_slack);
        } else if (minimizer.a() == kAUp<T>) {
            CHECK_LE(at_a, a_slack);
        } else {
            CHECK_LE(std::abs(at_a), a_slack);
        }
        if (minimizer.omega() == kOmegaLo<T>) {
            CHECK_GE(at_omega, -omega_slack);
        } else if (minimizer.omega() == kOmegaUp<T>) {
            CHECK_LE(at_omega, omega_slack);
        } else {
            CHECK_LE(std::abs(at_omega), omega_slack);
        }
        const std::size_t held{
            static_cast<std::size_t>(minimizer.a() == kALo<T> || minimizer.a() == kAUp<T>) +
            static_cast<std::size_t>(
                minimizer.omega() == kOmegaLo<T> || minimizer.omega() == kOmegaUp<T>
            )
        };
        ++counts.at(held);
        // Without bounds the minimizer is where the gradient vanishes.
        const ModelControl<T> free{unbounded.control(state, target, kHorizon<T>, initial_control)};
        CHECK_LE(std::abs(derivativeOf(cost, free, a_step) / a_step.a()), a_slack);
        CHECK_LE(std::abs(derivativeOf(cost, free, omega_step) / omega_step.omega()), omega_slack);
    }
    CHECK_GT(counts.at(0), 0);
    CHECK_GT(counts.at(1), 0);
    CHECK_GT(counts.at(2), 0);
}

TEST_CASE_TEMPLATE("ControlIgnoresTheInitialControl", T, float, double) {
    // J is quadratic in the controls, so the Gauss-Newton step lands on the minimizer from
    // wherever it starts: inside the bounds, on them or beyond them, which control() clamps first.
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    for (const auto& [state, target, initial_control] : problemsOf<T>()) {
        const ModelControl<T> expected{
            controller.control(state, target, kHorizon<T>, initial_control)
        };
        for (const ModelControl<T>& start :
             {ModelControl<T>{}, ModelControl<T>{static_cast<T>(1.2), static_cast<T>(-0.05)},
              ModelControl<T>{kALo<T>, kOmegaUp<T>},
              ModelControl<T>{static_cast<T>(50.0), static_cast<T>(-7.0)},
              ModelControl<T>{static_cast<T>(-20.0), static_cast<T>(3.0)}}) {
            CHECK_LE(
                scaledDistanceOf(controller.control(state, target, kHorizon<T>, start), expected),
                minimizerTolerance<T>()
            );
        }
    }
}

TEST_CASE_TEMPLATE("ControlStaysWithinTheBounds", T, float, double) {
    // A target far out of reach puts the minimizer without bounds far outside the box, which is
    // required first, or the checks below would hold trivially. Whatever the initial control,
    // inside the bounds or beyond them, the controls come out inside, and a controller without
    // bounds hands back that minimizer whatever it starts from, as finite as the state.
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    const Controller<T> unbounded{controllerOf<T>(unboundedModel<T>())};
    const ModelState<T> distant{distantOf<T>()};
    for (const auto& [state, control] : samplesOf<T>()) {
        const ModelControl<T> free{unbounded.control(state, distant, kHorizon<T>)};
        REQUIRE(std::isfinite(free.a()));
        REQUIRE(std::isfinite(free.omega()));
        REQUIRE_FALSE(isWithinBounds(free));
        for (const ModelControl<T>& initial_control :
             {ModelControl<T>{}, control,
              ModelControl<T>{static_cast<T>(50.0), static_cast<T>(-7.0)},
              ModelControl<T>{static_cast<T>(-20.0), static_cast<T>(3.0)}}) {
            const ModelControl<T> bounded{
                controller.control(state, distant, kHorizon<T>, initial_control)
            };
            CHECK(isWithinBounds(bounded));
            CHECK(isSaturated(bounded));
            CHECK_LE(
                scaledDistanceOf(
                    unbounded.control(state, distant, kHorizon<T>, initial_control), free
                ),
                minimizerTolerance<T>()
            );
        }
    }
}

TEST_CASE_TEMPLATE("CostAndControlAreInvariantUnderRigidMotions", T, float, double) {
    // One weight covers x and y together, and one both fields of the heading, so turning the state
    // and the target together about the origin and shifting them together moves neither the cost
    // nor the controls that minimize it. The turn multiplies both headings by the same unit
    // complex number.
    const Controller<T> controller{controllerOf<T>(boundedModel<T>())};
    const T angle{static_cast<T>(0.7)};
    const T shift_x{static_cast<T>(5.0)};
    const T shift_y{static_cast<T>(-3.0)};
    const auto moved = [&](ModelState<T> state) -> ModelState<T> {
        const T x{std::cos(angle) * state.x() - std::sin(angle) * state.y() + shift_x};
        const T y{std::sin(angle) * state.x() + std::cos(angle) * state.y() + shift_y};
        const T cos_yaw{std::cos(angle) * state.cos_yaw() - std::sin(angle) * state.sin_yaw()};
        const T sin_yaw{std::sin(angle) * state.cos_yaw() + std::cos(angle) * state.sin_yaw()};
        state.x() = x;
        state.y() = y;
        state.sin_yaw() = sin_yaw;
        state.cos_yaw() = cos_yaw;
        return state;
    };
    for (const auto& [state, control] : samplesOf<T>()) {
        for (const ModelState<T>& target : targetsOf(state)) {
            CHECK_EQ(
                controller.cost(moved(state), moved(target), kHorizon<T>, control),
                doctest::Approx(controller.cost(state, target, kHorizon<T>, control))
                    .epsilon(derivativeTolerance<T>())
            );
            CHECK_LE(
                scaledDistanceOf(
                    controller.control(moved(state), moved(target), kHorizon<T>),
                    controller.control(state, target, kHorizon<T>)
                ),
                minimizerTolerance<T>()
            );
        }
    }
}

TEST_CASE_TEMPLATE("HeadingsMeetTheShortWayAcrossPi", T, float, double) {
    // A heading carries no winding: a target heading a little past pi, whose yaw wraps round to a
    // little above -pi, lies a little to the left of a vehicle heading a little short of pi, and
    // the controller sees it there. The cost is that of the same pair of headings turned back by
    // pi, which come nowhere near the wrap, and the steering rate turns the vehicle left, the
    // short way round, as it does for the turned pair. The position is not weighed, and driving
    // straight at the speed of the target with both controls at zero, nothing but the two headings
    // enters the cost.
    const Controller<T> controller{controllerOf<T>(
        unboundedModel<T>(),
        {static_cast<T>(0.0), static_cast<T>(1.0), static_cast<T>(1.0), static_cast<T>(1.0)}
    )};
    const T pi{std::numbers::pi_v<T>};
    const T gap{static_cast<T>(0.1)};
    const T u{static_cast<T>(8.0)};
    const auto pair_at = [&](T state_yaw, T target_yaw) -> std::pair<ModelState<T>, ModelState<T>> {
        return {
            stateOf<T>(static_cast<T>(0.0), static_cast<T>(0.0), state_yaw, u, static_cast<T>(0.0)),
            stateOf<T>(static_cast<T>(0.0), static_cast<T>(0.0), target_yaw, u, static_cast<T>(0.0))
        };
    };
    const auto [state, target] = pair_at(pi - gap, -pi + gap);
    const auto [turned_state, turned_target] = pair_at(-gap, gap);
    REQUIRE_GT(target.yaw(), -pi);
    REQUIRE_LT(target.yaw(), -pi + static_cast<T>(2.0) * gap);
    const double tolerance{derivativeTolerance<T>()};
    // The headings lie 2 gap apart, whose chord is 2 sin(gap).
    const T chord{static_cast<T>(2.0) * std::sin(gap)};
    CHECK_EQ(
        controller.cost(state, target, kHorizon<T>),
        doctest::Approx(chord * chord / static_cast<T>(2.0)).epsilon(tolerance)
    );
    CHECK_EQ(
        controller.cost(state, target, kHorizon<T>),
        doctest::Approx(controller.cost(turned_state, turned_target, kHorizon<T>))
            .epsilon(tolerance)
    );
    const ModelControl<T> turning{controller.control(state, target, kHorizon<T>)};
    CHECK_GT(turning.omega(), static_cast<T>(0.0));
    CHECK_EQ(
        turning.omega(),
        doctest::Approx(controller.control(turned_state, turned_target, kHorizon<T>).omega())
            .epsilon(tolerance)
    );
}

TEST_CASE_TEMPLATE("FirstOrderConvergenceAlongWaypoints", T, float, double) {
    // Every step looks the horizon ahead along a moving reference (see marchAlong()), so its target
    // is the reference at t_i + tau, never the simultaneous point at t_i. As h shrinks, both
    // integrators close in on the loop whose controls follow the reference continuously, but only
    // to first order in h: the controls come in once per step and are held while the step is
    // taken, which caps the model's rungeKutta() at first order as well. Halving h therefore halves
    // the gap to the next resolution, and the ratio below sits near 2 for both. Every resolution
    // interpolates one and the same reference, its waypoints several times sparser than the
    // coarsest step, so the runs differ in the step alone. The model is unbounded, since a clamp
    // kicking in would kink the loop and blur the order.
    const KinematicsModel<T> model{unboundedModel<T>()};
    const Controller<T> controller{controllerOf<T>(model)};
    constexpr T kDuration{static_cast<T>(4.0)};
    constexpr std::size_t kFineSteps{1280};
    const T fine_h{kDuration / static_cast<T>(kFineSteps)};
    const Reference<T> reference{referenceOf<T>(model, kDuration + kHorizon<T>)};
    const ModelState<T> start{stateOf<T>(
        static_cast<T>(0.5), static_cast<T>(-0.6), static_cast<T>(0.2), static_cast<T>(7.0),
        static_cast<T>(0.02)
    )};
    // The sample a run ends in when every step spans stride fine steps.
    const auto run = [&](IntegrateMode mode, std::size_t stride) -> Sample<T> {
        return marchAlong(
                   mode, controller, start, ModelControl<T>{}, reference,
                   fine_h * static_cast<T>(stride), kFineSteps / stride
        )
            .back();
    };

    for (const IntegrateMode mode : kIntegrateModes) {
        const Sample<T> coarse{run(mode, 4)};
        const Sample<T> medium{run(mode, 2)};
        const Sample<T> fine{run(mode, 1)};
        const T ratio{distanceOf(coarse, medium) / distanceOf(medium, fine)};
        CHECK_GT(ratio, static_cast<T>(1.5));
        CHECK_LT(ratio, static_cast<T>(3.0));
    }
}

TEST_CASE_TEMPLATE("ClosedLoopAlongAReferenceTrajectory", T, float, double) {
    // The reference comes as waypoints at uneven times, ten steps apart on average (see
    // referenceOf()). Every step is measured against its simultaneous point and handed the target
    // the horizon past that one, both interpolated between the waypoints around them, and the
    // controls are sampled at its start and held over it (see marchAlong()). Every run lasts a
    // minute, for --plot-graph to show it settle, and is checked from five to 20 seconds.
    const KinematicsModel<T> model{boundedModel<T>()};
    const Controller<T> controller{controllerOf<T>(model)};
    constexpr std::size_t kNumSteps{6000};
    constexpr std::size_t kSettlingSteps{500};
    constexpr std::size_t kCheckedSteps{2000};
    const T h{kH<T>};
    const Reference<T> reference{
        referenceOf<T>(model, h * static_cast<T>(kNumSteps) + kHorizon<T>)
    };

    SUBCASE("FromOffTheReference") {
        // The vehicle starts off the reference by enough to drive its controls into the bounds.
        // The loop then stays within 20 cm of the simultaneous points for every integrator, within
        // 13.4 cm under forward Euler and 12.2 cm under Runge-Kutta.
        const ModelState<T> start{stateOf<T>(
            static_cast<T>(1.5), static_cast<T>(-2.0), static_cast<T>(0.1), static_cast<T>(5.0),
            static_cast<T>(0.0)
        )};
        const ClosedLoop<T> loop{
            runClosedLoop(controller, start, ModelControl<T>{}, reference, h, kNumSteps)
        };
        for (const IntegrateMode mode : kIntegrateModes) {
            const std::vector<Sample<T>>& trace{loop.trace(mode)};
            CHECK(std::ranges::all_of(trace, [](const Sample<T>& sample) -> bool {
                return isWithinBounds(sample.control);
            }));
            CHECK(std::ranges::any_of(trace, [](const Sample<T>& sample) -> bool {
                return isSaturated(sample.control);
            }));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.2)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting off the reference", loop);
            }
        }
    }

    SUBCASE("FromOnTheReference") {
        // The vehicle starts on the reference, the steering rate the reference starts with as the
        // initial control, so there is no offset to close. The loop then stays within 6 cm of the
        // simultaneous points for every integrator, within 4.9 cm under forward Euler and 3.0 cm
        // under Runge-Kutta. What it leaves is mostly the reference itself: between two waypoints
        // the interpolation cuts the corner of the path they were taken off by up to some 3 cm,
        // and it kinks at every waypoint, neither of which the vehicle can follow exactly.
        const ClosedLoop<T> loop{runClosedLoop(
            controller, reference.ys().front(),
            ModelControl<T>{static_cast<T>(0.0), static_cast<T>(0.12)}, reference, h, kNumSteps
        )};
        for (const IntegrateMode mode : kIntegrateModes) {
            CHECK(std::ranges::all_of(loop.trace(mode), [](const Sample<T>& sample) -> bool {
                return isWithinBounds(sample.control);
            }));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.06)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting on the reference", loop);
            }
        }
    }
}

#if BASJOO_CHECK_PARAMS == 1

TEST_CASE_TEMPLATE("RejectsInvalidArguments", T, float, double) {
    const KinematicsModel<T> model{boundedModel<T>()};
    const Controller<T> controller{controllerOf<T>(model)};
    const auto [start, control] = startOf<T>();
    const ModelState<T> target{targetOf<T>()};
    constexpr T kNaN{std::numeric_limits<T>::quiet_NaN()};
    constexpr T kInfinity{std::numeric_limits<T>::infinity()};
    const auto both_throw = [&](const ModelState<T>& state, T tau, const ModelControl<T>& handed) {
        CHECK_THROWS_AS(
            static_cast<void>(controller.control(state, target, tau, handed)), std::invalid_argument
        );
        CHECK_THROWS_AS(
            static_cast<void>(controller.cost(state, target, tau, handed)), std::invalid_argument
        );
    };

    SUBCASE("ControllerRejectsInvalidWeights") {
        // Every weight has to be finite and non-negative, and the u and delta ones positive, which
        // keeps the Hessian of the cost positive definite. The position and heading ones may be
        // zero.
        for (const std::array<T, 4>& weights :
             {std::array<T, 4>{kNaN, kWeights<T>[1], kWeights<T>[2], kWeights<T>[3]},
              std::array<T, 4>{kWeights<T>[0], kInfinity, kWeights<T>[2], kWeights<T>[3]},
              std::array<T, 4>{kWeights<T>[0], kWeights<T>[1], -kWeights<T>[2], kWeights<T>[3]},
              std::array<T, 4>{-kWeights<T>[0], kWeights<T>[1], kWeights<T>[2], kWeights<T>[3]},
              std::array<T, 4>{kWeights<T>[0], kWeights<T>[1], static_cast<T>(0.0), kWeights<T>[3]},
              std::array<T, 4>{
                  kWeights<T>[0], kWeights<T>[1], kWeights<T>[2], static_cast<T>(0.0)
              }}) {
            CHECK_THROWS_AS(
                static_cast<void>(controllerOf<T>(model, weights)), std::invalid_argument
            );
        }
        CHECK_NOTHROW(
            static_cast<void>(controllerOf<T>(
                model, {static_cast<T>(0.0), static_cast<T>(0.0), kWeights<T>[2], kWeights<T>[3]}
            ))
        );
    }

    SUBCASE("InvalidHorizon") {
        for (const T tau : {static_cast<T>(0.0), -kH<T>, kNaN, kInfinity}) {
            both_throw(start, tau, control);
        }
    }

    SUBCASE("HeadingOffUnitNorm") {
        // The heading of the state has to be a unit complex number, while that of the target is
        // taken as it comes, as an interpolated one is off unit norm.
        ModelState<T> state{start};
        state.cos_yaw() *= static_cast<T>(1.1);
        state.sin_yaw() *= static_cast<T>(1.1);
        both_throw(state, kHorizon<T>, control);
        ModelState<T> scaled{target};
        scaled.cos_yaw() *= static_cast<T>(1.1);
        scaled.sin_yaw() *= static_cast<T>(1.1);
        CHECK_NOTHROW(static_cast<void>(controller.control(start, scaled, kHorizon<T>, control)));
        CHECK_NOTHROW(static_cast<void>(controller.cost(start, scaled, kHorizon<T>, control)));
    }

    SUBCASE("SingularSteeringAngle") {
        // The steering angle is carried by the state, so this is where a steering rate that drove
        // it out of range over an earlier step surfaces.
        ModelState<T> state{start};
        state.delta() = std::numbers::pi_v<T> * static_cast<T>(0.5);
        both_throw(state, kHorizon<T>, control);
    }

    SUBCASE("NonFiniteControl") {
        // Controls beyond the bounds are clamped into them, but a NaN has nowhere to be clamped to.
        for (const ModelControl<T>& handed :
             {ModelControl<T>{kNaN, control.omega()}, ModelControl<T>{control.a(), kNaN},
              ModelControl<T>{kInfinity, control.omega()},
              ModelControl<T>{control.a(), -kInfinity}}) {
            both_throw(start, kHorizon<T>, handed);
        }
    }
}

#endif

} // namespace basjoo::bicycle

auto main(int argc, const char* argv[]) -> int {
    cxxopts::Options options(
        "kinematics_flow_controller_test", "unit test of KinematicsFlowController class"
    );
    options.allow_unrecognised_options(); // doctest reads its own flags from argv below
    options.add_options()(
        "plot-graph", "plot test graph", cxxopts::value<bool>()->default_value("false")
    );
    cxxopts::ParseResult result = options.parse(argc, argv);
    plot_graph = result["plot-graph"].as<bool>();
    doctest::Context context(argc, argv);
    return context.run();
}

/**
 * @file quadrotor/controllers/test_dynamics_flow_controller.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit test of DynamicsFlowController.
 * @version 0.1
 * @date 2026-11-13
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/quadrotor/controllers/dynamics_flow_controller.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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

#include "basjoo/math/dense/mat33.hpp"
#include "basjoo/math/dense/quaternion.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/functions/piecewise_linear_function.hpp"
#include "basjoo/math/integrate_mode.hpp"
#include "basjoo/quadrotor/models/dynamics_model.hpp"

#define DOCTEST_CONFIG_IMPLEMENT
#include "doctest/doctest.h"

namespace {

bool plot_graph{false};

auto createFigureHandle() noexcept -> matplot::figure_handle {
    matplot::figure_handle fig = matplot::figure(true);
    fig->backend()->run_command("unset warnings");
    fig->size(1800, 1800);
    return fig;
}

/**
 * @brief The eighteen subplots of a figure on a 5 x 4 grid, in reading order.
 *
 * The 3D path spans the first two cells of the top row, followed by the position and the attitude
 * errors. The rows below hold the body velocity and its error, the attitude, the angular velocity
 * and the four controls against time, a field per subplot. Every error is taken against the
 * simultaneous point. The labels are gnuplot's enhanced text, in which _ and ^ set subscripts and
 * superscripts.
 */
auto createAxesHandles(matplot::figure_handle& fig) noexcept -> std::vector<matplot::axes_handle> {
    const std::array<const char*, 17> ylabels{
        "log_{10}‖r − r^*‖ [m]",
        "log_{10}∠(q, q^*) [rad]",
        "u [m/s]",
        "v [m/s]",
        "w [m/s]",
        "log_{10}‖v_B − v_B^*‖ [m/s]",
        "q_x",
        "q_y",
        "q_z",
        "q_w",
        "ω_x [rad/s]",
        "ω_y [rad/s]",
        "ω_z [rad/s]",
        "M_x [N·m]",
        "M_y [N·m]",
        "M_z [N·m]",
        "T [N]"
    };
    std::vector<matplot::axes_handle> axes;
    axes.reserve(ylabels.size() + 1);
    axes.emplace_back(fig->add_subplot(5, 4, {0, 1}));
    for (std::size_t i = 0; i < ylabels.size(); ++i) {
        axes.emplace_back(fig->add_subplot(5, 4, i + 2));
    }
    for (const matplot::axes_handle& ax : axes) {
        ax->grid(matplot::on);
        ax->hold(matplot::on);
        ax->font_size(12.0);
        ax->x_axis().label_font_size(12.0);
        ax->y_axis().label_font_size(12.0);
    }
    axes[0]->z_axis().label_font_size(12.0);
    axes[0]->xlabel("x [m]");
    axes[0]->ylabel("y [m]");
    axes[0]->zlabel("z [m]");
    for (std::size_t i = 0; i < ylabels.size(); ++i) {
        axes[i + 1]->xlabel("t [s]");
        axes[i + 1]->ylabel(ylabels[i]);
    }
    return axes;
}

} // namespace

namespace basjoo::quadrotor {

namespace {

using ::basjoo::math::IntegrateMode;
using ::basjoo::math::Mat33;
using ::basjoo::math::Quaternion;
using ::basjoo::math::Vec3;

template <std::floating_point T>
inline constexpr T kMass{static_cast<T>(1.5)};
template <std::floating_point T>
inline constexpr T kInertiaXx{static_cast<T>(0.03)};
template <std::floating_point T>
inline constexpr T kInertiaYy{static_cast<T>(0.035)};
template <std::floating_point T>
inline constexpr T kInertiaZz{static_cast<T>(0.06)};
template <std::floating_point T>
inline constexpr T kGravity{static_cast<T>(9.80665)};
template <std::floating_point T>
inline constexpr T kHoverThrust{kMass<T> * kGravity<T>};
// The body drag of withDrag() and draggedModel(), in N s / m. No two coefficients agree, so that a
// drag term that landed on the wrong axis cannot pass.
template <std::floating_point T>
inline constexpr T kDragXx{static_cast<T>(0.30)};
template <std::floating_point T>
inline constexpr T kDragYy{static_cast<T>(0.20)};
template <std::floating_point T>
inline constexpr T kDragZz{static_cast<T>(0.10)};
// The height of the rotor hubs of withDrag() and draggedModel() above the center of mass, in m,
// which the moment of the drag acts through: 0.57 L0 of the vehicle below, as the x500's 0.058 m
// is 0.54 of its own L0.
template <std::floating_point T>
inline constexpr T kHeight{static_cast<T>(0.08)};
// No two bounds agree, so that a clamp that read the wrong field cannot pass. The thrust bounds
// leave zero out on purpose: an idle thrust above zero is what real rotors deliver.
template <std::floating_point T>
inline constexpr T kTorqueXLo{static_cast<T>(-0.4)};
template <std::floating_point T>
inline constexpr T kTorqueXUp{static_cast<T>(0.5)};
template <std::floating_point T>
inline constexpr T kTorqueYLo{static_cast<T>(-0.3)};
template <std::floating_point T>
inline constexpr T kTorqueYUp{static_cast<T>(0.6)};
template <std::floating_point T>
inline constexpr T kTorqueZLo{static_cast<T>(-0.1)};
template <std::floating_point T>
inline constexpr T kTorqueZUp{static_cast<T>(0.2)};
template <std::floating_point T>
inline constexpr T kThrustLo{static_cast<T>(2.0)};
template <std::floating_point T>
inline constexpr T kThrustUp{static_cast<T>(30.0)};
// The horizon the controller looks ahead over, and so how far past the last step a reference has
// to reach: 2.5 T0 of the vehicle above, whose L0 = sqrt(J_xx / m) comes to 0.141 m and
// T0 = sqrt(L0 / g) to 0.120 s.
template <std::floating_point T>
inline constexpr T kHorizon{static_cast<T>(0.3)};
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
    static_cast<T>(0.1), static_cast<T>(1.5), static_cast<T>(6.5), static_cast<T>(0.2)
};

inline constexpr std::array<IntegrateMode, 2> kIntegrateModes{
    IntegrateMode::FORWARD_EULER, IntegrateMode::RUNGE_KUTTA
};

template <std::floating_point T>
using ModelState = DynamicsModelState<T>;
template <std::floating_point T>
using ModelControl = DynamicsModelControl<T>;
template <std::floating_point T>
using Controller = DynamicsFlowController<T>;
// A reference trajectory: target states at timestamped waypoints, interpolated linearly between.
template <std::floating_point T>
using Reference = ::basjoo::math::PiecewiseLinearFunction<ModelState<T>>;

/**
 * @brief A plant state and the four controls held from it: a case to weigh the cost in, or a
 * sample of a closed loop run, the controls being those the controller picks at the state.
 */
template <std::floating_point T>
struct Sample final {
    ModelState<T> state{};
    ModelControl<T> control{};
};

template <std::floating_point T>
[[nodiscard]] constexpr auto lowerBound() noexcept -> ModelControl<T> {
    return ModelControl<T>{kTorqueXLo<T>, kTorqueYLo<T>, kTorqueZLo<T>, kThrustLo<T>};
}

template <std::floating_point T>
[[nodiscard]] constexpr auto upperBound() noexcept -> ModelControl<T> {
    return ModelControl<T>{kTorqueXUp<T>, kTorqueYUp<T>, kTorqueZUp<T>, kThrustUp<T>};
}

/**
 * @brief Hover thrust without torques, the control a closed loop that starts off the reference
 * starts from.
 */
template <std::floating_point T>
[[nodiscard]] constexpr auto hoverControl() noexcept -> ModelControl<T> {
    return ModelControl<T>{
        static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.0), kHoverThrust<T>
    };
}

template <std::floating_point T>
[[nodiscard]] auto boundedModel() -> DynamicsModel<T> {
    return DynamicsModel<T>{
        kMass<T>,        static_cast<T>(0.0), kInertiaXx<T>,       kInertiaYy<T>,
        kInertiaZz<T>,   static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.0),
        lowerBound<T>(), upperBound<T>()
    };
}

template <std::floating_point T>
[[nodiscard]] auto unboundedModel() -> DynamicsModel<T> {
    return DynamicsModel<T>{
        kMass<T>, static_cast<T>(0.0), kInertiaXx<T>, kInertiaYy<T>, kInertiaZz<T>
    };
}

/**
 * @brief The given model meeting the body drag kDragXx, kDragYy and kDragZz at its rotor hubs,
 * kHeight above the center of mass, its bounds kept.
 */
template <std::floating_point T>
[[nodiscard]] auto withDrag(const DynamicsModel<T>& model) -> DynamicsModel<T> {
    return DynamicsModel<T>{
        model.mass(),
        kHeight<T>,
        model.inertia_xx(),
        model.inertia_yy(),
        model.inertia_zz(),
        kDragXx<T>,
        kDragYy<T>,
        kDragZz<T>,
        model.control_lower_bound(),
        model.control_upper_bound(),
        model.gravity()
    };
}

template <std::floating_point T>
[[nodiscard]] auto draggedModel() -> DynamicsModel<T> {
    return withDrag(boundedModel<T>());
}

/**
 * @brief The given model with its bounds dropped, which cost() then clamps nothing at, its drag
 * kept.
 */
template <std::floating_point T>
[[nodiscard]] auto withoutBounds(const DynamicsModel<T>& model) -> DynamicsModel<T> {
    return DynamicsModel<T>{
        model.mass(),
        model.height(),
        model.inertia_xx(),
        model.inertia_yy(),
        model.inertia_zz(),
        model.drag_xx(),
        model.drag_yy(),
        model.drag_zz(),
        ModelControl<T>{-std::numeric_limits<T>::infinity()},
        ModelControl<T>{std::numeric_limits<T>::infinity()},
        model.gravity()
    };
}

/**
 * @brief The body drag of draggedModel() per unit mass, K = D / m in 1 / s, which the references
 * under drag are worked out with.
 */
[[nodiscard]] auto dragPerUnitMass() -> Vec3<double> {
    return Vec3<double>{
        kDragXx<double> / kMass<double>, kDragYy<double> / kMass<double>,
        kDragZz<double> / kMass<double>
    };
}

template <std::floating_point T>
[[nodiscard]] auto controllerOf(
    const DynamicsModel<T>& model,
    const std::type_identity_t<std::array<T, 4>>& weights = kWeights<T>
) -> Controller<T> {
    return Controller<T>{model, std::span<const T, 4>{weights}};
}

/**
 * @brief A vector of the scenario precision from double constants, so that the scenarios below
 * read as their numbers.
 */
template <std::floating_point T>
[[nodiscard]] auto makeVec3(double x, double y, double z) noexcept -> Vec3<T> {
    return Vec3<T>{static_cast<T>(x), static_cast<T>(y), static_cast<T>(z)};
}

/**
 * @brief The attitude of REP-103's roll, pitch and yaw, of the scenario precision.
 */
template <std::floating_point T>
[[nodiscard]] auto attitudeFromRpy(double roll, double pitch, double yaw) noexcept
    -> Quaternion<T> {
    return Quaternion<T>::fromRpy(static_cast<T>(roll), static_cast<T>(pitch), static_cast<T>(yaw));
}

/**
 * @brief Builds a state from, and takes it apart into, the vectors of physical space it is made of.
 *
 * The controller takes its attitude as four flat scalars, while the scenarios below are written in
 * terms of positions, velocities, attitudes and angular velocities. math::Quaternion and math::Vec3
 * are an implementation of their own of the rotations the controller writes out field by field,
 * which makes them the yardstick the controller is held to.
 */
template <std::floating_point T>
[[nodiscard]] auto stateOf(
    const Vec3<T>& position, const Vec3<T>& velocity, const Quaternion<T>& attitude,
    const Vec3<T>& omega
) noexcept -> ModelState<T> {
    return ModelState<T>{position.x(), position.y(), position.z(), velocity.x(), velocity.y(),
                         velocity.z(), attitude.x(), attitude.y(), attitude.z(), attitude.w(),
                         omega.x(),    omega.y(),    omega.z()};
}

template <std::floating_point T>
[[nodiscard]] auto positionOf(const ModelState<T>& state) noexcept -> Vec3<T> {
    return Vec3<T>{state.x(), state.y(), state.z()};
}

template <std::floating_point T>
[[nodiscard]] auto velocityOf(const ModelState<T>& state) noexcept -> Vec3<T> {
    return Vec3<T>{state.u(), state.v(), state.w()};
}

template <std::floating_point T>
[[nodiscard]] auto attitudeOf(const ModelState<T>& state) noexcept -> Quaternion<T> {
    return Quaternion<T>{state.qx(), state.qy(), state.qz(), state.qw()};
}

template <std::floating_point T>
[[nodiscard]] auto omegaOf(const ModelState<T>& state) noexcept -> Vec3<T> {
    return Vec3<T>{state.omega_x(), state.omega_y(), state.omega_z()};
}

/**
 * @brief A vehicle climbing through a banked turn, every control inside the bounds and off zero.
 */
template <std::floating_point T>
[[nodiscard]] auto startOf() -> Sample<T> {
    return Sample<T>{
        stateOf(
            makeVec3<T>(0.4, -0.3, 2.0), makeVec3<T>(1.2, -0.7, 0.4),
            attitudeFromRpy<T>(0.3, -0.2, 0.7), makeVec3<T>(0.6, -0.9, 0.5)
        ),
        ModelControl<T>{
            static_cast<T>(0.05), static_cast<T>(-0.08), static_cast<T>(0.03),
            static_cast<T>(1.3) * kHoverThrust<T>
        }
    };
}

/**
 * @brief A target ahead of startOf(), off by enough in every residual that the controls the cost
 * is least at lie far from those of startOf().
 */
template <std::floating_point T>
[[nodiscard]] auto targetOf() -> ModelState<T> {
    return stateOf(
        makeVec3<T>(1.1, 0.2, 2.4), makeVec3<T>(1.5, 0.1, -0.2), attitudeFromRpy<T>(0.1, 0.05, 0.6),
        makeVec3<T>(0.1, 0.2, -0.1)
    );
}

/**
 * @brief A target far out of reach of every state below, which drives every control into one of
 * its bounds.
 */
template <std::floating_point T>
[[nodiscard]] auto distantOf() -> ModelState<T> {
    return stateOf(
        makeVec3<T>(40.0, -30.0, 20.0), makeVec3<T>(10.0, -8.0, 5.0),
        attitudeFromRpy<T>(-1.0, 0.8, 2.0), makeVec3<T>(-3.0, 2.0, 4.0)
    );
}

/**
 * @brief Climbing through a banked turn, sinking backwards rolled the other way, and pitched
 * forward while yawing fast, each with all four controls inside the bounds.
 */
template <std::floating_point T>
[[nodiscard]] auto samplesOf() -> std::array<Sample<T>, 3> {
    return {
        startOf<T>(),
        Sample<T>{
            stateOf(
                makeVec3<T>(3.0, -2.0, 1.0), makeVec3<T>(-0.8, 1.1, -0.3),
                attitudeFromRpy<T>(-0.4, 0.25, -1.1), makeVec3<T>(-0.7, 0.4, -0.3)
            ),
            ModelControl<T>{
                static_cast<T>(-0.12), static_cast<T>(0.2), static_cast<T>(-0.05),
                static_cast<T>(0.9) * kHoverThrust<T>
            }
        },
        Sample<T>{
            stateOf(
                makeVec3<T>(-1.0, 4.0, 5.0), makeVec3<T>(0.3, 0.2, 1.5),
                attitudeFromRpy<T>(0.1, 0.5, 2.5), makeVec3<T>(0.2, -0.3, 1.1)
            ),
            ModelControl<T>{
                static_cast<T>(0.3), static_cast<T>(-0.2), static_cast<T>(0.15),
                static_cast<T>(1.6) * kHoverThrust<T>
            }
        }
    };
}

/**
 * @brief A state, a target to minimize the cost against and the controls to start from.
 */
template <std::floating_point T>
struct Problem final {
    ModelState<T> state{};
    ModelState<T> target{};
    ModelControl<T> initial_control{};
};

/**
 * @brief Two problems in which a full Gauss-Newton step raises the cost, the first for
 * boundedModel(), the second for draggedModel(), with kWeights and kHorizon.
 *
 * Far off its target and turning fast, either vehicle meets residuals large enough that the step
 * to the minimizer of the quadratic model overshoots: from the initial control, the full step
 * raises J from 16.48 to 26.49 for the first and from 21.40 to 35.67 for the second, by 61 and
 * 67 %, while the exact line search lowers it to 15.28 and 18.61. They were found by a random
 * search with a fixed seed, their attitudes normalized in double.
 */
template <std::floating_point T>
[[nodiscard]] auto overshootingProblemsOf() -> std::array<Problem<T>, 2> {
    const auto state_of = [](const std::array<double, 13>& fields) -> ModelState<T> {
        ModelState<T> state{};
        for (std::size_t i{0}; i < fields.size(); ++i) {
            state.data()[i] = static_cast<T>(fields.at(i));
        }
        return state;
    };
    return {
        Problem<T>{
            state_of(
                {-0.79098696847648886, 1.0767199979267852, 2.1791524492153922, 5.9807376347495271,
                 -0.34045604731426216, -1.0379134524165063, -0.14147911930453369,
                 0.028422166909328455, -0.05646423152240701, 0.98792086210767704,
                 1.6213762498851993, -1.2594509217838321, 0.29229693847571658}
            ),
            state_of(
                {1.2425384260795953, 1.8789844766745532, 1.0671642490610527, 0.89199796797339559,
                 -1.4294273981250094, -0.79438891730840544, 0.0, 0.0, -0.19025068681766824,
                 0.98173554288586573, 0.0, 0.0, 0.0}
            ),
            ModelControl<T>{
                static_cast<T>(0.021399322894082307), static_cast<T>(-0.24526652038638402),
                static_cast<T>(0.088349612013428225), static_cast<T>(26.945691816384663)
            }
        },
        Problem<T>{
            state_of(
                {1.063970868587645, 1.2908670997696217, 1.4226463033493932, -5.7414269458001268,
                 -0.52033118670229062, 1.8781747714971462, -0.37747084560795469,
                 -0.20644765724027786, 0.18428054774747318, 0.8837057232234653, 0.34702381539562932,
                 0.55863009861247059, -0.9330874989279504}
            ),
            state_of(
                {-1.9250452888367346, 0.6196933179356805, 2.5826827744118592, -2.5720771990520515,
                 -0.78038476648715882, -0.11159789280691801, 0.0, 0.0, 0.19773752234011327,
                 0.9802550036897506, 0.0, 0.0, 0.0}
            ),
            ModelControl<T>{
                static_cast<T>(-0.26053887963815142), static_cast<T>(-0.20181203414020149),
                static_cast<T>(0.027301481741818436), static_cast<T>(4.1738833913053064)
            }
        }
    };
}

/**
 * @brief Two problems, the first for boundedModel(), the second for draggedModel(), in which the
 * active-set method of the Gauss-Newton step has to free a bound it held on the way to the
 * minimizer, started at hover with kWeights and kHorizon. With the signs of its multipliers
 * slipped, repeated calls leave a torque on the wrong one of its bounds. They were found by a
 * random search with a fixed seed, their attitudes normalized in double.
 */
template <std::floating_point T>
[[nodiscard]] auto freeingProblemsOf() -> std::array<Problem<T>, 2> {
    const auto state_of = [](const std::array<double, 13>& fields) -> ModelState<T> {
        ModelState<T> state{};
        for (std::size_t i{0}; i < fields.size(); ++i) {
            state.data()[i] = static_cast<T>(fields.at(i));
        }
        return state;
    };
    return {
        Problem<T>{
            state_of(
                {0.26486700126354557, 0.20765085122537788, 1.9237595916144017, 1.9530314563907303,
                 1.5230566374988723, -0.844205176915092, -0.19970236866282706, -0.22088867750266036,
                 -0.23600147037434671, 0.92500295247243847, -1.1101028899157426,
                 -0.22198330637232683, 1.0719300621507286}
            ),
            state_of(
                {-0.21886323941244809, 0.081655829072807634, 2.196475220322303, 1.7729911660007796,
                 -0.53757783835386319, -1.7680711823010342, 0.29843293656710695,
                 0.025069703679798296, -0.54086481553375065, 0.78598635080196, -0.25035660707571261,
                 0.058879164775411663, -0.4653351334198878}
            ),
            hoverControl<T>()
        },
        Problem<T>{
            state_of(
                {-0.22072124655966235, -0.25348527818002325, 1.8708087863699314,
                 0.88763981101607481, -0.65646813102511503, 1.6606196373891309, 0.14398064228447316,
                 0.074843901927531264, -0.93229557558463205, 0.32325365386478205,
                 -0.53539502833240338, 0.40071762411544554, 1.0569706389941138}
            ),
            state_of(
                {0.008899334158169481, 0.27960906002110886, 2.0955407214156825, 0.1270861300346553,
                 0.10477176299216096, -1.9924501651190711, -0.067358552915912556,
                 0.28231470932390323, 0.84291783990004698, 0.4530460742867915, 0.41238263098499994,
                 0.11168852913957594, 0.10938923526340516}
            ),
            hoverControl<T>()
        }
    };
}

/**
 * @brief Raises maximum to value, a NaN included.
 *
 * std::max() skips a NaN in its second argument, which would let a diverging run pass a bound on
 * its largest error.
 */
template <std::floating_point T>
auto raiseTo(T& maximum, T value) noexcept -> void {
    if (!(value <= maximum)) {
        maximum = value;
    }
}

/**
 * @brief Largest per field difference between two values of the same flat type: states or
 * controls of the model.
 */
template <typename Value>
[[nodiscard]] auto distanceOf(const Value& lhs, const Value& rhs) noexcept ->
    typename Value::value_type {
    using value_type = typename Value::value_type;
    value_type result{static_cast<value_type>(0.0)};
    for (std::size_t i{0}; i < Value::size(); ++i) {
        raiseTo(result, std::abs(lhs.data()[i] - rhs.data()[i]));
    }
    return result;
}

/**
 * @brief Largest difference between two samples, over the fields of the states and the controls
 * alike, a NaN propagating as in raiseTo().
 */
template <std::floating_point T>
[[nodiscard]] auto distanceOf(const Sample<T>& lhs, const Sample<T>& rhs) noexcept -> T {
    T result{distanceOf(lhs.state, rhs.state)};
    raiseTo(result, distanceOf(lhs.control, rhs.control));
    return result;
}

/**
 * @brief The four controls made dimensionless: the torques in units of J_ii / T0^2, the angular
 * accelerations they make in units of 1 / T0^2, and the thrust in units of the weight m g.
 */
template <std::floating_point T>
[[nodiscard]] auto scalesOf() noexcept -> ModelControl<T> {
    const T time_sqr{std::sqrt(kInertiaXx<T> / kMass<T>) / kGravity<T>};
    return ModelControl<T>{
        kInertiaXx<T> / time_sqr, kInertiaYy<T> / time_sqr, kInertiaZz<T> / time_sqr,
        kHoverThrust<T>
    };
}

/**
 * @brief Largest difference between two controls in the dimensionless units of scalesOf(), a NaN
 * propagating as in raiseTo().
 */
template <std::floating_point T>
[[nodiscard]] auto scaledDistanceOf(const ModelControl<T>& lhs, const ModelControl<T>& rhs) noexcept
    -> T {
    const ModelControl<T> scales{scalesOf<T>()};
    T result{static_cast<T>(0.0)};
    for (std::size_t i{0}; i < ModelControl<T>::size(); ++i) {
        raiseTo(result, std::abs(lhs.data()[i] - rhs.data()[i]) / scales.data()[i]);
    }
    return result;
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
    return std::same_as<T, float> ? 1.0e-4 : 1.0e-10;
}

/**
 * @brief All four controls within the bounds, which also fails on a NaN.
 */
template <std::floating_point T>
[[nodiscard]] auto isWithinBounds(const ModelControl<T>& control) noexcept -> bool {
    return kTorqueXLo<T> <= control.torque_x() && control.torque_x() <= kTorqueXUp<T> &&
           kTorqueYLo<T> <= control.torque_y() && control.torque_y() <= kTorqueYUp<T> &&
           kTorqueZLo<T> <= control.torque_z() && control.torque_z() <= kTorqueZUp<T> &&
           kThrustLo<T> <= control.thrust() && control.thrust() <= kThrustUp<T>;
}

template <std::floating_point T>
[[nodiscard]] auto stepWith(
    IntegrateMode mode, const DynamicsModel<T>& model, const ModelState<T>& state,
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
 * @brief Largest entry of the projected gradient of the cost at the given controls, P(u - g) - u
 * with P the projection onto the box of the bounds, in the dimensionless units of scalesOf().
 *
 * It vanishes where the controls meet the KKT conditions, and it does so continuously: a control
 * the iterations take towards a bound comes to it only in the limit, while the gradient pushes
 * it out of the box all along. The gradient comes from central differences of the cost of the
 * controller without bounds, whose cost goes on past them. The residuals are affine in every
 * control on its own, so the cost is quadratic along each, and the central difference recovers
 * its derivative up to rounding whatever the step, which a wide step keeps small.
 */
template <std::floating_point T>
[[nodiscard]] auto projectedGradientOf(
    const Controller<T>& unbounded, const ModelState<T>& state, const ModelState<T>& target,
    const ModelControl<T>& control
) -> T {
    const ModelControl<T> scales{scalesOf<T>()};
    const ModelControl<T> lower{lowerBound<T>()};
    const ModelControl<T> upper{upperBound<T>()};
    T result{static_cast<T>(0.0)};
    for (std::size_t i{0}; i < ModelControl<T>::size(); ++i) {
        const T scale{scales.data()[i]};
        const T step{static_cast<T>(0.5) * scale};
        ModelControl<T> ahead{control};
        ModelControl<T> behind{control};
        ahead.data()[i] += step;
        behind.data()[i] -= step;
        const T gradient{
            (unbounded.cost(state, target, kHorizon<T>, ahead) -
             unbounded.cost(state, target, kHorizon<T>, behind)) /
            (static_cast<T>(2.0) * step) * scale
        };
        const T at{control.data()[i] / scale};
        raiseTo(
            result,
            std::abs(
                std::clamp(at - gradient, lower.data()[i] / scale, upper.data()[i] / scale) - at
            )
        );
    }
    return result;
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

// The reference flies a figure of eight, its two horizontal frequencies an octave apart, while it
// climbs and sinks slowly and turns its nose to and fro.
inline constexpr std::array<double, 3> kReferenceAmplitudes{10.0, 5.0, 1.5};
inline constexpr std::array<double, 3> kReferenceFrequencies{0.2, 0.4, 0.15};
inline constexpr double kReferenceHeight{2.0};

/**
 * @brief The derivative of the given order of the reference position, in closed form.
 */
[[nodiscard]] auto referencePositionOf(double t, int order) -> Vec3<double> {
    Vec3<double> result{};
    for (std::size_t i{0}; i < 3; ++i) {
        result[i] = kReferenceAmplitudes[i] * std::pow(kReferenceFrequencies[i], order) *
                    std::sin(kReferenceFrequencies[i] * t + order * std::numbers::pi / 2.0);
    }
    if (order == 0) {
        result.z() += kReferenceHeight;
    }
    return result;
}

[[nodiscard]] auto referenceYawOf(double t) -> double { return 0.3 + 0.4 * std::sin(0.1 * t); }

/**
 * @brief World frame acceleration the body drag K per unit mass takes off a vehicle under the
 * given attitude flying at the given world frame velocity: R K R^T v.
 */
[[nodiscard]] auto dragAccelerationOf(
    const Quaternion<double>& attitude, const Vec3<double>& velocity, const Vec3<double>& drag
) -> Vec3<double> {
    const Vec3<double> body_velocity{attitude.conjugated().rotate(velocity)};
    return attitude.rotate(
        Vec3<double>{
            drag.x() * body_velocity.x(), drag.y() * body_velocity.y(), drag.z() * body_velocity.z()
        }
    );
}

/**
 * @brief Attitude of the reference: the body z axis along the thrust its acceleration takes, the
 * nose turned towards its yaw.
 *
 * A quadrotor is differentially flat in its position and yaw, so the attitude, the angular velocity
 * and the controls all follow from the reference position and yaw, which is what makes the
 * reference a trajectory of the model. The body x axis is the heading of the yaw projected off the
 * thrust axis. Under the body drag K per unit mass the thrust carries the drag as well,
 * c z_b = a + g e_z + R K R^T v, whose right hand side turns with the attitude R itself, so the
 * thrust axis is found by fixed point iteration from the one without drag. Every iteration cuts
 * the error by about |K v| / g, a few percent here, so the iteration ends once a step falls below
 * 1e-13, well within its cap of twenty. Without drag the first step is zero, which leaves the
 * attitude of the thrust axis without drag.
 */
[[nodiscard]] auto referenceAttitudeOf(double t, const Vec3<double>& drag = Vec3<double>{0.0})
    -> Quaternion<double> {
    constexpr std::size_t kMaxIterations{20};
    constexpr double kStepTolerance{1.0e-13};
    const Vec3<double> acceleration{
        referencePositionOf(t, 2) + Vec3<double>{0.0, 0.0, kGravity<double>}
    };
    const Vec3<double> velocity{referencePositionOf(t, 1)};
    const double yaw{referenceYawOf(t)};
    const Vec3<double> heading{std::cos(yaw), std::sin(yaw), 0.0};
    Vec3<double> thrust_axis{acceleration.normalized()};
    Quaternion<double> attitude{Quaternion<double>::identity()};
    for (std::size_t i{0}; i < kMaxIterations; ++i) {
        const Vec3<double> left{thrust_axis.cross(heading).normalized()};
        const Vec3<double> forward{left.cross(thrust_axis)};
        attitude = Quaternion<double>::fromRotationMatrix(
            Mat33<double>{
                forward.x(), left.x(), thrust_axis.x(), forward.y(), left.y(), thrust_axis.y(),
                forward.z(), left.z(), thrust_axis.z()
            }
        );
        const Vec3<double> next{
            (acceleration + dragAccelerationOf(attitude, velocity, drag)).normalized()
        };
        const double step{next.euclideanTo(thrust_axis)};
        thrust_axis = next;
        if (step < kStepTolerance) {
            break;
        }
    }
    return attitude;
}

/**
 * @brief Angular velocity of the reference in the body frame, 2 q* dq/dt, with dq/dt from a central
 * difference of the attitude.
 */
[[nodiscard]] auto referenceOmegaOf(double t, const Vec3<double>& drag = Vec3<double>{0.0})
    -> Vec3<double> {
    constexpr double kStep{1.0e-5};
    const Quaternion<double> rate{
        (referenceAttitudeOf(t + kStep, drag) - referenceAttitudeOf(t - kStep, drag)) *
        (0.5 / kStep)
    };
    const Quaternion<double> product{referenceAttitudeOf(t, drag).conjugated() * rate};
    return Vec3<double>{2.0 * product.x(), 2.0 * product.y(), 2.0 * product.z()};
}

/**
 * @brief Controls of the reference: the thrust its acceleration and the drag take, and the torques
 * that turn it as it turns, J alpha + omega x J omega, with alpha from a central difference of
 * omega, less the moment the drag exerts at the rotor hubs, height above the center of mass:
 * h e_z x (-m K v) of the body velocity v.
 */
[[nodiscard]] auto referenceControlOf(
    double t, const Vec3<double>& drag = Vec3<double>{0.0}, double height = 0.0
) -> ModelControl<double> {
    constexpr double kStep{1.0e-4};
    const Vec3<double> omega{referenceOmegaOf(t, drag)};
    const Vec3<double> alpha{
        (referenceOmegaOf(t + kStep, drag) - referenceOmegaOf(t - kStep, drag)) * (0.5 / kStep)
    };
    const Quaternion<double> attitude{referenceAttitudeOf(t, drag)};
    const Vec3<double> body_velocity{attitude.conjugated().rotate(referencePositionOf(t, 1))};
    const Vec3<double> drag_force{
        Vec3<double>{
            drag.x() * body_velocity.x(), drag.y() * body_velocity.y(), drag.z() * body_velocity.z()
        } *
        -kMass<double>
    };
    const Vec3<double> drag_moment{Vec3<double>{0.0, 0.0, height}.cross(drag_force)};
    const Vec3<double> inertia{kInertiaXx<double>, kInertiaYy<double>, kInertiaZz<double>};
    const Vec3<double> momentum{
        inertia.x() * omega.x(), inertia.y() * omega.y(), inertia.z() * omega.z()
    };
    const Vec3<double> torque{
        Vec3<double>{inertia.x() * alpha.x(), inertia.y() * alpha.y(), inertia.z() * alpha.z()} +
        omega.cross(momentum) - drag_moment
    };
    return ModelControl<double>{
        torque.x(), torque.y(), torque.z(),
        kMass<double> * (referencePositionOf(t, 2) + Vec3<double>{0.0, 0.0, kGravity<double>} +
                         dragAccelerationOf(attitude, referencePositionOf(t, 1), drag))
                            .euclidean()
    };
}

/**
 * @brief The reference at time t as a state of the given precision, worked out in double, under
 * the body drag K per unit mass.
 */
template <std::floating_point T>
[[nodiscard]] auto referenceStateAt(double t, const Vec3<double>& drag = Vec3<double>{0.0})
    -> ModelState<T> {
    const Vec3<double> position{referencePositionOf(t, 0)};
    const Quaternion<double> attitude{referenceAttitudeOf(t, drag)};
    const Vec3<double> velocity{attitude.conjugated().rotate(referencePositionOf(t, 1))};
    const Vec3<double> omega{referenceOmegaOf(t, drag)};
    return stateOf(
        makeVec3<T>(position.x(), position.y(), position.z()),
        makeVec3<T>(velocity.x(), velocity.y(), velocity.z()), Quaternion<T>{attitude},
        makeVec3<T>(omega.x(), omega.y(), omega.z())
    );
}

/**
 * @brief The reference up to duration, handed over as waypoints at the uneven times of
 * waypointTimesOf().
 *
 * Every waypoint is a state, so that the reference interpolated at any time can be handed to the
 * controller as a target (see marchAlong()). drag is the body drag K per unit mass the reference is
 * flown under.
 */
template <std::floating_point T>
[[nodiscard]] auto referenceOf(T duration, const Vec3<double>& drag = Vec3<double>{0.0})
    -> Reference<T> {
    const std::vector<T> ts{waypointTimesOf(duration)};
    std::vector<ModelState<T>> waypoints;
    waypoints.reserve(ts.size());
    for (const T t : ts) {
        waypoints.push_back(referenceStateAt<T>(static_cast<double>(t), drag));
    }
    return Reference<T>{ts, waypoints};
}

/**
 * @brief The start of the reference and its own controls there, the drag K per unit mass acting at
 * the given height of the rotor hubs.
 */
template <std::floating_point T>
[[nodiscard]] auto onTheReference(const Vec3<double>& drag = Vec3<double>{0.0}, double height = 0.0)
    -> Sample<T> {
    const ModelControl<double> control{referenceControlOf(0.0, drag, height)};
    return Sample<T>{
        referenceStateAt<T>(0.0, drag),
        ModelControl<T>{
            static_cast<T>(control.torque_x()), static_cast<T>(control.torque_y()),
            static_cast<T>(control.torque_z()), static_cast<T>(control.thrust())
        }
    };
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
 * NaN propagating into the result as in raiseTo().
 */
template <std::floating_point T>
[[nodiscard]] auto settledDistanceOf(
    const ClosedLoop<T>& loop, IntegrateMode mode, std::size_t first, std::size_t last
) -> T {
    const std::vector<Sample<T>>& trace{loop.trace(mode)};
    T result{static_cast<T>(0.0)};
    for (std::size_t i{first}; i <= last; ++i) {
        raiseTo(
            result, positionOf(trace[i].state).euclideanTo(positionOf(loop.simultaneous_points[i]))
        );
    }
    return result;
}

/**
 * @brief Plots the path of every integrator in 3D and each field of its state and controls against
 * time, the path and the plant fields over those of the reference, with the decimal logarithm of
 * the position, attitude and body velocity errors against the simultaneous points. Every curve
 * keeps its color and line style across the eighteen subplots, so that one legend across the top of
 * the figure covers them all.
 *
 * The errors go through log10() rather than onto a log axis because matplot hands its data to
 * gnuplot in fixed point with ten decimals, which rounds small errors to zero, and a log axis drops
 * zeros.
 */
auto plotClosedLoop(const std::string& title, const ClosedLoop<double>& loop) -> void {
    // The subplot of every plant field past the position, as createAxesHandles() lays them out:
    // u, v, w, the attitude and the angular velocity.
    constexpr std::array<std::size_t, 10> kPlantAxes{3, 4, 5, 7, 8, 9, 10, 11, 12, 13};
    // The subplots of the four controls.
    constexpr std::array<std::size_t, 4> kControlAxes{14, 15, 16, 17};
    // The subplots of the position, attitude and body velocity errors.
    constexpr std::array<std::size_t, 3> kErrorAxes{1, 2, 6};
    const std::array<float, 4> reference_color{matplot::default_color(0)};
    const std::array<float, 4> last_reference_color{matplot::default_color(1)};
    const std::array<std::array<float, 4>, kIntegrateModes.size()> mode_colors{
        matplot::default_color(2), matplot::default_color(4)
    };
    const std::array<const char*, kIntegrateModes.size()> line_specs{":", "--"};

    matplot::figure_handle fig = createFigureHandle();
    fig->title(title);
    std::vector<matplot::axes_handle> axes = createAxesHandles(fig);
    for (std::size_t i{1}; i < axes.size(); ++i) {
        axes[i]->xlim({loop.ts.front(), loop.ts.back()});
    }

    constexpr std::size_t kNumPlantFields{ModelState<double>::size()};
    constexpr std::size_t kNumControlFields{ModelControl<double>::size()};
    std::array<std::vector<double>, kNumPlantFields> reference_fields;
    for (const ModelState<double>& point : loop.simultaneous_points) {
        for (std::size_t f{0}; f < kNumPlantFields; ++f) {
            reference_fields[f].push_back(point[f]);
        }
    }
    axes[0]
        ->plot3(reference_fields[0], reference_fields[1], reference_fields[2], "-")
        ->line_width(2.0)
        .color(reference_color);
    axes[0]
        ->plot3(
            std::vector<double>{reference_fields[0].back()},
            std::vector<double>{reference_fields[1].back()},
            std::vector<double>{reference_fields[2].back()}, "o"
        )
        ->line_width(2.0)
        .color(last_reference_color);
    for (std::size_t f{3}; f < 13; ++f) {
        axes[kPlantAxes[f - 3]]
            ->plot(loop.ts, reference_fields[f], "-")
            ->line_width(2.0)
            .color(reference_color);
    }

    for (const IntegrateMode mode : kIntegrateModes) {
        const auto m{static_cast<std::size_t>(mode)};
        const std::vector<Sample<double>>& trace{loop.trace(mode)};
        std::array<std::vector<double>, kNumPlantFields> fields;
        std::array<std::vector<double>, kNumControlFields> controls;
        std::array<std::vector<double>, kErrorAxes.size()> errors;
        for (std::size_t i{0}; i < trace.size(); ++i) {
            for (std::size_t f{0}; f < fields.size(); ++f) {
                fields[f].push_back(trace[i].state[f]);
            }
            for (std::size_t f{0}; f < controls.size(); ++f) {
                controls[f].push_back(trace[i].control[f]);
            }
            const ModelState<double>& point{loop.simultaneous_points[i]};
            errors[0].push_back(positionOf(trace[i].state).euclideanTo(positionOf(point)));
            errors[1].push_back(attitudeOf(trace[i].state).angularDistance(attitudeOf(point)));
            errors[2].push_back(velocityOf(trace[i].state).euclideanTo(velocityOf(point)));
        }
        const std::array<float, 4>& color{mode_colors[m]};
        axes[0]
            ->plot3(fields[0], fields[1], fields[2], line_specs[m])
            ->line_width(2.0)
            .color(color);
        for (std::size_t f{3}; f < 13; ++f) {
            axes[kPlantAxes[f - 3]]
                ->plot(loop.ts, fields[f], line_specs[m])
                ->line_width(2.0)
                .color(color);
        }
        for (std::size_t f{0}; f < controls.size(); ++f) {
            axes[kControlAxes[f]]
                ->plot(loop.ts, controls[f], line_specs[m])
                ->line_width(2.0)
                .color(color);
        }
        for (std::size_t e{0}; e < errors.size(); ++e) {
            // An error of exactly zero has no logarithm and is left out as a NaN, which gnuplot
            // skips, such as the errors at the start of a run on the reference.
            for (double& error : errors[e]) {
                error = error > 0.0 ? std::log10(error) : std::numeric_limits<double>::quiet_NaN();
            }
            axes[kErrorAxes[e]]
                ->plot(loop.ts, errors[e], line_specs[m])
                ->line_width(2.0)
                .color(color);
        }
    }

    // A matplot figure has no legend of its own, so the legend gets an axes to itself: a strip
    // across the top whose limits keep its curves out of sight, so that only their keys show.
    const matplot::axes_handle key{fig->add_axes({0.05F, 0.945F, 0.9F, 0.025F})};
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
    // The controller has no mass, inertia or bounds of its own, so model() has to hand back the
    // very model it was built with.
    const DynamicsModel<T>& model{controller.model()};
    CHECK_EQ(model.mass(), kMass<T>);
    CHECK_EQ(model.inertia_xx(), kInertiaXx<T>);
    CHECK_EQ(model.inertia_yy(), kInertiaYy<T>);
    CHECK_EQ(model.inertia_zz(), kInertiaZz<T>);
    CHECK_EQ(model.control_lower_bound(), lowerBound<T>());
    CHECK_EQ(model.control_upper_bound(), upperBound<T>());
    CHECK_EQ(model.gravity(), kGravity<T>);
    // No two weights agree, so a shuffle cannot pass.
    CHECK(std::ranges::equal(controller.weights(), kWeights<T>));
}

TEST_CASE_TEMPLATE("ControllerSerializationRoundtrip", T, float, double) {
    const Controller<T> controller{controllerOf<T>(draggedModel<T>())};
    auto [data, in, out] = zpp::bits::data_in_out();
    REQUIRE(out(controller).code == std::errc{});
    // A default constructed controller has unit weights and a unit, unbounded model without drag
    // and with its hubs at the center of mass, none of which agrees with the original, so every
    // field checked below has to have come through the archive.
    Controller<T> restored{};
    REQUIRE(in(restored).code == std::errc{});
    CHECK_EQ(restored.model().mass(), kMass<T>);
    CHECK_EQ(restored.model().height(), kHeight<T>);
    CHECK_EQ(restored.model().inertia_xx(), kInertiaXx<T>);
    CHECK_EQ(restored.model().inertia_yy(), kInertiaYy<T>);
    CHECK_EQ(restored.model().inertia_zz(), kInertiaZz<T>);
    CHECK_EQ(restored.model().drag_xx(), kDragXx<T>);
    CHECK_EQ(restored.model().drag_yy(), kDragYy<T>);
    CHECK_EQ(restored.model().drag_zz(), kDragZz<T>);
    CHECK_EQ(restored.model().control_lower_bound(), lowerBound<T>());
    CHECK_EQ(restored.model().control_upper_bound(), upperBound<T>());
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
            restored.control(state, targetOf<T>(), kHorizon<T>, control),
            controller.control(state, targetOf<T>(), kHorizon<T>, control)
        ),
        roundoffTolerance<T>()
    );
}

TEST_CASE_TEMPLATE("CostIsHalfTheWeightedSumOfTheResiduals", T, float, double) {
    // The residuals are spelled out here once more, straight from the formulas documented with
    // DynamicsFlowController and in terms of math::Vec3 and math::Quaternion. The two sides arrange
    // the arithmetic differently and round differently. Every state is checked without drag and
    // with it, the drag terms and the moment N v of the drag written out in the vector form
    // documented there.
    const ModelState<T> target{targetOf<T>()};
    const T tau{kHorizon<T>};
    const T g{kGravity<T>};
    // The units of the cost, L0 = sqrt(J_xx / m) and T0 = sqrt(L0 / g).
    const T length{std::sqrt(kInertiaXx<T> / kMass<T>)};
    const T time{std::sqrt(length / g)};
    const Vec3<T> up{makeVec3<T>(0.0, 0.0, 1.0)};
    const auto times_inertia = [](const Vec3<T>& a) -> Vec3<T> {
        return Vec3<T>{kInertiaXx<T> * a.x(), kInertiaYy<T> * a.y(), kInertiaZz<T> * a.z()};
    };
    const auto over_inertia = [](const Vec3<T>& a) -> Vec3<T> {
        return Vec3<T>{a.x() / kInertiaXx<T>, a.y() / kInertiaYy<T>, a.z() / kInertiaZz<T>};
    };
    for (const DynamicsModel<T>& model : {boundedModel<T>(), draggedModel<T>()}) {
        const Controller<T> controller{controllerOf<T>(model)};
        // K a, the body drag per unit mass applied to a body frame vector.
        const auto dragged = [&](const Vec3<T>& a) -> Vec3<T> {
            return Vec3<T>{
                model.drag_xx() / kMass<T> * a.x(), model.drag_yy() / kMass<T> * a.y(),
                model.drag_zz() / kMass<T> * a.z()
            };
        };
        // N a = h e_z x (-D a): the moment of the drag at the rotor hubs for the body velocity
        // a, and its derivative for a = v'.
        const auto moment = [&](const Vec3<T>& a) -> Vec3<T> {
            return (up * model.height())
                .cross(-Vec3<T>{
                    model.drag_xx() * a.x(), model.drag_yy() * a.y(), model.drag_zz() * a.z()
                });
        };
        for (const auto& [state, control] : samplesOf<T>()) {
            const Quaternion<T> q{attitudeOf(state)};
            const Vec3<T> velocity{velocityOf(state)};
            const Vec3<T> omega{omegaOf(state)};
            const Vec3<T> torque{control.torque_x(), control.torque_y(), control.torque_z()};
            const T lift{control.thrust() / kMass<T>};
            const Vec3<T> b{q.conjugated().rotate(up)};
            const Vec3<T> v1{-omega.cross(velocity) + up * lift - b * g - dragged(velocity)};
            const Vec3<T> alpha{
                over_inertia(torque + moment(velocity) - omega.cross(times_inertia(omega)))
            };
            const Vec3<T> alpha_dot{over_inertia(
                moment(v1) - (alpha.cross(times_inertia(omega)) + omega.cross(times_inertia(alpha)))
            )};
            const Vec3<T> v2{
                -alpha.cross(velocity) - omega.cross(v1) + omega.cross(b) * g - dragged(v1)
            };
            const Vec3<T> v3{
                -alpha_dot.cross(velocity) - alpha.cross(v1) * static_cast<T>(2.0) -
                omega.cross(v2) + alpha.cross(b) * g - omega.cross(omega.cross(b)) * g - dragged(v2)
            };
            const Vec3<T> f{up * lift - dragged(velocity)};
            const Vec3<T> a0{q.rotate(f) - up * g};
            const Vec3<T> a1{q.rotate(omega.cross(f) - dragged(v1))};
            const Vec3<T> a2{q.rotate(
                omega.cross(omega.cross(f)) + alpha.cross(f) -
                omega.cross(dragged(v1)) * static_cast<T>(2.0) - dragged(v2)
            )};
            const Vec3<T> rr{
                positionOf(state) - positionOf(target) + q.rotate(velocity) * tau +
                a0 * (tau * tau / static_cast<T>(2.0)) +
                a1 * (tau * tau * tau / static_cast<T>(6.0)) +
                a2 * (tau * tau * tau * tau / static_cast<T>(24.0))
            };
            const Vec3<T> rv{
                velocity - velocityOf(target) + v1 * tau + v2 * (tau * tau / static_cast<T>(2.0)) +
                v3 * (tau * tau * tau / static_cast<T>(6.0))
            };
            const Quaternion<T> q1{
                q * Quaternion<T>{omega.x(), omega.y(), omega.z(), static_cast<T>(0.0)} *
                static_cast<T>(0.5)
            };
            const Quaternion<T> q2{
                q * Quaternion<T>{alpha.x(), alpha.y(), alpha.z(), static_cast<T>(0.0)} *
                    static_cast<T>(0.5) -
                q * (omega.euclideanSqr() / static_cast<T>(4.0))
            };
            const T sign{
                q.dot(attitudeOf(target)) < static_cast<T>(0.0) ? static_cast<T>(-1.0)
                                                                : static_cast<T>(1.0)
            };
            const Quaternion<T> rq{
                (q + q1 * tau + q2 * (tau * tau / static_cast<T>(2.0)) -
                 attitudeOf(target) * sign) *
                static_cast<T>(2.0)
            };
            const Vec3<T> rw{omega - omegaOf(target) + alpha * tau};
            const T expected{
                (kWeights<T>[0] * rr.euclideanSqr() / (length * length) +
                 kWeights<T>[1] * time * time * rv.euclideanSqr() / (length * length) +
                 kWeights<T>[2] * rq.euclideanSqr() +
                 kWeights<T>[3] * time * time * rw.euclideanSqr()) /
                static_cast<T>(2.0)
            };
            CHECK_EQ(
                controller.cost(state, target, tau, control),
                doctest::Approx(expected).epsilon(derivativeTolerance<T>())
            );
            // The controls default to zero, and controls beyond the bounds weigh as the bounds
            // they are clamped to, which the cost of the controls handed in unclamped would be far
            // off.
            CHECK_EQ(
                controller.cost(state, target, tau),
                doctest::Approx(controller.cost(state, target, tau, ModelControl<T>{}))
                    .epsilon(roundoffTolerance<T>())
            );
            CHECK_EQ(
                controller.cost(
                    state, target, tau,
                    ModelControl<T>{
                        static_cast<T>(5.0), static_cast<T>(-3.0), static_cast<T>(1.0),
                        static_cast<T>(100.0)
                    }
                ),
                doctest::Approx(
                    controller.cost(
                        state, target, tau,
                        ModelControl<T>{kTorqueXUp<T>, kTorqueYLo<T>, kTorqueZUp<T>, kThrustUp<T>}
                    )
                )
                    .epsilon(roundoffTolerance<T>())
            );
        }
    }
}

TEST_CASE_TEMPLATE("PredictionIsExactUnderAConstantThrustAtFixedAttitude", T, float, double) {
    // Without torques and without a rotation the attitude stays put, so the body acceleration is
    // constant and the vehicle moves by a polynomial of degree two in time, which the prediction
    // takes in exactly: every residual against where the vehicle gets to vanishes. A target a
    // centimetre off sets the scale the cost is held to. The model meets no drag: drag turns the
    // body velocity into an exponential decay, which no polynomial in the horizon takes in exactly.
    constexpr T kTau{static_cast<T>(0.4)};
    const Controller<T> controller{controllerOf<T>(unboundedModel<T>())};
    const Vec3<T> position{makeVec3<T>(1.0, -0.5, 3.0)};
    const Vec3<T> velocity{makeVec3<T>(1.0, -0.5, 0.25)};
    const Quaternion<T> attitude{attitudeFromRpy<T>(0.2, -0.3, 0.5)};
    const Vec3<T> rest{makeVec3<T>(0.0, 0.0, 0.0)};
    const T thrust{static_cast<T>(1.3) * kHoverThrust<T>};
    const ModelState<T> state{stateOf(position, velocity, attitude, rest)};
    const ModelControl<T> control{
        static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.0), thrust
    };
    const Vec3<T> up{makeVec3<T>(0.0, 0.0, 1.0)};
    const Vec3<T> acceleration{
        up * (thrust / kMass<T>)-attitude.conjugated().rotate(up) * kGravity<T>
    };
    const ModelState<T> target{stateOf(
        position +
            attitude.rotate(velocity * kTau + acceleration * (static_cast<T>(0.5) * kTau * kTau)),
        velocity + acceleration * kTau, attitude, rest
    )};
    ModelState<T> off{target};
    off.x() += static_cast<T>(0.01);
    const T off_cost{controller.cost(state, off, kTau, control)};
    REQUIRE_GT(off_cost, static_cast<T>(0.0));
    CHECK_LE(controller.cost(state, target, kTau, control), roundoffTolerance<T>() * off_cost);
}

TEST_CASE_TEMPLATE("PredictionErrorIsOfFifthOrderOnASteadyClimbingTurn", T, float, double) {
    // In a steady climbing turn the controls and the body velocities stay constant, and the
    // prediction is exact through tau^4, so the position residual against where the vehicle gets
    // to is of fifth order in the horizon: halving the horizon divides it by 32. The turn is the
    // one of SteadyClimbingTurn in the model test: banked by atan(speed * turn rate / g), its
    // torques balancing the gyroscopic term, its nose 0.3 rad off the direction of flight. The
    // position is weighed, and the angular velocity, as the controller requires, with the target
    // taking the angular velocity the prediction reaches, omega + tau alpha, so that only the
    // position residual is left in the cost, half its square over L0^2.
    const DynamicsModel<T> model{unboundedModel<T>()};
    const std::array<T, 4> weights{
        static_cast<T>(1.0), static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(1.0)
    };
    const Controller<T> controller{controllerOf<T>(model, weights)};
    constexpr T kSpeed{static_cast<T>(3.0)};
    constexpr T kTurnRate{static_cast<T>(1.0)};
    constexpr T kClimbRate{static_cast<T>(0.5)};
    constexpr T kRadius{kSpeed / kTurnRate};
    const Vec3<T> up{makeVec3<T>(0.0, 0.0, 1.0)};
    const Vec3<T> start{kRadius, static_cast<T>(0.0), static_cast<T>(2.0)};
    const Vec3<T> world_velocity{static_cast<T>(0.0), kSpeed, kClimbRate};
    const Vec3<T> centripetal{-kSpeed * kTurnRate, static_cast<T>(0.0), static_cast<T>(0.0)};
    const Vec3<T> lift{centripetal + up * kGravity<T>};
    const Quaternion<T> attitude{
        Quaternion<T>::fromTwoVectors(up, lift) *
        attitudeFromRpy<T>(0.0, 0.0, std::numbers::pi / 2.0 + 0.3)
    };
    const Vec3<T> omega{attitude.conjugated().rotate(up * kTurnRate)};
    const Vec3<T> torque{omega.cross(
        Vec3<T>{kInertiaXx<T> * omega.x(), kInertiaYy<T> * omega.y(), kInertiaZz<T> * omega.z()}
    )};
    const Vec3<T> velocity{attitude.conjugated().rotate(world_velocity)};
    const ModelState<T> state{stateOf(start, velocity, attitude, omega)};
    const ModelControl<T> control{torque.x(), torque.y(), torque.z(), kMass<T> * lift.euclidean()};
    const T length{std::sqrt(kInertiaXx<T> / kMass<T>)};

    SUBCASE("WithoutDrag") {
        // The torques balance the gyroscopic term, so alpha is zero and the target keeps omega.
        const auto residual = [&](T tau) -> T {
            const T angle{kTurnRate * tau};
            const ModelState<T> target{stateOf(
                Vec3<T>{
                    kRadius * std::cos(angle), kRadius * std::sin(angle),
                    start.z() + kClimbRate * tau
                },
                velocity,
                Quaternion<T>::fromRotationVector(static_cast<T>(0.0), static_cast<T>(0.0), angle) *
                    attitude,
                omega
            )};
            return length *
                   std::sqrt(static_cast<T>(2.0) * controller.cost(state, target, tau, control));
        };
        const T ratio{residual(static_cast<T>(0.4)) / residual(static_cast<T>(0.2))};
        CHECK_GT(ratio, static_cast<T>(30.0));
        CHECK_LT(ratio, static_cast<T>(34.0));
    }

    SUBCASE("WithDrag") {
        // Under drag the same start and controls no longer hold the turn steady, and where the
        // vehicle gets to has no closed form. The dragged model's own rungeKutta() stands in for
        // it, marching steps of 1e-4 s under the controls held, in double whatever the precision
        // of the controller: its error and its rounding stay orders of magnitude below the
        // residual. The prediction carries the drag through tau^4, so the residual is still of
        // fifth order. The attitude is normalized once in double, to the precision rungeKutta()
        // checks for, which moves it by the rounding of a float at most. The moment of the drag
        // gives alpha, which the model's own tangent() supplies for the angular velocity of the
        // target.
        const DynamicsModel<T> dragged{withDrag(model)};
        const Controller<T> dragged_controller{controllerOf<T>(dragged, weights)};
        const DynamicsModel<double> exact{
            static_cast<double>(dragged.mass()),
            static_cast<double>(dragged.height()),
            static_cast<double>(dragged.inertia_xx()),
            static_cast<double>(dragged.inertia_yy()),
            static_cast<double>(dragged.inertia_zz()),
            static_cast<double>(dragged.drag_xx()),
            static_cast<double>(dragged.drag_yy()),
            static_cast<double>(dragged.drag_zz()),
            ModelControl<double>{-std::numeric_limits<double>::infinity()},
            ModelControl<double>{std::numeric_limits<double>::infinity()},
            static_cast<double>(dragged.gravity())
        };
        const ModelState<double> exact_start{stateOf(
            makeVec3<double>(state.x(), state.y(), state.z()),
            makeVec3<double>(state.u(), state.v(), state.w()),
            Quaternion<double>{attitudeOf(state)}.normalized(),
            makeVec3<double>(state.omega_x(), state.omega_y(), state.omega_z())
        )};
        const ModelControl<double> exact_control{
            static_cast<double>(control.torque_x()), static_cast<double>(control.torque_y()),
            static_cast<double>(control.torque_z()), static_cast<double>(control.thrust())
        };
        const ModelState<T> flow{dragged.tangent(state, control)};
        const Vec3<T> alpha{flow.omega_x(), flow.omega_y(), flow.omega_z()};
        constexpr double kExactStep{1.0e-4};
        const auto residual = [&](T tau) -> T {
            const auto num_steps{
                static_cast<std::size_t>(std::lround(static_cast<double>(tau) / kExactStep))
            };
            const double h{static_cast<double>(tau) / static_cast<double>(num_steps)};
            ModelState<double> reached{exact_start};
            for (std::size_t i{0}; i < num_steps; ++i) {
                reached = exact.rungeKutta(reached, exact_control, h);
            }
            const ModelState<T> target{stateOf(
                makeVec3<T>(reached.x(), reached.y(), reached.z()),
                makeVec3<T>(reached.u(), reached.v(), reached.w()),
                Quaternion<T>{
                    Quaternion<double>{reached.qx(), reached.qy(), reached.qz(), reached.qw()}
                },
                omega + alpha * tau
            )};
            return length *
                   std::sqrt(
                       static_cast<T>(2.0) * dragged_controller.cost(state, target, tau, control)
                   );
        };
        const T ratio{residual(static_cast<T>(0.4)) / residual(static_cast<T>(0.2))};
        CHECK_GT(ratio, static_cast<T>(30.0));
        CHECK_LT(ratio, static_cast<T>(34.0));
    }
}

TEST_CASE_TEMPLATE("ControlNeverRaisesTheCost", T, float, double) {
    // Every Gauss-Newton iteration takes its step only as far as the cost falls most along it, so
    // the cost of the controls control() returns never exceeds that of the initial control clamped
    // into the bounds. In the two problems of overshootingProblemsOf() a full step would raise it
    // by some two thirds, which this is required to catch. The others start from the controls of
    // the samples, from zero, which puts the thrust on its lower bound, and from controls beyond
    // the bounds.
    for (const DynamicsModel<T>& model : {boundedModel<T>(), draggedModel<T>()}) {
        const Controller<T> controller{controllerOf<T>(model)};
        std::vector<Problem<T>> problems;
        for (const auto& [state, control] : samplesOf<T>()) {
            for (const ModelState<T>& target : {targetOf<T>(), distantOf<T>()}) {
                for (const ModelControl<T>& initial_control :
                     {control, ModelControl<T>{}, hoverControl<T>(),
                      ModelControl<T>{
                          static_cast<T>(5.0), static_cast<T>(-3.0), static_cast<T>(1.0),
                          static_cast<T>(100.0)
                      }}) {
                    problems.push_back(Problem<T>{state, target, initial_control});
                }
            }
        }
        for (const Problem<T>& problem : overshootingProblemsOf<T>()) {
            problems.push_back(problem);
        }
        for (const auto& [state, target, initial_control] : problems) {
            const T before{controller.cost(state, target, kHorizon<T>, initial_control)};
            const T after{controller.cost(
                state, target, kHorizon<T>,
                controller.control(state, target, kHorizon<T>, initial_control)
            )};
            CHECK_LE(after, before * (static_cast<T>(1.0) + roundoffTolerance<T>()));
        }
    }
}

TEST_CASE_TEMPLATE("RepeatedCallsConvergeToTheMinimizer", T, float, double) {
    // Called over and over on one state and target, each call starting from the controls the one
    // before returned, the controller takes one Gauss-Newton iteration after another, which
    // converges to the minimizer of the cost over the bounds, where the projected gradient
    // vanishes (see projectedGradientOf()). Close to the target, as along a reference, that takes
    // a handful of calls from zero or from hover alike; for the problems of
    // overshootingProblemsOf(), far off and turning fast, the cost falls with every call and
    // settles to five digits within ten. The problems against distantOf() hold controls on their
    // bounds, and those of freeingProblemsOf() take the active-set method of the steps through
    // freeing a bound it held.
    constexpr std::size_t kCalls{30};
    // The projected gradient vanishes to rounding: that of the iterations, which the first term
    // takes in where the cost is small, as along a reference, and that of the central differences,
    // which grows with the cost, some 7000 against distantOf().
    const T absolute_tolerance{
        std::same_as<T, float> ? static_cast<T>(1.0e-3) : static_cast<T>(1.0e-8)
    };
    const T relative_tolerance{
        std::same_as<T, float> ? static_cast<T>(1.0e-4) : static_cast<T>(1.0e-12)
    };
    const T settling_tolerance{
        std::same_as<T, float> ? static_cast<T>(1.0e-5) : static_cast<T>(1.0e-9)
    };
    const std::array<DynamicsModel<T>, 2> models{boundedModel<T>(), draggedModel<T>()};
    const std::array<Problem<T>, 2> freeing{freeingProblemsOf<T>()};
    for (std::size_t m{0}; m < models.size(); ++m) {
        const DynamicsModel<T>& model{models.at(m)};
        const Controller<T> controller{controllerOf<T>(model)};
        const Controller<T> unbounded{controllerOf<T>(withoutBounds(model))};
        const auto [on, reference_control] = onTheReference<T>();
        const ModelState<T> hovering{stateOf(
            makeVec3<T>(0.0, 0.0, 2.0), makeVec3<T>(0.0, 0.0, 0.0), Quaternion<T>::identity(),
            makeVec3<T>(0.0, 0.0, 0.0)
        )};
        const ModelState<T> nearby{stateOf(
            makeVec3<T>(0.05, -0.03, 2.02), makeVec3<T>(0.4, 0.0, 0.0), Quaternion<T>::identity(),
            makeVec3<T>(0.0, 0.0, 0.0)
        )};
        std::vector<Problem<T>> close;
        for (const ModelControl<T>& initial_control : {ModelControl<T>{}, hoverControl<T>()}) {
            close.push_back(Problem<T>{hovering, nearby, initial_control});
            close.push_back(Problem<T>{on, referenceStateAt<T>(kHorizon<double>), initial_control});
            close.push_back(Problem<T>{startOf<T>().state, distantOf<T>(), initial_control});
        }
        close.push_back(freeing.at(m));
        for (const auto& [state, target, initial_control] : close) {
            ModelControl<T> controls{initial_control};
            for (std::size_t call{0}; call < kCalls; ++call) {
                controls = controller.control(state, target, kHorizon<T>, controls);
            }
            CHECK(isWithinBounds(controls));
            CHECK_LE(
                projectedGradientOf(unbounded, state, target, controls),
                absolute_tolerance +
                    relative_tolerance * controller.cost(state, target, kHorizon<T>, controls)
            );
        }
        for (const auto& [state, target, initial_control] : overshootingProblemsOf<T>()) {
            ModelControl<T> controls{initial_control};
            T cost{controller.cost(state, target, kHorizon<T>, controls)};
            T change{std::numeric_limits<T>::infinity()};
            for (std::size_t call{0}; call < kCalls; ++call) {
                controls = controller.control(state, target, kHorizon<T>, controls);
                const T next{controller.cost(state, target, kHorizon<T>, controls)};
                CHECK_LE(next, cost * (static_cast<T>(1.0) + roundoffTolerance<T>()));
                change = std::abs(next - cost) / next;
                cost = next;
            }
            CHECK_LE(change, settling_tolerance);
        }
    }
}

TEST_CASE_TEMPLATE("ControlIsAFixedPointAtTheMinimizer", T, float, double) {
    // At the minimizer the Gauss-Newton step comes out at zero, so a call that starts there hands
    // the minimizer back. The minimizer is the result of repeated calls, as in
    // RepeatedCallsConvergeToTheMinimizer, close to the target, with controls on their bounds and
    // for the problems of freeingProblemsOf().
    constexpr std::size_t kCalls{30};
    const auto [on, reference_control] = onTheReference<T>();
    const std::array<DynamicsModel<T>, 2> models{boundedModel<T>(), draggedModel<T>()};
    const std::array<Problem<T>, 2> freeing{freeingProblemsOf<T>()};
    for (std::size_t m{0}; m < models.size(); ++m) {
        const Controller<T> controller{controllerOf<T>(models.at(m))};
        for (const auto& [state, target] :
             {std::pair{on, referenceStateAt<T>(kHorizon<double>)},
              std::pair{startOf<T>().state, distantOf<T>()},
              std::pair{freeing.at(m).state, freeing.at(m).target}}) {
            ModelControl<T> minimizer{hoverControl<T>()};
            for (std::size_t call{0}; call < kCalls; ++call) {
                minimizer = controller.control(state, target, kHorizon<T>, minimizer);
            }
            CHECK_LE(
                scaledDistanceOf(
                    controller.control(state, target, kHorizon<T>, minimizer), minimizer
                ),
                roundoffTolerance<T>()
            );
        }
    }
}

TEST_CASE_TEMPLATE("ControlStaysWithinTheBounds", T, float, double) {
    // A target far out of reach puts the minimizer without bounds far outside the box, which is
    // required first, or the checks below would hold trivially. Whatever the initial control,
    // inside the bounds or beyond them, the controls come out inside, and a controller without
    // bounds hands back finite controls.
    for (const DynamicsModel<T>& model : {boundedModel<T>(), draggedModel<T>()}) {
        const Controller<T> controller{controllerOf<T>(model)};
        const Controller<T> unbounded{controllerOf<T>(withoutBounds(model))};
        for (const auto& [state, control] : samplesOf<T>()) {
            ModelControl<T> free{hoverControl<T>()};
            for (std::size_t call{0}; call < 10; ++call) {
                free = unbounded.control(state, distantOf<T>(), kHorizon<T>, free);
            }
            REQUIRE(std::isfinite(free.torque_x()));
            REQUIRE(std::isfinite(free.torque_y()));
            REQUIRE(std::isfinite(free.torque_z()));
            REQUIRE(std::isfinite(free.thrust()));
            REQUIRE_FALSE(isWithinBounds(free));
            for (const ModelControl<T>& initial_control :
                 {ModelControl<T>{}, control, hoverControl<T>(),
                  ModelControl<T>{
                      static_cast<T>(5.0), static_cast<T>(-3.0), static_cast<T>(1.0),
                      static_cast<T>(100.0)
                  },
                  ModelControl<T>{
                      static_cast<T>(-5.0), static_cast<T>(3.0), static_cast<T>(-1.0),
                      static_cast<T>(-100.0)
                  }}) {
                CHECK(isWithinBounds(
                    controller.control(state, distantOf<T>(), kHorizon<T>, initial_control)
                ));
            }
        }
    }
}

TEST_CASE_TEMPLATE("CostAndControlAreInvariantUnderMotionsAboutTheVertical", T, float, double) {
    // One weight covers the three components of a vector together and the body frame quantities
    // do not see the world frame, so turning the state and the target together about the vertical,
    // the axis gravity leaves free, and shifting them together moves neither the cost nor the
    // controls that lower it. The drag acts in the body frame, so it keeps the invariance.
    const Quaternion<T> turn{Quaternion<T>::fromRotationVector(
        static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.7)
    )};
    const Vec3<T> shift{makeVec3<T>(5.0, -3.0, 2.0)};
    const auto moved = [&](ModelState<T> state) -> ModelState<T> {
        const Vec3<T> position{turn.rotate(positionOf(state)) + shift};
        const Quaternion<T> attitude{turn * attitudeOf(state)};
        state.x() = position.x();
        state.y() = position.y();
        state.z() = position.z();
        state.qx() = attitude.x();
        state.qy() = attitude.y();
        state.qz() = attitude.z();
        state.qw() = attitude.w();
        return state;
    };
    const double tolerance{derivativeTolerance<T>()};
    for (const DynamicsModel<T>& model : {boundedModel<T>(), draggedModel<T>()}) {
        const Controller<T> controller{controllerOf<T>(model)};
        for (const auto& [state, control] : samplesOf<T>()) {
            for (const ModelState<T>& target : {targetOf<T>(), distantOf<T>()}) {
                CHECK_EQ(
                    controller.cost(moved(state), moved(target), kHorizon<T>, control),
                    doctest::Approx(controller.cost(state, target, kHorizon<T>, control))
                        .epsilon(tolerance)
                );
                CHECK_LE(
                    scaledDistanceOf(
                        controller.control(moved(state), moved(target), kHorizon<T>, control),
                        controller.control(state, target, kHorizon<T>, control)
                    ),
                    static_cast<T>(tolerance)
                );
            }
        }
    }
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
    const Controller<T> controller{controllerOf<T>(unboundedModel<T>())};
    constexpr T kDuration{static_cast<T>(4.0)};
    constexpr std::size_t kFineSteps{1280};
    const T fine_h{kDuration / static_cast<T>(kFineSteps)};
    const Reference<T> reference{referenceOf<T>(kDuration + kHorizon<T> + static_cast<T>(0.5))};
    // Off the reference and slower than it, under its attitude and at rest, at hover.
    const ModelState<T>& on{reference.ys().front()};
    const ModelState<T> start{stateOf(
        positionOf(on) + makeVec3<T>(0.5, -0.6, 0.3), velocityOf(on) * static_cast<T>(0.9),
        attitudeOf(on), makeVec3<T>(0.0, 0.0, 0.0)
    )};
    // The sample a run ends in when every step spans stride fine steps.
    const auto run = [&](IntegrateMode mode, std::size_t stride) -> Sample<T> {
        return marchAlong(
                   mode, controller, start, hoverControl<T>(), reference,
                   fine_h * static_cast<T>(stride), kFineSteps / stride
        )
            .back();
    };

    for (const IntegrateMode mode : kIntegrateModes) {
        CAPTURE(mode);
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
    // controls are sampled at its start and held over it, each call of the controller starting
    // from the controls of the call before (see marchAlong()). Every run lasts a minute, for
    // --plot-graph to show it settle, and is checked from five to 20 seconds.
    const DynamicsModel<T> model{boundedModel<T>()};
    const Controller<T> controller{controllerOf<T>(model)};
    constexpr std::size_t kNumSteps{6000};
    constexpr std::size_t kSettlingSteps{500};
    constexpr std::size_t kCheckedSteps{2000};
    const T h{kH<T>};
    const T duration{h * static_cast<T>(kNumSteps) + kHorizon<T> + static_cast<T>(0.5)};
    const Reference<T> reference{referenceOf<T>(duration)};
    const auto within_bounds = [](const Sample<T>& sample) -> bool {
        return isWithinBounds(sample.control);
    };

    SUBCASE("FromOffTheReference") {
        // The vehicle starts at rest under the identity attitude and at hover, a few metres off the
        // reference, which moves off at nearly 3 m/s. The loop then stays within 35 cm of the
        // simultaneous points from five seconds on for every integrator, within 23.2 cm under
        // forward Euler and 21.8 cm under Runge-Kutta.
        const ModelState<T> start{stateOf(
            positionOf(reference.ys().front()) + makeVec3<T>(1.5, -2.0, 1.0),
            makeVec3<T>(0.0, 0.0, 0.0), Quaternion<T>::identity(), makeVec3<T>(0.0, 0.0, 0.0)
        )};
        const ClosedLoop<T> loop{
            runClosedLoop(controller, start, hoverControl<T>(), reference, h, kNumSteps)
        };
        for (const IntegrateMode mode : kIntegrateModes) {
            CAPTURE(mode);
            CHECK(std::ranges::all_of(loop.trace(mode), within_bounds));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.35)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting off the reference", loop);
            }
        }
    }

    SUBCASE("FromOnTheReference") {
        // The vehicle starts on the reference, the controls the reference takes there as the
        // initial control, so there is no offset to close. The loop then stays within 2 cm of the
        // simultaneous points for every integrator, within 1.5 cm under forward Euler and 0.24 cm
        // under Runge-Kutta. What it leaves is mostly the reference itself: between two waypoints
        // the interpolation cuts the corner of the path they were taken off, and it kinks at every
        // waypoint, neither of which the vehicle can follow exactly.
        const auto [start, start_control] = onTheReference<T>();
        const ClosedLoop<T> loop{
            runClosedLoop(controller, start, start_control, reference, h, kNumSteps)
        };
        for (const IntegrateMode mode : kIntegrateModes) {
            CAPTURE(mode);
            CHECK(std::ranges::all_of(loop.trace(mode), within_bounds));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.02)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting on the reference", loop);
            }
        }
    }

    // The two runs above once more, the plant and the model of the controller both meeting the
    // body drag, and the reference flown under it: the drag tilts its thrust axis into the wind
    // of the flight and raises its thrust (see referenceAttitudeOf()), and its moment shifts the
    // torques that turn it (see referenceControlOf()), though not its attitude, which the thrust
    // axis sets. The prediction carries the drag and its moment, so the loop is held to the same
    // bounds as without them: starting off the reference it stays within 11.6 cm under forward
    // Euler and 10.8 cm under Runge-Kutta, and starting on it within 1.4 cm and 0.54 cm.
    const Controller<T> dragged{controllerOf<T>(draggedModel<T>())};

    SUBCASE("FromOffTheReferenceWithDrag") {
        const Reference<T> dragged_reference{referenceOf<T>(duration, dragPerUnitMass())};
        const ModelState<T> start{stateOf(
            positionOf(dragged_reference.ys().front()) + makeVec3<T>(1.5, -2.0, 1.0),
            makeVec3<T>(0.0, 0.0, 0.0), Quaternion<T>::identity(), makeVec3<T>(0.0, 0.0, 0.0)
        )};
        const ClosedLoop<T> loop{
            runClosedLoop(dragged, start, hoverControl<T>(), dragged_reference, h, kNumSteps)
        };
        for (const IntegrateMode mode : kIntegrateModes) {
            CAPTURE(mode);
            CHECK(std::ranges::all_of(loop.trace(mode), within_bounds));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.35)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting off the reference, with drag", loop);
            }
        }
    }

    SUBCASE("FromOnTheReferenceWithDrag") {
        // The moment of the drag follows the velocity, so the torques the reference takes ramp
        // with its acceleration, -N v', where without the moment they barely change. Every call
        // finds the controls afresh from the prediction, which carries the moment, so the loop is
        // held to the 2 cm of FromOnTheReference.
        const Reference<T> dragged_reference{referenceOf<T>(duration, dragPerUnitMass())};
        const auto [start, start_control] = onTheReference<T>(dragPerUnitMass(), kHeight<double>);
        const ClosedLoop<T> loop{
            runClosedLoop(dragged, start, start_control, dragged_reference, h, kNumSteps)
        };
        for (const IntegrateMode mode : kIntegrateModes) {
            CAPTURE(mode);
            CHECK(std::ranges::all_of(loop.trace(mode), within_bounds));
            CHECK_LT(
                settledDistanceOf(loop, mode, kSettlingSteps, kCheckedSteps), static_cast<T>(0.02)
            );
        }
        if (plot_graph) {
            if constexpr (std::same_as<T, double>) {
                plotClosedLoop("starting on the reference, with drag", loop);
            }
        }
    }
}

#if BASJOO_CHECK_PARAMS == 1

TEST_CASE_TEMPLATE("RejectsInvalidArguments", T, float, double) {
    const DynamicsModel<T> model{boundedModel<T>()};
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
        // Every weight has to be finite and non-negative, the angular velocity one positive and the
        // position and velocity ones not both zero, which keeps the Gauss-Newton Hessian of the
        // cost positive definite. Either of the latter two and the attitude one may be zero.
        const auto [w0, w1, w2, w3] = kWeights<T>;
        const T zero{static_cast<T>(0.0)};
        for (const std::array<T, 4>& weights :
             {std::array<T, 4>{kNaN, w1, w2, w3}, std::array<T, 4>{w0, kInfinity, w2, w3},
              std::array<T, 4>{w0, w1, -w2, w3}, std::array<T, 4>{-w0, w1, w2, w3},
              std::array<T, 4>{w0, w1, w2, zero}, std::array<T, 4>{zero, zero, w2, w3}}) {
            CHECK_THROWS_AS(
                static_cast<void>(controllerOf<T>(model, weights)), std::invalid_argument
            );
        }
        for (const std::array<T, 4>& weights :
             {std::array<T, 4>{zero, w1, zero, w3}, std::array<T, 4>{w0, zero, zero, w3}}) {
            CHECK_NOTHROW(static_cast<void>(controllerOf<T>(model, weights)));
        }
    }

    SUBCASE("ControllerRejectsAModelWithoutGravity") {
        // The unit time of the cost, T0 = sqrt(L0 / g), is taken from gravity.
        const DynamicsModel<T> weightless{
            kMass<T>,        static_cast<T>(0.0), kInertiaXx<T>,       kInertiaYy<T>,
            kInertiaZz<T>,   static_cast<T>(0.0), static_cast<T>(0.0), static_cast<T>(0.0),
            lowerBound<T>(), upperBound<T>(),     static_cast<T>(0.0)
        };
        CHECK_THROWS_AS(static_cast<void>(controllerOf<T>(weightless)), std::invalid_argument);
    }

    SUBCASE("InvalidHorizon") {
        for (const T tau : {static_cast<T>(0.0), -kH<T>, kNaN, kInfinity}) {
            both_throw(start, tau, control);
        }
    }

    SUBCASE("AttitudeOffUnitNorm") {
        // The attitude of the state has to be a unit quaternion, while that of the target is taken
        // as it comes, as an interpolated one is off unit norm.
        ModelState<T> state{start};
        state.qx() *= static_cast<T>(1.1);
        state.qy() *= static_cast<T>(1.1);
        state.qz() *= static_cast<T>(1.1);
        state.qw() *= static_cast<T>(1.1);
        both_throw(state, kHorizon<T>, control);
        ModelState<T> scaled{target};
        scaled.qx() *= static_cast<T>(1.1);
        scaled.qy() *= static_cast<T>(1.1);
        scaled.qz() *= static_cast<T>(1.1);
        scaled.qw() *= static_cast<T>(1.1);
        CHECK_NOTHROW(static_cast<void>(controller.control(start, scaled, kHorizon<T>, control)));
        CHECK_NOTHROW(static_cast<void>(controller.cost(start, scaled, kHorizon<T>, control)));
    }

    SUBCASE("NonFiniteControl") {
        // Controls beyond the bounds are clamped into them, but a NaN has nowhere to be clamped to.
        for (std::size_t i{0}; i < ModelControl<T>::size(); ++i) {
            for (const T value : {kNaN, kInfinity, -kInfinity}) {
                ModelControl<T> handed{control};
                handed.data()[i] = value;
                both_throw(start, kHorizon<T>, handed);
            }
        }
    }
}

#endif

} // namespace basjoo::quadrotor

auto main(int argc, const char* argv[]) -> int {
    cxxopts::Options options(
        "dynamics_flow_controller_test", "unit test of DynamicsFlowController class"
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

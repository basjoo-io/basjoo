/**
 * @file test_piecewise_cubic_function1.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-08-15
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/functions/piecewise_cubic_function.hpp"

#include <array>
#include <cstddef>
#include <memory_resource>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "cxxopts.hpp"
#include "matplot/matplot.h"
#include "zpp_bits.h"

#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/functions/boundary_mode.hpp"
#include "basjoo/math/utils.hpp"

#define DOCTEST_CONFIG_IMPLEMENT
#include "doctest/doctest.h"

namespace {

bool plot_graph{false};

auto createFigureHandle() noexcept -> matplot::figure_handle {
    matplot::figure_handle fig = matplot::figure(true);
    fig->backend()->run_command("unset warnings");
    fig->size(1600, 1000);
    return fig;
}

auto createAxesHandles(matplot::figure_handle& fig) noexcept -> std::vector<matplot::axes_handle> {
    std::vector<matplot::axes_handle> axes;
    axes.reserve(4);
    for (std::size_t i = 0; i < 4; ++i) {
        axes.emplace_back(fig->add_subplot(2, 2, i));
        axes[i]->grid(matplot::on);
        axes[i]->hold(matplot::on);
        axes[i]->font_size(12.0);
        axes[i]->x_axis().label_font_size(12.0);
        axes[i]->y_axis().label_font_size(12.0);
    }
    axes[0]->title("func");
    axes[1]->title("dfunc");
    axes[2]->title("ddfunc");
    axes[3]->title("d3func");
    return axes;
}

// Makes resource the default memory resource for the guard's lifetime.
class DefaultResourceGuard final {
  public:
    explicit DefaultResourceGuard(std::pmr::memory_resource* resource) noexcept
        : m_previous{std::pmr::set_default_resource(resource)} {}
    DefaultResourceGuard(const DefaultResourceGuard&) = delete;
    auto operator=(const DefaultResourceGuard&) -> DefaultResourceGuard& = delete;
    DefaultResourceGuard(DefaultResourceGuard&&) = delete;
    auto operator=(DefaultResourceGuard&&) -> DefaultResourceGuard& = delete;
    ~DefaultResourceGuard() noexcept { std::pmr::set_default_resource(m_previous); }

  private:
    std::pmr::memory_resource* m_previous;
};

// The integral of func from lo to up, by the 5-point Gauss-Legendre rule on 2000 equal
// subintervals.
template <typename F>
auto gaussLegendreIntegral(const F& func, double lo, double up) noexcept -> double {
    constexpr std::array<double, 5> kNodes{
        0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640
    };
    constexpr std::array<double, 5> kWeights{
        0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891,
        0.2369268850561891
    };
    constexpr std::size_t kNumIntervals{2000};
    const double h{(up - lo) / static_cast<double>(kNumIntervals)};
    double sum{0.0};
    for (std::size_t k{0}; k < kNumIntervals; ++k) {
        const double mid{lo + (static_cast<double>(k) + 0.5) * h};
        for (std::size_t j{0}; j < kNodes.size(); ++j) {
            sum += kWeights[j] * func.eval(mid + 0.5 * h * kNodes[j]);
        }
    }
    return sum * 0.5 * h;
}

// Within one segment, the same reversed, from knot to knot, from the left ray into the knots,
// from the knots into the right ray, and over all knots from ray to ray.
constexpr std::array kIntervals{std::pair{0.31, 0.93}, std::pair{0.93, 0.31}, std::pair{1.2, 3.1},
                                std::pair{-0.7, 0.5},  std::pair{3.4, 4.6},   std::pair{-0.7, 4.6}};

// The number of knots F fixes, or std::dynamic_extent.
template <typename F>
constexpr std::size_t kExtentOf{decltype(std::declval<const F&>().ts())::extent};

} // namespace

namespace basjoo::math {

TEST_CASE_TEMPLATE(
    "QuinticPolynomial", Function, PiecewiseCubicFunction<double>,
    PiecewiseCubicFunction<double, 41>
) {
    constexpr auto exact_func = [](double t) noexcept -> double {
        return 0.45 + 5.3 * t - 1.3 * t * t + 0.65 * t * t * t + 0.075 * t * t * t * t -
               0.0014 * t * t * t * t * t;
    };
    constexpr auto exact_dfunc = [](double t) noexcept -> double {
        return 5.3 - 2.6 * t + 1.95 * t * t + 0.3 * t * t * t - 0.007 * t * t * t * t;
    };
    constexpr auto exact_ddfunc = [](double t) noexcept -> double {
        return -2.6 + 3.9 * t + 0.9 * t * t - 0.028 * t * t * t;
    };
    constexpr auto exact_d3func = [](double t) noexcept -> double {
        return 3.9 + 1.8 * t - 0.084 * t * t;
    };
    constexpr auto exact_integral = [](double lo, double up) noexcept -> double {
        return 0.45 * (up - lo) + 2.65 * (up * up - lo * lo) -
               1.3 / 3.0 * (up * up * up - lo * lo * lo) +
               0.1625 * (up * up * up * up - lo * lo * lo * lo) +
               0.015 * (up * up * up * up * up - lo * lo * lo * lo * lo) -
               0.0014 / 6.0 * (up * up * up * up * up * up - lo * lo * lo * lo * lo * lo);
    };

    constexpr double kStart{-2.0};
    constexpr double kEnd{2.0};
    constexpr std::size_t kSize{41};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);

    const std::vector<double> ts = linspace(kStart, kEnd, kSize);
    std::vector<double> ys;
    ys.reserve(kSize);
    for (double t : ts) {
        ys.emplace_back(exact_func(t));
    }

    BoundaryMode<double> b0, bf;
    SUBCASE("Natural") {
        b0 = {2, exact_ddfunc(ts.front())};
        bf = {2, exact_ddfunc(ts.back())};
    }
    SUBCASE("Clamped") {
        b0 = {1, exact_dfunc(ts.front())};
        bf = {1, exact_dfunc(ts.back())};
    }
    SUBCASE("Mixed_1") {
        b0 = {1, exact_dfunc(ts.front())};
        bf = {2, exact_ddfunc(ts.back())};
    }
    SUBCASE("Mixed_2") {
        b0 = {2, exact_ddfunc(ts.front())};
        bf = {1, exact_dfunc(ts.back())};
    }

    const Function func{ts, ys, b0, bf};

    CHECK_EQ(func.minT(), doctest::Approx(kStart).epsilon(kEpsilon));
    CHECK_EQ(func.maxT(), doctest::Approx(kEnd).epsilon(kEpsilon));
    CHECK_EQ(func.minY(), doctest::Approx(exact_func(kStart)).epsilon(kEpsilon));
    CHECK_EQ(func.maxY(), doctest::Approx(exact_func(kEnd)).epsilon(kEpsilon));

    for (auto it = ts.cbegin() + 1; it != ts.cend() - 1; ++it) {
        CHECK_EQ(func(*it), exact_func(*it));
        CHECK_EQ(func.derivative(*it), doctest::Approx(exact_dfunc(*it)).epsilon(1E-4));
        CHECK_EQ(func.derivative(*it, 2), doctest::Approx(exact_ddfunc(*it)).epsilon(2E-3));
    }

    for (double t : linspace(kStart, kEnd, 31)) {
        CHECK_EQ(func(t), doctest::Approx(exact_func(t)).epsilon(1E-6));
        CHECK_EQ(func.derivative(t), doctest::Approx(exact_dfunc(t)).epsilon(1E-4));
        CHECK_EQ(func.derivative(t, 2), doctest::Approx(exact_ddfunc(t)).epsilon(1E-3));
    }

    CHECK_EQ(func.integral(-2.0, 2.0), doctest::Approx(exact_integral(-2.0, 2.0)).epsilon(1E-6));
    CHECK_EQ(
        func.integral(-1.46, -0.25), doctest::Approx(exact_integral(-1.46, -0.25)).epsilon(1E-6)
    );
    CHECK_EQ(
        func.integral(0.153, 1.97), doctest::Approx(exact_integral(0.153, 1.97)).epsilon(1E-6)
    );

    if (plot_graph && kExtentOf<Function> == std::dynamic_extent) {
        using namespace matplot;

        const std::vector<double> plot_ts = ::basjoo::math::linspace(-4.0, 4.0, 801);
        const std::vector<double> exact_ts{func.ts().begin(), func.ts().end()};

        figure_handle fig = createFigureHandle();
        std::vector<axes_handle> axes = createAxesHandles(fig);
        axes[0]->plot(exact_ts, transform(exact_ts, exact_func), ".");
        axes[0]->plot(plot_ts, transform(plot_ts, func), "-");
        axes[1]->plot(exact_ts, transform(exact_ts, exact_dfunc), ".");
        auto dfunc = [&func](double t) -> double { return func.derivative(t); };
        axes[1]->plot(plot_ts, transform(plot_ts, dfunc), "-");
        axes[2]->plot(exact_ts, transform(exact_ts, exact_ddfunc), ".");
        auto ddfunc = [&func](double t) -> double { return func.derivative(t, 2); };
        axes[2]->plot(plot_ts, transform(plot_ts, ddfunc), "-");
        axes[3]->plot(exact_ts, transform(exact_ts, exact_d3func), ".");
        auto d3func = [&func](double t) -> double { return func.derivative(t, 3); };
        axes[3]->plot(plot_ts, transform(plot_ts, d3func), "-");
        fig->show();
    }
}

TEST_CASE_TEMPLATE(
    "SineTest", Function, PiecewiseCubicFunction<double>, PiecewiseCubicFunction<double, 41>
) {
    const auto exact_func = [](double t) noexcept -> double {
        return 16.43 * std::sin(5.7 * t) - 3.2;
    };
    const auto exact_dfunc = [](double t) noexcept -> double {
        return 16.43 * 5.7 * std::cos(5.7 * t);
    };
    const auto exact_ddfunc = [](double t) noexcept -> double {
        return -16.43 * 5.7 * 5.7 * std::sin(5.7 * t);
    };
    const auto exact_d3func = [](double t) noexcept -> double {
        return -16.43 * 5.7 * 5.7 * 5.7 * std::cos(5.7 * t);
    };
    const auto exact_integral = [](double lo, double up) noexcept -> double {
        return 16.43 / 5.7 * (std::cos(5.7 * lo) - std::cos(5.7 * up)) + 3.2 * (lo - up);
    };

    constexpr double kStart{-0.12};
    constexpr double kEnd{M_PI * 2.0 / 5.7 - 0.12};
    constexpr std::size_t kSize{41};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);

    const std::vector<double> ts = linspace(kStart, kEnd, kSize);
    std::vector<double> ys;
    ys.reserve(kSize);
    for (double t : ts) {
        ys.emplace_back(exact_func(t));
    }

    const Function func{periodic_tag{}, ts, ys};

    CHECK_EQ(func.minT(), doctest::Approx(kStart).epsilon(kEpsilon));
    CHECK_EQ(func.maxT(), doctest::Approx(kEnd).epsilon(kEpsilon));
    CHECK_EQ(func.minY(), doctest::Approx(-16.43 - 3.2).epsilon(1E-5));
    CHECK_EQ(func.maxY(), doctest::Approx(16.43 - 3.2).epsilon(1E-5));

    CHECK_EQ(func(kStart + kEpsilon), doctest::Approx(func(kEnd - kEpsilon)).epsilon(1E-6));
    CHECK_EQ(
        func.derivative(kStart + kEpsilon),
        doctest::Approx(func.derivative(kEnd - kEpsilon)).epsilon(1E-6)
    );
    CHECK_EQ(
        func.derivative(kStart + kEpsilon, 2),
        doctest::Approx(func.derivative(kEnd - kEpsilon, 2)).epsilon(1E-4)
    );

    for (double t : ts) {
        CHECK_EQ(func(t), exact_func(t));
        CHECK_EQ(func.derivative(t), doctest::Approx(exact_dfunc(t)).epsilon(1E-5));
        CHECK_EQ(func.derivative(t, 2), doctest::Approx(exact_ddfunc(t)).epsilon(1E-2));
    }

    for (double t : linspace(kStart, kEnd, 31)) {
        CHECK_EQ(func(t), doctest::Approx(exact_func(t)).epsilon(1E-5));
        CHECK_EQ(func.derivative(t), doctest::Approx(exact_dfunc(t)).epsilon(1E-3));
        CHECK_EQ(func.derivative(t, 2), doctest::Approx(exact_ddfunc(t)).epsilon(1E-2));
    }

    CHECK_EQ(
        func.integral(-0.09, 0.23), doctest::Approx(exact_integral(-0.09, 0.23)).epsilon(1E-6)
    );
    CHECK_EQ(func.integral(0.18, 0.45), doctest::Approx(exact_integral(0.18, 0.45)).epsilon(1E-6));
    CHECK_EQ(func.integral(-0.11, 0.9), doctest::Approx(exact_integral(-0.11, 0.9)).epsilon(1E-6));

    if (plot_graph && kExtentOf<Function> == std::dynamic_extent) {
        using namespace matplot;

        const std::vector<double> plot_ts = ::basjoo::math::linspace(kStart - 0.1, kEnd + 0.1, 801);
        const std::vector<double> exact_ts{func.ts().begin(), func.ts().end()};

        figure_handle fig = createFigureHandle();
        std::vector<axes_handle> axes = createAxesHandles(fig);
        axes[0]->plot(exact_ts, transform(exact_ts, exact_func), ".");
        axes[0]->plot(plot_ts, transform(plot_ts, func), "-");
        axes[1]->plot(exact_ts, transform(exact_ts, exact_dfunc), ".");
        auto dfunc = [&func](double t) -> double { return func.derivative(t); };
        axes[1]->plot(plot_ts, transform(plot_ts, dfunc), "-");
        axes[2]->plot(exact_ts, transform(exact_ts, exact_ddfunc), ".");
        auto ddfunc = [&func](double t) -> double { return func.derivative(t, 2); };
        axes[2]->plot(plot_ts, transform(plot_ts, ddfunc), "-");
        axes[3]->plot(exact_ts, transform(exact_ts, exact_d3func), ".");
        auto d3func = [&func](double t) -> double { return func.derivative(t, 3); };
        axes[3]->plot(plot_ts, transform(plot_ts, d3func), "-");

        fig->show();
    }
}

TEST_CASE_TEMPLATE(
    "PeriodicWraparoundTest", Function, PiecewiseCubicFunction<double>,
    PiecewiseCubicFunction<double, 41>
) {
    const auto exact_func = [](double t) noexcept -> double {
        return 16.43 * std::sin(5.7 * t) - 3.2;
    };
    const auto exact_integral = [](double lo, double up) noexcept -> double {
        return 16.43 / 5.7 * (std::cos(5.7 * lo) - std::cos(5.7 * up)) + 3.2 * (lo - up);
    };

    constexpr double kStart{-0.12};
    constexpr double kPeriod{M_PI * 2.0 / 5.7};
    constexpr double kEnd{kStart + kPeriod};
    constexpr std::size_t kSize{41};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);

    const std::vector<double> ts = linspace(kStart, kEnd, kSize);
    std::vector<double> ys;
    ys.reserve(kSize);
    for (double t : ts) {
        ys.emplace_back(exact_func(t));
    }
    ys.back() = ys.front();

    const Function func{periodic_tag{}, ts, ys};
    const Function nonperiodic_func{
        ts, ys, BoundaryMode<double>{2, 0.0}, BoundaryMode<double>{2, 0.0}
    };

    CHECK(func.periodic());
    CHECK_FALSE(nonperiodic_func.periodic());

    for (double dt : {-3.0 * kPeriod, -kPeriod, kPeriod, 2.0 * kPeriod, 5.0 * kPeriod}) {
        for (double t : linspace(kStart + 1E-3, kEnd - 1E-3, 9)) {
            CHECK_EQ(func(t + dt), doctest::Approx(func(t)).epsilon(1E-6));
            CHECK_EQ(func.derivative(t + dt), doctest::Approx(func.derivative(t)).epsilon(1E-6));
            CHECK_EQ(
                func.derivative(t + dt, 2), doctest::Approx(func.derivative(t, 2)).epsilon(1E-4)
            );
        }
    }

    const double one_period{func.integral(kStart, kEnd)};
    CHECK_EQ(one_period, doctest::Approx(exact_integral(kStart, kEnd)).epsilon(1E-6));
    CHECK_EQ(
        func.integral(kStart, kEnd + 2.0 * kPeriod + 0.37),
        doctest::Approx(3.0 * one_period + func.integral(kStart, kStart + 0.37)).epsilon(1E-6)
    );
    CHECK_EQ(
        func.integral(kStart - 1.2 * kPeriod, kEnd + 0.4),
        doctest::Approx(exact_integral(kStart - 1.2 * kPeriod, kEnd + 0.4)).epsilon(1E-4)
    );
}

TEST_CASE_TEMPLATE(
    "PeriodicSeamExtremumTest", Function, PiecewiseCubicFunction<double>,
    PiecewiseCubicFunction<double, 21>
) {
    constexpr double kAmplitude{4.0};
    constexpr double kOmega{2.0};
    constexpr double kOffset{1.5};
    const auto func_of = [](double t) noexcept -> double {
        return kAmplitude * std::sin(kOmega * t) + kOffset;
    };
    constexpr double kPeriod{M_PI};
    constexpr std::size_t kSize{21};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);
    constexpr double kStep{kPeriod / (kSize - 1)};

    // Scenario A: the minimum sits just before kStart, in the wrapped previous segment; this
    // exercises the pos == 0 branch of minY() redirecting into the wrapped neighbor.
    {
        constexpr double kMinLoc{-M_PI / 4.0};
        constexpr double kDelta{0.3 * kStep};
        constexpr double kStart{kMinLoc + kDelta};
        constexpr double kEnd{kStart + kPeriod};

        const std::vector<double> ts = linspace(kStart, kEnd, kSize);
        std::vector<double> ys;
        ys.reserve(kSize);
        for (double t : ts) {
            ys.emplace_back(func_of(t));
        }
        ys.back() = ys.front();

        const Function func{periodic_tag{}, ts, ys};

        CHECK_LT(func.minY(), func.ys().front());
        CHECK_EQ(func.minY(), doctest::Approx(-kAmplitude + kOffset).epsilon(5E-3));
    }

    // Scenario B: the maximum sits just after kEnd, in the wrapped next segment; this exercises
    // the pos == size - 1 branch of maxY() redirecting into the wrapped neighbor.
    {
        constexpr double kMaxLoc{M_PI / 4.0};
        constexpr double kDelta{0.3 * kStep};
        constexpr double kEnd{kMaxLoc - kDelta};
        constexpr double kStart{kEnd - kPeriod};

        const std::vector<double> ts = linspace(kStart, kEnd, kSize);
        std::vector<double> ys;
        ys.reserve(kSize);
        for (double t : ts) {
            ys.emplace_back(func_of(t));
        }
        // max_element() breaks a tie by returning the first occurrence, which is always index 0
        // when the periodic endpoints hold an identical sampled value; nudge the last sample
        // fractionally above the first (still within kDuplicateCriterion) so that index size - 1
        // is the one actually selected as the argmax, exercising that branch specifically.
        ys.back() = ys.front() + 1E-9;

        const Function func{periodic_tag{}, ts, ys};

        CHECK_GT(func.maxY(), func.ys().back());
        CHECK_EQ(func.maxY(), doctest::Approx(kAmplitude + kOffset).epsilon(5E-3));
    }
}

TEST_CASE("PeriodicContinuityTest") {
    // Few points with uneven steps: there the corners of the periodic system weigh most.
    constexpr std::array<double, 8> kSteps{1.0, 0.5, 2.0, 0.7, 1.3, 0.9, 1.6, 0.4};
    constexpr std::array<double, 9> kValues{0.3, -1.2, 2.5, 0.8, -0.6, 1.9, -2.2, 1.1, 0.3};

    for (const std::size_t size : {3UZ, 4UZ, 5UZ, 6UZ, 9UZ}) {
        CAPTURE(size);
        std::vector<double> ts{0.0};
        std::vector<double> ys{kValues[0]};
        for (std::size_t i{1}; i < size; ++i) {
            ts.emplace_back(ts.back() + kSteps[i - 1]);
            ys.emplace_back(kValues[i]);
        }
        ys.back() = ys.front();

        const PiecewiseCubicFunction<double> func{periodic_tag{}, ts, ys};
        const std::span<const double> ddys{func.ddys()};

        // The first derivative at the start and at the end of segment i, from the cubic on it.
        const auto derivative_at_start = [&](std::size_t i) -> double {
            const double h{ts[i + 1] - ts[i]};
            return (ys[i + 1] - ys[i]) / h - h * (2.0 * ddys[i] + ddys[i + 1]) / 6.0;
        };
        const auto derivative_at_end = [&](std::size_t i) -> double {
            const double h{ts[i + 1] - ts[i]};
            return (ys[i + 1] - ys[i]) / h + h * (ddys[i] + 2.0 * ddys[i + 1]) / 6.0;
        };

        CHECK_EQ(ddys.back(), ddys.front());
        for (std::size_t i{0}; i + 1 < size; ++i) {
            // Knot i + 1 joins segment i to the next one; the last segment wraps to segment 0.
            const std::size_t next{i + 2 < size ? i + 1 : 0};
            CHECK_EQ(
                derivative_at_end(i), doctest::Approx(derivative_at_start(next)).epsilon(1E-12)
            );
        }
    }
}

TEST_CASE_TEMPLATE(
    "IntegralTest", Function, PiecewiseCubicFunction<double>, PiecewiseCubicFunction<double, 5>
) {
    constexpr std::size_t kSize{5};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);

    // Uneven steps, and boundary modes that leave y'' nonzero at either end when clamped.
    const std::vector<double> ts{0.0, 1.2, 2.0, 3.1, 4.0};
    const std::vector<double> ys{0.3, 1.7, -0.4, 0.9, 2.2};

    BoundaryMode<double> b0, bf;
    SUBCASE("Natural") {
        b0 = {2, 0.0};
        bf = {2, 0.0};
    }
    SUBCASE("Clamped") {
        b0 = {1, 2.0};
        bf = {1, -1.5};
    }

    const Function func{ts, ys, b0, bf};

    for (const auto& [lo, up] : kIntervals) {
        CAPTURE(lo);
        CAPTURE(up);
        CHECK_EQ(
            func.integral(lo, up),
            doctest::Approx(gaussLegendreIntegral(func, lo, up)).epsilon(1E-10)
        );
    }
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE("PeriodicInvalidArguments") {
    CHECK_THROWS_AS(
        PiecewiseCubicFunction<double>(
            periodic_tag{}, std::vector{0.0, 1.0}, std::vector{0.5, 0.5}
        ),
        std::invalid_argument
    );
    CHECK_NOTHROW(
        PiecewiseCubicFunction<double>(
            periodic_tag{}, std::vector{0.0, 1.0, 2.5}, std::vector{0.5, -0.4, 0.5}
        )
    );
    // A fixed N takes exactly N knots.
    CHECK_THROWS_AS(
        (PiecewiseCubicFunction<double, 4>(
            periodic_tag{}, std::vector{0.0, 1.0, 2.5}, std::vector{0.5, -0.4, 0.5}
        )),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        (PiecewiseCubicFunction<double, 4>(
            std::vector{0.0, 1.0, 2.5}, std::vector{0.5, -0.4, 1.0}
        )),
        std::invalid_argument
    );
    CHECK_NOTHROW((PiecewiseCubicFunction<double, 3>(
        periodic_tag{}, std::vector{0.0, 1.0, 2.5}, std::vector{0.5, -0.4, 0.5}
    )));
}
#endif

TEST_CASE_TEMPLATE(
    "Serialization", Function, PiecewiseCubicFunction<double>, PiecewiseCubicFunction<double, 41>
) {
    constexpr auto exact_func = [](double t) noexcept -> double {
        return 0.45 + 5.3 * t - 1.3 * t * t + 0.65 * t * t * t;
    };

    constexpr std::size_t kSize{41};
    static_assert(kExtentOf<Function> == std::dynamic_extent || kExtentOf<Function> == kSize);
    const std::vector<double> ts = linspace(-2.0, 2.0, kSize);
    std::vector<double> ys;
    for (double t : ts) {
        ys.emplace_back(exact_func(t));
    }

    const Function func{ts, ys};

    auto [data, out] = zpp::bits::data_out();
    out(func).or_throw();

    Function other_func;

    auto in = zpp::bits::in(data);
    in(other_func).or_throw();

    for (double t : ts) {
        CHECK_EQ(other_func(t), exact_func(t));
    }
}

TEST_CASE("MemoryResource") {
    const std::vector<double> ts{0.0, 1.0, 2.5, 3.0};
    const std::vector<double> ys{0.5, -0.4, 1.0, 0.5};
    std::pmr::monotonic_buffer_resource resource;
    // From here on, an allocation off resource throws.
    const DefaultResourceGuard guard{std::pmr::null_memory_resource()};

    const pmr::PiecewiseCubicFunction<double> func{ts, ys, &resource};
    const pmr::PiecewiseCubicFunction<double> periodic_func{periodic_tag{}, ts, ys, &resource};
    CHECK_EQ(func.get_allocator().resource(), &resource);
    CHECK_EQ(periodic_func.get_allocator().resource(), &resource);

    auto [data, out] = zpp::bits::data_out();
    out(func).or_throw();
    pmr::PiecewiseCubicFunction<double> other_func{&resource};
    auto in = zpp::bits::in(data);
    in(other_func).or_throw();
    CHECK_EQ(other_func.get_allocator().resource(), &resource);
    CHECK_EQ(other_func(1.7), func(1.7));
}

namespace {

// Arithmetic on a dynamic vector allocates: the values have a fixed size.
template <typename T>
concept ValidValue = requires { typename PiecewiseCubicFunction<T>; };

static_assert(ValidValue<double> && ValidValue<Vec2d> && !ValidValue<Vector<double>>);

} // namespace

} // namespace basjoo::math

auto main(int argc, const char* argv[]) -> int {
    cxxopts::Options options(
        "piecewise_cubic_function_test", "unit test of PiecewiseCubicFunction class"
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

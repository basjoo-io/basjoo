/**
 * @file test_chebyshev.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-02-07
 *
 * @copyright Copyright (c) 2024 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/chebyshev.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory_resource>
#include <numbers>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "cxxopts.hpp"
#include "matplot/matplot.h"
#include "zpp_bits.h"

#include "basjoo/math/utils.hpp"

#define DOCTEST_CONFIG_IMPLEMENT
#include "doctest/doctest.h"

namespace {

bool plot_graph{false};

constexpr std::size_t kSize{10};

// Whether T keeps its coefficients in a buffer sized at run time.
template <typename T>
constexpr bool kDynamic{decltype(std::declval<const T&>().coeffs())::extent == std::dynamic_extent};

// The gap allowed between two evaluations of the same coefficients: GCC contracts the Clenshaw
// recurrence into FMAs differently at different call sites.
template <typename T>
constexpr double kTol{100 * std::numeric_limits<T>::epsilon()};

// linspace accumulates its step, so its last sample can overshoot upper_bound, outside of which a
// Chebyshev evaluates to NaN.
template <typename T>
auto samplesOf(T lower_bound, T upper_bound, std::size_t num) -> std::vector<T> {
    std::vector<T> ts = basjoo::math::linspace(lower_bound, upper_bound, num);
    ts.back() = upper_bound;
    return ts;
}

auto createFigureHandle() -> matplot::figure_handle {
    matplot::figure_handle fig = matplot::figure(true);
    fig->backend()->run_command("unset warnings");
    fig->size(1600, 1000);
    return fig;
}

auto createAxesHandles(matplot::figure_handle& fig) -> std::vector<matplot::axes_handle> {
    std::vector<matplot::axes_handle> axes;
    axes.reserve(6);
    for (std::size_t i = 0; i < 6; ++i) {
        axes.emplace_back(fig->add_subplot(2, 3, i));
        axes[i]->grid(matplot::on);
        axes[i]->hold(matplot::on);
        axes[i]->font_size(12.0);
        axes[i]->x_axis().label_font_size(12.0);
        axes[i]->y_axis().label_font_size(12.0);
    }
    axes[0]->title("primitive func");
    axes[1]->title("primitive dfunc");
    axes[2]->title("primitive integral func");
    axes[3]->title("Chebyshev func");
    axes[4]->title("Chebyshev dfunc");
    axes[5]->title("Chebyshev integral func");
    return axes;
}

} // namespace

namespace basjoo::math {

TEST_CASE_TEMPLATE(
    "SinFunc", T, Chebyshev<double, kSize>, Chebyshev<double>, Chebyshev<float, kSize>,
    pmr::Chebyshev<double>
) {
    using value_type = T::value_type;
    const auto exact_sin = [](value_type t) -> value_type { return std::sin(t); };
    const value_type lower_bound{0.0}, upper_bound{std::numbers::pi_v<value_type> * 2};

    const T chebyshev_sin(kSize, exact_sin, lower_bound, upper_bound);
    const T chebyshev_dsin = chebyshev_sin.derivative();
    const T chebyshev_isin = chebyshev_sin.integral();

    CHECK_EQ(chebyshev_sin.size(), kSize);
    CHECK_EQ(chebyshev_sin.num_trunc(), kSize);
    CHECK_EQ(chebyshev_sin.lower_bound(), lower_bound);
    CHECK_EQ(chebyshev_sin.upper_bound(), upper_bound);

    CHECK_EQ(chebyshev_dsin.size(), kSize);
    CHECK_EQ(chebyshev_dsin.num_trunc(), kSize);
    CHECK_EQ(chebyshev_dsin.lower_bound(), lower_bound);
    CHECK_EQ(chebyshev_dsin.upper_bound(), upper_bound);

    CHECK_EQ(chebyshev_isin.size(), kSize);
    CHECK_EQ(chebyshev_isin.num_trunc(), kSize);
    CHECK_EQ(chebyshev_isin.lower_bound(), lower_bound);
    CHECK_EQ(chebyshev_isin.upper_bound(), upper_bound);

    const std::span<const value_type, kDynamic<T> ? std::dynamic_extent : kSize> coeffs{
        chebyshev_sin.coeffs()
    };
    CHECK_EQ(coeffs.size(), kSize);
    for (std::size_t i{0}; i < kSize; ++i) {
        CHECK_EQ(coeffs[i], chebyshev_sin.coeff(i));
    }

    // A fixed size can be left out of the constructor.
    if constexpr (requires { T(exact_sin, lower_bound, upper_bound); }) {
        const T other_chebyshev_sin(exact_sin, lower_bound, upper_bound);
        for (std::size_t i{0}; i < kSize; ++i) {
            CHECK_EQ(
                other_chebyshev_sin.coeff(i),
                doctest::Approx(chebyshev_sin.coeff(i)).epsilon(kTol<value_type>)
            );
        }
    }

    const std::size_t num_samples{1001};
    const std::vector<value_type> sample_ts = samplesOf(lower_bound, upper_bound, num_samples);
    for (const value_type t : sample_ts) {
        CHECK_EQ(chebyshev_sin(t), doctest::Approx(exact_sin(t)).epsilon(1E-3));
        CHECK_EQ(chebyshev_dsin(t), doctest::Approx(std::cos(t)).epsilon(1E-3));
        CHECK_EQ(chebyshev_isin(t), doctest::Approx(1.0 - std::cos(t)).epsilon(1E-3));
    }

    if (plot_graph) {
        using namespace matplot;
        const std::size_t num_plot{1001};
        const std::vector<value_type> plot_ts =
            samplesOf(chebyshev_sin.lower_bound(), chebyshev_sin.upper_bound(), num_plot);
        std::vector<double> plot_xs;
        plot_xs.reserve(num_plot);
        std::vector<double> plot_ys_0;
        plot_ys_0.reserve(num_plot);
        std::vector<double> plot_ys_1;
        plot_ys_1.reserve(num_plot);
        std::vector<double> plot_ys_2;
        plot_ys_2.reserve(num_plot);
        std::vector<double> plot_ys_3;
        plot_ys_3.reserve(num_plot);
        std::vector<double> plot_ys_4;
        plot_ys_4.reserve(num_plot);
        std::vector<double> plot_ys_5;
        plot_ys_5.reserve(num_plot);
        for (const value_type t : plot_ts) {
            plot_xs.push_back(t);
            plot_ys_0.push_back(exact_sin(t));
            plot_ys_1.push_back(std::cos(t));
            plot_ys_2.push_back(1.0 - std::cos(t));
            plot_ys_3.push_back(chebyshev_sin(t));
            plot_ys_4.push_back(chebyshev_dsin(t));
            plot_ys_5.push_back(chebyshev_isin(t));
        }

        figure_handle fig = createFigureHandle();
        std::vector<axes_handle> axes = createAxesHandles(fig);
        axes[0]->plot(plot_xs, plot_ys_0, "-")->line_width(2.0);
        axes[1]->plot(plot_xs, plot_ys_1, "-")->line_width(2.0);
        axes[2]->plot(plot_xs, plot_ys_2, "-")->line_width(2.0);
        axes[3]->plot(plot_xs, plot_ys_3, "-")->line_width(2.0);
        axes[4]->plot(plot_xs, plot_ys_4, "-")->line_width(2.0);
        axes[5]->plot(plot_xs, plot_ys_5, "-")->line_width(2.0);
        show();
    }
}

// A constant keeps one term; its derivative and integral used to index the coefficients out of
// bounds.
TEST_CASE_TEMPLATE(
    "ConstFunc", T, Chebyshev<double, kSize>, Chebyshev<double>, Chebyshev<float, kSize>,
    pmr::Chebyshev<double>
) {
    using value_type = T::value_type;
    const auto exact_const = [](value_type) -> value_type { return static_cast<value_type>(3.0); };
    const value_type lower_bound{-1.0}, upper_bound{2.0};
    // well above the rounding of the float coefficients that should vanish
    const value_type abs_tol{1E-4};

    const T chebyshev_const(kSize, exact_const, lower_bound, upper_bound, abs_tol);
    const T chebyshev_dconst = chebyshev_const.derivative();
    const T chebyshev_iconst = chebyshev_const.integral();

    CHECK_EQ(chebyshev_const.num_trunc(), 1);
    CHECK_EQ(chebyshev_dconst.size(), kSize);
    CHECK_EQ(chebyshev_dconst.num_trunc(), 1);
    CHECK_EQ(chebyshev_iconst.size(), kSize);
    CHECK_EQ(chebyshev_iconst.num_trunc(), 2);

    const std::size_t num_samples{101};
    const std::vector<value_type> sample_ts = samplesOf(lower_bound, upper_bound, num_samples);
    for (const value_type t : sample_ts) {
        CHECK_EQ(chebyshev_const(t), doctest::Approx(3.0).epsilon(1E-5));
        CHECK_EQ(chebyshev_dconst(t), 0.0);
        CHECK_EQ(chebyshev_iconst(t), doctest::Approx(3.0 * (t - lower_bound)).epsilon(1E-5));
    }
}

TEST_CASE_TEMPLATE(
    "Resize", T, Chebyshev<double, kSize>, Chebyshev<double>, Chebyshev<float, kSize>,
    pmr::Chebyshev<double>
) {
    using value_type = T::value_type;
    // even, so the odd coefficients vanish and the last one is truncated
    const auto runge = [](value_type t) -> value_type {
        return static_cast<value_type>(1.0) / (static_cast<value_type>(1.0) + 25 * t * t);
    };
    const value_type lower_bound{-1.0}, upper_bound{1.0};
    const value_type abs_tol{1E-4};

    T chebyshev_runge(kSize, runge, lower_bound, upper_bound, abs_tol);
    const T original_runge{chebyshev_runge};
    const std::size_t num_trunc{chebyshev_runge.num_trunc()};
    CHECK_EQ(num_trunc, kSize - 1);

    const std::size_t num_samples{101};
    const std::vector<value_type> sample_ts = samplesOf(lower_bound, upper_bound, num_samples);

    if constexpr (kDynamic<T>) {
        chebyshev_runge.resize(num_trunc);
        CHECK_EQ(chebyshev_runge.size(), num_trunc);
        CHECK_EQ(chebyshev_runge.num_trunc(), num_trunc);
        for (const value_type t : sample_ts) {
            CHECK_EQ(
                chebyshev_runge(t), doctest::Approx(original_runge(t)).epsilon(kTol<value_type>)
            );
        }

        chebyshev_runge.resize(kSize + 5);
        CHECK_EQ(chebyshev_runge.size(), kSize + 5);
        CHECK_EQ(chebyshev_runge.num_trunc(), num_trunc);
        for (std::size_t i{0}; i < num_trunc; ++i) {
            CHECK_EQ(chebyshev_runge.coeff(i), original_runge.coeff(i));
        }
        for (std::size_t i{num_trunc}; i < kSize + 5; ++i) {
            CHECK_EQ(chebyshev_runge.coeff(i), 0.0);
        }
        for (const value_type t : sample_ts) {
            CHECK_EQ(
                chebyshev_runge(t), doctest::Approx(original_runge(t)).epsilon(kTol<value_type>)
            );
        }

        chebyshev_runge.resize(3);
        CHECK_EQ(chebyshev_runge.size(), 3);
        CHECK_EQ(chebyshev_runge.num_trunc(), 3);
        for (const value_type t : sample_ts) {
            CHECK_EQ(
                chebyshev_runge(t), doctest::Approx(original_runge(t, 3)).epsilon(kTol<value_type>)
            );
        }
    } else {
        chebyshev_runge.resize(kSize);
        CHECK_EQ(chebyshev_runge.size(), kSize);
        CHECK_EQ(chebyshev_runge.num_trunc(), num_trunc);
        for (const value_type t : sample_ts) {
            CHECK_EQ(
                chebyshev_runge(t), doctest::Approx(original_runge(t)).epsilon(kTol<value_type>)
            );
        }
    }
}

TEST_CASE_TEMPLATE(
    "Serialization", T, Chebyshev<double, kSize>, Chebyshev<double>, Chebyshev<float, kSize>,
    pmr::Chebyshev<double>
) {
    using value_type = T::value_type;
    const auto exact_sin = [](value_type t) noexcept -> value_type { return std::sin(t); };
    const value_type lower_bound{0.0}, upper_bound{std::numbers::pi_v<value_type> * 2};

    const T chebyshev_sin(kSize, exact_sin, lower_bound, upper_bound);

    auto [data, out] = zpp::bits::data_out();
    out(chebyshev_sin).or_throw();

    T other_chebyshev_sin;

    auto in = zpp::bits::in(data);
    in(other_chebyshev_sin).or_throw();

    CHECK_EQ(other_chebyshev_sin.size(), chebyshev_sin.size());
    CHECK_EQ(other_chebyshev_sin.num_trunc(), chebyshev_sin.num_trunc());
    CHECK_EQ(other_chebyshev_sin.lower_bound(), chebyshev_sin.lower_bound());
    CHECK_EQ(other_chebyshev_sin.upper_bound(), chebyshev_sin.upper_bound());

    for (std::size_t i{0}; i < other_chebyshev_sin.size(); ++i) {
        CHECK_EQ(other_chebyshev_sin.coeff(i), chebyshev_sin.coeff(i));
    }
}

// The coefficients of a pmr::Chebyshev, and of what it builds, live on the memory resource it is
// given, not on the default one.
TEST_CASE_TEMPLATE("MemoryResource", T, pmr::Chebyshev<float>, pmr::Chebyshev<double>) {
    using value_type = T::value_type;
    const auto exact_sin = [](value_type t) -> value_type { return std::sin(t); };
    const value_type lower_bound{0.0}, upper_bound{std::numbers::pi_v<value_type> * 2};
    const value_type abs_tol{1E-8};

    std::pmr::monotonic_buffer_resource resource;
    T chebyshev_sin(kSize, exact_sin, lower_bound, upper_bound, abs_tol, &resource);
    CHECK_EQ(chebyshev_sin.get_allocator().resource(), &resource);
    CHECK_EQ(chebyshev_sin.derivative().get_allocator().resource(), &resource);
    CHECK_EQ(chebyshev_sin.integral().get_allocator().resource(), &resource);

    auto [data, out] = zpp::bits::data_out();
    out(chebyshev_sin).or_throw();

    T other_chebyshev_sin{&resource};
    auto in = zpp::bits::in(data);
    in(other_chebyshev_sin).or_throw();
    CHECK_EQ(other_chebyshev_sin.get_allocator().resource(), &resource);
    CHECK_EQ(other_chebyshev_sin.size(), chebyshev_sin.size());
    for (std::size_t i{0}; i < other_chebyshev_sin.size(); ++i) {
        CHECK_EQ(other_chebyshev_sin.coeff(i), chebyshev_sin.coeff(i));
    }

    chebyshev_sin.resize(kSize + 2);
    CHECK_EQ(chebyshev_sin.get_allocator().resource(), &resource);
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE_TEMPLATE(
    "InvalidArguments", T, Chebyshev<double, kSize>, Chebyshev<double>, Chebyshev<float, kSize>,
    pmr::Chebyshev<double>
) {
    using value_type = T::value_type;
    const auto exact_sin = [](value_type t) -> value_type { return std::sin(t); };
    const value_type lower_bound{0.0}, upper_bound{std::numbers::pi_v<value_type> * 2};
    const value_type t{1.0};

    T chebyshev_sin(kSize, exact_sin, lower_bound, upper_bound);
    if constexpr (kDynamic<T>) {
        CHECK_THROWS_AS(T(1, exact_sin, lower_bound, upper_bound), std::invalid_argument);
        CHECK_THROWS_AS(chebyshev_sin.resize(1), std::invalid_argument);
    } else {
        CHECK_THROWS_AS(T(kSize + 1, exact_sin, lower_bound, upper_bound), std::invalid_argument);
        CHECK_THROWS_AS(chebyshev_sin.resize(kSize + 1), std::invalid_argument);
    }
    CHECK_THROWS_AS(chebyshev_sin(t, 0), std::invalid_argument);
    CHECK_THROWS_AS(chebyshev_sin(t, kSize + 1), std::invalid_argument);

    const T empty_chebyshev;
    CHECK_THROWS_AS(empty_chebyshev(t), std::invalid_argument);
    CHECK_THROWS_AS(empty_chebyshev.derivative(), std::invalid_argument);
    CHECK_THROWS_AS(empty_chebyshev.integral(), std::invalid_argument);
}
#endif

// A fixed number of coefficients allocates nothing: the constructors throw only through the size
// check, or through the function they sample.
static_assert(std::is_nothrow_constructible_v<
              Chebyshev<double, 8>, decltype([](double x) noexcept { return x; }), double, double>);
static_assert(!std::is_nothrow_constructible_v<
              Chebyshev<double, 8>, decltype([](double x) { return x; }), double, double>);
static_assert(
    std::is_nothrow_constructible_v<
        Chebyshev<double, 8>, std::size_t, decltype([](double x) noexcept { return x; }), double,
        double> == !BASJOO_CHECK_PARAMS
);
static_assert(!std::is_nothrow_constructible_v<
              Chebyshev<double>, std::size_t, decltype([](double x) noexcept { return x; }), double,
              double>);
static_assert(std::is_nothrow_copy_constructible_v<Chebyshev<double, 8>>);
static_assert(!std::is_nothrow_copy_constructible_v<Chebyshev<double>>);

} // namespace basjoo::math

auto main(int argc, const char* argv[]) -> int {
    cxxopts::Options options("chebyshev_test", "unit test of Chebyshev class");
    options.allow_unrecognised_options(); // doctest reads its own flags from argv below
    options.add_options()(
        "plot-graph", "plot test graph", cxxopts::value<bool>()->default_value("false")
    );
    cxxopts::ParseResult result = options.parse(argc, argv);
    plot_graph = result["plot-graph"].as<bool>();
    doctest::Context context(argc, argv);
    return context.run();
}

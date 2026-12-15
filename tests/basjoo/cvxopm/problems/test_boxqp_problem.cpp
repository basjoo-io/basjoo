/**
 * @file cvxopm/problems/test_boxqp_problem.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit test of BoxQpProblem.
 * @version 0.1
 * @date 2026-12-09
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/problems/boxqp_problem.hpp"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::cvxopm {

namespace {

template <typename P>
constexpr auto ndims() -> std::size_t {
    constexpr std::size_t e{P::extents_type::static_extent(0)};
    return e == std::dynamic_extent ? 4 : e;
}

// f(x) = sum_i (i + 1) x_i^2 + x_0 x_1 - (i + 1) x_i + 0.5, H = diag(2 (i + 1)) + the x_0 x_1 term.
template <typename P>
auto objectiveOf() -> ::basjoo::math::QuadraticMdFunction<P> {
    constexpr std::size_t n{ndims<P>()};
    ::basjoo::math::QuadraticMdFunction<P> objective(n);
    objective.updateBias(0.5);
    for (std::size_t i{0}; i < n; ++i) {
        objective.updateQuadraticCoeff(i, i, static_cast<double>(i + 1));
        objective.updateLinearCoeff(i, -static_cast<double>(i + 1));
    }
    objective.updateQuadraticCoeff(0, 1, 1.0);
    return objective;
}

template <typename P>
auto filled(typename P::value_type value) -> P {
    return P(ndims<P>(), value, typename P::allocator_type{});
}

} // namespace

TEST_CASE_TEMPLATE(
    "CostAndAccessorsTest", P, ::basjoo::math::pmr::Vector<float>,
    ::basjoo::math::pmr::Vector<double>, ::basjoo::math::pmr::Vector<long double>,
    ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<double, std::size_t, 4>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};
    const ::basjoo::math::QuadraticMdFunction<P> objective{objectiveOf<P>()};
    const BoxQpProblem<P> problem{objective, filled<P>(-1.0), filled<P>(2.0)};

    CHECK_EQ(problem.num_variables(), n);
    for (std::size_t i{0}; i < n; ++i) {
        CHECK_EQ(problem.lower_bounds()[i], static_cast<T>(-1.0));
        CHECK_EQ(problem.upper_bounds()[i], static_cast<T>(2.0));
        CHECK_EQ(problem.objective_function().linearCoeff(i), objective.linearCoeff(i));
        for (std::size_t j{0}; j < n; ++j) {
            CHECK_EQ(
                problem.objective_function().quadraticCoeff(i, j), objective.quadraticCoeff(i, j)
            );
        }
    }
    P x{filled<P>(0.0)};
    for (std::size_t i{0}; i < n; ++i) {
        x[i] = static_cast<T>(0.25) * static_cast<T>(i) - static_cast<T>(0.5);
    }
    CHECK_EQ(problem.cost(x), objective.eval(x));
}

TEST_CASE_TEMPLATE(
    "ValidateTest", P, ::basjoo::math::pmr::Vector<double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<double, std::size_t, 4>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};
    constexpr T kInf{std::numeric_limits<T>::infinity()};
    P lower{filled<P>(-1.0)};
    P upper{filled<P>(2.0)};
    lower[n - 1] = -kInf;
    upper[0] = kInf;
    const BoxQpProblem<P> problem{objectiveOf<P>(), lower, upper};

    CHECK(problem.validate(filled<P>(0.0)));
    // On the bounds and far along an infinite side.
    P x{filled<P>(-1.0)};
    x[0] = static_cast<T>(1.0E30);
    x[n - 1] = static_cast<T>(-1.0E30);
    CHECK(problem.validate(x));
    x = filled<P>(2.0);
    CHECK(problem.validate(x));
    // Off either finite side, and NaN.
    x = filled<P>(0.0);
    x[n - 1] = static_cast<T>(2.5);
    CHECK_FALSE(problem.validate(x));
    x = filled<P>(0.0);
    x[0] = static_cast<T>(-1.5);
    CHECK_FALSE(problem.validate(x));
    x = filled<P>(0.0);
    x[0] = std::numeric_limits<T>::quiet_NaN();
    CHECK_FALSE(problem.validate(x));
    if constexpr (P::extents_type::static_extent(0) == std::dynamic_extent) {
        CHECK_FALSE(problem.validate(P(n + 1, 0.0)));
    }
}

TEST_CASE_TEMPLATE(
    "SerializationTest", P, ::basjoo::math::pmr::Vector<double>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vector<float, std::size_t, 4>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};
    P lower{filled<P>(-1.0)};
    lower[0] = -std::numeric_limits<T>::infinity();
    const BoxQpProblem<P> problem{objectiveOf<P>(), lower, filled<P>(3.0)};

    auto [data, out] = zpp::bits::data_out();
    out(problem).or_throw();
    BoxQpProblem<P> other{};
    auto in = zpp::bits::in(data);
    in(other).or_throw();

    CHECK_EQ(other.num_variables(), problem.num_variables());
    for (std::size_t i{0}; i < n; ++i) {
        CHECK_EQ(other.lower_bounds()[i], problem.lower_bounds()[i]);
        CHECK_EQ(other.upper_bounds()[i], problem.upper_bounds()[i]);
    }
    const P x{filled<P>(0.5)};
    CHECK_EQ(other.cost(x), problem.cost(x));
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE("RejectsInvalidArguments") {
    using P = ::basjoo::math::pmr::Vector<double>;

    SUBCASE("MismatchedSizes") {
        CHECK_THROWS_AS(
            BoxQpProblem<P>(objectiveOf<P>(), P(3, -1.0), P(4, 1.0)), std::invalid_argument
        );
        CHECK_THROWS_AS(
            BoxQpProblem<P>(objectiveOf<P>(), P(4, -1.0), P(5, 1.0)), std::invalid_argument
        );
    }
    SUBCASE("LowerAboveUpper") {
        P lower(4, -1.0);
        lower[2] = 2.0;
        CHECK_THROWS_AS(BoxQpProblem<P>(objectiveOf<P>(), lower, P(4, 1.0)), std::invalid_argument);
    }
    SUBCASE("NaNBound") {
        P upper(4, 1.0);
        upper[1] = std::numeric_limits<double>::quiet_NaN();
        CHECK_THROWS_AS(
            BoxQpProblem<P>(objectiveOf<P>(), P(4, -1.0), upper), std::invalid_argument
        );
    }
    SUBCASE("InfiniteBoundsAndAPointBox") {
        P lower(4, -std::numeric_limits<double>::infinity());
        lower[3] = 0.5;
        P upper(4, std::numeric_limits<double>::infinity());
        upper[3] = 0.5;
        CHECK_NOTHROW(BoxQpProblem<P>(objectiveOf<P>(), lower, upper));
    }
}
#endif

// The objective evaluates without allocating for a fixed size only.
static_assert(noexcept(std::declval<const BoxQpProblem<::basjoo::math::Vec2d>&>()
                           .cost(::basjoo::math::Vec2d{})));
static_assert(!noexcept(std::declval<const BoxQpProblem<::basjoo::math::Vector<double>>&>()
                            .cost(std::declval<const ::basjoo::math::Vector<double>&>())));

} // namespace basjoo::cvxopm

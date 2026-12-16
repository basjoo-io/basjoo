/**
 * @file test_linear_mdfunction.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-09-07
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/math/mdfunctions/linear_mdfunction.hpp"

#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/dense/vector.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

TEST_CASE_TEMPLATE(
    "Basic", T, Vector<float, std::size_t, 5>, Vector<double, std::size_t, 5>,
    Vector<float, std::size_t, std::dynamic_extent>,
    Vector<double, std::size_t, std::dynamic_extent>
) {
    T linear_coeffs(5);
    linear_coeffs[0] = 674.0;
    linear_coeffs[1] = -194.45;
    linear_coeffs[2] = 22.55;
    linear_coeffs[3] = 1.056;
    linear_coeffs[4] = -0.47656;

    LinearMdFunction<T> linear_mdfunction{1.264, linear_coeffs};

    CHECK_EQ(linear_mdfunction.ndims(), 5);

    CHECK_EQ(linear_mdfunction.bias(), doctest::Approx(1.264).epsilon(1E-6));
    for (std::size_t i{0}; i < 5; ++i) {
        CHECK_EQ(linear_mdfunction.linearCoeff(i), doctest::Approx(linear_coeffs[i]).epsilon(1E-6));
    }

    linear_mdfunction.updateBias(103.984);
    linear_mdfunction.updateLinearCoeff(3, 2.475);

    CHECK_NE(linear_mdfunction.bias(), doctest::Approx(1.264).epsilon(1E-6));
    CHECK_NE(linear_mdfunction.linearCoeff(3), doctest::Approx(linear_coeffs[3]).epsilon(1E-6));

    CHECK_EQ(linear_mdfunction.bias(), doctest::Approx(103.984).epsilon(1E-6));
    CHECK_EQ(linear_mdfunction.linearCoeff(3), doctest::Approx(2.475).epsilon(1E-6));

    linear_mdfunction.updateBias(1.264);
    linear_mdfunction.updateLinearCoeff(3, 1.056);

    T x(5);
    x[0] = 365.0;
    x[1] = -586.44;
    x[2] = 0.0;
    x[3] = 35.46;
    x[4] = -75.468;

    CHECK_EQ(linear_mdfunction(x), doctest::Approx(linear_coeffs.dot(x) + 1.264).epsilon(1E-6));

    const T gradient{linear_mdfunction.gradient(x)};
    for (std::size_t i{0}; i < 5; ++i) {
        CHECK_EQ(gradient[i], doctest::Approx(linear_coeffs[i]).epsilon(1E-6));
    }

    for (std::size_t i{0}; i < 5; ++i) {
        CHECK_EQ(linear_mdfunction.gradient(x, i), doctest::Approx(linear_coeffs[i]).epsilon(1E-6));
    }
}

TEST_CASE_TEMPLATE(
    "Serialization", T, Vector<float, std::size_t, 5>, Vector<double, std::size_t, 5>,
    Vector<float, std::size_t, std::dynamic_extent>,
    Vector<double, std::size_t, std::dynamic_extent>
) {
    T linear_coeffs(5);
    linear_coeffs[0] = 674.0;
    linear_coeffs[1] = -194.45;
    linear_coeffs[2] = 22.55;
    linear_coeffs[3] = 1.056;
    linear_coeffs[4] = -0.47656;

    LinearMdFunction<T> linear_mdfunction{1.264, linear_coeffs};

    auto [data, out] = zpp::bits::data_out();
    out(linear_mdfunction).or_throw();

    LinearMdFunction<T> other_Linear_mdfunction;
    auto in = zpp::bits::in(data);
    in(other_Linear_mdfunction).or_throw();

    CHECK_EQ(linear_mdfunction.bias(), other_Linear_mdfunction.bias());
    for (std::size_t i{0}; i < 5; ++i) {
        CHECK_EQ(linear_mdfunction.linearCoeff(i), other_Linear_mdfunction.linearCoeff(i));
    }
}

// A fixed size neither allocates nor checks more than the size; a dynamic one allocates.
TEST_CASE_TEMPLATE(
    "reshape and assign take a number of dimensions", T, Vec2d, Vec3d,
    Vector<double, std::size_t, 5>, Vector<double, std::size_t, std::dynamic_extent>
) {
    constexpr bool kFixed{T::rank_dynamic() == 0};
    constexpr std::size_t kNumDims{kFixed ? T::static_extent(0) : 4};
    static_assert(
        noexcept(std::declval<LinearMdFunction<T>&>().reshape(kNumDims)) ==
        (kFixed && !BASJOO_CHECK_PARAMS)
    );
    static_assert(
        noexcept(std::declval<LinearMdFunction<T>&>().assign(kNumDims, 1.0)) ==
        (kFixed && !BASJOO_CHECK_PARAMS)
    );
    static_assert(noexcept(std::declval<const LinearMdFunction<T>&>().gradient(T{})) == kFixed);
    static_assert(std::is_nothrow_copy_constructible_v<LinearMdFunction<T>> == kFixed);

    LinearMdFunction<T> mdfunction;
    mdfunction.reshape(kNumDims);
    CHECK_EQ(mdfunction.ndims(), kNumDims);
    mdfunction.assign(kNumDims, 2.5);
    CHECK_EQ(mdfunction.ndims(), kNumDims);
    for (std::size_t i{0}; i < kNumDims; ++i) {
        CHECK_EQ(mdfunction.linearCoeff(i), 2.5);
    }
}

} // namespace basjoo::math

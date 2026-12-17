/**
 * @file test_vector.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-04-08
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/dense/dense_formatter.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/type_traits.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <format>
#include <memory_resource>
#include <span>
#include <sstream>
#include <type_traits>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

constexpr std::size_t kNRows{16};

constexpr std::array<double, kNRows> kRealValues{-281.2042, 201.0305,  860.8241,  574.7355,
                                                 -478.0013, 922.1276,  297.3931,  82.7102,
                                                 20.8434,   178.7692,  -637.5437, -287.4113,
                                                 417.9586,  -963.2638, 852.9532,  -409.2006};

constexpr std::array<double, kNRows> kImagValues{941.3074,  219.3982,  -898.9647, 512.4636,
                                                 -862.3371, -639.5703, 820.1686,  524.2200,
                                                 575.2414,  219.9055,  -736.2512, -789.8754,
                                                 -511.0101, -449.6304, 651.3532,  -448.5029};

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

} // namespace

namespace basjoo::math {

using namespace std::literals::complex_literals;

// clang-format off
TEST_CASE_TEMPLATE("VectorTest", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 16>, Vector<float, std::size_t, std::dynamic_extent>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<float>, std::size_t, 16>, Vector<std::complex<double>, std::size_t, 16>,
    Vector<std::complex<float>, std::size_t, std::dynamic_extent>, Vector<std::complex<double>, std::size_t, std::dynamic_extent>,
    Vector<double, int, 16>, Vector<std::complex<float>, int, std::dynamic_extent>) {
    // clang-format on

    T b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            b[i] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            b[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }

    CHECK(b.identicalTo(b * 1.000000001));
    CHECK_FALSE(b.identicalTo(b * 1.0000001));

    const T b_conj = b.conjugated();
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(b_conj[i], doctest::Approx(kRealValues[i]).epsilon(6E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(b_conj[i], doctest::Approx(kRealValues[i]).epsilon(1E-16));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            const typename T::value_type& val{b_conj[i]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(6E-8));
            CHECK_EQ(val.imag(), doctest::Approx(-kImagValues[i]).epsilon(6E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            const typename T::value_type& val{b_conj[i]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(1E-16));
            CHECK_EQ(val.imag(), doctest::Approx(-kImagValues[i]).epsilon(1E-16));
        }
    }

    // Strided reading through a matrix column block (replaces the old strided
    // VectorView case): a 4x4 column-major matrix's column slice exposes the
    // same stride-4 access pattern — element k sits at storage offset 4 + 4k.
    Matrix<
        typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
        std::layout_left>
        square{4, 4, typename T::value_type{0.0}};
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            square.data()[i] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            square.data()[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }
    auto col_block{square.submdspan(
        std::pair<std::size_t, std::size_t>{0, 1}, std::pair<std::size_t, std::size_t>{1, 4}
    )};
    CHECK_EQ(col_block.stride(1), 4);
    for (std::size_t i{0}; i < 3; ++i) {
        if constexpr (std::is_arithmetic_v<typename T::value_type>) {
            CHECK_EQ(b[4 + 4 * i], col_block[0, i]);
        } else {
            CHECK_EQ(b[4 + 4 * i].real(), col_block[0, i].real());
            CHECK_EQ(b[4 + 4 * i].imag(), col_block[0, i].imag());
        }
    }

    const T result = (b * 10.5634) + (b / 5.34) - (b * 0.67);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(
                result[i], doctest::Approx(b[i] * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(
                result[i], doctest::Approx(b[i] * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            CHECK_EQ(
                result[i].real(),
                doctest::Approx(b[i].real() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
            );
            CHECK_EQ(
                result[i].imag(),
                doctest::Approx(b[i].imag() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            CHECK_EQ(
                result[i].real(),
                doctest::Approx(b[i].real() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
            );
            CHECK_EQ(
                result[i].imag(),
                doctest::Approx(b[i].imag() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
            );
        }
    }

    auto [data, out] = zpp::bits::data_out();
    out(b).or_throw();

    T other_b;
    auto in = zpp::bits::in(data);
    in(other_b).or_throw();

    CHECK_EQ(b, other_b);
}

// clang-format off
TEST_CASE_TEMPLATE("operator value categories reuse rvalue operand storage", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 16>, Vector<float, std::size_t, std::dynamic_extent>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<float>, std::size_t, 16>, Vector<std::complex<double>, std::size_t, 16>,
    Vector<std::complex<float>, std::size_t, std::dynamic_extent>, Vector<std::complex<double>, std::size_t, std::dynamic_extent>,
    Vector<double, int, 16>, Vector<std::complex<float>, int, std::dynamic_extent>) {
    // clang-format on

    T a(kNRows);
    T b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            a[i] = kRealValues[i];
            b[i] = kImagValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            a[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
            b[i] = typename T::value_type(kImagValues[i], kRealValues[i]);
        }
    }

    SUBCASE("lvalue + lvalue returns an independent object") {
        const T expected = a + b;
        CHECK(expected.identicalTo(a + b));
        CHECK(&expected != &a);
        CHECK(&expected != &b);
    }

    SUBCASE("lvalue + rvalue reuses the rvalue operand") {
        T c{b};
        const T expected = a + c;
        T&& r = a + std::move(c);
        static_assert(std::is_same_v<decltype((a + std::move(c))), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("rvalue + lvalue reuses the rvalue self") {
        T d{a};
        const T expected = d + b;
        T&& r = std::move(d) + b;
        static_assert(std::is_same_v<decltype((std::move(d) + b)), T&&>);
        CHECK(&r == &d);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("rvalue + rvalue reuses the rvalue self") {
        T d{a};
        const T expected = d + b;
        T&& r = std::move(d) + T(b);
        CHECK(&r == &d);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("lvalue - rvalue reuses the rvalue operand") {
        T c{b};
        const T expected = a - c;
        T&& r = a - std::move(c);
        static_assert(std::is_same_v<decltype((a - std::move(c))), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("unary minus on rvalue reuses the operand") {
        T c{a};
        const T expected = -c;
        T&& r = -std::move(c);
        static_assert(std::is_same_v<decltype((-std::move(c))), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("unary minus negates every element") {
        const T r = -a;
        for (std::size_t i{0}; i < a.size(); ++i) {
            CHECK_EQ(r.data()[i], -a.data()[i]);
        }
    }

    SUBCASE("rvalue * scalar reuses the operand") {
        T c{a};
        const T expected = c * 2.0;
        T&& r = std::move(c) * 2.0;
        static_assert(std::is_same_v<decltype((std::declval<T&&>() * 2.0)), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("scalar * rvalue reuses the operand") {
        T c{b};
        const T expected = 3.0 * c;
        T&& r = 3.0 * std::move(c);
        static_assert(std::is_same_v<decltype((3.0 * std::declval<T&&>())), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("rvalue / scalar reuses the operand") {
        T c{a};
        const T expected = c / 2.0;
        T&& r = std::move(c) / 2.0;
        static_assert(std::is_same_v<decltype((std::declval<T&&>() / 2.0)), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("conjugated on rvalue reuses the operand") {
        T c{b};
        const T expected = c.conjugated();
        T&& r = std::move(c).conjugated();
        static_assert(std::is_same_v<decltype((std::declval<T&&>().conjugated())), T&&>);
        CHECK(&r == &c);
        CHECK(r.identicalTo(expected));
    }
}

// clang-format off
TEST_CASE_TEMPLATE("span and subspan expose contiguous storage with static extent", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 16>, Vector<float, std::size_t, std::dynamic_extent>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<float>, std::size_t, 16>, Vector<std::complex<double>, std::size_t, 16>,
    Vector<std::complex<float>, std::size_t, std::dynamic_extent>, Vector<std::complex<double>, std::size_t, std::dynamic_extent>,
    Vector<double, int, 16>, Vector<std::complex<float>, int, std::dynamic_extent>) {
    // clang-format on

    T b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            b[i] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            b[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }

    using span_type = decltype(std::span<const typename T::value_type>{b});
    using const_span_type = decltype(std::span<const typename T::value_type>{std::as_const(b)});
    static_assert(std::is_same_v<typename span_type::element_type, const typename T::value_type>);
    static_assert(
        std::is_same_v<typename const_span_type::element_type, const typename T::value_type>
    );
    if constexpr (span_type::extent == std::dynamic_extent) {
        static_assert(span_type::extent == std::dynamic_extent);
    } else {
        static_assert(span_type::extent == kNRows);
    }
    const std::span<const typename T::value_type> b_view{b};
    CHECK_EQ(b_view.data(), b.data());
    CHECK_EQ(b_view.size(), kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_arithmetic_v<typename T::value_type>) {
            CHECK_EQ(b[i], b_view[i]);
        } else {
            CHECK_EQ(b[i].real(), b_view[i].real());
            CHECK_EQ(b[i].imag(), b_view[i].imag());
        }
    }
    std::span<typename T::value_type> b_mut_view{b};
    b_mut_view[0] = b[0];
    CHECK_EQ(b_mut_view[0], b[0]);

    SUBCASE("vector construction from a matrix mdspan requires vector-like shape") {
        using pair_type = std::pair<std::size_t, std::size_t>;
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            std::layout_left>
            square{4, 4, typename T::value_type{0.0}};
        for (std::size_t i{0}; i < kNRows; ++i) {
            if constexpr (std::is_floating_point_v<typename T::value_type>) {
                square.data()[i] = kRealValues[i];
            }
            if constexpr (isComplexArithmeticV<typename T::value_type>) {
                square.data()[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
            }
        }
        // a full row (1x16) and a full column (16x1) both convert to the vector
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            std::layout_right>
            row_like{1, kNRows, typename T::value_type{0.0}};
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            std::layout_left>
            col_like{kNRows, 1, typename T::value_type{0.0}};
        for (std::size_t i{0}; i < kNRows; ++i) {
            if constexpr (std::is_floating_point_v<typename T::value_type>) {
                row_like.data()[i] = kRealValues[i];
                col_like.data()[i] = kRealValues[i];
            }
            if constexpr (isComplexArithmeticV<typename T::value_type>) {
                row_like.data()[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
                col_like.data()[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
            }
        }
        T from_row{row_like.submdspan(pair_type{0, 1}, pair_type{0, kNRows})};
        T from_col{col_like.submdspan(pair_type{0, kNRows}, pair_type{0, 1})};
        for (std::size_t i{0}; i < kNRows; ++i) {
            if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                CHECK_EQ(b[i], from_row[i]);
                CHECK_EQ(b[i], from_col[i]);
            } else {
                CHECK_EQ(b[i].real(), from_row[i].real());
                CHECK_EQ(b[i].imag(), from_row[i].imag());
                CHECK_EQ(b[i].real(), from_col[i].real());
                CHECK_EQ(b[i].imag(), from_col[i].imag());
            }
        }
#if BASJOO_CHECK_PARAMS == 1
        CHECK_THROWS_AS(
            T(square.submdspan(pair_type{0, 2}, pair_type{0, 2})), std::invalid_argument
        );
#endif
    }

    SUBCASE("subspan returns a contiguous view of count elements from offset") {
        auto sub{b.subspan(4, 5)};
        static_assert(std::is_same_v<typename decltype(sub)::element_type, typename T::value_type>);
        static_assert(decltype(sub)::extent == std::dynamic_extent);
        CHECK_EQ(sub.size(), 5);
        CHECK_EQ(sub.data(), b.data() + 4);
        for (std::size_t k{0}; k < 5; ++k) {
            if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                CHECK_EQ(b[4 + k], sub[k]);
            } else {
                CHECK_EQ(b[4 + k].real(), sub[k].real());
                CHECK_EQ(b[4 + k].imag(), sub[k].imag());
            }
        }
        auto empty{b.subspan(7, 0)};
        CHECK(empty.empty());
        auto tail{b.subspan(3)};
        CHECK_EQ(tail.data(), b.data() + 3);
        CHECK_EQ(tail.size(), kNRows - 3);
        auto whole{b.subspan(0, kNRows)};
        CHECK_EQ(whole.data(), b.data());
        CHECK_EQ(whole.size(), kNRows);

        auto const_sub{std::as_const(b).subspan(1, 2)};
        static_assert(
            std::is_same_v<typename decltype(const_sub)::element_type, const typename T::value_type>
        );

        auto static_sub{b.template subspan<4, 5>()};
        static_assert(decltype(static_sub)::extent == 5);
        CHECK_EQ(static_sub.data(), b.data() + 4);
        auto static_tail{b.template subspan<3>()};
        if constexpr (T::static_extent(0) == std::dynamic_extent) {
            static_assert(decltype(static_tail)::extent == std::dynamic_extent);
        } else {
            static_assert(decltype(static_tail)::extent == kNRows - 3);
        }
        CHECK_EQ(static_tail.size(), kNRows - 3);
    }

    SUBCASE("first and last return leading and trailing views") {
        auto head{b.first(3)};
        auto tail{b.last(3)};
        CHECK_EQ(head.data(), b.data());
        CHECK_EQ(head.size(), 3);
        CHECK_EQ(tail.data(), b.data() + kNRows - 3);
        CHECK_EQ(tail.size(), 3);
        auto static_head{b.template first<2>()};
        auto static_tail{b.template last<2>()};
        static_assert(decltype(static_head)::extent == 2);
        static_assert(decltype(static_tail)::extent == 2);
        CHECK_EQ(static_head.data(), b.data());
        CHECK_EQ(static_tail.data(), b.data() + kNRows - 2);
    }

#if BASJOO_CHECK_PARAMS == 1
    SUBCASE("subspan, first and last validate the range") {
        CHECK_THROWS_AS(b.subspan(kNRows + 1), std::out_of_range);
        CHECK_THROWS_AS(b.subspan(5, kNRows), std::out_of_range);
        CHECK_THROWS_AS(b.first(kNRows + 1), std::out_of_range);
        CHECK_THROWS_AS(b.last(kNRows + 1), std::out_of_range);
    }
#endif
}

// Implicit conversion to std::span keeps the static extent of the vector; Vec2/Vec3 convert too.
static_assert(std::is_convertible_v<Vector<double, std::size_t, 16>, std::span<double, 16>>);
static_assert(
    std::is_convertible_v<const Vector<double, std::size_t, 16>, std::span<const double, 16>>
);
static_assert(
    std::is_convertible_v<Vector<double, std::size_t, std::dynamic_extent>, std::span<double>>
);
static_assert(std::is_convertible_v<
              const Vector<double, std::size_t, std::dynamic_extent>, std::span<const double>>);
static_assert(std::is_convertible_v<const Vec2d, std::span<const double, 2>>);
static_assert(std::is_convertible_v<const Vec2d, std::span<const double>>);
static_assert(std::is_convertible_v<Vec3d, std::span<double>>);
static_assert(!std::ranges::range<Vec2d> && !std::ranges::range<Vec3d>);

// A fixed size gives its extent without an object through static_extent(), as std::mdspan does,
// and answers the other queries in constant expressions.
using V5 = Vector<double, std::size_t, 5>;
constexpr V5 kV5;
static_assert(V5::static_extent(0) == 5);
static_assert(kV5.size() == 5 && kV5.extent(0) == 5 && kV5.stride() == 1);
static_assert(!kV5.empty() && Vector<double, std::size_t, 0>{}.empty());
static_assert(kV5.is_unique() && kV5.is_exhaustive() && kV5.is_strided());
static_assert(std::is_same_v<decltype(kV5.extents()), V5::extents_type>);
static_assert(std::is_same_v<decltype(kV5.mapping()), V5::mapping_type>);
static_assert(std::is_same_v<decltype(kV5.get_allocator()), V5::allocator_type>);

// clang-format off
TEST_CASE_TEMPLATE("vectors are not ranges but iterate through std::span", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 16>, Vector<float, std::size_t, std::dynamic_extent>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<float>, std::size_t, 16>, Vector<std::complex<double>, std::size_t, 16>,
    Vector<std::complex<float>, std::size_t, std::dynamic_extent>, Vector<std::complex<double>, std::size_t, std::dynamic_extent>,
    Vector<double, int, 16>, Vector<std::complex<float>, int, std::dynamic_extent>) {
    // clang-format on
    static_assert(!std::ranges::range<T>);
    static_assert(std::is_same_v<typename T::element_type, typename T::value_type>);
    T b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            b[i] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            b[i] = typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }
    CHECK_EQ(b.data_handle(), b.data());
    CHECK_EQ(std::as_const(b).data_handle(), b.data());

    const std::span<const typename T::value_type> view{std::as_const(b)};
    static_assert(std::ranges::contiguous_range<decltype(view)>);
    CHECK_EQ(view.data(), b.data());
    CHECK_EQ(view.size(), kNRows);
    double total{0.0};
    for (const auto& x : view) {
        total += std::norm(x);
    }
    CHECK_EQ(total, doctest::Approx(b.euclideanSqr()).epsilon(1E-6));
}

// clang-format off
TEST_CASE_TEMPLATE("abs and norm return the real-valued Euclidean magnitude", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 16>, Vector<float, std::size_t, std::dynamic_extent>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<float>, std::size_t, 16>, Vector<std::complex<double>, std::size_t, 16>,
    Vector<std::complex<float>, std::size_t, std::dynamic_extent>, Vector<std::complex<double>, std::size_t, std::dynamic_extent>,
    Vector<double, int, 16>, Vector<std::complex<float>, int, std::dynamic_extent>) {
    // clang-format on
    using value_type = typename T::value_type;

    T b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<value_type>) {
            b[i] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<value_type>) {
            b[i] = value_type(kRealValues[i], kImagValues[i]);
        }
    }

    using norm_type = detail::DenseNormTraitT<value_type>;
    static_assert(std::is_same_v<decltype(abs(b)), norm_type>);
    static_assert(std::is_same_v<decltype(norm(b)), norm_type>);
    static_assert(std::is_floating_point_v<norm_type>);
    CHECK_EQ(abs(b), b.euclidean());
    CHECK_EQ(std::abs(b), b.euclidean());
    CHECK_EQ(norm(b), b.euclideanSqr());
    CHECK_EQ(std::norm(b), b.euclideanSqr());
}

TEST_CASE("std::format prints [a, b, c] and applies the spec to every element") {
    const Vector<double> v{1.5, -2.0, 3.25};
    CHECK_EQ(std::format("{}", v), "[1.5, -2, 3.25]");
    CHECK_EQ(std::format("{:.2f}", v), "[1.50, -2.00, 3.25]");
    CHECK_EQ(std::format("{:>6}", v), "[   1.5,     -2,   3.25]");

    const Vector<double, std::size_t, 4> w{1.0, 2.0, 3.0, 4.0};
    CHECK_EQ(std::format("{}", w), "[1, 2, 3, 4]");

    const Vector<std::complex<double>> c{{1.0, 2.0}, {3.0, -4.0}};
    CHECK_EQ(std::format("{}", c), "[(1+2i), (3-4i)]");
    CHECK_EQ(std::format("{:.1f}", c), "[(1.0+2.0i), (3.0-4.0i)]");
    CHECK_EQ(std::format("{:+.1f}", c), "[(+1.0+2.0i), (+3.0-4.0i)]");

    std::ostringstream oss;
    oss << v;
    CHECK_EQ(oss.str(), std::format("{}", v));
}

// clang-format off
TEST_CASE_TEMPLATE("euclideanSqrTo and euclideanTo are the squared and plain distance", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, std::dynamic_extent>,
    Vector<std::complex<double>, std::size_t, std::dynamic_extent>) {
    // clang-format on
    using value_type = typename T::value_type;

    T a(kNRows);
    T b(kNRows);
    double expected{0.0};
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<value_type>) {
            a[i] = static_cast<value_type>(kRealValues[i]);
            b[i] = static_cast<value_type>(kImagValues[i]);
            expected += (kRealValues[i] - kImagValues[i]) * (kRealValues[i] - kImagValues[i]);
        } else {
            a[i] = value_type(kRealValues[i], kImagValues[i]);
            b[i] = value_type(kImagValues[i], -kRealValues[i]);
            expected += std::norm(a[i] - b[i]);
        }
    }

    // No size allocates, and only a dynamic one is checked.
    static_assert(
        noexcept(a.euclideanSqrTo(b)) == (!BASJOO_CHECK_PARAMS || T::rank_dynamic() == 0)
    );
    static_assert(noexcept(a.euclideanTo(b)) == (!BASJOO_CHECK_PARAMS || T::rank_dynamic() == 0));
    CHECK_EQ(a.euclideanSqrTo(b), doctest::Approx(expected).epsilon(1E-6));
    CHECK_EQ(a.euclideanTo(b), doctest::Approx(std::sqrt(expected)).epsilon(1E-6));
    CHECK_EQ(a.euclideanSqrTo(b), b.euclideanSqrTo(a));
    CHECK_EQ(a.euclideanSqrTo(a), 0.0);
#if BASJOO_CHECK_PARAMS == 1
    if constexpr (T::rank_dynamic() != 0) {
        CHECK_THROWS_AS(a.euclideanSqrTo(T(kNRows - 1)), std::invalid_argument);
        CHECK_THROWS_AS(a.euclideanTo(T(kNRows - 1)), std::invalid_argument);
    }
#endif
}

TEST_CASE("euclideanSqrTo and euclideanTo of dynamic vectors allocate nothing") {
    std::pmr::monotonic_buffer_resource resource;
    const pmr::Vector<double> a({1.0, -2.0, 4.0}, &resource);
    const pmr::Vector<double> b({-1.0, 1.0, -2.0}, &resource);
    const pmr::Vector<std::complex<double>> c({{1.0, 2.0}, {-3.0, 0.5}}, &resource);
    const pmr::Vector<std::complex<double>> d({{4.0, -2.0}, {-3.0, 0.5}}, &resource);
    // From here on, an allocation off resource throws.
    const DefaultResourceGuard guard{std::pmr::null_memory_resource()};

    CHECK_EQ(a.euclideanSqrTo(b), doctest::Approx(49.0).epsilon(1E-12));
    CHECK_EQ(a.euclideanTo(b), doctest::Approx(7.0).epsilon(1E-12));
    CHECK_EQ(c.euclideanSqrTo(d), doctest::Approx(25.0).epsilon(1E-12));
    CHECK_EQ(c.euclideanTo(d), doctest::Approx(5.0).epsilon(1E-12));
}

TEST_CASE("identicalTo is false for vectors of different sizes") {
    const Vector<double> a{1.0, 2.0};
    CHECK(a.identicalTo(Vector<double>{1.0, 2.0}));
    CHECK_FALSE(a.identicalTo(Vector<double>{1.0, 2.0, 3.0}));
}

TEST_CASE("Vector storage aligns to a SIMD register at most, and allocations to one") {
    using ::basjoo::common::kSimdAlignment;

    // A small static vector does not grow beyond the power of two that holds its data.
    static_assert(sizeof(Vector<float, std::size_t, 4>) == 4 * sizeof(float));
    static_assert(sizeof(Vector<double, std::size_t, 1>) == sizeof(double));
    static_assert(
        alignof(Vector<double, std::size_t, 4>) == std::min<std::size_t>(kSimdAlignment, 32)
    );
    static_assert(
        alignof(Vector<double, std::size_t, 16>) == std::max(kSimdAlignment, alignof(double))
    );

    // kDenseAlignment counts the scalars of a register before it multiplies their size, so that no
    // extent overflows: std::dynamic_extent gets a register's alignment, as heap storage does.
    static_assert(
        kDenseAlignment<double, std::dynamic_extent> == std::max(kSimdAlignment, alignof(double))
    );
    static_assert(
        kDenseAlignment<std::complex<float>, std::dynamic_extent / 2> ==
        std::max(kSimdAlignment, alignof(std::complex<float>))
    );
    static_assert(std::same_as<
                  Vector<double>::allocator_type,
                  ::basjoo::common::AlignedAllocator<double, kSimdAlignment>>);

    for (const std::size_t n : {1, 5, 33}) {
        const Vector<double> a(n, 1.0);
        CHECK_EQ(reinterpret_cast<std::uintptr_t>(a.data()) % kSimdAlignment, 0);
        const Vector<std::complex<float>> b(n, {1.0F, 2.0F});
        CHECK_EQ(reinterpret_cast<std::uintptr_t>(b.data()) % kSimdAlignment, 0);
    }
}

TEST_CASE("dot of a vector and a matrix allocates from the memory resource of the vector") {
    std::pmr::monotonic_buffer_resource self_resource;
    std::pmr::monotonic_buffer_resource obj_resource;
    const pmr::Vector<double> x(3, 2.0, &self_resource);
    const pmr::Matrix<double> a(3, 4, 1.5, &obj_resource);

    const auto xa{x.dot(a)};
    CHECK_EQ(xa.get_allocator().resource(), &self_resource);
    CHECK(xa.identicalTo(pmr::Vector<double>(4, 9.0)));
}

// The element-wise arithmetic evaluates in constant expressions, the dynamic vectors allocating
// through the constant evaluation.
consteval auto constantStaticVector() -> bool {
    Vector<double, std::size_t, 5> a{1.0, 2.0, 3.0, 4.0, 5.0};
    const Vector<double, std::size_t, 5> b{a * 2.0};
    a += b;
    a -= -b;
    a /= 5.0;
    const Vector<double, std::size_t, 5> copy{a};
    return a[4] == 5.0 && (a + b)[0] == 3.0 && (b - a)[1] == 2.0 && a == copy && !(a == b) &&
           a.euclideanSqr() == 55.0;
}
static_assert(constantStaticVector());

consteval auto constantDynamicVector() -> bool {
    Vector<double> a(5, 1.0);
    const Vector<double> b{a * 3.0};
    a += b;
    Vector<std::complex<double>> c(2, {1.0, 1.0});
    c *= std::complex<double>{0.0, 1.0};
    c.selfConjugated();
    return a[0] == 4.0 && (a - b)[2] == 1.0 && a.size() == 5 &&
           c[1] == std::complex<double>{-1.0, -1.0};
}
static_assert(constantDynamicVector());

// MSVC's checked iterators (_ITERATOR_DEBUG_LEVEL > 0) allocate a proxy from the allocator of every
// std::vector they construct, a moved-to one included.
#if defined(_ITERATOR_DEBUG_LEVEL) && _ITERATOR_DEBUG_LEVEL > 0
constexpr std::size_t kContainerProxy{1};
#else
constexpr std::size_t kContainerProxy{0};
#endif

// Counts the allocations it passes on to the default resource.
class CountingResource final : public std::pmr::memory_resource {
  public:
    std::size_t count{0};

  private:
    auto do_allocate(std::size_t bytes, std::size_t alignment) -> void* override {
        ++count;
        return std::pmr::get_default_resource()->allocate(bytes, alignment);
    }

    auto do_deallocate(void* p, std::size_t bytes, std::size_t alignment) -> void override {
        std::pmr::get_default_resource()->deallocate(p, bytes, alignment);
    }

    auto do_is_equal(const std::pmr::memory_resource& other) const noexcept -> bool override {
        return this == &other;
    }
};

TEST_CASE("a dynamic vector built from a range or a list allocates once, to its size") {
    CountingResource resource;
    const std::array<double, 3> range{1.0, 2.0, 3.0};
    const pmr::Vector<double> from_range(range, &resource);
    CHECK_EQ(resource.count, 1 + kContainerProxy);
    CHECK_EQ(from_range, pmr::Vector<double>{1.0, 2.0, 3.0});
    pmr::Vector<double> from_list({4.0, 5.0}, &resource);
    CHECK_EQ(resource.count, 2 + (2 * kContainerProxy));
    const std::pmr::vector<double> data(std::move(from_list));
    CHECK_EQ(data, std::pmr::vector<double>{4.0, 5.0});
    CHECK_EQ(data.capacity(), 2);
    CHECK_EQ(data.get_allocator().resource(), &resource);
}

// A vector converts to its storage: a fixed one without throwing, a dynamic one without throwing
// only when it hands its buffer over as a non-const rvalue.
static_assert(std::is_nothrow_convertible_v<const V5&, std::array<double, 5>>);
static_assert(!std::is_convertible_v<V5, std::vector<double>>);
static_assert(std::is_nothrow_convertible_v<pmr::Vector<double>, std::pmr::vector<double>>);
static_assert(!std::is_nothrow_convertible_v<pmr::Vector<double>&, std::pmr::vector<double>>);
static_assert(!std::is_nothrow_convertible_v<const pmr::Vector<double>, std::pmr::vector<double>>);
static_assert(!std::is_convertible_v<pmr::Vector<double>, std::array<double, 5>>);

TEST_CASE("a vector converts to its storage, a dynamic one on its own resource") {
    const V5 fixed{1.0, 2.0, 3.0, 4.0, 5.0};
    const std::array<double, 5> array = fixed;
    CHECK_EQ(array, std::array<double, 5>{1.0, 2.0, 3.0, 4.0, 5.0});

    CountingResource resource;
    pmr::Vector<double> a({1.0, 2.0, 3.0}, &resource);
    const pmr::Vector<double> b({4.0, 5.0}, &resource);
    const double* const buffer{a.data()};

    // An lvalue and a const rvalue are copied onto the resource of the vector.
    const std::pmr::vector<double> from_lvalue = a;
    CHECK_EQ(from_lvalue, std::pmr::vector<double>{1.0, 2.0, 3.0});
    CHECK_EQ(from_lvalue.get_allocator().resource(), &resource);
    const std::pmr::vector<double> from_const_rvalue = static_cast<const pmr::Vector<double>&&>(b);
    CHECK_EQ(from_const_rvalue, std::pmr::vector<double>{4.0, 5.0});
    CHECK_EQ(from_const_rvalue.get_allocator().resource(), &resource);
    CHECK_EQ(b, pmr::Vector<double>{4.0, 5.0});
    CHECK_EQ(resource.count, 4 + (4 * kContainerProxy));

    // A non-const rvalue hands its buffer over: the moved-to container allocates no more than its
    // proxy.
    const std::pmr::vector<double> from_rvalue = std::move(a);
    CHECK_EQ(from_rvalue.data(), buffer);
    CHECK_EQ(from_rvalue.get_allocator().resource(), &resource);
    CHECK_EQ(resource.count, 4 + (5 * kContainerProxy));
}

TEST_CASE_TEMPLATE(
    "fixed-size vectors zero every element on default construction", T,
    Vector<float, std::size_t, 16>, Vector<double, std::size_t, 5>,
    Vector<std::complex<double>, std::size_t, 16>, Vector<double, int, 16>
) {
    using V = typename T::value_type;
    constexpr T d; // a constexpr object must have every element initialized
    CHECK_EQ(d, T(d.size(), V(0.0)));
}

// The allocator constructor allocates nothing. On a fixed size, resize and assign throw only
// through the check; on a dynamic one they reallocate. Copying a dynamic vector allocates, moving
// it does not, and a polymorphic allocator does not follow a move assignment, which may then copy.
static_assert(
    std::is_nothrow_constructible_v<Vector<double>, const Vector<double>::allocator_type&>
);
static_assert(
    std::is_nothrow_constructible_v<pmr::Vector<double>, const pmr::Vector<double>::allocator_type&>
);
static_assert(
    noexcept(std::declval<Vector<double, std::size_t, 4>&>().resize(4)) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Vector<double, std::size_t, 4>&>().assign(4, 1.0)) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Vector<double, std::size_t, 4>&>().reshape(4)) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Vector<double, std::size_t, 4>&>()
                 .reshape(Vector<double, std::size_t, 4>::extents_type{})) == !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<Vector<double>&>().resize(4)));
static_assert(!noexcept(std::declval<Vector<double>&>().reshape(4)));
static_assert(!noexcept(std::declval<Vector<double>&>().assign(4, 1.0)));
static_assert(std::is_nothrow_copy_constructible_v<Vector<double, std::size_t, 4>>);
static_assert(!std::is_nothrow_copy_constructible_v<Vector<double>>);
static_assert(std::is_nothrow_move_constructible_v<Vector<double>>);
static_assert(std::is_nothrow_move_assignable_v<Vector<double>>);
static_assert(std::is_nothrow_move_constructible_v<pmr::Vector<double>>);
static_assert(!std::is_nothrow_move_assignable_v<pmr::Vector<double>>);

// A dynamic vector reshapes as it resizes. Braces alone pick the dimension, as 0, over the extents.
TEST_CASE("a vector reshapes to a dimension or to extents") {
    Vector<double> a{1.0, 2.0, 3.0};
    a.reshape(5);
    CHECK_EQ(a.size(), 5);
    CHECK_EQ(a, Vector<double>{1.0, 2.0, 3.0, 0.0, 0.0});
    a.reshape(Vector<double>::extents_type{2});
    CHECK_EQ(a, Vector<double>{1.0, 2.0});
    a.reshape({});
    CHECK(a.empty());

    using F = Vector<double, std::size_t, 4>;
    F b{1.0, 2.0, 3.0, 4.0};
    b.reshape(4);
    b.reshape(F::extents_type{});
    CHECK_EQ(b, F{1.0, 2.0, 3.0, 4.0});
#if BASJOO_CHECK_PARAMS == 1
    CHECK_THROWS_AS(b.reshape(3), std::invalid_argument);
#endif
}

// A dot product of two vectors only reads, so it throws only through the check. Against a matrix,
// a dynamic result allocates.
static_assert(
    noexcept(std::declval<const Vector<double>&>().dot(std::declval<const Vector<double>&>())) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(noexcept(std::declval<const Vector<double, std::size_t, 4>&>()
                           .dot(std::declval<const Matrix<double, std::size_t, 4, 4>&>())));
static_assert(
    !noexcept(std::declval<const Vector<double>&>().dot(std::declval<const Matrix<double>&>()))
);
static_assert(
    !noexcept(std::declval<const Vector<double>&>() + std::declval<const Vector<double>&>())
);
static_assert(
    noexcept(std::declval<Vector<double>>() + std::declval<const Vector<double>&>()) ==
    !BASJOO_CHECK_PARAMS
);

} // namespace basjoo::math

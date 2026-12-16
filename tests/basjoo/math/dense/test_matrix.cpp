/**
 * @file test_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-12-30
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/dense/dense_formatter.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/type_traits.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <mdspan>
#include <memory_resource>
#include <span>
#include <sstream>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

constexpr std::size_t kNRows{16};
constexpr std::size_t kNCols{16};
constexpr std::size_t kNumValues{77};

constexpr std::array<double, kNumValues> kRealValues{
    -341.9800, 389.5306,  49.7875,   636.8560,  56.3279,   382.6567,  199.5139,  223.3316,
    -704.0624, 116.5993,  519.7040,  -467.3498, 455.8335,  -245.0498, -529.3769, 315.3701,
    565.4057,  -881.4848, 348.5747,  708.7613,  -204.9656, -88.6024,  480.0442,  -270.1055,
    250.5040,  -501.4125, 957.2561,  623.6217,  -315.1810, -696.8023, 654.1732,  429.1730,
    -778.6769, -943.8449, 731.2714,  461.2086,  -930.5009, -197.0783, 783.7394,  -409.2122,
    -956.0648, 569.6860,  -239.4499, 39.0720,   -349.2786, 72.3607,   -635.8949, 855.9547,
    -423.7498, 3.6599,    -13.8725,  -388.9426, 200.5421,  -906.4672, 376.0567,  -631.1843,
    -362.1610, -687.6382, 596.7392,  585.3998,  971.3544,  -8.6622,   300.9929,  360.6437,
    -114.1879, -115.8336, 919.4183,  -689.1939, 926.1460,  -827.5229, 272.8555,  682.6263,
    262.3042,  -912.8410, 392.7486,  130.4278,  -589.0882
};

constexpr std::array<double, kNumValues> kImagValues{
    -190.0146, 348.1628,  -371.7530, 818.8321,  -496.5735, 935.1387,  609.8435,  -734.0485,
    465.8235,  -98.9205,  -658.6971, -646.8584, -658.6615, -919.6176, -313.8385, 328.3800,
    -274.6760, 131.3840,  788.5373,  -73.3230,  -867.8488, 172.0961,  -634.2364, -566.8694,
    305.7612,  790.1574,  -153.8988, 423.7151,  -499.5920, -227.2687, 452.6295,  235.8998,
    -820.1324, -813.8525, 3.5817,    961.9284,  453.5152,  610.3250,  -292.2984, -208.5202,
    -549.0027, 52.4853,   175.2202,  423.0728,  -868.1409, -313.0624, -821.3611, 770.6318,
    439.8532,  343.7817,  680.7724,  -739.1827, 281.3673,  895.8740,  -792.6267, 806.2494,
    580.9240,  -973.9816, -507.2850, -196.6030, 282.2714,  348.9859,  -630.7426, 13.9469,
    -503.2322, 646.6180,  -929.6460, 211.3390,  570.2121,  -227.1294, 696.4385,  -725.3564,
    -563.1742, -647.3890, 727.4664,  277.0857,  -131.9151
};

constexpr std::array<std::size_t, kNumValues> kRowIndices{
    0,  1,  2, 3,  4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 1,  8,  8, 14,
    11, 11, 9, 10, 15, 13, 8,  13, 9,  12, 12, 11, 0,  15, 8,  2,  9,  3,  0, 0,
    1,  11, 9, 11, 7,  11, 14, 5,  14, 8,  10, 5,  14, 8,  1,  9,  15, 13, 3, 5,
    8,  14, 0, 5,  9,  10, 14, 15, 3,  11, 1,  8,  15, 9,  7,  11, 6
};

constexpr std::array<std::size_t, kNumValues> kColIndices{
    0,  1, 2,  3, 4,  5,  6,  7,  8,  9,  10, 11, 12, 13, 14, 15, 4,  2,  0,  3,
    1,  9, 5,  4, 13, 14, 10, 5,  2,  3,  5,  4,  4,  14, 1,  9,  15, 11, 8,  1,
    12, 5, 10, 8, 8,  10, 4,  10, 2,  5,  6,  9,  12, 4,  11, 11, 12, 3,  10, 0,
    13, 7, 15, 8, 1,  11, 15, 7,  12, 12, 10, 3,  9,  8,  13, 6,  1
};

} // namespace

namespace basjoo::math {

using namespace std::literals::complex_literals;

// clang-format off
TEST_CASE_TEMPLATE("MatrixTest", T,
    Matrix<float, std::size_t, 16, 16, std::layout_left>, Matrix<double, std::size_t, 16, 16, std::layout_left>,
    Matrix<float, std::size_t, 16, 16, std::layout_right>, Matrix<double, std::size_t, 16, 16, std::layout_right>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<double, int, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, int, std::dynamic_extent, std::dynamic_extent, std::layout_left>) {
    // clang-format on

    T A(kNRows, kNCols, typename T::value_type{0.0});
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] =
                typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }

    CHECK(A.identicalTo(A * 1.000000001));
    CHECK_FALSE(A.identicalTo(A * 1.0000001));

    const T A_adj = A.adjoint();
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(
                A_adj[kColIndices[i], kRowIndices[i]], doctest::Approx(kRealValues[i]).epsilon(5E-8)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(
                A_adj[kColIndices[i], kRowIndices[i]],
                doctest::Approx(kRealValues[i]).epsilon(1E-16)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            const typename T::value_type& val{A_adj[kColIndices[i], kRowIndices[i]]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(5E-8));
            CHECK_EQ(val.imag(), doctest::Approx(-kImagValues[i]).epsilon(5E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            const typename T::value_type& val{A_adj[kColIndices[i], kRowIndices[i]]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(1E-16));
            CHECK_EQ(val.imag(), doctest::Approx(-kImagValues[i]).epsilon(1E-16));
        }
    }

    auto matrix_mdspan{A.submdspan({6, 12}, {1, 7})};
    for (std::size_t i{0}; i < 6; ++i) {
        for (std::size_t j{0}; j < 6; ++j) {
            if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                CHECK_EQ(A[6 + i, 1 + j], matrix_mdspan[i, j]);
            } else {
                CHECK_EQ(A[6 + i, 1 + j].real(), matrix_mdspan[i, j].real());
                CHECK_EQ(A[6 + i, 1 + j].imag(), matrix_mdspan[i, j].imag());
            }
        }
    }

    const T result = (A * 10.5634) + (A / 5.34) - (A * 0.67);
    for (std::size_t i{0}; i < kNRows; ++i) {
        for (std::size_t j{0}; j < kNCols; ++j) {
            if constexpr (std::is_same_v<typename T::value_type, float>) {
                CHECK_EQ(
                    result[i, j],
                    doctest::Approx(A[i, j] * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
                );
            }
            if constexpr (std::is_same_v<typename T::value_type, double>) {
                CHECK_EQ(
                    result[i, j],
                    doctest::Approx(A[i, j] * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
                );
            }
            if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
                CHECK_EQ(
                    result[i, j].real(),
                    doctest::Approx(A[i, j].real() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
                );
                CHECK_EQ(
                    result[i, j].imag(),
                    doctest::Approx(A[i, j].imag() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-7)
                );
            }
            if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
                CHECK_EQ(
                    result[i, j].real(),
                    doctest::Approx(A[i, j].real() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
                );
                CHECK_EQ(
                    result[i, j].imag(),
                    doctest::Approx(A[i, j].imag() * (10.5634 + 1.0 / 5.34 - 0.67)).epsilon(2E-12)
                );
            }
        }
    }

    auto [data, out] = zpp::bits::data_out();
    out(A).or_throw();

    T other_A;
    auto in = zpp::bits::in(data);
    in(other_A).or_throw();

    CHECK_EQ(A, other_A);
}

// clang-format off
TEST_CASE_TEMPLATE("operator value categories reuse rvalue operand storage", T,
    Matrix<float, std::size_t, 16, 16, std::layout_left>, Matrix<double, std::size_t, 16, 16, std::layout_left>,
    Matrix<float, std::size_t, 16, 16, std::layout_right>, Matrix<double, std::size_t, 16, 16, std::layout_right>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<double, int, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, int, std::dynamic_extent, std::dynamic_extent, std::layout_left>) {
    // clang-format on

    T A(kNRows, kNCols, typename T::value_type{0.0});
    T B(kNRows, kNCols, typename T::value_type{0.0});
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] = kRealValues[i];
            B[kRowIndices[i], kColIndices[i]] = kImagValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] =
                typename T::value_type(kRealValues[i], kImagValues[i]);
            B[kRowIndices[i], kColIndices[i]] =
                typename T::value_type(kImagValues[i], kRealValues[i]);
        }
    }

    SUBCASE("lvalue + lvalue returns an independent object") {
        const T expected = A + B;
        CHECK(expected.identicalTo(A + B));
        CHECK(&expected != &A);
        CHECK(&expected != &B);
    }

    SUBCASE("lvalue + rvalue reuses the rvalue operand") {
        T C{B};
        const T expected = A + C;
        T&& r = A + std::move(C);
        static_assert(std::is_same_v<decltype((A + std::move(C))), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("rvalue + lvalue reuses the rvalue self") {
        T D{A};
        const T expected = D + B;
        T&& r = std::move(D) + B;
        static_assert(std::is_same_v<decltype((std::move(D) + B)), T&&>);
        CHECK(&r == &D);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("lvalue - rvalue reuses the rvalue operand") {
        T C{B};
        const T expected = A - C;
        T&& r = A - std::move(C);
        static_assert(std::is_same_v<decltype((A - std::move(C))), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("unary minus on rvalue reuses the operand") {
        T C{A};
        const T expected = -C;
        T&& r = -std::move(C);
        static_assert(std::is_same_v<decltype((-std::move(C))), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("unary minus negates every element") {
        const T r = -A;
        for (std::size_t i{0}; i < A.size(); ++i) {
            CHECK_EQ(r.data()[i], -A.data()[i]);
        }
    }

    SUBCASE("rvalue * scalar reuses the operand") {
        T C{A};
        const T expected = C * 2.0;
        T&& r = std::move(C) * 2.0;
        static_assert(std::is_same_v<decltype((std::declval<T&&>() * 2.0)), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("scalar * rvalue reuses the operand") {
        T C{B};
        const T expected = 3.0 * C;
        T&& r = 3.0 * std::move(C);
        static_assert(std::is_same_v<decltype((3.0 * std::declval<T&&>())), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("rvalue / scalar reuses the operand") {
        T C{A};
        const T expected = C / 2.0;
        T&& r = std::move(C) / 2.0;
        static_assert(std::is_same_v<decltype((std::declval<T&&>() / 2.0)), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }

    SUBCASE("conjugated on rvalue reuses the operand") {
        T C{B};
        const T expected = C.conjugated();
        T&& r = std::move(C).conjugated();
        static_assert(std::is_same_v<decltype((std::declval<T&&>().conjugated())), T&&>);
        CHECK(&r == &C);
        CHECK(r.identicalTo(expected));
    }
}

// clang-format off
TEST_CASE_TEMPLATE("mdspan and submdspan expose storage with order-matching layout", T,
    Matrix<float, std::size_t, 16, 16, std::layout_left>, Matrix<double, std::size_t, 16, 16, std::layout_left>,
    Matrix<float, std::size_t, 16, 16, std::layout_right>, Matrix<double, std::size_t, 16, 16, std::layout_right>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<double, int, 16, 16, std::layout_right>,
    Matrix<std::complex<float>, int, std::dynamic_extent, std::dynamic_extent, std::layout_left>) {
    // clang-format on

    T A(kNRows, kNCols, typename T::value_type{0.0});
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] =
                typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }

    using mdspan_type = std::mdspan<
        typename T::value_type, typename T::extents_type, typename T::layout_type,
        std::default_accessor<typename T::value_type>>;
    using const_mdspan_type = std::mdspan<
        const typename T::value_type, typename T::extents_type, typename T::layout_type,
        std::default_accessor<const typename T::value_type>>;
    static_assert(std::is_same_v<typename mdspan_type::element_type, typename T::value_type>);
    static_assert(
        std::is_same_v<typename const_mdspan_type::element_type, const typename T::value_type>
    );
    static_assert(mdspan_type::rank() == 2);
    if constexpr (std::is_same_v<typename T::layout_type, std::layout_left>) {
        static_assert(std::is_same_v<typename mdspan_type::layout_type, std::layout_left>);
    } else {
        static_assert(std::is_same_v<typename mdspan_type::layout_type, std::layout_right>);
    }
    if constexpr (mdspan_type::static_extent(0) != std::dynamic_extent) {
        static_assert(mdspan_type::static_extent(0) == kNRows);
        static_assert(mdspan_type::static_extent(1) == kNCols);
    } else {
        static_assert(mdspan_type::static_extent(0) == std::dynamic_extent);
        static_assert(mdspan_type::static_extent(1) == std::dynamic_extent);
    }
    // Whole-storage views go through the conversion operators, exercised via
    // explicit mdspan construction over A's own data.
    const mdspan_type a_view{A.data(), A.nrows(), A.ncols()};
    const const_mdspan_type a_const_view{A.data(), A.nrows(), A.ncols()};
    CHECK_EQ(a_view.data_handle(), A.data());
    CHECK_EQ(a_view.extent(0), kNRows);
    CHECK_EQ(a_view.extent(1), kNCols);
    for (std::size_t i{0}; i < kNRows; ++i) {
        for (std::size_t j{0}; j < kNCols; ++j) {
            if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                CHECK_EQ(A[i, j], a_view[i, j]);
                CHECK_EQ(A[i, j], a_const_view[i, j]);
            } else {
                CHECK_EQ(A[i, j].real(), a_view[i, j].real());
                CHECK_EQ(A[i, j].imag(), a_view[i, j].imag());
            }
        }
    }
    mdspan_type a_mut_view{A.data(), A.nrows(), A.ncols()};
    a_mut_view[0, 0] = A[0, 0];
    CHECK_EQ(a_mut_view[0, 0], A[0, 0]);

    // Implicit conversions keep the static extents and the storage order.
    static_assert(std::is_convertible_v<T&, mdspan_type>);
    static_assert(std::is_convertible_v<const T&, const_mdspan_type>);
    static_assert(!std::is_convertible_v<const T&, mdspan_type>);
    const mdspan_type a_conv{A};
    const const_mdspan_type a_const_conv{std::as_const(A)};
    CHECK_EQ(a_conv.data_handle(), A.data());
    CHECK_EQ(a_const_conv.data_handle(), A.data());
    CHECK(a_conv.mapping() == A.mapping());
    CHECK_EQ(a_conv.extent(0), kNRows);
    CHECK_EQ(a_conv.extent(1), kNCols);

    SUBCASE("submdspan returns a strided block view of the storage") {
        using pair_type = std::pair<std::size_t, std::size_t>;
        auto block{A.submdspan(pair_type{6, 12}, pair_type{1, 7})};
        using block_type = decltype(block);
        static_assert(std::is_same_v<typename block_type::element_type, typename T::value_type>);
        static_assert(std::is_same_v<typename block_type::layout_type, std::layout_stride>);
        static_assert(block_type::rank() == 2);
        CHECK_EQ(block.extent(0), 6);
        CHECK_EQ(block.extent(1), 6);
        for (std::size_t i{0}; i < 6; ++i) {
            for (std::size_t j{0}; j < 6; ++j) {
                if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                    CHECK_EQ(A[6 + i, 1 + j], block[i, j]);
                } else {
                    CHECK_EQ(A[6 + i, 1 + j].real(), block[i, j].real());
                    CHECK_EQ(A[6 + i, 1 + j].imag(), block[i, j].imag());
                }
            }
        }
    }

    // Implicit conversion to the strided mdspan layout returned by submdspan.
    using stride_mdspan_type = std::mdspan<
        const typename T::value_type, std::dextents<typename T::index_type, 2>, std::layout_stride>;
    static_assert(std::is_convertible_v<const T, stride_mdspan_type>);
    static_assert(
        std::is_convertible_v<
            const T, std::mdspan<
                         typename T::value_type, std::dextents<typename T::index_type, 2>,
                         std::layout_stride>> == false
    );

    SUBCASE("matrix construction from an mdspan copies elementwise across orders") {
        using pair_type = std::pair<std::size_t, std::size_t>;
        auto block{A.submdspan(pair_type{3, 9}, pair_type{2, 8})};
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            std::layout_right>
            copy{block};
        CHECK_EQ(copy.nrows(), 6);
        CHECK_EQ(copy.ncols(), 6);
        for (std::size_t i{0}; i < 6; ++i) {
            for (std::size_t j{0}; j < 6; ++j) {
                if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                    CHECK_EQ(A[3 + i, 2 + j], copy[i, j]);
                } else {
                    CHECK_EQ(A[3 + i, 2 + j].real(), copy[i, j].real());
                    CHECK_EQ(A[3 + i, 2 + j].imag(), copy[i, j].imag());
                }
            }
        }
    }

    SUBCASE("submdspan vector-style slice applies along the non-unit dimension") {
        using pair_type = std::pair<std::size_t, std::size_t>;
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            typename T::layout_type>
            row_like(1, kNCols, typename T::value_type{0.0});
        Matrix<
            typename T::value_type, std::size_t, std::dynamic_extent, std::dynamic_extent,
            typename T::layout_type>
            col_like(kNRows, 1, typename T::value_type{0.0});
        for (std::size_t j{0}; j < kNCols; ++j) {
            if constexpr (std::is_floating_point_v<typename T::value_type>) {
                row_like[0, j] = kRealValues[j % kNumValues];
            }
            if constexpr (isComplexArithmeticV<typename T::value_type>) {
                row_like[0, j] = typename T::value_type(
                    kRealValues[j % kNumValues], kImagValues[j % kNumValues]
                );
            }
        }
        for (std::size_t i{0}; i < kNRows; ++i) {
            if constexpr (std::is_floating_point_v<typename T::value_type>) {
                col_like[i, 0] = kRealValues[i % kNumValues];
            }
            if constexpr (isComplexArithmeticV<typename T::value_type>) {
                col_like[i, 0] = typename T::value_type(
                    kRealValues[i % kNumValues], kImagValues[i % kNumValues]
                );
            }
        }
        auto row_slice{row_like.submdspan(pair_type{2, 5})};
        auto col_slice{col_like.submdspan(pair_type{2, 5})};
        CHECK_EQ(row_slice.extent(0), 1);
        CHECK_EQ(row_slice.extent(1), 3);
        CHECK_EQ(col_slice.extent(0), 3);
        CHECK_EQ(col_slice.extent(1), 1);
        for (std::size_t k{0}; k < 3; ++k) {
            if constexpr (std::is_arithmetic_v<typename T::value_type>) {
                CHECK_EQ(row_like[0, 2 + k], row_slice[0, k]);
                CHECK_EQ(col_like[2 + k, 0], col_slice[k, 0]);
            } else {
                CHECK_EQ(row_like[0, 2 + k].real(), row_slice[0, k].real());
                CHECK_EQ(col_like[2 + k, 0].real(), col_slice[k, 0].real());
            }
        }
    }

#if BASJOO_CHECK_PARAMS == 1
    SUBCASE("submdspan validates ranges and vector-like shape") {
        using pair_type = std::pair<std::size_t, std::size_t>;
        CHECK_THROWS_AS(A.submdspan(pair_type{7, 5}, pair_type{0, 1}), std::out_of_range);
        CHECK_THROWS_AS(A.submdspan(pair_type{0, 17}, pair_type{0, 1}), std::out_of_range);
        CHECK_THROWS_AS(A.submdspan(pair_type{0, 1}, pair_type{0, 17}), std::out_of_range);
        CHECK_THROWS(A.submdspan(pair_type{2, 5}));
    }
#endif
}

// clang-format off
using MS = Matrix<float, std::size_t, 16, 16, std::layout_left, ::basjoo::common::AlignedAllocator<float, 32>>;
using MD = Matrix<double, std::size_t, 16, 16, std::layout_right, ::basjoo::common::AlignedAllocator<double, 32>>;
using MC = Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left, ::basjoo::common::AlignedAllocator<std::complex<float>, 32>>;
using MF = Matrix<float>;
using MI = Matrix<double, int, std::dynamic_extent, std::dynamic_extent, std::layout_right>;
TEST_CASE_TEMPLATE("mdspan-shaped query surface: data_handle/is_exhaustive/is_always_*", T,
    MS, MD, MC, MF, MI) {
    // clang-format on
    static_assert(T::is_always_unique());
    static_assert(T::is_always_exhaustive());
    static_assert(T::is_always_strided());
    static_assert(
        std::is_same_v<decltype(std::declval<const T&>().extent(0)), typename T::index_type>
    );
    static_assert(
        std::is_same_v<decltype(std::declval<const T&>().stride(0)), typename T::index_type>
    );
    T A(kNRows, kNCols, typename T::value_type{0.0});
    CHECK_EQ(A.data_handle(), A.data());
    CHECK(A.is_unique());
    CHECK(A.is_exhaustive());
    CHECK(A.is_strided());
}

// Mixed static/dynamic shapes are rejected at compile time.
template <std::size_t NRows, std::size_t NCols>
concept ValidMatrixShape = requires { typename Matrix<double, std::size_t, NRows, NCols>; };

static_assert(!ValidMatrixShape<3, std::dynamic_extent>);
static_assert(!ValidMatrixShape<std::dynamic_extent, 4>);
static_assert(ValidMatrixShape<3, 4>);
static_assert(ValidMatrixShape<std::dynamic_extent, std::dynamic_extent>);

// A fixed shape gives its extents without an object through static_extent(), as std::mdspan does,
// and answers the other queries in constant expressions.
using M34L = Matrix<double, std::size_t, 3, 4, std::layout_left>;
using M34R = Matrix<double, std::size_t, 3, 4, std::layout_right>;
constexpr M34L kM34L;
constexpr M34R kM34R;
static_assert(M34L::static_extent(0) == 3 && M34L::static_extent(1) == 4);
static_assert(kM34L.nrows() == 3 && kM34L.ncols() == 4 && kM34L.size() == 12);
static_assert(!kM34L.empty() && Matrix<double, std::size_t, 0, 3>{}.empty());
static_assert(kM34L.extent(0) == 3 && kM34L.extent(1) == 4);
static_assert(kM34L.extents() == std::extents<std::size_t, 3, 4>{});
static_assert(kM34L.mapping().required_span_size() == 12);
static_assert(kM34L.stride(0) == 1 && kM34L.stride(1) == 3);
static_assert(kM34R.stride(0) == 4 && kM34R.stride(1) == 1);
static_assert(kM34L.is_unique() && kM34L.is_exhaustive() && kM34L.is_strided());
static_assert(std::is_same_v<decltype(kM34L.get_allocator()), M34L::allocator_type>);

// operator[] computes the offset itself, which must be the one the mapping gives.
// clang-format off
TEST_CASE_TEMPLATE("operator[] gives the offsets of the mapping", T,
    Matrix<double, std::size_t, 3, 4, std::layout_left>, Matrix<double, std::size_t, 3, 4, std::layout_right>,
    Matrix<double, int, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<double, std::size_t, 2, 2, std::layout_left>, Matrix<double, std::size_t, 2, 2, std::layout_right>,
    Matrix<double, std::size_t, 3, 3, std::layout_left>, Matrix<double, std::size_t, 3, 3, std::layout_right>) {
    // clang-format on
    using index_type = T::index_type;
    constexpr auto kRows{static_cast<index_type>(
        T::static_extent(0) == std::dynamic_extent ? 3 : T::static_extent(0)
    )};
    constexpr auto kCols{static_cast<index_type>(
        T::static_extent(1) == std::dynamic_extent ? 4 : T::static_extent(1)
    )};
    const T a(kRows, kCols, 0.0);
    for (index_type i{0}; i < kRows; ++i) {
        for (index_type j{0}; j < kCols; ++j) {
            CHECK_EQ(&a[i, j], a.data() + a.mapping()(i, j));
        }
    }
}

// clang-format off
TEST_CASE_TEMPLATE("dot handles non-square operands in both storage orders", T,
    Matrix<float, std::size_t, 3, 4, std::layout_left>, Matrix<double, std::size_t, 3, 4, std::layout_left>,
    Matrix<float, std::size_t, 3, 4, std::layout_right>, Matrix<double, std::size_t, 3, 4, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 3, 4, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, 3, 4, std::layout_right>) {
    // clang-format on
    using value_type = typename T::value_type;
    using rows_vector_type = Vector<value_type, std::size_t, 3>;
    using cols_vector_type = Vector<value_type, std::size_t, 4>;
    using square_type = Matrix<value_type, std::size_t, 4, 4, typename T::layout_type>;
    using wide_type = Matrix<value_type, std::size_t, 4, 3, typename T::layout_type>;

    const auto make = [](std::size_t k) -> value_type {
        if constexpr (isComplexArithmeticV<value_type>) {
            return value_type(kRealValues[k], kImagValues[k]);
        } else {
            return static_cast<value_type>(kRealValues[k]);
        }
    };

    T A(3, 4);
    for (std::size_t i{0}; i < 3; ++i) {
        for (std::size_t j{0}; j < 4; ++j) {
            A[i, j] = make(4 * i + j);
        }
    }
    rows_vector_type x(3);
    cols_vector_type y(4);
    for (std::size_t i{0}; i < 3; ++i) {
        x[i] = make(20 + i);
    }
    for (std::size_t j{0}; j < 4; ++j) {
        y[j] = make(30 + j);
    }
    wide_type B(4, 3);
    for (std::size_t i{0}; i < 4; ++i) {
        for (std::size_t j{0}; j < 3; ++j) {
            B[i, j] = make(40 + 3 * i + j);
        }
    }

    const double tol{std::is_same_v<value_type, float> ? 1E-5 : 1E-12};
    const auto check_close = [tol](const value_type& actual, const value_type& expected) {
        CHECK(std::abs(actual - expected) <= tol * std::max(1.0, double(std::abs(expected))));
    };

    // x^T A
    const cols_vector_type xa{x.dot(A)};
    for (std::size_t j{0}; j < 4; ++j) {
        value_type expected(0.0);
        for (std::size_t i{0}; i < 3; ++i) {
            expected += x[i] * A[i, j];
        }
        check_close(xa[j], expected);
    }

    // A y
    const rows_vector_type ay{A.dot(y)};
    for (std::size_t i{0}; i < 3; ++i) {
        value_type expected(0.0);
        for (std::size_t j{0}; j < 4; ++j) {
            expected += A[i, j] * y[j];
        }
        check_close(ay[i], expected);
    }

    // B A (4x3 * 3x4)
    const square_type ba{B.dot(A)};
    for (std::size_t i{0}; i < 4; ++i) {
        for (std::size_t j{0}; j < 4; ++j) {
            value_type expected(0.0);
            for (std::size_t k{0}; k < 3; ++k) {
                expected += B[i, k] * A[k, j];
            }
            check_close(ba[i, j], expected);
        }
    }
}

// clang-format off
TEST_CASE_TEMPLATE("dot reaches through the Mat22/Mat33 specializations, padding included", T,
    Matrix<float, std::size_t, 3, 4, std::layout_left>, Matrix<double, std::size_t, 3, 4, std::layout_left>,
    Matrix<float, std::size_t, 3, 4, std::layout_right>, Matrix<double, std::size_t, 3, 4, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 3, 4, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, 3, 4, std::layout_right>) {
    // clang-format on
    using value_type = typename T::value_type;
    using layout_type = typename T::layout_type;
    using wide_type = Matrix<value_type, std::size_t, 4, 3, layout_type>;
    using tall_type = Matrix<value_type, std::size_t, 3, 2, layout_type>;
    using mat22_type = Matrix<value_type, std::size_t, 2, 2, layout_type>;
    using mat33_type = Matrix<value_type, std::size_t, 3, 3, layout_type>;

    const auto make = [](std::size_t k) -> value_type {
        if constexpr (isComplexArithmeticV<value_type>) {
            return value_type(kRealValues[k], kImagValues[k]);
        } else {
            return static_cast<value_type>(kRealValues[k]);
        }
    };
    const auto fill = [&make](auto& m, std::size_t offset) {
        for (std::size_t i{0}; i < m.nrows(); ++i) {
            for (std::size_t j{0}; j < m.ncols(); ++j) {
                m[i, j] = make(offset + i * m.ncols() + j);
            }
        }
    };
    const double tol{std::is_same_v<value_type, float> ? 1E-5 : 1E-12};
    const auto check_product = [tol](const auto& actual, const auto& lhs, const auto& rhs) {
        REQUIRE_EQ(actual.nrows(), lhs.nrows());
        REQUIRE_EQ(actual.ncols(), rhs.ncols());
        for (std::size_t i{0}; i < lhs.nrows(); ++i) {
            for (std::size_t j{0}; j < rhs.ncols(); ++j) {
                value_type expected(0.0);
                for (std::size_t k{0}; k < lhs.ncols(); ++k) {
                    expected += lhs[i, k] * rhs[k, j];
                }
                CHECK(
                    std::abs(actual[i, j] - expected) <=
                    tol * std::max(1.0, double(std::abs(expected)))
                );
            }
        }
    };

    T A(3, 4);
    wide_type B(4, 3);
    tall_type E(3, 2);
    mat22_type D(2, 2);
    mat33_type C(3, 3);
    fill(A, 0);
    fill(B, 20);
    fill(E, 40);
    fill(D, 50);
    fill(C, 60);

    // A Mat22 operand: the dispatch is on the rank, whichever base the operand derives.
    check_product(E.dot(D), E, D);
    // A padded Mat33 operand, read with a leading dimension of four.
    check_product(B.dot(C), B, C);
    // A padded Mat33 result, written with a leading dimension of four.
    const mat33_type AB{A.dot(B)};
    check_product(AB, A, B);
}

// clang-format off
TEST_CASE_TEMPLATE("euclidean is the Frobenius norm and abs/norm forward to it", T,
    Matrix<double, std::size_t, 16, 16, std::layout_left>,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>) {
    // clang-format on
    using value_type = typename T::value_type;

    T A(kNRows, kNCols, value_type{0.0});
    double expected_sqr{0.0};
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_floating_point_v<value_type>) {
            A[kRowIndices[i], kColIndices[i]] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<value_type>) {
            A[kRowIndices[i], kColIndices[i]] = value_type(kRealValues[i], kImagValues[i]);
        }
    }
    for (std::size_t i{0}; i < kNRows; ++i) {
        for (std::size_t j{0}; j < kNCols; ++j) {
            expected_sqr += std::norm(std::complex<double>(A[i, j]));
        }
    }
    CHECK_EQ(A.euclideanSqr(), doctest::Approx(expected_sqr).epsilon(1E-6));
    CHECK_EQ(A.euclidean(), doctest::Approx(std::sqrt(expected_sqr)).epsilon(1E-6));

    using norm_type = detail::DenseNormTraitT<value_type>;
    static_assert(std::is_same_v<decltype(abs(A)), norm_type>);
    static_assert(std::is_same_v<decltype(norm(A)), norm_type>);
    CHECK_EQ(abs(A), A.euclidean());
    CHECK_EQ(std::abs(A), A.euclidean());
    CHECK_EQ(norm(A), A.euclideanSqr());
    CHECK_EQ(std::norm(A), A.euclideanSqr());
}

// clang-format off
TEST_CASE_TEMPLATE("std::format prints rows as [[a, b], [c, d]] in either storage order", T,
    Matrix<double, std::size_t, 2, 3, std::layout_left>,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>) {
    // clang-format on
    T A(2, 3);
    for (std::size_t i{0}; i < 2; ++i) {
        for (std::size_t j{0}; j < 3; ++j) {
            A[i, j] = static_cast<double>(3 * i + j) + 0.5;
        }
    }
    CHECK_EQ(std::format("{}", A), "[[0.5, 1.5, 2.5], [3.5, 4.5, 5.5]]");
    CHECK_EQ(std::format("{:.2f}", A), "[[0.50, 1.50, 2.50], [3.50, 4.50, 5.50]]");

    std::ostringstream oss;
    oss << A;
    CHECK_EQ(oss.str(), std::format("{}", A));
}

TEST_CASE("std::format prints complex matrix elements as (re+imi)") {
    Matrix<std::complex<float>> B(1, 2);
    B[0, 0] = std::complex<float>{1.0F, -1.0F};
    B[0, 1] = std::complex<float>{0.0F, 2.0F};
    CHECK_EQ(std::format("{}", B), "[[(1-1i), (0+2i)]]");
}

TEST_CASE("identicalTo is false for matrices of different shapes") {
    const Matrix<double> A(2, 3, 1.0);
    CHECK(A.identicalTo(Matrix<double>(2, 3, 1.0)));
    CHECK_FALSE(A.identicalTo(Matrix<double>(3, 2, 1.0)));
}

TEST_CASE("the mapping of a fixed shape takes no space") {
    static_assert(sizeof(Matrix<double, std::size_t, 4, 4>) == 16 * sizeof(double));
    static_assert(sizeof(Matrix<float, std::size_t, 4, 4>) == 16 * sizeof(float));
    static_assert(
        sizeof(Matrix<std::complex<double>, std::size_t, 2, 4>) == 8 * sizeof(std::complex<double>)
    );
    static_assert(
        alignof(Matrix<double, std::size_t, 4, 4>) == kDenseAlignment<double, 16> &&
        alignof(Matrix<float, std::size_t, 1, 2>) == kDenseAlignment<float, 2>
    );
    const Matrix<double, std::size_t, 2, 3> m(2, 3, 1.5);
    CHECK_EQ(m.mapping()(1, 2), std::size_t{5});
    CHECK_EQ(m.extents().extent(1), std::size_t{3});
    CHECK_EQ(m.stride(1), std::size_t{2});
    CHECK(m.is_exhaustive());

    for (const std::size_t n : {1, 3, 7}) {
        const Matrix<float> a(n, n, 1.0F);
        CHECK_EQ(reinterpret_cast<std::uintptr_t>(a.data()) % ::basjoo::common::kSimdAlignment, 0);
    }
}

// clang-format off
TEST_CASE_TEMPLATE("transposed and adjoint copy every element, in tiles from 128 x 128 on", T,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Matrix<std::complex<float>, int, std::dynamic_extent, std::dynamic_extent, std::layout_left>) {
    // clang-format on
    using value_type = typename T::value_type;
    using index_type = typename T::index_type;

    const auto make = [](index_type i, index_type j) -> value_type {
        const double re{4096.0 * static_cast<double>(i) + static_cast<double>(j)};
        if constexpr (isComplexArithmeticV<value_type>) {
            return value_type(re, -0.5 - static_cast<double>(i));
        } else {
            return static_cast<value_type>(re);
        }
    };

    // Tiled with ragged edges, tiled from the threshold on with a side of one tile, just under the
    // threshold, with a side shorter than a tile, and empty.
    const std::array<std::pair<index_type, index_type>, 6> shapes{
        {{130, 150}, {150, 130}, {16, 1024}, {127, 129}, {8, 4096}, {0, 20}}
    };
    for (const auto& [rows, cols] : shapes) {
        CAPTURE(rows);
        CAPTURE(cols);
        T A(rows, cols);
        for (index_type i{0}; i < rows; ++i) {
            for (index_type j{0}; j < cols; ++j) {
                A[i, j] = make(i, j);
            }
        }
        const T At{A.transposed()};
        const T Ah{A.adjoint()};
        REQUIRE_EQ(At.nrows(), cols);
        REQUIRE_EQ(At.ncols(), rows);
        REQUIRE_EQ(Ah.nrows(), cols);
        REQUIRE_EQ(Ah.ncols(), rows);
        std::size_t mismatches{0};
        for (index_type i{0}; i < rows; ++i) {
            for (index_type j{0}; j < cols; ++j) {
                mismatches += At[j, i] != A[i, j];
                if constexpr (isComplexArithmeticV<value_type>) {
                    mismatches += Ah[j, i] != std::conj(A[i, j]);
                } else {
                    mismatches += Ah[j, i] != A[i, j];
                }
            }
        }
        CHECK_EQ(mismatches, std::size_t{0});
    }
}

TEST_CASE("dot, transposed and adjoint allocate from the memory resource of self") {
    std::pmr::monotonic_buffer_resource self_resource;
    std::pmr::monotonic_buffer_resource obj_resource;
    const pmr::Matrix<double> a(3, 4, 1.0, &self_resource);
    const pmr::Matrix<double> b(4, 2, 2.0, &obj_resource);
    const pmr::Vector<double> x(4, 3.0, &obj_resource);

    const auto ab{a.dot(b)};
    CHECK_EQ(ab.get_allocator().resource(), &self_resource);
    CHECK(ab.identicalTo(pmr::Matrix<double>(3, 2, 8.0)));

    const auto ax{a.dot(x)};
    CHECK_EQ(ax.get_allocator().resource(), &self_resource);
    CHECK(ax.identicalTo(pmr::Vector<double>(3, 12.0)));

    CHECK_EQ(a.transposed().get_allocator().resource(), &self_resource);
    CHECK_EQ(a.adjoint().get_allocator().resource(), &self_resource);
}

consteval auto constantMatrices() -> bool {
    Matrix<double, std::size_t, 2, 3> a(2, 3, 1.0);
    a[1, 2] = 4.0;
    const Matrix<double, std::size_t, 2, 3> b{a + a};
    Matrix<double> c(3, 2, 2.0);
    c *= 0.5;
    c -= Matrix<double>(3, 2, 1.0);
    return b[1, 2] == 8.0 && (b - a)[0, 0] == 1.0 && -a == a * -1.0 &&
           c == Matrix<double>(3, 2, 0.0) && a.euclideanSqr() == 21.0;
}
static_assert(constantMatrices());

TEST_CASE_TEMPLATE(
    "an archive of no matrix leaves an empty one", T, Matrix<double>,
    Matrix<double, int, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    pmr::Matrix<double, int>
) {
    using index_type = typename T::index_type;
    struct Archive final {
        index_type nrows, ncols;
        std::size_t size;
    };
    // Its square wraps around to 0.
    constexpr auto kRoot{static_cast<index_type>(std::size_t{1} << (sizeof(index_type) * 4))};
    for (const auto& [nrows, ncols, size] : std::array<Archive, 6>{
             {{100, 100, 2}, {2, 3, 5}, {2, 3, 7}, {0, 3, 3}, {3, 0, 3}, {kRoot, kRoot, 0}}
         }) {
        CAPTURE(nrows);
        CAPTURE(ncols);
        auto [data, out] = zpp::bits::data_out();
        out(nrows, ncols, std::vector<double>(size, 1.0)).or_throw();

        T matrix(4, 4, 2.0);
        CHECK(zpp::bits::in{data}(matrix) == std::errc::invalid_argument);
        CHECK_EQ(matrix, T(0, 0));
        // It takes a new shape like any other matrix.
        matrix.assign(2, 3, 1.5);
        CHECK_EQ(matrix, T(2, 3, 1.5));
    }

    auto [data, out] = zpp::bits::data_out();
    out(T(2, 3, 1.5)).or_throw();
    data.pop_back();
    T matrix(4, 4, 2.0);
    CHECK(zpp::bits::failure(zpp::bits::in{data}(matrix)));
    CHECK_EQ(matrix, T(0, 0));
}

TEST_CASE("an archive of a negative shape leaves an empty matrix") {
    for (const auto& [nrows, ncols, size] :
         std::array<std::array<int, 3>, 3>{{{-2, -3, 6}, {0, -3, 0}, {-2, 0, 0}}}) {
        auto [data, out] = zpp::bits::data_out();
        out(nrows, ncols, std::vector<double>(static_cast<std::size_t>(size), 1.0)).or_throw();

        Matrix<double, int> matrix(4, 4, 2.0);
        CHECK(zpp::bits::in{data}(matrix) == std::errc::invalid_argument);
        CHECK_EQ(matrix, Matrix<double, int>(0, 0));
    }
}

TEST_CASE("a matrix without elements keeps its shape in an archive") {
    for (const auto& matrix : {Matrix<double>(0, 3), Matrix<double>(3, 0), Matrix<double>()}) {
        auto [data, out] = zpp::bits::data_out();
        out(matrix).or_throw();
        Matrix<double> other(4, 4, 2.0);
        zpp::bits::in{data}(other).or_throw();
        CHECK(other.extents() == matrix.extents());
        CHECK(other.empty());
    }
}

TEST_CASE_TEMPLATE(
    "fixed-size matrices zero every element on default construction", T,
    Matrix<double, std::size_t, 3, 4, std::layout_left>,
    Matrix<float, std::size_t, 16, 16, std::layout_right>,
    Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>
) {
    using V = typename T::value_type;
    constexpr T d; // a constexpr object must have every element initialized
    CHECK_EQ(d, T(d.nrows(), d.ncols(), V(0.0)));
}

// As for Vector: the allocator constructor allocates nothing, and only a dynamic shape reallocates.
static_assert(
    std::is_nothrow_constructible_v<Matrix<double>, const Matrix<double>::allocator_type&>
);
static_assert(
    noexcept(std::declval<Matrix<double, std::size_t, 4, 4>&>().resize(16)) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Matrix<double, std::size_t, 4, 4>&>().reshape(4, 4)) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Matrix<double, std::size_t, 4, 4>&>().reshape(
        Matrix<double, std::size_t, 4, 4>::extents_type{}
    )) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<Matrix<double, std::size_t, 4, 4>&>().assign(4, 4, 1.0)) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<Matrix<double>&>().resize(16)));
static_assert(!noexcept(std::declval<Matrix<double>&>().reshape(4, 4)));
static_assert(!noexcept(std::declval<Matrix<double>&>().assign(4, 4, 1.0)));
static_assert(std::is_nothrow_copy_constructible_v<Matrix<double, std::size_t, 4, 4>>);
static_assert(!std::is_nothrow_copy_constructible_v<Matrix<double>>);
static_assert(!std::is_nothrow_move_assignable_v<pmr::Matrix<double>>);

// resize() takes the storage and leaves one column under layout_left and one row under
// layout_right; reshape() takes the shape, keeping the elements at the start of the storage.
TEST_CASE_TEMPLATE(
    "a dynamic matrix resizes to a count and reshapes to any shape", T, Matrix<double>,
    Matrix<double, int, std::dynamic_extent, std::dynamic_extent, std::layout_right>
) {
    using I = typename T::index_type;
    constexpr bool kLeft{std::is_same_v<typename T::layout_type, std::layout_left>};
    T matrix(2, 3, 1.5);

    matrix.resize(4);
    CHECK_EQ(matrix.size(), 4);
    CHECK_EQ(matrix.nrows(), I{kLeft ? 4 : 1});
    CHECK_EQ(matrix.ncols(), I{kLeft ? 1 : 4});

    matrix.reshape(3, 5);
    CHECK_EQ(matrix.size(), 15);
    CHECK_EQ(matrix.nrows(), I{3});
    CHECK_EQ(matrix.ncols(), I{5});
    CHECK_EQ(matrix.data()[3], 1.5);
    CHECK_EQ(matrix.data()[4], 0.0);

    matrix.reshape(typename T::extents_type{2, 2});
    CHECK_EQ(matrix, T(2, 2, 1.5));
}

TEST_CASE("a fixed-size matrix resizes only to its size and reshapes only to its shape") {
    using T = Matrix<double, std::size_t, 3, 4>;
    T matrix(3, 4, 1.5);

    matrix.resize(12);
    matrix.reshape(3, 4);
    matrix.reshape(T::extents_type{});
    CHECK_EQ(matrix, T(3, 4, 1.5));
#if BASJOO_CHECK_PARAMS == 1
    CHECK_THROWS_AS(matrix.resize(9), std::invalid_argument);
    CHECK_THROWS_AS(matrix.reshape(4, 3), std::invalid_argument);
#endif
}

namespace {

using Fixed = Matrix<double, std::size_t, 4, 4>;
using Dynamic = Matrix<double>;

// A fixed size skips the checks and allocates nothing. A dynamic result allocates; reusing an
// rvalue operand does not, and throws only through the check.
static_assert(noexcept(std::declval<const Fixed&>().transposed()));
static_assert(
    noexcept(std::declval<const Matrix<std::complex<double>, std::size_t, 4, 4>&>().adjoint())
);
static_assert(noexcept(std::declval<const Fixed&>().dot(std::declval<const Fixed&>())));
static_assert(noexcept(std::declval<const Fixed&>()
                           .dot(std::declval<const Vector<double, std::size_t, 4>&>())));
static_assert(noexcept(std::declval<const Fixed&>() + std::declval<const Fixed&>()));
static_assert(!noexcept(std::declval<const Dynamic&>().transposed()));
static_assert(!noexcept(std::declval<const Dynamic&>().dot(std::declval<const Dynamic&>())));
static_assert(!noexcept(std::declval<const Dynamic&>() + std::declval<const Dynamic&>()));
static_assert(
    noexcept(std::declval<Dynamic>() + std::declval<const Dynamic&>()) == !BASJOO_CHECK_PARAMS
);
static_assert(
    noexcept(std::declval<const Dynamic&>() - std::declval<Dynamic>()) == !BASJOO_CHECK_PARAMS
);

} // namespace

} // namespace basjoo::math

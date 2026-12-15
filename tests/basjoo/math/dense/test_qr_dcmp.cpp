/**
 * @file test_qr_dcmp.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-01-14
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/dense/qr_dcmp.hpp"

#include <array>
#include <complex>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "basjoo/math/dense/detail/dense_degenerate_trait.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/type_traits.hpp"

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

constexpr std::array<double, kNRows> kBRealValues{-281.2042, 201.0305,  860.8241,  574.7355,
                                                  -478.0013, 922.1276,  297.3931,  82.7102,
                                                  20.8434,   178.7692,  -637.5437, -287.4113,
                                                  417.9586,  -963.2638, 852.9532,  -409.2006};

constexpr std::array<double, kNRows> kBImagValues{941.3074,  219.3982,  -898.9647, 512.4636,
                                                  -862.3371, -639.5703, 820.1686,  524.2200,
                                                  575.2414,  219.9055,  -736.2512, -789.8754,
                                                  -511.0101, -449.6304, 651.3532,  -448.5029};

// A matrix type with the Lapack argument of the decomposition under test.
template <typename M, bool Lapack>
struct Case final {
    using matrix_type = M;
    static constexpr bool kLapack{Lapack};
};

} // namespace

namespace basjoo::math {

using namespace std::literals::complex_literals;

// clang-format off
TEST_CASE_TEMPLATE("MatrixTest", C,
    Case<Matrix<float, std::size_t, 16, 16, std::layout_left>, false>, Case<Matrix<float, std::size_t, 16, 16, std::layout_left>, true>,
    Case<Matrix<double, std::size_t, 16, 16, std::layout_left>, false>, Case<Matrix<double, std::size_t, 16, 16, std::layout_left>, true>,
    Case<Matrix<float, std::size_t, 16, 16, std::layout_right>, false>, Case<Matrix<float, std::size_t, 16, 16, std::layout_right>, true>,
    Case<Matrix<double, std::size_t, 16, 16, std::layout_right>, false>, Case<Matrix<double, std::size_t, 16, 16, std::layout_right>, true>,
    Case<Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, false>, Case<Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, true>,
    Case<Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, false>, Case<Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, true>,
    Case<Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, false>, Case<Matrix<float, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, true>,
    Case<Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, false>, Case<Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, true>,
    Case<Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left>, false>, Case<Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_left>, true>,
    Case<Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>, false>, Case<Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_left>, true>,
    Case<Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>, false>, Case<Matrix<std::complex<float>, std::size_t, 16, 16, std::layout_right>, true>,
    Case<Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_right>, false>, Case<Matrix<std::complex<double>, std::size_t, 16, 16, std::layout_right>, true>,
    Case<Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, false>, Case<Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, true>,
    Case<Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, false>, Case<Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>, true>,
    Case<Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, false>, Case<Matrix<std::complex<float>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, true>,
    Case<Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, false>, Case<Matrix<std::complex<double>, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>, true>) {
    // clang-format on
    using T = typename C::matrix_type;

    T A(kNRows, kNCols, 0.0);
    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] = kRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            A[kRowIndices[i], kColIndices[i]] =
                typename T::value_type(kRealValues[i], kImagValues[i]);
        }
    }

    CHECK_EQ(A.nrows(), kNRows);
    CHECK_EQ(A.ncols(), kNCols);

    for (std::size_t i{0}; i < kNumValues; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(
                A[kRowIndices[i], kColIndices[i]], doctest::Approx(kRealValues[i]).epsilon(5E-8)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(
                A[kRowIndices[i], kColIndices[i]], doctest::Approx(kRealValues[i]).epsilon(1E-16)
            );
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            const typename T::value_type& val{A[kRowIndices[i], kColIndices[i]]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(5E-8));
            CHECK_EQ(val.imag(), doctest::Approx(kImagValues[i]).epsilon(5E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            const typename T::value_type& val{A[kRowIndices[i], kColIndices[i]]};
            CHECK_EQ(val.real(), doctest::Approx(kRealValues[i]).epsilon(1E-16));
            CHECK_EQ(val.imag(), doctest::Approx(kImagValues[i]).epsilon(1E-16));
        }
    }

    detail::DenseDegenerateTraitT<T> b(kNRows);
    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_floating_point_v<typename T::value_type>) {
            b[i] = kBRealValues[i];
        }
        if constexpr (isComplexArithmeticV<typename T::value_type>) {
            b[i] = typename T::value_type(kBRealValues[i], kBImagValues[i]);
        }
    }

    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(b[i], doctest::Approx(kBRealValues[i]).epsilon(6E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(b[i], doctest::Approx(kBRealValues[i]).epsilon(1E-16));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            const typename T::value_type& val{b[i]};
            CHECK_EQ(val.real(), doctest::Approx(kBRealValues[i]).epsilon(6E-8));
            CHECK_EQ(val.imag(), doctest::Approx(kBImagValues[i]).epsilon(6E-8));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            const typename T::value_type& val{b[i]};
            CHECK_EQ(val.real(), doctest::Approx(kBRealValues[i]).epsilon(1E-16));
            CHECK_EQ(val.imag(), doctest::Approx(kBImagValues[i]).epsilon(1E-16));
        }
    }

    const QrDcmp<T, C::kLapack> qr_dcmp(A);

    const T A_inv = qr_dcmp.solve();
    const T I = A.dot(A_inv);

    for (std::size_t i{0}; i < kNRows; ++i) {
        for (std::size_t j{0}; j < kNCols; ++j) {
            if constexpr (std::is_same_v<typename T::value_type, float>) {
                CHECK_EQ(
                    I[i, j],
                    doctest::Approx(static_cast<typename T::value_type>(i == j)).epsilon(2E-4)
                );
            }
            if constexpr (std::is_same_v<typename T::value_type, double>) {
                CHECK_EQ(
                    I[i, j],
                    doctest::Approx(static_cast<typename T::value_type>(i == j)).epsilon(1E-12)
                );
            }
            if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
                const typename T::value_type& val{I[i, j]};
                CHECK_EQ(
                    val.real(),
                    doctest::Approx(static_cast<typename T::value_type::value_type>(i == j))
                        .epsilon(2E-4)
                );
                CHECK_EQ(val.imag(), doctest::Approx(0.0).epsilon(2E-4));
            }
            if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
                const typename T::value_type& val{I[i, j]};
                CHECK_EQ(
                    val.real(),
                    doctest::Approx(static_cast<typename T::value_type::value_type>(i == j))
                        .epsilon(1E-12)
                );
                CHECK_EQ(val.imag(), doctest::Approx(0.0).epsilon(1E-12));
            }
        }
    }

    const auto x = qr_dcmp.solve(b);
    const auto Ax = A.dot(x);

    for (std::size_t i{0}; i < kNRows; ++i) {
        if constexpr (std::is_same_v<typename T::value_type, float>) {
            CHECK_EQ(Ax[i], doctest::Approx(b[i]).epsilon(2E-4));
        } else if constexpr (std::is_same_v<typename T::value_type, double>) {
            CHECK_EQ(Ax[i], doctest::Approx(b[i]).epsilon(1E-12));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<float>>) {
            // Errors on the scale of |b[8]| = |20.8 + 575.2i| leave its small real part up to
            // 2.2E-4 off under the native reflections, depending on codegen.
            CHECK_EQ(Ax[i].real(), doctest::Approx(b[i].real()).epsilon(5E-4));
            CHECK_EQ(Ax[i].imag(), doctest::Approx(b[i].imag()).epsilon(8E-5));
        }
        if constexpr (std::is_same_v<typename T::value_type, std::complex<double>>) {
            CHECK_EQ(Ax[i].real(), doctest::Approx(b[i].real()).epsilon(1E-12));
            CHECK_EQ(Ax[i].imag(), doctest::Approx(b[i].imag()).epsilon(2E-13));
        }
    }
}

// clang-format off
TEST_CASE_TEMPLATE("QrDcmp solves vector and matrix right-hand sides at every static size", C,
    Case<Matrix<double, std::size_t, 2, 2, std::layout_left>, false>, Case<Matrix<double, std::size_t, 2, 2, std::layout_left>, true>,
    Case<Matrix<double, std::size_t, 2, 2, std::layout_right>, false>, Case<Matrix<double, std::size_t, 2, 2, std::layout_right>, true>,
    Case<Matrix<double, std::size_t, 3, 3, std::layout_left>, false>, Case<Matrix<double, std::size_t, 3, 3, std::layout_left>, true>,
    Case<Matrix<double, std::size_t, 3, 3, std::layout_right>, false>, Case<Matrix<double, std::size_t, 3, 3, std::layout_right>, true>,
    Case<Matrix<double, std::size_t, 4, 4, std::layout_left>, false>, Case<Matrix<double, std::size_t, 4, 4, std::layout_left>, true>,
    Case<Matrix<double, std::size_t, 4, 4, std::layout_right>, false>, Case<Matrix<double, std::size_t, 4, 4, std::layout_right>, true>) {
    // clang-format on
    using T = typename C::matrix_type;
    using layout_type = typename T::layout_type;
    using rhs_type =
        Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, layout_type>;
    constexpr std::size_t kN{T::static_extent(0)};

    // Diagonally dominant tridiagonal, hence well conditioned.
    T A(kN, kN, 0.0);
    for (std::size_t i{0}; i < kN; ++i) {
        A[i, i] = 4.0 + static_cast<double>(i);
        if (i + 1 < kN) {
            A[i, i + 1] = 1.0;
            A[i + 1, i] = 1.0;
        }
    }
    const QrDcmp<T, C::kLapack> dcmp(A);

    const auto make_rhs = [](std::size_t nrhs) -> rhs_type {
        rhs_type b(kN, nrhs);
        for (std::size_t i{0}; i < kN; ++i) {
            for (std::size_t j{0}; j < nrhs; ++j) {
                b[i, j] = static_cast<double>(i * nrhs + j) - 3.0;
            }
        }
        return b;
    };
    const auto check_matrix = [&](const rhs_type& b) {
        const auto x = dcmp.solve(b);
        for (std::size_t i{0}; i < kN; ++i) {
            for (std::size_t j{0}; j < b.ncols(); ++j) {
                double ax{0.0};
                for (std::size_t k{0}; k < kN; ++k) {
                    ax += A[i, k] * x[k, j];
                }
                CHECK_EQ(ax, doctest::Approx(b[i, j]).epsilon(1E-12));
            }
        }
    };

    SUBCASE("vector right-hand side") {
        Vector<double, std::size_t, kN> b(kN);
        for (std::size_t i{0}; i < kN; ++i) {
            b[i] = static_cast<double>(i) - 1.5;
        }
        const auto x = dcmp.solve(b);
        for (std::size_t i{0}; i < kN; ++i) {
            double ax{0.0};
            for (std::size_t k{0}; k < kN; ++k) {
                ax += A[i, k] * x[k];
            }
            CHECK_EQ(ax, doctest::Approx(b[i]).epsilon(1E-12));
        }
    }

    SUBCASE("matrix right-hand side up to the factorization width") {
        check_matrix(make_rhs(1));
        check_matrix(make_rhs(kN));
    }
    SUBCASE("a matrix right-hand side wider than the factorization") {
        if constexpr (C::kLapack) {
            // LAPACK's workspace keeps the static extent of the factorization.
            CHECK_THROWS_AS(static_cast<void>(dcmp.solve(make_rhs(kN + 2))), std::invalid_argument);
        } else {
            check_matrix(make_rhs(kN + 2));
        }
    }

    SUBCASE("containers of scalars and of vectors") {
        std::vector<double> b1(kN);
        std::vector<Vec2d> b2(kN);
        std::vector<Vector<double>> b3(kN, Vector<double>(3));
        for (std::size_t i{0}; i < kN; ++i) {
            b1[i] = static_cast<double>(i) - 1.5;
            b2[i] = Vec2d{b1[i], 2.0 * b1[i] + 1.0};
            for (std::size_t j{0}; j < 3; ++j) {
                b3[i][j] = static_cast<double>(i * 3 + j) - 3.0;
            }
        }
        const std::vector<double> x1 = dcmp.solve(b1);
        const std::vector<Vec2d> x2 = dcmp.solve(b2);
        const std::vector<Vector<double>> x3 = dcmp.solve(b3);
        for (std::size_t i{0}; i < kN; ++i) {
            double ax1{0.0};
            Vec2d ax2{0.0, 0.0};
            Vector<double> ax3(3, 0.0);
            for (std::size_t k{0}; k < kN; ++k) {
                ax1 += A[i, k] * x1[k];
                ax2 += A[i, k] * x2[k];
                ax3 += A[i, k] * x3[k];
            }
            CHECK_EQ(ax1, doctest::Approx(b1[i]).epsilon(1E-12));
            for (std::size_t j{0}; j < 2; ++j) {
                CHECK_EQ(ax2[j], doctest::Approx(b2[i][j]).epsilon(1E-12));
            }
            for (std::size_t j{0}; j < 3; ++j) {
                CHECK_EQ(ax3[j], doctest::Approx(b3[i][j]).epsilon(1E-12));
            }
        }
    }

#if BASJOO_CHECK_PARAMS == 1
    SUBCASE("a right-hand side of another number of rows") {
        CHECK_THROWS_AS(
            static_cast<void>(dcmp.solve(std::vector<double>(kN + 1))), std::invalid_argument
        );
        CHECK_THROWS_AS(
            static_cast<void>(dcmp.solve(std::vector<Vec2d>(kN - 1))), std::invalid_argument
        );
        CHECK_THROWS_AS(
            static_cast<void>(dcmp.solve(Vector<double>(kN + 1))), std::invalid_argument
        );
        CHECK_THROWS_AS(static_cast<void>(dcmp.solve(rhs_type(kN + 1, 1))), std::invalid_argument);
    }
#endif

    SUBCASE("a right-hand side of the other storage order does not match solve") {
        using other_layout = std::conditional_t<
            std::is_same_v<layout_type, std::layout_left>, std::layout_right, std::layout_left>;
        using other_rhs_type =
            Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, other_layout>;
        static_assert(requires(const QrDcmp<T, C::kLapack>& d, const rhs_type& b) { d.solve(b); });
        static_assert(!requires(const QrDcmp<T, C::kLapack>& d, const other_rhs_type& b) {
            d.solve(b);
        });
    }
}

// clang-format off
TEST_CASE_TEMPLATE("QrDcmp solves a complex system for vectors in a container", C,
    Case<Matrix<std::complex<double>, std::size_t, 5, 5, std::layout_left>, false>, Case<Matrix<std::complex<double>, std::size_t, 5, 5, std::layout_left>, true>,
    Case<Matrix<std::complex<double>, std::size_t, 5, 5, std::layout_right>, false>, Case<Matrix<std::complex<double>, std::size_t, 5, 5, std::layout_right>, true>) {
    // clang-format on
    using T = typename C::matrix_type;
    constexpr std::size_t kN{5};

    // The reflections of geqrf are complex, so applying them takes their conjugates.
    T A(kN, kN, 0.0);
    for (std::size_t i{0}; i < kN; ++i) {
        for (std::size_t j{0}; j < kN; ++j) {
            A[i, j] = std::complex<double>(
                0.125 * static_cast<double>((i * 3 + j * 5) % 7),
                0.25 - 0.125 * static_cast<double>(j)
            );
        }
        A[i, i] += std::complex<double>(1.0, -0.5);
        A[i, (i + 1) % kN] += std::complex<double>(2.0, 3.0);
    }
    std::vector<Vec2z> b(kN);
    for (std::size_t i{0}; i < kN; ++i) {
        const auto r{static_cast<double>(i)};
        b[i] = Vec2z{std::complex<double>(r - 1.5, 2.5 - r), std::complex<double>(0.5 * r, -3.0)};
    }

    const std::vector<Vec2z> x = QrDcmp<T, C::kLapack>(A).solve(b);
    for (std::size_t i{0}; i < kN; ++i) {
        Vec2z ax{0.0, 0.0};
        for (std::size_t k{0}; k < kN; ++k) {
            ax += A[i, k] * x[k];
        }
        for (std::size_t j{0}; j < 2; ++j) {
            CHECK_LT(std::abs(ax[j] - b[i][j]), 1E-12);
        }
    }
}

namespace {

using Fixed = Matrix<double, std::size_t, 4, 4>;
using Dynamic = Matrix<double>;

// The native code on a fixed size allocates nothing: the constructor throws only through the
// check, and solve() not at all. LAPACK reports failures by throwing; a dynamic size allocates.
static_assert(std::is_nothrow_constructible_v<QrDcmp<Fixed>, Fixed> == !BASJOO_CHECK_PARAMS);
static_assert(noexcept(std::declval<const QrDcmp<Fixed>&>().solve()));
static_assert(
    noexcept(std::declval<const QrDcmp<Fixed>&>().solve(Vector<double, std::size_t, 4>{})) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!std::is_nothrow_constructible_v<QrDcmp<Dynamic>, Dynamic>);
static_assert(!noexcept(std::declval<const QrDcmp<Dynamic>&>().solve()));
static_assert(!std::is_nothrow_constructible_v<QrDcmp<Fixed, true>, Fixed>);
static_assert(!noexcept(std::declval<const QrDcmp<Fixed, true>&>().solve()));
// Elements that allocate, such as dynamic vectors, make every substitution step allocate.
static_assert(
    noexcept(std::declval<const QrDcmp<Fixed>&>().solve(std::vector<Vec2d>{})) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<const QrDcmp<Fixed>&>().solve(std::vector<Vector<double>>{})));

} // namespace

} // namespace basjoo::math

/**
 * @file test_qdldl_dcmp.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-06-06
 *
 * @copyright Copyright (c) 2026 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/qdldl_dcmp.hpp"

#include <array>
#include <mdspan>
#include <span>
#include <stdexcept>
#include <vector>

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

#include "basjoo/math/dense/mat33.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/sparse/csc_matrix.hpp"

namespace basjoo::math {

// Test matrix (upper triangular part only):
//
//   A = [ 4  1  0 ]
//       [ 1  3  1 ]
//       [ 0  1  2 ]
//
//   det(A) = 18
//
//   A^{-1} = (1/18) * [  5  -2   1 ]
//                     [ -2   8  -4 ]
//                     [  1  -4  11 ]

constexpr std::array<std::array<double, 3>, 3> kInverse{
    {{5.0 / 18.0, -2.0 / 18.0, 1.0 / 18.0},
     {-2.0 / 18.0, 8.0 / 18.0, -4.0 / 18.0},
     {1.0 / 18.0, -4.0 / 18.0, 11.0 / 18.0}}
};

TEST_CASE("FactorAndSolve") {
    CscMatrix<double, int> mat(3, 3);
    mat.updateCoeff(0, 0, 4.0);
    mat.updateCoeff(0, 1, 1.0);
    mat.updateCoeff(1, 1, 3.0);
    mat.updateCoeff(1, 2, 1.0);
    mat.updateCoeff(2, 2, 2.0);

    const QdldlDcmp<CscMatrix<double, int>> dcmp{mat};

    SUBCASE("SolveB0") {
        Vector<double, std::size_t, std::dynamic_extent> b(3, 0.0);
        b[0] = 1.0;
        const auto x = dcmp.solve(b);
        CHECK(x[0] == doctest::Approx(5.0 / 18.0).epsilon(1e-14));
        CHECK(x[1] == doctest::Approx(-2.0 / 18.0).epsilon(1e-14));
        CHECK(x[2] == doctest::Approx(1.0 / 18.0).epsilon(1e-14));
    }

    SUBCASE("SolveB1") {
        Vector<double, std::size_t, std::dynamic_extent> b(3, 0.0);
        b[1] = 1.0;
        const auto x = dcmp.solve(b);
        CHECK(x[0] == doctest::Approx(-2.0 / 18.0).epsilon(1e-14));
        CHECK(x[1] == doctest::Approx(8.0 / 18.0).epsilon(1e-14));
        CHECK(x[2] == doctest::Approx(-4.0 / 18.0).epsilon(1e-14));
    }

    SUBCASE("SolveB2") {
        Vector<double, std::size_t, std::dynamic_extent> b(3, 0.0);
        b[2] = 1.0;
        const auto x = dcmp.solve(b);
        CHECK(x[0] == doctest::Approx(1.0 / 18.0).epsilon(1e-14));
        CHECK(x[1] == doctest::Approx(-4.0 / 18.0).epsilon(1e-14));
        CHECK(x[2] == doctest::Approx(11.0 / 18.0).epsilon(1e-14));
    }

    // Columns 0 and 1 of the identity.
    SUBCASE("SolveContainers") {
        const std::vector<double> x = dcmp.solve(std::vector<double>{1.0, 0.0, 0.0});
        const std::vector<Vec2d> y =
            dcmp.solve(std::vector<Vec2d>{Vec2d{1.0, 0.0}, Vec2d{0.0, 1.0}, Vec2d{0.0, 0.0}});
        for (std::size_t i{0}; i < 3; ++i) {
            CHECK_EQ(x[i], doctest::Approx(kInverse[i][0]).epsilon(1E-14));
            CHECK_EQ(y[i][0], doctest::Approx(kInverse[i][0]).epsilon(1E-14));
            CHECK_EQ(y[i][1], doctest::Approx(kInverse[i][1]).epsilon(1E-14));
        }
    }

    SUBCASE("NothrowUnlessChecked") {
        static_assert(noexcept(dcmp.solve(std::vector<Vec2d>{})) == !BASJOO_CHECK_PARAMS);
        static_assert(!noexcept(dcmp.solve(std::vector<Vector<double>>{})));
    }

#if BASJOO_CHECK_PARAMS == 1
    SUBCASE("ErrorNumRows") {
        CHECK_THROWS_AS(
            static_cast<void>(dcmp.solve(std::vector<double>(4))), std::invalid_argument
        );
        CHECK_THROWS_AS(static_cast<void>(dcmp.solve(Matrix<double>(2, 3))), std::invalid_argument);
    }
#endif
}

// The solution overwrites a copy of the right-hand side: that of a view still points to the
// original.
TEST_CASE_TEMPLATE("RejectsViews", T, std::span<double>, std::span<const double>) {
    static_assert(!requires(const QdldlDcmp<CscMatrix<double, int>>& d, T b) { d.solve(b); });
}

// Mat33 pads each of its columns, or rows, to four elements.
// clang-format off
TEST_CASE_TEMPLATE("SolveMatrix", T,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>,
    Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>,
    Mat33<double, std::size_t, std::layout_left>, Mat33<double, std::size_t, std::layout_right>) {
    // clang-format on
    CscMatrix<double, int> mat(3, 3);
    mat.updateCoeff(0, 0, 4.0);
    mat.updateCoeff(0, 1, 1.0);
    mat.updateCoeff(1, 1, 3.0);
    mat.updateCoeff(1, 2, 1.0);
    mat.updateCoeff(2, 2, 2.0);

    T identity(3, 3, 0.0);
    for (std::size_t i{0}; i < 3; ++i) {
        identity[i, i] = 1.0;
    }
    const T x = QdldlDcmp<CscMatrix<double, int>>(mat).solve(identity);
    for (std::size_t i{0}; i < 3; ++i) {
        for (std::size_t j{0}; j < 3; ++j) {
            CHECK_EQ(x[i, j], doctest::Approx(kInverse[i][j]).epsilon(1E-14));
        }
    }
}

TEST_CASE("ErrorNotUpperTriangular") {
    CscMatrix<double, int> mat(2, 2);
    mat.updateCoeff(0, 0, 4.0);
    mat.updateCoeff(1, 0, 1.0); // below diagonal — violates upper-triangular requirement
    mat.updateCoeff(1, 1, 3.0);
    CHECK_THROWS_AS((QdldlDcmp<CscMatrix<double, int>>{mat}), std::invalid_argument);
}

TEST_CASE("ErrorZeroDiagonal") {
    CscMatrix<double, int> mat(2, 2);
    mat.updateCoeff(0, 0, 0.0); // zero diagonal → D[0] = 0 → factorization fails
    mat.updateCoeff(0, 1, 1.0);
    mat.updateCoeff(1, 1, 1.0);
    CHECK_THROWS_AS((QdldlDcmp<CscMatrix<double, int>>{mat}), std::runtime_error);
}

// Data taken verbatim from qdldl/examples/example.c.
// A is 10x10, quasi-definite, upper-triangular part stored in CSC.
TEST_CASE("ExampleFromQdldlSource") {
    constexpr int kN{10};
    constexpr std::array<int, 11> kAp{0, 1, 2, 4, 5, 6, 8, 10, 12, 14, 17};
    constexpr std::array<int, 17> kAi{0, 1, 1, 2, 3, 4, 1, 5, 0, 6, 3, 7, 6, 8, 1, 2, 9};
    constexpr std::array<double, 17> kAx{1.0,        0.460641,   -0.121189, 0.417928,  0.177828,
                                         0.1,        -0.0290058, -1.0,      0.350321,  -0.441092,
                                         -0.0845395, -0.316228,  0.178663,  -0.299077, 0.182452,
                                         -1.56506,   -0.1};
    constexpr std::array<double, kN> kB{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};

    CscMatrix<double, int> mat(kN, kN);
    for (int j{0}; j < kN; ++j) {
        for (int k{kAp[j]}; k < kAp[j + 1]; ++k) {
            mat.updateCoeff(kAi[k], j, kAx[k]);
        }
    }

    const QdldlDcmp<CscMatrix<double, int>> dcmp{mat};

    Vector<double, std::size_t, std::dynamic_extent> rhs(kN, 0.0);
    for (int i{0}; i < kN; ++i) {
        rhs[i] = kB[i];
    }
    const auto x = dcmp.solve(rhs);

    // Verify residual r = A*x ≈ b using the symmetric upper-triangular structure.
    std::array<double, kN> r{};
    for (int j{0}; j < kN; ++j) {
        for (int k{kAp[j]}; k < kAp[j + 1]; ++k) {
            const int row{kAi[k]};
            r[row] += kAx[k] * x[j];
            if (row != j) {
                r[j] += kAx[k] * x[row];
            }
        }
    }
    for (int i{0}; i < kN; ++i) {
        CHECK(r[i] == doctest::Approx(kB[i]).epsilon(1e-10));
    }
}

} // namespace basjoo::math

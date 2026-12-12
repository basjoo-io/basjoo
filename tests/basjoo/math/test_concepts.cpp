/**
 * @file test_concepts.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit tests for the scalar arithmetic concepts.
 * @version 0.1
 * @date 2026-10-14
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/concepts.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <deque>
#include <list>
#include <mdspan>
#include <memory_resource>
#include <span>
#include <string>
#include <vector>

#include "basjoo/math/dense/dense_arithmetic_base.hpp"
#include "basjoo/math/dense/matrix.hpp"
// Brings the dense operator templates constrained on ScalarArithmetic into scope, the setting in
// which an operator-probing ComplexArithmetic recursed into itself on MSVC.
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/sparse/csc_matrix.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace test_concepts {

// A vector that is a struct of named fields, the shape of the bicycle states: it has none of
// coeff(), euclideanTo() or stride(), only what VecArithmetic and the operators of
// DenseArithmeticBase ask for.
struct FieldVec final : public basjoo::math::DenseArithmeticBase {
    using value_type = double;
    using size_type = std::size_t;
    using index_type = std::size_t;
    using rank_type = std::size_t;
    using extents_type = std::extents<index_type, 3>;

    static constexpr auto rank() noexcept -> rank_type { return 1; }

    static constexpr auto extent([[maybe_unused]] rank_type r) noexcept -> index_type {
        return size();
    }

    static constexpr auto size() noexcept -> size_type { return 3; }

    constexpr auto data() noexcept -> value_type* { return &x; }

    constexpr auto data() const noexcept -> const value_type* { return &x; }

    constexpr auto operator[](index_type i) noexcept -> value_type& { return data()[i]; }

    double x{0.0};
    double y{0.0};
    double z{0.0};
};

// Exposes the full std::complex surface without being a std::complex specialization. Declared
// only: the members are named in unevaluated operands alone.
struct ComplexLike {
    using value_type = double;

    auto real() const -> double;
    auto imag() const -> double;

    friend auto operator+(ComplexLike, ComplexLike) -> ComplexLike;
    friend auto operator-(ComplexLike, ComplexLike) -> ComplexLike;
    friend auto operator*(ComplexLike, ComplexLike) -> ComplexLike;
    friend auto operator/(ComplexLike, ComplexLike) -> ComplexLike;
    friend auto operator+(ComplexLike, double) -> ComplexLike;
    friend auto operator-(ComplexLike, double) -> ComplexLike;
    friend auto operator*(ComplexLike, double) -> ComplexLike;
    friend auto operator/(ComplexLike, double) -> ComplexLike;
    friend auto operator+(double, ComplexLike) -> ComplexLike;
    friend auto operator-(double, ComplexLike) -> ComplexLike;
    friend auto operator*(double, ComplexLike) -> ComplexLike;
    friend auto operator/(double, ComplexLike) -> ComplexLike;
};

// Has the arithmetic of a right-hand side's elements, but a decomposition could not keep its last
// few rows in a std::array of them. Declared only, too.
struct NoDefault {
    explicit NoDefault(double);

    friend auto operator+(const NoDefault&, const NoDefault&) -> NoDefault;
    friend auto operator-(const NoDefault&, const NoDefault&) -> NoDefault;
    friend auto operator*(double, const NoDefault&) -> NoDefault;
    friend auto operator/(const NoDefault&, double) -> NoDefault;
};

} // namespace test_concepts

TEST_CASE_TEMPLATE(
    "ComplexArithmetic accepts std::complex over floating-point types", T, std::complex<float>,
    std::complex<double>, std::complex<long double>
) {
    using basjoo::math::ComplexArithmetic;
    using basjoo::math::ScalarArithmetic;

    static_assert(ComplexArithmetic<T>);
    static_assert(ComplexArithmetic<const T>);
    static_assert(ComplexArithmetic<T&>);
    static_assert(ComplexArithmetic<const T&>);
    static_assert(ComplexArithmetic<T&&>);
    static_assert(ScalarArithmetic<T>);
    static_assert(ScalarArithmetic<const T&>);
}

TEST_CASE_TEMPLATE(
    "ComplexArithmetic rejects real scalars and non-complex types", T, float, double, int,
    std::complex<int>, test_concepts::ComplexLike, std::vector<std::complex<double>>,
    basjoo::math::Vec2d, basjoo::math::Vec2z, basjoo::math::Vec3z
) {
    static_assert(!basjoo::math::ComplexArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "ScalarArithmetic accepts arithmetic types", T, float, double, int, std::size_t, const double&
) {
    static_assert(basjoo::math::ScalarArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "ScalarArithmetic rejects non-scalar types", T, std::complex<int>, test_concepts::ComplexLike,
    basjoo::math::Vec2d, basjoo::math::Vec3z
) {
    static_assert(!basjoo::math::ScalarArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "VecArithmetic accepts dense vectors of rank one", T, basjoo::math::Vec2d, basjoo::math::Vec3z,
    basjoo::math::Vector<float, std::size_t, 5>, basjoo::math::Vector<double>,
    basjoo::math::Vector<double, int, 4>, basjoo::math::pmr::Vector<std::complex<double>>,
    test_concepts::FieldVec
) {
    using basjoo::math::GeneralArithmetic;
    using basjoo::math::MatArithmetic;
    using basjoo::math::VecArithmetic;

    static_assert(VecArithmetic<T>);
    static_assert(VecArithmetic<const T&>);
    static_assert(VecArithmetic<T&&>);
    static_assert(GeneralArithmetic<T>);
    static_assert(!MatArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "MatArithmetic accepts dense matrices of rank two", T,
    basjoo::math::Matrix<double, std::size_t, 3, 3>, basjoo::math::Matrix<float, std::size_t, 2, 2>,
    basjoo::math::Matrix<std::complex<float>>, basjoo::math::Matrix<double, int>,
    basjoo::math::pmr::Matrix<double, std::size_t, std::layout_right>
) {
    using basjoo::math::GeneralArithmetic;
    using basjoo::math::MatArithmetic;
    using basjoo::math::VecArithmetic;

    static_assert(MatArithmetic<T>);
    static_assert(MatArithmetic<const T&>);
    static_assert(MatArithmetic<T&&>);
    static_assert(GeneralArithmetic<T>);
    // A matrix has size(), data() and a linear operator[] as well, so the rank alone keeps it from
    // passing for a vector.
    static_assert(!VecArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "VecArithmetic and MatArithmetic reject scalars and containers", T, double, int,
    std::complex<double>, std::vector<double>, test_concepts::ComplexLike
) {
    static_assert(!basjoo::math::VecArithmetic<T>);
    static_assert(!basjoo::math::MatArithmetic<T>);
}

TEST_CASE_TEMPLATE(
    "MatSolveRhs accepts dense right-hand sides and containers of scalars and vectors", T,
    basjoo::math::Vec2d, basjoo::math::Vec3d, basjoo::math::Vector<double>,
    basjoo::math::Vector<double, int, 5>, basjoo::math::pmr::Vector<double>,
    basjoo::math::Matrix<double>, basjoo::math::Mat33d, std::vector<double>, std::array<double, 4>,
    std::pmr::vector<double>, std::vector<basjoo::math::Vec2d>, std::array<basjoo::math::Vec3d, 7>,
    std::vector<basjoo::math::Vector<double>>, std::vector<basjoo::math::Mat22d>,
    std::vector<std::complex<double>>, std::vector<basjoo::math::Vec2s>
) {
    using basjoo::math::Matrix;
    using basjoo::math::MatSolveRhs;
    using sparse_type = basjoo::math::CscMatrix<double, int>;

    static_assert(MatSolveRhs<T, Matrix<double>>);
    static_assert(MatSolveRhs<const T, Matrix<double>>);
    static_assert(MatSolveRhs<const T&, const Matrix<double>&>);
    static_assert(MatSolveRhs<T&&, Matrix<double>&&>);
    static_assert(MatSolveRhs<T, sparse_type>);
    static_assert(MatSolveRhs<const T&, const sparse_type&>);
}

TEST_CASE_TEMPLATE(
    "MatSolveRhs rejects other scalars, views and containers it cannot solve in", T,
    basjoo::math::Vec2s, basjoo::math::Vector<float>, basjoo::math::Vector<std::complex<double>>,
    basjoo::math::Matrix<float>, std::vector<float>, std::vector<int>, std::span<double>,
    std::span<const double>, std::mdspan<double, std::dextents<std::size_t, 1>>,
    std::mdspan<double, std::dextents<std::size_t, 2>>, std::vector<bool>, std::deque<double>,
    std::list<double>, std::string, std::vector<std::vector<double>>,
    std::vector<test_concepts::NoDefault>, double, double*, double[4], void*
) {
    using basjoo::math::Matrix;
    using basjoo::math::MatSolveRhs;
    using sparse_type = basjoo::math::CscMatrix<double, int>;

    static_assert(!MatSolveRhs<T, Matrix<double>>);
    static_assert(!MatSolveRhs<const T&, const Matrix<double>&>);
    static_assert(!MatSolveRhs<T, sparse_type>);
    static_assert(!MatSolveRhs<const T&, const sparse_type&>);
}

TEST_CASE(
    "MatSolveRhs matches the scalars of a container and the layout of a matrix to the matrix"
) {
    using basjoo::math::Matrix;
    using basjoo::math::MatSolveRhs;
    using complex_type = std::complex<double>;
    using left_type =
        Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_left>;
    using right_type =
        Matrix<double, std::size_t, std::dynamic_extent, std::dynamic_extent, std::layout_right>;
    using sparse_type = basjoo::math::CscMatrix<double, int>;

    // The product of the matrix's scalar and an element must be an element.
    static_assert(MatSolveRhs<std::vector<double>, Matrix<float>>);
    static_assert(!MatSolveRhs<std::vector<double>, Matrix<complex_type>>);
    static_assert(MatSolveRhs<std::vector<basjoo::math::Vec2z>, Matrix<complex_type>>);

    // A matrix without a layout of its own takes either.
    static_assert(MatSolveRhs<left_type, left_type>);
    static_assert(!MatSolveRhs<left_type, right_type>);
    static_assert(!MatSolveRhs<right_type, left_type>);
    static_assert(MatSolveRhs<right_type, right_type>);
    static_assert(MatSolveRhs<left_type, sparse_type>);
    static_assert(MatSolveRhs<right_type, sparse_type>);
}

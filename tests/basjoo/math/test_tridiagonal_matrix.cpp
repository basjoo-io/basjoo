/**
 * @file test_tridiagonal_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of the plain and cyclic tridiagonal solvers against a dense LU.
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/tridiagonal_matrix.hpp"

#include <concepts>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <random>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/lu_dcmp.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

using basjoo::math::CyclicTridiagonalMatrix;
using basjoo::math::Matrix;
using basjoo::math::TridiagonalMatrix;
using basjoo::math::Vec2;
using basjoo::math::Vector;

using dense_matrix_type = Matrix<double>;
using dense_vector_type = Vector<double>;

// The number of components of the dynamic Vector right-hand sides.
constexpr std::size_t kVectorSize{3};

template <typename M>
struct Case final {
    using matrix_type = M;
};

template <typename M>
constexpr bool kCyclic{false};

template <typename T, std::size_t N, typename A>
constexpr bool kCyclic<CyclicTridiagonalMatrix<T, N, A>>{true};

// The rows N of M, std::dynamic_extent when sized at run time.
template <typename M>
constexpr std::size_t kNumRows{0};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumRows<TridiagonalMatrix<T, N, A>>{N};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumRows<CyclicTridiagonalMatrix<T, N, A>>{N};

// An allocator on resource when A is polymorphic, a default one otherwise.
template <typename A>
auto makeAllocator(std::pmr::memory_resource& resource) -> A {
    if constexpr (std::constructible_from<A, std::pmr::memory_resource*>) {
        return A{&resource};
    } else {
        return A{};
    }
}

template <typename T>
auto makeEntry(std::mt19937& rng, bool diagonal, std::size_t row) -> T {
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    // Each row has at most two entries off the diagonal (n == 2 cyclic adds a corner onto a
    // neighbor, doubling it), in [-1, 1]: a diagonal of magnitude 8 or more dominates.
    if (diagonal) {
        const double sign{row % 2 == 0 ? 1.0 : -1.0};
        return static_cast<T>(sign * (8.0 + dist(rng) + 1.0));
    }
    return static_cast<T>(dist(rng));
}

template <typename V>
constexpr auto numComponents() -> std::size_t {
    if constexpr (basjoo::math::ScalarArithmetic<V>) {
        return 1;
    } else if constexpr (V::static_extent(0) != std::dynamic_extent) {
        return V::static_extent(0);
    } else {
        return kVectorSize;
    }
}

template <typename V>
auto componentOf(const V& v, std::size_t c) -> double {
    if constexpr (basjoo::math::ScalarArithmetic<V>) {
        return static_cast<double>(v);
    } else {
        return static_cast<double>(v[c]);
    }
}

template <typename V>
auto makeRhs(std::mt19937& rng) -> V {
    std::uniform_real_distribution<double> dist(-5.0, 5.0);
    if constexpr (basjoo::math::ScalarArithmetic<V>) {
        return static_cast<V>(dist(rng));
    } else {
        using scalar_type = V::value_type;
        V v(numComponents<V>());
        for (std::size_t c{0}; c < numComponents<V>(); ++c) {
            v[c] = static_cast<scalar_type>(dist(rng));
        }
        return v;
    }
}

// Solves twice with M for right-hand sides of type V and checks each component against the dense
// LU.
template <typename M, typename V>
auto checkSolve(
    const M& matrix, const basjoo::math::LuDcmp<dense_matrix_type>& dense_lu, std::size_t n,
    std::mt19937& rng, double tol
) -> void {
    using rhs_allocator_type =
        typename std::allocator_traits<typename M::allocator_type>::template rebind_alloc<V>;
    for (int repeat{0}; repeat < 2; ++repeat) {
        CAPTURE(repeat);
        auto b{basjoo::common::createArray<V, kNumRows<M>>(
            n, {}, rhs_allocator_type{matrix.get_allocator()}
        )};
        for (V& v : b) {
            v = makeRhs<V>(rng);
        }
        const typename M::template rhs_type<V> x{matrix.template solve<V>(b)};

        for (std::size_t c{0}; c < numComponents<V>(); ++c) {
            dense_vector_type rhs(n);
            for (std::size_t i{0}; i < n; ++i) {
                rhs[i] = componentOf(b[i], c);
            }
            const dense_vector_type expected{dense_lu.solve(rhs)};
            for (std::size_t i{0}; i < n; ++i) {
                CHECK_EQ(componentOf(x[i], c), doctest::Approx(expected[i]).epsilon(tol));
            }
        }
    }
}

template <typename M>
auto checkSize(std::size_t n, std::pmr::memory_resource& resource) -> void {
    using value_type = M::value_type;
    using allocator_type = M::allocator_type;
    const double tol{std::same_as<value_type, float> ? 1E-4 : 1E-12};
    // The off-diagonals of a cyclic matrix wrap around: lower[i] is the element (i + 1 mod n, i),
    // upper[i] the element (i, i + 1 mod n).
    const std::size_t m{kCyclic<M> ? n : n - 1};
    constexpr std::size_t kN{kNumRows<M>};
    constexpr std::size_t kM{kCyclic<M> || kN == std::dynamic_extent ? kN : kN - 1};

    const auto alloc{makeAllocator<allocator_type>(resource)};
    auto diag{basjoo::common::createArray<value_type, kN>(n, {}, alloc)};
    auto lower{basjoo::common::createArray<value_type, kM>(m, {}, alloc)};
    auto upper{basjoo::common::createArray<value_type, kM>(m, {}, alloc)};

    std::mt19937 rng(static_cast<std::mt19937::result_type>(20261210 + n));
    for (std::size_t i{0}; i < n; ++i) {
        diag[i] = makeEntry<value_type>(rng, /*diagonal=*/true, i);
    }
    for (std::size_t i{0}; i < m; ++i) {
        lower[i] = makeEntry<value_type>(rng, /*diagonal=*/false, (i + 1) % n);
        upper[i] = makeEntry<value_type>(rng, /*diagonal=*/false, i);
    }

    dense_matrix_type dense(n, n, 0.0);
    for (std::size_t i{0}; i < n; ++i) {
        dense[i, i] += static_cast<double>(diag[i]);
    }
    for (std::size_t i{0}; i < m; ++i) {
        dense[(i + 1) % n, i] += static_cast<double>(lower[i]);
        dense[i, (i + 1) % n] += static_cast<double>(upper[i]);
    }
    const basjoo::math::LuDcmp<dense_matrix_type> dense_lu(dense);

    const M matrix{std::move(lower), std::move(diag), std::move(upper)};

    checkSolve<M, value_type>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vec2<value_type>>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vector<value_type>>(matrix, dense_lu, n, rng, tol);
}

} // namespace

// clang-format off
TEST_CASE_TEMPLATE("TridiagonalMatrix solves like a dense LU", C,
    Case<TridiagonalMatrix<double>>, Case<CyclicTridiagonalMatrix<double>>,
    Case<TridiagonalMatrix<float>>, Case<CyclicTridiagonalMatrix<float>>,
    Case<TridiagonalMatrix<double, 1>>, Case<TridiagonalMatrix<double, 3>>,
    Case<TridiagonalMatrix<double, 10>>, Case<CyclicTridiagonalMatrix<double, 2>>,
    Case<CyclicTridiagonalMatrix<double, 3>>, Case<CyclicTridiagonalMatrix<double, 10>>,
    Case<TridiagonalMatrix<float, 1>>, Case<TridiagonalMatrix<float, 3>>,
    Case<TridiagonalMatrix<float, 10>>, Case<CyclicTridiagonalMatrix<float, 2>>,
    Case<CyclicTridiagonalMatrix<float, 3>>, Case<CyclicTridiagonalMatrix<float, 10>>,
    Case<basjoo::math::pmr::TridiagonalMatrix<double>>,
    Case<basjoo::math::pmr::CyclicTridiagonalMatrix<double>>,
    Case<basjoo::math::pmr::TridiagonalMatrix<float>>,
    Case<basjoo::math::pmr::CyclicTridiagonalMatrix<float>>) {
    // clang-format on
    using M = C::matrix_type;
    std::pmr::monotonic_buffer_resource resource;
    if constexpr (kNumRows<M> == std::dynamic_extent) {
        for (const std::size_t n : {1UZ, 2UZ, 3UZ, 10UZ}) {
            if (kCyclic<M> && n < 2) {
                continue;
            }
            CAPTURE(n);
            checkSize<M>(n, resource);
        }
    } else {
        checkSize<M>(kNumRows<M>, resource);
    }
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE_TEMPLATE("TridiagonalMatrix rejects mismatched sizes", T, double, float) {
    using matrix_type = TridiagonalMatrix<T>;
    using vector_type = std::vector<T>;
    const vector_type ones1(1, T{1});
    const vector_type ones3(3, T{1});
    CHECK_THROWS_AS(
        matrix_type(vector_type{}, vector_type{}, vector_type{}), std::invalid_argument
    );
    CHECK_THROWS_AS(matrix_type(vector_type(2), ones3, vector_type(1)), std::invalid_argument);
    CHECK_THROWS_AS(matrix_type(vector_type(1), ones3, vector_type(2)), std::invalid_argument);
    CHECK_NOTHROW(matrix_type(vector_type{}, ones1, vector_type{}));

    const matrix_type matrix(vector_type(2), ones3, vector_type(2));
    CHECK_THROWS_AS(matrix.solve(vector_type(4)), std::invalid_argument);
}

TEST_CASE_TEMPLATE("CyclicTridiagonalMatrix rejects mismatched sizes", T, double, float) {
    using matrix_type = CyclicTridiagonalMatrix<T>;
    using vector_type = std::vector<T>;
    const vector_type ones2(2, T{1});
    const vector_type ones3(3, T{1});
    CHECK_THROWS_AS(
        matrix_type(vector_type(1), vector_type(1, T{1}), vector_type(1)), std::invalid_argument
    );
    CHECK_THROWS_AS(matrix_type(vector_type(2), ones3, vector_type(3)), std::invalid_argument);
    CHECK_THROWS_AS(matrix_type(vector_type(3), ones3, vector_type(2)), std::invalid_argument);
    CHECK_NOTHROW(matrix_type(vector_type(2), ones2, vector_type(2)));

    const matrix_type matrix(vector_type(3), ones3, vector_type(3));
    CHECK_THROWS_AS(matrix.solve(vector_type(4)), std::invalid_argument);
}
#endif

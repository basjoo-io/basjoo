/**
 * @file test_tridiagonal_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of the scalar and block, plain and cyclic tridiagonal solvers against a dense LU.
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/tridiagonal_matrix.hpp"

#include <array>
#include <concepts>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <random>
#include <span>
#include <stdexcept>
#include <vector>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/lu_dcmp.hpp"
#include "basjoo/math/dense/mat22.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

using basjoo::math::CyclicTridiagonalMatrix;
using basjoo::math::Mat22d;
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

// The block rows N of M, std::dynamic_extent when sized at run time.
template <typename M>
constexpr std::size_t kNumBlocks{0};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumBlocks<TridiagonalMatrix<T, N, A>>{N};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumBlocks<CyclicTridiagonalMatrix<T, N, A>>{N};

// An allocator on resource when A is polymorphic, a default one otherwise.
template <typename A>
auto makeAllocator(std::pmr::memory_resource& resource) -> A {
    if constexpr (std::constructible_from<A, std::pmr::memory_resource*>) {
        return A{&resource};
    } else {
        return A{};
    }
}

template <typename E>
auto entryOf(const E& e, std::size_t r, std::size_t c) -> double {
    if constexpr (basjoo::math::ScalarArithmetic<E>) {
        return static_cast<double>(e);
    } else {
        return e[r, c];
    }
}

template <typename E>
auto makeElement(std::mt19937& rng, bool diagonal, std::size_t row) -> E {
    using scalar_type = TridiagonalMatrix<E>::scalar_type;
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    // Each row of blocks has at most two blocks off the diagonal (n == 2 cyclic adds a corner onto
    // a neighbor, doubling it), entries in [-1, 1]: a diagonal of magnitude 8 or more dominates.
    const double sign{row % 2 == 0 ? 1.0 : -1.0};
    const auto diag_entry = [&]() -> scalar_type {
        return static_cast<scalar_type>(sign * (8.0 + dist(rng) + 1.0));
    };
    const auto entry = [&]() -> scalar_type { return static_cast<scalar_type>(dist(rng)); };
    if constexpr (basjoo::math::ScalarArithmetic<E>) {
        return diagonal ? diag_entry() : entry();
    } else {
        if (diagonal) {
            const scalar_type m00{diag_entry()};
            const scalar_type m01{entry()};
            const scalar_type m10{entry()};
            const scalar_type m11{diag_entry()};
            return E{m00, m01, m10, m11};
        }
        const scalar_type m00{entry()};
        const scalar_type m01{entry()};
        const scalar_type m10{entry()};
        const scalar_type m11{entry()};
        return E{m00, m01, m10, m11};
    }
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

// Solves with M for the right-hand side type V and checks each component against the dense LU.
template <typename M, typename V>
auto checkSolve(
    const M& matrix, const basjoo::math::LuDcmp<dense_matrix_type>& dense_lu, std::size_t n,
    std::mt19937& rng, double tol
) -> void {
    constexpr std::size_t kK{M::kBlockSize};
    std::vector<V> b(kK * n);
    for (V& v : b) {
        v = makeRhs<V>(rng);
    }
    std::vector<V> x{b};
    matrix.solve(std::span<V, M::kExtent>{x.data(), x.size()});

    for (std::size_t c{0}; c < numComponents<V>(); ++c) {
        dense_vector_type rhs(kK * n);
        for (std::size_t i{0}; i < kK * n; ++i) {
            rhs[i] = componentOf(b[i], c);
        }
        const dense_vector_type expected{dense_lu.solve(rhs)};
        for (std::size_t i{0}; i < kK * n; ++i) {
            CHECK_EQ(componentOf(x[i], c), doctest::Approx(expected[i]).epsilon(tol));
        }
    }
}

template <typename M>
auto checkSize(std::size_t n, std::pmr::memory_resource& resource) -> void {
    using element_type = M::value_type;
    using scalar_type = M::scalar_type;
    using allocator_type = M::allocator_type;
    constexpr std::size_t kK{M::kBlockSize};
    const double tol{std::same_as<scalar_type, float> ? 1E-4 : 1E-12};
    // The off-diagonals of a cyclic matrix wrap around: lower[i] is the block (i + 1 mod n, i),
    // upper[i] the block (i, i + 1 mod n).
    const std::size_t m{kCyclic<M> ? n : n - 1};
    constexpr std::size_t kN{kNumBlocks<M>};
    constexpr std::size_t kM{kCyclic<M> || kN == std::dynamic_extent ? kN : kN - 1};

    const auto alloc{makeAllocator<allocator_type>(resource)};
    auto diag{basjoo::common::createArray<element_type, kN>(n, {}, alloc)};
    auto lower{basjoo::common::createArray<element_type, kM>(m, {}, alloc)};
    auto upper{basjoo::common::createArray<element_type, kM>(m, {}, alloc)};

    std::mt19937 rng(static_cast<std::mt19937::result_type>(20261210 + n));
    for (std::size_t i{0}; i < n; ++i) {
        diag[i] = makeElement<element_type>(rng, /*diagonal=*/true, i);
    }
    for (std::size_t i{0}; i < m; ++i) {
        lower[i] = makeElement<element_type>(rng, /*diagonal=*/false, (i + 1) % n);
        upper[i] = makeElement<element_type>(rng, /*diagonal=*/false, i);
    }

    dense_matrix_type dense(kK * n, kK * n, 0.0);
    const auto add_block = [&](std::size_t bi, std::size_t bj, const element_type& e) -> void {
        for (std::size_t r{0}; r < kK; ++r) {
            for (std::size_t c{0}; c < kK; ++c) {
                dense[kK * bi + r, kK * bj + c] += entryOf(e, r, c);
            }
        }
    };
    for (std::size_t i{0}; i < n; ++i) {
        add_block(i, i, diag[i]);
    }
    for (std::size_t i{0}; i < m; ++i) {
        add_block((i + 1) % n, i, lower[i]);
        add_block(i, (i + 1) % n, upper[i]);
    }
    const basjoo::math::LuDcmp<dense_matrix_type> dense_lu(dense);

    const M matrix{std::move(lower), std::move(diag), std::move(upper)};

    checkSolve<M, scalar_type>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vec2<scalar_type>>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vector<scalar_type>>(matrix, dense_lu, n, rng, tol);
}

} // namespace

// clang-format off
TEST_CASE_TEMPLATE("TridiagonalMatrix solves like a dense LU", C,
    Case<TridiagonalMatrix<double>>, Case<CyclicTridiagonalMatrix<double>>,
    Case<TridiagonalMatrix<float>>, Case<CyclicTridiagonalMatrix<float>>,
    Case<TridiagonalMatrix<Mat22d>>, Case<CyclicTridiagonalMatrix<Mat22d>>,
    Case<TridiagonalMatrix<double, 1>>, Case<TridiagonalMatrix<double, 3>>,
    Case<TridiagonalMatrix<double, 10>>, Case<CyclicTridiagonalMatrix<double, 2>>,
    Case<CyclicTridiagonalMatrix<double, 3>>, Case<CyclicTridiagonalMatrix<double, 10>>,
    Case<TridiagonalMatrix<float, 1>>, Case<TridiagonalMatrix<float, 3>>,
    Case<TridiagonalMatrix<float, 10>>, Case<CyclicTridiagonalMatrix<float, 2>>,
    Case<CyclicTridiagonalMatrix<float, 3>>, Case<CyclicTridiagonalMatrix<float, 10>>,
    Case<TridiagonalMatrix<Mat22d, 1>>, Case<TridiagonalMatrix<Mat22d, 3>>,
    Case<TridiagonalMatrix<Mat22d, 10>>, Case<CyclicTridiagonalMatrix<Mat22d, 2>>,
    Case<CyclicTridiagonalMatrix<Mat22d, 3>>, Case<CyclicTridiagonalMatrix<Mat22d, 10>>,
    Case<basjoo::math::pmr::TridiagonalMatrix<double>>,
    Case<basjoo::math::pmr::CyclicTridiagonalMatrix<double>>,
    Case<basjoo::math::pmr::TridiagonalMatrix<float>>,
    Case<basjoo::math::pmr::CyclicTridiagonalMatrix<float>>,
    Case<basjoo::math::pmr::TridiagonalMatrix<Mat22d>>,
    Case<basjoo::math::pmr::CyclicTridiagonalMatrix<Mat22d>>) {
    // clang-format on
    using M = C::matrix_type;
    std::pmr::monotonic_buffer_resource resource;
    if constexpr (M::kExtent == std::dynamic_extent) {
        for (const std::size_t n : {1UZ, 2UZ, 3UZ, 10UZ}) {
            if (kCyclic<M> && n < 2) {
                continue;
            }
            CAPTURE(n);
            checkSize<M>(n, resource);
        }
    } else {
        checkSize<M>(M::kExtent / M::kBlockSize, resource);
    }
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE_TEMPLATE("TridiagonalMatrix rejects mismatched sizes", T, double, float, Mat22d) {
    using matrix_type = TridiagonalMatrix<T>;
    using scalar_type = typename matrix_type::scalar_type;
    using vector_type = std::vector<T>;
    CHECK_THROWS_AS(
        matrix_type(vector_type{}, vector_type{}, vector_type{}), std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(2), vector_type(2), vector_type(1)), std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(1), vector_type(2), vector_type(2)), std::invalid_argument
    );
    CHECK_NOTHROW(matrix_type(vector_type{}, vector_type(1), vector_type{}));

    const matrix_type matrix(vector_type(2), vector_type(3), vector_type(2));
    std::vector<scalar_type> b(matrix_type::kBlockSize * 3 + 1);
    CHECK_THROWS_AS(matrix.solve(std::span<scalar_type>{b}), std::invalid_argument);
}

TEST_CASE_TEMPLATE("CyclicTridiagonalMatrix rejects mismatched sizes", T, double, float, Mat22d) {
    using matrix_type = CyclicTridiagonalMatrix<T>;
    using scalar_type = typename matrix_type::scalar_type;
    using vector_type = std::vector<T>;
    CHECK_THROWS_AS(
        matrix_type(vector_type(1), vector_type(1), vector_type(1)), std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(2), vector_type(3), vector_type(3)), std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(3), vector_type(3), vector_type(2)), std::invalid_argument
    );
    CHECK_NOTHROW(matrix_type(vector_type(2), vector_type(2), vector_type(2)));

    const matrix_type matrix(vector_type(3), vector_type(3), vector_type(3));
    std::vector<scalar_type> b(matrix_type::kBlockSize * 3 + 1);
    CHECK_THROWS_AS(matrix.solve(std::span<scalar_type>{b}), std::invalid_argument);
}
#endif

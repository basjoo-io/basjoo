/**
 * @file test_pentadiagonal_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of the plain and cyclic pentadiagonal solvers against a dense LU.
 * @version 0.1
 * @date 2026-12-11
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/pentadiagonal_matrix.hpp"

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

using basjoo::math::CyclicPentadiagonalMatrix;
using basjoo::math::Matrix;
using basjoo::math::PentadiagonalMatrix;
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
constexpr bool kCyclic<CyclicPentadiagonalMatrix<T, N, A>>{true};

// The rows N of M, std::dynamic_extent when sized at run time.
template <typename M>
constexpr std::size_t kNumRows{0};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumRows<PentadiagonalMatrix<T, N, A>>{N};

template <typename T, std::size_t N, typename A>
constexpr std::size_t kNumRows<CyclicPentadiagonalMatrix<T, N, A>>{N};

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
    // Each row has at most four entries off the diagonal (n == 4 cyclic adds the two second
    // off-diagonals onto one place), in [-1, 1]: a diagonal of magnitude 8 or more dominates.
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
    // The off-diagonals of a cyclic matrix wrap around and hold n elements, those of a plain one
    // n - 1 and n - 2.
    const std::size_t m1{kCyclic<M> ? n : n - 1};
    const std::size_t m2{kCyclic<M> ? n : n - 2};
    constexpr std::size_t kN{kNumRows<M>};
    constexpr std::size_t kM1{kCyclic<M> || kN == std::dynamic_extent ? kN : kN - 1};
    constexpr std::size_t kM2{kCyclic<M> || kN == std::dynamic_extent ? kN : kN - 2};

    const auto alloc{makeAllocator<allocator_type>(resource)};
    auto lower2{basjoo::common::createArray<value_type, kM2>(m2, {}, alloc)};
    auto lower1{basjoo::common::createArray<value_type, kM1>(m1, {}, alloc)};
    auto diag{basjoo::common::createArray<value_type, kN>(n, {}, alloc)};
    auto upper1{basjoo::common::createArray<value_type, kM1>(m1, {}, alloc)};
    auto upper2{basjoo::common::createArray<value_type, kM2>(m2, {}, alloc)};

    std::mt19937 rng(static_cast<std::mt19937::result_type>(20261211 + n));
    for (std::size_t i{0}; i < n; ++i) {
        diag[i] = makeEntry<value_type>(rng, /*diagonal=*/true, i);
    }
    for (std::size_t i{0}; i < m1; ++i) {
        lower1[i] = makeEntry<value_type>(rng, /*diagonal=*/false, (i + 1) % n);
        upper1[i] = makeEntry<value_type>(rng, /*diagonal=*/false, i);
    }
    for (std::size_t i{0}; i < m2; ++i) {
        lower2[i] = makeEntry<value_type>(rng, /*diagonal=*/false, (i + 2) % n);
        upper2[i] = makeEntry<value_type>(rng, /*diagonal=*/false, i);
    }

    dense_matrix_type dense(n, n, 0.0);
    for (std::size_t i{0}; i < n; ++i) {
        dense[i, i] += static_cast<double>(diag[i]);
    }
    for (std::size_t i{0}; i < m1; ++i) {
        dense[(i + 1) % n, i] += static_cast<double>(lower1[i]);
        dense[i, (i + 1) % n] += static_cast<double>(upper1[i]);
    }
    for (std::size_t i{0}; i < m2; ++i) {
        dense[(i + 2) % n, i] += static_cast<double>(lower2[i]);
        dense[i, (i + 2) % n] += static_cast<double>(upper2[i]);
    }
    const basjoo::math::LuDcmp<dense_matrix_type> dense_lu(dense);

    const M matrix{
        std::move(lower2), std::move(lower1), std::move(diag), std::move(upper1), std::move(upper2)
    };

    checkSolve<M, value_type>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vec2<value_type>>(matrix, dense_lu, n, rng, tol);
    checkSolve<M, Vector<value_type>>(matrix, dense_lu, n, rng, tol);
}

} // namespace

// clang-format off
TEST_CASE_TEMPLATE("PentadiagonalMatrix solves like a dense LU", C,
    Case<PentadiagonalMatrix<double>>, Case<CyclicPentadiagonalMatrix<double>>,
    Case<PentadiagonalMatrix<float>>, Case<CyclicPentadiagonalMatrix<float>>,
    Case<PentadiagonalMatrix<double, 2>>, Case<PentadiagonalMatrix<double, 3>>,
    Case<PentadiagonalMatrix<double, 10>>, Case<CyclicPentadiagonalMatrix<double, 4>>,
    Case<CyclicPentadiagonalMatrix<double, 5>>, Case<CyclicPentadiagonalMatrix<double, 10>>,
    Case<PentadiagonalMatrix<float, 2>>, Case<PentadiagonalMatrix<float, 3>>,
    Case<PentadiagonalMatrix<float, 10>>, Case<CyclicPentadiagonalMatrix<float, 4>>,
    Case<CyclicPentadiagonalMatrix<float, 5>>, Case<CyclicPentadiagonalMatrix<float, 10>>,
    Case<basjoo::math::pmr::PentadiagonalMatrix<double>>,
    Case<basjoo::math::pmr::CyclicPentadiagonalMatrix<double>>,
    Case<basjoo::math::pmr::PentadiagonalMatrix<float>>,
    Case<basjoo::math::pmr::CyclicPentadiagonalMatrix<float>>) {
    // clang-format on
    using M = C::matrix_type;
    std::pmr::monotonic_buffer_resource resource;
    if constexpr (kNumRows<M> == std::dynamic_extent) {
        // With 500 rows the border of the cyclic factors decays below the smallest normal number.
        for (const std::size_t n : {2UZ, 3UZ, 4UZ, 5UZ, 6UZ, 10UZ, 500UZ}) {
            if (kCyclic<M> && n < 4) {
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
TEST_CASE_TEMPLATE("PentadiagonalMatrix rejects mismatched sizes", T, double, float) {
    using matrix_type = PentadiagonalMatrix<T>;
    using vector_type = std::vector<T>;
    const vector_type ones2(2, T{1});
    const vector_type ones3(3, T{1});
    CHECK_THROWS_AS(
        matrix_type(vector_type{}, vector_type{}, vector_type(1), vector_type{}, vector_type{}),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(1), vector_type(1), ones3, vector_type(2), vector_type(1)),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(1), vector_type(2), ones3, vector_type(2), vector_type(2)),
        std::invalid_argument
    );
    CHECK_NOTHROW(matrix_type(vector_type{}, vector_type(1), ones2, vector_type(1), vector_type{}));

    const matrix_type matrix(vector_type(1), vector_type(2), ones3, vector_type(2), vector_type(1));
    CHECK_THROWS_AS(matrix.solve(vector_type(4)), std::invalid_argument);
}

TEST_CASE_TEMPLATE("CyclicPentadiagonalMatrix rejects mismatched sizes", T, double, float) {
    using matrix_type = CyclicPentadiagonalMatrix<T>;
    using vector_type = std::vector<T>;
    const vector_type ones3(3, T{1});
    const vector_type ones4(4, T{1});
    CHECK_THROWS_AS(
        matrix_type(vector_type(3), vector_type(3), ones3, vector_type(3), vector_type(3)),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(3), vector_type(4), ones4, vector_type(4), vector_type(4)),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        matrix_type(vector_type(4), vector_type(4), ones4, vector_type(4), vector_type(5)),
        std::invalid_argument
    );
    CHECK_NOTHROW(
        matrix_type(vector_type(4), vector_type(4), ones4, vector_type(4), vector_type(4))
    );

    const matrix_type matrix(vector_type(4), vector_type(4), ones4, vector_type(4), vector_type(4));
    CHECK_THROWS_AS(matrix.solve(vector_type(5)), std::invalid_argument);
}
#endif

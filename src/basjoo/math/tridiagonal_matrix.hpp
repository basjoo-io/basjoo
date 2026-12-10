/**
 * @file tridiagonal_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Scalar or block tridiagonal matrices, plain or cyclic, solved in place by LU.
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <array>
#include <concepts>
#include <cstddef>
#include <format>
#include <memory>
#include <memory_resource>
#include <span>
#include <stdexcept>
#include <utility>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"

namespace basjoo::math {

namespace detail {

// A square matrix of static order with a product and an inverse: a block of a block tridiagonal
// matrix.
template <typename T>
concept TridiagonalBlock = MatArithmetic<T> && (T::static_extent(0) != std::dynamic_extent) &&
                           (T::static_extent(0) == T::static_extent(1)) && requires(const T& a) {
                               { a.dot(a) } -> std::same_as<T>;
                               { a.inversed() } -> std::same_as<T>;
                           };

// An element of a tridiagonal matrix: a scalar, or a block of a block tridiagonal matrix.
template <typename T>
concept TridiagonalElement =
    GeneralArithmetic<T> && !VecArithmetic<T> && (ScalarArithmetic<T> || TridiagonalBlock<T>);

// A scalar element is a block of order 1.
template <typename T>
struct TridiagonalBlockTrait final {
    using scalar_type = T;
    static constexpr std::size_t kOrder{1};
};

template <TridiagonalBlock T>
struct TridiagonalBlockTrait<T> final {
    using scalar_type = T::value_type;
    static constexpr std::size_t kOrder{T::static_extent(0)};
};

// A component of the right-hand side of a tridiagonal system whose scalars are S.
template <typename V, typename S>
concept TridiagonalRhs = requires(const V& v, const S& s) {
    { s * v } -> std::same_as<V>;
    { v + v } -> std::same_as<V>;
    { v - v } -> std::same_as<V>;
    { v / s } -> std::same_as<V>;
};

// The pivot kept for a diagonal block of U: the block itself, or its inverse.
template <TridiagonalElement T>
[[using gnu: always_inline]]
inline auto pivotOf(const T& u) noexcept(!BASJOO_CHECK_PARAMS) -> T {
    if constexpr (ScalarArithmetic<T>) {
        return u;
    } else {
        return u.inversed();
    }
}

template <TridiagonalElement T>
[[using gnu: always_inline]]
inline auto product(const T& a, const T& c) noexcept -> T {
    if constexpr (ScalarArithmetic<T>) {
        return a * c;
    } else {
        return a.dot(c);
    }
}

// d - a c as one expression, so that a compiler contracting only within an expression fuses it as
// it would d - a * c written out.
template <TridiagonalElement T>
[[using gnu: always_inline]]
inline auto differenceOfProduct(const T& d, const T& a, const T& c) noexcept -> T {
    if constexpr (ScalarArithmetic<T>) {
        return d - a * c;
    } else {
        return d - a.dot(c);
    }
}

// a times the inverse of the block of U whose pivot is u.
template <TridiagonalElement T>
[[using gnu: always_inline]]
inline auto rightDivided(const T& a, const T& u) noexcept -> T {
    if constexpr (ScalarArithmetic<T>) {
        return a / u;
    } else {
        return a.dot(u);
    }
}

// Block i of b minus m times block j of b, with i != j.
template <TridiagonalElement T, typename V, std::size_t E>
[[using gnu: always_inline]]
inline auto subtractProduct(std::span<V, E> b, std::size_t i, const T& m, std::size_t j) noexcept
    -> void {
    if constexpr (ScalarArithmetic<T>) {
        b[i] = b[i] - m * b[j];
    } else {
        constexpr std::size_t kOrder{TridiagonalBlockTrait<T>::kOrder};
        for (std::size_t k{0}; k < kOrder; ++k) {
            for (std::size_t c{0}; c < kOrder; ++c) {
                b[kOrder * i + k] = b[kOrder * i + k] - m[k, c] * b[kOrder * j + c];
            }
        }
    }
}

// Block i of b times the inverse of the block of U whose pivot is u.
template <TridiagonalElement T, typename V, std::size_t E>
[[using gnu: always_inline]]
inline auto leftDivide(std::span<V, E> b, std::size_t i, const T& u) noexcept -> void {
    if constexpr (ScalarArithmetic<T>) {
        b[i] = b[i] / u;
    } else {
        constexpr std::size_t kOrder{TridiagonalBlockTrait<T>::kOrder};
        std::array<V, kOrder> y{};
        for (std::size_t k{0}; k < kOrder; ++k) {
            y[k] = u[k, 0] * b[kOrder * i];
            for (std::size_t c{1}; c < kOrder; ++c) {
                y[k] = y[k] + u[k, c] * b[kOrder * i + c];
            }
        }
        for (std::size_t k{0}; k < kOrder; ++k) {
            b[kOrder * i + k] = std::move(y[k]);
        }
    }
}

} // namespace detail

// A tridiagonal matrix of n block rows, whose elements T are scalars or square blocks. The blocks
// live inline when N is fixed, and in buffers on Alloc when N is std::dynamic_extent (the largest
// std::size_t, so that it meets N >= 1).
template <
    detail::TridiagonalElement T, std::size_t N = std::dynamic_extent,
    Allocatory Alloc = std::allocator<T>>
    requires(N >= 1)
class TridiagonalMatrix final {
  public:
    using value_type = T;
    using scalar_type = detail::TridiagonalBlockTrait<value_type>::scalar_type;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    static constexpr size_type kBlockSize{detail::TridiagonalBlockTrait<value_type>::kOrder};
    static constexpr std::size_t kExtent{
        N == std::dynamic_extent ? std::dynamic_extent : kBlockSize * N
    };
    // The blocks of each off-diagonal: n - 1.
    static constexpr std::size_t kNumOffDiagonalBlocks{
        N == std::dynamic_extent ? std::dynamic_extent : N - 1
    };

    // lower[i] is the block (i + 1, i), upper[i] the block (i, i + 1).
    [[using gnu: always_inline]]
    explicit TridiagonalMatrix(
        ::basjoo::common::Array<value_type, kNumOffDiagonalBlocks, allocator_type> lower,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, kNumOffDiagonalBlocks, allocator_type> upper
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        : m_lower(std::move(lower)), m_diag(std::move(diag)), m_upper(std::move(upper)) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
    }

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_diag.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // Solves the system in place: b holds the right-hand side on entry and the solution on exit,
    // block by block, the k-th component of block i at b[kBlockSize * i + k]. The LU factors are
    // not pivoted.
    template <detail::TridiagonalRhs<scalar_type> V>
    [[using gnu: flatten, hot]]
    auto solve(std::span<V, kExtent> b) const noexcept(!BASJOO_CHECK_PARAMS) -> void {
        const size_type n{m_diag.size()};
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (kExtent == std::dynamic_extent) {
            if (b.size() != kBlockSize * n) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix::solve() "
                        "requires b.size() == {0:d} * n: b.size() == {1:d} while n == {2:d}.",
                        kBlockSize, b.size(), n
                    )
                );
            }
        }
#endif
        // u0 holds the diagonal blocks of U, or their inverses on the block path. Both buffers hold
        // n blocks, never n - 1, which GCC cannot prove positive.
        auto u0{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};
        auto l1{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};
        u0[0] = detail::pivotOf(m_diag[0]);
        for (size_type i{1}; i < n; ++i) {
            l1[i - 1] = detail::rightDivided(m_lower[i - 1], u0[i - 1]);
            u0[i] =
                detail::pivotOf(detail::differenceOfProduct(m_diag[i], l1[i - 1], m_upper[i - 1]));
        }

        for (size_type i{1}; i < n; ++i) {
            detail::subtractProduct(b, i, l1[i - 1], i - 1);
        }

        detail::leftDivide(b, n - 1, u0[n - 1]);
        for (size_type i{n - 1}; i-- > 0;) {
            detail::subtractProduct(b, i, m_upper[i], i + 1);
            detail::leftDivide(b, i, u0[i]);
        }
    }

  private:
#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            if (m_diag.empty()) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix requires at "
                        "least 1 row: diag.size() == {0:d}.",
                        m_diag.size()
                    )
                );
            }
            if (m_lower.size() != m_diag.size() - 1 || m_upper.size() != m_diag.size() - 1)
                [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix requires "
                        "lower.size() == upper.size() == diag.size() - 1: lower.size() == {0:d}, "
                        "upper.size() == {1:d} while diag.size() == {2:d}.",
                        m_lower.size(), m_upper.size(), m_diag.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, kNumOffDiagonalBlocks, allocator_type> m_lower;
    ::basjoo::common::Array<value_type, N, allocator_type> m_diag;
    ::basjoo::common::Array<value_type, kNumOffDiagonalBlocks, allocator_type> m_upper;
};

// A cyclic tridiagonal matrix of n >= 2 block rows: a tridiagonal matrix whose off-diagonals wrap
// around to the corner blocks (0, n - 1) and (n - 1, 0). The blocks live inline when N is fixed,
// and in buffers on Alloc when N is std::dynamic_extent (the largest std::size_t, so that it meets
// N >= 2).
template <
    detail::TridiagonalElement T, std::size_t N = std::dynamic_extent,
    Allocatory Alloc = std::allocator<T>>
    requires(N >= 2)
class CyclicTridiagonalMatrix final {
  public:
    using value_type = T;
    using scalar_type = detail::TridiagonalBlockTrait<value_type>::scalar_type;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    static constexpr size_type kBlockSize{detail::TridiagonalBlockTrait<value_type>::kOrder};
    static constexpr std::size_t kExtent{
        N == std::dynamic_extent ? std::dynamic_extent : kBlockSize * N
    };

    // The off-diagonals wrap around and hold n blocks, as the diagonal does: lower[i] is the block
    // (i + 1 mod n, i), upper[i] the block (i, i + 1 mod n), so lower[n - 1] is the corner
    // (0, n - 1) and upper[n - 1] the corner (n - 1, 0). With n == 2 the two blocks that land on
    // one place add.
    [[using gnu: always_inline]]
    explicit CyclicTridiagonalMatrix(
        ::basjoo::common::Array<value_type, N, allocator_type> lower,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, N, allocator_type> upper
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        : m_lower(std::move(lower)), m_diag(std::move(diag)), m_upper(std::move(upper)) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
    }

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_diag.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // Solves the system in place: b holds the right-hand side on entry and the solution on exit,
    // block by block, the k-th component of block i at b[kBlockSize * i + k]. The LU factors are
    // not pivoted.
    template <detail::TridiagonalRhs<scalar_type> V>
    [[using gnu: flatten, hot]]
    auto solve(std::span<V, kExtent> b) const noexcept(!BASJOO_CHECK_PARAMS) -> void {
        const size_type n{m_diag.size()};
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (kExtent == std::dynamic_extent) {
            if (b.size() != kBlockSize * n) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! "
                        "basjoo::math::CyclicTridiagonalMatrix::solve() requires b.size() == "
                        "{0:d} * n: b.size() == {1:d} while n == {2:d}.",
                        kBlockSize, b.size(), n
                    )
                );
            }
        }
#endif
        // u0 holds the diagonal blocks of U, or their inverses on the block path; l_bottom is the
        // last row of L and u_top the last column of U, past the band.
        auto u0{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};
        auto l1{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};
        auto l_bottom{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};
        auto u_top{::basjoo::common::createArray<value_type, N>(n, {}, get_allocator())};

        u0[0] = detail::pivotOf(m_diag[0]);
        l1[0] = detail::rightDivided(m_lower[0], u0[0]);
        u_top[0] = m_lower[n - 1];
        l_bottom[0] = detail::rightDivided(m_upper[n - 1], u0[0]);
        for (size_type i{1}; i < n - 1; ++i) {
            u0[i] =
                detail::pivotOf(detail::differenceOfProduct(m_diag[i], l1[i - 1], m_upper[i - 1]));
            l1[i] = detail::rightDivided(m_lower[i], u0[i]);
            u_top[i] = detail::product(-l1[i - 1], u_top[i - 1]);
            l_bottom[i] =
                detail::rightDivided(detail::product(-l_bottom[i - 1], m_upper[i - 1]), u0[i]);
        }
        // The corners meet the off-diagonals in row and column n - 2.
        u_top[n - 2] += m_upper[n - 2];
        l_bottom[n - 2] += l1[n - 2];
        u0[n - 1] = m_diag[n - 1];
        for (size_type i{0}; i < n - 1; ++i) {
            u0[n - 1] = detail::differenceOfProduct(u0[n - 1], l_bottom[i], u_top[i]);
        }
        u0[n - 1] = detail::pivotOf(u0[n - 1]);

        for (size_type i{1}; i < n - 1; ++i) {
            detail::subtractProduct(b, i, l1[i - 1], i - 1);
        }
        for (size_type i{0}; i < n - 1; ++i) {
            detail::subtractProduct(b, n - 1, l_bottom[i], i);
        }

        detail::leftDivide(b, n - 1, u0[n - 1]);
        detail::subtractProduct(b, n - 2, u_top[n - 2], n - 1);
        detail::leftDivide(b, n - 2, u0[n - 2]);
        for (size_type i{n - 2}; i-- > 0;) {
            detail::subtractProduct(b, i, m_upper[i], i + 1);
            detail::subtractProduct(b, i, u_top[i], n - 1);
            detail::leftDivide(b, i, u0[i]);
        }
    }

  private:
#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            if (m_diag.size() < 2) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicTridiagonalMatrix "
                        "requires at least 2 rows: diag.size() == {0:d}.",
                        m_diag.size()
                    )
                );
            }
            if (m_lower.size() != m_diag.size() || m_upper.size() != m_diag.size()) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicTridiagonalMatrix "
                        "requires lower.size() == upper.size() == diag.size(): lower.size() == "
                        "{0:d}, upper.size() == {1:d} while diag.size() == {2:d}.",
                        m_lower.size(), m_upper.size(), m_diag.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, N, allocator_type> m_lower;
    ::basjoo::common::Array<value_type, N, allocator_type> m_diag;
    ::basjoo::common::Array<value_type, N, allocator_type> m_upper;
};

namespace pmr {

template <detail::TridiagonalElement T>
using TridiagonalMatrix =
    ::basjoo::math::TridiagonalMatrix<T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

template <detail::TridiagonalElement T>
using CyclicTridiagonalMatrix = ::basjoo::math::CyclicTridiagonalMatrix<
    T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

} // namespace pmr

} // namespace basjoo::math

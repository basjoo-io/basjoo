/**
 * @file tridiagonal_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Scalar or block tridiagonal matrices, optionally periodic, solved in place by LU.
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
#include <type_traits>
#include <utility>
#include <vector>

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

} // namespace detail

// A tridiagonal matrix of n block rows, whose elements T are scalars or square blocks; Periodic
// adds the corner blocks (0, n - 1) and (n - 1, 0). The blocks live inline when N is fixed, and in
// buffers on Alloc when N is std::dynamic_extent.
template <
    GeneralArithmetic T, bool Periodic = false, std::size_t N = std::dynamic_extent,
    Allocatory Alloc = std::allocator<T>>
    requires(
        !VecArithmetic<T> && (N == std::dynamic_extent || N >= (Periodic ? 2 : 1)) &&
        (ScalarArithmetic<T> || detail::TridiagonalBlock<T>)
    )
class TridiagonalMatrix final {
  public:
    using value_type = T;
    using scalar_type = detail::TridiagonalBlockTrait<value_type>::scalar_type;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    template <std::size_t M>
    using storage_type = std::conditional_t<
        N == std::dynamic_extent, std::vector<value_type, allocator_type>,
        std::array<value_type, M>>;
    using diagonal_type = storage_type<N>;
    using off_diagonal_type = storage_type<N - 1>;

    static constexpr size_type kBlockSize{detail::TridiagonalBlockTrait<value_type>::kOrder};
    static constexpr std::size_t kExtent{
        N == std::dynamic_extent ? std::dynamic_extent : kBlockSize * N
    };

    // lower[i] is the block (i + 1, i), upper[i] the block (i, i + 1).
    [[using gnu: always_inline]]
    explicit TridiagonalMatrix(
        off_diagonal_type lower, diagonal_type diag, off_diagonal_type upper
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        requires(!Periodic)
        : m_lower(std::move(lower)), m_diag(std::move(diag)), m_upper(std::move(upper)) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
    }

    // bottom is the block (n - 1, 0), top the block (0, n - 1); with n == 2 they add to lower[0]
    // and upper[0].
    [[using gnu: always_inline]]
    explicit TridiagonalMatrix(
        value_type bottom, off_diagonal_type lower, diagonal_type diag, off_diagonal_type upper,
        value_type top
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        requires Periodic
        : m_lower(std::move(lower)), m_diag(std::move(diag)), m_upper(std::move(upper)),
          m_corners{std::move(bottom), std::move(top)} {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
    }

    // Solves the system in place: b holds the right-hand side on entry and the solution on exit,
    // block by block, the k-th component of block i at b[kBlockSize * i + k]. The LU factors are
    // not pivoted.
    template <typename V>
        requires requires(const V& v, const scalar_type& s) {
            { s * v } -> std::same_as<V>;
            { v + v } -> std::same_as<V>;
            { v - v } -> std::same_as<V>;
            { v / s } -> std::same_as<V>;
        }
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
        // u0 holds the diagonal blocks of U, or their inverses on the block path.
        diagonal_type u0{workspace()};
        diagonal_type l1{workspace()};
        if constexpr (!Periodic) {
            u0[0] = pivotOf(m_diag[0]);
            for (size_type i{1}; i < n; ++i) {
                l1[i - 1] = rightDivided(m_lower[i - 1], u0[i - 1]);
                u0[i] = pivotOf(differenceOfProduct(m_diag[i], l1[i - 1], m_upper[i - 1]));
            }

            for (size_type i{1}; i < n; ++i) {
                subtractProduct(b, i, l1[i - 1], i - 1);
            }

            leftDivide(b, n - 1, u0[n - 1]);
            for (size_type i{n - 1}; i-- > 0;) {
                subtractProduct(b, i, m_upper[i], i + 1);
                leftDivide(b, i, u0[i]);
            }
        } else {
            // The last row of L and the last column of U, past the band.
            diagonal_type l_bottom{workspace()};
            diagonal_type u_top{workspace()};

            u0[0] = pivotOf(m_diag[0]);
            l1[0] = rightDivided(m_lower[0], u0[0]);
            u_top[0] = m_corners[1];
            l_bottom[0] = rightDivided(m_corners[0], u0[0]);
            for (size_type i{1}; i < n - 1; ++i) {
                u0[i] = pivotOf(differenceOfProduct(m_diag[i], l1[i - 1], m_upper[i - 1]));
                l1[i] = rightDivided(m_lower[i], u0[i]);
                u_top[i] = product(-l1[i - 1], u_top[i - 1]);
                l_bottom[i] = rightDivided(product(-l_bottom[i - 1], m_upper[i - 1]), u0[i]);
            }
            // The corners meet the off-diagonals in row and column n - 2.
            u_top[n - 2] += m_upper[n - 2];
            l_bottom[n - 2] += l1[n - 2];
            u0[n - 1] = m_diag[n - 1];
            for (size_type i{0}; i < n - 1; ++i) {
                u0[n - 1] = differenceOfProduct(u0[n - 1], l_bottom[i], u_top[i]);
            }
            u0[n - 1] = pivotOf(u0[n - 1]);

            for (size_type i{1}; i < n - 1; ++i) {
                subtractProduct(b, i, l1[i - 1], i - 1);
            }
            for (size_type i{0}; i < n - 1; ++i) {
                subtractProduct(b, n - 1, l_bottom[i], i);
            }

            leftDivide(b, n - 1, u0[n - 1]);
            subtractProduct(b, n - 2, u_top[n - 2], n - 1);
            leftDivide(b, n - 2, u0[n - 2]);
            for (size_type i{n - 2}; i-- > 0;) {
                subtractProduct(b, i, m_upper[i], i + 1);
                subtractProduct(b, i, u_top[i], n - 1);
                leftDivide(b, i, u0[i]);
            }
        }
    }

  private:
    struct Empty final {};

    static constexpr bool kScalar{ScalarArithmetic<value_type>};

#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            constexpr size_type kMinSize{Periodic ? 2 : 1};
            if (m_diag.size() < kMinSize) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix requires at "
                        "least {0:d} rows: diag.size() == {1:d}.",
                        kMinSize, m_diag.size()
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

    // A buffer of n blocks: sized by n, never by n - k, which GCC cannot prove positive.
    [[using gnu: always_inline]]
    auto workspace() const -> diagonal_type {
        if constexpr (N == std::dynamic_extent) {
            return diagonal_type(m_diag.size(), m_diag.get_allocator());
        } else {
            return diagonal_type{};
        }
    }

    // The pivot kept for a diagonal block of U: the block itself, or its inverse.
    [[using gnu: always_inline]]
    static auto pivotOf(const value_type& u) noexcept(!BASJOO_CHECK_PARAMS) -> value_type {
        if constexpr (kScalar) {
            return u;
        } else {
            return u.inversed();
        }
    }

    [[using gnu: always_inline]]
    static auto product(const value_type& a, const value_type& c) noexcept -> value_type {
        if constexpr (kScalar) {
            return a * c;
        } else {
            return a.dot(c);
        }
    }

    // d - a c as one expression, so that a compiler contracting only within an expression fuses it
    // as it would d - a * c written out.
    [[using gnu: always_inline]]
    static auto differenceOfProduct(
        const value_type& d, const value_type& a, const value_type& c
    ) noexcept -> value_type {
        if constexpr (kScalar) {
            return d - a * c;
        } else {
            return d - a.dot(c);
        }
    }

    // a times the inverse of the block of U whose pivot is u.
    [[using gnu: always_inline]]
    static auto rightDivided(const value_type& a, const value_type& u) noexcept -> value_type {
        if constexpr (kScalar) {
            return a / u;
        } else {
            return a.dot(u);
        }
    }

    // Block i of b minus m times block j of b, with i != j.
    template <typename V>
    [[using gnu: always_inline]]
    static auto subtractProduct(
        std::span<V, kExtent> b, size_type i, const value_type& m, size_type j
    ) noexcept -> void {
        if constexpr (kScalar) {
            b[i] = b[i] - m * b[j];
        } else {
            for (size_type k{0}; k < kBlockSize; ++k) {
                for (size_type c{0}; c < kBlockSize; ++c) {
                    b[kBlockSize * i + k] = b[kBlockSize * i + k] - m[k, c] * b[kBlockSize * j + c];
                }
            }
        }
    }

    // Block i of b times the inverse of the block of U whose pivot is u.
    template <typename V>
    [[using gnu: always_inline]]
    static auto leftDivide(std::span<V, kExtent> b, size_type i, const value_type& u) noexcept
        -> void {
        if constexpr (kScalar) {
            b[i] = b[i] / u;
        } else {
            std::array<V, kBlockSize> y{};
            for (size_type k{0}; k < kBlockSize; ++k) {
                y[k] = u[k, 0] * b[kBlockSize * i];
                for (size_type c{1}; c < kBlockSize; ++c) {
                    y[k] = y[k] + u[k, c] * b[kBlockSize * i + c];
                }
            }
            for (size_type k{0}; k < kBlockSize; ++k) {
                b[kBlockSize * i + k] = std::move(y[k]);
            }
        }
    }

    off_diagonal_type m_lower;
    diagonal_type m_diag;
    off_diagonal_type m_upper;
    // The blocks (n - 1, 0) and (0, n - 1), when periodic.
    [[no_unique_address]] std::conditional_t<Periodic, std::array<value_type, 2>, Empty> m_corners;
};

namespace pmr {

template <GeneralArithmetic T, bool Periodic = false>
using TridiagonalMatrix = ::basjoo::math::TridiagonalMatrix<
    T, Periodic, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

} // namespace pmr

} // namespace basjoo::math

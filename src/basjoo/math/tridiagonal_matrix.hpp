/**
 * @file tridiagonal_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Scalar tridiagonal matrices, plain or cyclic, factored by LU at construction.
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <format>
#include <memory>
#include <memory_resource>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"

namespace basjoo::math {

namespace detail {

// A component of the right-hand side of a tridiagonal system whose scalars are S.
template <typename V, typename S>
concept TridiagonalRhs = requires(const V& v, const S& s) {
    { s * v } -> std::same_as<V>;
    { v + v } -> std::same_as<V>;
    { v - v } -> std::same_as<V>;
    { v / s } -> std::same_as<V>;
};

} // namespace detail

// A tridiagonal matrix of n >= 1 rows, factored by LU without pivoting when constructed. The
// elements live inline when N is fixed, and in buffers on Alloc when N is std::dynamic_extent (the
// largest std::size_t, so that it meets N >= 1).
template <
    ScalarArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires(N >= 1)
class TridiagonalMatrix final {
  public:
    using value_type = T;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    template <typename V>
    using rhs_type = ::basjoo::common::Array<
        V, N, typename std::allocator_traits<allocator_type>::template rebind_alloc<V>>;

    // The elements of each off-diagonal: n - 1.
    static constexpr std::size_t kNumOffDiagonalElements{
        N == std::dynamic_extent ? std::dynamic_extent : N - 1
    };

    // lower[i] is the element (i + 1, i), upper[i] the element (i, i + 1).
    explicit TridiagonalMatrix(
        ::basjoo::common::Array<value_type, kNumOffDiagonalElements, allocator_type> lower,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, kNumOffDiagonalElements, allocator_type> upper
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        : m_l1(std::move(lower)), m_u0(std::move(diag)), m_upper(std::move(upper)) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
        // In place: m_l1 becomes the subdiagonal of the unit lower L and m_u0 the diagonal of U,
        // whose superdiagonal is upper itself.
        const size_type n{m_u0.size()};
        for (size_type i{1}; i < n; ++i) {
            m_l1[i - 1] = m_l1[i - 1] / m_u0[i - 1];
            m_u0[i] = m_u0[i] - m_l1[i - 1] * m_upper[i - 1];
        }
    }

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_u0.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // Returns the solution for the right-hand side b, substituted in place.
    template <typename V = value_type>
        requires detail::TridiagonalRhs<V, value_type>
    [[using gnu: flatten, hot]]
    auto solve(rhs_type<V> b) const noexcept(
        !BASJOO_CHECK_PARAMS && std::is_nothrow_copy_constructible_v<V>
    ) -> rhs_type<V> {
        const size_type n{m_u0.size()};
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N == std::dynamic_extent) {
            if (b.size() != n) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix::solve() "
                        "requires b.size() == n: b.size() == {0:d} while n == {1:d}.",
                        b.size(), n
                    )
                );
            }
        }
#endif
        for (size_type i{1}; i < n; ++i) {
            b[i] = b[i] - m_l1[i - 1] * b[i - 1];
        }

        b[n - 1] = b[n - 1] / m_u0[n - 1];
        for (size_type i{n - 1}; i-- > 0;) {
            b[i] = (b[i] - m_upper[i] * b[i + 1]) / m_u0[i];
        }
        return b;
    }

  private:
#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            if (m_u0.empty()) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix requires at "
                        "least 1 row: diag.size() == {0:d}.",
                        m_u0.size()
                    )
                );
            }
            if (m_l1.size() != m_u0.size() - 1 || m_upper.size() != m_u0.size() - 1) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::TridiagonalMatrix requires "
                        "lower.size() == upper.size() == diag.size() - 1: lower.size() == {0:d}, "
                        "upper.size() == {1:d} while diag.size() == {2:d}.",
                        m_l1.size(), m_upper.size(), m_u0.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, kNumOffDiagonalElements, allocator_type> m_l1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u0;
    ::basjoo::common::Array<value_type, kNumOffDiagonalElements, allocator_type> m_upper;
};

// A cyclic tridiagonal matrix of n >= 2 rows: a tridiagonal matrix whose off-diagonals wrap around
// to the corners (0, n - 1) and (n - 1, 0), factored by LU without pivoting when constructed. The
// elements live inline when N is fixed, and in buffers on Alloc when N is std::dynamic_extent (the
// largest std::size_t, so that it meets N >= 2).
template <
    ScalarArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires(N >= 2)
class CyclicTridiagonalMatrix final {
  public:
    using value_type = T;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    template <typename V>
    using rhs_type = ::basjoo::common::Array<
        V, N, typename std::allocator_traits<allocator_type>::template rebind_alloc<V>>;

    // The off-diagonals wrap around and hold n elements, as the diagonal does: lower[i] is the
    // element (i + 1 mod n, i), upper[i] the element (i, i + 1 mod n), so lower[n - 1] is the
    // corner (0, n - 1) and upper[n - 1] the corner (n - 1, 0). With n == 2 the two elements that
    // land on one place add.
    explicit CyclicTridiagonalMatrix(
        ::basjoo::common::Array<value_type, N, allocator_type> lower,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, N, allocator_type> upper
    ) noexcept(N != std::dynamic_extent)
        : m_l1(std::move(lower)), m_u0(std::move(diag)), m_upper(std::move(upper)),
          m_l_bottom(
              ::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())
          ),
          m_u_top(::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
        // In place: m_l1 becomes the subdiagonal of the unit lower L and m_u0 the diagonal of U,
        // whose superdiagonal is upper itself; m_l_bottom is the last row of L and m_u_top the last
        // column of U, past the band.
        const size_type n{m_u0.size()};
        m_u_top[0] = m_l1[n - 1];
        m_l_bottom[0] = m_upper[n - 1] / m_u0[0];
        m_l1[0] = m_l1[0] / m_u0[0];
        for (size_type i{1}; i < n - 1; ++i) {
            m_u0[i] = m_u0[i] - m_l1[i - 1] * m_upper[i - 1];
            m_l1[i] = m_l1[i] / m_u0[i];
            m_u_top[i] = -m_l1[i - 1] * m_u_top[i - 1];
            m_l_bottom[i] = -m_l_bottom[i - 1] * m_upper[i - 1] / m_u0[i];
        }
        // The corners meet the off-diagonals in row and column n - 2.
        m_u_top[n - 2] += m_upper[n - 2];
        m_l_bottom[n - 2] += m_l1[n - 2];
        for (size_type i{0}; i < n - 1; ++i) {
            m_u0[n - 1] = m_u0[n - 1] - m_l_bottom[i] * m_u_top[i];
        }
    }

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_u0.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // Returns the solution for the right-hand side b, substituted in place.
    template <typename V = value_type>
        requires detail::TridiagonalRhs<V, value_type>
    [[using gnu: flatten, hot]]
    auto solve(rhs_type<V> b) const noexcept(
        !BASJOO_CHECK_PARAMS && std::is_nothrow_copy_constructible_v<V>
    ) -> rhs_type<V> {
        const size_type n{m_u0.size()};
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N == std::dynamic_extent) {
            if (b.size() != n) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! "
                        "basjoo::math::CyclicTridiagonalMatrix::solve() requires b.size() == n: "
                        "b.size() == {0:d} while n == {1:d}.",
                        b.size(), n
                    )
                );
            }
        }
#endif
        for (size_type i{1}; i < n - 1; ++i) {
            b[i] = b[i] - m_l1[i - 1] * b[i - 1];
        }
        for (size_type i{0}; i < n - 1; ++i) {
            b[n - 1] = b[n - 1] - m_l_bottom[i] * b[i];
        }

        b[n - 1] = b[n - 1] / m_u0[n - 1];
        b[n - 2] = (b[n - 2] - m_u_top[n - 2] * b[n - 1]) / m_u0[n - 2];
        for (size_type i{n - 2}; i-- > 0;) {
            b[i] = (b[i] - m_upper[i] * b[i + 1] - m_u_top[i] * b[n - 1]) / m_u0[i];
        }
        return b;
    }

  private:
#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            if (m_u0.size() < 2) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicTridiagonalMatrix "
                        "requires at least 2 rows: diag.size() == {0:d}.",
                        m_u0.size()
                    )
                );
            }
            if (m_l1.size() != m_u0.size() || m_upper.size() != m_u0.size()) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicTridiagonalMatrix "
                        "requires lower.size() == upper.size() == diag.size(): lower.size() == "
                        "{0:d}, upper.size() == {1:d} while diag.size() == {2:d}.",
                        m_l1.size(), m_upper.size(), m_u0.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, N, allocator_type> m_l1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u0;
    ::basjoo::common::Array<value_type, N, allocator_type> m_upper;
    ::basjoo::common::Array<value_type, N, allocator_type> m_l_bottom;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u_top;
};

namespace pmr {

template <ScalarArithmetic T>
using TridiagonalMatrix =
    ::basjoo::math::TridiagonalMatrix<T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

template <ScalarArithmetic T>
using CyclicTridiagonalMatrix = ::basjoo::math::CyclicTridiagonalMatrix<
    T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

} // namespace pmr

} // namespace basjoo::math

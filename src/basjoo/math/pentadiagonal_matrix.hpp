/**
 * @file pentadiagonal_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Scalar pentadiagonal matrices, plain or cyclic, factored by LU at construction.
 * @version 0.1
 * @date 2026-12-11
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <format>
#include <limits>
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

// A component of the right-hand side of a pentadiagonal system whose scalars are S.
template <typename V, typename S>
concept PentadiagonalRhs = requires(const V& v, const S& s) {
    { s * v } -> std::same_as<V>;
    { v - v } -> std::same_as<V>;
    { v / s } -> std::same_as<V>;
};

} // namespace detail

// A pentadiagonal matrix of n >= 2 rows, factored by LU without pivoting when constructed. The
// elements live inline when N is fixed, and in buffers on Alloc when N is std::dynamic_extent (the
// largest std::size_t, so that it meets N >= 2).
template <
    ScalarArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires(N >= 2)
class PentadiagonalMatrix final {
  public:
    using value_type = T;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    template <typename V>
    using rhs_type = ::basjoo::common::Array<
        V, N, typename std::allocator_traits<allocator_type>::template rebind_alloc<V>>;

    // The elements of each first off-diagonal: n - 1; of each second one: n - 2.
    static constexpr std::size_t kNumFirstOffDiagonalElements{
        N == std::dynamic_extent ? std::dynamic_extent : N - 1
    };
    static constexpr std::size_t kNumSecondOffDiagonalElements{
        N == std::dynamic_extent ? std::dynamic_extent : N - 2
    };

    // lower2[i] is the element (i + 2, i), lower1[i] (i + 1, i), upper1[i] (i, i + 1) and upper2[i]
    // (i, i + 2).
    explicit PentadiagonalMatrix(
        ::basjoo::common::Array<value_type, kNumSecondOffDiagonalElements, allocator_type> lower2,
        ::basjoo::common::Array<value_type, kNumFirstOffDiagonalElements, allocator_type> lower1,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, kNumFirstOffDiagonalElements, allocator_type> upper1,
        ::basjoo::common::Array<value_type, kNumSecondOffDiagonalElements, allocator_type> upper2
    ) noexcept(N != std::dynamic_extent || !BASJOO_CHECK_PARAMS)
        : m_l2(std::move(lower2)), m_l1(std::move(lower1)), m_u0(std::move(diag)),
          m_u1(std::move(upper1)), m_u2(std::move(upper2)) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
        // In place: m_l2 and m_l1 become the subdiagonals of the unit lower L, m_u0 and m_u1 the
        // diagonal and first superdiagonal of U, whose second superdiagonal is upper2 itself.
        const size_type n{m_u0.size()};
        m_l1[0] = m_l1[0] / m_u0[0];
        m_u0[1] = m_u0[1] - m_l1[0] * m_u1[0];
        for (size_type i{2}; i < n; ++i) {
            m_u1[i - 1] = m_u1[i - 1] - m_l1[i - 2] * m_u2[i - 2];
            m_l2[i - 2] = m_l2[i - 2] / m_u0[i - 2];
            m_l1[i - 1] = (m_l1[i - 1] - m_l2[i - 2] * m_u1[i - 2]) / m_u0[i - 1];
            m_u0[i] = m_u0[i] - m_l2[i - 2] * m_u2[i - 2] - m_l1[i - 1] * m_u1[i - 1];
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
        requires detail::PentadiagonalRhs<V, value_type>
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
                        "Invalid arguments detected! basjoo::math::PentadiagonalMatrix::solve() "
                        "requires b.size() == n: b.size() == {0:d} while n == {1:d}.",
                        b.size(), n
                    )
                );
            }
        }
#endif
        b[1] = b[1] - m_l1[0] * b[0];
        for (size_type i{2}; i < n; ++i) {
            b[i] = b[i] - m_l1[i - 1] * b[i - 1] - m_l2[i - 2] * b[i - 2];
        }

        b[n - 1] = b[n - 1] / m_u0[n - 1];
        b[n - 2] = (b[n - 2] - m_u1[n - 2] * b[n - 1]) / m_u0[n - 2];
        for (size_type i{n - 2}; i-- > 0;) {
            b[i] = (b[i] - m_u1[i] * b[i + 1] - m_u2[i] * b[i + 2]) / m_u0[i];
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
                        "Invalid arguments detected! basjoo::math::PentadiagonalMatrix requires at "
                        "least 2 rows: diag.size() == {0:d}.",
                        m_u0.size()
                    )
                );
            }
            if (m_l1.size() != m_u0.size() - 1 || m_u1.size() != m_u0.size() - 1) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::PentadiagonalMatrix requires "
                        "lower1.size() == upper1.size() == diag.size() - 1: lower1.size() == "
                        "{0:d}, upper1.size() == {1:d} while diag.size() == {2:d}.",
                        m_l1.size(), m_u1.size(), m_u0.size()
                    )
                );
            }
            if (m_l2.size() != m_u0.size() - 2 || m_u2.size() != m_u0.size() - 2) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::PentadiagonalMatrix requires "
                        "lower2.size() == upper2.size() == diag.size() - 2: lower2.size() == "
                        "{0:d}, upper2.size() == {1:d} while diag.size() == {2:d}.",
                        m_l2.size(), m_u2.size(), m_u0.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, kNumSecondOffDiagonalElements, allocator_type> m_l2;
    ::basjoo::common::Array<value_type, kNumFirstOffDiagonalElements, allocator_type> m_l1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u0;
    ::basjoo::common::Array<value_type, kNumFirstOffDiagonalElements, allocator_type> m_u1;
    ::basjoo::common::Array<value_type, kNumSecondOffDiagonalElements, allocator_type> m_u2;
};

// A cyclic pentadiagonal matrix of n >= 4 rows: a pentadiagonal matrix whose off-diagonals wrap
// around to the corners, factored by LU without pivoting when constructed. The elements live
// inline when N is fixed, and in buffers on Alloc when N is std::dynamic_extent (the largest
// std::size_t, so that it meets N >= 4).
template <
    ScalarArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires(N >= 4)
class CyclicPentadiagonalMatrix final {
  public:
    using value_type = T;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    template <typename V>
    using rhs_type = ::basjoo::common::Array<
        V, N, typename std::allocator_traits<allocator_type>::template rebind_alloc<V>>;

    // The off-diagonals wrap around and hold n elements, as the diagonal does: lower2[i] is the
    // element (i + 2 mod n, i), lower1[i] (i + 1 mod n, i), upper1[i] (i, i + 1 mod n) and
    // upper2[i] (i, i + 2 mod n). With n == 4 the two elements that land on one place add.
    explicit CyclicPentadiagonalMatrix(
        ::basjoo::common::Array<value_type, N, allocator_type> lower2,
        ::basjoo::common::Array<value_type, N, allocator_type> lower1,
        ::basjoo::common::Array<value_type, N, allocator_type> diag,
        ::basjoo::common::Array<value_type, N, allocator_type> upper1,
        ::basjoo::common::Array<value_type, N, allocator_type> upper2
    ) noexcept(N != std::dynamic_extent)
        : m_l2(std::move(lower2)), m_l1(std::move(lower1)), m_u0(std::move(diag)),
          m_u1(std::move(upper1)), m_u2(std::move(upper2)),
          m_l_bottom0(
              ::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())
          ),
          m_l_bottom1(
              ::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())
          ),
          m_u_top0(::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())),
          m_u_top1(::basjoo::common::createArray<value_type, N>(m_u0.size(), {}, get_allocator())) {
#if BASJOO_CHECK_PARAMS == 1
        checkSizes();
#endif
        // A bordered LU: the leading k = n - 2 rows and columns are a plain pentadiagonal block
        // A11, factored in place as PentadiagonalMatrix does. The last two rows of L are
        // m_l_bottom0 and m_l_bottom1 past the band, the last two columns of U m_u_top0 and
        // m_u_top1, and the trailing 2 x 2 block of A becomes the Schur complement S, factored last
        // into the band. The border starts as A's, read before the band is overwritten.
        const size_type n{m_u0.size()};
        const size_type k{n - 2};
        m_u_top0[0] += m_l2[n - 2];
        m_u_top0[k - 2] += m_u2[k - 2];
        m_u_top0[k - 1] += m_u1[k - 1];
        m_u_top1[0] += m_l1[n - 1];
        m_u_top1[1] += m_l2[n - 1];
        m_u_top1[k - 1] += m_u2[k - 1];
        m_l_bottom0[0] += m_u2[n - 2];
        m_l_bottom0[k - 2] += m_l2[k - 2];
        m_l_bottom0[k - 1] += m_l1[k - 1];
        m_l_bottom1[0] += m_u1[n - 1];
        m_l_bottom1[1] += m_u2[n - 1];
        m_l_bottom1[k - 1] += m_l2[k - 1];
        value_type s00{m_u0[n - 2]};
        value_type s01{m_u1[n - 2]};
        value_type s10{m_l1[n - 2]};
        value_type s11{m_u0[n - 1]};

        // One pass over the rows of A11 also yields the border and S; the last two values of each
        // border vector stay in registers (_1 the previous row, _0 the one before).
        value_type ut0_1{m_u_top0[0]};
        value_type ut1_1{m_u_top1[0]};
        value_type lb0_1{m_l_bottom0[0] / m_u0[0]};
        value_type lb1_1{m_l_bottom1[0] / m_u0[0]};
        m_l_bottom0[0] = lb0_1;
        m_l_bottom1[0] = lb1_1;
        s00 = s00 - lb0_1 * ut0_1;
        s01 = s01 - lb0_1 * ut1_1;
        s10 = s10 - lb1_1 * ut0_1;
        s11 = s11 - lb1_1 * ut1_1;

        m_l1[0] = m_l1[0] / m_u0[0];
        m_u0[1] = m_u0[1] - m_l1[0] * m_u1[0];
        value_type ut0_0{ut0_1};
        value_type ut1_0{ut1_1};
        value_type lb0_0{lb0_1};
        value_type lb1_0{lb1_1};
        ut0_1 = m_u_top0[1] - m_l1[0] * ut0_0;
        ut1_1 = m_u_top1[1] - m_l1[0] * ut1_0;
        m_u_top0[1] = ut0_1;
        m_u_top1[1] = ut1_1;
        lb0_1 = (m_l_bottom0[1] - lb0_0 * m_u1[0]) / m_u0[1];
        lb1_1 = (m_l_bottom1[1] - lb1_0 * m_u1[0]) / m_u0[1];
        m_l_bottom0[1] = lb0_1;
        m_l_bottom1[1] = lb1_1;
        s00 = s00 - lb0_1 * ut0_1;
        s01 = s01 - lb0_1 * ut1_1;
        s10 = s10 - lb1_1 * ut0_1;
        s11 = s11 - lb1_1 * ut1_1;

        // The border decays geometrically along A11, and subnormal values cost about 100 cycles
        // an operation: they are flushed to zero.
        using real_type = decltype(std::abs(std::declval<value_type>()));
        constexpr real_type kTiny{std::numeric_limits<real_type>::min()};
        for (size_type i{2}; i < k; ++i) {
            m_u1[i - 1] = m_u1[i - 1] - m_l1[i - 2] * m_u2[i - 2];
            const value_type l2{m_l2[i - 2] / m_u0[i - 2]};
            const value_type l1{(m_l1[i - 1] - l2 * m_u1[i - 2]) / m_u0[i - 1]};
            const value_type u0{m_u0[i] - l2 * m_u2[i - 2] - l1 * m_u1[i - 1]};
            m_l2[i - 2] = l2;
            m_l1[i - 1] = l1;
            m_u0[i] = u0;

            value_type ut0{m_u_top0[i] - l1 * ut0_1 - l2 * ut0_0};
            value_type ut1{m_u_top1[i] - l1 * ut1_1 - l2 * ut1_0};
            value_type lb0{(m_l_bottom0[i] - lb0_1 * m_u1[i - 1] - lb0_0 * m_u2[i - 2]) / u0};
            value_type lb1{(m_l_bottom1[i] - lb1_1 * m_u1[i - 1] - lb1_0 * m_u2[i - 2]) / u0};
            ut0 = std::abs(ut0) < kTiny ? value_type{0} : ut0;
            ut1 = std::abs(ut1) < kTiny ? value_type{0} : ut1;
            lb0 = std::abs(lb0) < kTiny ? value_type{0} : lb0;
            lb1 = std::abs(lb1) < kTiny ? value_type{0} : lb1;
            m_u_top0[i] = ut0;
            m_u_top1[i] = ut1;
            m_l_bottom0[i] = lb0;
            m_l_bottom1[i] = lb1;
            s00 = s00 - lb0 * ut0;
            s01 = s01 - lb0 * ut1;
            s10 = s10 - lb1 * ut0;
            s11 = s11 - lb1 * ut1;

            ut0_0 = ut0_1;
            ut0_1 = ut0;
            ut1_0 = ut1_1;
            ut1_1 = ut1;
            lb0_0 = lb0_1;
            lb0_1 = lb0;
            lb1_0 = lb1_1;
            lb1_1 = lb1;
        }

        m_u0[n - 2] = s00;
        m_u1[n - 2] = s01;
        m_l1[n - 2] = s10 / s00;
        m_u0[n - 1] = s11 - m_l1[n - 2] * s01;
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
        requires detail::PentadiagonalRhs<V, value_type>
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
                        "basjoo::math::CyclicPentadiagonalMatrix::solve() requires b.size() == n: "
                        "b.size() == {0:d} while n == {1:d}.",
                        b.size(), n
                    )
                );
            }
        }
#endif
        const size_type k{n - 2};
        b[1] = b[1] - m_l1[0] * b[0];
        for (size_type i{2}; i < k; ++i) {
            b[i] = b[i] - m_l1[i - 1] * b[i - 1] - m_l2[i - 2] * b[i - 2];
        }
        for (size_type j{0}; j < k; ++j) {
            b[n - 2] = b[n - 2] - m_l_bottom0[j] * b[j];
            b[n - 1] = b[n - 1] - m_l_bottom1[j] * b[j];
        }
        b[n - 1] = b[n - 1] - m_l1[n - 2] * b[n - 2];

        b[n - 1] = b[n - 1] / m_u0[n - 1];
        b[n - 2] = (b[n - 2] - m_u1[n - 2] * b[n - 1]) / m_u0[n - 2];
        b[k - 1] =
            (b[k - 1] - m_u_top0[k - 1] * b[n - 2] - m_u_top1[k - 1] * b[n - 1]) / m_u0[k - 1];
        b[k - 2] = (b[k - 2] - m_u1[k - 2] * b[k - 1] - m_u_top0[k - 2] * b[n - 2] -
                    m_u_top1[k - 2] * b[n - 1]) /
                   m_u0[k - 2];
        for (size_type i{k - 2}; i-- > 0;) {
            b[i] = (b[i] - m_u1[i] * b[i + 1] - m_u2[i] * b[i + 2] - m_u_top0[i] * b[n - 2] -
                    m_u_top1[i] * b[n - 1]) /
                   m_u0[i];
        }
        return b;
    }

  private:
#if BASJOO_CHECK_PARAMS == 1
    auto checkSizes() const -> void {
        if constexpr (N == std::dynamic_extent) {
            if (m_u0.size() < 4) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicPentadiagonalMatrix "
                        "requires at least 4 rows: diag.size() == {0:d}.",
                        m_u0.size()
                    )
                );
            }
            if (m_l2.size() != m_u0.size() || m_l1.size() != m_u0.size() ||
                m_u1.size() != m_u0.size() || m_u2.size() != m_u0.size()) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::CyclicPentadiagonalMatrix "
                        "requires lower2.size() == lower1.size() == upper1.size() == "
                        "upper2.size() == diag.size(): lower2.size() == {0:d}, lower1.size() == "
                        "{1:d}, upper1.size() == {2:d}, upper2.size() == {3:d} while diag.size() "
                        "== {4:d}.",
                        m_l2.size(), m_l1.size(), m_u1.size(), m_u2.size(), m_u0.size()
                    )
                );
            }
        }
    }
#endif

    ::basjoo::common::Array<value_type, N, allocator_type> m_l2;
    ::basjoo::common::Array<value_type, N, allocator_type> m_l1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u0;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u2;
    ::basjoo::common::Array<value_type, N, allocator_type> m_l_bottom0;
    ::basjoo::common::Array<value_type, N, allocator_type> m_l_bottom1;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u_top0;
    ::basjoo::common::Array<value_type, N, allocator_type> m_u_top1;
};

namespace pmr {

template <ScalarArithmetic T>
using PentadiagonalMatrix =
    ::basjoo::math::PentadiagonalMatrix<T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

template <ScalarArithmetic T>
using CyclicPentadiagonalMatrix = ::basjoo::math::CyclicPentadiagonalMatrix<
    T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

} // namespace pmr

} // namespace basjoo::math

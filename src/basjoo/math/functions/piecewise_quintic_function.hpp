/**
 * @file piecewise_quintic_function.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-08-18
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <format>
#include <memory>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/dense_formatter.hpp"
#include "basjoo/math/dense/detail/dense_degenerate_trait.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/functions/boundary_mode.hpp"
#include "basjoo/math/pentadiagonal_matrix.hpp"
#include "basjoo/math/quintic_interpolation.hpp"
#include "basjoo/math/utils.hpp"

namespace basjoo::math {

template <GeneralArithmetic T, Allocatory Alloc = std::allocator<T>>
class PiecewiseQuinticFunction final {
  public:
    using value_type = T;
    using param_type = detail::DenseDegenerateTraitT<value_type>;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    static constexpr param_type kDuplicateCriterion{1E-8};

    PiecewiseQuinticFunction() noexcept = default;
    PiecewiseQuinticFunction(const PiecewiseQuinticFunction& other) = default;
    auto operator=(const PiecewiseQuinticFunction& other) -> PiecewiseQuinticFunction& = default;
    PiecewiseQuinticFunction(PiecewiseQuinticFunction&& other) noexcept = default;
    auto operator=(PiecewiseQuinticFunction&& other) noexcept
        -> PiecewiseQuinticFunction& = default;
    ~PiecewiseQuinticFunction() noexcept = default;

    [[using gnu: always_inline]]
    explicit PiecewiseQuinticFunction(const allocator_type& alloc) noexcept
        : m_ts(alloc), m_ys(alloc), m_ddys(alloc), m_d4ys(alloc) {}

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_ys.get_allocator();
    }

    [[using gnu: pure, always_inline]]
    auto periodic() const noexcept -> bool {
        return m_periodic;
    }

    template <
        std::ranges::input_range R0 = std::initializer_list<param_type>,
        std::ranges::input_range R1 = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R0>, param_type> &&
                 std::same_as<std::ranges::range_value_t<R1>, value_type>
    [[using gnu: always_inline]]
    explicit PiecewiseQuinticFunction(R0&& ts, R1&& ys, const allocator_type& alloc = {})
        : PiecewiseQuinticFunction(
              ts, ys,
              std::array<BoundaryMode<value_type>, 2>{
                  BoundaryMode<value_type>{2, value_type{0.0}},
                  BoundaryMode<value_type>{4, value_type{0.0}}
              },
              std::array<BoundaryMode<value_type>, 2>{
                  BoundaryMode<value_type>{2, value_type{0.0}},
                  BoundaryMode<value_type>{4, value_type{0.0}}
              },
              alloc
          ) {}

    template <
        std::ranges::input_range R0 = std::initializer_list<param_type>,
        std::ranges::input_range R1 = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R0>, param_type> &&
                     std::same_as<std::ranges::range_value_t<R1>, value_type>
    [[using gnu: ]]
    explicit PiecewiseQuinticFunction(
        R0&& ts, R1&& ys, std::array<BoundaryMode<value_type>, 2> b0,
        std::array<BoundaryMode<value_type>, 2> bf, const allocator_type& alloc = {}
    )
        : m_ts(ts.cbegin(), ts.cend(), alloc), m_ys(ys.cbegin(), ys.cend(), alloc),
          m_ddys(ts.size(), alloc), m_d4ys(ts.size(), alloc) {
#if BASJOO_CHECK_PARAMS == 1
        if (m_ts.size() < 2 || m_ys.size() < 2) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! sizes of ts, ys must be greater than 2: ts.size() "
                    "= {0:d} while ys.size() = {1:d}",
                    m_ts.size(), m_ys.size()
                )
            );
        }
        if (m_ts.size() != m_ys.size()) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! ts, ys must share the same size: ts.size() = "
                    "{0:d} while ys.size() = {1:d}",
                    m_ts.size(), m_ys.size()
                )
            );
        }
        if (!std::ranges::is_sorted(m_ts)) [[unlikely]] {
            throw std::invalid_argument(
                std::format("Invalid arguments detected! ts has to be a sorted array!")
            );
        }
        if (hasDuplicates(m_ts, kDuplicateCriterion)) [[unlikely]] {
            throw std::invalid_argument(
                std::format("Invalid arguments detected! ts can not have duplicated elements!")
            );
        }

        if (b0[0].order == 0 || b0[0].order > 4) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be either 1, "
                    "2, 3, 4, 5: b01.order = {0:d}.",
                    b0[0].order
                )
            );
        }
        if (b0[1].order == 0 || b0[1].order > 4) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be either 1, "
                    "2, 3, 4, 5: b02.order = {0:d}.",
                    b0[0].order
                )
            );
        }
        if (b0[0].order == b0[1].order) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! You should not set the same order of boundary mode "
                    "twice: b01.order == {0:d} while b02.order == {1:d}",
                    b0[0].order, b0[1].order
                )
            );
        }
        if (bf[0].order == 0 || bf[0].order > 4) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be either 1, "
                    "2, 3, 4, 5: bf1.order = {0:d}.",
                    bf[0].order
                )
            );
        }
        if (bf[1].order == 0 || bf[1].order > 4) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be either 1, "
                    "2, 3, 4, 5: bf2.order = {0:d}.",
                    bf[1].order
                )
            );
        }
        if (bf[0].order == bf[1].order) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! You should not set the same order of boundary mode "
                    "twice: bf1.order == {0:d} while bf2.order == {1:d}",
                    bf[0].order, bf[1].order
                )
            );
        }
        // On a single segment, y''' and y'''' at both ends fix only the coefficients of t^3, t^4
        // and t^5: y' is left free.
        if (m_ts.size() == 2 && std::min(b0[0].order, b0[1].order) == 3 &&
            std::min(bf[0].order, bf[1].order) == 3) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! With 2 points, the boundary modes can not be of "
                    "orders 3 and 4 at both ends."
                )
            );
        }
#endif
        if (b0[0].order > b0[1].order) {
            std::swap(b0[0], b0[1]);
        }
        if (bf[0].order > bf[1].order) {
            std::swap(bf[0], bf[1]);
        }

        // The unknowns of knot j are (u_j, v_j) = (M_j - c_j Q_j, Q_j), interleaved, with
        // (M, Q) = (y'', y''''). Row 2i holds the continuity of y''' at knot i, where v_{i+1}
        // cancels, and row 2i + 1 that of y' plus h_{i-1}^2 / 6 times that of y''', where u_{i-1}
        // cancels: the system is pentadiagonal. c_j = h_{j-1}^2 / 6 and c_0 = 0, but c_1 is
        // 7 h_0^2 / 60 when y' is prescribed at the start, so that no leading pivot vanishes (a
        // (1, 4) start would with h_0^2 / 6, a (3, 4) one with 7 h_0^2 / 60). Rows 0, 1 and
        // 2 size - 2, 2 size - 1 are the boundary conditions.
        const size_type size{m_ts.size()};
        const size_type dim{size * 2};
        std::vector<param_type, param_allocator_type> hs(size - 1, get_allocator());
        std::vector<value_type, allocator_type> ds(size - 1, get_allocator());
        std::vector<param_type, param_allocator_type> cs(size, param_type{0.0}, get_allocator());
        std::vector<param_type, param_allocator_type> a_low2(
            dim - 2, param_type{0.0}, get_allocator()
        );
        std::vector<param_type, param_allocator_type> a_low1(
            dim - 1, param_type{0.0}, get_allocator()
        );
        std::vector<param_type, param_allocator_type> a_diag(dim, param_type{0.0}, get_allocator());
        std::vector<param_type, param_allocator_type> a_up1(
            dim - 1, param_type{0.0}, get_allocator()
        );
        std::vector<param_type, param_allocator_type> a_up2(
            dim - 2, param_type{0.0}, get_allocator()
        );
        std::vector<value_type, allocator_type> b(dim, value_type{0.0}, get_allocator());

        for (size_type i{0}; i < size - 1; ++i) {
            hs[i] = m_ts[i + 1] - m_ts[i];
            ds[i] = (m_ys[i + 1] - m_ys[i]) / hs[i];
        }
        cs[1] = b0[0].order == 1 ? hs[0] * hs[0] * (7.0 / 60.0) : hs[0] * hs[0] / 6.0;
        for (size_type j{2}; j < size; ++j) {
            cs[j] = hs[j - 1] * hs[j - 1] / 6.0;
        }
        for (size_type i{1}; i < size - 1; ++i) {
            const param_type g{hs[i - 1]};
            const param_type h{hs[i]};
            const param_type e = g * 3.0 + h * 2.0 + g * g / h;
            a_low2[i * 2 - 2] = -(6.0 / g);
            a_low1[i * 2 - 1] = g - cs[i - 1] * 6.0 / g;
            a_diag[i * 2] = 6.0 / g + 6.0 / h;
            a_up1[i * 2] = cs[i] * (6.0 / g + 6.0 / h) + (g + h) * 2.0;
            a_up2[i * 2] = -(6.0 / h);
            a_low2[i * 2 - 1] = g * g * g / 20.0;
            a_low1[i * 2] = e;
            a_diag[i * 2 + 1] =
                cs[i] * e + g * g * g / 5.0 + g * g * h / 3.0 - h * h * h * (2.0 / 15.0);
            a_up1[i * 2 + 1] = h - g * g / h;
            a_up2[i * 2 + 1] = h * h * h / 20.0;
            b[i * 2 + 1] = (ds[i] - ds[i - 1]) * 6.0;
        }

        // Row 0 holds the condition of the lower order, row 1 the other one, rewritten in u and v.
        const param_type h0{hs[0]};
        const param_type h0_sqr{h0 * h0};
        if (b0[0].order == 1 && b0[1].order == 2) {
            a_diag[0] = 1.0;
            b[0] = b0[1].derivative;
            a_low1[0] = -15.0 / h0_sqr;
            a_diag[1] = 1.0;
            a_up1[1] = -7.5 / h0_sqr;
            a_up2[1] = -7.5 * cs[1] / h0_sqr + 0.875;
            b[1] = (b0[0].derivative - ds[0]) / (h0_sqr * h0) * 45.0;
        } else if (b0[0].order == 2 && b0[1].order == 4) {
            a_diag[0] = 1.0;
            b[0] = b0[0].derivative;
            a_diag[1] = 1.0;
            b[1] = b0[1].derivative;
        } else if (b0[0].order == 1 && b0[1].order == 3) {
            a_diag[0] = 1.0;
            a_up1[0] = -h0_sqr / 15.0;
            a_up2[0] = 0.5;
            b[0] = (ds[0] - b0[0].derivative) / h0 * 3.0;
            a_low1[0] = 3.0 / h0_sqr;
            a_diag[1] = 1.0;
            a_up1[1] = -3.0 / h0_sqr;
            a_up2[1] = -3.0 * cs[1] / h0_sqr + 0.5;
            b[1] = -(b0[1].derivative / h0 * 3.0);
        } else if (b0[0].order == 2 && b0[1].order == 3) {
            a_diag[0] = 1.0;
            b[0] = b0[0].derivative;
            a_low1[0] = 3.0 / h0_sqr;
            a_diag[1] = 1.0;
            a_up1[1] = -3.0 / h0_sqr;
            a_up2[1] = -3.0 * cs[1] / h0_sqr + 0.5;
            b[1] = -(b0[1].derivative / h0 * 3.0);
        } else if (b0[0].order == 3 && b0[1].order == 4) {
            a_diag[0] = 1.0;
            a_up1[0] = h0_sqr / 3.0;
            a_up2[0] = -1.0;
            b[0] = -b0[0].derivative * h0;
            a_diag[1] = 1.0;
            b[1] = b0[1].derivative;
        } else {
            a_diag[0] = 1.0;
            a_up1[0] = -h0_sqr / 15.0;
            a_up2[0] = 0.5;
            b[0] = (ds[0] - b0[0].derivative) / h0 * 3.0;
            a_diag[1] = 1.0;
            b[1] = b0[1].derivative;
        }

        // Row q = 2 size - 1 has no place for u_{size-2}, so it takes a condition free of
        // M_{size-2}, or a combination that cancels it. A (1, 3) or (2, 3) end puts the y'
        // condition or the y''' one plus 3 / h^2 times the y'' one in row p = 2 size - 2: the y'''
        // condition alone would leave the leading 3 x 3 block singular on 2 points after a (3, 4)
        // start.
        const param_type hf{hs[size - 2]};
        const param_type hf_sqr{hf * hf};
        const param_type cp{cs[size - 2]};
        const param_type cq{cs[size - 1]};
        const size_type p{dim - 2};
        const size_type q{dim - 1};
        if (bf[0].order == 1 && bf[1].order == 2) {
            a_low2[p - 2] = -7.5 / hf_sqr;
            a_low1[p - 1] = -7.5 * cp / hf_sqr + 0.875;
            a_diag[p] = -15.0 / hf_sqr;
            a_up1[p] = -15.0 * cq / hf_sqr + 1.0;
            b[p] = (ds[size - 2] - bf[0].derivative) / (hf_sqr * hf) * 45.0;
            a_low1[q - 1] = 1.0;
            a_diag[q] = cq;
            b[q] = bf[1].derivative;
        } else if (bf[0].order == 2 && bf[1].order == 4) {
            a_diag[p] = 1.0;
            a_up1[p] = cq;
            b[p] = bf[0].derivative;
            a_diag[q] = 1.0;
            b[q] = bf[1].derivative;
        } else if (bf[0].order == 1 && bf[1].order == 3) {
            a_low2[p - 2] = 0.5;
            a_low1[p - 1] = 0.5 * cp - hf_sqr * (7.0 / 120.0);
            a_diag[p] = 1.0;
            a_up1[p] = cq - hf_sqr / 15.0;
            b[p] = (bf[0].derivative - ds[size - 2]) / hf * 3.0;
            a_low2[q - 2] = hf_sqr / 40.0;
            a_low1[q - 1] = 1.5;
            a_diag[q] = 1.5 * cq + hf_sqr / 10.0;
            b[q] = (bf[0].derivative - ds[size - 2]) / hf * 3.0 + bf[1].derivative * hf * 0.5;
        } else if (bf[0].order == 2 && bf[1].order == 3) {
            a_low2[p - 2] = -3.0 / hf_sqr;
            a_low1[p - 1] = -3.0 * cp / hf_sqr + 0.5;
            a_diag[p] = 6.0 / hf_sqr;
            a_up1[p] = 6.0 * cq / hf_sqr + 1.0;
            b[p] = bf[1].derivative / hf * 3.0 + bf[0].derivative * 3.0 / hf_sqr;
            a_low1[q - 1] = 1.0;
            a_diag[q] = cq;
            b[q] = bf[0].derivative;
        } else if (bf[0].order == 3 && bf[1].order == 4) {
            a_low2[p - 2] = -1.0;
            a_low1[p - 1] = -cp + hf_sqr / 6.0;
            a_diag[p] = 1.0;
            a_up1[p] = cq + hf_sqr / 3.0;
            b[p] = bf[0].derivative * hf;
            a_diag[q] = 1.0;
            b[q] = bf[1].derivative;
        } else {
            a_low2[p - 2] = 0.5;
            a_low1[p - 1] = 0.5 * cp - hf_sqr * (7.0 / 120.0);
            a_diag[p] = 1.0;
            a_up1[p] = cq - hf_sqr / 15.0;
            b[p] = (bf[0].derivative - ds[size - 2]) / hf * 3.0;
            a_diag[q] = 1.0;
            b[q] = bf[1].derivative;
        }

        const PentadiagonalMatrix<param_type, std::dynamic_extent, param_allocator_type> A{
            std::move(a_low2), std::move(a_low1), std::move(a_diag), std::move(a_up1),
            std::move(a_up2)
        };

        b = A.template solve<value_type>(std::move(b));
        for (size_type i{0}; i < size; ++i) {
            m_ddys[i] = b[i * 2] + cs[i] * b[i * 2 + 1];
            m_d4ys[i] = b[i * 2 + 1];
        }
    }

    template <
        std::ranges::input_range R0 = std::initializer_list<param_type>,
        std::ranges::input_range R1 = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R0>, param_type> &&
                     std::same_as<std::ranges::range_value_t<R1>, value_type>
    explicit PiecewiseQuinticFunction(
        [[maybe_unused]] periodic_tag tag, R0&& ts, R1&& ys, const allocator_type& alloc = {}
    )
        : m_ts(ts.cbegin(), ts.cend(), alloc), m_ys(ys.cbegin(), ys.cend(), alloc),
          m_ddys(ts.size(), alloc), m_d4ys(ts.size(), alloc), m_periodic{true} {
#if BASJOO_CHECK_PARAMS == 1
        if (m_ts.size() < 3 || m_ys.size() < 3) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! When choosing periodic boundary condition, sizes "
                    "of ts, ys must be at least 3: ts.size() = {0:d} while ys.size() = {1:d}",
                    m_ts.size(), m_ys.size()
                )
            );
        }
        if (m_ts.size() != m_ys.size()) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! ts, ys must share the same size: ts.size() = "
                    "{0:d} while ys.size() = {1:d}",
                    m_ts.size(), m_ys.size()
                )
            );
        }
        if (!std::ranges::is_sorted(m_ts)) [[unlikely]] {
            throw std::invalid_argument(
                std::format("Invalid arguments detected! ts has to be a sorted array!")
            );
        }
        if (hasDuplicates(m_ts, kDuplicateCriterion)) [[unlikely]] {
            throw std::invalid_argument(
                std::format("Invalid arguments detected! ts can not have duplicated elements!")
            );
        }
        if (std::abs(m_ys.front() - m_ys.back()) > kDuplicateCriterion) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! When choosing periodic boundary condition, it "
                    "requires ys.front() == m_ys.back() while m_ys.front() = {0}, m_ys.back() = "
                    "{1} here.",
                    m_ys.front(), m_ys.back()
                )
            );
        }
#endif
        // The unknowns and rows of the non-periodic system, with c_j = h_{j-1}^2 / 6 for every j:
        // the last segment joins knot size - 1 to knot 0, and the bands wrap around.
        const size_type size{m_ts.size() - 1};
        const size_type dim{size * 2};
        std::vector<param_type, param_allocator_type> hs(size, get_allocator());
        std::vector<value_type, allocator_type> ds(size, get_allocator());
        std::vector<param_type, param_allocator_type> cs(size, get_allocator());
        std::vector<param_type, param_allocator_type> a_low2(dim, get_allocator());
        std::vector<param_type, param_allocator_type> a_low1(dim, get_allocator());
        std::vector<param_type, param_allocator_type> a_diag(dim, get_allocator());
        std::vector<param_type, param_allocator_type> a_up1(dim, get_allocator());
        std::vector<param_type, param_allocator_type> a_up2(dim, get_allocator());
        std::vector<value_type, allocator_type> b(dim, value_type{0.0}, get_allocator());

        for (size_type i{0}; i < size; ++i) {
            hs[i] = m_ts[i + 1] - m_ts[i];
            ds[i] = (m_ys[i + 1] - m_ys[i]) / hs[i];
        }
        cs[0] = hs[size - 1] * hs[size - 1] / 6.0;
        for (size_type j{1}; j < size; ++j) {
            cs[j] = hs[j - 1] * hs[j - 1] / 6.0;
        }
        for (size_type i{0}; i < size; ++i) {
            const size_type im{i == 0 ? size - 1 : i - 1};
            const param_type g{hs[im]};
            const param_type h{hs[i]};
            const param_type e = g * 3.0 + h * 2.0 + g * g / h;
            a_low2[i == 0 ? dim - 2 : i * 2 - 2] = -(6.0 / g);
            a_low1[i == 0 ? dim - 1 : i * 2 - 1] = g - cs[im] * 6.0 / g;
            a_diag[i * 2] = 6.0 / g + 6.0 / h;
            a_up1[i * 2] = cs[i] * (6.0 / g + 6.0 / h) + (g + h) * 2.0;
            a_up2[i * 2] = -(6.0 / h);
            a_low2[i == 0 ? dim - 1 : i * 2 - 1] = g * g * g / 20.0;
            a_low1[i * 2] = e;
            a_diag[i * 2 + 1] =
                cs[i] * e + g * g * g / 5.0 + g * g * h / 3.0 - h * h * h * (2.0 / 15.0);
            a_up1[i * 2 + 1] = h - g * g / h;
            a_up2[i * 2 + 1] = h * h * h / 20.0;
            b[i * 2 + 1] = (ds[i] - ds[im]) * 6.0;
        }

        const CyclicPentadiagonalMatrix<param_type, std::dynamic_extent, param_allocator_type> A{
            std::move(a_low2), std::move(a_low1), std::move(a_diag), std::move(a_up1),
            std::move(a_up2)
        };

        b = A.template solve<value_type>(std::move(b));
        for (size_type i{0}; i < size; ++i) {
            m_ddys[i] = b[i * 2] + cs[i] * b[i * 2 + 1];
            m_d4ys[i] = b[i * 2 + 1];
        }
        m_ddys[size] = m_ddys[0];
        m_d4ys[size] = m_d4ys[0];
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto eval(param_type t) const noexcept -> value_type {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (m_periodic && (t < m_ts.front() || t > m_ts.back())) [[unlikely]] {
            t = wrapPeriodic(t, m_ts.front(), m_ts.back());
        }
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            const param_type h{m_ts[1] - m_ts[0]};
            const param_type ratio{(t - m_ts[0]) / h};
            return lerp(m_ys[0], m_ys[1], ratio) +
                   (m_ddys[0] * kFactors[0] + m_ddys[1] * kFactors[1]) * (t - m_ts[0]) * h +
                   (m_d4ys[0] * kFactors[2] + m_d4ys[1] * kFactors[3]) * (t - m_ts[0]) * h * h * h;
        }
        if (pos == m_ts.size()) {
            const param_type h{m_ts[pos - 2] - m_ts[pos - 1]};
            const param_type ratio{(t - m_ts[pos - 1]) / h};
            return lerp(m_ys[pos - 1], m_ys[pos - 2], ratio) +
                   (m_ddys[pos - 1] * kFactors[0] + m_ddys[pos - 2] * kFactors[1]) *
                       (t - m_ts[pos - 1]) * h +
                   (m_d4ys[pos - 1] * kFactors[2] + m_d4ys[pos - 2] * kFactors[3]) *
                       (t - m_ts[pos - 1]) * h * h * h;
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio{(t - m_ts[pos - 1]) / (m_ts[pos] - m_ts[pos - 1])};
        return quinerp(
            m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos],
            ratio, h
        );
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative(param_type t) const noexcept -> value_type {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (m_periodic && (t < m_ts.front() || t > m_ts.back())) [[unlikely]] {
            t = wrapPeriodic(t, m_ts.front(), m_ts.back());
        }
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            const param_type h{m_ts[1] - m_ts[0]};
            return (m_ys[1] - m_ys[0]) / h +
                   (m_ddys[0] * kFactors[0] + m_ddys[1] * kFactors[1]) * h +
                   (m_d4ys[0] * kFactors[2] + m_d4ys[1] * kFactors[3]) * h * h * h;
        }
        if (pos == m_ts.size()) {
            const param_type h{m_ts[pos - 2] - m_ts[pos - 1]};
            return (m_ys[pos - 2] - m_ys[pos - 1]) / h +
                   (m_ddys[pos - 1] * kFactors[0] + m_ddys[pos - 2] * kFactors[1]) * h +
                   (m_d4ys[pos - 1] * kFactors[2] + m_d4ys[pos - 2] * kFactors[3]) * h * h * h;
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio{(t - m_ts[pos - 1]) / h};
        return quinerpd(
            m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos],
            ratio, h
        );
    }

    [[using gnu: always_inline]]
    auto derivative(param_type t, unsigned int order) const noexcept(!BASJOO_CHECK_PARAMS)
        -> value_type {
#if BASJOO_CHECK_PARAMS == 1
        if (order < 1 || order > 5) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument error! The PiecewiseLinearFunction only has 1st, 2nd, 3rd, "
                    "4th "
                    "order derivatives: order = {0:d}.",
                    order
                )
            );
        }
#endif
        if (m_periodic && (t < m_ts.front() || t > m_ts.back())) [[unlikely]] {
            t = wrapPeriodic(t, m_ts.front(), m_ts.back());
        }
        value_type result;
        switch (order) {
        case 1:
            result = derivative(t);
            break;
        case 2:
            result = derivative2(t);
            break;
        case 3:
            result = derivative3(t);
            break;
        case 4:
            result = derivative4(t);
            break;
        case 5:
            result = derivative5(t);
            break;
        [[unlikely]] default:
            std::unreachable();
        }
        return result;
    }

    [[using gnu: pure]]
    auto integral(param_type lower_bound, param_type upper_bound) const noexcept -> value_type {
        if (m_periodic) [[unlikely]] {
            return periodicAccum(upper_bound) - periodicAccum(lower_bound);
        }
        return integralImpl(lower_bound, upper_bound);
    }

    [[using gnu: pure, always_inline]]
    auto minT() const noexcept -> param_type {
        return m_ts.front();
    }

    [[using gnu: pure, always_inline]]
    auto maxT() const noexcept -> param_type {
        return m_ts.back();
    }

    [[using gnu: pure]]
    auto minY() const noexcept -> T
        requires std::floating_point<value_type>
    {
        size_type pos = std::ranges::min_element(m_ys) - m_ys.cbegin();
        param_type h, ratio;
        value_type derivative, derivative2;
        if (pos == 0) {
            h = m_ts[1] - m_ts[0];
            derivative =
                quinerpd(m_ys[0], m_ys[1], m_ddys[0], m_ddys[1], m_d4ys[0], m_d4ys[1], 0.0, h);
            if (derivative < 0.0) {
                pos += 1;
            } else if (m_periodic) {
                pos = m_ts.size() - 1;
            } else {
                return m_ys[0];
            }
        } else if (pos == m_ts.size() - 1) {
            h = m_ts[pos] - m_ts[pos - 1];
            derivative = quinerpd(
                m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1],
                m_d4ys[pos], 1.0, h
            );
            if (derivative < 0.0) {
                if (m_periodic) {
                    pos = 1;
                } else {
                    return m_ys[pos];
                }
            }
        } else {
            h = m_ts[pos + 1] - m_ts[pos];
            derivative = quinerpd(
                m_ys[pos], m_ys[pos + 1], m_ddys[pos], m_ddys[pos + 1], m_d4ys[pos],
                m_d4ys[pos + 1], 0.0, h
            );
            if (derivative < 0.0) {
                pos += 1;
            }
        }
        h = m_ts[pos] - m_ts[pos - 1];
        ratio = 0.5;
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            derivative = quinerpd(
                m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1],
                m_d4ys[pos], ratio, h
            );
            derivative2 =
                cuberp(m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos], ratio, h);
            ratio -= derivative / (derivative2 * h);
        }
        return quinerp(
            m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos],
            ratio, h
        );
    }

    [[using gnu: pure]]
    auto maxY() const noexcept -> T
        requires std::floating_point<value_type>
    {
        size_type pos = std::ranges::max_element(m_ys) - m_ys.cbegin();
        param_type h, ratio;
        value_type derivative, derivative2;
        if (pos == 0) {
            h = m_ts[1] - m_ts[0];
            derivative =
                quinerpd(m_ys[0], m_ys[1], m_ddys[0], m_ddys[1], m_d4ys[0], m_d4ys[1], 0.0, h);
            if (derivative > 0.0) {
                pos += 1;
            } else if (m_periodic) {
                pos = m_ts.size() - 1;
            } else {
                return m_ys[0];
            }
        } else if (pos == m_ts.size() - 1) {
            h = m_ts[pos] - m_ts[pos - 1];
            derivative = quinerpd(
                m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1],
                m_d4ys[pos], 1.0, h
            );
            if (derivative > 0.0) {
                if (m_periodic) {
                    pos = 1;
                } else {
                    return m_ys[pos];
                }
            }
        } else {
            h = m_ts[pos + 1] - m_ts[pos];
            derivative = quinerpd(
                m_ys[pos], m_ys[pos + 1], m_ddys[pos], m_ddys[pos + 1], m_d4ys[pos],
                m_d4ys[pos + 1], 0.0, h
            );
            if (derivative > 0.0) {
                pos += 1;
            }
        }
        h = m_ts[pos] - m_ts[pos - 1];
        ratio = 0.5;
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            derivative = quinerpd(
                m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1],
                m_d4ys[pos], ratio, h
            );
            derivative2 =
                cuberp(m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos], ratio, h);
            ratio -= derivative / (derivative2 * h);
        }
        return quinerp(
            m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos],
            ratio, h
        );
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator()(param_type t) const noexcept -> value_type {
        return eval(t);
    }

    [[using gnu: pure, always_inline]]
    auto ts() const noexcept -> std::span<const param_type> {
        return m_ts;
    }

    [[using gnu: pure, always_inline]]
    auto ys() const noexcept -> std::span<const value_type> {
        return m_ys;
    }

    [[using gnu: pure, always_inline]]
    auto ddys() const noexcept -> std::span<const value_type> {
        return m_ddys;
    }

    [[using gnu: pure, always_inline]]
    auto d4ys() const noexcept -> std::span<const value_type> {
        return m_d4ys;
    }

  private:
    using param_allocator_type =
        typename std::allocator_traits<allocator_type>::template rebind_alloc<param_type>;

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative2(param_type t) const noexcept -> value_type {
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            return static_cast<value_type>(0.0);
        }
        if (pos == m_ts.size()) {
            return static_cast<value_type>(0.0);
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio = (t - m_ts[pos - 1]) / h;
        return cuberp(m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos], ratio, h);
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative3(param_type t) const noexcept -> value_type {
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            return static_cast<value_type>(0.0);
        }
        if (pos == m_ts.size()) {
            return static_cast<value_type>(0.0);
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio{(t - m_ts[pos - 1]) / h};
        return cuberpd(m_ddys[pos - 1], m_ddys[pos], m_d4ys[pos - 1], m_d4ys[pos], ratio, h);
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative4(param_type t) const noexcept -> value_type {
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            return static_cast<value_type>(0.0);
        }
        if (pos == m_ts.size()) {
            return static_cast<value_type>(0.0);
        }
        const param_type ratio{(t - m_ts[pos - 1]) / (m_ts[pos] - m_ts[pos - 1])};
        return lerp(m_d4ys[pos - 1], m_d4ys[pos], ratio);
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative5(param_type t) const noexcept -> value_type {
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            return static_cast<value_type>(0.0);
        }
        if (pos == m_ts.size()) {
            return static_cast<value_type>(0.0);
        }
        return (m_d4ys[pos] - m_d4ys[pos - 1]) / (m_ts[pos] - m_ts[pos - 1]);
    }

    [[using gnu: pure, always_inline]]
    auto periodicAccum(param_type t) const noexcept -> value_type {
        const param_type period{maxT() - minT()};
        const param_type cycles{std::floor((t - minT()) / period)};
        return integralImpl(minT(), maxT()) * cycles +
               integralImpl(minT(), wrapPeriodic(t, minT(), maxT()));
    }

    [[using gnu: pure]]
    auto integralImpl(param_type lower_bound, param_type upper_bound) const noexcept -> value_type {
        constexpr std::array<param_type, 2> kFactors{-(1.0 / 24.0), 1.0 / 240.0};
        int sign{1};
        if (lower_bound > upper_bound) {
            std::swap(lower_bound, upper_bound);
            sign = -1;
        }
        const size_type size{m_ts.size()};
        const size_type istart = std::ranges::lower_bound(m_ts, lower_bound) - m_ts.cbegin();
        const size_type iend = std::ranges::lower_bound(m_ts, upper_bound) - m_ts.cbegin();
        param_type h, h3;
        if (istart == size || iend == 0 || istart == iend) {
            h = upper_bound - lower_bound;
            return (eval(lower_bound) + eval(upper_bound)) * h * 0.5 * sign;
        }
        value_type result{0.0};
        h = m_ts[istart] - lower_bound;
        h3 = h * h * h;
        result += (eval(lower_bound) + m_ys[istart]) * h * 0.5 +
                  (derivative2(lower_bound) + m_ddys[istart]) * h3 * kFactors[0] +
                  (derivative4(lower_bound) + m_d4ys[istart]) * h3 * h * h * kFactors[1];
        for (size_type i{istart}; i < iend - 1; ++i) {
            h = m_ts[i + 1] - m_ts[i];
            h3 = h * h * h;
            result += (m_ys[i] + m_ys[i + 1]) * h * 0.5 +
                      (m_ddys[i] + m_ddys[i + 1]) * h3 * kFactors[0] +
                      (m_d4ys[i] + m_d4ys[i + 1]) * h3 * h * h * kFactors[1];
        }
        h = upper_bound - m_ts[iend - 1];
        h3 = h * h * h;
        result += (m_ys[iend - 1] + eval(upper_bound)) * h * 0.5 +
                  (m_ddys[iend - 1] + derivative2(upper_bound)) * h3 * kFactors[0] +
                  (m_d4ys[iend - 1] + derivative4(upper_bound)) * h3 * h * h * kFactors[1];
        result *= sign;
        return result;
    }

    friend zpp::bits::access;
    using serialize = zpp::bits::members<5>;

    std::vector<param_type, param_allocator_type> m_ts;
    std::vector<value_type, allocator_type> m_ys;
    std::vector<value_type, allocator_type> m_ddys;
    std::vector<value_type, allocator_type> m_d4ys;
    bool m_periodic{false};
};

template <Allocatory Alloc = std::allocator<float>>
using PiecewiseQuinticFunction1s = PiecewiseQuinticFunction<float, Alloc>;

template <Allocatory Alloc = std::allocator<double>>
using PiecewiseQuinticFunction1d = PiecewiseQuinticFunction<double, Alloc>;

namespace pmr {

template <GeneralArithmetic T>
using PiecewiseQuinticFunction =
    ::basjoo::math::PiecewiseQuinticFunction<T, std::pmr::polymorphic_allocator<T>>;

using PiecewiseQuinticFunction1s =
    ::basjoo::math::PiecewiseQuinticFunction<float, std::pmr::polymorphic_allocator<float>>;

using PiecewiseQuinticFunction1d =
    ::basjoo::math::PiecewiseQuinticFunction<double, std::pmr::polymorphic_allocator<double>>;

} // namespace pmr

} // namespace basjoo::math

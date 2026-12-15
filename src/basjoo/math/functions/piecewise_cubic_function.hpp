/**
 * @file piecewise_cubic_function.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-08-15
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
#include <cstdint>
#include <format>
#include <memory>
#include <memory_resource>
#include <ranges>
#include <span>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/cubic_interpolation.hpp"
#include "basjoo/math/dense/dense_formatter.hpp"
#include "basjoo/math/dense/detail/dense_degenerate_trait.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/functions/boundary_mode.hpp"
#include "basjoo/math/sparse/band_dcmp.hpp"
#include "basjoo/math/sparse/band_matrix.hpp"
#include "basjoo/math/sparse/cyclic_band_dcmp.hpp"
#include "basjoo/math/sparse/cyclic_band_matrix.hpp"
#include "basjoo/math/utils.hpp"

namespace basjoo::math {

// The knots live inline when N is fixed, and in buffers on Alloc otherwise. A function moved from
// can only be assigned to or destroyed, unless N is fixed. With a fixed N, the constructors also
// build the band matrix and its decomposition on the stack, about 6 N param_type values.
// T has a fixed size, so that arithmetic on it allocates nothing.
template <
    GeneralArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires std::is_nothrow_copy_constructible_v<T> && (N == std::dynamic_extent || N >= 2)
class PiecewiseCubicFunction final {
  public:
    using value_type = T;
    using param_type = detail::DenseDegenerateTraitT<value_type>;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    static constexpr param_type kDuplicateCriterion{1E-8};

    PiecewiseCubicFunction() = default;
    PiecewiseCubicFunction(const PiecewiseCubicFunction& other) = default;
    auto operator=(const PiecewiseCubicFunction& other) -> PiecewiseCubicFunction& = default;
    PiecewiseCubicFunction(PiecewiseCubicFunction&& other) = default;
    auto operator=(PiecewiseCubicFunction&& other) -> PiecewiseCubicFunction& = default;
    ~PiecewiseCubicFunction() = default;

    [[using gnu: always_inline]]
    explicit PiecewiseCubicFunction(const allocator_type& alloc) noexcept
        : m_ts(::basjoo::common::createArray<param_type, N, param_allocator_type>(alloc)),
          m_ys(::basjoo::common::createArray<value_type, N>(alloc)),
          m_ddys(::basjoo::common::createArray<value_type, N>(alloc)) {}

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N != std::dynamic_extent) {
            return allocator_type{};
        } else {
            return m_ys.get_allocator();
        }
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
    explicit PiecewiseCubicFunction(R0&& ts, R1&& ys, const allocator_type& alloc = {})
        : PiecewiseCubicFunction(
              ts, ys, BoundaryMode<value_type>{2, value_type{0.0}},
              BoundaryMode<value_type>{2, value_type{0.0}}, alloc
          ) {}

    template <
        std::ranges::input_range R0 = std::initializer_list<param_type>,
        std::ranges::input_range R1 = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R0>, param_type> &&
                     std::same_as<std::ranges::range_value_t<R1>, value_type>
    [[using gnu: ]]
    explicit PiecewiseCubicFunction(
        R0&& ts, R1&& ys, BoundaryMode<value_type> b0, BoundaryMode<value_type> bf,
        const allocator_type& alloc = {}
    )
        : m_ts(
              ::basjoo::common::createArray<param_type, N, param_allocator_type>(
                  std::from_range, ts, alloc
              )
          ),
          m_ys(::basjoo::common::createArray<value_type, N>(std::from_range, ys, alloc)),
          m_ddys(::basjoo::common::createArray<value_type, N>(std::ranges::size(ts), {}, alloc)) {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N != std::dynamic_extent) {
            if (std::ranges::size(ts) != N || std::ranges::size(ys) != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! sizes of ts, ys must equal N = {0:d}: "
                        "ts.size() = {1:d} while ys.size() = {2:d}",
                        N, std::ranges::size(ts), std::ranges::size(ys)
                    )
                );
            }
        }
        if (m_ts.size() < 2 || m_ys.size() < 2) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! sizes of ts, ys must be at least 2: ts.size() "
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

        if (b0.order == 0 || b0.order > 2) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be 1, 2, 3: "
                    "b0.order = {0:d}.",
                    b0.order
                )
            );
        }
        if (bf.order == 0 || bf.order > 2) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument detected! The derivative order of b0 can only be 1, 2, 3: "
                    "bf.order = {0:d}.",
                    bf.order
                )
            );
        }
#endif
        using matrix_type = BandMatrix<param_type, size_type, N, N, 3, param_allocator_type>;
        const size_type size{m_ts.size()};
        auto hs{::basjoo::common::createArray<param_type, kNumSegments, param_allocator_type>(
            size - 1, {}, get_allocator()
        )};
        auto ds{
            ::basjoo::common::createArray<value_type, kNumSegments>(size - 1, {}, get_allocator())
        };
        matrix_type A(size, size, get_allocator());

        // The right-hand side is assembled in m_ddys, where it is solved for. Row i of A is
        // hs[i - 1], 2 (hs[i - 1] + hs[i]), hs[i], and column i reads the same.
        hs[0] = m_ts[1] - m_ts[0];
        ds[0] = (m_ys[1] - m_ys[0]) / hs[0];
        for (size_type i{1}; i < size - 1; i++) {
            hs[i] = m_ts[i + 1] - m_ts[i];
            ds[i] = (m_ys[i + 1] - m_ys[i]) / hs[i];
            const auto a{A.col(i)};
            a[0] = hs[i - 1];
            a[1] = (hs[i] + hs[i - 1]) * 2.0;
            a[2] = hs[i];
            m_ddys[i] = (ds[i] - ds[i - 1]) * 6.0;
        }
        A.updateCoeff(1, 0, hs[0]);
        A.updateCoeff(size - 2, size - 1, hs[size - 2]);

        // Rows 0 and size - 1 are the boundary conditions.
        A.updateCoeff(0, 0, 1.0);
        if (b0.order == 2) {
            A.updateCoeff(0, 1, 0.0);
            m_ddys[0] = b0.derivative;
        } else {
            A.updateCoeff(0, 1, 0.5);
            m_ddys[0] = (ds[0] - b0.derivative) * 3.0 / hs[0];
        }
        A.updateCoeff(size - 1, size - 1, 1.0);
        if (bf.order == 2) {
            A.updateCoeff(size - 1, size - 2, 0.0);
            m_ddys[size - 1] = bf.derivative;
        } else {
            A.updateCoeff(size - 1, size - 2, 0.5);
            m_ddys[size - 1] = (bf.derivative - ds[size - 2]) * 3.0 / hs[size - 2];
        }

        m_ddys = BandDcmp<matrix_type>(std::move(A)).solve(std::move(m_ddys));
    }

    template <
        std::ranges::input_range R0 = std::initializer_list<param_type>,
        std::ranges::input_range R1 = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R0>, param_type> &&
                     std::same_as<std::ranges::range_value_t<R1>, value_type> &&
                     (N == std::dynamic_extent || N >= 3)
    [[using gnu: ]] explicit PiecewiseCubicFunction(
        [[maybe_unused]] periodic_tag tag, R0&& ts, R1&& ys, const allocator_type& alloc = {}
    )
        : m_ts(
              ::basjoo::common::createArray<param_type, N, param_allocator_type>(
                  std::from_range, ts, alloc
              )
          ),
          m_ys(::basjoo::common::createArray<value_type, N>(std::from_range, ys, alloc)),
          m_ddys(::basjoo::common::createArray<value_type, N>(std::ranges::size(ts), {}, alloc)),
          m_periodic{true} {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N != std::dynamic_extent) {
            if (std::ranges::size(ts) != N || std::ranges::size(ys) != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! sizes of ts, ys must equal N = {0:d}: "
                        "ts.size() = {1:d} while ys.size() = {2:d}",
                        N, std::ranges::size(ts), std::ranges::size(ys)
                    )
                );
            }
        }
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
        using matrix_type = CyclicBandMatrix<
            param_type, size_type, kNumSegments, kNumSegments, 3, param_allocator_type>;
        const std::size_t size{m_ts.size() - 1};
        auto hs{::basjoo::common::createArray<param_type, kNumSegments, param_allocator_type>(
            size, {}, get_allocator()
        )};
        auto ds{::basjoo::common::createArray<value_type, kNumSegments>(size, {}, get_allocator())};
        matrix_type A(size, size, get_allocator());

        // The right-hand side is assembled in the first size elements of m_ddys and solved for
        // without the last one, which then repeats the first. Row i of A is hs[i - 1],
        // 2 (hs[i - 1] + hs[i]), hs[i], and column i reads the same, wrapping around.
        for (std::size_t i{0}; i < size; i++) {
            hs[i] = m_ts[i + 1] - m_ts[i];
            ds[i] = (m_ys[i + 1] - m_ys[i]) / hs[i];
        }
        for (std::size_t i{0}; i < size; i++) {
            const std::size_t im{i == 0 ? size - 1 : i - 1};
            const auto a{A.col(i)};
            a[0] = hs[im];
            a[1] = (hs[i] + hs[im]) * 2.0;
            a[2] = hs[i];
            m_ddys[i] = (ds[i] - ds[im]) * 6.0;
        }

        if constexpr (N == std::dynamic_extent) {
            m_ddys.pop_back();
            m_ddys = CyclicBandDcmp<matrix_type>(std::move(A)).solve(std::move(m_ddys));
            m_ddys.push_back(m_ddys[0]);
        } else {
            // An array keeps its last element: the system is solved in a copy of the others.
            std::array<value_type, kNumSegments> b{};
            std::ranges::copy_n(m_ddys.cbegin(), kNumSegments, b.begin());
            b = CyclicBandDcmp<matrix_type>(std::move(A)).solve(std::move(b));
            std::ranges::copy(b, m_ddys.begin());
            m_ddys[kNumSegments] = m_ddys[0];
        }
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto eval(param_type t) const noexcept -> value_type {
        constexpr std::array<param_type, 2> kFactors{-(1.0 / 3.0), -(1.0 / 6.0)};
        if (m_periodic && (t < m_ts.front() || t > m_ts.back())) [[unlikely]] {
            t = wrapPeriodic(t, m_ts.front(), m_ts.back());
        }
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            const param_type h{m_ts[1] - m_ts[0]};
            const param_type ratio{(t - m_ts[0]) / h};
            return lerp(m_ys[0], m_ys[1], ratio) +
                   (m_ddys[0] * kFactors[0] + m_ddys[1] * kFactors[1]) * (t - m_ts[0]) * h;
        }
        if (pos == m_ts.size()) {
            const param_type h{m_ts[pos - 2] - m_ts[pos - 1]};
            const param_type ratio{(t - m_ts[pos - 1]) / h};
            return lerp(m_ys[pos - 1], m_ys[pos - 2], ratio) +
                   (m_ddys[pos - 1] * kFactors[0] + m_ddys[pos - 2] * kFactors[1]) *
                       (t - m_ts[pos - 1]) * h;
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio{(t - m_ts[pos - 1]) / (m_ts[pos] - m_ts[pos - 1])};
        return cuberp(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative(param_type t) const noexcept -> value_type {
        constexpr std::array<param_type, 2> kFactors{-(1.0 / 3.0), -(1.0 / 6.0)};
        if (m_periodic && (t < m_ts.front() || t > m_ts.back())) [[unlikely]] {
            t = wrapPeriodic(t, m_ts.front(), m_ts.back());
        }
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            const param_type h{m_ts[1] - m_ts[0]};
            return (m_ys[1] - m_ys[0]) / h +
                   (m_ddys[0] * kFactors[0] + m_ddys[1] * kFactors[1]) * h;
        }
        if (pos == m_ts.size()) {
            const param_type h{m_ts[pos - 2] - m_ts[pos - 1]};
            return (m_ys[pos - 2] - m_ys[pos - 1]) / h +
                   (m_ddys[pos - 1] * kFactors[0] + m_ddys[pos - 2] * kFactors[1]) * h;
        }
        const param_type h{m_ts[pos] - m_ts[pos - 1]};
        const param_type ratio{(t - m_ts[pos - 1]) / h};
        return cuberpd(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
    }

    [[using gnu: always_inline]]
    auto derivative(param_type t, unsigned int order) const noexcept(!BASJOO_CHECK_PARAMS)
        -> value_type {
#if BASJOO_CHECK_PARAMS == 1
        if (order < 1 || order > 3) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid argument error! The PiecewiseCubicFunction only has 1, 2, 3 order "
                    "derivatives: order = {0:d}.",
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
    auto minY() const noexcept -> value_type
        requires std::floating_point<value_type>
    {
        size_type pos = std::ranges::min_element(m_ys) - m_ys.cbegin();
        param_type h, ratio;
        value_type derivative, derivative2;
        if (pos == 0) {
            h = m_ts[1] - m_ts[0];
            derivative = cuberpd(m_ys[0], m_ys[1], m_ddys[0], m_ddys[1], 0.0, h);
            if (derivative < 0.0) {
                pos += 1;
            } else if (m_periodic) {
                pos = m_ts.size() - 1;
            } else {
                return m_ys[0];
            }
        } else if (pos == m_ts.size() - 1) {
            h = m_ts[pos] - m_ts[pos - 1];
            derivative = cuberpd(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], 1.0, h);
            if (derivative < 0.0) {
                if (m_periodic) {
                    pos = 1;
                } else {
                    return m_ys[pos];
                }
            }
        } else {
            h = m_ts[pos + 1] - m_ts[pos];
            derivative = cuberpd(m_ys[pos], m_ys[pos + 1], m_ddys[pos], m_ddys[pos + 1], 0.0, h);
            if (derivative < 0.0) {
                pos += 1;
            }
        }
        h = m_ts[pos] - m_ts[pos - 1];
        ratio = 0.5;
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            derivative = cuberpd(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
            derivative2 = lerp(m_ddys[pos - 1], m_ddys[pos], ratio);
            ratio -= derivative / (derivative2 * h);
        }
        return cuberp(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
    }

    [[using gnu: pure]]
    auto maxY() const noexcept -> value_type
        requires std::floating_point<value_type>
    {
        size_type pos = std::ranges::max_element(m_ys) - m_ys.cbegin();
        param_type h, ratio;
        value_type derivative, derivative2;
        if (pos == 0) {
            h = m_ts[1] - m_ts[0];
            derivative = cuberpd(m_ys[0], m_ys[1], m_ddys[0], m_ddys[1], 0.0, h);
            if (derivative > 0.0) {
                pos += 1;
            } else if (m_periodic) {
                pos = m_ts.size() - 1;
            } else {
                return m_ys[0];
            }
        } else if (pos == m_ts.size() - 1) {
            h = m_ts[pos] - m_ts[pos - 1];
            derivative = cuberpd(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], 1.0, h);
            if (derivative > 0.0) {
                if (m_periodic) {
                    pos = 1;
                } else {
                    return m_ys[pos];
                }
            }
        } else {
            h = m_ts[pos + 1] - m_ts[pos];
            derivative = cuberpd(m_ys[pos], m_ys[pos + 1], m_ddys[pos], m_ddys[pos + 1], 0.0, h);
            if (derivative > 0.0) {
                pos += 1;
            }
        }
        h = m_ts[pos] - m_ts[pos - 1];
        ratio = 0.5;
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            derivative = cuberpd(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
            derivative2 = lerp(m_ddys[pos - 1], m_ddys[pos], ratio);
            ratio -= derivative / (derivative2 * h);
        }
        return cuberp(m_ys[pos - 1], m_ys[pos], m_ddys[pos - 1], m_ddys[pos], ratio, h);
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator()(param_type t) const noexcept -> value_type {
        return eval(t);
    }

    [[using gnu: pure, always_inline]]
    auto ts() const noexcept -> std::span<const param_type, N> {
        return m_ts;
    }

    [[using gnu: pure, always_inline]]
    auto ys() const noexcept -> std::span<const value_type, N> {
        return m_ys;
    }

    [[using gnu: pure, always_inline]]
    auto ddys() const noexcept -> std::span<const value_type, N> {
        return m_ddys;
    }

  private:
    using param_allocator_type =
        typename std::allocator_traits<allocator_type>::template rebind_alloc<param_type>;

    // The segments between the knots, also the unknowns of the periodic system.
    static constexpr std::size_t kNumSegments{
        N == std::dynamic_extent ? std::dynamic_extent : N - 1
    };

    [[using gnu: pure, flatten, leaf, hot]]
    auto derivative2(param_type t) const noexcept -> value_type {
        const size_type pos = nearestUpperElement(m_ts, t) - m_ts.cbegin();
        if (pos == 0) {
            return static_cast<value_type>(0.0);
        }
        if (pos == m_ts.size()) {
            return static_cast<value_type>(0.0);
        }
        const param_type ratio = (t - m_ts[pos - 1]) / (m_ts[pos] - m_ts[pos - 1]);
        return lerp(m_ddys[pos - 1], m_ddys[pos], ratio);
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
        return (m_ddys[pos] - m_ddys[pos - 1]) / (m_ts[pos] - m_ts[pos - 1]);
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
        constexpr param_type kFactor{-(1.0 / 24.0)};
        int sign = 1;
        if (lower_bound > upper_bound) {
            std::swap(lower_bound, upper_bound);
            sign = -1;
        }
        const size_type size{m_ts.size()};
        const size_type istart = std::ranges::lower_bound(m_ts, lower_bound) - m_ts.cbegin();
        const size_type iend = std::ranges::lower_bound(m_ts, upper_bound) - m_ts.cbegin();
        // Each piece lies in one segment, where the corrected trapezoid is exact, or on a ray past
        // either end, where the function is linear and y'' is 0.
        param_type h{upper_bound - lower_bound};
        if (istart == size || iend == 0) {
            return (eval(lower_bound) + eval(upper_bound)) * h * 0.5 * sign;
        }
        if (istart == iend) {
            return ((eval(lower_bound) + eval(upper_bound)) * h * 0.5 +
                    (derivative2(lower_bound) + derivative2(upper_bound)) * h * h * h * kFactor) *
                   sign;
        }
        const value_type ddy_first{istart == 0 ? static_cast<value_type>(0.0) : m_ddys[istart]};
        const value_type ddy_last{iend == size ? static_cast<value_type>(0.0) : m_ddys[iend - 1]};
        value_type result{0.0};
        h = m_ts[istart] - lower_bound;
        result += (eval(lower_bound) + m_ys[istart]) * h * 0.5 +
                  (derivative2(lower_bound) + ddy_first) * h * h * h * kFactor;
        for (size_type i{istart}; i < iend - 1; ++i) {
            h = m_ts[i + 1] - m_ts[i];
            result += (m_ys[i] + m_ys[i + 1]) * h * 0.5 +
                      (m_ddys[i] + m_ddys[i + 1]) * h * h * h * kFactor;
        }
        h = upper_bound - m_ts[iend - 1];
        result += (m_ys[iend - 1] + eval(upper_bound)) * h * 0.5 +
                  (ddy_last + derivative2(upper_bound)) * h * h * h * kFactor;
        result *= sign;
        return result;
    }

    friend zpp::bits::access;
    using serialize = zpp::bits::members<4>;

    ::basjoo::common::Array<param_type, N, param_allocator_type> m_ts{};
    ::basjoo::common::Array<value_type, N, allocator_type> m_ys{};
    ::basjoo::common::Array<value_type, N, allocator_type> m_ddys{};
    bool m_periodic{false};
};

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<float>>
using PiecewiseCubicFunction1s = PiecewiseCubicFunction<float, N, Alloc>;

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<double>>
using PiecewiseCubicFunction1d = PiecewiseCubicFunction<double, N, Alloc>;

namespace pmr {

template <GeneralArithmetic T>
using PiecewiseCubicFunction = ::basjoo::math::PiecewiseCubicFunction<
    T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

using PiecewiseCubicFunction1s = ::basjoo::math::PiecewiseCubicFunction<
    float, std::dynamic_extent, std::pmr::polymorphic_allocator<float>>;

using PiecewiseCubicFunction1d = ::basjoo::math::PiecewiseCubicFunction<
    double, std::dynamic_extent, std::pmr::polymorphic_allocator<double>>;

} // namespace pmr

} // namespace basjoo::math

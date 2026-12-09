/**
 * @file chebyshev.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-02-06
 *
 * @copyright Copyright (c) 2024 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <format>
#include <limits>
#include <memory_resource>
#include <numbers>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/common/aligned_allocator.hpp"
#include "basjoo/math/concepts.hpp"

namespace basjoo::math {

// N is the number of coefficients: they live inline when N is fixed, and in a buffer on Alloc,
// sized at construction, when N is std::dynamic_extent.
template <
    std::floating_point Scalar = double, std::size_t N = std::dynamic_extent,
    Allocatory Alloc = ::basjoo::common::AlignedAllocator<Scalar>>
    requires(N >= 2)
class Chebyshev final {
  public:
    using value_type = Scalar;
    using size_type = std::size_t;
    using allocator_type = Alloc;
    using storage_type = std::conditional_t<
        N == std::dynamic_extent, std::vector<value_type, allocator_type>,
        std::array<value_type, N>>;

    Chebyshev() noexcept = default;
    Chebyshev(const Chebyshev&) noexcept = default;
    auto operator=(const Chebyshev&) noexcept -> Chebyshev& = default;
    Chebyshev(Chebyshev&&) noexcept = default;
    auto operator=(Chebyshev&&) noexcept -> Chebyshev& = default;
    ~Chebyshev() noexcept = default;

    [[using gnu: always_inline]]
    explicit Chebyshev([[maybe_unused]] const allocator_type& alloc) noexcept
        requires(N != std::dynamic_extent)
    {}

    [[using gnu: always_inline]]
    explicit Chebyshev(const allocator_type& alloc) noexcept
        requires(N == std::dynamic_extent)
        : m_coeffs(alloc) {}

    // n is the number of coefficients, which must be N when N is fixed.
    explicit Chebyshev(
        size_type n, std::regular_invocable<value_type> auto&& func, value_type lower_bound,
        value_type upper_bound, value_type abs_tol = 1E-8, const allocator_type& alloc = {}
    ) noexcept(N != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        requires std::convertible_to<std::invoke_result_t<decltype(func), value_type>, value_type>
        : m_coeffs(coeffsOf(n, alloc)), m_lower_bound{lower_bound}, m_upper_bound{upper_bound} {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N == std::dynamic_extent) {
            if (n < 2) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::Chebyshev::Chebyshev() "
                        "requires at least 2 coefficients: n == {0:d}.",
                        n
                    )
                );
            }
        } else {
            if (n != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::Chebyshev::Chebyshev() "
                        "requires n == N for a fixed N: n == {0:d} while N == {1:d}.",
                        n, N
                    )
                );
            }
        }
#endif
        constexpr value_type kPi{std::numbers::pi_v<value_type>};
        constexpr value_type kHalf{static_cast<value_type>(0.5)};
        const size_type num_coeffs{size()};
        const value_type num_knots{static_cast<value_type>(num_coeffs)};
        const value_type factor{static_cast<value_type>(2.0) / num_knots};
        const value_type middle{(m_upper_bound + m_lower_bound) * kHalf};
        const value_type radius{(m_upper_bound - m_lower_bound) * kHalf};

        storage_type func_knots{coeffsOf(num_coeffs, get_allocator())};
        for (size_type i{0}; i < num_coeffs; ++i) {
            func_knots[i] = func(
                middle + radius * std::cos(kPi * (static_cast<value_type>(i) + kHalf) / num_knots)
            );
        }

        for (size_type i{0}; i < num_coeffs; ++i) {
            m_coeffs[i] = static_cast<value_type>(0.0);
            for (size_type j{0}; j < num_coeffs; ++j) {
                m_coeffs[i] += func_knots[j] * std::cos(
                                                   kPi * static_cast<value_type>(i) *
                                                   (static_cast<value_type>(j) + kHalf) / num_knots
                                               );
            }
            m_coeffs[i] *= factor;
        }

        truncate(abs_tol);
    }

    explicit Chebyshev(
        std::regular_invocable<value_type> auto&& func, value_type lower_bound,
        value_type upper_bound, value_type abs_tol = 1E-8
    ) noexcept
        requires(N != std::dynamic_extent) &&
                std::convertible_to<std::invoke_result_t<decltype(func), value_type>, value_type>
        : Chebyshev(N, std::forward<decltype(func)>(func), lower_bound, upper_bound, abs_tol) {}

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_coeffs.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    [[using gnu: always_inline]]
    auto truncate(value_type abs_tol) noexcept -> void {
        m_num_trunc = size();
        while (m_num_trunc > 1 && std::abs(m_coeffs[m_num_trunc - 1]) < abs_tol) {
            --m_num_trunc;
        }
        return;
    }

    // A dynamic N reallocates the storage to n coefficients: zeros are appended, or the trailing
    // coefficients dropped and num_trunc() capped at n. A fixed N only checks that n is N.
    [[using gnu: always_inline]]
    auto resize([[maybe_unused]] size_type n) noexcept(
        N != std::dynamic_extent && !BASJOO_CHECK_PARAMS
    ) -> void {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N == std::dynamic_extent) {
            if (n < 2) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::Chebyshev::resize() requires "
                        "at least 2 coefficients: n == {0:d}.",
                        n
                    )
                );
            }
        } else {
            if (n != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::math::Chebyshev::resize() requires "
                        "n == N for a fixed N: n == {0:d} while N == {1:d}.",
                        n, N
                    )
                );
            }
        }
#endif
        if constexpr (N == std::dynamic_extent) {
            m_coeffs.resize(n);
            m_coeffs.shrink_to_fit();
            m_num_trunc = std::min(m_num_trunc, n);
        }
        return;
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto size() const noexcept -> size_type {
        return m_coeffs.size();
    }

    [[using gnu: pure, always_inline, leaf]]
    auto num_trunc() const noexcept -> size_type {
        return m_num_trunc;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto coeff(size_type i) const noexcept -> value_type {
        return m_coeffs[i];
    }

    [[using gnu: pure, always_inline, leaf]]
    auto coeffs() const noexcept -> std::span<const value_type, N> {
        return m_coeffs;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto lower_bound() const noexcept -> value_type {
        return m_lower_bound;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto upper_bound() const noexcept -> value_type {
        return m_upper_bound;
    }

    [[using gnu: always_inline]]
    auto eval(value_type t) const noexcept(!BASJOO_CHECK_PARAMS) -> value_type {
        return eval(t, m_num_trunc);
    }

    [[using gnu: flatten, leaf, hot]]
    auto eval(value_type t, size_type num_trunc) const noexcept(!BASJOO_CHECK_PARAMS)
        -> value_type {
#if BASJOO_CHECK_PARAMS == 1
        if (num_trunc < 1 || num_trunc > size()) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::Chebyshev::eval() requires 1 <= "
                    "num_trunc <= size(): num_trunc == {0:d} while size() == {1:d}.",
                    num_trunc, size()
                )
            );
        }
#endif
        if ((t - m_lower_bound) * (t - m_upper_bound) > static_cast<value_type>(0.0)) {
            return std::numeric_limits<value_type>::quiet_NaN();
        }

        const value_type y{
            (t * static_cast<value_type>(2.0) - m_lower_bound - m_upper_bound) /
            (m_upper_bound - m_lower_bound)
        };
        const value_type y2{y * static_cast<value_type>(2.0)};
        value_type d{0.0}, dd{0.0};
        for (size_type i{num_trunc}; i-- > 1;) {
            const value_type sv{d};
            d = y2 * d - dd + m_coeffs[i];
            dd = sv;
        }

        return y * d - dd + static_cast<value_type>(0.5) * m_coeffs[0];
    }

    [[using gnu: always_inline, hot]]
    auto operator()(value_type t) const noexcept(!BASJOO_CHECK_PARAMS) -> value_type {
        return eval(t);
    }

    [[using gnu: always_inline, hot]]
    auto operator()(value_type t, size_type num_trunc) const noexcept(!BASJOO_CHECK_PARAMS)
        -> value_type {
        return eval(t, num_trunc);
    }

    auto derivative() const noexcept(N != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        -> Chebyshev {
#if BASJOO_CHECK_PARAMS == 1
        if (m_num_trunc < 1) [[unlikely]] {
            throw std::invalid_argument(
                "Invalid arguments detected! basjoo::math::Chebyshev::derivative() requires "
                "num_trunc() >= 1: the Chebyshev is default-constructed."
            );
        }
#endif
        const value_type factor{static_cast<value_type>(2.0) / (m_upper_bound - m_lower_bound)};
        Chebyshev derivative{get_allocator()};
        derivative.resize(size());
        derivative.m_lower_bound = m_lower_bound;
        derivative.m_upper_bound = m_upper_bound;
        derivative.m_num_trunc = m_num_trunc;

        // The derivative of a constant is zero.
        if (m_num_trunc <= 1) {
            return derivative;
        }

        derivative.m_coeffs[m_num_trunc - 1] = static_cast<value_type>(0.0);
        derivative.m_coeffs[m_num_trunc - 2] = m_coeffs[m_num_trunc - 1] *
                                               static_cast<value_type>(m_num_trunc - 1) *
                                               static_cast<value_type>(2.0);
        for (size_type i{m_num_trunc - 1}; i-- > 1;) {
            derivative.m_coeffs[i - 1] =
                derivative.m_coeffs[i + 1] +
                m_coeffs[i] * static_cast<value_type>(i) * static_cast<value_type>(2.0);
        }
        for (value_type& coeff : derivative.m_coeffs) {
            coeff *= factor;
        }

        return derivative;
    }

    auto integral() const noexcept(N != std::dynamic_extent && !BASJOO_CHECK_PARAMS) -> Chebyshev {
#if BASJOO_CHECK_PARAMS == 1
        if (m_num_trunc < 1) [[unlikely]] {
            throw std::invalid_argument(
                "Invalid arguments detected! basjoo::math::Chebyshev::integral() requires "
                "num_trunc() >= 1: the Chebyshev is default-constructed."
            );
        }
#endif
        const value_type factor{(m_upper_bound - m_lower_bound) * static_cast<value_type>(0.25)};
        Chebyshev integral{get_allocator()};
        integral.resize(size());
        integral.m_lower_bound = m_lower_bound;
        integral.m_upper_bound = m_upper_bound;
        // The integral of a constant is a line, which takes two terms.
        const size_type num_trunc{std::max<size_type>(m_num_trunc, 2)};
        integral.m_num_trunc = num_trunc;

        value_type sum{0.0}, sign{1.0};
        for (size_type i{1}; i < num_trunc - 1; ++i) {
            integral.m_coeffs[i] =
                factor * (m_coeffs[i - 1] - m_coeffs[i + 1]) / static_cast<value_type>(i);
            sum += sign * integral.m_coeffs[i];
            sign = -sign;
        }
        integral.m_coeffs[num_trunc - 1] =
            factor * m_coeffs[num_trunc - 2] / static_cast<value_type>(num_trunc - 1);
        sum += sign * integral.m_coeffs[num_trunc - 1];
        integral.m_coeffs[0] = sum * static_cast<value_type>(2.0);

        return integral;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<4>;

    // The storage of n zero coefficients, on alloc for a dynamic N. It initializes m_coeffs rather
    // than being assigned to it: a polymorphic_allocator does not propagate on move assignment, so
    // an assigned vector would keep the default resource.
    [[using gnu: always_inline]]
    static auto coeffsOf([[maybe_unused]] size_type n, [[maybe_unused]] const allocator_type& alloc)
        -> storage_type {
        if constexpr (N == std::dynamic_extent) {
            return storage_type(n, static_cast<value_type>(0.0), alloc);
        } else {
            return storage_type{};
        }
    }

    storage_type m_coeffs{};
    value_type m_lower_bound{0.0}, m_upper_bound{1.0};
    size_type m_num_trunc{0};
};

namespace pmr {

template <std::floating_point Scalar = double>
using Chebyshev =
    ::basjoo::math::Chebyshev<Scalar, std::dynamic_extent, std::pmr::polymorphic_allocator<Scalar>>;

} // namespace pmr

} // namespace basjoo::math

/**
 * @file quadratic_mdfunction.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-09-07
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/detail/dense_generate_trait.hpp"
#include "basjoo/math/dense/matrix.hpp"

namespace basjoo::math {

template <VecArithmetic T>
class QuadraticMdFunction final {
  public:
    using param_type = T;
    using value_type = typename param_type::value_type;
    using reference = typename param_type::reference;
    using const_reference = typename param_type::const_reference;
    using pointer = typename param_type::pointer;
    using const_pointer = typename param_type::const_pointer;
    using size_type = typename param_type::size_type;
    using allocator_type = typename param_type::allocator_type;

    QuadraticMdFunction() = default;
    QuadraticMdFunction(const QuadraticMdFunction& other) = default;
    auto operator=(const QuadraticMdFunction& other) -> QuadraticMdFunction& = default;
    QuadraticMdFunction(QuadraticMdFunction&& other) = default;
    auto operator=(QuadraticMdFunction&& other) -> QuadraticMdFunction& = default;
    ~QuadraticMdFunction() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_linear_coeffs.get_allocator();
    }

    [[using gnu: always_inline]]
    explicit QuadraticMdFunction(const allocator_type& alloc) noexcept
        : m_bias{0.0}, m_linear_coeffs(alloc), m_quadratic_coeffs(alloc) {}

    [[using gnu: always_inline]]
    explicit QuadraticMdFunction(size_type num_dims, const allocator_type& alloc = {}) noexcept(
        std::is_nothrow_copy_constructible_v<param_type> && !BASJOO_CHECK_PARAMS
    )
        : m_bias{0.0}, m_linear_coeffs(num_dims, 0.0, alloc),
          m_quadratic_coeffs(num_dims, num_dims, 0.0, alloc) {}

    [[using gnu: always_inline]]
    explicit QuadraticMdFunction(
        value_type bias, param_type linear_coeffs,
        ::basjoo::math::detail::DenseGenerateTraitT<param_type> quadatic_coeffs
    ) noexcept
        : m_bias{bias}, m_linear_coeffs{std::move(linear_coeffs)},
          m_quadratic_coeffs{std::move(quadatic_coeffs)} {}

    [[using gnu: pure, always_inline]]
    auto ndims() const noexcept -> size_type {
        return static_cast<size_type>(m_linear_coeffs.extent(0));
    }

    [[using gnu: always_inline]]
    auto reshape(size_type num_dims) noexcept(
        std::is_nothrow_copy_constructible_v<param_type> && !BASJOO_CHECK_PARAMS
    ) -> void {
        m_linear_coeffs.reshape(static_cast<typename param_type::index_type>(num_dims));
        m_quadratic_coeffs.reshape(num_dims, num_dims);
        return;
    }

    [[using gnu: always_inline]]
    auto assign(size_type num_dims, const_reference value) noexcept(
        std::is_nothrow_copy_constructible_v<param_type> && !BASJOO_CHECK_PARAMS
    ) -> void {
        m_linear_coeffs.assign(num_dims, value);
        m_quadratic_coeffs.assign(num_dims, num_dims, value);
        return;
    }

    [[using gnu: pure, always_inline]]
    auto operator()(
        const param_type& x
    ) const noexcept(std::is_nothrow_copy_constructible_v<param_type>) -> value_type {
        return eval(x);
    }

    [[using gnu: pure, always_inline]]
    auto eval(const param_type& x) const noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> value_type {
        return x.dot(m_quadratic_coeffs).dot(x) * 0.5 + x.dot(m_linear_coeffs) + m_bias;
    }

    [[using gnu: pure, always_inline]]
    auto gradient(
        [[maybe_unused]] const param_type& x
    ) const noexcept(std::is_nothrow_copy_constructible_v<param_type>) -> param_type {
        return x.dot(m_quadratic_coeffs) + m_linear_coeffs;
    }

    [[using gnu: pure]]
    auto gradient([[maybe_unused]] const param_type& x, size_type idx) const noexcept
        -> value_type {
        value_type result{m_linear_coeffs[idx]};
        const size_type n{ndims()};
        for (size_type i{0}; i < n; ++i) {
            result += x[i] * m_quadratic_coeffs[i, idx];
        }
        return result;
    }

    [[using gnu: pure, always_inline]]
    auto has_extrema(
        const param_type& x, value_type tol = 1E-8
    ) const noexcept(std::is_nothrow_copy_constructible_v<param_type>) -> bool {
        const value_type rf{
            static_cast<value_type>(1.0) / std::max(std::abs(eval(x)), static_cast<value_type>(1.0))
        };
        const param_type g{gradient(x)};
        const value_type test = std::transform_reduce(
            g.data(), g.data() + g.size(), x.data(), 0.0,
            [](const value_type& a, const value_type& b) noexcept -> value_type {
                return std::max(a, b);
            },
            [rf](const value_type& a, const value_type& b) noexcept -> value_type {
                return std::abs(a) * std::max(std::abs(b), static_cast<value_type>(1.0)) * rf;
            }
        );
        return test < tol;
    }

    [[using gnu: pure, always_inline]]
    auto bias() const noexcept -> value_type {
        return m_bias;
    }

    [[using gnu: pure, always_inline]]
    auto linear_coeffs() const noexcept -> const param_type& {
        return m_linear_coeffs;
    }

    // The Hessian H of eval(x) = x^T H x / 2 + c^T x + bias, whereas quadraticCoeff() hands out the
    // coefficients of the polynomial, the diagonal of H halved.
    [[using gnu: pure, always_inline]]
    auto quadratic_coeffs() const noexcept
        -> const ::basjoo::math::detail::DenseGenerateTraitT<param_type>& {
        return m_quadratic_coeffs;
    }

    [[using gnu: always_inline]]
    auto updateBias(value_type bias) noexcept -> void {
        m_bias = bias;
        return;
    }

    [[using gnu: pure, always_inline]]
    auto linearCoeff(size_type row) const noexcept -> value_type {
        return m_linear_coeffs[row];
    }

    [[using gnu: always_inline]]
    auto updateLinearCoeff(size_type row, value_type value) noexcept -> void {
        m_linear_coeffs[row] = value;
        return;
    }

    [[using gnu: pure, always_inline]]
    auto quadraticCoeff(size_type row, size_type col) const noexcept -> value_type {
        if (row == col) {
            return m_quadratic_coeffs[row, col] * 0.5;
        }
        return m_quadratic_coeffs[row, col];
    }

    [[using gnu: always_inline]]
    auto updateQuadraticCoeff(size_type row, size_type col, value_type value) noexcept -> void {
        if (row == col) {
            m_quadratic_coeffs[row, col] = value * 2.0;
        } else {
            m_quadratic_coeffs[row, col] = value;
            m_quadratic_coeffs[col, row] = value;
        }
        return;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<3>;

    value_type m_bias;
    param_type m_linear_coeffs;
    ::basjoo::math::detail::DenseGenerateTraitT<param_type> m_quadratic_coeffs;
};

} // namespace basjoo::math

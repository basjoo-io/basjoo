/**
 * @file cvxopm/problems/boxqp_problem.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Quadratic program over a box, consumed by BoxQpSolver.
 * @version 0.1
 * @date 2026-12-09
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <format>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"

namespace basjoo::cvxopm {

/**
 * @brief Minimize f(x) = x^T H x / 2 + c^T x + b over the box lower_bounds <= x <= upper_bounds.
 *
 * The objective is a QuadraticMdFunction, whose quadratic_coeffs() is the Hessian H. Either side of
 * the box may be infinite in any component. BoxQpSolver requires H to be symmetric positive
 * definite.
 */
template <::basjoo::math::VecArithmetic ParamType, std::integral Index = int>
class BoxQpProblem final {
  public:
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;
    using size_type = typename param_type::size_type;
    using objective_type = ::basjoo::math::QuadraticMdFunction<param_type>;

    BoxQpProblem() = default;
    BoxQpProblem(const BoxQpProblem& other) = default;
    auto operator=(const BoxQpProblem& other) -> BoxQpProblem& = default;
    BoxQpProblem(BoxQpProblem&& other) = default;
    auto operator=(BoxQpProblem&& other) -> BoxQpProblem& = default;
    ~BoxQpProblem() = default;

    /**
     * @brief Builds the problem from its objective and the two sides of its box.
     *
     * Both sides need as many entries as the objective has variables, and every lower bound has to
     * lie at or below its upper bound, neither of them NaN.
     */
    BoxQpProblem(
        objective_type objective_function, param_type lower_bounds, param_type upper_bounds
    ) noexcept(!BASJOO_CHECK_PARAMS)
        : m_objective_function{std::move(objective_function)},
          m_lower_bounds{std::move(lower_bounds)}, m_upper_bounds{std::move(upper_bounds)} {
#if BASJOO_CHECK_PARAMS == 1
        const size_type num_vars{num_variables()};
        if (static_cast<size_type>(m_lower_bounds.extent(0)) != num_vars ||
            static_cast<size_type>(m_upper_bounds.extent(0)) != num_vars) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::cvxopm::BoxQpProblem requires bounds with "
                    "as many entries as the objective has variables: num_variables = {0}, "
                    "lower_bounds = {1}, upper_bounds = {2}.",
                    num_vars, m_lower_bounds.extent(0), m_upper_bounds.extent(0)
                )
            );
        }
        for (size_type i{0}; i < num_vars; ++i) {
            if (!(m_lower_bounds[i] <= m_upper_bounds[i])) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! basjoo::cvxopm::BoxQpProblem requires every "
                        "lower bound at or below its upper bound, neither NaN: lower_bounds[{0}] = "
                        "{1:f} while upper_bounds[{0}] = {2:f}.",
                        i, m_lower_bounds[i], m_upper_bounds[i]
                    )
                );
            }
        }
#endif
    }

    [[using gnu: pure, always_inline]]
    auto cost(const param_type& x) const noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> value_type {
        return m_objective_function.eval(x);
    }

    // Whether x has as many entries as the problem has variables and lies within the box, which a
    // NaN fails.
    [[using gnu: pure]]
    auto validate(const param_type& x) const noexcept -> bool {
        const size_type num_vars{num_variables()};
        if (static_cast<size_type>(x.extent(0)) != num_vars) [[unlikely]] {
            return false;
        }
        for (size_type i{0}; i < num_vars; ++i) {
            if (!(m_lower_bounds[i] <= x[i] && x[i] <= m_upper_bounds[i])) {
                return false;
            }
        }
        return true;
    }

    [[using gnu: pure, always_inline]]
    auto num_variables() const noexcept -> size_type {
        return m_objective_function.ndims();
    }

    [[using gnu: pure, always_inline]]
    auto objective_function() const noexcept -> const objective_type& {
        return m_objective_function;
    }

    [[using gnu: pure, always_inline]]
    auto lower_bounds() const noexcept -> const param_type& {
        return m_lower_bounds;
    }

    [[using gnu: pure, always_inline]]
    auto upper_bounds() const noexcept -> const param_type& {
        return m_upper_bounds;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<3>;

    objective_type m_objective_function;
    param_type m_lower_bounds;
    param_type m_upper_bounds;
};

} // namespace basjoo::cvxopm

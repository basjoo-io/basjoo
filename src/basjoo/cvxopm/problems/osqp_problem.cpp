/**
 * @file osqp_problem.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Sparse QP problem formulation consumed by OsqpSolver.
 * @version 0.1
 * @date 2026-12-03
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/problems/osqp_problem.hpp"

#include <algorithm>
#include <limits>

#include "osqp.h"

#include "basjoo/math/dense/vector.hpp"

namespace basjoo::cvxopm {

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
OsqpProblem<ParamType, Index>::OsqpProblem(const allocator_type& alloc) noexcept
    : m_objective_matrix(alloc), m_objective_vector(alloc), m_constraint_matrix(alloc),
      m_lower_bounds(alloc), m_upper_bounds(alloc) {}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
OsqpProblem<ParamType, Index>::OsqpProblem(
    size_type num_vars, size_type num_cons, const allocator_type& alloc
) noexcept
    : m_objective_matrix(num_vars, num_vars, alloc), m_objective_vector(num_vars, 0.0, alloc),
      m_constraint_matrix(num_cons, num_vars, alloc),
      m_lower_bounds(num_cons, std::numeric_limits<value_type>::lowest(), alloc),
      m_upper_bounds(num_cons, std::numeric_limits<value_type>::max(), alloc) {}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::resize(size_type num_vars, size_type num_cons) noexcept
    -> void {
    m_objective_matrix.resize(num_vars, num_vars);
    m_objective_vector.resize(num_vars, 0.0);
    m_constraint_matrix.resize(num_cons, num_vars);
    m_lower_bounds.resize(num_cons, std::numeric_limits<value_type>::lowest());
    m_upper_bounds.resize(num_cons, std::numeric_limits<value_type>::max());
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::clear() noexcept -> void {
    m_objective_matrix.clear();
    std::ranges::fill(m_objective_vector, 0.0);
    m_constraint_matrix.clear();
    std::ranges::fill(m_lower_bounds, std::numeric_limits<value_type>::lowest());
    std::ranges::fill(m_upper_bounds, std::numeric_limits<value_type>::max());
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::cost(const param_type& x) const noexcept -> value_type {
    if (static_cast<size_type>(x.extent(0)) != num_variables()) [[unlikely]] {
        return 0.0;
    }
    value_type cost{0.0};
    for (const auto& [index_pair, value] : m_objective_matrix.dictionary()) {
        const auto& [row, col] = index_pair;
        if (row != col) {
            cost += value * x[row] * x[col];
        } else {
            cost += value * x[row] * x[col] * 0.5;
        }
    }
    const size_type num_vars{num_variables()};
    for (size_type i{0}; i < num_vars; ++i) {
        cost += m_objective_vector[i] * x[i];
    }
    return cost;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::validate(const param_type& x) const noexcept -> bool {
    if (static_cast<size_type>(x.extent(0)) != num_variables()) [[unlikely]] {
        return false;
    }
    for (const auto& row_dictionary : m_constraint_matrix.row_dictionaries()) {
        value_type inner_prod{0.0};
        for (const auto& [col, value] : row_dictionary.second) {
            inner_prod += value * x[col];
        }
        if (inner_prod < m_lower_bounds[row_dictionary.first] ||
            inner_prod > m_upper_bounds[row_dictionary.first]) {
            return false;
        }
    }
    return true;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::addQuadCostTerm(
    size_type row, size_type col, value_type coeff
) noexcept -> void {
    if (row >= num_variables() || col >= num_variables() || coeff == static_cast<value_type>(0.0))
        [[unlikely]] {
        return;
    }
    if (row < col) {
        coeff += m_objective_matrix.coeff(row, col);
        m_objective_matrix.updateCoeff(row, col, coeff);
    } else if (row == col) {
        coeff *= 2.0;
        coeff += m_objective_matrix.coeff(row, col);
        m_objective_matrix.updateCoeff(row, col, coeff);
    } else {
        coeff += m_objective_matrix.coeff(col, row);
        m_objective_matrix.updateCoeff(col, row, coeff);
    }
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::updateQuadCostTerm(
    size_type row, size_type col, value_type coeff
) noexcept -> void {
    if (row >= num_variables() || col >= num_variables()) [[unlikely]] {
        return;
    }
    if (row < col) {
        m_objective_matrix.updateCoeff(row, col, coeff);
    } else if (row == col) {
        m_objective_matrix.updateCoeff(row, col, coeff * 2.0);
    } else {
        m_objective_matrix.updateCoeff(col, row, coeff);
    }
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::addLinCostTerm(size_type row, value_type coeff) noexcept
    -> void {
    if (row >= num_variables()) [[unlikely]] {
        return;
    }
    m_objective_vector[row] += coeff;
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::updateLinCostTerm(size_type row, value_type coeff) noexcept
    -> void {
    if (row >= num_variables()) [[unlikely]] {
        return;
    }
    m_objective_vector[row] = coeff;
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::addRampCostTerm(
    std::initializer_list<std::pair<const index_type, value_type>> constrain_vec, value_type offset,
    value_type linear_coeff, value_type quadratic_coeff
) noexcept -> void {
    const size_type num_vars{num_variables()}, num_cons{num_constraints()};
    m_objective_matrix.resize(num_vars + 1, num_vars + 1);
    m_objective_matrix.updateCoeff(num_vars, num_vars, quadratic_coeff * 2.0);
    m_objective_vector.push_back(linear_coeff);
    m_constraint_matrix.resize(num_cons + 2, num_vars + 1);
    m_constraint_matrix.updateRow(num_cons, {{num_vars, 1.0}});
    m_lower_bounds.push_back(0.0);
    m_upper_bounds.push_back(std::numeric_limits<value_type>::max());
    m_constraint_matrix.updateRow(num_cons + 1, constrain_vec);
    m_constraint_matrix.updateCoeff(num_cons + 1, num_vars, -1.0);
    m_lower_bounds.push_back(std::numeric_limits<value_type>::lowest());
    m_upper_bounds.push_back(offset);
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::addConstraintTerm(
    std::initializer_list<std::pair<const index_type, value_type>> constrain_vec,
    value_type lower_bound, value_type upper_bound
) noexcept -> void {
    const size_type num_cons{num_constraints()};
    m_constraint_matrix.resize(num_cons + 1, m_constraint_matrix.ncols());
    m_constraint_matrix.updateRow(num_cons, constrain_vec);
    m_lower_bounds.push_back(lower_bound);
    m_upper_bounds.push_back(upper_bound);
    return;
}

template <::basjoo::math::VecArithmetic ParamType, std::integral Index>
auto OsqpProblem<ParamType, Index>::updateConstraintTerm(
    index_type row, std::initializer_list<std::pair<const index_type, value_type>> constrain_vec,
    value_type lower_bound, value_type upper_bound
) noexcept -> void {
    if (static_cast<size_type>(row) >= num_constraints()) [[unlikely]] {
        return;
    }
    m_constraint_matrix.updateRow(row, constrain_vec);
    m_lower_bounds[row] = lower_bound;
    m_upper_bounds[row] = upper_bound;
    return;
}

template class OsqpProblem<::basjoo::math::pmr::Vector<OSQPFloat>, OSQPInt>;

} // namespace basjoo::cvxopm

/**
 * @file osqp_problem.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Sparse QP problem formulation consumed by OsqpSolver.
 * @version 0.1
 * @date 2023-10-28
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <memory_resource>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/sparse/dok_matrix.hpp"
#include "basjoo/math/sparse/lil_matrix.hpp"

namespace basjoo::cvxopm {

// Declared here and defined in osqp_problem.cpp, which instantiates
// OsqpProblem<math::pmr::Vector<OSQPFloat>, OSQPInt> only.
template <::basjoo::math::VecArithmetic ParamType, std::integral Index = int>
class OsqpProblem final {
    template <::basjoo::math::VecArithmetic, std::integral>
    friend struct OsqpSolver;

  public:
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;
    using size_type = std::size_t;
    using allocator_type = std::pmr::polymorphic_allocator<value_type>;

    OsqpProblem() noexcept = default;
    OsqpProblem(const OsqpProblem& other) noexcept = default;
    auto operator=(const OsqpProblem& other) noexcept -> OsqpProblem& = default;
    OsqpProblem(OsqpProblem&& other) noexcept = default;
    auto operator=(OsqpProblem&& other) noexcept -> OsqpProblem& = default;
    ~OsqpProblem() noexcept = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_objective_matrix.get_allocator();
    }

    [[using gnu: visibility("default")]]
    explicit OsqpProblem(const allocator_type& alloc) noexcept;

    [[using gnu: visibility("default")]]
    OsqpProblem(size_type num_vars, size_type num_cons, const allocator_type& alloc = {}) noexcept;

    [[using gnu: visibility("default")]]
    auto resize(size_type num_vars, size_type num_cons) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto clear() noexcept -> void;

    [[using gnu: pure, always_inline]]
    auto num_variables() const noexcept -> size_type {
        return m_objective_matrix.nrows();
    }

    [[using gnu: pure, always_inline]]
    auto num_constraints() const noexcept -> size_type {
        return m_constraint_matrix.nrows();
    }

    [[using gnu: pure, visibility("default")]]
    auto cost(const param_type& x) const noexcept -> value_type;

    [[using gnu: pure, visibility("default")]]
    auto validate(const param_type& x) const noexcept -> bool;

    [[using gnu: visibility("default")]]
    auto addQuadCostTerm(size_type row, size_type col, value_type coeff) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto updateQuadCostTerm(size_type row, size_type col, value_type coeff) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto addLinCostTerm(size_type row, value_type coeff) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto updateLinCostTerm(size_type row, value_type coeff) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto addRampCostTerm(
        std::initializer_list<std::pair<const index_type, value_type>> constrain_vec,
        value_type offset, value_type linear_coeff, value_type quadratic_coeff = 0.0
    ) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto addConstraintTerm(
        std::initializer_list<std::pair<const index_type, value_type>> constrain_vec,
        value_type lower_bound, value_type upper_bound
    ) noexcept -> void;

    [[using gnu: visibility("default")]]
    auto updateConstraintTerm(
        index_type row,
        std::initializer_list<std::pair<const index_type, value_type>> constrain_vec,
        value_type lower_bound, value_type upper_bound
    ) noexcept -> void;

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<5>;

    ::basjoo::math::DokMatrix<value_type, index_type, allocator_type> m_objective_matrix;
    std::vector<value_type, allocator_type> m_objective_vector;
    ::basjoo::math::LilMatrix<value_type, index_type, allocator_type> m_constraint_matrix;
    std::vector<value_type, allocator_type> m_lower_bounds;
    std::vector<value_type, allocator_type> m_upper_bounds;
};

} // namespace basjoo::cvxopm

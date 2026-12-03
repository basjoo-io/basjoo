/**
 * @file osqp_solver.h
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-10-29
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <span>
#include <utility>

#include "basjoo/cvxopm/info.hpp"
#include "basjoo/cvxopm/problems/osqp_problem.hpp"
#include "basjoo/cvxopm/result.hpp"
#include "basjoo/cvxopm/settings.hpp"
#include "basjoo/math/concepts.hpp"

namespace basjoo::cvxopm {

// Declared here and defined in osqp_solver.cpp, which instantiates
// OsqpSolver<math::pmr::Vector<OSQPFloat>, OSQPInt> only: OSQP allocates on the heap anyway.
template <::basjoo::math::VecArithmetic ParamType, std::integral Index = int>
struct OsqpSolver final {
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;

    OsqpSolver() noexcept = delete;
    OsqpSolver(const OsqpSolver& other) noexcept = delete;
    auto operator=(const OsqpSolver& other) noexcept -> OsqpSolver& = delete;
    OsqpSolver(OsqpSolver&& other) noexcept = delete;
    auto operator=(OsqpSolver&& other) noexcept -> OsqpSolver& = delete;
    ~OsqpSolver() noexcept = default;

    [[using gnu: always_inline]]
    explicit OsqpSolver(const Settings<value_type, index_type>& c_settings) noexcept
        : settings{c_settings} {}

    [[using gnu: visibility("default")]] [[nodiscard]]
    auto solve(
        const OsqpProblem<param_type, index_type>& osqp_problem, const param_type& prim_vars_0 = {},
        std::span<const value_type> dual_vars_0 = {}
    ) const -> std::pair<Result<param_type>, Info<value_type, index_type>>;

    Settings<value_type, index_type> settings;
};

} // namespace basjoo::cvxopm

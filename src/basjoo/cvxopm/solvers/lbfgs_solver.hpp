/**
 * @file lbfgs_solver.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-11-16
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

#include "basjoo/cvxopm/info.hpp"
#include "basjoo/cvxopm/problems/dense_problem.hpp"
#include "basjoo/cvxopm/result.hpp"
#include "basjoo/cvxopm/settings.hpp"
#include "basjoo/cvxopm/solvers/detail/lbfgs.hpp"
#include "basjoo/cvxopm/solvers/detail/lnsrch.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/mdfunctions/mdfunction_proxy.hpp"

namespace basjoo::cvxopm {

template <
    ::basjoo::math::VecArithmetic ParamType, std::integral Index = int,
    std::size_t N = std::dynamic_extent>
struct LbfgsSolver final {
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;
    using size_type = std::size_t;

    LbfgsSolver() noexcept = delete;
    LbfgsSolver(const LbfgsSolver& other) noexcept = delete;
    auto operator=(const LbfgsSolver& other) noexcept -> LbfgsSolver& = delete;
    LbfgsSolver(LbfgsSolver&& other) noexcept = delete;
    auto operator=(LbfgsSolver&& other) noexcept -> LbfgsSolver& = delete;
    ~LbfgsSolver() noexcept = default;

    [[using gnu: always_inline]]
    explicit LbfgsSolver(const Settings<value_type, index_type>& c_settings) noexcept
        : settings{c_settings} {}

    [[using gnu: pure]] [[nodiscard]]
    auto solve(
        const DenseProblem<param_type, index_type>& problem, const param_type& prim_vars_0 = {},
        [[maybe_unused]] std::span<const value_type> dual_vars_0 = {}
    ) const -> std::pair<Result<param_type>, Info<value_type, index_type>> {
        const ::basjoo::math::MdFunctionProxy<param_type>& objective_function{
            problem.objective_function()
        };
        const size_type num_vars{objective_function->ndims()};
        const param_type zeros(num_vars, 0.0, settings.memory_resource);

        param_type x{zeros};
        if (prim_vars_0.size() != 0) {
            std::ranges::copy_n(prim_vars_0.data(), num_vars, x.data());
        }
        param_type g0 = objective_function->gradient(x);
        param_type dx = detail::lnsrch<param_type>(
            objective_function, x, -g0, settings.max_step, settings.wolfe_rate, settings.eps_abs
        );
        x += dx;
        detail::LbfgsHessinv<param_type, N> hessinv(
            num_vars, settings.lbfgs_max_size, settings.memory_resource
        );

        index_type i{0};
        for (; i < settings.max_iter && !dx.identicalTo(zeros, settings.eps_abs); ++i, x += dx) {
            param_type g = objective_function->gradient(x);
            hessinv.update(dx, g - g0);
            dx = -hessinv.dot(g);
            dx = detail::lnsrch<param_type>(
                objective_function, x, std::move(dx), settings.max_step, settings.wolfe_rate,
                settings.eps_abs
            );
            g0 = g;
        }
        // The empty containers take settings.memory_resource too, as MSVC's checked iterators
        // (_ITERATOR_DEBUG_LEVEL > 0) allocate a proxy for each from its allocator.
        Result<param_type> result{
            .prim_vars{std::move(x)},
            .dual_vars{std::pmr::vector<value_type>(settings.memory_resource)},
            .prim_inf_cert{std::pmr::vector<value_type>(settings.memory_resource)},
            .dual_inf_cert{param_type(settings.memory_resource)}
        };
        Info<value_type, index_type> info;
        info.iter = i;

        return std::make_pair(std::move(result), info);
    }

    Settings<value_type, index_type> settings;
};

} // namespace basjoo::cvxopm

/**
 * @file cvxopm/solvers/boxqp_solver.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Primal active-set solver of BoxQpProblem.
 * @version 0.1
 * @date 2026-12-09
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <memory_resource>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "basjoo/cvxopm/info.hpp"
#include "basjoo/cvxopm/problems/boxqp_problem.hpp"
#include "basjoo/cvxopm/result.hpp"
#include "basjoo/cvxopm/settings.hpp"
#include "basjoo/cvxopm/solvers/detail/newton.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/detail/dense_generate_trait.hpp"

namespace basjoo::cvxopm {

/**
 * @brief Minimizer of a BoxQpProblem by the primal active-set method, exact up to rounding after
 * finitely many iterations.
 *
 * solve() works in the step x from an origin, prim_vars_0 clamped into the box, where
 * q(x) = x^T h x / 2 + g^T x with g the gradient of the objective there. Every iteration minimizes
 * q over the components no bound holds, those held kept where they are (detail::freeNewtonStep()).
 * It then moves towards that minimizer as far as the box lets the free components go, and holds the
 * one that blocks the move on its bound. After a move that nothing blocks, the iterate minimizes q
 * on its face, so the multipliers of the held components, their entries of h x + g, decide: the one
 * that points out of the box most is freed, and with none left the iterate is the minimizer. That
 * is Algorithm 16.3 of Nocedal and Wright, Numerical Optimization, specialized to bounds, which
 * checks the multipliers once a move comes out at zero instead: here the full move that precedes
 * that one stands in for it, which takes no tolerance. The result is origin + x, a component held
 * on a bound coming out as that bound exactly, which origin + x need not round to.
 *
 * Of the settings only max_iter, the cap on the iterations, and memory_resource, which a dynamic
 * param_type allocates from, are read. Info reports iter and status_val, the latter with the codes
 * of OSQP: kSolved, kMaxIterReached, or kNonConvex where a pivot of the factor is not positive,
 * which ends the method at the current iterate. Its other fields are zero, obj_val among them, as
 * problem.cost() gives it. Result holds the minimizer alone.
 */
template <::basjoo::math::VecArithmetic ParamType, std::integral Index = int>
    requires std::floating_point<typename ParamType::value_type>
struct BoxQpSolver final {
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;
    using size_type = std::size_t;

    // OSQP_SOLVED, OSQP_MAX_ITER_REACHED and OSQP_NON_CVX.
    static constexpr index_type kSolved{1};
    static constexpr index_type kMaxIterReached{7};
    static constexpr index_type kNonConvex{9};

    BoxQpSolver() noexcept = delete;
    BoxQpSolver(const BoxQpSolver& other) noexcept = delete;
    auto operator=(const BoxQpSolver& other) noexcept -> BoxQpSolver& = delete;
    BoxQpSolver(BoxQpSolver&& other) noexcept = delete;
    auto operator=(BoxQpSolver&& other) noexcept -> BoxQpSolver& = delete;
    ~BoxQpSolver() noexcept = default;

    [[using gnu: always_inline]]
    explicit BoxQpSolver(const Settings<value_type, index_type>& c_settings) noexcept
        : settings{c_settings} {}

    // NOLINTBEGIN(readability-function-cognitive-complexity)
    [[using gnu: pure]] [[nodiscard]]
    auto solve(
        const BoxQpProblem<param_type, index_type>& problem, const param_type& prim_vars_0 = {},
        [[maybe_unused]] std::span<const value_type> dual_vars_0 = {}
    ) const -> std::pair<Result<param_type>, Info<value_type, index_type>> {
        using matrix_type = ::basjoo::math::detail::DenseGenerateTraitT<param_type>;
        using detail::Bound;

        const auto& objective_function{problem.objective_function()};
        const matrix_type& hessian{objective_function.quadratic_coeffs()};
        const param_type& lower{problem.lower_bounds()};
        const param_type& upper{problem.upper_bounds()};
        const size_type num_vars{problem.num_variables()};

        param_type origin(num_vars, 0.0, settings.memory_resource);
        if (prim_vars_0.size() != 0) {
            std::ranges::copy_n(prim_vars_0.data(), num_vars, origin.data());
        }
        for (size_type i{0}; i < num_vars; ++i) {
            origin[i] = std::clamp(origin[i], lower[i], upper[i]);
        }
        // g = h origin + c, element by element: origin was just so written, which a whole load
        // would stall on under GCC.
        const param_type& linear{objective_function.linear_coeffs()};
        param_type gradient(num_vars, 0.0, settings.memory_resource);
        for (size_type i{0}; i < num_vars; ++i) {
            value_type sum{linear[i]};
            for (size_type j{0}; j < num_vars; ++j) {
                sum += hessian[i, j] * origin[j];
            }
            gradient[i] = sum;
        }
        // The box of the step, which holds zero.
        param_type lower_step(num_vars, 0.0, settings.memory_resource);
        param_type upper_step(num_vars, 0.0, settings.memory_resource);
        for (size_type i{0}; i < num_vars; ++i) {
            lower_step[i] = lower[i] - origin[i];
            upper_step[i] = upper[i] - origin[i];
        }
        param_type step(num_vars, 0.0, settings.memory_resource);
        param_type minimum(num_vars, 0.0, settings.memory_resource);
        matrix_type factor(num_vars, num_vars, 0.0, settings.memory_resource);
        bounds_type storage{boundsOf(num_vars)};
        // Subscripts go through a pointer, which a fixed extent would otherwise take as an index
        // into a std::array.
        Bound* const held{storage.data()};
        const std::span<const Bound> holds{held, num_vars};

        index_type status_val{kMaxIterReached};
        index_type iter{0};
        while (iter < settings.max_iter) {
            ++iter;
            if (!detail::freeNewtonStep(hessian, gradient, step, holds, factor, minimum)) {
                status_val = kNonConvex;
                break;
            }
            // Towards the minimizer as far as the box lets the free components go, which an
            // infinite bound never stops. A held component stays where it is.
            value_type alpha{1.0};
            size_type blocking{num_vars};
            for (size_type i{0}; i < num_vars; ++i) {
                if (held[i] == Bound::NONE &&
                    (minimum[i] > upper_step[i] || minimum[i] < lower_step[i])) {
                    const value_type bound{
                        minimum[i] > upper_step[i] ? upper_step[i] : lower_step[i]
                    };
                    const value_type ratio{(bound - step[i]) / (minimum[i] - step[i])};
                    if (ratio < alpha) {
                        alpha = std::max(ratio, static_cast<value_type>(0.0));
                        blocking = i;
                    }
                }
            }
            for (size_type i{0}; i < num_vars; ++i) {
                step[i] += alpha * (minimum[i] - step[i]);
            }
            if (blocking < num_vars) {
                held[blocking] =
                    minimum[blocking] > upper_step[blocking] ? Bound::UPPER : Bound::LOWER;
                step[blocking] =
                    held[blocking] == Bound::UPPER ? upper_step[blocking] : lower_step[blocking];
                continue;
            }
            // The iterate minimizes q on its face. A lower bound holds rightly where the
            // multiplier (h x + g)_i is non-negative, an upper one where it is non-positive.
            size_type worst{num_vars};
            value_type violation{0.0};
            for (size_type i{0}; i < num_vars; ++i) {
                if (held[i] != Bound::NONE) {
                    value_type multiplier{gradient[i]};
                    for (size_type j{0}; j < num_vars; ++j) {
                        multiplier += hessian[i, j] * step[j];
                    }
                    const value_type outward{held[i] == Bound::LOWER ? -multiplier : multiplier};
                    if (outward > violation) {
                        violation = outward;
                        worst = i;
                    }
                }
            }
            if (worst == num_vars) {
                status_val = kSolved;
                break;
            }
            held[worst] = Bound::NONE;
        }
        // Built in place and returned as it stands: a fixed param_type written element by element
        // and then copied whole would stall the copy on GCC (see basjoo-numerics.md). The empty
        // vectors take settings.memory_resource, which saves the calls to
        // std::pmr::get_default_resource() their default constructor makes.
        std::pair<Result<param_type>, Info<value_type, index_type>> output{
            Result<param_type>{
                .prim_vars{param_type(num_vars, 0.0, settings.memory_resource)},
                .dual_vars{std::pmr::vector<value_type>(settings.memory_resource)},
                .prim_inf_cert{std::pmr::vector<value_type>(settings.memory_resource)},
                .dual_inf_cert{}
            },
            Info<value_type, index_type>{}
        };
        param_type& prim_vars{output.first.prim_vars};
        for (size_type i{0}; i < num_vars; ++i) {
            prim_vars[i] = held[i] == Bound::UPPER ? upper[i]
                           : held[i] == Bound::LOWER
                               ? lower[i]
                               : std::clamp(origin[i] + step[i], lower[i], upper[i]);
        }
        output.second.status_val = status_val;
        output.second.iter = iter;
        return output;
    }
    // NOLINTEND(readability-function-cognitive-complexity)

    Settings<value_type, index_type> settings;

  private:
    static constexpr std::size_t kExtent{param_type::extents_type::static_extent(0)};

    // The side of the box that holds each component, in a std::array for a fixed extent.
    using bounds_type = std::conditional_t<
        kExtent == std::dynamic_extent, std::pmr::vector<detail::Bound>,
        std::array<detail::Bound, kExtent>>;

    [[using gnu: always_inline]]
    auto boundsOf(size_type num_vars) const -> bounds_type {
        if constexpr (kExtent == std::dynamic_extent) {
            return bounds_type(num_vars, detail::Bound::NONE, settings.memory_resource);
        } else {
            return bounds_type{};
        }
    }
};

} // namespace basjoo::cvxopm

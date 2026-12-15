/**
 * @file test_lbfgs_solver.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-11-16
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/solvers/lbfgs_solver.hpp"

#include <cstddef>
#include <memory_resource>
#include <type_traits>
#include <utility>
#include <vector>

#include "basjoo/cvxopm/problems/dense_problem.hpp"
#include "basjoo/cvxopm/solvers/detail/lbfgs.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"
#include "basjoo/math/mdfunctions/rosenbrock_function.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::cvxopm {

template <typename P>
constexpr auto ndims() -> std::size_t {
    constexpr std::size_t e{P::extents_type::static_extent(0)};
    return e == std::dynamic_extent ? 4 : e;
}
template <typename P>
using LbfgsSolverOf = std::conditional_t<
    P::extents_type::static_extent(0) == std::dynamic_extent, LbfgsSolver<P>,
    LbfgsSolver<P, int, 10>>;

TEST_CASE_TEMPLATE(
    "QuadraticTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::pmr::Vector<long double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec2<long double>
) {
    using T = typename P::value_type;
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(2);

    quadratic_mdfunction.updateBias(1.0);
    quadratic_mdfunction.updateLinearCoeff(0, -2.0);
    quadratic_mdfunction.updateLinearCoeff(1, -4.0);
    quadratic_mdfunction.updateQuadraticCoeff(0, 0, 1.0);
    quadratic_mdfunction.updateQuadraticCoeff(0, 1, 1.0);
    quadratic_mdfunction.updateQuadraticCoeff(1, 1, 1.0);

    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );

    const LbfgsSolverOf<P> lbfgs_solver{Settings<T>{.eps_abs{1E-6}}};

    P x0({0.0, -1.0});

    const auto [result, info] = lbfgs_solver.solve(dense_problem, std::move(x0));

    CHECK_LE(info.iter, 6);
    CHECK_EQ(result.prim_vars[0], doctest::Approx(0.0).epsilon(2E-4));
    CHECK_EQ(result.prim_vars[1], doctest::Approx(2.0).epsilon(6E-5));
}

TEST_CASE_TEMPLATE(
    "RosenBrockTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::pmr::Vector<long double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec2<long double>
) {
    using T = typename P::value_type;
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(::basjoo::math::RosenbrockFunction<P>(1.0, 100.0))
    );

    const LbfgsSolverOf<P> lbfgs_solver{Settings<T>{.eps_abs{1E-6}}};

    P x0({-1.0, 1.0});

    auto [result, info] = lbfgs_solver.solve(dense_problem, std::move(x0));

    CHECK_LE(info.iter, 40);
    CHECK_EQ(result.prim_vars[0], doctest::Approx(1.0).epsilon(1E-6));
    CHECK_EQ(result.prim_vars[1], doctest::Approx(1.0).epsilon(1E-6));
}

// f(x) = (x - c)^T A (x - c) + 1 with A = I + 0.25 (sub- and super-diagonal), c_i = (i + 1) / 2:
// a positive definite quadratic of minimizer c, solved from the default start (zeros).
TEST_CASE_TEMPLATE(
    "QuadraticNdTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    const std::size_t n{ndims<P>()};
    std::vector<T> c(n);
    for (std::size_t i{0}; i < n; ++i) {
        c[i] = static_cast<T>(0.5) * static_cast<T>(i + 1);
    }
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    T bias{1.0};
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        T linear{static_cast<T>(-2.0) * c[i]};
        bias += c[i] * c[i];
        if (i + 1 < n) {
            quadratic_mdfunction.updateQuadraticCoeff(i, i + 1, 0.5);
            linear -= static_cast<T>(0.5) * c[i + 1];
            bias += static_cast<T>(0.5) * c[i] * c[i + 1];
        }
        if (i > 0) {
            linear -= static_cast<T>(0.5) * c[i - 1];
        }
        quadratic_mdfunction.updateLinearCoeff(i, linear);
    }
    quadratic_mdfunction.updateBias(bias);

    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    const LbfgsSolverOf<P> solver{Settings<T>{.eps_abs{1E-6}}};
    const auto [result, info] = solver.solve(dense_problem);

    MESSAGE("iter = " << info.iter);
    for (std::size_t i{0}; i < n; ++i) {
        CHECK_EQ(result.prim_vars[i], doctest::Approx(c[i]).epsilon(1E-3));
    }
}

// With a dynamic N the pairs live on the memory resource the LbfgsHessinv is given, not on the
// default one.
TEST_CASE_TEMPLATE(
    "MemoryResourceTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>
) {
    std::pmr::monotonic_buffer_resource resource;
    const detail::LbfgsHessinv<P> hessinv(4, 10, &resource);
    CHECK_EQ(hessinv.get_allocator().resource(), &resource);
}

// A fixed number of pairs keeps them inline; a dynamic one reserves its buffer up front.
static_assert(
    std::is_nothrow_constructible_v<detail::LbfgsHessinv<math::Vec2d, 4>, std::size_t, std::size_t>
);
static_assert(
    !std::is_nothrow_constructible_v<detail::LbfgsHessinv<math::Vec2d>, std::size_t, std::size_t>
);
static_assert(
    noexcept(std::declval<detail::LbfgsHessinv<math::Vec2d, 4>&>()
                 .update(math::Vec2d{}, math::Vec2d{})) == !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<detail::LbfgsHessinv<math::Vector<double>>&>()
                            .update(math::Vector<double>{}, math::Vector<double>{})));

} // namespace basjoo::cvxopm

/**
 * @file test_osqp_problem.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit tests for OsqpProblem sparse QP formulation.
 * @version 0.1
 * @date 2023-07-20
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/problems/osqp_problem.hpp"

#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/utils.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::cvxopm {

/**
 * @brief Here we construct a simple Quadratic programming model to test.
 *        cost:
 *            f(x0, x1) = 2 * x0^2 + x1^2 + x0*x1 + x0 + x1
 *        constraints:
 *            1 <= x0 + x1 <= 1
 *            0 <= x0 <= 0.7
 *            0 <= x1 <= 0.7
 *
 */
class OsqpProblemTestFixture {
  public:
    OsqpProblemTestFixture(const OsqpProblemTestFixture& other) = delete;
    auto operator=(const OsqpProblemTestFixture& other) -> OsqpProblemTestFixture& = delete;
    OsqpProblemTestFixture(OsqpProblemTestFixture&& other) = delete;
    auto operator=(OsqpProblemTestFixture&& other) -> OsqpProblemTestFixture& = delete;
    ~OsqpProblemTestFixture() = default;

    OsqpProblemTestFixture() : osqp_problem(2, 3) {
        osqp_problem.addQuadCostTerm(0, 0, 2.0);
        osqp_problem.addQuadCostTerm(1, 1, 1.0);
        osqp_problem.addQuadCostTerm(0, 1, 1.0);
        osqp_problem.addLinCostTerm(0, 1.0);
        osqp_problem.addLinCostTerm(1, 1.0);
        osqp_problem.updateConstraintTerm(0, {{0, 1.0}, {1, 1.0}}, 1.0, 1.0);
        osqp_problem.updateConstraintTerm(1, {{0, 1.0}}, 0.0, 0.7);
        osqp_problem.updateConstraintTerm(2, {{1, 1.0}}, 0.0, 0.7);
    }

  protected:
    OsqpProblem<::basjoo::math::pmr::Vector<double>, int> osqp_problem;
};

TEST_CASE_FIXTURE(OsqpProblemTestFixture, "Basic") {
    ::basjoo::math::pmr::Vector<double> state_vec;
    double exact_cost{0.0};
    SUBCASE("state_0") {
        state_vec = ::basjoo::math::pmr::Vector<double>{0.0, 0.0};
        exact_cost = 0.0;
        CHECK_FALSE(osqp_problem.validate(state_vec));
    }

    SUBCASE("state_1") {
        state_vec = ::basjoo::math::pmr::Vector<double>{0.462, 0.538};
        exact_cost = state_vec[0] * state_vec[0] * 2.0 + state_vec[1] * state_vec[1] +
                     state_vec[0] * state_vec[1] + state_vec[0] + state_vec[1];
        CHECK(osqp_problem.validate(state_vec));
    }

    SUBCASE("state_2") {
        state_vec = ::basjoo::math::pmr::Vector<double>{0.462, 0.538 + ::basjoo::math::kEpsilon};
        exact_cost = state_vec[0] * state_vec[0] * 2.0 + state_vec[1] * state_vec[1] +
                     state_vec[0] * state_vec[1] + state_vec[0] + state_vec[1];
        CHECK_FALSE(osqp_problem.validate(state_vec));
    }

    SUBCASE("state_3") {
        state_vec = ::basjoo::math::pmr::Vector<double>{0.462 - ::basjoo::math::kEpsilon, 0.538};
        exact_cost = state_vec[0] * state_vec[0] * 2.0 + state_vec[1] * state_vec[1] +
                     state_vec[0] * state_vec[1] + state_vec[0] + state_vec[1];
        CHECK_FALSE(osqp_problem.validate(state_vec));
    }

    CHECK_EQ(
        osqp_problem.cost(state_vec), doctest::Approx(exact_cost).epsilon(::basjoo::math::kEpsilon)
    );
}

TEST_CASE_FIXTURE(OsqpProblemTestFixture, "Serialization") {
    auto [data, out] = zpp::bits::data_out();
    out(osqp_problem).or_throw();

    OsqpProblem<::basjoo::math::pmr::Vector<double>, int> other_problem;
    auto in = zpp::bits::in(data);
    in(other_problem).or_throw();

    const ::basjoo::math::pmr::Vector<double> state_vec{0.462, 0.538};
    const double exact_cost = state_vec[0] * state_vec[0] * 2.0 + state_vec[1] * state_vec[1] +
                              state_vec[0] * state_vec[1] + state_vec[0] + state_vec[1];
    CHECK(other_problem.validate(state_vec));
    CHECK_EQ(
        other_problem.cost(state_vec), doctest::Approx(exact_cost).epsilon(::basjoo::math::kEpsilon)
    );
}

TEST_CASE_FIXTURE(OsqpProblemTestFixture, "Reshape sets the numbers of variables and constraints") {
    osqp_problem.reshape(3, 4);
    CHECK_EQ(osqp_problem.num_variables(), 3);
    CHECK_EQ(osqp_problem.num_constraints(), 4);

    osqp_problem.reshape(1, 1);
    CHECK_EQ(osqp_problem.num_variables(), 1);
    CHECK_EQ(osqp_problem.num_constraints(), 1);
}

namespace {

using Problem = OsqpProblem<::basjoo::math::pmr::Vector<double>, int>;

// Building the problem, or writing a quadratic term or a constraint row, allocates; a linear term
// and the queries do not.
static_assert(!std::is_nothrow_constructible_v<Problem, std::size_t, std::size_t>);
static_assert(!noexcept(std::declval<Problem&>().addQuadCostTerm(0, 0, 1.0)));
static_assert(!noexcept(std::declval<Problem&>().updateConstraintTerm(0, {}, 0.0, 1.0)));
static_assert(noexcept(std::declval<Problem&>().addLinCostTerm(0, 1.0)));
static_assert(noexcept(std::declval<const Problem&>()
                           .cost(std::declval<const ::basjoo::math::pmr::Vector<double>&>())));

} // namespace

} // namespace basjoo::cvxopm

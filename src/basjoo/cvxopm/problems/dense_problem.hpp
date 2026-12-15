/**
 * @file dense_problem.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-11-03
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <type_traits>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/mdfunctions/mdfunction_proxy.hpp"

namespace basjoo::cvxopm {

template <::basjoo::math::VecArithmetic ParamType, std::integral Index = int>
class DenseProblem final {
  public:
    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using index_type = Index;
    using size_type = typename param_type::size_type;

    DenseProblem() = default;
    DenseProblem(const DenseProblem& other) = default;
    auto operator=(const DenseProblem& other) -> DenseProblem& = default;
    DenseProblem(DenseProblem&& other) = default;
    auto operator=(DenseProblem&& other) -> DenseProblem& = default;
    ~DenseProblem() = default;

    explicit DenseProblem(::basjoo::math::MdFunctionProxy<param_type> objective_function) noexcept
        : m_objective_function{std::move(objective_function)} {}

    [[using gnu: pure, always_inline]]
    auto cost(const param_type& x) const noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> value_type {
        return m_objective_function->eval(x);
    }

    [[using gnu: pure, always_inline]]
    auto num_variables() const noexcept -> size_type {
        return m_objective_function->ndims();
    }

    [[using gnu: pure, always_inline]]
    auto objective_function() const noexcept -> const ::basjoo::math::MdFunctionProxy<param_type>& {
        return m_objective_function;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<1>;

    ::basjoo::math::MdFunctionProxy<param_type> m_objective_function;
};

} // namespace basjoo::cvxopm

/**
 * @file result.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-11-03
 *
 * @copyright Copyright (c) 2024 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <memory_resource>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"

namespace basjoo::cvxopm {

template <::basjoo::math::VecArithmetic ParamType>
struct Result final {
    using serialize = zpp::bits::members<4>;

    using param_type = ParamType;
    using value_type = typename param_type::value_type;
    using allocator_type = typename param_type::allocator_type;

    [[using gnu: always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return prim_vars.get_allocator();
    }

    param_type prim_vars;                       // num_vars entries
    std::pmr::vector<value_type> dual_vars;     // num_cons entries, empty for dense solvers
    std::pmr::vector<value_type> prim_inf_cert; // num_cons entries, empty for dense solvers
    param_type dual_inf_cert;                   // num_vars entries
};

} // namespace basjoo::cvxopm

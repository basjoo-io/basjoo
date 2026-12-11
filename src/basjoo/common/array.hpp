/**
 * @file array.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Storage sized at compile time or at run time: a std::array or a std::vector.
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <span>
#include <type_traits>
#include <vector>

namespace basjoo::common {

// N elements inline when N is fixed, a buffer on Alloc when N is std::dynamic_extent.
template <typename T, std::size_t N = std::dynamic_extent, typename Alloc = std::allocator<T>>
using Array = std::conditional_t<N == std::dynamic_extent, std::vector<T, Alloc>, std::array<T, N>>;

// n copies of val on alloc when N is std::dynamic_extent; N copies of val when N is fixed, n and
// alloc being ignored then. Only a fixed N of a trivially copyable T is noexcept: such a T holds no
// heap memory, which could fail to allocate when copied.
template <typename T, std::size_t N = std::dynamic_extent, typename Alloc = std::allocator<T>>
[[using gnu: always_inline]]
constexpr auto createArray(
    [[maybe_unused]] std::size_t n, const T& val = {}, [[maybe_unused]] const Alloc& alloc = {}
) noexcept(N != std::dynamic_extent && std::is_trivially_copyable_v<T>) -> Array<T, N, Alloc> {
    if constexpr (N == std::dynamic_extent) {
        return Array<T, N, Alloc>(n, val, alloc);
    } else {
        // Left uninitialized: fill writes every element, and value-initializing them first would
        // cost a second pass once the compiler zeroes them with memset.
        Array<T, N, Alloc> array;
        array.fill(val);
        return array;
    }
}

namespace pmr {

template <typename T, std::size_t N = std::dynamic_extent>
using Array = ::basjoo::common::Array<T, N, std::pmr::polymorphic_allocator<T>>;

} // namespace pmr

} // namespace basjoo::common

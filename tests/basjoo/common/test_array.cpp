/**
 * @file test_array.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-12-10
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/common/array.hpp"

#include <array>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <span>
#include <type_traits>
#include <vector>

#include "basjoo/common/aligned_allocator.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

using basjoo::common::AlignedAllocator;
using basjoo::common::Array;
using basjoo::common::createArray;

constexpr std::size_t kDynamic{std::dynamic_extent};

static_assert(std::is_same_v<Array<double>, std::vector<double>>);
static_assert(std::is_same_v<Array<double, 3>, std::array<double, 3>>);
static_assert(std::is_same_v<
              Array<float, kDynamic, AlignedAllocator<float>>,
              std::vector<float, AlignedAllocator<float>>>);
static_assert(std::is_same_v<Array<float, 4, AlignedAllocator<float>>, std::array<float, 4>>);
static_assert(std::is_same_v<basjoo::common::pmr::Array<int>, std::pmr::vector<int>>);
static_assert(std::is_same_v<basjoo::common::pmr::Array<int, 2>, std::array<int, 2>>);

static_assert(std::is_same_v<decltype(createArray<double>(1)), std::vector<double>>);
static_assert(std::is_same_v<decltype(createArray<double, 3>(3)), std::array<double, 3>>);
static_assert(noexcept(createArray<double, 3>(3)));
static_assert(!noexcept(createArray<double>(3)));
// Trivially copyable elements are copied without throwing; elements holding heap memory may fail
// to allocate.
static_assert(noexcept(createArray<std::array<double, 2>, 3>(3)));
static_assert(!noexcept(createArray<std::vector<double>, 3>(3)));

// Both kinds of storage are built in constant expressions; a fixed N ignores n.
static_assert(createArray<double>(4, 1.5).size() == 4);
static_assert(createArray<double>(4, 1.5).back() == 1.5);
static_assert(createArray<double, 3>(0, 2.5) == std::array<double, 3>{2.5, 2.5, 2.5});
static_assert(createArray<int, 2>(7) == std::array<int, 2>{});
static_assert(
    createArray<double>(std::from_range, std::array<int, 2>{1, 2}) == std::vector<double>{1.0, 2.0}
);
// A fixed N takes the first N elements, and zeros past the end of the range.
static_assert(
    createArray<int, 3>(std::from_range, std::array<int, 4>{1, 2, 3, 4}) == std::array{1, 2, 3}
);
static_assert(createArray<int, 3>(std::from_range, std::array<int, 1>{5}) == std::array{5, 0, 0});

// An allocator alone gives no element on it, or N zeros for a fixed N: neither allocates, whatever
// the elements hold.
static_assert(
    std::is_same_v<decltype(createArray<double>(std::allocator<double>{})), std::vector<double>>
);
static_assert(createArray<double>(std::allocator<double>{}).empty());
static_assert(createArray<double, 3>(std::allocator<double>{}) == std::array<double, 3>{});
static_assert(noexcept(createArray<double>(std::allocator<double>{})));
static_assert(noexcept(createArray<std::vector<double>, 3>(std::allocator<std::vector<double>>{})));

} // namespace

TEST_CASE("createArray fills n elements on the allocator when N is std::dynamic_extent") {
    std::pmr::monotonic_buffer_resource resource;
    const std::pmr::polymorphic_allocator<int> alloc{&resource};

    const auto array{createArray<int>(5, 7, alloc)};
    static_assert(std::is_same_v<std::remove_const_t<decltype(array)>, std::pmr::vector<int>>);
    CHECK_EQ(array.size(), 5);
    CHECK_EQ(array.get_allocator().resource(), &resource);
    for (const int value : array) {
        CHECK_EQ(value, 7);
    }

    const auto empty{createArray<int>(0, {}, alloc)};
    CHECK(empty.empty());
    CHECK_EQ(empty.get_allocator().resource(), &resource);
}

TEST_CASE("createArray from an allocator alone holds nothing on it when N is dynamic") {
    std::pmr::monotonic_buffer_resource resource;
    const std::pmr::polymorphic_allocator<int> alloc{&resource};

    const auto array{createArray<int>(alloc)};
    static_assert(std::is_same_v<std::remove_const_t<decltype(array)>, std::pmr::vector<int>>);
    CHECK(array.empty());
    CHECK_EQ(array.capacity(), 0);
    CHECK_EQ(array.get_allocator().resource(), &resource);
}

TEST_CASE("createArray copies a range on the allocator when N is std::dynamic_extent") {
    std::pmr::monotonic_buffer_resource resource;
    const std::pmr::polymorphic_allocator<double> alloc{&resource};
    const std::vector<double> range{1.0, 2.0, 3.0};

    const auto array{createArray<double>(std::from_range, range, alloc)};
    static_assert(std::is_same_v<std::remove_const_t<decltype(array)>, std::pmr::vector<double>>);
    CHECK_EQ(array, std::pmr::vector<double>{1.0, 2.0, 3.0});
    CHECK_EQ(array.capacity(), 3);
    CHECK_EQ(array.get_allocator().resource(), &resource);
}

TEST_CASE("createArray fills N elements and ignores n and the allocator when N is fixed") {
    std::pmr::monotonic_buffer_resource resource;
    const std::pmr::polymorphic_allocator<double> alloc{&resource};

    const auto array{createArray<double, 4>(1, 0.5, alloc)};
    static_assert(std::is_same_v<std::remove_const_t<decltype(array)>, std::array<double, 4>>);
    for (const double value : array) {
        CHECK_EQ(value, 0.5);
    }
}

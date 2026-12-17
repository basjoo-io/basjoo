/**
 * @file test_aligned_memory_resource.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-12-15
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/common/aligned_memory_resource.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory_resource>
#include <stdexcept>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/common/aligned_allocator.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

using basjoo::common::kSimdAlignment;
using basjoo::common::pmr::AlignedMemoryResource;
using basjoo::common::pmr::getAlignedMemoryResource;

template <std::size_t Alignment>
concept ValidAlignment = requires { getAlignedMemoryResource<Alignment>(); };

// Only a power of two names a resource, which its constructor accepts: getting one never throws.
static_assert(ValidAlignment<1> && ValidAlignment<kSimdAlignment> && ValidAlignment<4096>);
static_assert(!ValidAlignment<0> && !ValidAlignment<3> && !ValidAlignment<48>);
static_assert(noexcept(getAlignedMemoryResource<>()));
static_assert(noexcept(getAlignedMemoryResource<4096>()));

} // namespace

TEST_CASE("getAlignedMemoryResource gives one resource per alignment") {
    CHECK_EQ(getAlignedMemoryResource<>(), getAlignedMemoryResource<kSimdAlignment>());
    CHECK_EQ(getAlignedMemoryResource<4096>(), getAlignedMemoryResource<4096>());
    CHECK_NE(getAlignedMemoryResource<2048>(), getAlignedMemoryResource<4096>());
    CHECK(getAlignedMemoryResource<4096>()->is_equal(*getAlignedMemoryResource<4096>()));
    CHECK_FALSE(getAlignedMemoryResource<2048>()->is_equal(*getAlignedMemoryResource<4096>()));

    std::pmr::vector<double> values(100, 1.0, getAlignedMemoryResource<4096>());
    CHECK_EQ(reinterpret_cast<std::uintptr_t>(values.data()) % 4096, 0);
}

TEST_CASE("an AlignedMemoryResource aligns every block to the larger of both alignments") {
    AlignedMemoryResource resource(256);
    for (const std::size_t bytes : std::array<std::size_t, 4>{1, 7, 256, 1000}) {
        void* const ptr{resource.allocate(bytes, 8)};
        CHECK_EQ(reinterpret_cast<std::uintptr_t>(ptr) % 256, 0);
        resource.deallocate(ptr, bytes, 8);
    }
    void* const ptr{resource.allocate(10, 4096)};
    CHECK_EQ(reinterpret_cast<std::uintptr_t>(ptr) % 4096, 0);
    resource.deallocate(ptr, 10, 4096);
}

// macOS's aligned_alloc fails below the alignment of a pointer, which the resource never goes
// under.
TEST_CASE("an AlignedMemoryResource aligns every block to at least a pointer") {
    for (const std::size_t alignment : std::array<std::size_t, 3>{1, 2, 4}) {
        AlignedMemoryResource resource(alignment);
        void* const ptr{resource.allocate(6, alignment)};
        CHECK_EQ(reinterpret_cast<std::uintptr_t>(ptr) % sizeof(void*), 0);
        resource.deallocate(ptr, 6, alignment);
    }
}

TEST_CASE("an AlignedMemoryResource rejects an alignment that is not a power of two") {
    CHECK_THROWS_AS(AlignedMemoryResource(0), std::invalid_argument);
    CHECK_THROWS_AS(AlignedMemoryResource(48), std::invalid_argument);
    CHECK_NOTHROW(AlignedMemoryResource(64));
}

TEST_CASE("an AlignedMemoryResource round-trips its alignment") {
    const AlignedMemoryResource resource(4096);
    auto [data, out] = zpp::bits::data_out();
    out(resource).or_throw();

    AlignedMemoryResource read(16);
    auto in = zpp::bits::in(data);
    in(read).or_throw();
    auto [read_data, read_out] = zpp::bits::data_out();
    read_out(read).or_throw();
    CHECK_EQ(read_data, data);
    void* const ptr{read.allocate(1, 1)};
    CHECK_EQ(reinterpret_cast<std::uintptr_t>(ptr) % 4096, 0);
    read.deallocate(ptr, 1, 1);

    data.resize(data.size() - 1);
    CHECK(zpp::bits::failure(zpp::bits::in(data)(read)));
}

/**
 * @file aligned_memory_resource.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-06-25
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdlib>
#include <memory_resource>
#include <new>
#include <stdexcept>

#include "zpp_bits.h"

#include "basjoo/common/aligned_allocator.hpp"

namespace basjoo::common::pmr {

class AlignedMemoryResource final : public std::pmr::memory_resource {
  public:
    constexpr AlignedMemoryResource(const AlignedMemoryResource& other) = default;
    constexpr auto operator=(const AlignedMemoryResource& other)
        -> AlignedMemoryResource& = default;
    constexpr AlignedMemoryResource(AlignedMemoryResource&& other) = default;
    constexpr auto operator=(AlignedMemoryResource&& other) -> AlignedMemoryResource& = default;
    ~AlignedMemoryResource() override = default;

    [[using gnu: always_inline]]
    constexpr explicit AlignedMemoryResource(std::size_t alignment = kSimdAlignment)
        : m_alignment{alignment} {
        if (!std::has_single_bit(alignment)) [[unlikely]] {
            throw std::invalid_argument("Alignment must be a power of 2.");
        }
    }

  protected:
    [[using gnu: always_inline, hot]]
    auto do_allocate(std::size_t bytes, std::size_t alignment) -> void* override {
        // macOS's aligned_alloc fails below the alignment of a pointer.
        alignment = std::max({m_alignment, alignment, sizeof(void*)});
        bytes = bytes + (alignment - bytes % alignment) % alignment;
        void* ptr{nullptr};
#ifdef _MSC_VER
        ptr = _aligned_malloc(bytes, alignment);
#else
        ptr = std::aligned_alloc(alignment, bytes);
#endif
        if (ptr == nullptr) [[unlikely]] {
            throw std::bad_alloc();
        }
        return ptr;
    }

    [[using gnu: always_inline, hot]]
    auto do_deallocate(
        void* ptr, [[maybe_unused]] std::size_t bytes, [[maybe_unused]] std::size_t alignment
    ) noexcept -> void override {
#ifdef _MSC_VER
        _aligned_free(ptr);
#else
        std::free(ptr);
#endif
        return;
    }

    [[using gnu: pure, always_inline, hot]]
    auto do_is_equal(const std::pmr::memory_resource& other) const noexcept -> bool override {
        return this == &other;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<1>;

    std::size_t m_alignment;
};

template <std::size_t Alignment = kSimdAlignment>
    requires(std::has_single_bit(Alignment))
[[using gnu: always_inline, hot]]
// NOLINTNEXTLINE(bugprone-exception-escape): the constraint admits only valid alignments
inline constexpr auto getAlignedMemoryResource() noexcept -> AlignedMemoryResource* {
    static AlignedMemoryResource memory_resource(Alignment);
    return &memory_resource;
}

} // namespace basjoo::common::pmr

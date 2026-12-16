/**
 * @file dense_trait.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-01-08
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <bit>
#include <cstddef>
#include <mdspan>
#include <memory_resource>
#include <span>
#include <type_traits>

#include "basjoo/common/aligned_allocator.hpp"
#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"

namespace basjoo::math {

template <typename T>
concept DenseLayout = std::same_as<T, std::layout_left> || std::same_as<T, std::layout_right>;

// The alignment of dense data of N scalars: a SIMD register's, but no more than the smallest power
// of two that holds the data, so that small objects do not grow. N is compared with the scalars of
// a register before it multiplies sizeof(Scalar), so that no N overflows: std::dynamic_extent, the
// largest std::size_t, gets a register's alignment, as dense storage on the heap does.
template <typename Scalar, std::size_t N>
inline constexpr std::size_t kDenseAlignment{std::max(
    alignof(Scalar), N >= (::basjoo::common::kSimdAlignment + sizeof(Scalar) - 1) / sizeof(Scalar)
                         ? ::basjoo::common::kSimdAlignment
                         : std::bit_ceil(N * sizeof(Scalar))
)};

template <
    ScalarArithmetic Scalar, std::integral Index = std::size_t, std::size_t N = std::dynamic_extent,
    Allocatory Alloc =
        ::basjoo::common::AlignedAllocator<Scalar, kDenseAlignment<Scalar, std::dynamic_extent>>>
class Vector;

// A matrix is either fully static or fully dynamic in shape.
template <
    ScalarArithmetic Scalar, std::integral Index = std::size_t,
    std::size_t NRows = std::dynamic_extent, std::size_t NCols = std::dynamic_extent,
    DenseLayout Layout = std::layout_left,
    Allocatory Alloc =
        ::basjoo::common::AlignedAllocator<Scalar, kDenseAlignment<Scalar, std::dynamic_extent>>>
    requires((NRows == std::dynamic_extent) == (NCols == std::dynamic_extent))
class Matrix;

namespace pmr {

template <ScalarArithmetic Scalar, std::integral Index = std::size_t>
using Vector = ::basjoo::math::Vector<
    Scalar, Index, std::dynamic_extent, std::pmr::polymorphic_allocator<Scalar>>;

template <
    ScalarArithmetic Scalar, std::integral Index = std::size_t,
    DenseLayout Layout = std::layout_left>
using Matrix = ::basjoo::math::Matrix<
    Scalar, Index, std::dynamic_extent, std::dynamic_extent, Layout,
    std::pmr::polymorphic_allocator<Scalar>>;

} // namespace pmr

template <typename T>
struct DenseTrait;

template <ScalarArithmetic Scalar, std::integral Index, std::size_t N, Allocatory Alloc>
struct DenseTrait<Vector<Scalar, Index, N, Alloc>> final {
    using element_type = Scalar;
    using value_type = std::remove_cv_t<Scalar>;
    using pointer = Scalar*;
    using const_pointer = const Scalar*;
    using reference = Scalar&;
    using const_reference = const Scalar&;
    using extents_type = std::extents<Index, N>;
    using layout_type = std::layout_left;
    using allocator_type = Alloc;
    using size_type = typename extents_type::size_type;
    using difference_type = std::ptrdiff_t;
    using index_type = typename extents_type::index_type;
    using rank_type = typename extents_type::rank_type;
    using mapping_type = typename layout_type::template mapping<extents_type>;
    // Vec3 pads a fourth slot, which size() counts.
    using storage_type = ::basjoo::common::Array<Scalar, N == 3 ? 4 : N, Alloc>;
};

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    DenseLayout Layout, Allocatory Alloc>
struct DenseTrait<Matrix<Scalar, Index, NRows, NCols, Layout, Alloc>> final {
    using element_type = Scalar;
    using value_type = std::remove_cv_t<Scalar>;
    using pointer = Scalar*;
    using const_pointer = const Scalar*;
    using reference = Scalar&;
    using const_reference = const Scalar&;
    using extents_type = std::extents<Index, NRows, NCols>;
    using layout_type = Layout;
    using allocator_type = Alloc;
    using size_type = typename extents_type::size_type;
    using difference_type = std::ptrdiff_t;
    using index_type = typename extents_type::index_type;
    using rank_type = typename extents_type::rank_type;
    using mapping_type = typename Layout::template mapping<extents_type>;
    // The number of storage slots, which size() counts, std::dynamic_extent unless the shape is
    // fixed. Mat33 pads each of its three columns or rows to four slots.
    static constexpr std::size_t kStaticSize{
        extents_type::rank_dynamic() != 0 ? std::dynamic_extent
        : NRows == 3 && NCols == 3        ? 12
                                          : NRows * NCols
    };
    using storage_type = ::basjoo::common::Array<Scalar, kStaticSize, Alloc>;
};

} // namespace basjoo::math

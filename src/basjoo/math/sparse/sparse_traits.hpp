/**
 * @file coo_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-06-23
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <mdspan>
#include <memory>
#include <memory_resource>
#include <span>

#ifndef BASJOO_USE_BOOST_UNORDERED
#include <unordered_map>
#else
#include "boost/unordered/unordered_flat_map.hpp"
#endif

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/index_pair.hpp"

namespace basjoo::math {

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc = std::allocator<Scalar>>
class DokMatrix;

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc = std::allocator<Scalar>>
class LilMatrix;

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc = std::allocator<Scalar>>
class CooMatrix;

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc = std::allocator<Scalar>>
class CscMatrix;

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc = std::allocator<Scalar>>
class CsrMatrix;

// The rows and columns are either both fixed or both dynamic, and fixed ones fix the number of
// bands. The bands are centered on the main diagonal, so their number is odd; so is
// std::dynamic_extent.
template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows = std::dynamic_extent,
    std::size_t NCols = std::dynamic_extent, std::size_t NBands = std::dynamic_extent,
    Allocatory Alloc = std::allocator<Scalar>>
    requires((NRows == std::dynamic_extent) == (NCols == std::dynamic_extent)) &&
            (NCols == std::dynamic_extent || NBands != std::dynamic_extent) && (NBands % 2 == 1)
class BandMatrix;

// Square, with at least NBands - 1 rows: in exactly that many, the two outermost bands already
// meet. Fixed rows fix the number of bands.
template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows = std::dynamic_extent,
    std::size_t NCols = std::dynamic_extent, std::size_t NBands = std::dynamic_extent,
    Allocatory Alloc = std::allocator<Scalar>>
    requires(NRows == NCols) && (NCols == std::dynamic_extent || NBands != std::dynamic_extent) &&
            (NBands % 2 == 1) && (NBands == std::dynamic_extent || NRows >= NBands - 1)
class CyclicBandMatrix;

namespace pmr {

template <ScalarArithmetic Scalar, std::integral Index>
using DokMatrix = ::basjoo::math::DokMatrix<Scalar, Index, std::pmr::polymorphic_allocator<Scalar>>;

template <ScalarArithmetic Scalar, std::integral Index>
using LilMatrix = ::basjoo::math::LilMatrix<Scalar, Index, std::pmr::polymorphic_allocator<Scalar>>;

template <ScalarArithmetic Scalar, std::integral Index>
using CooMatrix = ::basjoo::math::CooMatrix<Scalar, Index, std::pmr::polymorphic_allocator<Scalar>>;

template <ScalarArithmetic Scalar, std::integral Index>
using CscMatrix = ::basjoo::math::CscMatrix<Scalar, Index, std::pmr::polymorphic_allocator<Scalar>>;

template <ScalarArithmetic Scalar, std::integral Index>
using CsrMatrix = ::basjoo::math::CsrMatrix<Scalar, Index, std::pmr::polymorphic_allocator<Scalar>>;

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows = std::dynamic_extent,
    std::size_t NCols = std::dynamic_extent, std::size_t NBands = std::dynamic_extent>
using BandMatrix = ::basjoo::math::BandMatrix<
    Scalar, Index, NRows, NCols, NBands, std::pmr::polymorphic_allocator<Scalar>>;

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows = std::dynamic_extent,
    std::size_t NCols = std::dynamic_extent, std::size_t NBands = std::dynamic_extent>
using CyclicBandMatrix = ::basjoo::math::CyclicBandMatrix<
    Scalar, Index, NRows, NCols, NBands, std::pmr::polymorphic_allocator<Scalar>>;

} // namespace pmr

template <typename T>
struct SparseTraits final {
    static_assert(false, "SparseTraits is not implemented for non-Matrix type.");
};

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
struct SparseTraits<DokMatrix<Scalar, Index, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
    // The shape; no index becomes an offset through mapping_type.
    using extents_type = std::dextents<size_type, 2>;
    using mapping_type = std::layout_left::mapping<extents_type>;
    using dictionary_type =
#ifndef BASJOO_USE_BOOST_UNORDERED
        std::unordered_map<
            IndexPair<index_type>, value_type, IndexPairHash<index_type>,
            IndexPairEqual<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<
                std::pair<const ::basjoo::math::IndexPair<index_type>, value_type>>>;
#else
        boost::unordered::unordered_flat_map<
            IndexPair<index_type>, value_type, IndexPairHash<index_type>,
            IndexPairEqual<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<
                std::pair<const ::basjoo::math::IndexPair<index_type>, value_type>>>;
#endif
};

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
struct SparseTraits<LilMatrix<Scalar, Index, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
    // The shape; no index becomes an offset through mapping_type.
    using extents_type = std::dextents<size_type, 2>;
    using mapping_type = std::layout_left::mapping<extents_type>;
    using dictionary_type =
#ifndef BASJOO_USE_BOOST_UNORDERED
        std::unordered_map<
            index_type,
            std::unordered_map<
                index_type, value_type, std::hash<index_type>, std::equal_to<index_type>,
                typename std::allocator_traits<allocator_type>::template rebind_alloc<
                    std::pair<const index_type, value_type>>>,
            std::hash<index_type>, std::equal_to<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<std::pair<
                const index_type,
                std::unordered_map<
                    index_type, value_type, std::hash<index_type>, std::equal_to<index_type>,
                    typename std::allocator_traits<allocator_type>::template rebind_alloc<
                        std::pair<const index_type, value_type>>>>>>;
#else
        boost::unordered::unordered_flat_map<
            index_type,
            boost::unordered::unordered_flat_map<
                index_type, value_type, boost::hash<index_type>, std::equal_to<index_type>,
                typename std::allocator_traits<allocator_type>::template rebind_alloc<
                    std::pair<const index_type, value_type>>>,
            boost::hash<index_type>, std::equal_to<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<std::pair<
                const index_type,
                boost::unordered::unordered_flat_map<
                    index_type, value_type, boost::hash<index_type>, std::equal_to<index_type>,
                    typename std::allocator_traits<allocator_type>::template rebind_alloc<
                        std::pair<const index_type, value_type>>>>>>;
#endif
};

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
struct SparseTraits<CooMatrix<Scalar, Index, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
    // The shape; no index becomes an offset through mapping_type.
    using extents_type = std::dextents<size_type, 2>;
    using mapping_type = std::layout_left::mapping<extents_type>;
    using dictionary_type =
#ifndef BASJOO_USE_BOOST_UNORDERED
        std::unordered_map<
            IndexPair<index_type>, size_type, IndexPairHash<index_type>, IndexPairEqual<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<
                std::pair<const ::basjoo::math::IndexPair<index_type>, size_type>>>;
#else
        boost::unordered::unordered_flat_map<
            IndexPair<index_type>, size_type, IndexPairHash<index_type>, IndexPairEqual<index_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<
                std::pair<const ::basjoo::math::IndexPair<index_type>, size_type>>>;
#endif
};

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
struct SparseTraits<CscMatrix<Scalar, Index, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
};

template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
struct SparseTraits<CsrMatrix<Scalar, Index, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
};

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    std::size_t NBands, Allocatory Alloc>
struct SparseTraits<BandMatrix<Scalar, Index, NRows, NCols, NBands, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
    // The shape, as in the dense matrices; no index becomes an offset through mapping_type.
    using extents_type = std::extents<size_type, NRows, NCols>;
    using mapping_type = std::layout_left::mapping<extents_type>;
    // The number of bands.
    using band_extents_type = std::extents<size_type, NBands>;
    using band_mapping_type = std::layout_left::mapping<band_extents_type>;
    // The number of slots, std::dynamic_extent unless the shape is fixed.
    static constexpr std::size_t kStaticSize{
        extents_type::rank_dynamic() == 0 ? NCols * NBands : std::dynamic_extent
    };
    using storage_type = ::basjoo::common::Array<value_type, kStaticSize, allocator_type>;
};

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    std::size_t NBands, Allocatory Alloc>
struct SparseTraits<CyclicBandMatrix<Scalar, Index, NRows, NCols, NBands, Alloc>> final {
    using value_type = Scalar;
    using index_type = Index;
    using reference = value_type&;
    using const_reference = const value_type&;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using allocator_type = Alloc;
    // The shape, as in the dense matrices; no index becomes an offset through mapping_type.
    using extents_type = std::extents<size_type, NRows, NCols>;
    using mapping_type = std::layout_left::mapping<extents_type>;
    // The number of bands.
    using band_extents_type = std::extents<size_type, NBands>;
    using band_mapping_type = std::layout_left::mapping<band_extents_type>;
    // The number of slots, std::dynamic_extent unless the shape is fixed.
    static constexpr std::size_t kStaticSize{
        extents_type::rank_dynamic() == 0 ? NCols * NBands : std::dynamic_extent
    };
    using storage_type = ::basjoo::common::Array<value_type, kStaticSize, allocator_type>;
};

} // namespace basjoo::math

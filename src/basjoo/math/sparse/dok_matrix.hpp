/**
 * @file dok_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-06-24
 *
 * @copyright Copyright (c) 2024 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <concepts>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/sparse_traits.hpp"

namespace basjoo::math {

// A matrix moved from can only be assigned to or destroyed.
template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
class DokMatrix final {
  public:
    using value_type = typename SparseTraits<DokMatrix>::value_type;
    using index_type = typename SparseTraits<DokMatrix>::index_type;
    using reference = typename SparseTraits<DokMatrix>::reference;
    using const_reference = typename SparseTraits<DokMatrix>::const_reference;
    using size_type = typename SparseTraits<DokMatrix>::size_type;
    using difference_type = typename SparseTraits<DokMatrix>::difference_type;
    using allocator_type = typename SparseTraits<DokMatrix>::allocator_type;
    using extents_type = typename SparseTraits<DokMatrix>::extents_type;
    using mapping_type = typename SparseTraits<DokMatrix>::mapping_type;
    using dictionary_type = typename SparseTraits<DokMatrix>::dictionary_type;

    DokMatrix() = default;
    DokMatrix(const DokMatrix& other) = default;
    auto operator=(const DokMatrix& other) -> DokMatrix& = default;
    DokMatrix(DokMatrix&& other) = default;
    auto operator=(DokMatrix&& other) -> DokMatrix& = default;
    ~DokMatrix() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_dictionary.get_allocator();
    }

    [[using gnu: always_inline]]
    explicit DokMatrix(
        const allocator_type& alloc
    ) noexcept(std::is_nothrow_constructible_v<dictionary_type, const allocator_type&>)
        : m_dictionary(alloc) {}

    [[using gnu: always_inline]]
    explicit DokMatrix(
        size_type nrows, size_type ncols, const allocator_type& alloc = {}
    ) noexcept(std::is_nothrow_constructible_v<dictionary_type, const allocator_type&>)
        : m_mapping{extents_type{nrows, ncols}}, m_dictionary(alloc) {}

    [[using gnu: always_inline]]
    DokMatrix(
        std::initializer_list<std::pair<const IndexPair<Index>, value_type>> initialize_list,
        const allocator_type& alloc = {}
    )
        : m_dictionary(std::move(initialize_list), alloc) {
        size_type nrows{0}, ncols{0};
        for (const auto& [index_pair, coeff] : m_dictionary) {
            nrows = std::max(nrows, static_cast<size_type>(index_pair.row + 1));
            ncols = std::max(ncols, static_cast<size_type>(index_pair.col + 1));
        }
        m_mapping = mapping_type{extents_type{nrows, ncols}};
    }

    [[using gnu: pure, always_inline, leaf]]
    auto nrows() const noexcept -> size_type {
        return m_mapping.extents().extent(0);
    }

    [[using gnu: pure, always_inline, leaf]]
    auto ncols() const noexcept -> size_type {
        return m_mapping.extents().extent(1);
    }

    [[using gnu: pure, always_inline]]
    auto nnzs() const noexcept -> size_type {
        return m_dictionary.size();
    }

    // Keeps the elements inside both the old and the new shape, at their rows and columns.
    [[using gnu: always_inline]]
    auto reshape(size_type nrows, size_type ncols) -> void {
#ifndef BASJOO_USE_BOOST_UNORDERED
        using std::erase_if;
#else
        using boost::unordered::erase_if;
#endif
        if (this->nrows() > nrows || this->ncols() > ncols) {
            erase_if(m_dictionary, [nrows, ncols](const auto& item) constexpr noexcept -> bool {
                return item.first.row >= static_cast<index_type>(nrows) ||
                       item.first.col >= static_cast<index_type>(ncols);
            });
        }
        m_mapping = mapping_type{extents_type{nrows, ncols}};
        return;
    }

    [[using gnu: always_inline]]
    auto reserve(size_type capacity) -> void {
        m_dictionary.reserve(capacity);
        return;
    }

    [[using gnu: always_inline]]
    auto clear() -> void {
        m_dictionary.clear();
        return;
    }

    [[using gnu: always_inline, leaf]]
    auto compress() -> void {
#ifndef BASJOO_USE_BOOST_UNORDERED
        using std::erase_if;
#else
        using boost::unordered::erase_if;
#endif
        erase_if(m_dictionary, [](const auto& item) constexpr noexcept -> bool {
            return item.second == static_cast<value_type>(0.0);
        });
        return;
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto coeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        const auto i{static_cast<index_type>(row)};
        const auto j{static_cast<index_type>(col)};
        if (static_cast<size_type>(i) >= nrows() || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return static_cast<value_type>(0.0);
        }
        if (const auto search = m_dictionary.find({i, j}); search != m_dictionary.cend()) {
            return search->second;
        }
        return static_cast<value_type>(0.0);
    }

    [[using gnu: flatten, leaf, hot]]
    auto updateCoeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col,
        const_reference value
    ) -> void {
        const auto i{static_cast<index_type>(row)};
        const auto j{static_cast<index_type>(col)};
        if (static_cast<size_type>(i) >= nrows() || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return;
        }
        m_dictionary[{i, j}] = value;
        return;
    }

    [[using gnu: flatten, leaf, hot]]
    auto eraseCoeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) -> void {
        const auto i{static_cast<index_type>(row)};
        const auto j{static_cast<index_type>(col)};
        if (static_cast<size_type>(i) >= nrows() || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return;
        }
        if (auto search = m_dictionary.find({i, j}); search != m_dictionary.end()) {
            m_dictionary.erase(search);
        }
        return;
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator[](
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        return coeff(row, col);
    }

    [[using gnu: pure, always_inline, leaf]]
    auto dictionary() const noexcept -> const dictionary_type& {
        return m_dictionary;
    }

    // The rows and columns first, then the rest.
    static constexpr auto serialize(auto& archive, auto& self) -> zpp::bits::errc {
        using archive_type = std::remove_cvref_t<decltype(archive)>;
        if constexpr (archive_type::kind() == zpp::bits::kind::out) {
            const size_type nrows{self.nrows()}, ncols{self.ncols()};
            return archive(nrows, ncols, self.m_dictionary);
        } else {
            size_type nrows{0}, ncols{0};
            auto result = archive(nrows, ncols, self.m_dictionary);
            if (zpp::bits::failure(result)) [[unlikely]] {
                self = DokMatrix(self.get_allocator());
                return result;
            }
            self.m_mapping = mapping_type{extents_type{nrows, ncols}};
            return {};
        }
    }

  private:
    friend zpp::bits::access;

    mapping_type m_mapping{};
    dictionary_type m_dictionary;
};

} // namespace basjoo::math

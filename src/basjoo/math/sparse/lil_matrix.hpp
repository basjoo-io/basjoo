/**
 * @file lil_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-10-20
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <concepts>
#include <initializer_list>
#include <ranges>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/sparse_traits.hpp"

namespace basjoo::math {

// A matrix moved from can only be assigned to or destroyed.
template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
class LilMatrix final {
  public:
    using value_type = typename SparseTraits<LilMatrix>::value_type;
    using index_type = typename SparseTraits<LilMatrix>::index_type;
    using reference = typename SparseTraits<LilMatrix>::reference;
    using const_reference = typename SparseTraits<LilMatrix>::const_reference;
    using size_type = typename SparseTraits<LilMatrix>::size_type;
    using difference_type = typename SparseTraits<LilMatrix>::difference_type;
    using allocator_type = typename SparseTraits<LilMatrix>::allocator_type;
    using extents_type = typename SparseTraits<LilMatrix>::extents_type;
    using mapping_type = typename SparseTraits<LilMatrix>::mapping_type;
    using dictionary_type = typename SparseTraits<LilMatrix>::dictionary_type;

    LilMatrix() = default;
    LilMatrix(const LilMatrix& other) = default;
    auto operator=(const LilMatrix& other) -> LilMatrix& = default;
    LilMatrix(LilMatrix&& other) = default;
    auto operator=(LilMatrix&& other) -> LilMatrix& = default;
    ~LilMatrix() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_row_dictionaries.get_allocator();
    }

    [[using gnu: always_inline]]
    explicit LilMatrix(
        const allocator_type& alloc
    ) noexcept(std::is_nothrow_constructible_v<dictionary_type, const allocator_type&>)
        : m_row_dictionaries(alloc) {}

    [[using gnu: always_inline]]
    explicit LilMatrix(
        size_type nrows, size_type ncols, const allocator_type& alloc = {}
    ) noexcept(std::is_nothrow_constructible_v<dictionary_type, const allocator_type&>)
        : m_mapping{extents_type{nrows, ncols}}, m_row_dictionaries(alloc) {}

    [[using gnu: always_inline]]
    LilMatrix(const DokMatrix<value_type, index_type, allocator_type>& dok_matrix)
        : m_mapping{extents_type{dok_matrix.nrows(), dok_matrix.ncols()}},
          m_nnzs{dok_matrix.nnzs()}, m_row_dictionaries(dok_matrix.get_allocator()) {
        for (const auto& [index_pair, value] : dok_matrix.dictionary()) {
            m_row_dictionaries[index_pair.row].emplace(index_pair.col, value);
        }
    }

    [[using gnu: ]] operator DokMatrix<value_type, index_type, allocator_type>() const {
        DokMatrix<value_type, index_type, allocator_type> dok_matrix(
            nrows(), ncols(), get_allocator()
        );
        for (const auto& [row, row_dictionary] : m_row_dictionaries) {
            for (const auto& [col, value] : row_dictionary) {
                dok_matrix.updateCoeff(row, col, value);
            }
        }
        return dok_matrix;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto nrows() const noexcept -> size_type {
        return m_mapping.extents().extent(0);
    }

    [[using gnu: pure, always_inline, leaf]]
    auto ncols() const noexcept -> size_type {
        return m_mapping.extents().extent(1);
    }

    [[using gnu: pure, always_inline, leaf]]
    auto nnzs() const noexcept -> size_type {
        return m_nnzs;
    }

    // Keeps the elements inside both the old and the new shape, at their rows and columns.
    [[using gnu: ]]
    auto reshape(size_type nrows, size_type ncols) -> void {
#ifndef BASJOO_USE_BOOST_UNORDERED
        using std::erase_if;
#else
        using boost::unordered::erase_if;
#endif
        if (this->nrows() > nrows) {
            erase_if(
                m_row_dictionaries, [nrows](const auto& row_dictionary) constexpr noexcept -> bool {
                    return row_dictionary.first >= static_cast<index_type>(nrows);
                }
            );
        }
        if (this->ncols() > ncols) {
            for (auto& [row, row_dictionary] : m_row_dictionaries) {
                erase_if(row_dictionary, [ncols](const auto& item) constexpr noexcept -> bool {
                    return item.first >= static_cast<index_type>(ncols);
                });
            }
            erase_if(m_row_dictionaries, [](const auto& row_dictionary) constexpr noexcept -> bool {
                return row_dictionary.second.empty();
            });
        }
        if (this->nrows() > nrows || this->ncols() > ncols) {
            m_nnzs = 0;
            for (const auto& [row, row_dictionary] : m_row_dictionaries) {
                m_nnzs += row_dictionary.size();
            }
        }
        m_mapping = mapping_type{extents_type{nrows, ncols}};
        return;
    }

    [[using gnu: always_inline]]
    auto reserve(size_type capacity) -> void {
        m_row_dictionaries.reserve(capacity);
        return;
    }

    [[using gnu: always_inline]]
    auto clear() -> void {
        m_nnzs = 0;
        m_row_dictionaries.clear();
        return;
    }

    [[using gnu: always_inline]]
    auto compress() -> void {
#ifndef BASJOO_USE_BOOST_UNORDERED
        using std::erase_if;
#else
        using boost::unordered::erase_if;
#endif
        for (auto& [row, row_dictionary] : m_row_dictionaries) {
            erase_if(row_dictionary, [](const auto& item) constexpr noexcept -> bool {
                return item.second == value_type(0.0);
            });
        }
        erase_if(m_row_dictionaries, [](const auto& row_dictionary) constexpr noexcept -> bool {
            return row_dictionary.second.empty();
        });
        m_nnzs = 0;
        for (const auto& [row, row_dictionary] : m_row_dictionaries) {
            m_nnzs += row_dictionary.size();
        }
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
        if (const auto search_row = m_row_dictionaries.find(i);
            search_row != m_row_dictionaries.cend()) {
            if (const auto search_col = search_row->second.find(j);
                search_col != search_row->second.cend()) {
                return search_col->second;
            }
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
        if (auto search_row = m_row_dictionaries.find(i); search_row != m_row_dictionaries.end()) {
            if (auto search_col = search_row->second.find(j);
                search_col != search_row->second.end()) {
                search_col->second = value;
            } else {
                m_nnzs += 1;
                search_row->second.emplace(j, value);
            }
        } else {
            if (value != value_type(0.0)) {
                m_nnzs += 1;
                m_row_dictionaries.emplace(
                    i, decltype(search_row->second)({{j, value}}, get_allocator())
                );
            }
        }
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
        if (auto search_row = m_row_dictionaries.find(i); search_row != m_row_dictionaries.end()) {
            if (auto search_col = search_row->second.find(j);
                search_col != search_row->second.end()) {
                m_nnzs -= 1;
                if (search_row->second.size() != 1) {
                    search_row->second.erase(search_col);
                } else {
                    m_row_dictionaries.erase(search_row);
                }
            }
        }
        return;
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator[](
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        return coeff(row, col);
    }

    template <
        std::ranges::input_range R = std::initializer_list<std::pair<const index_type, value_type>>>
        requires std::same_as<
            std::ranges::range_value_t<R>, std::pair<const index_type, value_type>>
    [[using gnu: flatten, leaf, hot]]
    auto updateRow(size_type row, R&& row_vector) -> void {
#ifndef BASJOO_USE_BOOST_UNORDERED
        using std::erase_if;
#else
        using boost::unordered::erase_if;
#endif
        if (row >= nrows()) [[unlikely]] {
            return;
        }
        if (auto search = m_row_dictionaries.find(static_cast<index_type>(row));
            search != m_row_dictionaries.end()) {
            m_nnzs -= search->second.size();
            m_row_dictionaries.erase(search);
        }
        const size_type row_capacity{[&row_vector]() constexpr noexcept -> size_type {
            if constexpr (std::ranges::sized_range<R>) {
                return static_cast<size_type>(std::ranges::size(row_vector));
            } else {
                return 0;
            }
        }()};
        typename dictionary_type::mapped_type row_dictionary(
            row_vector.begin(), row_vector.end(), row_capacity, get_allocator()
        );
        erase_if(
            row_dictionary,
            [ncols = static_cast<index_type>(this->ncols())](const auto& item) constexpr noexcept
                -> bool { return item.first >= ncols; }
        );
        m_nnzs += row_dictionary.size();
        m_row_dictionaries.emplace(static_cast<index_type>(row), std::move(row_dictionary));
        return;
    }

    [[using gnu: flatten, leaf, hot]]
    auto eraseRow(size_type row) -> void {
        if (row >= nrows()) [[unlikely]] {
            return;
        }
        if (auto search = m_row_dictionaries.find(static_cast<index_type>(row));
            search != m_row_dictionaries.end()) {
            m_nnzs -= search->second.size();
            m_row_dictionaries.erase(search);
        }
    }

    [[using gnu: always_inline, leaf]]
    auto row_dictionaries() const noexcept -> const dictionary_type& {
        return m_row_dictionaries;
    }

    // The rows and columns first, then the rest.
    static constexpr auto serialize(auto& archive, auto& self) -> zpp::bits::errc {
        using archive_type = std::remove_cvref_t<decltype(archive)>;
        if constexpr (archive_type::kind() == zpp::bits::kind::out) {
            const size_type nrows{self.nrows()}, ncols{self.ncols()};
            return archive(nrows, ncols, self.m_nnzs, self.m_row_dictionaries);
        } else {
            size_type nrows{0}, ncols{0};
            auto result = archive(nrows, ncols, self.m_nnzs, self.m_row_dictionaries);
            if (zpp::bits::failure(result)) [[unlikely]] {
                self = LilMatrix(self.get_allocator());
                return result;
            }
            self.m_mapping = mapping_type{extents_type{nrows, ncols}};
            return {};
        }
    }

  private:
    friend zpp::bits::access;

    mapping_type m_mapping{};
    size_type m_nnzs{0};
    dictionary_type m_row_dictionaries;
};

} // namespace basjoo::math

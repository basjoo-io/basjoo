/**
 * @file csc_matrix.hpp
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
#include <array>
#include <concepts>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/sparse_traits.hpp"

namespace basjoo::math {

// A matrix moved from can only be assigned to or destroyed.
template <ScalarArithmetic Scalar, std::integral Index, Allocatory Alloc>
class CscMatrix final {
  public:
    using value_type = typename SparseTraits<CscMatrix>::value_type;
    using index_type = typename SparseTraits<CscMatrix>::index_type;
    using reference = typename SparseTraits<CscMatrix>::reference;
    using const_reference = typename SparseTraits<CscMatrix>::const_reference;
    using size_type = typename SparseTraits<CscMatrix>::size_type;
    using difference_type = typename SparseTraits<CscMatrix>::difference_type;
    using allocator_type = typename SparseTraits<CscMatrix>::allocator_type;

    CscMatrix() : CscMatrix(allocator_type{}) {}
    CscMatrix(const CscMatrix& other) = default;
    auto operator=(const CscMatrix& other) -> CscMatrix& = default;
    CscMatrix(CscMatrix&& other) = default;
    auto operator=(CscMatrix&& other) -> CscMatrix& = default;
    ~CscMatrix() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_values.get_allocator();
    }

    // An empty matrix still holds its one outer index.
    [[using gnu: always_inline]]
    explicit CscMatrix(const allocator_type& alloc)
        : m_values(alloc), m_inner_indices(alloc), m_outer_indices(1, 0, alloc) {}

    [[using gnu: always_inline]]
    explicit CscMatrix(size_type nrows, size_type ncols, const allocator_type& alloc = {})
        : m_nrows{nrows}, m_values(alloc), m_inner_indices(alloc),
          m_outer_indices(ncols + 1, 0, alloc) {}

    [[using gnu: ]]
    CscMatrix(const DokMatrix<value_type, index_type, allocator_type>& dok_matrix)
        : m_nrows{dok_matrix.nrows()}, m_values(dok_matrix.get_allocator()),
          m_inner_indices(dok_matrix.get_allocator()), m_outer_indices(dok_matrix.get_allocator()) {
        const size_type nnzs{dok_matrix.nnzs()};
        reserve(nnzs);
        m_outer_indices.reserve(dok_matrix.ncols() + 1);
        m_outer_indices.push_back(0);
        std::vector<
            std::pair<IndexPair<index_type>, value_type>,
            typename std::allocator_traits<allocator_type>::template rebind_alloc<
                std::pair<IndexPair<index_type>, value_type>>>
            column_major_dictionary(
                dok_matrix.dictionary().cbegin(), dok_matrix.dictionary().cend(),
                typename std::allocator_traits<allocator_type>::template rebind_alloc<
                    std::pair<IndexPair<index_type>, value_type>>{dok_matrix.get_allocator()}
            );
        std::ranges::sort(
            column_major_dictionary,
            [](const std::pair<IndexPair<index_type>, value_type>& a,
               const std::pair<IndexPair<index_type>, value_type>& b) static constexpr noexcept
                -> bool {
                constexpr IndexPairColumnMajorCompare<index_type> Compare{};
                return Compare(a.first, b.first);
            }
        );
        for (const auto& [index_pair, value] : column_major_dictionary) {
            const auto& [row, col] = index_pair;
            m_values.push_back(value);
            m_inner_indices.push_back(row);
            const size_type diff_col = col - m_outer_indices.size() + 1;
            for (size_type i{0}; i < diff_col; ++i) {
                m_outer_indices.push_back(m_values.size() - 1);
            }
        }
        for (size_type i{m_outer_indices.size()}; i < dok_matrix.ncols() + 1; ++i) {
            m_outer_indices.push_back(nnzs);
        }
    }

    [[using gnu: ]] operator DokMatrix<value_type, index_type, allocator_type>() const {
        const size_type nrows{m_nrows};
        const size_type ncols{m_outer_indices.size() - 1};
        DokMatrix<value_type, index_type, allocator_type> dok_matrix(nrows, ncols, get_allocator());
        for (size_type j{0}; j < ncols; ++j) {
            for (size_type offset(m_outer_indices[j]);
                 offset < static_cast<size_type>(m_outer_indices[j + 1]); ++offset) {
                const size_type i(m_inner_indices[offset]);
                dok_matrix.updateCoeff(i, j, m_values[offset]);
            }
        }
        return dok_matrix;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto nrows() const noexcept -> size_type {
        return m_nrows;
    }

    // One outer index more than columns, but none in a matrix moved from.
    [[using gnu: pure, always_inline]]
    auto ncols() const noexcept -> size_type {
        return m_outer_indices.empty() ? 0 : m_outer_indices.size() - 1;
    }

    [[using gnu: pure, always_inline]]
    auto nnzs() const noexcept -> size_type {
        return m_values.size();
    }

    // Keeps the elements inside both the old and the new shape, at their rows and columns.
    [[using gnu: ]]
    auto reshape(size_type nrows, size_type ncols) -> void {
        if (ncols >= m_outer_indices.size() - 1) {
            for (size_type i{m_outer_indices.size() - 1}; i < ncols; ++i) {
                m_outer_indices.push_back(m_outer_indices.back());
            }
        } else {
            m_outer_indices.resize(ncols + 1);
            m_values.resize(m_outer_indices.back());
            m_inner_indices.resize(m_outer_indices.back());
        }
        // Column by column, so that every column keeps its own elements: the old end of a column is
        // read before its new end overwrites it.
        if (nrows < m_nrows) {
            size_type j{0}, begin{0};
            for (size_type k{0}; k < ncols; ++k) {
                const auto end{static_cast<size_type>(m_outer_indices[k + 1])};
                for (size_type i{begin}; i < end; ++i) {
                    if (m_inner_indices[i] < static_cast<index_type>(nrows)) {
                        m_values[j] = m_values[i];
                        m_inner_indices[j] = m_inner_indices[i];
                        ++j;
                    }
                }
                m_outer_indices[k + 1] = static_cast<index_type>(j);
                begin = end;
            }
            m_values.resize(j);
            m_inner_indices.resize(j);
        }
        m_nrows = nrows;
        return;
    }

    [[using gnu: always_inline]]
    auto reserve(size_type capacity) -> void {
        m_values.reserve(capacity);
        m_inner_indices.reserve(capacity);
        return;
    }

    [[using gnu: always_inline]]
    auto clear() -> void {
        m_values.clear();
        m_inner_indices.clear();
        std::ranges::fill(m_outer_indices, 0);
        return;
    }

    [[using gnu: ]]
    auto compress() -> void {
        // Column by column, as in reshape().
        const size_type ncols{this->ncols()};
        size_type j{0}, begin{0};
        for (size_type k{0}; k < ncols; ++k) {
            const auto end{static_cast<size_type>(m_outer_indices[k + 1])};
            for (size_type i{begin}; i < end; ++i) {
                if (m_values[i] != value_type(0.0)) {
                    m_values[j] = m_values[i];
                    m_inner_indices[j] = m_inner_indices[i];
                    ++j;
                }
            }
            m_outer_indices[k + 1] = static_cast<index_type>(j);
            begin = end;
        }
        m_values.resize(j);
        m_inner_indices.resize(j);
        return;
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto coeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        const auto i{static_cast<index_type>(row)};
        const auto j{static_cast<index_type>(col)};
        if (static_cast<size_type>(i) >= m_nrows || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return static_cast<value_type>(0.0);
        }
        if (const auto search = std::find(
                m_inner_indices.cbegin() + m_outer_indices[j],
                m_inner_indices.cbegin() + m_outer_indices[j + 1], i
            );
            search != m_inner_indices.cbegin() + m_outer_indices[j + 1]) {
            return m_values[search - m_inner_indices.cbegin()];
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
        if (static_cast<size_type>(i) >= m_nrows || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return;
        }
        if (const auto search = std::find(
                m_inner_indices.cbegin() + m_outer_indices[j],
                m_inner_indices.cbegin() + m_outer_indices[j + 1], i
            );
            search != m_inner_indices.cbegin() + m_outer_indices[j + 1]) {
            m_values[search - m_inner_indices.cbegin()] = value;
        } else {
            const size_type inner_offset = std::ranges::upper_bound(
                                               m_inner_indices.cbegin() + m_outer_indices[j],
                                               m_inner_indices.cbegin() + m_outer_indices[j + 1], i
                                           ) -
                                           m_inner_indices.cbegin();
            m_values.insert(m_values.begin() + inner_offset, value);
            m_inner_indices.insert(m_inner_indices.begin() + inner_offset, i);
            for (auto outer_it = m_outer_indices.begin() + j + 1; outer_it != m_outer_indices.end();
                 ++outer_it) {
                ++(*outer_it);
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
        if (static_cast<size_type>(i) >= m_nrows || static_cast<size_type>(j) >= ncols())
            [[unlikely]] {
            return;
        }
        if (const auto search = std::find(
                m_inner_indices.cbegin() + m_outer_indices[j],
                m_inner_indices.cbegin() + m_outer_indices[j + 1], i
            );
            search != m_inner_indices.cbegin() + m_outer_indices[j + 1]) {
            const size_type inner_offset = search - m_inner_indices.cbegin();
            m_values.erase(m_values.begin() + inner_offset);
            m_inner_indices.erase(m_inner_indices.begin() + inner_offset);
            for (auto outer_it = m_outer_indices.begin() + j + 1; outer_it != m_outer_indices.end();
                 ++outer_it) {
                --(*outer_it);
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

    [[using gnu: pure, always_inline, leaf]]
    auto values() const noexcept -> std::span<const value_type> {
        return m_values;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto innerIndices() const noexcept -> std::span<const index_type> {
        return m_inner_indices;
    }

    [[using gnu: pure, always_inline, leaf]]
    auto outerIndices() const noexcept -> std::span<const index_type> {
        return m_outer_indices;
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<4>;

    size_type m_nrows{0};
    std::vector<value_type, allocator_type> m_values;
    std::vector<
        index_type,
        typename std::allocator_traits<allocator_type>::template rebind_alloc<index_type>>
        m_inner_indices;
    std::vector<
        index_type,
        typename std::allocator_traits<allocator_type>::template rebind_alloc<index_type>>
        m_outer_indices;
};

} // namespace basjoo::math

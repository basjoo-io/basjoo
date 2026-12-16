/**
 * @file cyclic_band_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Cyclic band matrices in LAPACK's column-major band storage.
 * @version 0.1
 * @date 2026-12-12
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <format>
#include <span>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/common/array.hpp"
#include "basjoo/common/macros.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/dok_matrix.hpp"
#include "basjoo/math/sparse/sparse_traits.hpp"

namespace basjoo::math {

// A square matrix of n rows whose NBands diagonals, K = (NBands - 1) / 2 on either side of the main
// one, wrap around: the lower ones go on in the top right corner, the upper ones in the bottom left
// one. It has no rows or at least NBands - 1, and is otherwise used and stored as BandMatrix.
//
// The wrapped elements take the slots that BandMatrix leaves unused: slot s of column j holds the
// element (j - K + s mod n, j). With NBands - 1 rows the first and the last slot of a column hold
// the same element, which is the sum of both.
template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    std::size_t NBands, Allocatory Alloc>
    requires(NRows == NCols) && (NCols == std::dynamic_extent || NBands != std::dynamic_extent) &&
            (NBands % 2 == 1) && (NBands == std::dynamic_extent || NRows >= NBands - 1)
class CyclicBandMatrix final {
  public:
    using value_type = typename SparseTraits<CyclicBandMatrix>::value_type;
    using index_type = typename SparseTraits<CyclicBandMatrix>::index_type;
    using reference = typename SparseTraits<CyclicBandMatrix>::reference;
    using const_reference = typename SparseTraits<CyclicBandMatrix>::const_reference;
    using size_type = typename SparseTraits<CyclicBandMatrix>::size_type;
    using difference_type = typename SparseTraits<CyclicBandMatrix>::difference_type;
    using allocator_type = typename SparseTraits<CyclicBandMatrix>::allocator_type;
    using extents_type = typename SparseTraits<CyclicBandMatrix>::extents_type;
    using mapping_type = typename SparseTraits<CyclicBandMatrix>::mapping_type;
    using band_extents_type = typename SparseTraits<CyclicBandMatrix>::band_extents_type;
    using band_mapping_type = typename SparseTraits<CyclicBandMatrix>::band_mapping_type;
    using storage_type = typename SparseTraits<CyclicBandMatrix>::storage_type;

    // Every element zero; dynamic rows and columns start at 0, a dynamic number of bands at 1.
    CyclicBandMatrix() noexcept : CyclicBandMatrix(allocator_type{}) {}
    CyclicBandMatrix(const CyclicBandMatrix& other) = default;
    auto operator=(const CyclicBandMatrix& other) -> CyclicBandMatrix& = default;
    CyclicBandMatrix(CyclicBandMatrix&& other) = default;
    auto operator=(CyclicBandMatrix&& other) -> CyclicBandMatrix& = default;
    ~CyclicBandMatrix() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (extents_type::rank_dynamic() == 0) {
            return allocator_type{};
        } else {
            return m_values.get_allocator();
        }
    }

    explicit CyclicBandMatrix(const allocator_type& alloc) noexcept
        : m_values(
              ::basjoo::common::createArray<
                  value_type, SparseTraits<CyclicBandMatrix>::kStaticSize>(alloc)
          ) {}

    // Every element zero.
    explicit CyclicBandMatrix(
        size_type nrows, size_type ncols, const allocator_type& alloc = {}
    ) noexcept(NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        requires(NBands != std::dynamic_extent)
        : CyclicBandMatrix(nrows, ncols, NBands, alloc) {}

    // Every element zero. nbands is odd, nrows == ncols is 0 or at least nbands - 1, and each size
    // equals the fixed one, if there is one.
    explicit CyclicBandMatrix(
        size_type nrows, size_type ncols, size_type nbands, const allocator_type& alloc = {}
    ) noexcept(NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        : m_mapping{extents_type{
              NRows == std::dynamic_extent ? nrows : NRows,
              NCols == std::dynamic_extent ? ncols : NCols
          }},
          m_band_mapping{band_extents_type{NBands == std::dynamic_extent ? nbands : NBands}},
          m_values(
              ::basjoo::common::createArray<
                  value_type, SparseTraits<CyclicBandMatrix>::kStaticSize>(
                  this->ncols() * this->nbands(), {}, alloc
              )
          ) {
#if BASJOO_CHECK_PARAMS == 1
        if (!isValidShape(nrows, ncols, nbands)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandMatrix requires an odd "
                    "number of bands, nrows == ncols, either 0 or at least nbands - 1, and the "
                    "sizes that its type fixes: nrows == {0:d}, ncols == {1:d}, nbands == {2:d}.",
                    nrows, ncols, nbands
                )
            );
        }
#endif
    }

    // dok_matrix is square. A dynamic number of bands becomes the smallest that holds every nonzero
    // element. A fixed one may leave some off the bands: they throw when BASJOO_CHECK_PARAMS is on,
    // and are dropped otherwise.
    CyclicBandMatrix(const DokMatrix<value_type, index_type, allocator_type>& dok_matrix)
        : CyclicBandMatrix(
              dok_matrix.nrows(), dok_matrix.ncols(), NBands == std::dynamic_extent ? 1 : NBands,
              dok_matrix.get_allocator()
          ) {
        if constexpr (NBands == std::dynamic_extent) {
            size_type k{0};
            for (const auto& [index_pair, value] : dok_matrix.dictionary()) {
                if (value != static_cast<value_type>(0.0)) {
                    const auto i{static_cast<size_type>(index_pair.row)};
                    const auto j{static_cast<size_type>(index_pair.col)};
                    const size_type d{i > j ? i - j : j - i};
                    k = std::max(k, std::min(d, ncols() - d));
                }
            }
            m_band_mapping = band_mapping_type{band_extents_type{2 * k + 1}};
            m_values.resize(ncols() * nbands(), static_cast<value_type>(0.0));
        }
        for (const auto& [index_pair, value] : dok_matrix.dictionary()) {
            if (value != static_cast<value_type>(0.0)) {
                updateCoeff(index_pair.row, index_pair.col, value);
            }
        }
    }

    // Holds the nonzero elements only.
    operator DokMatrix<value_type, index_type, allocator_type>() const {
        DokMatrix<value_type, index_type, allocator_type> dok_matrix(
            nrows(), ncols(), get_allocator()
        );
        dok_matrix.reserve(nnzs());
        const size_type k{nbands() / 2};
        const size_type num_distinct{ncols() + 1 == nbands() ? ncols() : nbands()};
        for (size_type j{0}; j < ncols(); ++j) {
            for (size_type s{0}; s < num_distinct; ++s) {
                const size_type i{(j + s + ncols() - k) % ncols()};
                const value_type value{coeff(i, j)};
                if (value != static_cast<value_type>(0.0)) {
                    dok_matrix.updateCoeff(i, j, value);
                }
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
    auto nbands() const noexcept -> size_type {
        return m_band_mapping.extents().extent(0);
    }

    // Counts the nonzero elements, in O(ncols * nbands).
    [[using gnu: pure]]
    auto nnzs() const noexcept -> size_type {
        const size_type k{nbands() / 2};
        const size_type num_distinct{ncols() + 1 == nbands() ? ncols() : nbands()};
        size_type count{0};
        for (size_type j{0}; j < ncols(); ++j) {
            for (size_type s{0}; s < num_distinct; ++s) {
                count += coeff((j + s + ncols() - k) % ncols(), j) != static_cast<value_type>(0.0)
                             ? 1
                             : 0;
            }
        }
        return count;
    }

    // Keeps the bands and the elements inside both shapes that are on the bands of both: the
    // corners move with the last row and column. Fixed rows and columns keep theirs. A shape this
    // type cannot take throws when BASJOO_CHECK_PARAMS is on, and is ignored otherwise.
    auto reshape(size_type nrows, size_type ncols) noexcept(
        NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS
    ) -> void {
        if (!isValidShape(nrows, ncols, nbands())) [[unlikely]] {
#if BASJOO_CHECK_PARAMS == 1
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandMatrix::reshape() "
                    "requires "
                    "nrows == ncols, either 0 or at least nbands() - 1, and equal to the size that "
                    "its type fixes: nrows == {0:d}, ncols == {1:d} while this->nrows() == {2:d}, "
                    "nbands() == {3:d}.",
                    nrows, ncols, this->nrows(), nbands()
                )
            );
#else
            return;
#endif
        }
        if constexpr (NCols == std::dynamic_extent) {
            CyclicBandMatrix resized(nrows, ncols, nbands(), get_allocator());
            const size_type k{nbands() / 2};
            for (size_type j{0}; j < std::min(ncols, this->ncols()); ++j) {
                for (size_type s{0}; s < nbands(); ++s) {
                    const size_type i{(j + s + this->ncols() - k) % this->ncols()};
                    if (i < nrows && resized.slotOf(i, j) < nbands()) {
                        resized.updateCoeff(i, j, coeff(i, j));
                    }
                }
            }
            *this = std::move(resized);
        }
        return;
    }

    // Does nothing: every element on the bands has its slot already.
    [[using gnu: always_inline, leaf]]
    auto reserve([[maybe_unused]] size_type capacity) noexcept -> void {}

    // Sets every element to zero.
    auto clear() noexcept -> void {
        std::ranges::fill(m_values, static_cast<value_type>(0.0));
        return;
    }

    // Does nothing: a zero on the bands takes up its slot as any other element does.
    [[using gnu: always_inline, leaf]]
    auto compress() noexcept -> void {}

    [[using gnu: pure, flatten, leaf, hot]]
    auto coeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        const auto i{static_cast<size_type>(static_cast<index_type>(row))};
        const auto j{static_cast<size_type>(static_cast<index_type>(col))};
        if (i >= nrows() || j >= ncols()) [[unlikely]] {
            return static_cast<value_type>(0.0);
        }
        const size_type s{slotOf(i, j)};
        if (s >= nbands()) {
            return static_cast<value_type>(0.0);
        }
        if (ncols() + 1 == nbands() && (s == 0 || s == ncols())) [[unlikely]] {
            return m_values[j * nbands()] + m_values[j * nbands() + ncols()];
        }
        return m_values[j * nbands() + s];
    }

    [[using gnu: flatten, leaf, hot]]
    auto updateCoeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col,
        const_reference value
    ) noexcept(!BASJOO_CHECK_PARAMS) -> void {
        const auto i{static_cast<size_type>(static_cast<index_type>(row))};
        const auto j{static_cast<size_type>(static_cast<index_type>(col))};
        if (i >= nrows() || j >= ncols()) [[unlikely]] {
            return;
        }
        const size_type s{slotOf(i, j)};
        if (s >= nbands()) [[unlikely]] {
#if BASJOO_CHECK_PARAMS == 1
            throw std::out_of_range(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandMatrix::updateCoeff() "
                    "requires an element on the bands: row == {0:d}, col == {1:d} while ncols() == "
                    "{2:d}, nbands() == {3:d}.",
                    i, j, ncols(), nbands()
                )
            );
#else
            return;
#endif
        }
        if (ncols() + 1 == nbands() && (s == 0 || s == ncols())) [[unlikely]] {
            m_values[j * nbands() + ncols() - s] = static_cast<value_type>(0.0);
        }
        m_values[j * nbands() + s] = value;
        return;
    }

    // Sets an element to zero. One off the bands is zero already.
    [[using gnu: flatten, leaf, hot]]
    auto eraseCoeff(
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) noexcept -> void {
        const auto i{static_cast<size_type>(static_cast<index_type>(row))};
        const auto j{static_cast<size_type>(static_cast<index_type>(col))};
        if (i >= nrows() || j >= ncols()) [[unlikely]] {
            return;
        }
        const size_type s{slotOf(i, j)};
        if (s >= nbands()) {
            return;
        }
        if (ncols() + 1 == nbands() && (s == 0 || s == ncols())) [[unlikely]] {
            m_values[j * nbands() + ncols() - s] = static_cast<value_type>(0.0);
        }
        m_values[j * nbands() + s] = static_cast<value_type>(0.0);
        return;
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator[](
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        return coeff(row, col);
    }

    // The nbands() slots of column j < ncols(), right behind those of column j - 1: slot s is the
    // element (j - K + s mod n, j).
    [[using gnu: pure, always_inline, hot]]
    auto col(size_type j) noexcept(!BASJOO_CHECK_PARAMS) -> std::span<value_type, NBands> {
#if BASJOO_CHECK_PARAMS == 1
        if (j >= ncols()) [[unlikely]] {
            throw std::out_of_range(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandMatrix::col() requires j "
                    "< ncols(): j == {0:d} while ncols() == {1:d}.",
                    j, ncols()
                )
            );
        }
#endif
        return std::span<value_type, NBands>(m_values.data() + j * nbands(), nbands());
    }

    [[using gnu: pure, always_inline, hot]]
    auto col(size_type j) const noexcept(!BASJOO_CHECK_PARAMS)
        -> std::span<const value_type, NBands> {
#if BASJOO_CHECK_PARAMS == 1
        if (j >= ncols()) [[unlikely]] {
            throw std::out_of_range(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandMatrix::col() requires j "
                    "< ncols(): j == {0:d} while ncols() == {1:d}.",
                    j, ncols()
                )
            );
        }
#endif
        return std::span<const value_type, NBands>(m_values.data() + j * nbands(), nbands());
    }

    // The elements alone when every size is fixed; otherwise the rows, columns and bands first.
    static constexpr auto serialize(auto& archive, auto& self) -> zpp::bits::errc {
        using archive_type = std::remove_cvref_t<decltype(archive)>;
        if constexpr (extents_type::rank_dynamic() == 0) {
            return archive(self.m_values);
        } else if constexpr (archive_type::kind() == zpp::bits::kind::out) {
            const size_type nrows{self.nrows()}, ncols{self.ncols()}, nbands{self.nbands()};
            return archive(nrows, ncols, nbands, self.m_values);
        } else {
            size_type nrows{0}, ncols{0}, nbands{0};
            auto result = archive(nrows, ncols, nbands, self.m_values);
            if (zpp::bits::success(result) &&
                (!isValidShape(nrows, ncols, nbands) || self.m_values.size() % nbands != 0 ||
                 self.m_values.size() / nbands != ncols)) [[unlikely]] {
                result = std::errc::invalid_argument;
            }
            if (zpp::bits::failure(result)) [[unlikely]] {
                self = CyclicBandMatrix(self.get_allocator());
                return result;
            }
            self.m_mapping = mapping_type{extents_type{nrows, ncols}};
            self.m_band_mapping = band_mapping_type{band_extents_type{nbands}};
            return {};
        }
    }

  private:
    friend zpp::bits::access;

    // Whether this type can take the shape.
    [[using gnu: const, always_inline, leaf]]
    static constexpr auto isValidShape(size_type nrows, size_type ncols, size_type nbands) noexcept
        -> bool {
        return (NCols == std::dynamic_extent || ncols == NCols) &&
               (NBands == std::dynamic_extent || nbands == NBands) && nbands % 2 == 1 &&
               nrows == ncols && (ncols == 0 || ncols + 1 >= nbands);
    }

    // The slot of the element (i, j) in column j, or at least nbands() off the bands.
    [[using gnu: pure, always_inline, leaf]]
    auto slotOf(size_type i, size_type j) const noexcept -> size_type {
        const size_type s{nbands() / 2 + i - j};
        if (s < nbands()) [[likely]] {
            return s;
        }
        return i < j ? s + ncols() : s - ncols();
    }

    BASJOO_NO_UNIQUE_ADDRESS mapping_type m_mapping{};
    BASJOO_NO_UNIQUE_ADDRESS band_mapping_type m_band_mapping{
        band_extents_type{NBands == std::dynamic_extent ? 1 : NBands}
    };
    storage_type m_values;
};

} // namespace basjoo::math

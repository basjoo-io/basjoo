/**
 * @file band_matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Band matrices in LAPACK's column-major band storage.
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

// A matrix that is zero outside NBands diagonals, K = (NBands - 1) / 2 on either side of the main
// one: 3 make it tridiagonal, 5 pentadiagonal. The elements live inline when every size is fixed,
// and in one buffer on Alloc otherwise.
//
// The storage is column-major, LAPACK's for general band matrices without the K rows its pivoting
// adds: each column takes NBands slots, and slot s of column j holds the element (j - K + s, j).
// The slots of the first and last columns that fall above or below the matrix hold no element, and
// nothing reads them.
//
// An index outside the matrix reads as zero and is ignored on writing, as in the other sparse
// matrices. So does an element off the bands, except that writing to it, even a zero, throws when
// BASJOO_CHECK_PARAMS is on.
//
// A matrix moved from can only be assigned to or destroyed, unless every size is fixed.
template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    std::size_t NBands, Allocatory Alloc>
    requires((NRows == std::dynamic_extent) == (NCols == std::dynamic_extent)) &&
            (NCols == std::dynamic_extent || NBands != std::dynamic_extent) && (NBands % 2 == 1)
class BandMatrix final {
  public:
    using value_type = typename SparseTraits<BandMatrix>::value_type;
    using index_type = typename SparseTraits<BandMatrix>::index_type;
    using reference = typename SparseTraits<BandMatrix>::reference;
    using const_reference = typename SparseTraits<BandMatrix>::const_reference;
    using size_type = typename SparseTraits<BandMatrix>::size_type;
    using difference_type = typename SparseTraits<BandMatrix>::difference_type;
    using allocator_type = typename SparseTraits<BandMatrix>::allocator_type;
    using extents_type = typename SparseTraits<BandMatrix>::extents_type;
    using mapping_type = typename SparseTraits<BandMatrix>::mapping_type;
    using band_extents_type = typename SparseTraits<BandMatrix>::band_extents_type;
    using band_mapping_type = typename SparseTraits<BandMatrix>::band_mapping_type;
    using storage_type = typename SparseTraits<BandMatrix>::storage_type;

    // Every element zero; dynamic rows and columns start at 0, a dynamic number of bands at 1.
    BandMatrix() noexcept : BandMatrix(allocator_type{}) {}
    BandMatrix(const BandMatrix& other) = default;
    auto operator=(const BandMatrix& other) -> BandMatrix& = default;
    BandMatrix(BandMatrix&& other) = default;
    auto operator=(BandMatrix&& other) -> BandMatrix& = default;
    ~BandMatrix() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (extents_type::rank_dynamic() == 0) {
            return allocator_type{};
        } else {
            return m_values.get_allocator();
        }
    }

    explicit BandMatrix(const allocator_type& alloc) noexcept
        : m_values(
              ::basjoo::common::createArray<value_type, SparseTraits<BandMatrix>::kStaticSize>(
                  alloc
              )
          ) {}

    // Every element zero.
    explicit BandMatrix(
        size_type nrows, size_type ncols, const allocator_type& alloc = {}
    ) noexcept(NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        requires(NBands != std::dynamic_extent)
        : BandMatrix(nrows, ncols, NBands, alloc) {}

    // Every element zero. nbands is odd, and each size equals the fixed one, if there is one.
    explicit BandMatrix(
        size_type nrows, size_type ncols, size_type nbands, const allocator_type& alloc = {}
    ) noexcept(NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS)
        : m_mapping{extents_type{
              NRows == std::dynamic_extent ? nrows : NRows,
              NCols == std::dynamic_extent ? ncols : NCols
          }},
          m_band_mapping{band_extents_type{NBands == std::dynamic_extent ? nbands : NBands}},
          m_values(
              ::basjoo::common::createArray<value_type, SparseTraits<BandMatrix>::kStaticSize>(
                  this->ncols() * this->nbands(), {}, alloc
              )
          ) {
#if BASJOO_CHECK_PARAMS == 1
        if (!isValidShape(nrows, ncols, nbands)) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::BandMatrix requires an odd number "
                    "of bands and the sizes that its type fixes: nrows == {0:d}, ncols == {1:d}, "
                    "nbands == {2:d}.",
                    nrows, ncols, nbands
                )
            );
        }
#endif
    }

    // A dynamic number of bands becomes the smallest that holds every nonzero element. A fixed one
    // may leave some off the bands: they throw when BASJOO_CHECK_PARAMS is on, and are dropped
    // otherwise.
    BandMatrix(const DokMatrix<value_type, index_type, allocator_type>& dok_matrix)
        : BandMatrix(
              dok_matrix.nrows(), dok_matrix.ncols(), NBands == std::dynamic_extent ? 1 : NBands,
              dok_matrix.get_allocator()
          ) {
        if constexpr (NBands == std::dynamic_extent) {
            size_type k{0};
            for (const auto& [index_pair, value] : dok_matrix.dictionary()) {
                if (value != static_cast<value_type>(0.0)) {
                    const auto i{static_cast<size_type>(index_pair.row)};
                    const auto j{static_cast<size_type>(index_pair.col)};
                    k = std::max(k, i > j ? i - j : j - i);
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
        for (size_type j{0}; j < ncols(); ++j) {
            for (size_type i{j > k ? j - k : 0}; i < std::min(j + k + 1, nrows()); ++i) {
                const value_type value{m_values[j * nbands() + k + i - j]};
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
        size_type count{0};
        for (size_type j{0}; j < ncols(); ++j) {
            for (size_type i{j > k ? j - k : 0}; i < std::min(j + k + 1, nrows()); ++i) {
                count += m_values[j * nbands() + k + i - j] != static_cast<value_type>(0.0) ? 1 : 0;
            }
        }
        return count;
    }

    // Keeps the bands and the elements inside both the old and the new shape. Fixed rows and
    // columns keep theirs: another shape throws when BASJOO_CHECK_PARAMS is on, and is ignored
    // otherwise.
    auto reshape(size_type nrows, size_type ncols) noexcept(
        NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS
    ) -> void {
        if (!isValidShape(nrows, ncols, nbands())) [[unlikely]] {
#if BASJOO_CHECK_PARAMS == 1
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::BandMatrix::reshape() requires the "
                    "rows and columns that its type fixes: nrows == {0:d} while this->nrows() == "
                    "{1:d}, ncols == {2:d} while this->ncols() == {3:d}.",
                    nrows, this->nrows(), ncols, this->ncols()
                )
            );
#else
            return;
#endif
        }
        if constexpr (NCols == std::dynamic_extent) {
            // A slot outside the old shape may hold anything, one outside the new shape may come
            // back inside later: both are zeroed. Above the matrix, j + s - k wraps around.
            const size_type w{nbands()};
            const size_type k{w / 2};
            const size_type num_rows{std::min(nrows, this->nrows())};
            m_values.resize(ncols * w, static_cast<value_type>(0.0));
            for (size_type j{0}; j < std::min(ncols, this->ncols()); ++j) {
                for (size_type s{0}; s < w; ++s) {
                    if (j + s - k >= num_rows) {
                        m_values[j * w + s] = static_cast<value_type>(0.0);
                    }
                }
            }
            m_mapping = mapping_type{extents_type{nrows, ncols}};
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
        const size_type s{nbands() / 2 + i - j};
        return s < nbands() ? m_values[j * nbands() + s] : static_cast<value_type>(0.0);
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
        const size_type s{nbands() / 2 + i - j};
        if (s >= nbands()) [[unlikely]] {
#if BASJOO_CHECK_PARAMS == 1
            throw std::out_of_range(
                std::format(
                    "Invalid arguments detected! basjoo::math::BandMatrix::updateCoeff() requires "
                    "an element on the bands: row == {0:d}, col == {1:d} while nbands() == {2:d}.",
                    i, j, nbands()
                )
            );
#else
            return;
#endif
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
        const size_type s{nbands() / 2 + i - j};
        if (s < nbands()) {
            m_values[j * nbands() + s] = static_cast<value_type>(0.0);
        }
        return;
    }

    [[using gnu: pure, always_inline, hot]]
    auto operator[](
        std::convertible_to<index_type> auto row, std::convertible_to<index_type> auto col
    ) const noexcept -> value_type {
        return coeff(row, col);
    }

    // The nbands() slots of column j < ncols(), right behind those of column j - 1: slot s is the
    // element (j - K + s, j). A value written to a slot above or below the matrix has no effect.
    [[using gnu: pure, always_inline, hot]]
    auto col(size_type j) noexcept(!BASJOO_CHECK_PARAMS) -> std::span<value_type, NBands> {
#if BASJOO_CHECK_PARAMS == 1
        if (j >= ncols()) [[unlikely]] {
            throw std::out_of_range(
                std::format(
                    "Invalid arguments detected! basjoo::math::BandMatrix::col() requires j < "
                    "ncols(): j == {0:d} while ncols() == {1:d}.",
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
                    "Invalid arguments detected! basjoo::math::BandMatrix::col() requires j < "
                    "ncols(): j == {0:d} while ncols() == {1:d}.",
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
                self = BandMatrix(self.get_allocator());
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
        return (NRows == std::dynamic_extent || nrows == NRows) &&
               (NCols == std::dynamic_extent || ncols == NCols) &&
               (NBands == std::dynamic_extent || nbands == NBands) && nbands % 2 == 1;
    }

    BASJOO_NO_UNIQUE_ADDRESS mapping_type m_mapping{};
    BASJOO_NO_UNIQUE_ADDRESS band_mapping_type m_band_mapping{
        band_extents_type{NBands == std::dynamic_extent ? 1 : NBands}
    };
    storage_type m_values;
};

} // namespace basjoo::math

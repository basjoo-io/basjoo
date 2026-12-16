/**
 * @file matrix.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-03-31
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <array>
#include <cstddef>
#include <mdspan>
#include <span>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/common/array.hpp"
#include "basjoo/common/macros.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/dense_trait.hpp"
#include "basjoo/math/dense/matrix_base.hpp"

namespace basjoo::math {

// The elements live inline when the shape is fixed, and in one buffer on Alloc otherwise. As in
// std::mdspan, only rank(), rank_dynamic() and static_extent() need no object.
//
// A matrix moved from can only be assigned to or destroyed, unless its shape is fixed.
template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NCols,
    DenseLayout Layout, Allocatory Alloc>
    requires((NRows == std::dynamic_extent) == (NCols == std::dynamic_extent))
class Matrix final : public MatrixBase<false> {
  public:
    using element_type = typename DenseTrait<Matrix>::element_type;
    using value_type = typename DenseTrait<Matrix>::value_type;
    using pointer = typename DenseTrait<Matrix>::pointer;
    using const_pointer = typename DenseTrait<Matrix>::const_pointer;
    using reference = typename DenseTrait<Matrix>::reference;
    using const_reference = typename DenseTrait<Matrix>::const_reference;
    using extents_type = typename DenseTrait<Matrix>::extents_type;
    using layout_type = typename DenseTrait<Matrix>::layout_type;
    using allocator_type = typename DenseTrait<Matrix>::allocator_type;
    using size_type = typename DenseTrait<Matrix>::size_type;
    using difference_type = typename DenseTrait<Matrix>::difference_type;
    using index_type = typename DenseTrait<Matrix>::index_type;
    using rank_type = typename DenseTrait<Matrix>::rank_type;
    using mapping_type = typename DenseTrait<Matrix>::mapping_type;
    using storage_type = typename DenseTrait<Matrix>::storage_type;

    [[using gnu: always_inline]]
    constexpr Matrix() = default;
    constexpr Matrix(const Matrix& other) = default;
    constexpr auto operator=(const Matrix& other) -> Matrix& = default;
    constexpr Matrix(Matrix&& other) = default;
    constexpr auto operator=(Matrix&& other) -> Matrix& = default;
    constexpr ~Matrix() = default;

    [[using gnu: pure, always_inline]]
    constexpr auto get_allocator() const noexcept -> allocator_type {
        if constexpr (rank_dynamic() == 0) {
            return allocator_type{};
        } else {
            return m_data.get_allocator();
        }
    }

    [[using gnu: always_inline]]
    constexpr explicit Matrix(const allocator_type& alloc) noexcept
        : m_data(
              ::basjoo::common::createArray<value_type, DenseTrait<Matrix>::kStaticSize>(alloc)
          ) {}

    [[using gnu: always_inline]]
    constexpr explicit Matrix(
        index_type rows, index_type cols, const allocator_type& alloc = {}
    ) noexcept(rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS)
        : Matrix(rows, cols, value_type(0.0), alloc) {}

    [[using gnu: always_inline]]
    constexpr explicit Matrix(
        index_type rows, index_type cols, const_reference value, const allocator_type& alloc = {}
    ) noexcept(rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS)
        : m_mapping{extents_type{
              NRows == std::dynamic_extent ? rows : static_cast<index_type>(NRows),
              NCols == std::dynamic_extent ? cols : static_cast<index_type>(NCols)
          }},
          m_data(
              ::basjoo::common::createArray<value_type, DenseTrait<Matrix>::kStaticSize>(
                  static_cast<size_type>(rows) * static_cast<size_type>(cols), value, alloc
              )
          ) {
#if BASJOO_CHECK_PARAMS == 1
        if (rows != nrows() || cols != ncols()) [[unlikely]] {
            throw std::invalid_argument("Matrix constructor: mismatch matrix sizes detected.");
        }
#endif
    }

    template <typename T>
        requires std::same_as<std::remove_cv_t<typename T::value_type>, value_type> &&
                 (T::rank() == 2)
    [[using gnu: always_inline]]
    constexpr explicit Matrix(const T& matrix_like, const allocator_type& alloc = {}) noexcept(
        rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS
    )
        : Matrix(
              static_cast<index_type>(matrix_like.extent(0)),
              static_cast<index_type>(matrix_like.extent(1)), alloc
          ) {
        using other_index_type = typename T::index_type;

        for (index_type i{0}; i < nrows(); ++i) {
            for (index_type j{0}; j < ncols(); ++j) {
                operator[](i, j) =
                    matrix_like[static_cast<other_index_type>(i), static_cast<other_index_type>(j)];
            }
        }
    }

    [[using gnu: pure, always_inline]]
    constexpr operator std::mdspan<value_type, extents_type, layout_type>() noexcept {
        return {data(), mapping()};
    }

    [[using gnu: pure, always_inline]]
    constexpr operator std::mdspan<const value_type, extents_type, layout_type>() const noexcept {
        return {data(), mapping()};
    }

    [[using gnu: pure, always_inline]]
    constexpr operator std::mdspan<
        value_type, std::dextents<index_type, 2>, std::layout_stride>() noexcept {
        return {data(), strided_mapping()};
    }

    [[using gnu: pure, always_inline]]
    constexpr operator std::mdspan<
        const value_type, std::dextents<index_type, 2>, std::layout_stride>() const noexcept {
        return {data(), strided_mapping()};
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto rank() noexcept -> rank_type {
        return extents_type::rank();
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto rank_dynamic() noexcept -> rank_type {
        return extents_type::rank_dynamic();
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto static_extent(rank_type r) noexcept -> std::size_t {
        return extents_type::static_extent(r);
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto extents() const noexcept -> const extents_type& {
        return m_mapping.extents();
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto mapping() const noexcept -> const mapping_type& {
        return m_mapping;
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto extent(rank_type r) const noexcept -> index_type {
        return m_mapping.extents().extent(r);
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto nrows() const noexcept -> index_type {
        return m_mapping.extents().extent(0);
    }

    [[using gnu: pure, always_inline, leaf]]
    constexpr auto ncols() const noexcept -> index_type {
        return m_mapping.extents().extent(1);
    }

    [[using gnu: pure, always_inline]]
    constexpr auto size() const noexcept -> size_type {
        return m_data.size();
    }

    // From the extents, not the mapping's stride(): libc++ computes it in a loop, which Clang does
    // not resolve for a dynamic layout_right.
    [[using gnu: pure, always_inline, leaf]]
    constexpr auto stride(rank_type r) const noexcept -> index_type {
        if constexpr (std::is_same_v<layout_type, std::layout_left>) {
            return r == 0 ? index_type{1} : m_mapping.extents().extent(0);
        } else {
            return r == 0 ? m_mapping.extents().extent(1) : index_type{1};
        }
    }

    [[using gnu: pure, always_inline]]
    constexpr auto is_unique() const noexcept -> bool {
        return mapping_type::is_unique();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto is_exhaustive() const noexcept -> bool {
        return mapping_type::is_exhaustive();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto is_strided() const noexcept -> bool {
        return mapping_type::is_strided();
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto is_always_unique() noexcept -> bool {
        return mapping_type::is_always_unique();
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto is_always_exhaustive() noexcept -> bool {
        return mapping_type::is_always_exhaustive();
    }

    [[using gnu: const, always_inline, leaf]]
    static constexpr auto is_always_strided() noexcept -> bool {
        return mapping_type::is_always_strided();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto data() noexcept -> pointer {
        return m_data.data();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto data() const noexcept -> const_pointer {
        return m_data.data();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto data_handle() noexcept -> pointer {
        return m_data.data();
    }

    [[using gnu: pure, always_inline]]
    constexpr auto data_handle() const noexcept -> const_pointer {
        return m_data.data();
    }

    // The storage: a dynamic shape becomes one column under layout_left and one row under
    // layout_right, which reshape() can then change into any shape of count elements.
    [[using gnu: always_inline]]
    constexpr auto resize([[maybe_unused]] size_type count) noexcept(
        rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS
    ) -> void {
        if constexpr (rank_dynamic() == 0) {
#if BASJOO_CHECK_PARAMS == 1
            if (count != size()) [[unlikely]] {
                throw std::invalid_argument("Matrix::resize: size mismatches");
            }
#endif
        } else {
            m_data.resize(count);
            m_data.shrink_to_fit();
            const auto n{static_cast<index_type>(count)};
            if constexpr (std::is_same_v<layout_type, std::layout_left>) {
                m_mapping = mapping_type{extents_type{n, index_type{1}}};
            } else {
                m_mapping = mapping_type{extents_type{index_type{1}, n}};
            }
        }
        return;
    }

    // A dynamic shape reallocates, keeping the elements at the start of the storage.
    [[using gnu: always_inline]]
    constexpr auto reshape(index_type rows, index_type cols) noexcept(
        rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS
    ) -> void {
        if constexpr (rank_dynamic() == 0) {
#if BASJOO_CHECK_PARAMS == 1
            if (rows != nrows() || cols != ncols()) [[unlikely]] {
                throw std::invalid_argument("Matrix reshape: mismatch matrix sizes detected.");
            }
#endif
        } else {
            m_data.resize(static_cast<size_type>(rows) * static_cast<size_type>(cols));
            m_data.shrink_to_fit();
            m_mapping = mapping_type{extents_type{rows, cols}};
        }
        return;
    }

    [[using gnu: always_inline]]
    constexpr auto reshape(const extents_type& shape) noexcept(
        rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS
    ) -> void {
        reshape(shape.extent(0), shape.extent(1));
        return;
    }

    [[using gnu: always_inline]]
    constexpr auto assign(index_type rows, index_type cols, const_reference value) noexcept(
        rank_dynamic() == 0 && !BASJOO_CHECK_PARAMS
    ) -> void {
        if constexpr (rank_dynamic() == 0) {
#if BASJOO_CHECK_PARAMS == 1
            if (rows != nrows() || cols != ncols()) [[unlikely]] {
                throw std::invalid_argument("Matrix assign: mismatch matrix sizes detected.");
            }
#endif
            m_data.fill(value);
        } else {
            m_data.assign(static_cast<size_type>(rows) * static_cast<size_type>(cols), value);
            m_data.shrink_to_fit();
            m_mapping = mapping_type{extents_type{rows, cols}};
        }
        return;
    }

    // The elements alone when the shape is fixed; otherwise the rows and columns first.
    static constexpr auto serialize(auto& archive, auto& self) -> zpp::bits::errc {
        using archive_type = std::remove_cvref_t<decltype(archive)>;

        if constexpr (rank_dynamic() == 0) {
            return archive(self.m_data);
        } else if constexpr (archive_type::kind() == zpp::bits::kind::out) {
            const index_type rows{self.nrows()}, cols{self.ncols()};
            return archive(rows, cols, self.m_data);
        } else {
            index_type rows{0}, cols{0};
            auto result = archive(rows, cols, self.m_data);
            // A division, as the product of the rows and columns may overflow.
            const std::size_t size{self.m_data.size()};
            if (zpp::bits::success(result) &&
                (std::cmp_less(rows, 0) || std::cmp_less(cols, 0) ||
                 (rows == 0 ? size != 0
                            : size % static_cast<std::size_t>(rows) != 0 ||
                                  std::cmp_not_equal(size / static_cast<std::size_t>(rows), cols))))
                [[unlikely]] {
                result = std::errc::invalid_argument;
            }
            if (zpp::bits::failure(result)) [[unlikely]] {
                self = Matrix(self.get_allocator());
                return result;
            }
            self.m_mapping = mapping_type{extents_type{rows, cols}};
            return {};
        }
    }

  private:
    friend zpp::bits::access;

    [[using gnu: pure, always_inline]]
    constexpr auto strided_mapping() const noexcept
        -> std::layout_stride::mapping<std::dextents<index_type, 2>> {
        return {
            std::dextents<index_type, 2>{nrows(), ncols()},
            std::array<index_type, 2>{stride(0), stride(1)}
        };
    }

    BASJOO_NO_UNIQUE_ADDRESS mapping_type m_mapping{};
    alignas(
        NRows == std::dynamic_extent ? alignof(storage_type)
                                     : kDenseAlignment<value_type, NRows * NCols>
    ) storage_type m_data{};
};

} // namespace basjoo::math

// Matrix<T, Index, 2, 2> and Matrix<T, Index, 3, 3> are partial specializations: make them visible
// wherever the primary template is, so that no translation unit instantiates the primary for 2x2
// or 3x3.
#include "basjoo/math/dense/mat22.hpp"
#include "basjoo/math/dense/mat33.hpp"

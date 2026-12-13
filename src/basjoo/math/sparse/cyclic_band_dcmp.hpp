/**
 * @file cyclic_band_dcmp.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief The LU decomposition of cyclic band matrices.
 * @version 0.1
 * @date 2026-12-12
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/band_dcmp.hpp"
#include "basjoo/math/sparse/cyclic_band_matrix.hpp"

// As in band_dcmp.hpp.
#if defined(__GNUC__)
#define BASJOO_UNROLL _Pragma("GCC unroll 8")
#else
#define BASJOO_UNROLL
#endif

namespace basjoo::math {

// The LU decomposition of a CyclicBandMatrix: in its own storage, plus (n - K) x 2 K elements for
// the last K columns of U and rows of L, which the corners fill in, K = (NBands - 1) / 2. It does
// not pivot either: see BandDcmp.
template <SparseMatArithmetic T>
class CyclicBandDcmp;

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NBands,
    Allocatory Alloc>
class CyclicBandDcmp<CyclicBandMatrix<Scalar, Index, NRows, NRows, NBands, Alloc>> final {
  public:
    using matrix_type = CyclicBandMatrix<Scalar, Index, NRows, NRows, NBands, Alloc>;
    using value_type = typename matrix_type::value_type;
    using size_type = typename matrix_type::size_type;
    using allocator_type = typename matrix_type::allocator_type;

    CyclicBandDcmp() noexcept = delete;
    CyclicBandDcmp(const CyclicBandDcmp& other) noexcept = delete;
    auto operator=(const CyclicBandDcmp& other) noexcept -> CyclicBandDcmp& = delete;
    CyclicBandDcmp(CyclicBandDcmp&& other) noexcept = delete;
    auto operator=(CyclicBandDcmp&& other) noexcept -> CyclicBandDcmp& = delete;
    ~CyclicBandDcmp() noexcept = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_lu.get_allocator();
    }

    // NOLINTBEGIN(readability-function-cognitive-complexity)
    // matrix has at least 1 row.
    explicit CyclicBandDcmp(matrix_type matrix) noexcept(
        NRows != std::dynamic_extent && !BASJOO_CHECK_PARAMS
    )
        : m_lu(std::move(matrix)),
          m_border(
              ::basjoo::common::createArray<value_type, kNumBorderElements>(
                  (m_lu.nrows() - std::min(m_lu.nrows(), m_lu.nbands() / 2)) * (m_lu.nbands() - 1),
                  {}, get_allocator()
              )
          ) {
#if BASJOO_CHECK_PARAMS == 1
        if (m_lu.nrows() == 0) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandDcmp requires a matrix of "
                    "at least 1 row: matrix.nrows() == {0:d}.",
                    m_lu.nrows()
                )
            );
        }
#endif
        // A bordered LU of n >= 2 half rows. The m = n - half leading rows and columns are a plain
        // band matrix, whose L and U replace it as in BandDcmp. The rest of the last half columns
        // of U and of the last half rows of L, full above and left of their last half x half block,
        // goes to the border, zero at first: record j, 2 half long, is row j of the former, then
        // column j of the latter. The Schur complement takes the slots of that last block and is
        // factored there.
        using real_type = decltype(std::abs(std::declval<value_type>()));
        constexpr real_type kTiny{std::numeric_limits<real_type>::min()};
        value_type* const a{m_lu.col(0).data()};
        value_type* const border{m_border.data()};
        const size_type n{m_lu.nrows()};
        const size_type width{m_lu.nbands()};
        const size_type half{width / 2};
        const size_type m{n - half};

        // The border starts as A's. A second slot of the same element, if any, adds to the first.
        for (size_type j{0}; j < half; ++j) { // from above row 0: row n + j - r
            for (size_type r{j + 1}; r <= half; ++r) {
                border[j * 2 * half + half + (half + j - r)] = a[j * width + half - r];
            }
        }
        for (size_type j{m}; j < n; ++j) {
            for (size_type r{n - j}; r <= half; ++r) { // from below row n - 1: row j + r - n
                border[(j + r - n) * 2 * half + (j - m)] = a[j * width + half + r];
            }
            for (size_type r{j - m + 1}; r <= half; ++r) { // row j - r < m
                value_type& upper{border[(j - r) * 2 * half + (j - m)]};
                upper = upper + a[j * width + half - r];
            }
        }
        for (size_type j{m - half}; j < m; ++j) {
            for (size_type r{m - j}; r <= half; ++r) { // row j + r >= m
                value_type& lower{border[j * 2 * half + half + (j + r - m)]};
                lower = lower + a[j * width + half + r];
            }
        }

        // The border decays along the band, and subnormal numbers are slow. Each record follows
        // from the K before it, so once K in a row are below the smallest normal number, the next
        // ones are zero, up to the last K, where the border is not empty at first. Fewer than K do
        // not tell: a zero in A may empty a record between two that are not.
        size_type live{m};
        size_type num_dead{0};
        const size_type num_plain{detail::kUnrollBands<NBands> ? half : m};
        for (size_type j{0}; j < num_plain; ++j) {
            value_type* const q{a + j * width + half};
            for (size_type t{j > half ? j - half : 0}; t < j; ++t) {
                const value_type* const l{a + t * width + half};
                value_type* const u{q - (j - t)};
                for (size_type r{1}; r <= half; ++r) {
                    u[r] = u[r] - l[r] * u[0];
                }
            }
            for (size_type r{1}; r <= half; ++r) {
                q[r] = q[r] / q[0];
            }
            if (j >= live && j < m - half) {
                continue;
            }
            value_type* const record{border + j * 2 * half};
            bool is_dead{true}; // a NaN keeps the record alive
            for (size_type c{0}; c < half; ++c) {
                value_type& upper{record[c]};
                value_type& lower{record[half + c]};
                for (size_type t{j > half ? j - half : 0}; t < j; ++t) {
                    upper = upper - a[t * width + half + (j - t)] * border[t * 2 * half + c];
                    lower = lower - border[t * 2 * half + half + c] * a[j * width + half - (j - t)];
                }
                lower = lower / q[0];
                is_dead = is_dead && std::abs(upper) < kTiny && std::abs(lower) < kTiny;
            }
            num_dead = is_dead ? num_dead + 1 : 0;
            if (num_dead >= half) {
                live = j + 1;
                std::fill_n(record, 2 * half, value_type{0});
            }
            for (size_type y{0}; y < half; ++y) {
                for (size_type x{0}; x < half; ++x) {
                    value_type& schur{a[(m + y) * width + half + x - y]};
                    schur = schur - record[half + x] * record[y];
                }
            }
        }
        if constexpr (detail::kUnrollBands<NBands>) {
            constexpr size_type kHalf{NBands / 2};
            // The last kHalf columns of L as in BandDcmp, the last kHalf records, nearest first,
            // and the Schur complement by rows.
            std::array<std::array<value_type, kHalf>, kHalf> l, upper, lower, schur;
            BASJOO_UNROLL for (size_type t{0}; t < kHalf; ++t) {
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                    l[t][r] = a[t * NBands + kHalf + 1 + r];
                    upper[t][r] = border[(kHalf - 1 - t) * 2 * kHalf + r];
                    lower[t][r] = border[(kHalf - 1 - t) * 2 * kHalf + kHalf + r];
                    schur[t][r] = a[(m + r) * NBands + kHalf + t - r];
                }
            }
            for (size_type j{kHalf}; j < m; ++j) {
                value_type* const q{a + j * NBands};
                std::array<value_type, NBands> c;
                BASJOO_UNROLL for (size_type s{0}; s < NBands; ++s) { c[s] = q[s]; }
                BASJOO_UNROLL for (size_type t{0}; t < kHalf; ++t) {
                    BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                        c[t + 1 + r] = c[t + 1 + r] - l[t][r] * c[t];
                    }
                }
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                    c[kHalf + 1 + r] = c[kHalf + 1 + r] / c[kHalf];
                }
                BASJOO_UNROLL for (size_type s{1}; s < NBands; ++s) { q[s] = c[s]; }
                if (j < live || j >= m - kHalf) [[likely]] {
                    value_type* const record{border + j * 2 * kHalf};
                    std::array<value_type, kHalf> x, y;
                    BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                        x[i] = record[i];
                        y[i] = record[kHalf + i];
                    }
                    BASJOO_UNROLL for (size_type t{0}; t < kHalf; ++t) {
                        BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                            x[i] = x[i] - l[kHalf - 1 - t][t] * upper[t][i];
                            y[i] = y[i] - lower[t][i] * c[kHalf - 1 - t];
                        }
                    }
                    bool is_dead{true}; // a NaN keeps the record alive
                    BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                        y[i] = y[i] / c[kHalf];
                        is_dead = is_dead && std::abs(x[i]) < kTiny && std::abs(y[i]) < kTiny;
                    }
                    num_dead = is_dead ? num_dead + 1 : 0;
                    if (num_dead >= kHalf) [[unlikely]] {
                        live = j + 1;
                        BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                            x[i] = value_type{0};
                            y[i] = value_type{0};
                        }
                        BASJOO_UNROLL for (size_type t{0}; t < kHalf; ++t) {
                            upper[t] = x;
                            lower[t] = y;
                        }
                    }
                    BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                        record[i] = x[i];
                        record[kHalf + i] = y[i];
                    }
                    BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                        BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                            schur[r][i] = schur[r][i] - y[r] * x[i];
                        }
                    }
                    BASJOO_UNROLL for (size_type t{kHalf - 1}; t > 0; --t) {
                        BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                            upper[t][i] = upper[t - 1][i];
                            lower[t][i] = lower[t - 1][i];
                        }
                    }
                    BASJOO_UNROLL for (size_type i{0}; i < kHalf; ++i) {
                        upper[0][i] = x[i];
                        lower[0][i] = y[i];
                    }
                }
                BASJOO_UNROLL for (size_type t{0}; t + 1 < kHalf; ++t) {
                    BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) { l[t][r] = l[t + 1][r]; }
                }
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                    l[kHalf - 1][r] = c[kHalf + 1 + r];
                }
            }
            for (size_type y{0}; y < kHalf; ++y) {
                for (size_type x{0}; x < kHalf; ++x) {
                    a[(m + y) * NBands + kHalf + x - y] = schur[x][y];
                }
            }
        }
        for (size_type y{0}; y < half; ++y) {
            value_type* const l{a + (m + y) * width + half};
            for (size_type x{1}; x < half - y; ++x) {
                l[x] = l[x] / l[0];
            }
            for (size_type z{1}; z < half - y; ++z) {
                value_type* const u{l + z * (width - 1)};
                for (size_type x{1}; x < half - y; ++x) {
                    u[x] = u[x] - l[x] * u[0];
                }
            }
        }
    }
    // NOLINTEND(readability-function-cognitive-complexity)

    // Solves for each column of a matrix b.
    [[using gnu: flatten, hot]] [[nodiscard]]
    auto solve(MatSolveRhs<matrix_type> auto b) const noexcept(
        !BASJOO_CHECK_PARAMS &&
        std::is_nothrow_copy_constructible_v<std::remove_cvref_t<decltype(b[0])>>
    ) -> decltype(b) {
        using rhs_type = decltype(b);
        using element_type = typename rhs_type::value_type;
        size_type nrhs{1}, stride{0}, inc{1};
        if constexpr (MatArithmetic<rhs_type>) {
            nrhs = static_cast<size_type>(b.ncols());
            stride = static_cast<size_type>(b.stride(1));
            inc = static_cast<size_type>(b.stride(0));
        }
#if BASJOO_CHECK_PARAMS == 1
        size_type nrows;
        if constexpr (VecArithmetic<rhs_type> || MatArithmetic<rhs_type>) {
            nrows = static_cast<size_type>(b.extent(0));
        } else {
            nrows = static_cast<size_type>(b.size());
        }
        if (nrows != m_lu.nrows()) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::CyclicBandDcmp::solve() requires b "
                    "to have as many rows as the matrix: b has {0:d} while the matrix has {1:d}.",
                    nrows, m_lu.nrows()
                )
            );
        }
#endif
        const value_type* const lu{m_lu.col(0).data()};
        const value_type* const border{m_border.data()};
        const size_type width{m_lu.nbands()};
        const size_type half{width / 2};
        const size_type m{m_lu.nrows() - half};
        for (size_type c{0}; c < nrhs; ++c) {
            auto* const x{b.data() + c * stride};
            auto* const z{x + m * inc};
            // L: its band, its last rows, then the Schur complement.
            detail::solveBandLower<NBands>(lu, m, width, x, inc);
            if constexpr (detail::kUnrollBands<NBands>) {
                constexpr size_type kHalf{NBands / 2};
                std::array<element_type, kHalf> y;
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) { y[r] = z[r * inc]; }
                for (size_type j{0}; j < m; ++j) {
                    const value_type* const lower{border + j * 2 * kHalf + kHalf};
                    const element_type xj{x[j * inc]};
                    BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                        y[r] = y[r] - lower[r] * xj;
                    }
                }
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) { z[r * inc] = y[r]; }
            } else {
                for (size_type j{0}; j < m; ++j) {
                    const value_type* const lower{border + j * 2 * half + half};
                    for (size_type r{0}; r < half; ++r) {
                        z[r * inc] = z[r * inc] - lower[r] * x[j * inc];
                    }
                }
            }
            detail::solveBandLower<std::dynamic_extent>(lu + m * width, half, width, z, inc);
            // U: the Schur complement, its last columns, then its band.
            detail::solveBandUpper<std::dynamic_extent>(lu + m * width, half, width, z, inc);
            if constexpr (detail::kUnrollBands<NBands>) {
                constexpr size_type kHalf{NBands / 2};
                std::array<element_type, kHalf> y;
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) { y[r] = z[r * inc]; }
                for (size_type j{0}; j < m; ++j) {
                    const value_type* const upper{border + j * 2 * kHalf};
                    element_type xj{x[j * inc]};
                    BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                        xj = xj - upper[r] * y[r];
                    }
                    x[j * inc] = xj;
                }
            } else {
                for (size_type j{0}; j < m; ++j) {
                    const value_type* const upper{border + j * 2 * half};
                    for (size_type r{0}; r < half; ++r) {
                        x[j * inc] = x[j * inc] - upper[r] * z[r * inc];
                    }
                }
            }
            detail::solveBandUpper<NBands>(lu, m, width, x, inc);
        }
        return b;
    }

  private:
    // CyclicBandMatrix fixes the bands whenever it fixes the rows.
    static constexpr std::size_t kNumBorderElements{
        NRows != std::dynamic_extent ? (NRows - NBands / 2) * (NBands - 1) : std::dynamic_extent
    };

    matrix_type m_lu;
    ::basjoo::common::Array<value_type, kNumBorderElements, allocator_type> m_border;
};

} // namespace basjoo::math

#undef BASJOO_UNROLL

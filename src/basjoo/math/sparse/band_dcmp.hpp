/**
 * @file band_dcmp.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief The LU decomposition of band matrices.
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
#include <concepts>
#include <cstddef>
#include <format>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/sparse/band_matrix.hpp"

// Unrolls the next loop: GCC leaves loops of NBands / 2 iterations over local arrays rolled at -O2,
// and the arrays in memory. Clang unrolls them anyway, and MSVC does not know the pragma.
#if defined(__GNUC__)
#define BASJOO_UNROLL _Pragma("GCC unroll 8")
#else
#define BASJOO_UNROLL
#endif

namespace basjoo::math {

namespace detail {

// With this many fixed bands, the loops over the bands are unrolled, and the last NBands / 2
// columns or rows stay in registers.
template <std::size_t NBands>
inline constexpr bool kUnrollBands{NBands >= 3 && NBands <= 9};

// The substitutions below take the slots a of a band matrix of L, unit lower, and U: the element
// (i, j) is at a[j * nbands + nbands / 2 + i - j]. They read no slot outside its n leading rows and
// columns. Consecutive elements of b are inc apart.

// Solves L y = b in place on the n leading rows.
template <std::size_t NBands, typename T, typename V>
auto solveBandLower(const T* a, std::size_t n, std::size_t nbands, V* b, std::size_t inc) -> void {
    const std::size_t width{NBands == std::dynamic_extent ? nbands : NBands};
    const std::size_t half{width / 2};
    std::size_t j{0};
    if constexpr (kUnrollBands<NBands>) {
        constexpr std::size_t kHalf{NBands / 2};
        if (n > kHalf) {
            // Rows j to j + kHalf - 1 of b, reduced by the columns before j.
            std::array<V, kHalf> y;
            BASJOO_UNROLL for (std::size_t r{0}; r < kHalf; ++r) { y[r] = b[r * inc]; }
            for (; j < n - kHalf; ++j) {
                const T* const l{a + j * NBands + kHalf};
                const V x{y[0]};
                b[j * inc] = x;
                BASJOO_UNROLL for (std::size_t r{1}; r < kHalf; ++r) { y[r - 1] = y[r] - l[r] * x; }
                y[kHalf - 1] = b[(j + kHalf) * inc] - l[kHalf] * x;
            }
            BASJOO_UNROLL for (std::size_t r{0}; r < kHalf; ++r) { b[(j + r) * inc] = y[r]; }
        }
    }
    for (; j < n; ++j) {
        const T* const l{a + j * width + half};
        for (std::size_t r{1}; r < std::min(half + 1, n - j); ++r) {
            b[(j + r) * inc] = b[(j + r) * inc] - l[r] * b[j * inc];
        }
    }
}

// Solves U x = b in place on the n leading rows.
template <std::size_t NBands, typename T, typename V>
auto solveBandUpper(const T* a, std::size_t n, std::size_t nbands, V* b, std::size_t inc) -> void {
    const std::size_t width{NBands == std::dynamic_extent ? nbands : NBands};
    const std::size_t half{width / 2};
    std::size_t j{n};
    if constexpr (kUnrollBands<NBands>) {
        constexpr std::size_t kHalf{NBands / 2};
        if (n > kHalf) {
            // Rows j - 1 down to j - kHalf of b, reduced by the columns from j on.
            std::array<V, kHalf> y;
            BASJOO_UNROLL for (std::size_t r{0}; r < kHalf; ++r) { y[r] = b[(n - 1 - r) * inc]; }
            for (; j > kHalf; --j) {
                const T* const u{a + (j - 1) * NBands}; // u[kHalf - r] is r above the diagonal
                const V x{y[0] / u[kHalf]};
                b[(j - 1) * inc] = x;
                BASJOO_UNROLL for (std::size_t r{1}; r < kHalf; ++r) {
                    y[r - 1] = y[r] - u[kHalf - r] * x;
                }
                y[kHalf - 1] = b[(j - 1 - kHalf) * inc] - u[0] * x;
            }
            BASJOO_UNROLL for (std::size_t r{0}; r < kHalf; ++r) { b[(j - 1 - r) * inc] = y[r]; }
        }
    }
    for (; j > 0; --j) {
        const T* const u{a + (j - 1) * width};
        b[(j - 1) * inc] = b[(j - 1) * inc] / u[half];
        for (std::size_t r{1}; r < std::min(half + 1, j); ++r) {
            b[(j - 1 - r) * inc] = b[(j - 1 - r) * inc] - u[half - r] * b[(j - 1) * inc];
        }
    }
}

} // namespace detail

// The LU decomposition of a square BandMatrix, in its own storage. It does not pivot, so it suits
// matrices that need none: diagonally dominant or symmetric positive definite ones, or systems
// ordered to keep the leading minors away from zero. A zero pivot yields infinities or NaNs, not an
// exception.
template <SparseMatArithmetic T>
class BandDcmp;

template <
    ScalarArithmetic Scalar, std::integral Index, std::size_t NRows, std::size_t NBands,
    Allocatory Alloc>
class BandDcmp<BandMatrix<Scalar, Index, NRows, NRows, NBands, Alloc>> final {
  public:
    using matrix_type = BandMatrix<Scalar, Index, NRows, NRows, NBands, Alloc>;
    using value_type = typename matrix_type::value_type;
    using size_type = typename matrix_type::size_type;
    using allocator_type = typename matrix_type::allocator_type;

    BandDcmp() noexcept = delete;
    BandDcmp(const BandDcmp& other) noexcept = delete;
    auto operator=(const BandDcmp& other) noexcept -> BandDcmp& = delete;
    BandDcmp(BandDcmp&& other) noexcept = delete;
    auto operator=(BandDcmp&& other) noexcept -> BandDcmp& = delete;
    ~BandDcmp() noexcept = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_lu.get_allocator();
    }

    // matrix is square and has at least 1 row.
    explicit BandDcmp(matrix_type matrix) noexcept(!BASJOO_CHECK_PARAMS) : m_lu(std::move(matrix)) {
#if BASJOO_CHECK_PARAMS == 1
        if (m_lu.nrows() != m_lu.ncols() || m_lu.nrows() == 0) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::BandDcmp requires a square matrix "
                    "of at least 1 row: matrix.nrows() == {0:d} while matrix.ncols() == {1:d}.",
                    m_lu.nrows(), m_lu.ncols()
                )
            );
        }
#endif
        // Left-looking, in place: column j of A, less the columns t < j of L times the elements
        // (t, j) of U, becomes column j of L, whose diagonal of ones is left out, and U. The slots
        // outside the matrix end up undefined, and no element depends on them.
        value_type* const a{m_lu.col(0).data()};
        const size_type n{m_lu.nrows()};
        const size_type width{m_lu.nbands()};
        const size_type half{width / 2};
        const size_type num_plain{detail::kUnrollBands<NBands> ? std::min(half, n) : n};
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
        }
        if constexpr (detail::kUnrollBands<NBands>) {
            constexpr size_type kHalf{NBands / 2};
            if (n <= kHalf) {
                return;
            }
            // l[t][r] is the element r + 1 below the diagonal of column j - kHalf + t of L.
            std::array<std::array<value_type, kHalf>, kHalf> l;
            BASJOO_UNROLL for (size_type t{0}; t < kHalf; ++t) {
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                    l[t][r] = a[t * NBands + kHalf + 1 + r];
                }
            }
            for (size_type j{kHalf}; j < n; ++j) {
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
                BASJOO_UNROLL for (size_type t{0}; t + 1 < kHalf; ++t) { l[t] = l[t + 1]; }
                BASJOO_UNROLL for (size_type r{0}; r < kHalf; ++r) {
                    l[kHalf - 1][r] = c[kHalf + 1 + r];
                }
            }
        }
    }

    // Solves for each column of a matrix b.
    [[using gnu: flatten, hot]] [[nodiscard]]
    auto solve(MatSolveRhs<matrix_type> auto b) const noexcept(
        !BASJOO_CHECK_PARAMS &&
        std::is_nothrow_copy_constructible_v<std::remove_cvref_t<decltype(b[0])>>
    ) -> decltype(b) {
        using rhs_type = decltype(b);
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
                    "Invalid arguments detected! basjoo::math::BandDcmp::solve() requires b to "
                    "have as many rows as the matrix: b has {0:d} while the matrix has {1:d}.",
                    nrows, m_lu.nrows()
                )
            );
        }
#endif
        const value_type* const lu{m_lu.col(0).data()};
        for (size_type c{0}; c < nrhs; ++c) {
            auto* const x{b.data() + c * stride};
            detail::solveBandLower<NBands>(lu, m_lu.nrows(), m_lu.nbands(), x, inc);
            detail::solveBandUpper<NBands>(lu, m_lu.nrows(), m_lu.nbands(), x, inc);
        }
        return b;
    }

  private:
    matrix_type m_lu;
};

} // namespace basjoo::math

#undef BASJOO_UNROLL

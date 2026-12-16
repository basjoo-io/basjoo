/**
 * @file lu_dcmp.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-01-14
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <complex>
#include <format>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "lapacke.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/detail/dense_partial_pivot_trait.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vector.hpp"

namespace basjoo::math {

// The LU factorization of a square matrix. When Lapack is true, float, double and their complex
// types go through LAPACK's getrf, which pivots rows and throws on a singular matrix. Every other
// case runs the native code, which does not pivot: a zero pivot yields infinities or NaNs rather
// than an exception, and the results are somewhat less accurate.
template <MatArithmetic T, bool Lapack = false>
class LuDcmp final {
  public:
    using matrix_type = std::remove_cvref_t<T>;
    using value_type = typename matrix_type::value_type;
    using size_type = typename matrix_type::size_type;
    using allocator_type = typename matrix_type::allocator_type;

    LuDcmp() = delete;
    LuDcmp(const LuDcmp& other) = delete;
    auto operator=(const LuDcmp& other) -> LuDcmp& = delete;
    LuDcmp(LuDcmp&& other) = delete;
    auto operator=(LuDcmp&& other) -> LuDcmp& = delete;
    ~LuDcmp() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_lu.get_allocator();
    }

    explicit LuDcmp(matrix_type matrix) noexcept(
        !kLapack && std::is_nothrow_copy_constructible_v<matrix_type> && !BASJOO_CHECK_PARAMS
    )
        : m_lu{std::move(matrix)},
          m_ipiv(static_cast<size_type>(m_lu.nrows()), m_lu.get_allocator()) {
#if BASJOO_CHECK_PARAMS == 1
        if (m_lu.nrows() != m_lu.ncols()) {
            throw std::invalid_argument("matrix must be a square matrix");
        }
#endif
        if constexpr (kLapack) {
            const lapack_int n = m_lu.nrows();
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto lda{static_cast<lapack_int>(m_lu.stride(0) * m_lu.stride(1))};
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sgetrf_work(matrix_layout, n, n, m_lu.data(), lda, m_ipiv.data());
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dgetrf_work(matrix_layout, n, n, m_lu.data(), lda, m_ipiv.data());
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cgetrf_work(
                    matrix_layout, n, n, reinterpret_cast<lapack_complex_float*>(m_lu.data()), lda,
                    m_ipiv.data()
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zgetrf_work(
                    matrix_layout, n, n, reinterpret_cast<lapack_complex_double*>(m_lu.data()), lda,
                    m_ipiv.data()
                );
            }
            if (info != 0) {
                throw std::runtime_error("LAPACKE_xgetrf failed: this matrix is singular.");
            }
        } else {
            const auto n{static_cast<size_type>(m_lu.ncols())};
            for (size_type i{0}; i < n; ++i) {
                for (size_type j{i}; j < n; ++j) {
                    for (size_type k{0}; k < i; ++k) {
                        m_lu[i, j] -= m_lu[i, k] * m_lu[k, j];
                    }
                }
                for (size_type j{i + 1}; j < n; ++j) {
                    for (size_type k{0}; k < i; ++k) {
                        m_lu[j, i] -= m_lu[j, k] * m_lu[k, i];
                    }
                    m_lu[j, i] /= m_lu[i, i];
                }
            }
        }
    }

    [[nodiscard]]
    auto solve() const noexcept(!kLapack && std::is_nothrow_copy_constructible_v<matrix_type>)
        -> matrix_type {
        if constexpr (kLapack) {
            const lapack_int n = m_lu.nrows();
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            matrix_type b(m_lu), work(n, n);
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto ldb{static_cast<lapack_int>(b.stride(0) * b.stride(1))};
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sgetri_work(
                    matrix_layout, n, b.data(), ldb, m_ipiv.data(), work.data(), n * n
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dgetri_work(
                    matrix_layout, n, b.data(), ldb, m_ipiv.data(), work.data(), n * n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cgetri_work(
                    matrix_layout, n, reinterpret_cast<lapack_complex_float*>(b.data()), ldb,
                    m_ipiv.data(), reinterpret_cast<lapack_complex_float*>(work.data()), n * n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zgetri_work(
                    matrix_layout, n, reinterpret_cast<lapack_complex_double*>(b.data()), ldb,
                    m_ipiv.data(), reinterpret_cast<lapack_complex_double*>(work.data()), n * n
                );
            }
            if (info != 0) {
                throw std::runtime_error("LuDcmp: LAPACKE_xgetri_work failed");
            }
            return b;
        } else {
            const auto n{static_cast<size_type>(m_lu.ncols())};
            matrix_type b{};
            if constexpr (matrix_type::extents_type::rank_dynamic() != 0) {
                b.reshape(n, n);
            }
            for (size_type i{0}; i < n; ++i) {
                b[i, i] = 1.0;
                for (size_type j{0}; j < i; ++j) {
                    for (size_type k{j}; k < i; ++k) {
                        b[i, j] -= m_lu[i, k] * b[k, j];
                    }
                }
            }
            for (int i = n - 1; i > -1; --i) {
                for (int j = n - 1; j > -1; --j) {
                    for (size_type k = i + 1; k < n; ++k) {
                        b[i, j] -= m_lu[i, k] * b[k, j];
                    }
                    b[i, j] /= m_lu[i, i];
                }
            }
            return b;
        }
    }

    // Solves for each column of a matrix b, which shares the layout of the factorization: LAPACKE
    // applies one storage order to every matrix argument. LAPACK solves for scalars of the matrix's
    // type; a container of anything else runs the native loops on its factors.
    [[nodiscard]]
    auto solve(MatSolveRhs<matrix_type> auto b) const noexcept(
        !kLapack && !BASJOO_CHECK_PARAMS &&
        std::is_nothrow_copy_constructible_v<std::remove_cvref_t<decltype(b[0])>>
    ) -> decltype(b) {
        using rhs_type = decltype(b);
        size_type n, nrhs{1}, stride{0};
        if constexpr (MatArithmetic<rhs_type>) {
            n = static_cast<size_type>(b.nrows());
            nrhs = static_cast<size_type>(b.ncols());
            stride = static_cast<size_type>(b.stride(1));
        } else if constexpr (VecArithmetic<rhs_type>) {
            n = static_cast<size_type>(b.extent(0));
        } else {
            n = static_cast<size_type>(b.size());
        }
#if BASJOO_CHECK_PARAMS == 1
        if (n != static_cast<size_type>(m_lu.ncols())) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::LuDcmp::solve() requires b to have "
                    "as many rows as the matrix: b has {0:d} while the matrix has {1:d}.",
                    n, m_lu.nrows()
                )
            );
        }
#endif
        if constexpr (kLapack && std::is_same_v<typename rhs_type::value_type, value_type>) {
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto lda{static_cast<lapack_int>(m_lu.stride(0) * m_lu.stride(1))};
            lapack_int ldb{matrix_layout == LAPACK_COL_MAJOR ? static_cast<lapack_int>(n) : 1};
            if constexpr (MatArithmetic<rhs_type>) {
                ldb = static_cast<lapack_int>(b.stride(0) * b.stride(1));
            }
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sgetrs_work(
                    matrix_layout, 'N', n, nrhs, m_lu.data(), lda, m_ipiv.data(), b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dgetrs_work(
                    matrix_layout, 'N', n, nrhs, m_lu.data(), lda, m_ipiv.data(), b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cgetrs_work(
                    matrix_layout, 'N', n, nrhs,
                    reinterpret_cast<const lapack_complex_float*>(m_lu.data()), lda, m_ipiv.data(),
                    reinterpret_cast<lapack_complex_float*>(b.data()), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zgetrs_work(
                    matrix_layout, 'N', n, nrhs,
                    reinterpret_cast<const lapack_complex_double*>(m_lu.data()), lda, m_ipiv.data(),
                    reinterpret_cast<lapack_complex_double*>(b.data()), ldb
                );
            }
            if (info != 0) {
                throw std::runtime_error("LuDcmp: LAPACKE_xgetrs_work failed");
            }
        } else {
            // Consecutive elements of a column are inc apart.
            size_type inc{1};
            if constexpr (MatArithmetic<rhs_type>) {
                inc = static_cast<size_type>(b.stride(0));
            }
            for (size_type c{0}; c < nrhs; ++c) {
                auto* const x{b.data() + c * stride};
                if constexpr (kLapack) {
                    // getrf swapped row i with the later row m_ipiv[i], counted from 1.
                    for (size_type i{0}; i < n; ++i) {
                        std::swap(x[i * inc], x[(m_ipiv[i] - 1) * inc]);
                    }
                }
                for (size_type i{0}; i < n; ++i) {
                    for (size_type k{0}; k < i; ++k) {
                        x[i * inc] = x[i * inc] - m_lu[i, k] * x[k * inc];
                    }
                }
                for (size_type i{n}; i-- > 0;) {
                    for (size_type k{i + 1}; k < n; ++k) {
                        x[i * inc] = x[i * inc] - m_lu[i, k] * x[k * inc];
                    }
                    x[i * inc] = x[i * inc] / m_lu[i, i];
                }
            }
        }
        return b;
    }

  private:
    // LAPACK serves float, double and their complex types; any other scalar runs the native code.
    static constexpr bool kLapack{
        Lapack && (std::is_same_v<value_type, float> || std::is_same_v<value_type, double> ||
                   std::is_same_v<value_type, std::complex<float>> ||
                   std::is_same_v<value_type, std::complex<double>>)
    };

    matrix_type m_lu;
    detail::DensePartialPivotTraitT<matrix_type> m_ipiv;
};

} // namespace basjoo::math

/**
 * @file qr_dcmp.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-01-21
 *
 * @copyright Copyright (c) 2025 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <cmath>
#include <complex>
#include <format>
#include <stdexcept>
#include <type_traits>

#include "lapacke.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/detail/dense_degenerate_trait.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vector.hpp"

namespace basjoo::math {

// The QR factorization of a square matrix by Householder reflections. When Lapack is true,
// float, double and their complex types go through LAPACK's geqrf, ormqr and trtrs, and a matrix
// right-hand side wider than the factorization throws. Every other case runs the native code, which
// solves any width but builds complex reflections from the unconjugated sum of squares: they are
// complex orthogonal rather than unitary, and can break down where LAPACK's do not.
template <MatArithmetic T, bool Lapack = false>
class QrDcmp final {
  public:
    using matrix_type = std::remove_cvref_t<T>;
    using value_type = typename matrix_type::value_type;
    using size_type = typename matrix_type::size_type;
    using allocator_type = typename matrix_type::allocator_type;

    QrDcmp() = delete;
    QrDcmp(const QrDcmp& other) = delete;
    auto operator=(const QrDcmp& other) -> QrDcmp& = delete;
    QrDcmp(QrDcmp&& other) = delete;
    auto operator=(QrDcmp&& other) -> QrDcmp& = delete;
    ~QrDcmp() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_qr.get_allocator();
    }

    explicit QrDcmp(matrix_type matrix) noexcept(
        !kLapack && std::is_nothrow_copy_constructible_v<matrix_type> && !BASJOO_CHECK_PARAMS
    )
        : m_qr{std::move(matrix)},
          m_tau(static_cast<size_type>(m_qr.nrows()), m_qr.get_allocator()) {
#if BASJOO_CHECK_PARAMS == 1
        if (m_qr.nrows() != m_qr.ncols()) {
            throw std::invalid_argument("QrDcmp: matrix must be squared");
        }
#endif
        if constexpr (kLapack) {
            const lapack_int n = m_qr.nrows();
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto lda{static_cast<lapack_int>(m_qr.stride(0) * m_qr.stride(1))};
            detail::DenseDegenerateTraitT<matrix_type> work(
                static_cast<size_type>(n), m_qr.get_allocator()
            );
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sgeqrf_work(
                    matrix_layout, n, n, m_qr.data(), lda, m_tau.data(), work.data(), n
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dgeqrf_work(
                    matrix_layout, n, n, m_qr.data(), lda, m_tau.data(), work.data(), n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cgeqrf_work(
                    matrix_layout, n, n, reinterpret_cast<lapack_complex_float*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_float*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_float*>(work.data()), n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zgeqrf_work(
                    matrix_layout, n, n, reinterpret_cast<lapack_complex_double*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_double*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_double*>(work.data()), n
                );
            }
            if (info != 0) {
                throw std::runtime_error("QrDcmp: LAPACKE_xgeqrf_work failed");
            }
        } else {
            const auto n{static_cast<size_type>(m_qr.nrows())};
            for (size_type k{0}; k < n - 1; ++k) {
                value_type sum, sigma;
                sum = 0.0;
                for (size_type i{k}; i < n; ++i) {
                    sum += m_qr[i, k] * m_qr[i, k];
                }
                sigma = (std::real(m_qr[k, k]) > 0.0) ? std::sqrt(sum) : -std::sqrt(sum);
                m_qr[k, k] += sigma;
                m_tau[k] = static_cast<value_type>(1.0) / (m_qr[k, k] * sigma);
                for (size_type j{k + 1}; j < n; ++j) {
                    sum = 0.0;
                    for (size_type i{k}; i < n; ++i) {
                        sum += m_qr[i, k] * m_qr[i, j];
                    }
                    const value_type temp = m_tau[k] * sum;
                    for (size_type i{k}; i < n; ++i) {
                        m_qr[i, j] -= m_qr[i, k] * temp;
                    }
                }
            }
            m_tau[n - 1] =
                static_cast<value_type>(-1.0) / (m_qr[n - 1, n - 1] * m_qr[n - 1, n - 1]);
        }
    }

    [[nodiscard]]
    auto solve() const noexcept(!kLapack && std::is_nothrow_copy_constructible_v<matrix_type>)
        -> matrix_type {
        if constexpr (kLapack) {
            const lapack_int n = m_qr.nrows();
            matrix_type b(n, n, 0.0);
            for (lapack_int i{0}; i < n; ++i) {
                b[i, i] = 1.0;
            }
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto lda{static_cast<lapack_int>(m_qr.stride(0) * m_qr.stride(1))};
            const auto ldb{static_cast<lapack_int>(b.stride(0) * b.stride(1))};
            detail::DenseDegenerateTraitT<matrix_type> work(
                static_cast<size_type>(n), m_qr.get_allocator()
            );
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sormqr_work(
                    matrix_layout, 'L', 'T', n, n, n, m_qr.data(), lda, m_tau.data(), b.data(), ldb,
                    work.data(), n
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dormqr_work(
                    matrix_layout, 'L', 'T', n, n, n, m_qr.data(), lda, m_tau.data(), b.data(), ldb,
                    work.data(), n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cunmqr_work(
                    matrix_layout, 'L', 'C', n, n, n,
                    reinterpret_cast<const lapack_complex_float*>(m_qr.data()), lda,
                    reinterpret_cast<const lapack_complex_float*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_float*>(b.data()), ldb,
                    reinterpret_cast<lapack_complex_float*>(work.data()), n
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zunmqr_work(
                    matrix_layout, 'L', 'C', n, n, n,
                    reinterpret_cast<const lapack_complex_double*>(m_qr.data()), lda,
                    reinterpret_cast<const lapack_complex_double*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_double*>(b.data()), ldb,
                    reinterpret_cast<lapack_complex_double*>(work.data()), n
                );
            }
            if (info != 0) {
                throw std::runtime_error("QrDcmp: LAPACKE_xormqr_work failed");
            }
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_strtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, n, m_qr.data(), lda, b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dtrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, n, m_qr.data(), lda, b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_ctrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, n,
                    reinterpret_cast<const lapack_complex_float*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_float*>(b.data()), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_ztrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, n,
                    reinterpret_cast<const lapack_complex_double*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_double*>(b.data()), ldb
                );
            }
            if (info != 0) {
                throw std::runtime_error("QrDcmp: LAPACKE_xtrtrs_work failed");
            }
            return b;
        } else {
            const auto n{static_cast<size_type>(m_qr.nrows())};
            matrix_type b{};
            if constexpr (matrix_type::extents_type::rank_dynamic() != 0) {
                b.reshape(n, n);
            }
            for (size_type i{0}; i < n; ++i) {
                b[i, i] = 1.0;
            }
            for (size_type k{0}; k < n - 1; ++k) {
                for (size_type j{0}; j < n; ++j) {
                    value_type sum(0.0);
                    for (size_type i{k}; i < n; ++i) {
                        sum += m_qr[i, k] * b[i, j];
                    }
                    sum *= m_tau[k];
                    for (size_type i{k}; i < n; ++i) {
                        b[i, j] -= m_qr[i, k] * sum;
                    }
                }
            }
            for (size_type j{0}; j < n; ++j) {
                for (int i = n - 1; i >= 0; --i) {
                    value_type sum(b[i, j]);
                    for (size_type k = i + 1; k < n; ++k) {
                        sum -= m_qr[i, k] * b[k, j];
                    }
                    b[i, j] = -m_qr[i, i] * m_tau[i] * sum;
                }
            }
            return b;
        }
    }

    // NOLINTBEGIN(readability-function-cognitive-complexity)
    // Solves for each column of a matrix b, which shares the layout of the factorization: LAPACKE
    // applies one storage order to every matrix argument. LAPACK solves for scalars of the matrix's
    // type; a container of anything else runs loops on its factors.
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
        if (n != static_cast<size_type>(m_qr.ncols())) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::math::QrDcmp::solve() requires b to have "
                    "as many rows as the matrix: b has {0:d} while the matrix has {1:d}.",
                    n, m_qr.nrows()
                )
            );
        }
#endif
        if constexpr (kLapack && std::is_same_v<typename rhs_type::value_type, value_type>) {
            // The workspace keeps the factorization's static extent (no heap use on embedded
            // targets), but ormqr applying Q from the left needs lwork >= ncols(b): reject wider b.
            if (nrhs > static_cast<size_type>(m_qr.ncols())) [[unlikely]] {
                throw std::invalid_argument(
                    "QrDcmp::solve: b has more columns than the workspace of this factorization "
                    "holds"
                );
            }
            constexpr lapack_int matrix_layout{
                std::is_same_v<typename matrix_type::layout_type, std::layout_left>
                    ? LAPACK_COL_MAJOR
                    : LAPACK_ROW_MAJOR
            };
            // One stride is 1, so the product is the leading dimension whichever layout is in use.
            const auto lda{static_cast<lapack_int>(m_qr.stride(0) * m_qr.stride(1))};
            lapack_int ldb{matrix_layout == LAPACK_COL_MAJOR ? static_cast<lapack_int>(n) : 1};
            if constexpr (MatArithmetic<rhs_type>) {
                ldb = static_cast<lapack_int>(b.stride(0) * b.stride(1));
            }
            detail::DenseDegenerateTraitT<matrix_type> work(n, m_qr.get_allocator());
            const auto lwork{static_cast<lapack_int>(work.size())};
            [[maybe_unused]] lapack_int info;
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_sormqr_work(
                    matrix_layout, 'L', 'T', n, nrhs, n, m_qr.data(), lda, m_tau.data(), b.data(),
                    ldb, work.data(), lwork
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dormqr_work(
                    matrix_layout, 'L', 'T', n, nrhs, n, m_qr.data(), lda, m_tau.data(), b.data(),
                    ldb, work.data(), lwork
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_cunmqr_work(
                    matrix_layout, 'L', 'C', n, nrhs, n,
                    reinterpret_cast<const lapack_complex_float*>(m_qr.data()), lda,
                    reinterpret_cast<const lapack_complex_float*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_float*>(b.data()), ldb,
                    reinterpret_cast<lapack_complex_float*>(work.data()), lwork
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_zunmqr_work(
                    matrix_layout, 'L', 'C', n, nrhs, n,
                    reinterpret_cast<const lapack_complex_double*>(m_qr.data()), lda,
                    reinterpret_cast<const lapack_complex_double*>(m_tau.data()),
                    reinterpret_cast<lapack_complex_double*>(b.data()), ldb,
                    reinterpret_cast<lapack_complex_double*>(work.data()), lwork
                );
            }
            if (info != 0) {
                throw std::runtime_error("QrDcmp: LAPACKE_xormqr_work failed");
            }
            if constexpr (std::is_same_v<value_type, float>) {
                info = LAPACKE_strtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, nrhs, m_qr.data(), lda, b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, double>) {
                info = LAPACKE_dtrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, nrhs, m_qr.data(), lda, b.data(), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<float>>) {
                info = LAPACKE_ctrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, nrhs,
                    reinterpret_cast<const lapack_complex_float*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_float*>(b.data()), ldb
                );
            }
            if constexpr (std::is_same_v<value_type, std::complex<double>>) {
                info = LAPACKE_ztrtrs_work(
                    matrix_layout, 'U', 'N', 'N', n, nrhs,
                    reinterpret_cast<const lapack_complex_double*>(m_qr.data()), lda,
                    reinterpret_cast<lapack_complex_double*>(b.data()), ldb
                );
            }
            if (info != 0) {
                throw std::runtime_error("QrDcmp: LAPACKE_xtrtrs_work failed");
            }
        } else if constexpr (kLapack) {
            // geqrf's Q is the product of the reflections I - m_tau[k] v v^H, where v is 1 in row
            // k, the column k of m_qr below it and 0 above it. std::conj turns a real into a
            // complex.
            for (size_type k{0}; k < n; ++k) {
                value_type tau{m_tau[k]};
                if constexpr (ComplexArithmetic<value_type>) {
                    tau = std::conj(tau);
                }
                auto sum{b[k]};
                for (size_type i{k + 1}; i < n; ++i) {
                    if constexpr (ComplexArithmetic<value_type>) {
                        sum = sum + std::conj(m_qr[i, k]) * b[i];
                    } else {
                        sum = sum + m_qr[i, k] * b[i];
                    }
                }
                sum = tau * sum;
                b[k] = b[k] - sum;
                for (size_type i{k + 1}; i < n; ++i) {
                    b[i] = b[i] - m_qr[i, k] * sum;
                }
            }
            for (size_type i{n}; i-- > 0;) {
                for (size_type k{i + 1}; k < n; ++k) {
                    b[i] = b[i] - m_qr[i, k] * b[k];
                }
                b[i] = b[i] / m_qr[i, i];
            }
        } else {
            // Consecutive elements of a column are inc apart.
            size_type inc{1};
            if constexpr (MatArithmetic<rhs_type>) {
                inc = static_cast<size_type>(b.stride(0));
            }
            for (size_type c{0}; c < nrhs; ++c) {
                auto* const x{b.data() + c * stride};
                for (size_type k{0}; k + 1 < n; ++k) {
                    auto sum{m_qr[k, k] * x[k * inc]};
                    for (size_type i{k + 1}; i < n; ++i) {
                        sum = sum + m_qr[i, k] * x[i * inc];
                    }
                    sum = m_tau[k] * sum;
                    for (size_type i{k}; i < n; ++i) {
                        x[i * inc] = x[i * inc] - m_qr[i, k] * sum;
                    }
                }
                for (size_type i{n}; i-- > 0;) {
                    auto sum{x[i * inc]};
                    for (size_type k{i + 1}; k < n; ++k) {
                        sum = sum - m_qr[i, k] * x[k * inc];
                    }
                    x[i * inc] = -m_qr[i, i] * m_tau[i] * sum;
                }
            }
        }
        return b;
    }
    // NOLINTEND(readability-function-cognitive-complexity)

  private:
    // LAPACK serves float, double and their complex types; any other scalar runs the native code.
    static constexpr bool kLapack{
        Lapack && (std::is_same_v<value_type, float> || std::is_same_v<value_type, double> ||
                   std::is_same_v<value_type, std::complex<float>> ||
                   std::is_same_v<value_type, std::complex<double>>)
    };

    matrix_type m_qr;
    detail::DenseDegenerateTraitT<matrix_type> m_tau;
};

} // namespace basjoo::math

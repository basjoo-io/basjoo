/**
 * @file cvxopm/solvers/detail/newton.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Newton step of a quadratic over the components that no bound of a box holds.
 * @version 0.1
 * @date 2026-12-09
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <span>

#include "basjoo/math/concepts.hpp"

namespace basjoo::cvxopm::detail {

/**
 * @brief The side of a box that holds a component of an iterate on its bound, if any.
 */
enum class Bound : signed char {
    NONE,
    LOWER,
    UPPER
};

/**
 * @brief Minimizer of q(x) = x^T h x / 2 + g^T x over the components of x that no bound holds, the
 * held ones kept where x has them.
 *
 * With F the free components and H the held ones, the minimizer m solves
 * h_FF m_F = -(g_F + h_FH x_H) and keeps m_H = x_H. The step takes the Cholesky factor l l^T of
 * h_FF, which goes into the lower triangle of factor at the rows and columns of F, and the two
 * triangular solves; the rows and columns of H take no part, so the arithmetic is that of h with
 * them replaced by those of the identity. h has to be symmetric and h_FF positive definite: a pivot
 * of the factor that is not positive ends the step, which then returns false and leaves minimum
 * unspecified. bounds holds one entry per component of x.
 */
template <::basjoo::math::MatArithmetic Matrix, ::basjoo::math::VecArithmetic Vector>
[[using gnu: always_inline]]
inline auto freeNewtonStep(
    const Matrix& hessian, const Vector& gradient, const Vector& x, std::span<const Bound> bounds,
    Matrix& factor, Vector& minimum
) noexcept -> bool {
    using value_type = typename Vector::value_type;

    const std::size_t num_dims{bounds.size()};
    // Subscripts go through a pointer, as in the dense kernels.
    const Bound* const held{bounds.data()};
    for (std::size_t r{0}; r < num_dims; ++r) {
        if (held[r] != Bound::NONE) {
            continue;
        }
        for (std::size_t c{0}; c <= r; ++c) {
            if (held[c] != Bound::NONE) {
                continue;
            }
            value_type sum{hessian[r, c]};
            for (std::size_t k{0}; k < c; ++k) {
                if (held[k] == Bound::NONE) {
                    sum -= factor[r, k] * factor[c, k];
                }
            }
            if (c < r) {
                factor[r, c] = sum / factor[c, c];
            } else if (sum > 0.0) {
                factor[r, r] = std::sqrt(sum);
            } else {
                return false;
            }
        }
    }
    // l y_F = -(g_F + h_FH x_H), then l^T m_F = y_F, both in minimum.
    for (std::size_t r{0}; r < num_dims; ++r) {
        if (held[r] != Bound::NONE) {
            minimum[r] = x[r];
            continue;
        }
        value_type sum{-gradient[r]};
        for (std::size_t j{0}; j < num_dims; ++j) {
            if (held[j] != Bound::NONE) {
                sum -= hessian[r, j] * x[j];
            }
        }
        for (std::size_t k{0}; k < r; ++k) {
            if (held[k] == Bound::NONE) {
                sum -= factor[r, k] * minimum[k];
            }
        }
        minimum[r] = sum / factor[r, r];
    }
    for (std::size_t r{num_dims}; r-- > 0;) {
        if (held[r] != Bound::NONE) {
            continue;
        }
        for (std::size_t k{r + 1}; k < num_dims; ++k) {
            if (held[k] == Bound::NONE) {
                minimum[r] -= factor[k, r] * minimum[k];
            }
        }
        minimum[r] /= factor[r, r];
    }
    return true;
}

} // namespace basjoo::cvxopm::detail

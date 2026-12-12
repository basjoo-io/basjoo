/**
 * @file test_cyclic_band_dcmp.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of CyclicBandDcmp against a dense LU.
 * @version 0.1
 * @date 2026-12-13
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/cyclic_band_dcmp.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <limits>
#include <memory_resource>
#include <random>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/lu_dcmp.hpp"
#include "basjoo/math/dense/mat33.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/sparse/cyclic_band_matrix.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

namespace {

constexpr std::size_t kDyn{std::dynamic_extent};

// The number of components of the dynamic Vector right-hand sides.
constexpr std::size_t kVectorSize{3};

// A matrix type with a number of bands to test it with.
template <typename M, std::size_t NBands = M::extents_type::static_extent(2)>
struct Case final {
    using matrix_type = M;
    static constexpr std::size_t kNBands{NBands};
};

// The reference runs in double precision.
template <typename T>
using reference_type = std::conditional_t<ComplexArithmetic<T>, std::complex<double>, double>;

// The rows of M when fixed, the sizes that take nbands bands otherwise.
template <typename M>
auto testedNumRows(std::vector<std::size_t> sizes, std::size_t nbands) -> std::vector<std::size_t> {
    if constexpr (M::extents_type::static_extent(0) != kDyn) {
        return {M::extents_type::static_extent(0)};
    } else {
        std::erase_if(sizes, [nbands](std::size_t n) { return n + 1 < nbands; });
        return sizes;
    }
}

template <typename T>
auto makeScalar(std::mt19937& rng) -> T {
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    if constexpr (ComplexArithmetic<T>) {
        const auto real{static_cast<typename T::value_type>(dist(rng))};
        return T(real, static_cast<typename T::value_type>(dist(rng)));
    } else {
        return static_cast<T>(dist(rng));
    }
}

template <typename V>
auto makeElement(std::mt19937& rng) -> V {
    if constexpr (ScalarArithmetic<V>) {
        return makeScalar<V>(rng);
    } else {
        V v(V::extents_type::static_extent(0) == kDyn ? kVectorSize
                                                      : V::extents_type::static_extent(0));
        for (std::size_t c{0}; c < v.size(); ++c) {
            v[c] = makeScalar<typename V::value_type>(rng);
        }
        return v;
    }
}

template <typename V>
auto componentOf(const V& v, std::size_t c) {
    if constexpr (ScalarArithmetic<V>) {
        return v;
    } else {
        return v[c];
    }
}

// Diagonally dominant. With nbands - 1 rows the first and the last slot of a column hold the same
// element, the sum of both.
template <typename M>
auto makeMatrix(
    std::size_t n, std::size_t nbands, std::mt19937& rng,
    const typename M::allocator_type& alloc = {}
) -> M {
    using value_type = typename M::value_type;
    M matrix(n, n, nbands, alloc);
    for (std::size_t j{0}; j < n; ++j) {
        const auto slots{matrix.col(j)};
        std::ranges::generate(slots, [&rng] { return makeScalar<value_type>(rng); });
        const auto dominant{static_cast<double>(2 * nbands + 2)};
        slots[nbands / 2] =
            slots[nbands / 2] + static_cast<value_type>(j % 2 == 0 ? dominant : -dominant);
    }
    return matrix;
}

template <typename M>
auto makeReference(const M& matrix) -> Matrix<reference_type<typename M::value_type>> {
    using scalar_type = reference_type<typename M::value_type>;
    Matrix<scalar_type> dense(matrix.nrows(), matrix.ncols());
    for (std::size_t i{0}; i < matrix.nrows(); ++i) {
        for (std::size_t j{0}; j < matrix.ncols(); ++j) {
            dense[i, j] = static_cast<scalar_type>(matrix.coeff(i, j));
        }
    }
    return dense;
}

// Checks every component of n elements x[i] of a solution for those of b.
template <typename T>
auto checkSolution(
    const LuDcmp<Matrix<T>>& reference, std::size_t n, std::size_t num_components, auto&& x,
    auto&& b, double tol
) -> void {
    for (std::size_t c{0}; c < num_components; ++c) {
        Vector<T> rhs(n);
        for (std::size_t i{0}; i < n; ++i) {
            rhs[i] = static_cast<T>(b(i, c));
        }
        const Vector<T> expected{reference.solve(rhs)};
        for (std::size_t i{0}; i < n; ++i) {
            CAPTURE(i);
            CAPTURE(c);
            const T actual{static_cast<T>(x(i, c))};
            if constexpr (ComplexArithmetic<T>) {
                CHECK_LT(std::abs(actual - expected[i]), tol);
            } else {
                CHECK_EQ(actual, doctest::Approx(expected[i]).epsilon(tol));
            }
        }
    }
}

// Solves twice for a container of V.
template <typename V>
auto checkContainer(
    const auto& dcmp, const auto& reference, std::size_t n, std::mt19937& rng, double tol
) -> void {
    for (int repeat{0}; repeat < 2; ++repeat) {
        CAPTURE(repeat);
        std::vector<V> b(n);
        for (V& v : b) {
            v = makeElement<V>(rng);
        }
        const std::vector<V> x = dcmp.solve(b);
        std::size_t num_components{1};
        if constexpr (!ScalarArithmetic<V>) {
            num_components = b[0].size();
        }
        checkSolution(
            reference, n, num_components,
            [&x](std::size_t i, std::size_t c) { return componentOf(x[i], c); },
            [&b](std::size_t i, std::size_t c) { return componentOf(b[i], c); }, tol
        );
    }
}

template <typename T>
constexpr double kTolerance{
    std::same_as<T, float> || std::same_as<T, std::complex<float>> ? 1E-4 : 1E-12
};

// Makes the default memory resource refuse every request while alive.
class NoDefaultResource final {
  public:
    NoDefaultResource() noexcept
        : m_resource{std::pmr::set_default_resource(std::pmr::null_memory_resource())} {}
    NoDefaultResource(const NoDefaultResource& other) = delete;
    auto operator=(const NoDefaultResource& other) -> NoDefaultResource& = delete;
    NoDefaultResource(NoDefaultResource&& other) = delete;
    auto operator=(NoDefaultResource&& other) -> NoDefaultResource& = delete;
    ~NoDefaultResource() noexcept { std::pmr::set_default_resource(m_resource); }

  private:
    std::pmr::memory_resource* m_resource;
};

} // namespace

// With 500 rows the border of the factors decays below the smallest normal number.
// clang-format off
TEST_CASE_TEMPLATE("CyclicBandDcmp solves like a dense LU", C,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 5>>,
    Case<CyclicBandMatrix<float, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<float, int, kDyn, kDyn, 5>>,
    Case<CyclicBandMatrix<double, int>, 3>, Case<CyclicBandMatrix<float, int>, 5>,
    Case<CyclicBandMatrix<double, int, 2, 2, 3>>, Case<CyclicBandMatrix<double, int, 3, 3, 3>>,
    Case<CyclicBandMatrix<float, int, 10, 10, 3>>, Case<CyclicBandMatrix<double, int, 4, 4, 5>>,
    Case<CyclicBandMatrix<double, int, 5, 5, 5>>, Case<CyclicBandMatrix<double, int, 10, 10, 5>>,
    Case<CyclicBandMatrix<double, int, 10, 10>, 5>,
    Case<pmr::CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<pmr::CyclicBandMatrix<float, int>, 5>,
    Case<CyclicBandMatrix<std::complex<double>, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<std::complex<float>, int>, 5>) {
    // clang-format on
    using M = typename C::matrix_type;
    using value_type = typename M::value_type;
    for (const std::size_t n : testedNumRows<M>({2, 3, 4, 5, 6, 10, 500}, C::kNBands)) {
        CAPTURE(n);
        std::mt19937 rng(static_cast<std::mt19937::result_type>(20261213 + n));
        const M matrix{makeMatrix<M>(n, C::kNBands, rng)};
        const LuDcmp<Matrix<reference_type<value_type>>> reference(makeReference(matrix));
        const CyclicBandDcmp<M> dcmp(matrix);
        constexpr double kTol{kTolerance<value_type>};
        checkContainer<value_type>(dcmp, reference, n, rng, kTol);
        checkContainer<Vec2<value_type>>(dcmp, reference, n, rng, kTol);
        checkContainer<Vector<value_type>>(dcmp, reference, n, rng, kTol);
    }
}

// Both the unrolled and the plain loops, from the fewest rows on.
// clang-format off
TEST_CASE_TEMPLATE("CyclicBandDcmp takes every number of bands", C,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 1>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 5>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 7>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 9>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 11>>,
    Case<CyclicBandMatrix<double, int>, 1>, Case<CyclicBandMatrix<double, int>, 3>,
    Case<CyclicBandMatrix<double, int>, 5>, Case<CyclicBandMatrix<double, int>, 9>) {
    // clang-format on
    using M = typename C::matrix_type;
    constexpr std::size_t kMinNumRows{std::max<std::size_t>(C::kNBands - 1, 1)};
    for (const std::size_t n :
         {kMinNumRows, kMinNumRows + 1, kMinNumRows + 2, kMinNumRows + 3, 2 * kMinNumRows, 41UZ}) {
        CAPTURE(n);
        std::mt19937 rng(static_cast<std::mt19937::result_type>(20261213 + n));
        const M matrix{makeMatrix<M>(n, C::kNBands, rng)};
        const LuDcmp<Matrix<double>> reference(makeReference(matrix));
        checkContainer<double>(CyclicBandDcmp<M>(matrix), reference, n, rng, 1E-12);
    }
}

// Only every K-th row couples to the next, K = (NBands - 1) / 2, so K - 1 rows of the border are
// empty between two that are not.
// clang-format off
TEST_CASE_TEMPLATE("CyclicBandDcmp solves a system with empty rows in the border", C,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 5>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 7>>, Case<CyclicBandMatrix<double, int>, 5>,
    Case<CyclicBandMatrix<double, int>, 7>,
    Case<CyclicBandMatrix<std::complex<double>, int, kDyn, kDyn, 5>>) {
    // clang-format on
    using M = typename C::matrix_type;
    using value_type = typename M::value_type;
    constexpr std::size_t kHalf{C::kNBands / 2};
    for (const std::size_t n : {4 * kHalf, 5 * kHalf + 1, 40 * kHalf}) {
        CAPTURE(n);
        M matrix(n, n, C::kNBands);
        for (std::size_t i{0}; i < n; ++i) {
            matrix.updateCoeff(i, i, static_cast<value_type>(4.0));
            if (i + kHalf < n) {
                matrix.updateCoeff(i, i + kHalf, static_cast<value_type>(1.0));
                matrix.updateCoeff(i + kHalf, i, static_cast<value_type>(-1.5));
            }
        }
        matrix.updateCoeff(0, n - kHalf, static_cast<value_type>(1.0));
        matrix.updateCoeff(n - kHalf, 0, static_cast<value_type>(1.0));
        const LuDcmp<Matrix<reference_type<value_type>>> reference(makeReference(matrix));
        std::mt19937 rng(20261213);
        checkContainer<value_type>(CyclicBandDcmp<M>(matrix), reference, n, rng, 1E-12);
    }
}

// Too many rows for a dense LU: checks the residual instead.
TEST_CASE_TEMPLATE(
    "CyclicBandDcmp skips the border that decayed", C, Case<CyclicBandMatrix<double, int>, 5>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 5>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 7>>
) {
    using M = typename C::matrix_type;
    constexpr std::size_t kNumRows{1200};
    std::mt19937 rng(20261213);
    M matrix{makeMatrix<M>(kNumRows, C::kNBands, rng)};
    std::vector<double> b(kNumRows);
    std::ranges::generate(b, [&rng] { return makeScalar<double>(rng); });
    const std::vector<double> x = CyclicBandDcmp<M>(matrix).solve(b);
    std::vector<double> residual{b};
    for (std::size_t j{0}; j < kNumRows; ++j) {
        for (std::size_t s{0}; s < C::kNBands; ++s) {
            residual[(j + s + kNumRows - C::kNBands / 2) % kNumRows] -= matrix.col(j)[s] * x[j];
        }
    }
    CHECK_LT(std::ranges::max(residual, {}, [](double r) { return std::abs(r); }), 1E-14);

    // A NaN in a corner reaches the solution, however far the border decays.
    matrix.updateCoeff(0, kNumRows - 1, std::numeric_limits<double>::quiet_NaN());
    const std::vector<double> y = CyclicBandDcmp<M>(matrix).solve(b);
    CHECK(std::isnan(y[kNumRows - 1]));
}

// clang-format off
TEST_CASE_TEMPLATE("CyclicBandDcmp solves dense right-hand sides", C,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 3>>,
    Case<CyclicBandMatrix<double, int, kDyn, kDyn, 5>>, Case<CyclicBandMatrix<double, int>, 3>,
    Case<CyclicBandMatrix<double, int>, 5>, Case<CyclicBandMatrix<double, int, 3, 3, 3>>) {
    // clang-format on
    using M = typename C::matrix_type;
    const auto check{[](std::size_t n, auto b) {
        CAPTURE(n);
        std::mt19937 rng(static_cast<std::mt19937::result_type>(20261213 + n));
        const M matrix{makeMatrix<M>(n, C::kNBands, rng)};
        const LuDcmp<Matrix<double>> reference(makeReference(matrix));
        const CyclicBandDcmp<M> dcmp(matrix);
        if constexpr (MatArithmetic<decltype(b)>) {
            for (std::size_t i{0}; i < n; ++i) {
                for (std::size_t c{0}; c < b.ncols(); ++c) {
                    b[i, c] = makeScalar<double>(rng);
                }
            }
            const auto original{b};
            const decltype(b) x = dcmp.solve(b);
            CHECK(b == original);
            checkSolution(
                reference, n, b.ncols(), [&x](std::size_t i, std::size_t c) { return x[i, c]; },
                [&b](std::size_t i, std::size_t c) { return b[i, c]; }, 1E-12
            );
        } else {
            for (std::size_t i{0}; i < n; ++i) {
                b[i] = makeScalar<double>(rng);
            }
            const auto original{b};
            const decltype(b) x = dcmp.solve(b);
            CHECK(b == original);
            checkSolution(
                reference, n, 1, [&x](std::size_t i, std::size_t) { return x[i]; },
                [&b](std::size_t i, std::size_t) { return b[i]; }, 1E-12
            );
        }
    }};
    if constexpr (C::kNBands == 3) {
        // Vec3 and Mat33 pad each vector, column or row to four elements.
        check(3, Vec3d{});
        check(3, std::array<double, 3>{});
        check(3, Mat33<double, std::size_t, std::layout_left>(3, 3));
        check(3, Mat33<double, std::size_t, std::layout_right>(3, 3));
    }
    for (const std::size_t n : testedNumRows<M>({2, 3, 10}, C::kNBands)) {
        check(n, Vector<double>(n));
        check(n, Matrix<double, std::size_t, kDyn, kDyn, std::layout_left>(n, 4));
        check(n, Matrix<double, std::size_t, kDyn, kDyn, std::layout_right>(n, 4));
    }
}

TEST_CASE("CyclicBandDcmp keeps to the memory resource of the matrix") {
    std::pmr::monotonic_buffer_resource resource(std::pmr::new_delete_resource());
    const NoDefaultResource no_default_resource;
    std::mt19937 rng(20261213);
    const CyclicBandDcmp<pmr::CyclicBandMatrix<double, int>> dcmp(
        makeMatrix<pmr::CyclicBandMatrix<double, int>>(10, 3, rng, &resource)
    );
    CHECK_EQ(dcmp.get_allocator().resource(), &resource);
    std::pmr::vector<double> b(10, 1.0, &resource);
    CHECK_EQ(dcmp.solve(std::move(b)).get_allocator().resource(), &resource);
}

TEST_CASE("CyclicBandDcmp does not pivot") {
    CyclicBandMatrix<double, int> matrix(2, 2, 3);
    matrix.updateCoeff(0, 1, 1.0);
    matrix.updateCoeff(1, 0, 1.0);
    const std::vector<double> x{
        CyclicBandDcmp<CyclicBandMatrix<double, int>>(matrix).solve(std::vector<double>{1.0, 2.0})
    };
    CHECK_FALSE(std::ranges::all_of(x, [](double v) { return std::isfinite(v); }));
}

TEST_CASE_TEMPLATE(
    "CyclicBandDcmp::solve() throws no more than the copies of the elements", M,
    CyclicBandMatrix<double, int>, CyclicBandMatrix<double, int, 4, 4, 3>
) {
    using dcmp_type = CyclicBandDcmp<M>;
    constexpr bool kNothrow{!BASJOO_CHECK_PARAMS};
    static_assert(noexcept(std::declval<const dcmp_type&>().solve(Vec2d{})) == kNothrow);
    static_assert(
        noexcept(std::declval<const dcmp_type&>().solve(std::vector<Vec2d>{})) == kNothrow
    );
    static_assert(!noexcept(std::declval<const dcmp_type&>().solve(std::vector<Vector<double>>{})));
    // A copied view still points to the original.
    static_assert(!requires(const dcmp_type& d, std::span<double> b) { d.solve(b); });
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE_TEMPLATE(
    "CyclicBandDcmp rejects mismatched sizes", M, CyclicBandMatrix<double, int>,
    CyclicBandMatrix<float, int, kDyn, kDyn, 5>
) {
    using value_type = typename M::value_type;
    CHECK_THROWS_AS(CyclicBandDcmp<M>(M(0, 0, 5)), std::invalid_argument);

    std::mt19937 rng(20261213);
    const CyclicBandDcmp<M> dcmp(makeMatrix<M>(4, 5, rng));
    CHECK_NOTHROW(static_cast<void>(dcmp.solve(Vector<value_type, int, 4>{})));
    CHECK_THROWS_AS(
        static_cast<void>(dcmp.solve(std::vector<value_type>(5))), std::invalid_argument
    );
    // Sizes that 5 bands can have: GCC warns of the loops over fewer rows than that.
    CHECK_THROWS_AS(
        static_cast<void>(dcmp.solve(Vector<value_type, int, 5>{})), std::invalid_argument
    );
    CHECK_THROWS_AS(static_cast<void>(dcmp.solve(Matrix<value_type>(3, 4))), std::invalid_argument);
}
#endif

} // namespace basjoo::math

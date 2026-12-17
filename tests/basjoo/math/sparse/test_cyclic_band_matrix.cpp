/**
 * @file test_cyclic_band_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of CyclicBandMatrix against a dense reference.
 * @version 0.1
 * @date 2026-12-12
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/cyclic_band_matrix.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <limits>
#include <memory_resource>
#include <span>
#include <stdexcept>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/dense/matrix.hpp"
#include "basjoo/math/sparse/coo_matrix.hpp"
#include "basjoo/math/sparse/csc_matrix.hpp"
#include "basjoo/math/sparse/csr_matrix.hpp"
#include "basjoo/math/sparse/dok_matrix.hpp"
#include "basjoo/math/sparse/lil_matrix.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

namespace {

constexpr std::size_t kDyn{std::dynamic_extent};

template <std::size_t NRows, std::size_t NCols, std::size_t NBands>
concept ValidSizes = requires { typename CyclicBandMatrix<double, int, NRows, NCols, NBands>; };

static_assert(ValidSizes<kDyn, kDyn, kDyn> && ValidSizes<kDyn, kDyn, 1> && ValidSizes<5, 5, 3>);
static_assert(ValidSizes<4, 4, 5> && ValidSizes<2, 2, 3>);
// Fixed rows fix the number of bands.
static_assert(!ValidSizes<5, 5, kDyn>);
static_assert(!ValidSizes<6, 5, 3> && !ValidSizes<kDyn, 5, 3> && !ValidSizes<3, 3, 5>);
static_assert(!ValidSizes<5, 5, 0> && !ValidSizes<5, 5, 2> && !ValidSizes<kDyn, kDyn, 4>);

static_assert(SparseMatArithmetic<CyclicBandMatrix<double, int>>);
static_assert(SparseMatArithmetic<CyclicBandMatrix<std::complex<float>, long, 4, 4, 5>>);

// An empty matrix takes no memory.
static_assert(std::is_nothrow_default_constructible_v<CyclicBandMatrix<double, int>>);
static_assert(std::is_nothrow_default_constructible_v<CyclicBandMatrix<double, int, 5, 5, 3>>);
static_assert(std::is_nothrow_constructible_v<
              CyclicBandMatrix<double, int>, const CyclicBandMatrix<double, int>::allocator_type&>);
// A fixed shape stays put, so reshape throws only through the check; a dynamic one reallocates.
static_assert(
    noexcept(std::declval<CyclicBandMatrix<double, int, 5, 5, 3>&>().reshape(5, 5)) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<CyclicBandMatrix<double, int>&>().reshape(5, 5)));
// So do the constructors from sizes, which allocate nothing for a fixed shape.
static_assert(
    std::is_nothrow_constructible_v<
        CyclicBandMatrix<double, int, 5, 5, 3>, std::size_t, std::size_t> == !BASJOO_CHECK_PARAMS
);
static_assert(
    std::is_nothrow_constructible_v<
        CyclicBandMatrix<double, int, 5, 5, 3>, std::size_t, std::size_t, std::size_t> ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!std::is_nothrow_constructible_v<
              CyclicBandMatrix<double, int>, std::size_t, std::size_t, std::size_t>);
static_assert(
    noexcept(std::declval<CyclicBandMatrix<double, int>&>().updateCoeff(0, 0, 1.0)) ==
    !BASJOO_CHECK_PARAMS
);

// Fixed sizes take no space.
static_assert(sizeof(CyclicBandMatrix<double, int, 5, 5, 3>) == sizeof(double) * 5 * 3);

// The rows to test M at, with 5 bands: from the fewest, 4, where the first and the last slot of a
// column hold the same element.
template <typename M>
auto testedNumRows() -> std::vector<std::size_t> {
    if constexpr (M::extents_type::static_extent(0) != kDyn) {
        return {M::extents_type::static_extent(0)};
    } else {
        return {4, 5, 6, 9};
    }
}

auto isOnBands(std::size_t i, std::size_t j, std::size_t n, std::size_t nbands) -> bool {
    const std::size_t distance{i > j ? i - j : j - i};
    return std::min(distance, n - distance) <= nbands / 2;
}

// Nonzero and different for each element.
template <typename T>
auto makeValue(std::size_t i, std::size_t j) -> T {
    const auto x{static_cast<double>(i * 16 + j + 1)};
    if constexpr (ComplexArithmetic<T>) {
        return T(static_cast<typename T::value_type>(x), static_cast<typename T::value_type>(-x));
    } else {
        return static_cast<T>(x);
    }
}

// Sets every element on the bands and returns the elements.
template <typename M>
auto fillBands(M& matrix) -> Matrix<typename M::value_type> {
    using value_type = typename M::value_type;
    Matrix<value_type> expected(matrix.nrows(), matrix.ncols(), value_type{0});
    for (std::size_t i{0}; i < matrix.nrows(); ++i) {
        for (std::size_t j{0}; j < matrix.ncols(); ++j) {
            if (isOnBands(i, j, matrix.nrows(), matrix.nbands())) {
                expected[i, j] = makeValue<value_type>(i, j);
                matrix.updateCoeff(i, j, expected[i, j]);
            }
        }
    }
    return expected;
}

template <typename M>
auto checkElements(const M& matrix, const Matrix<typename M::value_type>& expected) -> void {
    using value_type = typename M::value_type;
    REQUIRE_EQ(matrix.nrows(), expected.nrows());
    REQUIRE_EQ(matrix.ncols(), expected.ncols());
    std::size_t nnzs{0};
    for (std::size_t i{0}; i < matrix.nrows(); ++i) {
        for (std::size_t j{0}; j < matrix.ncols(); ++j) {
            CAPTURE(i);
            CAPTURE(j);
            CHECK(matrix.coeff(i, j) == expected[i, j]);
            CHECK(matrix[i, j] == expected[i, j]);
            nnzs += expected[i, j] != value_type{0} ? 1 : 0;
        }
    }
    CHECK_EQ(matrix.nnzs(), nnzs);
}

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

// clang-format off
TEST_CASE_TEMPLATE("Basic", M,
    CyclicBandMatrix<double, int, 4, 4, 5>, CyclicBandMatrix<double, int, 7, 7, 5>,
    CyclicBandMatrix<double, int, kDyn, kDyn, 5>,
    CyclicBandMatrix<double, int>, pmr::CyclicBandMatrix<double, int>,
    CyclicBandMatrix<float, int, 7, 7, 5>, CyclicBandMatrix<float, int, kDyn, kDyn, 5>,
    CyclicBandMatrix<float, int>, CyclicBandMatrix<std::complex<double>, int, 7, 7, 5>,
    CyclicBandMatrix<std::complex<double>, int, kDyn, kDyn, 5>,
    CyclicBandMatrix<std::complex<double>, int>) {
    // clang-format on
    using value_type = typename M::value_type;
    constexpr value_type kZero{0};
    constexpr value_type kOne{1};
    for (const std::size_t n : testedNumRows<M>()) {
        CAPTURE(n);
        M matrix(n, n, 5);
        CHECK_EQ(matrix.nbands(), 5);
        checkElements(matrix, Matrix<value_type>(n, n, kZero));

        Matrix<value_type> expected{fillBands(matrix)};
        checkElements(matrix, expected);

        // A column is the slots of the elements on its bands.
        const M& const_matrix{matrix};
        for (std::size_t j{0}; j < n; ++j) {
            CHECK_EQ(matrix.col(j).size(), 5);
            CHECK_EQ(const_matrix.col(j).data(), matrix.col(0).data() + j * 5);
            for (std::size_t s{n == 4 ? 1UZ : 0UZ}; s < (n == 4 ? 4 : 5); ++s) {
                CHECK(const_matrix.col(j)[s] == expected[(j + s + n - 2) % n, j]);
            }
        }

        // Overwriting and erasing, at the corners too.
        for (std::size_t j{0}; j < n; ++j) {
            const std::size_t i{(j + 2) % n};
            matrix.updateCoeff(i, j, kOne);
            expected[i, j] = kOne;
            checkElements(matrix, expected);
            matrix.eraseCoeff(i, j);
            expected[i, j] = kZero;
            checkElements(matrix, expected);
            matrix.updateCoeff(j, i, kOne);
            expected[j, i] = kOne;
        }
        matrix.reserve(100);
        matrix.compress();
        checkElements(matrix, expected);

        // An index outside the matrix reads as zero and is ignored on writing: it does not wrap
        // around.
        constexpr std::size_t kHuge{std::numeric_limits<std::size_t>::max()};
        const auto size{static_cast<long>(n)};
        for (const auto& [row, col] : std::array<std::pair<long, long>, 5>{
                 {{-1, 0}, {0, -1}, {size, 0}, {0, size}, {-1, -1}}
             }) {
            CHECK_NOTHROW(matrix.updateCoeff(row, col, kOne));
            matrix.eraseCoeff(row, col);
            CHECK(matrix.coeff(row, col) == kZero);
            CHECK(matrix[row, col] == kZero);
        }
        CHECK_NOTHROW(matrix.updateCoeff(kHuge, 0, kOne));
        CHECK(matrix.coeff(kHuge, 0) == kZero);
        checkElements(matrix, expected);

        // Writing off the bands.
        for (std::size_t i{0}; i < n; ++i) {
            for (std::size_t j{0}; j < n; ++j) {
                if (isOnBands(i, j, n, 5)) {
                    continue;
                }
                for (const value_type& value : {kOne, kZero}) {
#if BASJOO_CHECK_PARAMS == 1
                    CHECK_THROWS_AS(matrix.updateCoeff(i, j, value), std::out_of_range);
#else
                    CHECK_NOTHROW(matrix.updateCoeff(i, j, value));
#endif
                }
                matrix.eraseCoeff(i, j);
            }
        }
        checkElements(matrix, expected);

#if BASJOO_CHECK_PARAMS == 1
        CHECK_THROWS_AS(static_cast<void>(matrix.col(n)), std::out_of_range);
        CHECK_THROWS_AS(static_cast<void>(std::as_const(matrix).col(n)), std::out_of_range);
#endif

        matrix.clear();
        CHECK_EQ(matrix.nbands(), 5);
        checkElements(matrix, Matrix<value_type>(n, n, kZero));
    }
}

// With NBands - 1 rows the first and the last slot of a column add up to one element.
// clang-format off
TEST_CASE_TEMPLATE("Two slots of one element", M,
    CyclicBandMatrix<double, int, 4, 4, 5>, CyclicBandMatrix<double, int, kDyn, kDyn, 5>,
    CyclicBandMatrix<double, int>) {
    // clang-format on
    M matrix(4, 4, 5);
    for (std::size_t j{0}; j < 4; ++j) {
        CAPTURE(j);
        const std::size_t i{(j + 2) % 4};
        Matrix<double> expected(4, 4, 0.0);
        const auto slots{matrix.col(j)};
        slots[0] = 1.0;
        slots[4] = 2.0;
        expected[i, j] = 3.0;
        checkElements(matrix, expected);
        checkElements(DokMatrix<double, int>{matrix}, expected);

        matrix.updateCoeff(i, j, 7.0);
        CHECK_EQ(slots[0] + slots[4], 7.0);
        CHECK_EQ(slots[0] * slots[4], 0.0);

        slots[0] = 1.0;
        slots[4] = 2.0;
        matrix.eraseCoeff(i, j);
        CHECK_EQ(slots[0], 0.0);
        CHECK_EQ(slots[4], 0.0);

        slots[0] = 1.0;
        slots[4] = -1.0;
        CHECK_EQ(matrix.nnzs(), 0);
        matrix.clear();
    }
}

// clang-format off
TEST_CASE_TEMPLATE("Reshape", M,
    CyclicBandMatrix<double, int, kDyn, kDyn, 5>, CyclicBandMatrix<double, int>,
    pmr::CyclicBandMatrix<double, int>, CyclicBandMatrix<std::complex<double>, int>) {
    // clang-format on
    using value_type = typename M::value_type;
    M matrix(5, 5, 5);
    Matrix<value_type> expected{fillBands(matrix)};
    for (const std::size_t n : {9UZ, 6UZ, 4UZ, 5UZ, 8UZ, 4UZ, 4UZ, 9UZ, 0UZ, 5UZ}) {
        CAPTURE(n);
        // Keeps the elements inside both shapes and on the bands of both.
        const std::size_t old_n{matrix.nrows()};
        Matrix<value_type> resized(n, n, value_type{0});
        for (std::size_t i{0}; i < std::min(n, old_n); ++i) {
            for (std::size_t j{0}; j < std::min(n, old_n); ++j) {
                if (isOnBands(i, j, n, 5)) {
                    resized[i, j] = expected[i, j];
                }
            }
        }
        matrix.reshape(n, n);
        CHECK_EQ(matrix.nbands(), 5);
        checkElements(matrix, resized);
        expected = fillBands(matrix);
        checkElements(matrix, expected);

        for (const auto& [nrows, ncols] :
             std::array<std::pair<std::size_t, std::size_t>, 3>{{{n + 5, n + 6}, {3, 3}, {1, 1}}}) {
#if BASJOO_CHECK_PARAMS == 1
            CHECK_THROWS_AS(matrix.reshape(nrows, ncols), std::invalid_argument);
#else
            CHECK_NOTHROW(matrix.reshape(nrows, ncols));
#endif
        }
        checkElements(matrix, expected);
    }
}

TEST_CASE("Reshape of fixed rows and columns") {
    CyclicBandMatrix<double, int, 7, 7, 5> matrix(7, 7);
    const Matrix<double> expected{fillBands(matrix)};
    CHECK_NOTHROW(matrix.reshape(7, 7));
#if BASJOO_CHECK_PARAMS == 1
    CHECK_THROWS_AS(matrix.reshape(6, 6), std::invalid_argument);
#else
    CHECK_NOTHROW(matrix.reshape(6, 6));
#endif
    checkElements(matrix, expected);
}

TEST_SUITE("Conversion") {
    TEST_CASE_TEMPLATE(
        "between CyclicBandMatrix and the other sparse matrices", T, DokMatrix<double, int>,
        LilMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
        CsrMatrix<double, int>
    ) {
        for (const std::size_t n : {4UZ, 7UZ}) {
            CAPTURE(n);
            CyclicBandMatrix<double, int> matrix(n, n, 5);
            const Matrix<double> expected{fillBands(matrix)};
            const T sparse_matrix{matrix};
            checkElements(sparse_matrix, expected);
            const CyclicBandMatrix<double, int> other{sparse_matrix};
            CHECK_EQ(other.nbands(), 5);
            checkElements(other, expected);
        }
    }

    // clang-format off
    TEST_CASE_TEMPLATE("from a DokMatrix", M,
        CyclicBandMatrix<double, int, 8, 8, 5>,
        CyclicBandMatrix<double, int, kDyn, kDyn, 5>, CyclicBandMatrix<double, int>,
        pmr::CyclicBandMatrix<double, int>) {
        // clang-format on
        constexpr bool kDynamicBands{M::band_extents_type::static_extent(0) == kDyn};
        DokMatrix<double, int, typename M::allocator_type> dok_matrix(8, 8);
        Matrix<double> expected(8, 8, 0.0);
        // The corners are next to the main diagonal.
        expected[0, 7] = 1.0;
        expected[7, 0] = 2.0;
        dok_matrix.updateCoeff(0, 7, 1.0);
        dok_matrix.updateCoeff(7, 0, 2.0);
        dok_matrix.updateCoeff(0, 4, 0.0); // a stored zero takes no band

        const M narrow{dok_matrix};
        CHECK_EQ(narrow.nbands(), kDynamicBands ? 3 : 5);
        checkElements(narrow, expected);

        // The first two are 3 places off the main diagonal, the last one is halfway around.
        struct Element final {
            std::size_t row, col, nbands;
        };
        for (const auto& [row, col, nbands] :
             std::array<Element, 3>{{{1, 4, 7}, {6, 1, 7}, {6, 2, 9}}}) {
            auto wide_matrix{dok_matrix};
            wide_matrix.updateCoeff(row, col, 3.0);
            if constexpr (kDynamicBands) {
                Matrix<double> wide_expected{expected};
                wide_expected[row, col] = 3.0;
                const M wide{wide_matrix};
                CHECK_EQ(wide.nbands(), nbands);
                checkElements(wide, wide_expected);
            } else {
#if BASJOO_CHECK_PARAMS == 1
                CHECK_THROWS_AS(M{wide_matrix}, std::out_of_range);
#else
                checkElements(M{wide_matrix}, expected);
#endif
            }
        }

        dok_matrix.clear();
        const M empty{dok_matrix};
        CHECK_EQ(empty.nbands(), kDynamicBands ? 1 : 5);
        checkElements(empty, Matrix<double>(8, 8, 0.0));
    }
}

TEST_SUITE("Serialization") {
    // clang-format off
    TEST_CASE_TEMPLATE("round trip", M,
        CyclicBandMatrix<double, int, 4, 4, 5>, CyclicBandMatrix<double, int, 7, 7, 5>,
        CyclicBandMatrix<double, int, kDyn, kDyn, 5>,
        CyclicBandMatrix<double, int>, pmr::CyclicBandMatrix<double, int>,
        CyclicBandMatrix<float, int>, CyclicBandMatrix<std::complex<double>, int>) {
        // clang-format on
        for (const std::size_t n : testedNumRows<M>()) {
            CAPTURE(n);
            M matrix(n, n, 5);
            const auto expected{fillBands(matrix)};
            auto [data, out] = zpp::bits::data_out();
            out(matrix).or_throw();

            M other;
            auto in{zpp::bits::in(data)};
            in(other).or_throw();
            CHECK_EQ(other.nbands(), 5);
            checkElements(other, expected);
        }
    }

    TEST_CASE("an archive of no matrix leaves an empty one") {
        struct Archive final {
            std::size_t nrows, ncols, nbands, size;
        };
        // Three times the rows of the last archive wrap around to its size.
        constexpr std::size_t kThird{std::numeric_limits<std::size_t>::max() / 3};
        for (const auto& [nrows, ncols, nbands, size] : std::array<Archive, 9>{
                 {{5, 5, 3, 14},
                  {5, 5, 3, 16},
                  {5, 5, 2, 10},
                  {5, 5, 0, 0},
                  {5, 5, 5, 15},
                  {5, 4, 3, 12},
                  {3, 3, 5, 15},
                  {0, 0, 3, 3},
                  {kThird + 1, kThird + 1, 3, 2}}
             }) {
            CAPTURE(ncols);
            CAPTURE(nbands);
            CAPTURE(size);
            auto [data, out] = zpp::bits::data_out();
            out(nrows, ncols, nbands, std::vector<double>(size, 1.0)).or_throw();

            CyclicBandMatrix<double, int> matrix(5, 5, 3);
            auto in{zpp::bits::in(data)};
            CHECK(in(matrix) == std::errc::invalid_argument);
            CHECK_EQ(matrix.nbands(), 1);
            checkElements(matrix, Matrix<double>(0, 0));
            // It takes a new shape like any other matrix.
            matrix.reshape(2, 2);
            matrix.updateCoeff(1, 1, 1.0);
            CHECK_EQ(matrix.nnzs(), 1);
        }
    }

    TEST_CASE("an archive of other fixed sizes") {
        CyclicBandMatrix<double, int> matrix(5, 5, 3);
        fillBands(matrix);
        auto [data, out] = zpp::bits::data_out();
        out(matrix).or_throw();

        CyclicBandMatrix<double, int, kDyn, kDyn, 5> other_bands(5, 5);
        CHECK(zpp::bits::in(data)(other_bands) == std::errc::invalid_argument);
        checkElements(other_bands, Matrix<double>(0, 0));

        data.resize(data.size() - 1);
        CHECK(zpp::bits::failure(zpp::bits::in(data)(matrix)));
        checkElements(matrix, Matrix<double>(0, 0));
    }
}

TEST_CASE("the memory resource holds every buffer") {
    std::pmr::monotonic_buffer_resource resource{std::pmr::new_delete_resource()};
    std::pmr::monotonic_buffer_resource other_resource{std::pmr::new_delete_resource()};
    const NoDefaultResource no_default_resource{};

    pmr::CyclicBandMatrix<double, int> matrix(7, 7, 5, &resource);
    const Matrix<double> expected{fillBands(matrix)};
    const pmr::DokMatrix<double, int> dok_matrix{matrix};
    CHECK_EQ(dok_matrix.get_allocator().resource(), &resource);
    pmr::CyclicBandMatrix<double, int> other{dok_matrix};
    CHECK_EQ(other.get_allocator().resource(), &resource);
    checkElements(other, expected);
    other.reshape(50, 50);
    CHECK_EQ(other.get_allocator().resource(), &resource);

    auto [data, out] = zpp::bits::data_out();
    out(matrix).or_throw();
    pmr::CyclicBandMatrix<double, int> read(&other_resource);
    auto in = zpp::bits::in(data);
    in(read).or_throw();
    checkElements(read, expected);
    data.resize(data.size() - 1);
    CHECK(zpp::bits::failure(zpp::bits::in(data)(read)));
    CHECK_EQ(read.get_allocator().resource(), &other_resource);
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE("the constructors reject other sizes") {
    CHECK_THROWS_AS((CyclicBandMatrix<double, int>(5, 5, 2)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int>(5, 5, 0)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int>(6, 5, 3)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int>(3, 3, 5)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int, kDyn, kDyn, 3>(1, 1)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int, kDyn, kDyn, 3>(5, 5, 5)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int, 5, 5, 3>(6, 6, 3)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int, 5, 5, 3>(6, 6)), std::invalid_argument);
    CHECK_THROWS_AS((CyclicBandMatrix<double, int, 5, 5, 3>(5, 5, 1)), std::invalid_argument);
    CHECK_THROWS_AS(
        (CyclicBandMatrix<double, int>(DokMatrix<double, int>(6, 5))), std::invalid_argument
    );
    CHECK_NOTHROW(CyclicBandMatrix<double, int>(0, 0, 3));
    CHECK_NOTHROW(CyclicBandMatrix<double, int>(4, 4, 5));
}
#endif

} // namespace basjoo::math

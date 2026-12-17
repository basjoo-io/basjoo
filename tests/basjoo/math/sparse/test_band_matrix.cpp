/**
 * @file test_band_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Tests of BandMatrix against a dense reference.
 * @version 0.1
 * @date 2026-12-12
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/band_matrix.hpp"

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
concept ValidSizes = requires { typename BandMatrix<double, int, NRows, NCols, NBands>; };

static_assert(ValidSizes<kDyn, kDyn, kDyn> && ValidSizes<kDyn, kDyn, 1> && ValidSizes<6, 5, 3>);
static_assert(ValidSizes<2, 2, 7>);
// Fixed rows and columns fix the number of bands.
static_assert(!ValidSizes<6, 5, kDyn>);
static_assert(!ValidSizes<6, kDyn, 3> && !ValidSizes<kDyn, 5, 3>);
static_assert(!ValidSizes<6, 5, 0> && !ValidSizes<6, 5, 2> && !ValidSizes<kDyn, kDyn, 4>);

static_assert(SparseMatArithmetic<BandMatrix<double, int>>);
static_assert(SparseMatArithmetic<BandMatrix<std::complex<float>, long, 6, 5, 3>>);

// An empty matrix takes no memory.
static_assert(std::is_nothrow_default_constructible_v<BandMatrix<double, int>>);
static_assert(std::is_nothrow_default_constructible_v<BandMatrix<double, int, 6, 5, 3>>);
static_assert(std::is_nothrow_constructible_v<
              BandMatrix<double, int>, const BandMatrix<double, int>::allocator_type&>);
// A fixed shape stays put, so reshape throws only through the check; a dynamic one reallocates.
static_assert(
    noexcept(std::declval<BandMatrix<double, int, 6, 5, 3>&>().reshape(6, 5)) ==
    !BASJOO_CHECK_PARAMS
);
static_assert(!noexcept(std::declval<BandMatrix<double, int>&>().reshape(6, 5)));
// So do the constructors from sizes, which allocate nothing for a fixed shape.
static_assert(
    std::is_nothrow_constructible_v<BandMatrix<double, int, 6, 5, 3>, std::size_t, std::size_t> ==
    !BASJOO_CHECK_PARAMS
);
static_assert(
    std::is_nothrow_constructible_v<
        BandMatrix<double, int, 6, 5, 3>, std::size_t, std::size_t, std::size_t> ==
    !BASJOO_CHECK_PARAMS
);
static_assert(
    !std::is_nothrow_constructible_v<BandMatrix<double, int>, std::size_t, std::size_t, std::size_t>
);
static_assert(
    noexcept(std::declval<BandMatrix<double, int>&>().updateCoeff(0, 0, 1.0)) ==
    !BASJOO_CHECK_PARAMS
);

// Fixed sizes take no space.
static_assert(sizeof(BandMatrix<double, int, 6, 5, 3>) == sizeof(double) * 5 * 3);

auto isOnBands(std::size_t i, std::size_t j, std::size_t nbands) -> bool {
    return (i > j ? i - j : j - i) <= nbands / 2;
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

// Sets every element on the bands, and every slot that holds none to a value nothing may read.
// Returns the elements.
template <typename M>
auto fillBands(M& matrix) -> Matrix<typename M::value_type> {
    using value_type = typename M::value_type;
    Matrix<value_type> expected(matrix.nrows(), matrix.ncols(), value_type{0});
    const std::size_t k{matrix.nbands() / 2};
    for (std::size_t j{0}; j < matrix.ncols(); ++j) {
        const auto slots{matrix.col(j)};
        for (std::size_t s{0}; s < slots.size(); ++s) {
            if (j + s < k || j + s - k >= matrix.nrows()) {
                slots[s] = static_cast<value_type>(1E30F);
            }
        }
        for (std::size_t i{0}; i < matrix.nrows(); ++i) {
            if (isOnBands(i, j, matrix.nbands())) {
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

// 6 rows, 5 columns and 3 bands.
// clang-format off
TEST_CASE_TEMPLATE("Basic", M,
    BandMatrix<double, int, 6, 5, 3>,
    BandMatrix<double, int, kDyn, kDyn, 3>, BandMatrix<double, int>, pmr::BandMatrix<double, int>,
    BandMatrix<float, int, 6, 5, 3>, BandMatrix<float, int, kDyn, kDyn, 3>, BandMatrix<float, int>,
    BandMatrix<std::complex<double>, int, 6, 5, 3>,
    BandMatrix<std::complex<double>, int, kDyn, kDyn, 3>, BandMatrix<std::complex<double>, int>) {
    // clang-format on
    using value_type = typename M::value_type;
    constexpr value_type kZero{0};
    constexpr value_type kOne{1};
    M matrix(6, 5, 3);
    CHECK_EQ(matrix.nbands(), 3);
    checkElements(matrix, Matrix<value_type>(6, 5, kZero));

    Matrix<value_type> expected{fillBands(matrix)};
    checkElements(matrix, expected);

    SUBCASE("a column is the slots of the elements on its bands") {
        const M& const_matrix{matrix};
        for (std::size_t j{0}; j < 5; ++j) {
            CHECK_EQ(matrix.col(j).size(), 3);
            CHECK_EQ(const_matrix.col(j).data(), matrix.col(0).data() + j * 3);
            for (std::size_t i{j > 0 ? j - 1 : 0}; i < std::min<std::size_t>(j + 2, 6); ++i) {
                CHECK(const_matrix.col(j)[i + 1 - j] == expected[i, j]);
            }
        }
        matrix.col(2)[0] = kOne;
        CHECK(matrix.coeff(1, 2) == kOne);
    }

    SUBCASE("overwriting and erasing") {
        matrix.updateCoeff(3, 3, kOne);
        matrix.updateCoeff(4, 3, kZero);
        matrix.eraseCoeff(0, 1);
        matrix.eraseCoeff(0, 4); // off the bands
        expected[3, 3] = kOne;
        expected[4, 3] = kZero;
        expected[0, 1] = kZero;
        checkElements(matrix, expected);

        matrix.reserve(100);
        matrix.compress();
        checkElements(matrix, expected);

        matrix.clear();
        CHECK_EQ(matrix.nbands(), 3);
        checkElements(matrix, Matrix<value_type>(6, 5, kZero));
    }

    SUBCASE("an index outside the matrix reads as zero and is ignored on writing") {
        constexpr std::size_t kHuge{std::numeric_limits<std::size_t>::max()};
        for (const auto& [row, col] :
             std::array<std::pair<long, long>, 5>{{{-1, 0}, {0, -1}, {6, 4}, {4, 5}, {-1, -1}}}) {
            CHECK_NOTHROW(matrix.updateCoeff(row, col, kOne));
            matrix.eraseCoeff(row, col);
            CHECK(matrix.coeff(row, col) == kZero);
            CHECK(matrix[row, col] == kZero);
        }
        CHECK_NOTHROW(matrix.updateCoeff(kHuge, 0, kOne));
        CHECK_NOTHROW(matrix.updateCoeff(0, kHuge, kOne));
        CHECK(matrix.coeff(kHuge, 0) == kZero);
        checkElements(matrix, expected);
    }

    SUBCASE("writing off the bands") {
        for (const auto& [row, col] :
             std::array<std::pair<int, int>, 3>{{{0, 2}, {5, 0}, {5, 3}}}) {
            for (const value_type& value : {kOne, kZero}) {
#if BASJOO_CHECK_PARAMS == 1
                CHECK_THROWS_AS(matrix.updateCoeff(row, col, value), std::out_of_range);
#else
                CHECK_NOTHROW(matrix.updateCoeff(row, col, value));
#endif
            }
        }
        checkElements(matrix, expected);
    }

#if BASJOO_CHECK_PARAMS == 1
    SUBCASE("a column outside the matrix") {
        CHECK_THROWS_AS(static_cast<void>(matrix.col(5)), std::out_of_range);
        CHECK_THROWS_AS(static_cast<void>(std::as_const(matrix).col(5)), std::out_of_range);
    }
#endif
}

// clang-format off
TEST_CASE_TEMPLATE("Reshape", M,
    BandMatrix<double, int, kDyn, kDyn, 3>, BandMatrix<double, int>, pmr::BandMatrix<double, int>,
    BandMatrix<std::complex<double>, int>) {
    // clang-format on
    using value_type = typename M::value_type;
    M matrix(4, 5, 3);
    Matrix<value_type> expected{fillBands(matrix)};
    // Growing again after shrinking brings no element back.
    for (const auto& [nrows, ncols] : std::array<std::pair<std::size_t, std::size_t>, 7>{
             {{8, 7}, {3, 6}, {8, 7}, {6, 2}, {9, 9}, {0, 0}, {4, 5}}
         }) {
        CAPTURE(nrows);
        CAPTURE(ncols);
        Matrix<value_type> resized(nrows, ncols, value_type{0});
        for (std::size_t i{0}; i < std::min<std::size_t>(nrows, expected.nrows()); ++i) {
            for (std::size_t j{0}; j < std::min<std::size_t>(ncols, expected.ncols()); ++j) {
                resized[i, j] = expected[i, j];
            }
        }
        matrix.reshape(nrows, ncols);
        CHECK_EQ(matrix.nbands(), 3);
        checkElements(matrix, resized);
        expected = fillBands(matrix);
        checkElements(matrix, expected);
    }
}

TEST_CASE("Reshape of fixed rows and columns") {
    BandMatrix<double, int, 6, 5, 3> matrix(6, 5);
    const Matrix<double> expected{fillBands(matrix)};
    CHECK_NOTHROW(matrix.reshape(6, 5));
#if BASJOO_CHECK_PARAMS == 1
    CHECK_THROWS_AS(matrix.reshape(5, 5), std::invalid_argument);
    CHECK_THROWS_AS(matrix.reshape(6, 6), std::invalid_argument);
#else
    CHECK_NOTHROW(matrix.reshape(5, 5));
    CHECK_NOTHROW(matrix.reshape(6, 6));
#endif
    checkElements(matrix, expected);
}

TEST_SUITE("Conversion") {
    TEST_CASE_TEMPLATE(
        "between BandMatrix and the other sparse matrices", T, DokMatrix<double, int>,
        LilMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
        CsrMatrix<double, int>
    ) {
        BandMatrix<double, int> matrix(6, 5, 3);
        const Matrix<double> expected{fillBands(matrix)};
        const T sparse_matrix{matrix};
        checkElements(sparse_matrix, expected);
        const BandMatrix<double, int> other{sparse_matrix};
        CHECK_EQ(other.nbands(), 3);
        checkElements(other, expected);
    }

    // clang-format off
    TEST_CASE_TEMPLATE("from a DokMatrix", M,
        BandMatrix<double, int, 6, 5, 5>,
        BandMatrix<double, int, kDyn, kDyn, 5>, BandMatrix<double, int>,
        pmr::BandMatrix<double, int>) {
        // clang-format on
        constexpr bool kDynamicBands{M::band_extents_type::static_extent(0) == kDyn};
        DokMatrix<double, int, typename M::allocator_type> dok_matrix(6, 5);
        Matrix<double> expected(6, 5, 0.0);
        expected[2, 2] = 1.0;
        expected[3, 2] = 2.0;
        dok_matrix.updateCoeff(2, 2, 1.0);
        dok_matrix.updateCoeff(3, 2, 2.0);
        dok_matrix.updateCoeff(0, 4, 0.0); // a stored zero takes no band

        const M narrow{dok_matrix};
        CHECK_EQ(narrow.nbands(), kDynamicBands ? 3 : 5);
        checkElements(narrow, expected);

        // Above and below the main diagonal.
        for (const auto& [row, col] : std::array<std::pair<int, int>, 2>{{{1, 4}, {5, 2}}}) {
            auto wide_matrix{dok_matrix};
            wide_matrix.updateCoeff(row, col, 3.0);
            if constexpr (kDynamicBands) {
                Matrix<double> wide_expected{expected};
                wide_expected[row, col] = 3.0;
                const M wide{wide_matrix};
                CHECK_EQ(wide.nbands(), 7);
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
        checkElements(empty, Matrix<double>(6, 5, 0.0));
    }
}

TEST_SUITE("Serialization") {
    // clang-format off
    TEST_CASE_TEMPLATE("round trip", M,
        BandMatrix<double, int, 6, 5, 3>,
        BandMatrix<double, int, kDyn, kDyn, 3>, BandMatrix<double, int>,
        pmr::BandMatrix<double, int>, BandMatrix<float, int>,
        BandMatrix<std::complex<double>, int>) {
        // clang-format on
        M matrix(6, 5, 3);
        const auto expected{fillBands(matrix)};
        auto [data, out] = zpp::bits::data_out();
        out(matrix).or_throw();

        M other;
        auto in{zpp::bits::in(data)};
        in(other).or_throw();
        CHECK_EQ(other.nbands(), 3);
        checkElements(other, expected);
    }

    TEST_CASE("an archive of no matrix leaves an empty one") {
        struct Archive final {
            std::size_t nrows, ncols, nbands, size;
        };
        // Three times the columns of the last archive wrap around to its size.
        constexpr std::size_t kThird{std::numeric_limits<std::size_t>::max() / 3};
        for (const auto& [nrows, ncols, nbands, size] : std::array<Archive, 7>{
                 {{6, 5, 3, 14},
                  {6, 5, 3, 16},
                  {6, 5, 2, 10},
                  {6, 5, 0, 0},
                  {6, 5, 5, 15},
                  {6, 0, 3, 3},
                  {6, kThird + 1, 3, 2}}
             }) {
            CAPTURE(ncols);
            CAPTURE(nbands);
            CAPTURE(size);
            auto [data, out] = zpp::bits::data_out();
            out(nrows, ncols, nbands, std::vector<double>(size, 1.0)).or_throw();

            BandMatrix<double, int> matrix(6, 5, 3);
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
        BandMatrix<double, int> matrix(6, 5, 3);
        fillBands(matrix);
        auto [data, out] = zpp::bits::data_out();
        out(matrix).or_throw();

        BandMatrix<double, int, kDyn, kDyn, 5> other_bands(6, 5);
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

    pmr::BandMatrix<double, int> matrix(6, 5, 3, &resource);
    const Matrix<double> expected{fillBands(matrix)};
    const pmr::DokMatrix<double, int> dok_matrix{matrix};
    CHECK_EQ(dok_matrix.get_allocator().resource(), &resource);
    pmr::BandMatrix<double, int> other{dok_matrix};
    CHECK_EQ(other.get_allocator().resource(), &resource);
    checkElements(other, expected);
    other.reshape(50, 50);
    CHECK_EQ(other.nnzs(), matrix.nnzs());

    auto [data, out] = zpp::bits::data_out();
    out(matrix).or_throw();
    pmr::BandMatrix<double, int> read(&other_resource);
    auto in = zpp::bits::in(data);
    in(read).or_throw();
    checkElements(read, expected);
    data.resize(data.size() - 1);
    CHECK(zpp::bits::failure(zpp::bits::in(data)(read)));
    CHECK_EQ(read.get_allocator().resource(), &other_resource);
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE("the constructors reject other sizes") {
    CHECK_THROWS_AS((BandMatrix<double, int>(6, 5, 2)), std::invalid_argument);
    CHECK_THROWS_AS((BandMatrix<double, int>(6, 5, 0)), std::invalid_argument);
    CHECK_THROWS_AS((BandMatrix<double, int, kDyn, kDyn, 3>(6, 5, 5)), std::invalid_argument);
    CHECK_THROWS_AS((BandMatrix<double, int, 6, 5, 3>(5, 5)), std::invalid_argument);
    CHECK_THROWS_AS((BandMatrix<double, int, 6, 5, 3>(6, 6)), std::invalid_argument);
    CHECK_THROWS_AS((BandMatrix<double, int, 6, 5, 3>(6, 5, 1)), std::invalid_argument);
    CHECK_THROWS_AS(
        (BandMatrix<double, int, 6, 5, 3>(DokMatrix<double, int>(6, 6))), std::invalid_argument
    );
    CHECK_NOTHROW(BandMatrix<double, int>(0, 0, 3));
    CHECK_NOTHROW(BandMatrix<double, int>(2, 2, 7));
}
#endif

} // namespace basjoo::math

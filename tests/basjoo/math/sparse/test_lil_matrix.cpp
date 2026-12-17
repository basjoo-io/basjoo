/**
 * @file test_lil_matrix.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-10-28
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/lil_matrix.hpp"

#include <cstddef>
#include <type_traits>

#include "zpp_bits.h"

#include "basjoo/math/sparse/coo_matrix.hpp"
#include "basjoo/math/sparse/csc_matrix.hpp"
#include "basjoo/math/sparse/csr_matrix.hpp"
#include "basjoo/math/sparse/dok_matrix.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

TEST_CASE("Basic") {
    LilMatrix<double, int> lil_matrix(4, 8);

    std::initializer_list<std::pair<const int, double>> row_vector_0{
        {3, 1.5}, {1, 345.2}, {0, 567.4}, {5, 0.0}
    };
    std::initializer_list<std::pair<const int, double>> row_vector_3{
        {2, 1.57}, {4, -35.2}, {1, 0.0}, {3, 3775.0}
    };

    lil_matrix.updateRow(0, row_vector_0);
    lil_matrix.updateRow(3, row_vector_3);

    CHECK_EQ(lil_matrix.nrows(), 4);
    CHECK_EQ(lil_matrix.ncols(), 8);
    CHECK_EQ(lil_matrix.nnzs(), 8);

    CHECK_EQ(lil_matrix.coeff(0, 3), 1.5);
    CHECK_EQ(lil_matrix.coeff(0, 1), 345.2);
    CHECK_EQ(lil_matrix.coeff(0, 0), 567.4);
    CHECK_EQ(lil_matrix.coeff(0, 5), 0.0);
    CHECK_EQ(lil_matrix.coeff(0, 2), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 2), 1.57);
    CHECK_EQ(lil_matrix.coeff(3, 4), -35.2);
    CHECK_EQ(lil_matrix.coeff(3, 1), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 3), 3775.0);

    CHECK_EQ(lil_matrix[0, 3], 1.5);
    CHECK_EQ(lil_matrix[0, 1], 345.2);
    CHECK_EQ(lil_matrix[0, 0], 567.4);
    CHECK_EQ(lil_matrix[0, 5], 0.0);
    CHECK_EQ(lil_matrix[0, 2], 0.0);
    CHECK_EQ(lil_matrix[3, 2], 1.57);
    CHECK_EQ(lil_matrix[3, 4], -35.2);
    CHECK_EQ(lil_matrix[3, 1], 0.0);
    CHECK_EQ(lil_matrix[3, 3], 3775.0);
}

TEST_CASE("Reshape") {
    LilMatrix<double, int> lil_matrix(4, 8);

    std::initializer_list<std::pair<const int, double>> row_vector_0{
        {3, 1.5}, {1, 345.2}, {0, 567.4}, {5, 0.0}
    };
    std::initializer_list<std::pair<const int, double>> row_vector_3{
        {2, 1.57}, {4, -35.2}, {1, 0.0}, {3, 3775.0}
    };

    lil_matrix.updateRow(0, row_vector_0);
    lil_matrix.updateRow(3, row_vector_3);

    lil_matrix.reshape(2, 4);

    CHECK_EQ(lil_matrix.nrows(), 2);
    CHECK_EQ(lil_matrix.ncols(), 4);
    CHECK_EQ(lil_matrix.nnzs(), 3);

    CHECK_EQ(lil_matrix.coeff(0, 3), 1.5);
    CHECK_EQ(lil_matrix.coeff(0, 1), 345.2);
    CHECK_EQ(lil_matrix.coeff(0, 0), 567.4);
    CHECK_EQ(lil_matrix.coeff(0, 5), 0.0);
    CHECK_EQ(lil_matrix.coeff(0, 2), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 2), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 4), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 1), 0.0);
    CHECK_EQ(lil_matrix.coeff(3, 3), 0.0);

    CHECK_EQ(lil_matrix[0, 3], 1.5);
    CHECK_EQ(lil_matrix[0, 1], 345.2);
    CHECK_EQ(lil_matrix[0, 0], 567.4);
    CHECK_EQ(lil_matrix[0, 5], 0.0);
    CHECK_EQ(lil_matrix[0, 2], 0.0);
    CHECK_EQ(lil_matrix[3, 2], 0.0);
    CHECK_EQ(lil_matrix[3, 4], 0.0);
    CHECK_EQ(lil_matrix[3, 1], 0.0);
    CHECK_EQ(lil_matrix[3, 3], 0.0);
}

TEST_SUITE("Conversion") {
    TEST_CASE_TEMPLATE(
        "FromLilMatrix", T, DokMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
        CsrMatrix<double, int>
    ) {
        LilMatrix<double, int> lil_matrix(4, 8);

        lil_matrix.updateCoeff(0, 3, 1.5);
        lil_matrix.updateCoeff(0, 1, 345.2);
        lil_matrix.updateCoeff(0, 0, 567.4);
        lil_matrix.updateCoeff(0, 5, 0.0);
        lil_matrix.updateCoeff(3, 2, 1.57);
        lil_matrix.updateCoeff(3, 4, -35.2);
        lil_matrix.updateCoeff(3, 1, 0.0);
        lil_matrix.updateCoeff(3, 3, 3775.0);

        T sparse_matrix{lil_matrix};

        CHECK_EQ(sparse_matrix.nrows(), 4);
        CHECK_EQ(sparse_matrix.ncols(), 8);
        CHECK_EQ(sparse_matrix.nnzs(), 8);

        CHECK_EQ(sparse_matrix.coeff(0, 3), 1.5);
        CHECK_EQ(sparse_matrix.coeff(0, 1), 345.2);
        CHECK_EQ(sparse_matrix.coeff(0, 0), 567.4);
        CHECK_EQ(sparse_matrix.coeff(0, 5), 0.0);
        CHECK_EQ(sparse_matrix.coeff(0, 2), 0.0);
        CHECK_EQ(sparse_matrix.coeff(3, 2), 1.57);
        CHECK_EQ(sparse_matrix.coeff(3, 4), -35.2);
        CHECK_EQ(sparse_matrix.coeff(3, 1), 0.0);
        CHECK_EQ(sparse_matrix.coeff(3, 3), 3775.0);

        CHECK_EQ(sparse_matrix[0, 3], 1.5);
        CHECK_EQ(sparse_matrix[0, 1], 345.2);
        CHECK_EQ(sparse_matrix[0, 0], 567.4);
        CHECK_EQ(sparse_matrix[0, 5], 0.0);
        CHECK_EQ(sparse_matrix[0, 2], 0.0);
        CHECK_EQ(sparse_matrix[3, 2], 1.57);
        CHECK_EQ(sparse_matrix[3, 4], -35.2);
        CHECK_EQ(sparse_matrix[3, 1], 0.0);
        CHECK_EQ(sparse_matrix[3, 3], 3775.0);
    }

    TEST_CASE_TEMPLATE(
        "ToLilMatrix", T, DokMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
        CsrMatrix<double, int>
    ) {
        T sparse_matrix(4, 8);

        sparse_matrix.updateCoeff(0, 3, 1.5);
        sparse_matrix.updateCoeff(0, 1, 345.2);
        sparse_matrix.updateCoeff(0, 0, 567.4);
        sparse_matrix.updateCoeff(0, 5, 0.0);
        sparse_matrix.updateCoeff(3, 2, 1.57);
        sparse_matrix.updateCoeff(3, 4, -35.2);
        sparse_matrix.updateCoeff(3, 1, 0.0);
        sparse_matrix.updateCoeff(3, 3, 3775.0);

        LilMatrix<double, int> lil_matrix{sparse_matrix};

        CHECK_EQ(lil_matrix.nrows(), 4);
        CHECK_EQ(lil_matrix.ncols(), 8);
        CHECK_EQ(lil_matrix.nnzs(), 8);

        CHECK_EQ(lil_matrix.coeff(0, 3), 1.5);
        CHECK_EQ(lil_matrix.coeff(0, 1), 345.2);
        CHECK_EQ(lil_matrix.coeff(0, 0), 567.4);
        CHECK_EQ(lil_matrix.coeff(0, 5), 0.0);
        CHECK_EQ(lil_matrix.coeff(0, 2), 0.0);
        CHECK_EQ(lil_matrix.coeff(3, 2), 1.57);
        CHECK_EQ(lil_matrix.coeff(3, 4), -35.2);
        CHECK_EQ(lil_matrix.coeff(3, 1), 0.0);
        CHECK_EQ(lil_matrix.coeff(3, 3), 3775.0);

        CHECK_EQ(lil_matrix[0, 3], 1.5);
        CHECK_EQ(lil_matrix[0, 1], 345.2);
        CHECK_EQ(lil_matrix[0, 0], 567.4);
        CHECK_EQ(lil_matrix[0, 5], 0.0);
        CHECK_EQ(lil_matrix[0, 2], 0.0);
        CHECK_EQ(lil_matrix[3, 2], 1.57);
        CHECK_EQ(lil_matrix[3, 4], -35.2);
        CHECK_EQ(lil_matrix[3, 1], 0.0);
        CHECK_EQ(lil_matrix[3, 3], 3775.0);
    }
}

TEST_CASE("Serialization") {
    LilMatrix<double, int> lil_matrix(4, 8);

    std::initializer_list<std::pair<const int, double>> row_vector_0{
        {3, 1.5}, {1, 345.2}, {0, 567.4}, {5, 0.0}
    };
    std::initializer_list<std::pair<const int, double>> row_vector_3{
        {2, 1.57}, {4, -35.2}, {1, 0.0}, {3, 3775.0}
    };

    lil_matrix.updateRow(0, std::move(row_vector_0));
    lil_matrix.updateRow(3, row_vector_3);

    auto [data, out] = zpp::bits::data_out();
    out(lil_matrix).or_throw();

    std::size_t nrows{0}, ncols{0};
    auto shape_in = zpp::bits::in(data);
    shape_in(nrows, ncols).or_throw();
    CHECK_EQ(nrows, 4);
    CHECK_EQ(ncols, 8);

    LilMatrix<double, int> other_lil_matrix;
    auto in = zpp::bits::in(data);
    in(other_lil_matrix).or_throw();

    CHECK_EQ(other_lil_matrix.nrows(), 4);
    CHECK_EQ(other_lil_matrix.ncols(), 8);
    CHECK_EQ(other_lil_matrix.nnzs(), 8);

    CHECK_EQ(other_lil_matrix.coeff(0, 3), 1.5);
    CHECK_EQ(other_lil_matrix.coeff(0, 1), 345.2);
    CHECK_EQ(other_lil_matrix.coeff(0, 0), 567.4);
    CHECK_EQ(other_lil_matrix.coeff(0, 5), 0.0);
    CHECK_EQ(other_lil_matrix.coeff(0, 2), 0.0);
    CHECK_EQ(other_lil_matrix.coeff(3, 2), 1.57);
    CHECK_EQ(other_lil_matrix.coeff(3, 4), -35.2);
    CHECK_EQ(other_lil_matrix.coeff(3, 1), 0.0);
    CHECK_EQ(other_lil_matrix.coeff(3, 3), 3775.0);

    CHECK_EQ(other_lil_matrix[0, 3], 1.5);
    CHECK_EQ(other_lil_matrix[0, 1], 345.2);
    CHECK_EQ(other_lil_matrix[0, 0], 567.4);
    CHECK_EQ(other_lil_matrix[0, 5], 0.0);
    CHECK_EQ(other_lil_matrix[0, 2], 0.0);
    CHECK_EQ(other_lil_matrix[3, 2], 1.57);
    CHECK_EQ(other_lil_matrix[3, 4], -35.2);
    CHECK_EQ(other_lil_matrix[3, 1], 0.0);
    CHECK_EQ(other_lil_matrix[3, 3], 3775.0);
}

TEST_CASE("A truncated archive leaves an empty matrix") {
    LilMatrix<double, int> lil_matrix(8, 8);
    lil_matrix.updateRow(0, {{3, 1.5}, {1, 345.2}});
    lil_matrix.updateRow(3, {{2, 1.57}});

    auto [data, out] = zpp::bits::data_out();
    out(lil_matrix).or_throw();
    data.pop_back();

    LilMatrix<double, int> other_lil_matrix(3, 3);
    other_lil_matrix.updateCoeff(1, 1, 1.0);
    CHECK(zpp::bits::failure(zpp::bits::in(data)(other_lil_matrix)));
    CHECK_EQ(other_lil_matrix.nrows(), 0);
    CHECK_EQ(other_lil_matrix.ncols(), 0);
    CHECK_EQ(other_lil_matrix.nnzs(), 0);
}

// An empty dictionary allocates nothing, yet neither the standard nor the Boost maps promise not to
// throw when built from an allocator: the constructors follow the dictionary.
static_assert(
    std::is_nothrow_constructible_v<LilMatrix<double, int>, const std::allocator<double>&> ==
    std::is_nothrow_constructible_v<
        typename LilMatrix<double, int>::dictionary_type, const std::allocator<double>&>
);

} // namespace basjoo::math

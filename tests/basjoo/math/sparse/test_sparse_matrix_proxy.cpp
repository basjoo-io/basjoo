/**
 * @file test_sparse_matrix_proxy.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2024-06-27
 *
 * @copyright Copyright (c) 2024 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/sparse/sparse_matrix_proxy.hpp"

#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <system_error>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/sparse/band_matrix.hpp"
#include "basjoo/math/sparse/coo_matrix.hpp"
#include "basjoo/math/sparse/csc_matrix.hpp"
#include "basjoo/math/sparse/csr_matrix.hpp"
#include "basjoo/math/sparse/cyclic_band_matrix.hpp"
#include "basjoo/math/sparse/dok_matrix.hpp"
#include "basjoo/math/sparse/lil_matrix.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

TEST_CASE("Polymorphism") {
    DokMatrix<double, int> dok_matrix(4, 8);
    dok_matrix.updateCoeff(0, 3, 1.5);
    dok_matrix.updateCoeff(0, 1, 345.2);
    dok_matrix.updateCoeff(0, 0, 567.4);
    dok_matrix.updateCoeff(0, 5, 0.0);
    dok_matrix.updateCoeff(3, 2, 1.57);
    dok_matrix.updateCoeff(3, 4, -35.2);
    dok_matrix.updateCoeff(3, 1, 0.0);
    dok_matrix.updateCoeff(3, 3, 3775.0);

    LilMatrix<double, int> lil_matrix(4, 8);
    lil_matrix.updateCoeff(0, 3, 1.5);
    lil_matrix.updateCoeff(0, 1, 345.2);
    lil_matrix.updateCoeff(0, 0, 567.4);
    lil_matrix.updateCoeff(0, 5, 0.0);
    lil_matrix.updateCoeff(3, 2, 1.57);
    lil_matrix.updateCoeff(3, 4, -35.2);
    lil_matrix.updateCoeff(3, 1, 0.0);
    lil_matrix.updateCoeff(3, 3, 3775.0);

    CooMatrix<double, int> coo_matrix(4, 8);
    coo_matrix.updateCoeff(0, 3, 1.5);
    coo_matrix.updateCoeff(0, 1, 345.2);
    coo_matrix.updateCoeff(0, 0, 567.4);
    coo_matrix.updateCoeff(0, 5, 0.0);
    coo_matrix.updateCoeff(3, 2, 1.57);
    coo_matrix.updateCoeff(3, 4, -35.2);
    coo_matrix.updateCoeff(3, 1, 0.0);
    coo_matrix.updateCoeff(3, 3, 3775.0);

    CscMatrix<double, int> csc_matrix(4, 8);
    csc_matrix.updateCoeff(0, 3, 1.5);
    csc_matrix.updateCoeff(0, 1, 345.2);
    csc_matrix.updateCoeff(0, 0, 567.4);
    csc_matrix.updateCoeff(0, 5, 0.0);
    csc_matrix.updateCoeff(3, 2, 1.57);
    csc_matrix.updateCoeff(3, 4, -35.2);
    csc_matrix.updateCoeff(3, 1, 0.0);
    csc_matrix.updateCoeff(3, 3, 3775.0);

    CsrMatrix<double, int> csr_matrix(4, 8);
    csr_matrix.updateCoeff(0, 3, 1.5);
    csr_matrix.updateCoeff(0, 1, 345.2);
    csr_matrix.updateCoeff(0, 0, 567.4);
    csr_matrix.updateCoeff(0, 5, 0.0);
    csr_matrix.updateCoeff(3, 2, 1.57);
    csr_matrix.updateCoeff(3, 4, -35.2);
    csr_matrix.updateCoeff(3, 1, 0.0);
    csr_matrix.updateCoeff(3, 3, 3775.0);

    std::vector<SparseMatrixProxy<double, int>> matrices{};
    matrices.emplace_back(makeSparseMatrixProxy(dok_matrix));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(lil_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(coo_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(csc_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(csr_matrix)));

    for (const SparseMatrixProxy<double, int>& sparse_matrix : matrices) {
        CHECK_EQ(sparse_matrix->nrows(), 4);
        CHECK_EQ(sparse_matrix->ncols(), 8);
        CHECK_EQ(sparse_matrix->nnzs(), 8);

        CHECK_EQ(sparse_matrix->coeff(0, 3), 1.5);
        CHECK_EQ(sparse_matrix->coeff(0, 1), 345.2);
        CHECK_EQ(sparse_matrix->coeff(0, 0), 567.4);
        CHECK_EQ(sparse_matrix->coeff(0, 5), 0.0);
        CHECK_EQ(sparse_matrix->coeff(0, 2), 0.0);
        CHECK_EQ(sparse_matrix->coeff(3, 2), 1.57);
        CHECK_EQ(sparse_matrix->coeff(3, 4), -35.2);
        CHECK_EQ(sparse_matrix->coeff(3, 1), 0.0);
        CHECK_EQ(sparse_matrix->coeff(3, 3), 3775.0);

        CHECK_EQ(sparse_matrix->operator[](0, 3), 1.5);
        CHECK_EQ(sparse_matrix->operator[](0, 1), 345.2);
        CHECK_EQ(sparse_matrix->operator[](0, 0), 567.4);
        CHECK_EQ(sparse_matrix->operator[](0, 5), 0.0);
        CHECK_EQ(sparse_matrix->operator[](0, 2), 0.0);
        CHECK_EQ(sparse_matrix->operator[](3, 2), 1.57);
        CHECK_EQ(sparse_matrix->operator[](3, 4), -35.2);
        CHECK_EQ(sparse_matrix->operator[](3, 1), 0.0);
        CHECK_EQ(sparse_matrix->operator[](3, 3), 3775.0);
    }
}

TEST_CASE("SerializationTest") {
    DokMatrix<double, int> dok_matrix(4, 8);
    dok_matrix.updateCoeff(0, 3, 1.5);
    dok_matrix.updateCoeff(3, 3, 3775.0);

    LilMatrix<double, int> lil_matrix(4, 8);
    lil_matrix.updateCoeff(0, 3, 1.5);
    lil_matrix.updateCoeff(3, 3, 3775.0);

    CooMatrix<double, int> coo_matrix(4, 8);
    coo_matrix.updateCoeff(0, 3, 1.5);
    coo_matrix.updateCoeff(3, 3, 3775.0);

    CscMatrix<double, int> csc_matrix(4, 8);
    csc_matrix.updateCoeff(0, 3, 1.5);
    csc_matrix.updateCoeff(3, 3, 3775.0);

    CsrMatrix<double, int> csr_matrix(4, 8);
    csr_matrix.updateCoeff(0, 3, 1.5);
    csr_matrix.updateCoeff(3, 3, 3775.0);

    std::vector<SparseMatrixProxy<double, int>> matrices{};
    matrices.emplace_back(makeSparseMatrixProxy(std::move(dok_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(lil_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(coo_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(csc_matrix)));
    matrices.emplace_back(makeSparseMatrixProxy(std::move(csr_matrix)));

    for (const auto& sparse_matrix : matrices) {
        auto [data, out] = zpp::bits::data_out();
        out(sparse_matrix).or_throw();

        SparseMatrixProxy<double, int> other_sparse_matrix{sparse_matrix};
        auto in = zpp::bits::in(data);
        in(other_sparse_matrix).or_throw();

        CHECK(proxy_typeid(*other_sparse_matrix) == proxy_typeid(*sparse_matrix));

        CHECK_EQ(other_sparse_matrix->nrows(), sparse_matrix->nrows());
        CHECK_EQ(other_sparse_matrix->ncols(), sparse_matrix->ncols());
        CHECK_EQ(other_sparse_matrix->nnzs(), sparse_matrix->nnzs());
        CHECK_EQ(other_sparse_matrix->coeff(0, 3), sparse_matrix->coeff(0, 3));
        CHECK_EQ(other_sparse_matrix->coeff(3, 3), sparse_matrix->coeff(3, 3));
        CHECK_EQ(other_sparse_matrix->coeff(0, 0), sparse_matrix->coeff(0, 0));
    }
}

// An index out of range, a negative one or one of SIZE_MAX included, reads as zero and leaves the
// matrix unchanged, called directly or through the proxy.
// clang-format off
TEST_CASE_TEMPLATE("out-of-range indices are ignored", T,
    DokMatrix<double, int>, LilMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
    CsrMatrix<double, int>) {
    // clang-format on
    T matrix(4, 8);
    matrix.updateCoeff(1, 2, 5.0);
    constexpr std::size_t kHuge{std::numeric_limits<std::size_t>::max()};
    for (const auto& [row, col] :
         std::array<std::pair<long, long>, 4>{{{-1, 2}, {1, -1}, {4, 2}, {1, 8}}}) {
        matrix.updateCoeff(row, col, 9.0);
        matrix.eraseCoeff(row, col);
        CHECK_EQ(matrix.coeff(row, col), 0.0);
        CHECK_EQ(matrix[row, col], 0.0);
    }
    matrix.updateCoeff(kHuge, 2, 9.0);
    matrix.updateCoeff(1, kHuge, 9.0);
    CHECK_EQ(matrix.coeff(kHuge, 2), 0.0);
    CHECK_EQ(matrix.nnzs(), 1);
    CHECK_EQ(matrix.coeff(1, 2), 5.0);

    SparseMatrixProxy<double, int> proxy{makeSparseMatrixProxy(std::move(matrix))};
    proxy->updateCoeff(-1, 2, 9.0);
    proxy->updateCoeff(1, -1, 9.0);
    CHECK_EQ(proxy->coeff(-1, 2), 0.0);
    CHECK_EQ(proxy->operator[](1, -1), 0.0);
    CHECK_EQ(proxy->nnzs(), 1);
    CHECK_EQ(proxy->coeff(1, 2), 5.0);
}

// clang-format off
TEST_CASE_TEMPLATE("a default or allocator-constructed matrix is 0 x 0", T,
    DokMatrix<double, int>, LilMatrix<double, int>, CooMatrix<double, int>, CscMatrix<double, int>,
    CsrMatrix<double, int>, BandMatrix<double, int>, CyclicBandMatrix<double, int>) {
    // clang-format on
    for (T matrix : {T{}, T(typename T::allocator_type{})}) {
        CHECK_EQ(matrix.nrows(), 0);
        CHECK_EQ(matrix.ncols(), 0);
        CHECK_EQ(matrix.coeff(0, 0), 0.0);
        matrix.updateCoeff(0, 0, 1.0);
        CHECK_EQ(matrix.nnzs(), 0);
        matrix.compress();
        CHECK_EQ(matrix.nnzs(), 0);
        const DokMatrix<double, int> dok_matrix(matrix);
        CHECK_EQ(dok_matrix.nrows(), 0);
        CHECK_EQ(dok_matrix.ncols(), 0);
    }
}

TEST_CASE_TEMPLATE(
    "band matrices go through the proxy and its archives", T, BandMatrix<double, int>,
    CyclicBandMatrix<double, int>
) {
    T matrix(6, 6, 3);
    matrix.updateCoeff(0, 1, 1.5);
    matrix.updateCoeff(5, 5, 3775.0);
    const SparseMatrixProxy<double, int> original{makeSparseMatrixProxy(matrix)};
    CHECK_EQ(original->nrows(), 6);
    CHECK_EQ(original->ncols(), 6);
    CHECK_EQ(original->nnzs(), 2);
    CHECK_EQ(original->coeff(0, 1), 1.5);
    CHECK_EQ(original->operator[](5, 5), 3775.0);
    CHECK_EQ(original->coeff(-1, 0), 0.0);

    SparseMatrixProxy<double, int> copy{original};
    copy->reserve(10);
    copy->compress();
    copy->reshape(7, 7);
    copy->updateCoeff(6, 6, 9.0);
    CHECK_EQ(copy->nnzs(), 3);
    CHECK_EQ(original->nrows(), 6);
    copy->clear();
    CHECK_EQ(copy->nnzs(), 0);
    CHECK_EQ(original->nnzs(), 2);

    const auto check_archive{[&original](auto& self) {
        auto [data, out] = zpp::bits::data_out();
        out(self).or_throw();
        // An archive replaces the matrix, whatever its type.
        SparseMatrixProxy<double, int> read{makeSparseMatrixProxy(DokMatrix<double, int>(1, 1))};
        auto in = zpp::bits::in(data);
        in(read).or_throw();
        CHECK(proxy_typeid(*read) == proxy_typeid(*original));
        CHECK_EQ(read->nrows(), 6);
        CHECK_EQ(read->ncols(), 6);
        CHECK_EQ(read->nnzs(), 2);
        CHECK_EQ(read->coeff(0, 1), 1.5);
        CHECK_EQ(read->coeff(5, 5), 3775.0);
    }};
    check_archive(original);
    SparseMatrixProxy<double, int> writable{original};
    check_archive(writable);
}

// The archive knows the fully dynamic band matrices on the default allocator only.
// clang-format off
TEST_CASE_TEMPLATE("other band matrices go through the proxy, but not its archives", T,
    BandMatrix<double, int, std::dynamic_extent, std::dynamic_extent, 3>,
    BandMatrix<double, int, 6, 6, 3>, pmr::BandMatrix<double, int>,
    CyclicBandMatrix<double, int, std::dynamic_extent, std::dynamic_extent, 3>,
    CyclicBandMatrix<double, int, 6, 6, 3>, pmr::CyclicBandMatrix<double, int>) {
    // clang-format on
    T matrix(6, 6, 3);
    matrix.updateCoeff(0, 1, 1.5);
    SparseMatrixProxy<double, int> proxy{makeSparseMatrixProxy(matrix)};
    proxy->updateCoeff(5, 5, 3775.0);
    CHECK_EQ(proxy->nnzs(), 2);
    CHECK_EQ(proxy->coeff(0, 1), 1.5);
    CHECK_EQ(proxy->coeff(5, 5), 3775.0);

    auto [data, out] = zpp::bits::data_out();
    CHECK(out(proxy) == std::errc::invalid_argument);
    CHECK(out(std::as_const(proxy)) == std::errc::invalid_argument);
    CHECK(zpp::bits::success(out(matrix)));
}

} // namespace basjoo::math

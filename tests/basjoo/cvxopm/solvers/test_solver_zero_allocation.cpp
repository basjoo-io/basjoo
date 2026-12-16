/**
 * @file test_solver_zero_allocation.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Checks that the solvers allocate nothing for fixed-size parameters.
 * @version 0.1
 * @date 2026-12-14
 *
 * @copyright Copyright (c) 2026 basjoo development team.
 *            All rights reserved.
 *
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <memory_resource>
#include <new>
#include <utility>

#include "basjoo/cvxopm/problems/dense_problem.hpp"
#include "basjoo/cvxopm/solvers/amoeba_solver.hpp"
#include "basjoo/cvxopm/solvers/bfgs_solver.hpp"
#include "basjoo/cvxopm/solvers/lbfgs_solver.hpp"
#include "basjoo/cvxopm/solvers/lnsrch_solver.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

// NOLINTBEGIN(cppcoreguidelines-avoid-non-const-global-variables,cppcoreguidelines-no-malloc,hicpp-no-malloc,cppcoreguidelines-owning-memory,readability-inconsistent-declaration-parameter-name)
// Counts every global operator new of this binary, so that each ZeroAllocationTest can check
// that solve() allocates nothing for fixed-size parameters.
// All six stay out of line: GCC on macOS may inline one of a pair but not the other, and then
// takes free() of a pointer from operator new, or the converse, for a mismatch
// (-Wmismatched-new-delete).
namespace {
std::size_t g_num_news{0};
// MSVC's checked iterators (_ITERATOR_DEBUG_LEVEL > 0) allocate a proxy for every container from
// its allocator, which a null memory resource cannot serve.
#if defined(_ITERATOR_DEBUG_LEVEL) && _ITERATOR_DEBUG_LEVEL > 0
constexpr bool kContainerProxies{true};
#else
constexpr bool kContainerProxies{false};
#endif
} // namespace

[[gnu::noinline]] auto operator new(std::size_t size) -> void* {
    ++g_num_news;
    if (void* ptr{std::malloc(size)}; ptr != nullptr) {
        return ptr;
    }
    throw std::bad_alloc();
}
[[gnu::noinline]] auto operator new(std::size_t size, std::align_val_t align) -> void* {
    ++g_num_news;
    // libstdc++'s new_delete_resource passes alignof(float), 4, on to here, and macOS's
    // aligned_alloc fails below the alignment of a pointer.
    const std::size_t alignment{std::max(static_cast<std::size_t>(align), sizeof(void*))};
#ifdef _MSC_VER
    void* ptr{_aligned_malloc(size, alignment)};
#else
    void* ptr{std::aligned_alloc(alignment, (size + alignment - 1) / alignment * alignment)};
#endif
    if (ptr != nullptr) {
        return ptr;
    }
    throw std::bad_alloc();
}
[[gnu::noinline]] auto operator delete(void* ptr) noexcept -> void { std::free(ptr); }
[[gnu::noinline]] auto operator delete(void* ptr, [[maybe_unused]] std::size_t size) noexcept
    -> void {
    std::free(ptr);
}
[[gnu::noinline]] auto operator delete(void* ptr, [[maybe_unused]] std::align_val_t align) noexcept
    -> void {
#ifdef _MSC_VER
    _aligned_free(ptr);
#else
    std::free(ptr);
#endif
}
[[gnu::noinline]] auto operator delete(
    void* ptr, [[maybe_unused]] std::size_t size, [[maybe_unused]] std::align_val_t align
) noexcept -> void {
    ::operator delete(ptr, align);
}
// NOLINTEND(cppcoreguidelines-avoid-non-const-global-variables,cppcoreguidelines-no-malloc,hicpp-no-malloc,cppcoreguidelines-owning-memory,readability-inconsistent-declaration-parameter-name)

namespace basjoo::cvxopm {

// With a fixed-size parameter and a null memory resource, solve() must not allocate. The proxy of a
// QuadraticMdFunction does not fit inline and allocates once, in make_proxy, before the window.
// Under MSVC's checked iterators the solver gets an arena instead, for its containers' proxies.
TEST_CASE_TEMPLATE(
    "AmoebaZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{P::static_extent(0)};
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        quadratic_mdfunction.updateLinearCoeff(i, -static_cast<T>(i + 1));
    }
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    std::array<std::byte, 4096> buffer{};
    std::pmr::monotonic_buffer_resource arena{
        buffer.data(), buffer.size(), std::pmr::null_memory_resource()
    };
    const AmoebaSolver<P> solver{Settings<T>{
        .eps_abs{1E-6},
        .memory_resource = kContainerProxies ? static_cast<std::pmr::memory_resource*>(&arena)
                                             : std::pmr::null_memory_resource()
    }};
    const P prim_vars_0(n, static_cast<T>(1.0), typename P::allocator_type{});

    const std::size_t num_news{g_num_news};
    const auto [result, info] = solver.solve(dense_problem, prim_vars_0);
    [[maybe_unused]] const auto [result_0, info_0] = solver.solve(dense_problem);
    CHECK_EQ(g_num_news, num_news);

    for (std::size_t i{0}; i < n; ++i) {
        const T expected{static_cast<T>(0.5) * static_cast<T>(i + 1)};
        CHECK_EQ(result.prim_vars[i], doctest::Approx(expected).epsilon(2E-2));
    }
}

TEST_CASE_TEMPLATE(
    "BfgsZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{P::static_extent(0)};
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        quadratic_mdfunction.updateLinearCoeff(i, -static_cast<T>(i + 1));
    }
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    std::array<std::byte, 4096> buffer{};
    std::pmr::monotonic_buffer_resource arena{
        buffer.data(), buffer.size(), std::pmr::null_memory_resource()
    };
    const BfgsSolver<P> solver{Settings<T>{
        .eps_abs{1E-6},
        .memory_resource = kContainerProxies ? static_cast<std::pmr::memory_resource*>(&arena)
                                             : std::pmr::null_memory_resource()
    }};
    const P prim_vars_0(n, static_cast<T>(1.0), typename P::allocator_type{});

    const std::size_t num_news{g_num_news};
    const auto [result, info] = solver.solve(dense_problem, prim_vars_0);
    [[maybe_unused]] const auto [result_0, info_0] = solver.solve(dense_problem);
    CHECK_EQ(g_num_news, num_news);

    for (std::size_t i{0}; i < n; ++i) {
        const T expected{static_cast<T>(0.5) * static_cast<T>(i + 1)};
        CHECK_EQ(result.prim_vars[i], doctest::Approx(expected).epsilon(1E-3));
    }
}

TEST_CASE_TEMPLATE(
    "LbfgsZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{P::static_extent(0)};
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        quadratic_mdfunction.updateLinearCoeff(i, -static_cast<T>(i + 1));
    }
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    std::array<std::byte, 4096> buffer{};
    std::pmr::monotonic_buffer_resource arena{
        buffer.data(), buffer.size(), std::pmr::null_memory_resource()
    };
    const LbfgsSolver<P, int, 10> solver{Settings<T>{
        .eps_abs{1E-6},
        .memory_resource = kContainerProxies ? static_cast<std::pmr::memory_resource*>(&arena)
                                             : std::pmr::null_memory_resource()
    }};
    const P prim_vars_0(n, static_cast<T>(1.0), typename P::allocator_type{});

    const std::size_t num_news{g_num_news};
    const auto [result, info] = solver.solve(dense_problem, prim_vars_0);
    [[maybe_unused]] const auto [result_0, info_0] = solver.solve(dense_problem);
    CHECK_EQ(g_num_news, num_news);

    for (std::size_t i{0}; i < n; ++i) {
        const T expected{static_cast<T>(0.5) * static_cast<T>(i + 1)};
        CHECK_EQ(result.prim_vars[i], doctest::Approx(expected).epsilon(1E-3));
    }
}

TEST_CASE_TEMPLATE(
    "LnsrchZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{P::static_extent(0)};
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        quadratic_mdfunction.updateLinearCoeff(i, -static_cast<T>(i + 1));
    }
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    std::array<std::byte, 4096> buffer{};
    std::pmr::monotonic_buffer_resource arena{
        buffer.data(), buffer.size(), std::pmr::null_memory_resource()
    };
    const LnsrchSolver<P> solver{Settings<T>{
        .eps_abs{1E-6},
        .memory_resource = kContainerProxies ? static_cast<std::pmr::memory_resource*>(&arena)
                                             : std::pmr::null_memory_resource()
    }};
    const P prim_vars_0(n, static_cast<T>(1.0), typename P::allocator_type{});

    const std::size_t num_news{g_num_news};
    const auto [result, info] = solver.solve(dense_problem, prim_vars_0);
    [[maybe_unused]] const auto [result_0, info_0] = solver.solve(dense_problem);
    CHECK_EQ(g_num_news, num_news);

    for (std::size_t i{0}; i < n; ++i) {
        const T expected{static_cast<T>(0.5) * static_cast<T>(i + 1)};
        CHECK_EQ(result.prim_vars[i], doctest::Approx(expected).epsilon(1E-3));
    }
}

} // namespace basjoo::cvxopm

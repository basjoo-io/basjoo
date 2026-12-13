/**
 * @file test_amoeba_solver.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-11-16
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/solvers/amoeba_solver.hpp"

#include <array>
#include <cstddef>
#include <cstdlib>
#include <memory_resource>
#include <new>
#include <utility>
#include <vector>

#include "basjoo/cvxopm/problems/dense_problem.hpp"
#include "basjoo/cvxopm/solvers/detail/amoeba.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"
#include "basjoo/math/mdfunctions/rosenbrock_function.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

// NOLINTBEGIN(cppcoreguidelines-avoid-non-const-global-variables,cppcoreguidelines-no-malloc,hicpp-no-malloc,cppcoreguidelines-owning-memory,readability-inconsistent-declaration-parameter-name)
// Counts every global operator new of this binary, so that ZeroAllocationTest can check that
// solve() allocates nothing for fixed-size parameters.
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
    const auto alignment{static_cast<std::size_t>(align)};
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

template <typename P>
constexpr auto ndims() -> std::size_t {
    constexpr std::size_t e{P::extents_type::static_extent(0)};
    return e == std::dynamic_extent ? 4 : e;
}

TEST_CASE_TEMPLATE(
    "QuadraticTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::pmr::Vector<long double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec2<long double>
) {
    using T = typename P::value_type;
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(2);

    quadratic_mdfunction.updateBias(1.0);
    quadratic_mdfunction.updateLinearCoeff(0, -2.0);
    quadratic_mdfunction.updateLinearCoeff(1, -4.0);
    quadratic_mdfunction.updateQuadraticCoeff(0, 0, 1.0);
    quadratic_mdfunction.updateQuadraticCoeff(0, 1, 1.0);
    quadratic_mdfunction.updateQuadraticCoeff(1, 1, 1.0);

    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );

    const AmoebaSolver<P> amoeba_solver{Settings<T>{.eps_abs{1E-6}}};

    P x0({0.5, 0.5});

    const auto [result, info] = amoeba_solver.solve(dense_problem, std::move(x0));

    CHECK_LE(info.iter, 23);
    CHECK_EQ(result.prim_vars[0], doctest::Approx(0.0).epsilon(9E-4));
    CHECK_EQ(result.prim_vars[1], doctest::Approx(2.0).epsilon(4E-4));
}

TEST_CASE_TEMPLATE(
    "RosenBrockTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::pmr::Vector<long double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec2<long double>
) {
    using T = typename P::value_type;
    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(::basjoo::math::RosenbrockFunction<P>(1.0, 100.0))
    );

    const AmoebaSolver<P> amoeba_solver{Settings<T>{.eps_abs{1E-6}}};

    P x0({0.5, 0.5});

    const auto [result, info] = amoeba_solver.solve(dense_problem, std::move(x0));

    CHECK_LE(info.iter, 140);
    CHECK_EQ(result.prim_vars[0], doctest::Approx(1.0).epsilon(4E-2));
    CHECK_EQ(result.prim_vars[1], doctest::Approx(1.0).epsilon(7E-2));
}

// f(x) = (x - c)^T A (x - c) + 1 with A = I + 0.25 (sub- and super-diagonal), c_i = (i + 1) / 2:
// a positive definite quadratic of minimizer c, solved from the default start (zeros).
TEST_CASE_TEMPLATE(
    "QuadraticNdTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 5>, ::basjoo::math::Vector<double, std::size_t, 5>
) {
    using T = typename P::value_type;
    const std::size_t n{ndims<P>()};
    std::vector<T> c(n);
    for (std::size_t i{0}; i < n; ++i) {
        c[i] = static_cast<T>(0.5) * static_cast<T>(i + 1);
    }
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    T bias{1.0};
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
        T linear{static_cast<T>(-2.0) * c[i]};
        bias += c[i] * c[i];
        if (i + 1 < n) {
            quadratic_mdfunction.updateQuadraticCoeff(i, i + 1, 0.5);
            linear -= static_cast<T>(0.5) * c[i + 1];
            bias += static_cast<T>(0.5) * c[i] * c[i + 1];
        }
        if (i > 0) {
            linear -= static_cast<T>(0.5) * c[i - 1];
        }
        quadratic_mdfunction.updateLinearCoeff(i, linear);
    }
    quadratic_mdfunction.updateBias(bias);

    const DenseProblem<P> dense_problem(
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    );
    const AmoebaSolver<P> solver{Settings<T>{.eps_abs{1E-6}}};
    const auto [result, info] = solver.solve(dense_problem);

    MESSAGE("iter = " << info.iter);
    for (std::size_t i{0}; i < n; ++i) {
        CHECK_EQ(result.prim_vars[i], doctest::Approx(c[i]).epsilon(2E-2));
    }
}

// With a fixed-size parameter and a null memory resource, solve() must not allocate. The proxy of a
// QuadraticMdFunction does not fit inline and allocates once, in make_proxy, before the window.
// Under MSVC's checked iterators the solver gets an arena instead, for its containers' proxies.
TEST_CASE_TEMPLATE(
    "ZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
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

// With a dynamic-size parameter the vertices live on the memory resource the Amoeba is given, not
// on the default one.
TEST_CASE_TEMPLATE(
    "MemoryResourceTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{4};
    ::basjoo::math::QuadraticMdFunction<P> quadratic_mdfunction(n);
    for (std::size_t i{0}; i < n; ++i) {
        quadratic_mdfunction.updateQuadraticCoeff(i, i, 1.0);
    }
    const auto objective_function{
        ::basjoo::math::makeMdFunctionProxy(std::move(quadratic_mdfunction))
    };
    std::pmr::monotonic_buffer_resource resource;
    const P x0(n, static_cast<T>(1.0), &resource);

    const detail::Amoeba<P> amoeba(objective_function, x0, static_cast<T>(1.0), &resource);
    CHECK_EQ(amoeba.get_allocator().resource(), &resource);
    CHECK_EQ(amoeba.vertex_nodes().size(), n + 1);
}

} // namespace basjoo::cvxopm

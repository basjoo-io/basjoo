/**
 * @file test_piecewise_zero_allocation.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Checks that the piecewise functions and curves of a fixed N never call operator new.
 * @version 0.1
 * @date 2026-12-14
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include <array>
#include <concepts>
#include <cstddef>
#include <cstdlib>
#include <new>

#include "basjoo/math/curves/piecewise_cubic_curve.hpp"
#include "basjoo/math/curves/piecewise_linear_curve.hpp"
#include "basjoo/math/curves/piecewise_quintic_curve.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/functions/piecewise_cubic_function.hpp"
#include "basjoo/math/functions/piecewise_linear_function.hpp"
#include "basjoo/math/functions/piecewise_quintic_function.hpp"
#include "basjoo/math/utils.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

// NOLINTBEGIN(cppcoreguidelines-avoid-non-const-global-variables,cppcoreguidelines-no-malloc,hicpp-no-malloc,cppcoreguidelines-owning-memory,readability-inconsistent-declaration-parameter-name)
// Counts every global operator new of this binary, so that the tests below can check that the
// piecewise functions and curves of a fixed N allocate nothing.
// All six stay out of line: GCC on macOS may inline one of a pair but not the other, and then
// takes free() of a pointer from operator new, or the converse, for a mismatch
// (-Wmismatched-new-delete).
namespace {
std::size_t g_num_news{0};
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

namespace basjoo::math {

namespace {

constexpr std::size_t kNumKnots{6};
constexpr std::array<double, kNumKnots> kTs{0.0, 1.2, 2.0, 3.1, 4.0, 5.5};
// The last value repeats the first, so that the same values serve the periodic functions.
constexpr std::array<double, kNumKnots> kYs{0.3, 1.7, -0.4, 0.9, 2.2, 0.3};

// v as a scalar, or as a planar point off the diagonal.
template <typename V>
auto makeValue(double v) -> V {
    if constexpr (std::floating_point<V>) {
        return v;
    } else {
        return V{v, 0.5 * v - 1.0};
    }
}

} // namespace

TEST_CASE_TEMPLATE(
    "FunctionZeroAllocationTest", Function, PiecewiseLinearFunction<double, kNumKnots>,
    PiecewiseCubicFunction<double, kNumKnots>, PiecewiseQuinticFunction<double, kNumKnots>,
    PiecewiseLinearFunction<Vec2d, kNumKnots>, PiecewiseCubicFunction<Vec2d, kNumKnots>,
    PiecewiseQuinticFunction<Vec2d, kNumKnots>
) {
    using value_type = typename Function::value_type;
    std::array<value_type, kNumKnots> ys;
    for (std::size_t i{0}; i < kNumKnots; ++i) {
        ys[i] = makeValue<value_type>(kYs[i]);
    }

    const std::size_t num_news{g_num_news};
    const Function func{kTs, ys};
    const Function periodic_func{periodic_tag{}, kTs, ys};
    const Function copied_func{func};
    Function assigned_func;
    assigned_func = periodic_func;
    const value_type value{func.eval(0.7)};
    const value_type copied_value{copied_func.eval(0.7)};
    const value_type periodic_value{periodic_func.eval(7.9)};
    const value_type assigned_value{assigned_func.eval(7.9)};
    [[maybe_unused]] const value_type slope{func.derivative(2.3)};
    [[maybe_unused]] const value_type area{func.integral(-0.5, 6.1)};
    [[maybe_unused]] const value_type periodic_area{periodic_func.integral(-3.0, 9.0)};
    CHECK_EQ(g_num_news, num_news);

    CHECK(copied_value == value);
    CHECK(assigned_value == periodic_value);
}

TEST_CASE_TEMPLATE(
    "CurveZeroAllocationTest", Curve, PiecewiseLinearCurve<Vec2d, kNumKnots>,
    PiecewiseCubicCurve<Vec2d, kNumKnots>, PiecewiseQuinticCurve<Vec2d, kNumKnots>
) {
    // A closed loop: the last anchor point repeats the first.
    const std::array<Vec2d, kNumKnots> anchor_points{Vec2d{0.0, 0.0},   Vec2d{1.0, 0.5},
                                                     Vec2d{2.0, -0.5},  Vec2d{1.5, -2.0},
                                                     Vec2d{-0.5, -1.0}, Vec2d{0.0, 0.0}};

    const std::size_t num_news{g_num_news};
    const Curve curve{anchor_points};
    const Curve periodic_curve{periodic_tag{}, anchor_points};
    const Curve copied_curve{curve};
    Curve assigned_curve;
    assigned_curve = periodic_curve;
    const double s{0.4 * curve.maxS()};
    const Vec2d point{curve.eval(s)};
    const Vec2d copied_point{copied_curve.eval(s)};
    const Vec2d periodic_point{periodic_curve.eval(s + 3.0 * periodic_curve.maxS())};
    const Vec2d assigned_point{assigned_curve.eval(s + 3.0 * periodic_curve.maxS())};
    [[maybe_unused]] const Vec2d tangent{curve.tangent(s)};
    [[maybe_unused]] const double curvature{periodic_curve.curvature(s)};
    CHECK_EQ(g_num_news, num_news);

    CHECK(copied_point == point);
    CHECK(assigned_point == periodic_point);
}

} // namespace basjoo::math

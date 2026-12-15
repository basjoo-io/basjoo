/**
 * @file test_utils.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-12-15
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/math/utils.hpp"

#include <array>
#include <iterator>
#include <memory_resource>
#include <utility>
#include <vector>

#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vector.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace basjoo::math {

namespace {

// Writing through a forward iterator never throws; an inserter may grow its container, and the
// overload that returns a vector allocates it.
static_assert(noexcept(linspace(0.0, 1.0, 5, std::declval<double*>())));
static_assert(noexcept(linspace(0.0, 1.0, 5, std::declval<std::vector<double>::iterator>())));
static_assert(
    !noexcept(linspace(0.0, 1.0, 5, std::declval<std::back_insert_iterator<std::vector<double>>>()))
);
static_assert(!noexcept(linspace(0.0, 1.0, 5)));

// Arithmetic on a dynamic vector allocates: the helpers take values of a fixed size only.
template <typename T>
concept Lerpable = requires(const T& value) { lerp(value, value, 0.5); };
template <typename T>
concept Linspaceable = requires(const T& value) { linspace(value, value, 2); };
template <typename T>
concept DuplicateCheckable = requires(const std::vector<T>& values) { hasDuplicates(values); };
template <typename T>
concept NearestSearchable =
    requires(const std::vector<T>& values, const T& value) { nearestUpperElement(values, value); };

static_assert(Lerpable<double> && Lerpable<Vec2d> && !Lerpable<Vector<double>>);
static_assert(Linspaceable<double> && Linspaceable<Vec2d> && !Linspaceable<Vector<double>>);
static_assert(DuplicateCheckable<double> && !DuplicateCheckable<Vector<double>>);
static_assert(NearestSearchable<Vec2d> && !NearestSearchable<Vector<double>>);

} // namespace

TEST_CASE("linspace spaces num values evenly, with or without end") {
    CHECK_EQ(linspace(0.0, 1.0, 5), std::vector<double>{0.0, 0.25, 0.5, 0.75, 1.0});
    CHECK_EQ(linspace(0.0, 2.0, 4, false), std::vector<double>{0.0, 0.5, 1.0, 1.5});
    CHECK_EQ(linspace(1.0, -1.0, 3), std::vector<double>{1.0, 0.0, -1.0});
    CHECK_EQ(
        linspace(Vec2d{0.0, 0.0}, Vec2d{2.0, 4.0}, 3),
        std::vector<Vec2d>{Vec2d{0.0, 0.0}, Vec2d{1.0, 2.0}, Vec2d{2.0, 4.0}}
    );
}

TEST_CASE("linspace gives no value for num 0, and start alone for num 1") {
    CHECK(linspace(0.0, 1.0, 0).empty());
    CHECK_EQ(linspace(3.0, 5.0, 1), std::vector<double>{3.0});
    CHECK_EQ(linspace(3.0, 5.0, 1, false), std::vector<double>{3.0});
}

TEST_CASE("linspace writes through an output iterator and returns its end") {
    std::array<double, 5> values{};
    CHECK_EQ(linspace(0.0, 1.0, 5, values.begin()), values.end());
    CHECK_EQ(values, std::array<double, 5>{0.0, 0.25, 0.5, 0.75, 1.0});
    CHECK_EQ(linspace(0.0, 1.0, 0, values.begin()), values.begin());

    std::vector<double> inserted{-1.0};
    linspace(0.0, 1.0, 3, std::back_inserter(inserted));
    CHECK_EQ(inserted, std::vector<double>{-1.0, 0.0, 0.5, 1.0});
}

TEST_CASE("linspace builds its vector on the allocator") {
    std::pmr::monotonic_buffer_resource resource;
    const auto values{
        linspace(0.0, 1.0, 3, true, std::pmr::polymorphic_allocator<double>{&resource})
    };
    CHECK_EQ(values.get_allocator().resource(), &resource);
    CHECK_EQ(values, std::pmr::vector<double>{0.0, 0.5, 1.0});
}

} // namespace basjoo::math

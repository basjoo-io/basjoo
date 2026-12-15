/**
 * @file test_polygon.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-09-02
 *
 * @copyright Copyright (c) 2026 basjoo development team.
 *            All rights reserved.
 *
 */

#include "basjoo/math/polygon.hpp"

#include <cstddef>
#include <memory_resource>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "zpp_bits.h"

#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/utils.hpp"

#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

namespace {

// Makes resource the default memory resource for the guard's lifetime.
class DefaultResourceGuard final {
  public:
    explicit DefaultResourceGuard(std::pmr::memory_resource* resource) noexcept
        : m_previous{std::pmr::set_default_resource(resource)} {}
    DefaultResourceGuard(const DefaultResourceGuard&) = delete;
    auto operator=(const DefaultResourceGuard&) -> DefaultResourceGuard& = delete;
    DefaultResourceGuard(DefaultResourceGuard&&) = delete;
    auto operator=(DefaultResourceGuard&&) -> DefaultResourceGuard& = delete;
    ~DefaultResourceGuard() noexcept { std::pmr::set_default_resource(m_previous); }

  private:
    std::pmr::memory_resource* m_previous;
};

// The number of vertices P fixes, or std::dynamic_extent.
template <typename P>
constexpr std::size_t kExtentOf{decltype(std::declval<const P&>().vertices())::extent};

} // namespace

namespace basjoo::math {

TEST_CASE_TEMPLATE("CcwSquareTest", P, Polygon2d<>, Polygon2d<5>) {
    constexpr std::size_t kNumVertices{5};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    const std::vector<Vec2d> vertices{
        Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}, Vec2d{0.0, 0.0}
    };
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P square{vertices};

    CHECK_EQ(square.signedArea(), doctest::Approx(4.0).epsilon(1E-9));
    CHECK(isConvex(square));
    CHECK_FALSE(isConcave(square));

    CHECK(square.eval(0.0).identicalTo(Vec2d{0.0, 0.0}, 1E-9));

    CHECK(square.contains(Vec2d{1.0, 1.0}));
    CHECK(square.contains(Vec2d{0.1, 0.1}));
    CHECK_FALSE(square.contains(Vec2d{3.0, 3.0}));
    CHECK_FALSE(square.contains(Vec2d{-1.0, 1.0}));

    // boundary points (inclusive)
    CHECK(square.contains(Vec2d{1.0, 0.0}));
    CHECK(square.contains(Vec2d{2.0, 1.0}));
    CHECK(square.contains(Vec2d{0.0, 0.0}));
}

TEST_CASE_TEMPLATE("CwTriangleTest", P, Polygon2d<>, Polygon2d<4>) {
    constexpr std::size_t kNumVertices{4};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    // (0,0) -> (0,2) -> (2,0) -> close, traced clockwise (negative signed area).
    const std::vector<Vec2d> vertices{
        Vec2d{0.0, 0.0}, Vec2d{0.0, 2.0}, Vec2d{2.0, 0.0}, Vec2d{0.0, 0.0}
    };
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P triangle{vertices};

    CHECK_EQ(triangle.signedArea(), doctest::Approx(-2.0).epsilon(1E-9));
    CHECK(isConvex(triangle));
    CHECK_FALSE(isConcave(triangle));

    CHECK(triangle.contains(Vec2d{0.5, 0.5}));
    CHECK_FALSE(triangle.contains(Vec2d{1.5, 1.5}));
    CHECK_FALSE(triangle.contains(Vec2d{-0.5, 0.5}));

    // boundary: hypotenuse x + y = 2
    CHECK(triangle.contains(Vec2d{1.0, 1.0}));
}

TEST_CASE_TEMPLATE("ConcaveLShapeTest", P, Polygon2d<>, Polygon2d<7>) {
    constexpr std::size_t kNumVertices{7};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    // A 4x4 square with the top-right 2x2 quadrant notched out, traced CCW.
    const std::vector<Vec2d> vertices{Vec2d{0.0, 0.0}, Vec2d{4.0, 0.0}, Vec2d{4.0, 2.0},
                                      Vec2d{2.0, 2.0}, Vec2d{2.0, 4.0}, Vec2d{0.0, 4.0},
                                      Vec2d{0.0, 0.0}};
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P l_shape{vertices};

    CHECK_EQ(l_shape.signedArea(), doctest::Approx(12.0).epsilon(1E-9));
    CHECK_FALSE(isConvex(l_shape));
    CHECK(isConcave(l_shape));

    // inside the two "arms" of the L
    CHECK(l_shape.contains(Vec2d{3.0, 1.0}));
    CHECK(l_shape.contains(Vec2d{1.0, 3.0}));
    CHECK(l_shape.contains(Vec2d{1.0, 1.0}));

    // inside the notch: outside the polygon even though it is within the bounding box
    CHECK_FALSE(l_shape.contains(Vec2d{3.0, 3.0}));

    CHECK_FALSE(l_shape.contains(Vec2d{5.0, 5.0}));

    // the reflex vertex itself is a boundary point
    CHECK(l_shape.contains(Vec2d{2.0, 2.0}));
}

TEST_CASE_TEMPLATE("CollinearVertexStillConvexTest", P, Polygon2d<>, Polygon2d<6>) {
    constexpr std::size_t kNumVertices{6};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    // Same square as CcwSquareTest but with an extra vertex collinear on the bottom edge.
    const std::vector<Vec2d> vertices{Vec2d{0.0, 0.0}, Vec2d{1.0, 0.0}, Vec2d{2.0, 0.0},
                                      Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}, Vec2d{0.0, 0.0}};
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P square{vertices};

    CHECK(isConvex(square));
    CHECK_FALSE(isConcave(square));
}

TEST_CASE_TEMPLATE("RayThroughVertexTest", P, Polygon2d<>, Polygon2d<5>) {
    constexpr std::size_t kNumVertices{5};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    // A diamond, traced CCW: the points below share a row or a column with its vertices.
    const std::vector<Vec2d> vertices{
        Vec2d{0.0, -1.0}, Vec2d{1.0, 0.0}, Vec2d{0.0, 1.0}, Vec2d{-1.0, 0.0}, Vec2d{0.0, -1.0}
    };
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P diamond{vertices};

    // the boundary crosses the row or the column at a vertex
    CHECK(diamond.contains(Vec2d{0.0, 0.0}));
    CHECK(diamond.contains(Vec2d{0.5, 0.0}));
    CHECK(diamond.contains(Vec2d{0.0, 0.5}));
    CHECK(diamond.contains(Vec2d{0.0, -0.5}));
    CHECK_FALSE(diamond.contains(Vec2d{-2.0, 0.0}));
    CHECK_FALSE(diamond.contains(Vec2d{2.0, 0.0}));
    CHECK_FALSE(diamond.contains(Vec2d{0.0, 2.0}));
    CHECK_FALSE(diamond.contains(Vec2d{0.0, -2.0}));

    // the boundary only touches the row at the top and bottom vertices
    CHECK_FALSE(diamond.contains(Vec2d{-2.0, 1.0}));
    CHECK_FALSE(diamond.contains(Vec2d{-2.0, -1.0}));
    CHECK_FALSE(diamond.contains(Vec2d{2.0, 1.0}));
    CHECK_FALSE(diamond.contains(Vec2d{2.0, -1.0}));
}

TEST_CASE_TEMPLATE("EdgeLineTest", P, Polygon2d<>, Polygon2d<5>) {
    constexpr std::size_t kNumVertices{5};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    const std::vector<Vec2d> vertices{
        Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}, Vec2d{0.0, 0.0}
    };
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P square{vertices};

    // on the lines through the edges, past their ends
    CHECK_FALSE(square.contains(Vec2d{3.0, 0.0}));
    CHECK_FALSE(square.contains(Vec2d{-1.0, 0.0}));
    CHECK_FALSE(square.contains(Vec2d{3.0, 2.0}));
    CHECK_FALSE(square.contains(Vec2d{2.0, -1.0}));
    CHECK_FALSE(square.contains(Vec2d{0.0, 3.0}));
    CHECK_FALSE(square.contains(Vec2d{0.0, -1.0}));

    // within kEpsilon of an edge or a vertex, and farther
    CHECK(square.contains(Vec2d{1.0, -0.5 * kEpsilon}));
    CHECK(square.contains(Vec2d{2.0 + 0.5 * kEpsilon, 2.0}));
    CHECK_FALSE(square.contains(Vec2d{1.0, -1E-6}));
    CHECK_FALSE(square.contains(Vec2d{2.0 + 1E-6, 2.0 + 1E-6}));
}

TEST_CASE_TEMPLATE("Serialization", P, Polygon2d<>, Polygon2d<7>) {
    constexpr std::size_t kNumVertices{7};
    static_assert(kExtentOf<P> == std::dynamic_extent || kExtentOf<P> == kNumVertices);
    const std::vector<Vec2d> vertices{Vec2d{0.0, 0.0}, Vec2d{4.0, 0.0}, Vec2d{4.0, 2.0},
                                      Vec2d{2.0, 2.0}, Vec2d{2.0, 4.0}, Vec2d{0.0, 4.0},
                                      Vec2d{0.0, 0.0}};
    REQUIRE_EQ(vertices.size(), kNumVertices);
    const P l_shape{vertices};

    auto [data, out] = zpp::bits::data_out();
    out(l_shape).or_throw();

    P other_l_shape;

    auto in = zpp::bits::in(data);
    in(other_l_shape).or_throw();

    const auto vs{l_shape.vertices()};
    const auto other_vs{other_l_shape.vertices()};
    REQUIRE_EQ(other_vs.size(), vs.size());
    for (std::size_t i{0}; i < vs.size(); ++i) {
        CHECK(other_vs[i].identicalTo(vs[i], 1E-9));
    }

    CHECK_EQ(other_l_shape.signedArea(), doctest::Approx(l_shape.signedArea()).epsilon(1E-9));
    CHECK_EQ(isConvex(other_l_shape), isConvex(l_shape));
    CHECK_EQ(isConcave(other_l_shape), isConcave(l_shape));

    CHECK(other_l_shape.contains(Vec2d{3.0, 1.0}));
    CHECK(other_l_shape.contains(Vec2d{1.0, 3.0}));
    CHECK_FALSE(other_l_shape.contains(Vec2d{3.0, 3.0}));
}

#if BASJOO_CHECK_PARAMS == 1
TEST_CASE("InvalidArguments") {
    // The checks are the curve's: the vertices close, no two neighbors coincide, and a fixed N
    // takes exactly N of them.
    CHECK_THROWS_AS(
        (Polygon2d<>(
            std::vector{Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}}
        )),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        (Polygon2d<>(std::vector{
            Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0},
            Vec2d{0.0, 0.0}
        })),
        std::invalid_argument
    );
    CHECK_THROWS_AS(
        (Polygon2d<5>(std::vector{
            Vec2d{0.0, 0.0}, Vec2d{4.0, 0.0}, Vec2d{4.0, 2.0}, Vec2d{2.0, 2.0}, Vec2d{2.0, 4.0},
            Vec2d{0.0, 4.0}, Vec2d{0.0, 0.0}
        })),
        std::invalid_argument
    );
    CHECK_NOTHROW((Polygon2d<5>(std::vector{
        Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}, Vec2d{0.0, 0.0}
    })));
}
#endif

TEST_CASE("MemoryResource") {
    const std::vector<Vec2d> vertices{
        Vec2d{0.0, 0.0}, Vec2d{2.0, 0.0}, Vec2d{2.0, 2.0}, Vec2d{0.0, 2.0}, Vec2d{0.0, 0.0}
    };
    std::pmr::monotonic_buffer_resource resource;
    // From here on, an allocation off resource throws.
    const DefaultResourceGuard guard{std::pmr::null_memory_resource()};

    const pmr::Polygon2d square{vertices, &resource};
    CHECK_EQ(square.get_allocator().resource(), &resource);
}

} // namespace basjoo::math

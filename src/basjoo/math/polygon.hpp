/**
 * @file polygon.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2026-09-02
 *
 * @copyright Copyright (c) 2026 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <memory_resource>
#include <ranges>
#include <span>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/math/concepts.hpp"
#include "basjoo/math/curves/piecewise_linear_curve.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/utils.hpp"

namespace basjoo::math {

// The vertices live inline when N is fixed, and in a buffer on Alloc otherwise. A polygon moved
// from can only be assigned to or destroyed, unless N is fixed.
template <
    ::basjoo::math::Vec2Arithmetic T, std::size_t N = std::dynamic_extent,
    ::basjoo::math::Allocatory Alloc = std::allocator<T>>
    requires std::floating_point<typename T::value_type> && (N == std::dynamic_extent || N >= 4)
class Polygon final {
  public:
    using value_type = T;
    using param_type = typename value_type::value_type;
    using curve_type = ::basjoo::math::PiecewiseLinearCurve<value_type, N, Alloc>;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    Polygon() noexcept = default;
    Polygon(const Polygon& other) = default;
    auto operator=(const Polygon& other) -> Polygon& = default;
    Polygon(Polygon&& other) noexcept = default;
    auto operator=(Polygon&& other) noexcept -> Polygon& = default;
    ~Polygon() noexcept = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_curve.get_allocator();
    }

    template <std::ranges::input_range R = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R>, value_type>
    [[using gnu: ]]
    explicit Polygon(R&& vertices, const allocator_type& alloc = {})
        : m_curve(periodic_tag{}, std::forward<R>(vertices), 0.0, alloc) {}

    [[using gnu: pure, always_inline]]
    auto eval(param_type s) const noexcept -> value_type {
        return m_curve.eval(s);
    }

    [[using gnu: pure]]
    auto signedArea() const noexcept -> param_type {
        const auto vs{vertices()};
        const size_type size{vs.size()};
        param_type area{0.0};
        for (size_type i{1}; i < size; ++i) {
            area += vs[i - 1].crossProj(vs[i]);
        }
        return area * static_cast<param_type>(0.5);
    }

    // Whether point lies inside, or within kEpsilon of an edge, by the even-odd rule. As in
    // W. R. Franklin's PNPOLY and JTS's RayCrossingCounter, a ray from point towards +x counts the
    // edges it crosses, each edge holding its lower end and not its upper one: a vertex on the ray
    // then counts once where the boundary crosses the ray's line, and twice or not at all where it
    // only touches it, and horizontal edges never count.
    [[using gnu: pure, flatten, leaf, hot]]
    auto contains(const value_type& point) const noexcept -> bool {
        const auto vs{vertices()};
        const size_type size{vs.size()};
        bool result{false};
        for (size_type i{1}; i < size; ++i) {
            const value_type edge{vs[i] - vs[i - 1]};
            const value_type r{point - vs[i - 1]};
            // The offset of point from the nearest point of the edge, a segment and not a line.
            const param_type proj{r.dot(edge)};
            const param_type edge_length_sqr{edge.euclideanSqr()};
            value_type offset{r};
            if (proj >= edge_length_sqr) {
                offset = point - vs[i];
            } else if (proj > 0.0) {
                offset = r - edge * (proj / edge_length_sqr);
            }
            if (offset.euclideanSqr() < kEpsilon * kEpsilon) {
                return true;
            }
            // The edge, traced upwards, crosses the ray when point lies to its left.
            if ((vs[i - 1].y() > point.y()) != (vs[i].y() > point.y()) &&
                (edge.crossProj(r) > 0.0) == (edge.y() > 0.0)) {
                result = !result;
            }
        }
        return result;
    }

    [[using gnu: pure, always_inline]]
    auto operator()(param_type s) const noexcept -> value_type {
        return eval(s);
    }

    [[using gnu: pure, always_inline]]
    auto vertices() const noexcept -> std::span<const value_type, N> {
        return m_curve.anchorPoints();
    }

  private:
    friend zpp::bits::access;
    using serialize = zpp::bits::members<1>;

    curve_type m_curve;
};

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec2s>>
using Polygon2s = Polygon<Vec2s, N, Alloc>;

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec2d>>
using Polygon2d = Polygon<Vec2d, N, Alloc>;

namespace pmr {

template <Vec2Arithmetic T>
using Polygon = ::basjoo::math::Polygon<T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

using Polygon2s =
    ::basjoo::math::Polygon<Vec2s, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec2s>>;

using Polygon2d =
    ::basjoo::math::Polygon<Vec2d, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec2d>>;

} // namespace pmr

template <
    ::basjoo::math::Vec2Arithmetic T, std::size_t N = std::dynamic_extent,
    ::basjoo::math::Allocatory Alloc = std::allocator<T>>
    requires std::floating_point<typename T::value_type>
[[using gnu: pure]]
inline auto isConvex(const Polygon<T, N, Alloc>& obj) noexcept -> bool {
    using value_type = T;
    using param_type = typename T::value_type;

    const auto vs{obj.vertices()};
    const std::size_t size{vs.size()};
    int sign{0};
    for (std::size_t i{1}; i < size; ++i) {
        const value_type left_edge{vs[i] - vs[i - 1]};
        const value_type right_edge{i == size - 1 ? vs[1] - vs[0] : vs[i + 1] - vs[i]};
        if (const param_type cross{left_edge.crossProj(right_edge)}; std::abs(cross) >= kEpsilon) {
            const int curr_sign{cross > 0.0 ? 1 : -1};
            if (sign == 0) {
                sign = curr_sign;
            } else if (curr_sign != sign) {
                return false;
            }
        }
    }
    return true;
}

template <
    ::basjoo::math::Vec2Arithmetic T, std::size_t N = std::dynamic_extent,
    ::basjoo::math::Allocatory Alloc = std::allocator<T>>
    requires std::floating_point<typename T::value_type>
[[using gnu: pure]]
inline auto isConcave(const Polygon<T, N, Alloc>& obj) noexcept -> bool {
    return !isConvex(obj);
}

} // namespace basjoo::math

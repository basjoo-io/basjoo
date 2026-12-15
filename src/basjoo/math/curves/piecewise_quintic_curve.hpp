/**
 * @file piecewise_quintic_curve.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-09-03
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <format>
#include <memory>
#include <ranges>
#include <span>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

#include "zpp_bits.h"

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/cubic_interpolation.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/functions/boundary_mode.hpp"
#include "basjoo/math/functions/piecewise_quintic_function.hpp"
#include "basjoo/math/quintic_interpolation.hpp"
#include "basjoo/math/utils.hpp"

namespace basjoo::math {

// The anchor points live inline when N is fixed, and in buffers on Alloc otherwise. A curve moved
// from can only be assigned to or destroyed, unless N is fixed. With a fixed N, the constructors
// build their temporaries on the stack as well, a PiecewiseQuinticFunction among them.
// T has a fixed size, so that arithmetic on it allocates nothing.
template <
    VecArithmetic T, std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<T>>
    requires std::floating_point<typename T::value_type> &&
             std::is_nothrow_copy_constructible_v<T> && (N == std::dynamic_extent || N >= 2)
class PiecewiseQuinticCurve final {
  public:
    using value_type = T;
    using param_type = typename T::value_type;
    using size_type = std::size_t;
    using allocator_type = Alloc;

    static constexpr param_type kDuplicateCriterion{1E-8};

    PiecewiseQuinticCurve() = default;
    PiecewiseQuinticCurve(const PiecewiseQuinticCurve& other) = default;
    auto operator=(const PiecewiseQuinticCurve& other) -> PiecewiseQuinticCurve& = default;
    PiecewiseQuinticCurve(PiecewiseQuinticCurve&& other) = default;
    auto operator=(PiecewiseQuinticCurve&& other) -> PiecewiseQuinticCurve& = default;
    ~PiecewiseQuinticCurve() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        return m_vec_of_s.get_allocator();
    }

    [[using gnu: pure, always_inline]]
    auto periodic() const noexcept -> bool {
        return m_vec_of_s.periodic();
    }

    template <std::ranges::input_range R = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R>, value_type>
    [[using gnu: always_inline]]
    explicit PiecewiseQuinticCurve(
        R&& anchor_points, param_type s0 = 0.0, const allocator_type& alloc = {}
    )
        : PiecewiseQuinticCurve(
              anchor_points,
              std::array<BoundaryMode<value_type>, 2>{
                  BoundaryMode<value_type>{2, value_type(0.0)},
                  BoundaryMode<value_type>{4, value_type(0.0)}
              },
              std::array<BoundaryMode<value_type>, 2>{
                  BoundaryMode<value_type>{2, value_type(0.0)},
                  BoundaryMode<value_type>{4, value_type(0.0)}
              },
              s0, alloc
          ) {}

    template <std::ranges::input_range R = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R>, value_type>
    [[using gnu: ]]
    explicit PiecewiseQuinticCurve(
        R&& anchor_points, std::array<BoundaryMode<value_type>, 2> b0,
        std::array<BoundaryMode<value_type>, 2> bf, param_type s0 = 0.0,
        const allocator_type& alloc = {}
    )
        : m_vec_of_s(alloc) {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N != std::dynamic_extent) {
            if (std::ranges::size(anchor_points) != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! size of anchor_points must equal N = {0:d}: "
                        "anchor_points.size() = {1:d}",
                        N, std::ranges::size(anchor_points)
                    )
                );
            }
        }
        if (anchor_points.size() < 2) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! size of anchor_points must be at least 2: "
                    "anchor_points.size() = {0:d}",
                    anchor_points.size()
                )
            );
        }
#endif
        const size_type size{N == std::dynamic_extent ? anchor_points.size() : N};
        auto temp_arc_lengths{
            ::basjoo::common::createArray<param_type, N, param_allocator_type>(size, {}, alloc)
        };
        temp_arc_lengths[0] = s0;
        for (size_type i{1}; i < size; ++i) {
            temp_arc_lengths[i] =
                temp_arc_lengths[i - 1] + anchor_points[i].euclideanTo(anchor_points[i - 1]);
        }
        const PiecewiseQuinticFunction<value_type, N, allocator_type> temp_vec_of_s(
            temp_arc_lengths, anchor_points, b0, bf, alloc
        );

        auto ddys{temp_vec_of_s.ddys()};
        auto d4ys{temp_vec_of_s.d4ys()};
        auto arc_lengths{
            ::basjoo::common::createArray<param_type, N, param_allocator_type>(size, {}, alloc)
        };
        arc_lengths[0] = s0;
        for (size_type i{1}; i < size; ++i) {
            arc_lengths[i] = arc_lengths[i - 1] + ::basjoo::math::calcArcLength(
                                                      anchor_points[i - 1], anchor_points[i],
                                                      ddys[i - 1], ddys[i], d4ys[i - 1], d4ys[i],
                                                      temp_arc_lengths[i] - temp_arc_lengths[i - 1]
                                                  );
        }
        m_vec_of_s = PiecewiseQuinticFunction<value_type, N, allocator_type>(
            arc_lengths, anchor_points, b0, bf, alloc
        );
    }

    template <std::ranges::input_range R = std::initializer_list<value_type>>
        requires std::same_as<std::ranges::range_value_t<R>, value_type> &&
                 (N == std::dynamic_extent || N >= 3)
    [[using gnu: ]] explicit PiecewiseQuinticCurve(
        [[maybe_unused]] periodic_tag tag, R&& anchor_points, param_type s0 = 0.0,
        const allocator_type& alloc = {}
    )
        : m_vec_of_s(alloc) {
#if BASJOO_CHECK_PARAMS == 1
        if constexpr (N != std::dynamic_extent) {
            if (std::ranges::size(anchor_points) != N) [[unlikely]] {
                throw std::invalid_argument(
                    std::format(
                        "Invalid arguments detected! size of anchor_points must equal N = {0:d}: "
                        "anchor_points.size() = {1:d}",
                        N, std::ranges::size(anchor_points)
                    )
                );
            }
        }
        if (anchor_points.size() < 3) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! When choosing periodic boundary condition, sizes "
                    "of anchor_points must be at least 3: anchor_points.size() = {0:d}",
                    anchor_points.size()
                )
            );
        }
#endif
        const size_type size{N == std::dynamic_extent ? anchor_points.size() : N};
        auto temp_arc_lengths{
            ::basjoo::common::createArray<param_type, N, param_allocator_type>(size, {}, alloc)
        };
        temp_arc_lengths[0] = s0;
        for (size_type i{1}; i < size; ++i) {
            temp_arc_lengths[i] =
                temp_arc_lengths[i - 1] + anchor_points[i].euclideanTo(anchor_points[i - 1]);
        }
        const PiecewiseQuinticFunction<value_type, N, allocator_type> temp_vec_of_s(
            tag, temp_arc_lengths, anchor_points, alloc
        );

        auto ddys{temp_vec_of_s.ddys()};
        auto d4ys{temp_vec_of_s.d4ys()};
        auto arc_lengths{
            ::basjoo::common::createArray<param_type, N, param_allocator_type>(size, {}, alloc)
        };
        arc_lengths[0] = s0;
        for (size_type i{1}; i < size; ++i) {
            arc_lengths[i] = arc_lengths[i - 1] + ::basjoo::math::calcArcLength(
                                                      anchor_points[i - 1], anchor_points[i],
                                                      ddys[i - 1], ddys[i], d4ys[i - 1], d4ys[i],
                                                      temp_arc_lengths[i] - temp_arc_lengths[i - 1]
                                                  );
        }
        m_vec_of_s = PiecewiseQuinticFunction<value_type, N, allocator_type>{
            tag, arc_lengths, anchor_points, alloc
        };
    }

    [[using gnu: pure, always_inline]]
    auto eval(param_type s) const noexcept -> value_type {
        return m_vec_of_s.eval(s);
    }

    [[using gnu: pure, always_inline]]
    auto eval(param_type s, param_type l) const noexcept -> value_type
        requires Vec2Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const param_type ratio{(s - arc_lengths[0]) / h};
            const value_type val{
                lerp(anchor_points[0], anchor_points[1], ratio) +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * (s - arc_lengths[0]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * (s - arc_lengths[0]) * h * h * h
            };
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            const value_type normal{
                derivative.rotateHalfPi().normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return val + normal * l;
        }
        if (pos == size) {
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const param_type ratio{
                (s - arc_lengths[size - 1]) / (arc_lengths[size - 2] - arc_lengths[size - 1])
            };
            const value_type val{
                lerp(anchor_points[size - 1], anchor_points[size - 2], ratio) +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) *
                    (s - arc_lengths[size - 1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) *
                    (s - arc_lengths[size - 1]) * h * h * h
            };
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            const value_type normal{
                derivative.rotateHalfPi().normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return val + normal * l;
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        const value_type normal{
            derivative.rotateHalfPi().normalized() *
            (derivative.crossProj(derivative2) > 0 ? 1 : -1)
        };
        return val + normal * l;
    }

    [[using gnu: pure, always_inline]]
    auto eval(param_type s, param_type l, param_type v) const noexcept -> value_type
        requires Vec3Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const param_type ratio{(s - arc_lengths[0]) / h};
            const value_type val{
                lerp(anchor_points[0], anchor_points[1], ratio) +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * (s - arc_lengths[0]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * (s - arc_lengths[0]) * h * h * h
            };
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return val + normal * l + binormal * v;
        }
        if (pos == size) {
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const param_type ratio{
                (s - arc_lengths[size - 1]) / (arc_lengths[size - 2] - arc_lengths[size - 1])
            };
            const value_type val{
                lerp(anchor_points[size - 1], anchor_points[size - 2], ratio) +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) *
                    (s - arc_lengths[size - 1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) *
                    (s - arc_lengths[size - 1]) * h * h * h
            };
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return val + normal * l + binormal * v;
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
        const value_type binormal{derivative.cross(derivative2).normalized()};
        return val + normal * l + binormal * v;
    }

    [[using gnu: pure, always_inline]]
    auto tangent(param_type s) const noexcept -> value_type {
        return m_vec_of_s.derivative(s).normalized();
    }

    [[using gnu: pure, always_inline]]
    auto normal(param_type s) const noexcept -> value_type
        requires Vec2Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            return derivative.rotateHalfPi().normalized() *
                   (derivative.crossProj(derivative2) > 0 ? 1 : -1);
        }
        if (pos == size) {
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            return derivative.rotateHalfPi().normalized() *
                   (derivative.crossProj(derivative2) > 0 ? 1 : -1);
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        return derivative.rotateHalfPi().normalized() *
               (derivative.crossProj(derivative2) > 0 ? 1 : -1);
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto normal(param_type s) const noexcept -> value_type
        requires Vec3Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            return derivative.cross(derivative2.cross(derivative)).normalized();
        }
        if (pos == size) {
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            return derivative.cross(derivative2.cross(derivative)).normalized();
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        return derivative.cross(derivative2.cross(derivative)).normalized();
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto binormal(param_type s) const noexcept -> value_type
        requires Vec3Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            return derivative.cross(derivative2).normalized();
        }
        if (pos == size) {
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            return derivative.cross(derivative2).normalized();
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        return derivative.cross(derivative2).normalized();
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto curvature(param_type s) const noexcept -> param_type {
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            return 0.0;
        }
        if (pos == size) {
            return 0.0;
        }
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        const param_type derivative_norm{derivative.euclidean()};
        return std::abs(
            derivative.crossProj(derivative2) /
            (derivative_norm * derivative_norm * derivative_norm)
        );
    }

    [[using gnu: pure, always_inline]]
    auto torsion(param_type s) const noexcept -> param_type
        requires Vec3Arithmetic<value_type>
    {
        if (periodic() && (s < minS() || s > maxS())) [[unlikely]] {
            s = wrapPeriodic(s, minS(), maxS());
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(arc_lengths, s) - arc_lengths.begin();
        if (pos == 0) {
            return 0.0;
        }
        if (pos == size) {
            return 0.0;
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        const param_type ratio{(s - arc_lengths[pos - 1]) / h};
        const value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        const value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        const value_type derivative3{
            cuberpd(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        return derivative.dot(derivative2.cross(derivative3)) /
               derivative.cross(derivative2).euclideanSqr();
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto inverse(value_type point) const noexcept -> std::pair<param_type, param_type>
        requires Vec2Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(anchor_points, point) - anchor_points.begin();
        if (pos == 0) {
            const value_type r{point - anchor_points[0]};
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{
                (derivative.rotateHalfPi()).normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return std::make_pair(arc_lengths[0] + r.dot(tangent), r.dot(normal));
        }
        if (pos == size) {
            const value_type r{point - anchor_points[size - 1]};
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{
                (derivative.rotateHalfPi()).normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return std::make_pair(arc_lengths[size - 1] + r.dot(tangent), r.dot(normal));
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        param_type ratio{0.5};
        value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        value_type r{point - val};
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            ratio -= r.dot(derivative) / ((r.dot(derivative2) - derivative.euclideanSqr()) * h);
            val = quinerp(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative = quinerpd(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative2 = cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h);
            r = point - val;
        }
        const value_type normal{
            derivative.rotateHalfPi().normalized() *
            (derivative.crossProj(derivative2) > 0 ? 1 : -1)
        };
        return std::make_pair(lerp(arc_lengths[pos - 1], arc_lengths[pos], ratio), r.dot(normal));
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto inverse(value_type point, param_type start_s, param_type end_s) const noexcept
        -> std::pair<param_type, param_type>
        requires Vec2Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (start_s > end_s) {
            std::swap(start_s, end_s);
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type istart =
            nearestUpperElement(arc_lengths, start_s) - arc_lengths.begin() - 1;
        const size_type iend = nearestUpperElement(arc_lengths, end_s) - arc_lengths.begin();
        const size_type pos =
            nearestUpperElement(
                anchor_points.begin() + istart, anchor_points.begin() + iend, point
            ) -
            anchor_points.begin();
        if (pos == istart) {
            const value_type r{point - anchor_points[istart]};
            const param_type h{arc_lengths[istart + 1] - arc_lengths[istart]};
            const value_type derivative{
                (anchor_points[istart + 1] - anchor_points[istart]) / h +
                (ddys[istart] * kFactors[0] + ddys[istart + 1] * kFactors[1]) * h +
                (d4ys[istart] * kFactors[2] + d4ys[istart + 1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[istart]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{
                derivative.rotateHalfPi().normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return std::make_pair(arc_lengths[istart] + r.dot(tangent), r.dot(normal));
        }
        if (pos == iend) {
            const value_type r{point - anchor_points[iend - 1]};
            const param_type h{arc_lengths[iend - 2] - arc_lengths[iend - 1]};
            const value_type derivative{
                (anchor_points[iend - 2] - anchor_points[iend - 1]) / h +
                (ddys[iend - 1] * kFactors[0] + ddys[iend - 2] * kFactors[1]) * h +
                (d4ys[iend - 1] * kFactors[2] + d4ys[iend - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[iend - 1]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{
                derivative.rotateHalfPi().normalized() *
                (derivative.crossProj(derivative2) > 0 ? 1 : -1)
            };
            return std::make_pair(arc_lengths[iend - 1] + r.dot(tangent), r.dot(normal));
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        param_type ratio{0.5};
        value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        value_type r{point - val};
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            ratio -= r.dot(derivative) / ((r.dot(derivative2) - derivative.euclideanSqr()) * h);
            val = quinerp(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative = quinerpd(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative2 = cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h);
            r = point - val;
        }
        const value_type normal{
            derivative.rotateHalfPi().normalized() *
            (derivative.crossProj(derivative2) > 0 ? 1 : -1)
        };
        return std::make_pair(lerp(arc_lengths[pos - 1], arc_lengths[pos], ratio), r.dot(normal));
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto inverse(value_type point) const noexcept -> std::tuple<param_type, param_type, param_type>
        requires Vec3Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type size{arc_lengths.size()};
        const size_type pos = nearestUpperElement(anchor_points, point) - anchor_points.begin();
        if (pos == 0) {
            const value_type r{point - anchor_points[0]};
            const param_type h{arc_lengths[1] - arc_lengths[0]};
            const value_type derivative{
                (anchor_points[1] - anchor_points[0]) / h +
                (ddys[0] * kFactors[0] + ddys[1] * kFactors[1]) * h +
                (d4ys[0] * kFactors[2] + d4ys[1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[0]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return std::make_tuple(arc_lengths[0] + r.dot(tangent), r.dot(normal), r.dot(binormal));
        }
        if (pos == size) {
            const value_type r{point - anchor_points[size - 1]};
            const param_type h{arc_lengths[size - 2] - arc_lengths[size - 1]};
            const value_type derivative{
                (anchor_points[size - 2] - anchor_points[size - 1]) / h +
                (ddys[size - 1] * kFactors[0] + ddys[size - 2] * kFactors[1]) * h +
                (d4ys[size - 1] * kFactors[2] + d4ys[size - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[size - 1]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return std::make_tuple(arc_lengths[0] + r.dot(tangent), r.dot(normal), r.dot(binormal));
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        param_type ratio{0.5};
        value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        value_type r{point - val};
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            ratio -= r.dot(derivative) / ((r.dot(derivative2) - derivative.euclideanSqr()) * h);
            val = quinerp(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative = quinerpd(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative2 = cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h);
            r = point - val;
        }
        const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
        const value_type binormal{derivative.cross(derivative2).normalized()};
        return std::make_tuple(
            lerp(arc_lengths[pos - 1], arc_lengths[pos], ratio), r.dot(normal), r.dot(binormal)
        );
    }

    [[using gnu: pure, flatten, leaf, hot]]
    auto inverse(value_type point, param_type start_s, param_type end_s) const noexcept
        -> std::tuple<param_type, param_type, param_type>
        requires Vec3Arithmetic<value_type>
    {
        constexpr std::array<param_type, 4> kFactors{
            -(1.0 / 3.0), -(1.0 / 6.0), 1.0 / 45.0, 7.0 / 360.0
        };
        if (start_s > end_s) {
            std::swap(start_s, end_s);
        }
        auto arc_lengths{arcLengths()};
        auto anchor_points{anchorPoints()};
        auto ddys{m_vec_of_s.ddys()};
        auto d4ys{m_vec_of_s.d4ys()};
        const size_type istart =
            nearestUpperElement(arc_lengths, start_s) - arc_lengths.begin() - 1;
        const size_type iend = nearestUpperElement(arc_lengths, end_s) - arc_lengths.begin();
        const size_type pos =
            nearestUpperElement(
                anchor_points.begin() + istart, anchor_points.begin() + iend, point
            ) -
            anchor_points.begin();
        if (pos == istart) {
            const value_type r{point - anchor_points[istart]};
            const param_type h{arc_lengths[istart + 1] - arc_lengths[istart]};
            const value_type derivative{
                (anchor_points[istart + 1] - anchor_points[istart]) / h +
                (ddys[istart] * kFactors[0] + ddys[istart + 1] * kFactors[1]) * h +
                (d4ys[istart] * kFactors[2] + d4ys[istart + 1] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[istart]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return std::make_tuple(
                arc_lengths[istart] + r.dot(tangent), r.dot(normal), r.dot(binormal)
            );
        }
        if (pos == iend) {
            const value_type r{point - anchor_points[iend - 1]};
            const param_type h{arc_lengths[iend - 2] - arc_lengths[iend - 1]};
            const value_type derivative{
                (anchor_points[iend - 2] - anchor_points[iend - 1]) / h +
                (ddys[iend - 1] * kFactors[0] + ddys[iend - 2] * kFactors[1]) * h +
                (d4ys[iend - 1] * kFactors[2] + d4ys[iend - 2] * kFactors[3]) * h * h * h
            };
            const value_type derivative2{ddys[iend - 1]};
            const value_type tangent{derivative.normalized()};
            const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
            const value_type binormal{derivative.cross(derivative2).normalized()};
            return std::make_tuple(
                arc_lengths[iend - 1] + r.dot(tangent), r.dot(normal), r.dot(binormal)
            );
        }
        const param_type h{arc_lengths[pos] - arc_lengths[pos - 1]};
        param_type ratio{0.5};
        value_type val{quinerp(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative{quinerpd(
            anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
            d4ys[pos], ratio, h
        )};
        value_type derivative2{
            cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h)
        };
        value_type r{point - val};
        for (size_type num_iter{3}; num_iter != 0U; --num_iter) {
            ratio -= r.dot(derivative) / ((r.dot(derivative2) - derivative.euclideanSqr()) * h);
            val = quinerp(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative = quinerpd(
                anchor_points[pos - 1], anchor_points[pos], ddys[pos - 1], ddys[pos], d4ys[pos - 1],
                d4ys[pos], ratio, h
            );
            derivative2 = cuberp(ddys[pos - 1], ddys[pos], d4ys[pos - 1], d4ys[pos], ratio, h);
            r = point - val;
        }
        const value_type normal{derivative.cross(derivative2.cross(derivative)).normalized()};
        const value_type binormal{derivative.cross(derivative2).normalized()};
        return std::make_tuple(
            lerp(arc_lengths[pos - 1], arc_lengths[pos], ratio), r.dot(normal), r.dot(binormal)
        );
    }

    [[using gnu: pure, always_inline]]
    auto operator()(param_type s) const noexcept -> value_type {
        return eval(s);
    }

    [[using gnu: pure, always_inline]]
    auto operator()(param_type s, param_type l) const noexcept -> value_type
        requires Vec2Arithmetic<value_type>
    {
        return eval(s, l);
    }

    [[using gnu: pure, always_inline]]
    auto operator()(param_type s, param_type l, param_type v) const noexcept -> value_type
        requires Vec3Arithmetic<value_type>
    {
        return eval(s, l, v);
    }

    [[using gnu: pure, always_inline]]
    auto minS() const noexcept -> param_type {
        return m_vec_of_s.minT();
    }

    [[using gnu: pure, always_inline]]
    auto maxS() const noexcept -> param_type {
        return m_vec_of_s.maxT();
    }

    [[using gnu: pure, always_inline]]
    auto front() const noexcept -> value_type {
        return m_vec_of_s.ys().front();
    }

    [[using gnu: pure, always_inline]]
    auto back() const noexcept -> value_type {
        return m_vec_of_s.ys().back();
    }

    [[using gnu: pure, always_inline]]
    auto arcLengths() const noexcept -> std::span<const param_type, N> {
        return m_vec_of_s.ts();
    }

    [[using gnu: pure, always_inline]]
    auto anchorPoints() const noexcept -> std::span<const value_type, N> {
        return m_vec_of_s.ys();
    }

  private:
    using param_allocator_type =
        typename std::allocator_traits<allocator_type>::template rebind_alloc<param_type>;

    friend zpp::bits::access;
    using serialize = zpp::bits::members<1>;

    PiecewiseQuinticFunction<value_type, N, allocator_type> m_vec_of_s;
};

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec2s>>
using PiecewiseQuinticCurve2s = PiecewiseQuinticCurve<Vec2s, N, Alloc>;

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec2d>>
using PiecewiseQuinticCurve2d = PiecewiseQuinticCurve<Vec2d, N, Alloc>;

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec3s>>
using PiecewiseQuinticCurve3s = PiecewiseQuinticCurve<Vec3s, N, Alloc>;

template <std::size_t N = std::dynamic_extent, Allocatory Alloc = std::allocator<Vec3d>>
using PiecewiseQuinticCurve3d = PiecewiseQuinticCurve<Vec3d, N, Alloc>;

namespace pmr {

template <VecArithmetic T>
using PiecewiseQuinticCurve =
    basjoo::math::PiecewiseQuinticCurve<T, std::dynamic_extent, std::pmr::polymorphic_allocator<T>>;

using PiecewiseQuinticCurve2s = ::basjoo::math::PiecewiseQuinticCurve<
    Vec2s, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec2s>>;

using PiecewiseQuinticCurve2d = ::basjoo::math::PiecewiseQuinticCurve<
    Vec2d, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec2d>>;

using PiecewiseQuinticCurve3s = ::basjoo::math::PiecewiseQuinticCurve<
    Vec3s, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec3s>>;

using PiecewiseQuinticCurve3d = ::basjoo::math::PiecewiseQuinticCurve<
    Vec3d, std::dynamic_extent, std::pmr::polymorphic_allocator<Vec3d>>;

} // namespace pmr

} // namespace basjoo::math

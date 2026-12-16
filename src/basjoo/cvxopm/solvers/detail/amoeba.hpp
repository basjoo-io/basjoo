/**
 * @file amoeba.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2025-11-16
 *
 * @copyright Copyright (c) 2025 basjoo development team.
 *            All rights reserved.
 *
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory_resource>
#include <span>
#include <type_traits>

#include "basjoo/common/array.hpp"
#include "basjoo/math/concepts.hpp"
#include "basjoo/math/mdfunctions/mdfunction_proxy.hpp"

namespace basjoo::cvxopm::detail {

template <::basjoo::math::VecArithmetic T>
class Amoeba final {
  public:
    struct VertexNode final {
        [[using gnu: pure, always_inline]]
        constexpr auto operator<(const VertexNode& obj) const noexcept -> bool {
            return f < obj.f;
        }

        typename T::value_type f{0.0};
        T x;
    };

    using param_type = T;
    using scalar_type = typename param_type::value_type;
    using size_type = typename param_type::size_type;
    using value_type = VertexNode;
    using allocator_type = std::pmr::polymorphic_allocator<value_type>;

    // n + 1 vertices sorted by f, inline when n is fixed at compile time.
    static constexpr std::size_t kExtent{param_type::extents_type::static_extent(0)};
    static constexpr std::size_t kNumVertices{
        kExtent == std::dynamic_extent ? std::dynamic_extent : kExtent + 1
    };

    Amoeba() = delete;
    Amoeba(const Amoeba& other) = delete;
    auto operator=(const Amoeba& other) -> Amoeba& = delete;
    Amoeba(Amoeba&& other) = delete;
    auto operator=(Amoeba&& other) -> Amoeba& = delete;
    ~Amoeba() = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (kExtent == std::dynamic_extent) {
            return m_vertex_nodes.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // The objective function is held by reference: it must outlive the Amoeba.
    [[using gnu: always_inline]]
    explicit Amoeba(
        const ::basjoo::math::MdFunctionProxy<param_type>& objective_function, const param_type& x0,
        scalar_type step = 1.0, const allocator_type& alloc = {}
    ) noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        : m_objective_function(objective_function),
          m_vertex_nodes(
              ::basjoo::common::createArray<VertexNode, kNumVertices>(
                  static_cast<size_type>(x0.extent(0)) + 1, {}, alloc
              )
          ),
          m_vertices_sum(alloc.resource()) {
        const auto num_dims{static_cast<size_type>(x0.extent(0))};
        if constexpr (kExtent == std::dynamic_extent) {
            m_vertices_sum.reshape(x0.extent(0));
        }
        m_vertex_nodes[0] = VertexNode{objective_function->eval(x0), x0};
        for (size_type i{0}; i < num_dims; ++i) {
            param_type vertex{x0};
            vertex[i] += step;
            const scalar_type f{objective_function->eval(vertex)};
            m_vertex_nodes[i + 1] = VertexNode{f, std::move(vertex)};
        }
        std::ranges::sort(m_vertex_nodes, {}, &VertexNode::f);
        for (const auto& [f, x] : m_vertex_nodes) {
            m_vertices_sum += x;
        }
    }

    [[using gnu: flatten, leaf]]
    auto contract(scalar_type ratio) noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> void {
        for (auto it = std::next(m_vertex_nodes.begin()); it != m_vertex_nodes.end(); ++it) {
            std::transform(
                m_vertex_nodes.cbegin()->x.data(),
                m_vertex_nodes.cbegin()->x.data() + m_vertex_nodes.cbegin()->x.size(), it->x.data(),
                it->x.data(),
                [ratio](const scalar_type& a, const scalar_type& b) noexcept -> scalar_type {
                    return (1 - ratio) * a + ratio * b;
                }
            );
            it->f = m_objective_function->eval(it->x);
        }
        std::ranges::sort(m_vertex_nodes, {}, &VertexNode::f);
        m_vertices_sum.fill(0.0);
        for (const auto& [f, x] : m_vertex_nodes) {
            m_vertices_sum += x;
        }
        return;
    }

    [[using gnu: flatten, leaf]]
    auto lerpTopVertex(scalar_type ratio) noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> VertexNode {
        const scalar_type fac1{
            (static_cast<scalar_type>(1.0) - ratio) /
            static_cast<scalar_type>(m_vertices_sum.extent(0))
        };
        const scalar_type fac2{fac1 - ratio};
        param_type x = m_vertices_sum * fac1 - m_vertex_nodes.back().x * fac2;
        scalar_type f = m_objective_function->eval(x);
        VertexNode new_vertex_node{f, std::move(x)};
        // if the new vertex is better than the worst vertex, replace it
        if (f < m_vertex_nodes.back().f) {
            update(new_vertex_node);
        }
        return new_vertex_node;
    };

    [[using gnu: pure, always_inline]]
    auto vertex_nodes() const noexcept -> std::span<const VertexNode> {
        return m_vertex_nodes;
    }

    [[using gnu: pure, always_inline]]
    auto vertices_sum() const noexcept -> const param_type& {
        return m_vertices_sum;
    }

    [[using gnu: pure, always_inline]]
    auto converged(scalar_type tol) const noexcept -> bool {
        scalar_type fmin{m_vertex_nodes.front().f};
        scalar_type fmax{m_vertex_nodes.back().f};
        return std::abs(fmax - fmin) / (std::abs(fmax) + std::abs(fmin)) * 2.0 < tol;
    }

  private:
    // Drops the worst vertex and inserts vertex_node after the vertices with f not above its own.
    [[using gnu: always_inline]]
    auto update(VertexNode vertex_node) noexcept(std::is_nothrow_copy_constructible_v<param_type>)
        -> void {
        m_vertices_sum -= m_vertex_nodes.back().x;
        m_vertices_sum += vertex_node.x;
        const auto last = std::prev(m_vertex_nodes.end());
        const auto pos = std::upper_bound(m_vertex_nodes.begin(), last, vertex_node);
        std::move_backward(pos, last, m_vertex_nodes.end());
        *pos = std::move(vertex_node);
        return;
    }

    const ::basjoo::math::MdFunctionProxy<param_type>& m_objective_function;
    // Built in the member initializer list rather than assigned: a polymorphic_allocator does not
    // propagate on move assignment, so an assigned vector would keep the default resource.
    ::basjoo::common::Array<VertexNode, kNumVertices, allocator_type> m_vertex_nodes;
    param_type m_vertices_sum;
};

} // namespace basjoo::cvxopm::detail

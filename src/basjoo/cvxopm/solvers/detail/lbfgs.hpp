/**
 * @file lbfgs.hpp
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
#include <array>
#include <cstddef>
#include <format>
#include <memory_resource>
#include <span>
#include <type_traits>
#include <vector>

#include "basjoo/math/concepts.hpp"

namespace basjoo::cvxopm::detail {

// N is the number of (p, dg) pairs kept: the pairs live inline when N is fixed, and in a buffer of
// m pairs allocated once when N is std::dynamic_extent. Either way the buffer is a ring: once full,
// each update overwrites the oldest pair.
template <::basjoo::math::VecArithmetic T, std::size_t N = std::dynamic_extent>
class LbfgsHessinv final {
  public:
    struct BfgsNode final {
        T p;
        T dg;
        typename T::value_type rho{0.0};
        typename T::value_type alpha{0.0};
    };

    using param_type = T;
    using scalar_type = typename param_type::value_type;
    using size_type = typename param_type::size_type;
    using value_type = BfgsNode;
    using allocator_type = std::pmr::polymorphic_allocator<value_type>;
    using storage_type = std::conditional_t<
        N == std::dynamic_extent, std::vector<BfgsNode, allocator_type>, std::array<BfgsNode, N>>;

    LbfgsHessinv() noexcept = default;
    LbfgsHessinv(const LbfgsHessinv& other) noexcept = delete;
    auto operator=(const LbfgsHessinv& other) noexcept = delete;
    LbfgsHessinv(LbfgsHessinv&& other) noexcept = delete;
    auto operator=(LbfgsHessinv&& other) noexcept = delete;
    ~LbfgsHessinv() noexcept = default;

    [[using gnu: pure, always_inline]]
    auto get_allocator() const noexcept -> allocator_type {
        if constexpr (N == std::dynamic_extent) {
            return m_bfgs_nodes.get_allocator();
        } else {
            return allocator_type{};
        }
    }

    // m is ignored when N is fixed.
    [[using gnu: always_inline]]
    LbfgsHessinv(size_type n, size_type m, const allocator_type& alloc = {}) noexcept
        : m_num_dims{n}, m_num_nodes{N == std::dynamic_extent ? m : N},
          m_bfgs_nodes(bfgsNodesOf(alloc)) {
        if constexpr (N == std::dynamic_extent) {
            m_bfgs_nodes.reserve(m_num_nodes);
        }
    }

    [[using gnu: pure, always_inline]]
    auto nrows() const noexcept -> size_type {
        return m_num_dims;
    }

    [[using gnu: pure, always_inline]]
    auto ncols() const noexcept -> size_type {
        return m_num_dims;
    }

    [[using gnu: always_inline]]
    auto dot(param_type x) noexcept(!BASJOO_CHECK_PARAMS) -> param_type {
#if BASJOO_CHECK_PARAMS == 1
        if (ncols() != static_cast<size_type>(x.extent(0))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::cvxopm::detail::LbfgsHessinv::dot() "
                    "requires the ncols() is identical to the dimension of the array: "
                    "this->ncols() == "
                    "{0:d} while x.extent(0) == {1:d}.",
                    ncols(), x.extent(0)
                )
            );
        }
#endif
        if (m_num_pairs == 0) {
            return x;
        }

        // newest to oldest
        for (size_type k{m_num_pairs}; k-- > 0;) {
            BfgsNode& node{m_bfgs_nodes[(m_oldest + k) % m_num_nodes]};
            node.alpha = x.dot(node.p) * node.rho;
            x -= node.dg * node.alpha;
        }
        // oldest to newest
        for (size_type k{0}; k < m_num_pairs; ++k) {
            const BfgsNode& node{m_bfgs_nodes[(m_oldest + k) % m_num_nodes]};
            x += node.p * (node.alpha - x.dot(node.dg) * node.rho);
        }

        return x;
    }

    [[using gnu: flatten, leaf, hot]]
    auto update(param_type p, param_type dg) noexcept(!BASJOO_CHECK_PARAMS) -> void {
#if BASJOO_CHECK_PARAMS == 1
        if (!(ncols() == static_cast<size_type>(p.extent(0)) &&
              ncols() == static_cast<size_type>(dg.extent(0)))) [[unlikely]] {
            throw std::invalid_argument(
                std::format(
                    "Invalid arguments detected! basjoo::cvxopm::detail::LbfgsHessinv::update() "
                    "requires the ncols() is identical to the dimension of the two arrays: "
                    "this->ncols() "
                    "== {0:d} while p.extent(0) == {1:d}, dg.extent(0) == {2:d}.",
                    ncols(), p.extent(0), dg.extent(0)
                )
            );
        }
#endif
        const scalar_type pdg = p.dot(dg);
        BfgsNode node{
            std::move(p), std::move(dg), static_cast<scalar_type>(1.0) / pdg,
            static_cast<scalar_type>(0.0)
        };
        if (m_num_pairs < m_num_nodes) {
            if constexpr (N == std::dynamic_extent) {
                m_bfgs_nodes.push_back(std::move(node));
            } else {
                m_bfgs_nodes[m_num_pairs] = std::move(node);
            }
            ++m_num_pairs;
        } else {
            m_bfgs_nodes[m_oldest] = std::move(node);
            m_oldest = (m_oldest + 1) % m_num_nodes;
        }

        return;
    }

  private:
    // The storage of the pairs, on alloc for a dynamic N. It initializes m_bfgs_nodes rather than
    // being assigned to it: a polymorphic_allocator does not propagate on move assignment, so an
    // assigned vector would keep the default resource.
    [[using gnu: always_inline]]
    static auto bfgsNodesOf(const allocator_type& alloc) -> storage_type {
        if constexpr (N == std::dynamic_extent) {
            return storage_type(alloc);
        } else {
            return storage_type{};
        }
    }

    size_type m_num_dims{0};
    size_type m_num_nodes{0};
    size_type m_num_pairs{0}; // pairs stored, at most m_num_nodes
    size_type m_oldest{0};    // slot of the oldest pair once the ring is full
    storage_type m_bfgs_nodes;
};

} // namespace basjoo::cvxopm::detail

/**
 * @file cvxopm/solvers/test_boxqp_solver.cpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief Unit test of BoxQpSolver.
 * @version 0.1
 * @date 2026-12-09
 *
 * @copyright Copyright (c) 2026 basjoo development team
 *            All rights reserved.
 *
 */

#include "basjoo/cvxopm/solvers/boxqp_solver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <memory_resource>
#include <new>
#include <utility>
#include <vector>

#include "basjoo/cvxopm/problems/boxqp_problem.hpp"
#include "basjoo/cvxopm/settings.hpp"
#include "basjoo/math/dense/vec2.hpp"
#include "basjoo/math/dense/vec3.hpp"
#include "basjoo/math/dense/vector.hpp"
#include "basjoo/math/mdfunctions/quadratic_mdfunction.hpp"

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

namespace {

template <typename P>
constexpr auto ndims() -> std::size_t {
    constexpr std::size_t e{P::extents_type::static_extent(0)};
    return e == std::dynamic_extent ? 4 : e;
}

template <typename P>
auto filled(typename P::value_type value) -> P {
    return P(ndims<P>(), value, typename P::allocator_type{});
}

// Distance between two results, in units of max(1, |expected|) per component.
template <typename P>
auto relativeDistanceOf(const P& actual, const P& expected) -> long double {
    long double result{0.0L};
    for (std::size_t i{0}; i < ndims<P>(); ++i) {
        const long double a{actual[i]};
        const long double e{expected[i]};
        const long double d{std::abs(a - e) / std::max(1.0L, std::abs(e))};
        result = !(d <= result) ? d : result;
    }
    return result;
}

// Tolerance of a minimizer against the one brute force finds in long double, on problems whose
// Hessians stay within a condition number of about 1e4.
template <typename T>
constexpr auto minimizerTolerance() -> long double {
    return std::same_as<T, float> ? 1.0E-2L : std::same_as<T, double> ? 1.0E-9L : 1.0E-12L;
}

/**
 * @brief SplitMix64, so that the problems do not depend on the standard library's distributions.
 */
class Random final {
  public:
    explicit Random(std::uint64_t seed) noexcept : m_state{seed} {}

    auto uniform(double lo, double hi) noexcept -> double {
        m_state += 0x9E3779B97F4A7C15ULL;
        std::uint64_t z{m_state};
        z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
        z ^= z >> 31U;
        return lo + (hi - lo) * static_cast<double>(z >> 11U) * 0x1.0p-53;
    }

  private:
    std::uint64_t m_state;
};

template <typename P>
struct Case final {
    BoxQpProblem<P> problem;
    P prim_vars_0;
};

/**
 * @brief Strictly convex problem: H = A^T A + n / 10 I with A of entries in [-1, 1], scaled per
 * variable by 10^[-1, 1]; bounds on either side of a centre, each infinite one time in eight; a
 * start anywhere about the box, on it or off it.
 */
template <typename P>
auto randomCase(Random& random) -> Case<P> {
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};
    std::array<double, n * n> a{};
    std::array<double, n> scale{};
    for (double& s : scale) {
        s = std::pow(10.0, random.uniform(-1.0, 1.0));
    }
    for (double& entry : a) {
        entry = random.uniform(-1.0, 1.0);
    }
    using matrix_type = ::basjoo::math::detail::DenseGenerateTraitT<P>;
    matrix_type hessian(n, n, 0.0, typename P::allocator_type{});
    for (std::size_t r{0}; r < n; ++r) {
        for (std::size_t c{0}; c <= r; ++c) {
            double sum{r == c ? 0.1 * static_cast<double>(n) : 0.0};
            for (std::size_t k{0}; k < n; ++k) {
                sum += a.at(k * n + r) * a.at(k * n + c);
            }
            hessian[r, c] = static_cast<T>(sum * scale.at(r) * scale.at(c));
            hessian[c, r] = hessian[r, c];
        }
    }
    P linear{filled<P>(0.0)};
    P lower{filled<P>(0.0)};
    P upper{filled<P>(0.0)};
    P start{filled<P>(0.0)};
    for (std::size_t i{0}; i < n; ++i) {
        linear[i] = static_cast<T>(random.uniform(-3.0, 3.0) * scale.at(i));
        const double centre{random.uniform(-1.0, 1.0)};
        const double lo{centre - random.uniform(0.01, 1.0)};
        const double up{centre + random.uniform(0.01, 1.0)};
        lower[i] = random.uniform(0.0, 1.0) < 0.125 ? -std::numeric_limits<T>::infinity()
                                                    : static_cast<T>(lo / scale.at(i));
        upper[i] = random.uniform(0.0, 1.0) < 0.125 ? std::numeric_limits<T>::infinity()
                                                    : static_cast<T>(up / scale.at(i));
        start[i] = static_cast<T>(random.uniform(lo - 0.5, up + 0.5) / scale.at(i));
    }
    return Case<P>{
        .problem{
            ::basjoo::math::QuadraticMdFunction<P>{static_cast<T>(0.0), linear, hessian}, lower,
            upper
        },
        .prim_vars_0{start}
    };
}

/**
 * @brief Minimizer of the objective over one face, the components of x on a bound kept and the
 * free ones, those listed, written: h_FF x_F = -(c_F + h_FB x_B), augmented, by Gaussian
 * elimination with partial pivoting in long double.
 */
template <typename P, std::size_t N>
auto solveFace(
    const BoxQpProblem<P>& problem, const std::vector<std::size_t>& free,
    std::array<long double, N>& x
) -> void {
    const auto& h{problem.objective_function().quadratic_coeffs()};
    const P& c{problem.objective_function().linear_coeffs()};
    const std::size_t m{free.size()};
    const std::size_t width{m + 1};
    std::vector<long double> system(m * width);
    std::vector<bool> is_free(N, false);
    for (const std::size_t i : free) {
        is_free.at(i) = true;
    }
    for (std::size_t r{0}; r < m; ++r) {
        long double rhs{-static_cast<long double>(c[free.at(r)])};
        for (std::size_t j{0}; j < N; ++j) {
            if (!is_free.at(j)) {
                rhs -= static_cast<long double>(h[free.at(r), j]) * x.at(j);
            }
        }
        for (std::size_t k{0}; k < m; ++k) {
            system.at(r * width + k) = h[free.at(r), free.at(k)];
        }
        system.at(r * width + m) = rhs;
    }
    for (std::size_t k{0}; k < m; ++k) {
        std::size_t pivot{k};
        for (std::size_t r{k + 1}; r < m; ++r) {
            if (std::abs(system.at(r * width + k)) > std::abs(system.at(pivot * width + k))) {
                pivot = r;
            }
        }
        for (std::size_t j{0}; j <= m; ++j) {
            std::swap(system.at(k * width + j), system.at(pivot * width + j));
        }
        for (std::size_t r{k + 1}; r < m; ++r) {
            const long double factor{system.at(r * width + k) / system.at(k * width + k)};
            for (std::size_t j{k}; j <= m; ++j) {
                system.at(r * width + j) -= factor * system.at(k * width + j);
            }
        }
    }
    for (std::size_t k{m}; k-- > 0;) {
        long double sum{system.at(k * width + m)};
        for (std::size_t j{k + 1}; j < m; ++j) {
            sum -= system.at(k * width + j) * x.at(free.at(j));
        }
        x.at(free.at(k)) = sum / system.at(k * width + k);
    }
}

// x^T h x / 2 + c^T x in long double.
template <typename P, std::size_t N>
auto objectiveOf(const BoxQpProblem<P>& problem, const std::array<long double, N>& x)
    -> long double {
    const auto& h{problem.objective_function().quadratic_coeffs()};
    const P& c{problem.objective_function().linear_coeffs()};
    long double q{0.0L};
    for (std::size_t i{0}; i < N; ++i) {
        long double hx{0.0L};
        for (std::size_t j{0}; j < N; ++j) {
            hx += static_cast<long double>(h[i, j]) * x.at(j);
        }
        q += x.at(i) * (static_cast<long double>(c[i]) + 0.5L * hx);
    }
    return q;
}

/**
 * @brief Minimizer over the box by brute force: the minimizer over every face, each component
 * free or on either of its finite bounds, the least of the feasible ones kept. A strictly convex
 * objective has its minimizer over the box among them.
 */
template <typename P>
auto bruteForceOf(const BoxQpProblem<P>& problem) -> P {
    constexpr std::size_t n{ndims<P>()};
    const P& lower{problem.lower_bounds()};
    const P& upper{problem.upper_bounds()};
    std::size_t num_faces{1};
    for (std::size_t i{0}; i < n; ++i) {
        num_faces *= 3;
    }
    P best{filled<P>(0.0)};
    long double best_q{std::numeric_limits<long double>::infinity()};
    for (std::size_t face{0}; face < num_faces; ++face) {
        // Component i is free for the digit 0 of face in base 3, on its lower bound for 1 and on
        // its upper one for 2.
        std::array<long double, n> x{};
        std::vector<std::size_t> free;
        bool possible{true};
        std::size_t code{face};
        for (std::size_t i{0}; i < n; ++i, code /= 3) {
            const P& bound{code % 3 == 1 ? lower : upper};
            if (code % 3 == 0) {
                free.push_back(i);
            } else {
                possible = possible && std::isfinite(bound[i]);
                x.at(i) = bound[i];
            }
        }
        if (!possible) {
            continue;
        }
        solveFace(problem, free, x);
        bool feasible{true};
        for (const std::size_t i : free) {
            const long double slack{1.0E-12L * std::max(1.0L, std::abs(x.at(i)))};
            feasible = feasible && x.at(i) >= static_cast<long double>(lower[i]) - slack &&
                       x.at(i) <= static_cast<long double>(upper[i]) + slack;
        }
        if (!feasible) {
            continue;
        }
        if (const long double q{objectiveOf(problem, x)}; q < best_q) {
            best_q = q;
            for (std::size_t i{0}; i < n; ++i) {
                best[i] = static_cast<typename P::value_type>(x.at(i));
            }
        }
    }
    return best;
}

} // namespace

// The minimizer agrees with brute force, comes out within the box with a held component exactly on
// its bound, satisfies the KKT conditions in sign, and does not depend on the start. The problems
// put from none to all of the components on a bound, and some take the method through freeing a
// bound it held.
TEST_CASE_TEMPLATE(
    "MinimizerTest", P, ::basjoo::math::pmr::Vector<float>, ::basjoo::math::pmr::Vector<double>,
    ::basjoo::math::pmr::Vector<long double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec2<long double>, ::basjoo::math::Vec3<float>,
    ::basjoo::math::Vec3<double>, ::basjoo::math::Vector<float, std::size_t, 4>,
    ::basjoo::math::Vector<double, std::size_t, 4>
) {
    using T = typename P::value_type;
    using solver_type = BoxQpSolver<P>;
    constexpr std::size_t n{ndims<P>()};
    const solver_type solver{Settings<T>{.max_iter = 4 * static_cast<int>(n) + 8}};
    Random random{20261209};
    std::array<std::size_t, n + 1> held_counts{};
    std::size_t num_freeing{0};
    for (std::size_t p{0}; p < 2000; ++p) {
        const auto [problem, start] = randomCase<P>(random);
        const auto [result, info] = solver.solve(problem, start);
        const P& x{result.prim_vars};
        CHECK_EQ(info.status_val, solver_type::kSolved);
        CHECK(problem.validate(x));
        CHECK_LE(relativeDistanceOf(x, bruteForceOf(problem)), minimizerTolerance<T>());

        // The multipliers, the gradient at x, vanish along a free component and point into the
        // box along a held one.
        const auto& objective{problem.objective_function()};
        const P gradient{objective.gradient(x)};
        std::size_t held{0};
        for (std::size_t i{0}; i < n; ++i) {
            const long double tolerance{
                minimizerTolerance<T>() *
                std::max(1.0L, std::abs(static_cast<long double>(objective.linearCoeff(i))))
            };
            if (x[i] == problem.lower_bounds()[i]) {
                CHECK_GE(gradient[i], -tolerance);
                ++held;
            } else if (x[i] == problem.upper_bounds()[i]) {
                CHECK_LE(gradient[i], tolerance);
                ++held;
            } else {
                CHECK_LE(std::abs(static_cast<long double>(gradient[i])), tolerance);
            }
        }
        ++held_counts.at(held);
        // One iteration ends without a block and every block holds a component, so more
        // iterations than that have freed one.
        num_freeing += static_cast<std::size_t>(info.iter > static_cast<int>(held) + 1);

        // From zero, clamped into the box, and from the default start.
        CHECK_LE(
            relativeDistanceOf(solver.solve(problem, filled<P>(0.0)).first.prim_vars, x),
            minimizerTolerance<T>()
        );
        CHECK_LE(
            relativeDistanceOf(solver.solve(problem).first.prim_vars, x), minimizerTolerance<T>()
        );
    }
    for (std::size_t held{0}; held <= n; ++held) {
        CHECK_GT(held_counts.at(held), 0);
    }
    CHECK_GT(num_freeing, 0);
}

TEST_CASE_TEMPLATE(
    "UnboundedTest", P, ::basjoo::math::pmr::Vector<double>, ::basjoo::math::Vec2<float>,
    ::basjoo::math::Vec2<double>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<double, std::size_t, 4>
) {
    // Without bounds the minimizer is the Newton step, -H^-1 c, in one iteration.
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};
    constexpr T kInf{std::numeric_limits<T>::infinity()};
    ::basjoo::math::QuadraticMdFunction<P> objective(n);
    for (std::size_t i{0}; i < n; ++i) {
        objective.updateQuadraticCoeff(i, i, 1.0);
        objective.updateLinearCoeff(i, -static_cast<double>(i + 1));
    }
    const BoxQpProblem<P> problem{objective, filled<P>(-kInf), filled<P>(kInf)};
    const auto [result, info] = BoxQpSolver<P>{Settings<T>{}}.solve(problem);
    CHECK_EQ(info.status_val, BoxQpSolver<P>::kSolved);
    CHECK_EQ(info.iter, 1);
    for (std::size_t i{0}; i < n; ++i) {
        CHECK_EQ(
            result.prim_vars[i], doctest::Approx(0.5 * static_cast<double>(i + 1)).epsilon(1.0E-6)
        );
    }
}

TEST_CASE_TEMPLATE(
    "StatusTest", P, ::basjoo::math::pmr::Vector<double>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vector<float, std::size_t, 4>
) {
    using T = typename P::value_type;
    constexpr std::size_t n{ndims<P>()};

    SUBCASE("NonConvex") {
        // A negative curvature along x_0: the first factor fails, the start comes back, in the
        // box.
        ::basjoo::math::QuadraticMdFunction<P> objective(n);
        for (std::size_t i{0}; i < n; ++i) {
            objective.updateQuadraticCoeff(i, i, i == 0 ? -1.0 : 1.0);
        }
        const BoxQpProblem<P> problem{objective, filled<P>(-1.0), filled<P>(1.0)};
        const auto [result, info] = BoxQpSolver<P>{Settings<T>{}}.solve(problem, filled<P>(0.5));
        CHECK_EQ(info.status_val, BoxQpSolver<P>::kNonConvex);
        CHECK_EQ(info.iter, 1);
        CHECK(problem.validate(result.prim_vars));
        for (std::size_t i{0}; i < n; ++i) {
            CHECK_EQ(result.prim_vars[i], static_cast<T>(0.5));
        }
    }
    SUBCASE("MaxIterReached") {
        // The unconstrained minimizer lies beyond every upper bound, so the first iteration
        // blocks and the cap of one ends the method inside the box.
        ::basjoo::math::QuadraticMdFunction<P> objective(n);
        for (std::size_t i{0}; i < n; ++i) {
            objective.updateQuadraticCoeff(i, i, 1.0);
            objective.updateLinearCoeff(i, -10.0);
        }
        const BoxQpProblem<P> problem{objective, filled<P>(-1.0), filled<P>(1.0)};
        const auto [result, info] = BoxQpSolver<P>{Settings<T>{.max_iter = 1}}.solve(problem);
        CHECK_EQ(info.status_val, BoxQpSolver<P>::kMaxIterReached);
        CHECK_EQ(info.iter, 1);
        CHECK(problem.validate(result.prim_vars));
        const auto [solved, solved_info] = BoxQpSolver<P>{Settings<T>{}}.solve(problem);
        CHECK_EQ(solved_info.status_val, BoxQpSolver<P>::kSolved);
        for (std::size_t i{0}; i < n; ++i) {
            CHECK_EQ(solved.prim_vars[i], static_cast<T>(1.0));
        }
    }
}

// With a fixed-size parameter and a null memory resource, solve() must not allocate; neither may a
// dynamic one with a memory resource that has room, as everything goes through it. Under MSVC's
// checked iterators a fixed-size one gets the arena too, for the proxies of its containers, and a
// dynamic one goes uncounted: some of its containers, the default prim_vars_0 of solve(problem)
// among them, take their proxies from the default resource.
TEST_CASE_TEMPLATE(
    "ZeroAllocationTest", P, ::basjoo::math::Vec2<float>, ::basjoo::math::Vec2<double>,
    ::basjoo::math::Vec3<float>, ::basjoo::math::Vec3<double>,
    ::basjoo::math::Vector<float, std::size_t, 4>, ::basjoo::math::Vector<double, std::size_t, 4>,
    ::basjoo::math::pmr::Vector<double>
) {
    using T = typename P::value_type;
    Random random{7};
    const auto [problem, start] = randomCase<P>(random);
    std::array<std::byte, 4096> buffer{};
    std::pmr::monotonic_buffer_resource arena{
        buffer.data(), buffer.size(), std::pmr::null_memory_resource()
    };
    const BoxQpSolver<P> solver{Settings<T>{
        .memory_resource =
            P::extents_type::static_extent(0) == std::dynamic_extent || kContainerProxies
                ? static_cast<std::pmr::memory_resource*>(&arena)
                : std::pmr::null_memory_resource()
    }};

    const std::size_t num_news{g_num_news};
    const auto [result, info] = solver.solve(problem, start);
    [[maybe_unused]] const auto [result_0, info_0] = solver.solve(problem);
    if constexpr (P::extents_type::static_extent(0) != std::dynamic_extent || !kContainerProxies) {
        CHECK_EQ(g_num_news, num_news);
    }
    CHECK_EQ(info.status_val, BoxQpSolver<P>::kSolved);
    CHECK_LE(relativeDistanceOf(result.prim_vars, bruteForceOf(problem)), minimizerTolerance<T>());
}

} // namespace basjoo::cvxopm

/**
 * @file concepts.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-11-15
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

#include <complex>
#include <concepts>
#include <cstddef>
#include <type_traits>

namespace basjoo::math {

// Derived is, or publicly and unambiguously derives from, a specialization of Base.
template <class Derived, template <typename...> class Base>
concept derivedFromTemplate =
    requires(Derived* derived) { []<typename... Ts>(const volatile Base<Ts...>*) {}(derived); };

// A deduced forwarding-reference type whose argument may be recycled: a non-const rvalue.
template <typename T>
concept Reusable = !std::is_lvalue_reference_v<T> && !std::is_const_v<std::remove_reference_t<T>>;

template <typename T>
concept Allocatory = requires(T a, typename T::value_type* p, std::size_t n, const T& ca) {
    { a.allocate(n) } -> std::same_as<typename T::value_type*>;
    { a.deallocate(p, n) };

    { a == ca } -> std::convertible_to<bool>;
    { a != ca } -> std::convertible_to<bool>;
};

template <typename T>
concept Arithmetic = std::is_arithmetic_v<std::remove_cvref_t<T>>;

// std::complex<F> with a floating-point F, the only instantiations the standard specifies. Matched
// structurally rather than by probing operators: an operator probe resolves overloads, which may
// pick up operator templates constrained on ScalarArithmetic and recurse into this concept.
template <typename T>
concept ComplexArithmetic =
    std::floating_point<typename std::remove_cvref_t<T>::value_type> &&
    std::same_as<std::remove_cvref_t<T>, std::complex<typename std::remove_cvref_t<T>::value_type>>;

template <typename T>
concept ScalarArithmetic = Arithmetic<T> || ComplexArithmetic<T>;

// Dense, contiguously stored vector of rank one: size() slots of storage at data(), the first
// extent(0) of them its elements (Vec3 pads a fourth, kept zero), closed under addition, negation
// and scaling. The rank keeps it apart from MatArithmetic, whose matrices offer size(), data() and
// a linear operator[] as well.
template <typename T>
concept VecArithmetic = (
    ScalarArithmetic<typename std::remove_cvref_t<T>::value_type> &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::rank_type r) {
        { std::remove_cvref_t<T>::rank() } -> std::same_as<typename std::remove_cvref_t<T>::rank_type>;
        { a.extent(r) } -> std::same_as<typename std::remove_cvref_t<T>::index_type>;
        { a.size() } -> std::same_as<typename std::remove_cvref_t<T>::size_type>;
        { a.data() } -> std::same_as<typename std::remove_cvref_t<T>::value_type*>;
    } &&

    (std::remove_cvref_t<T>::rank() == 1) &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::index_type i) {
        { a[i] } -> std::same_as<typename std::remove_cvref_t<T>::value_type&>;
    } &&

    requires(std::remove_cvref_t<T> a, std::remove_cvref_t<T> b) {
        { a + b } -> std::same_as<std::remove_cvref_t<T>>;
        { a - b } -> std::same_as<std::remove_cvref_t<T>>;
        { -a } -> std::same_as<std::remove_cvref_t<T>>;
        { a += b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a -= b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a == b } -> std::convertible_to<bool>;
    } &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::value_type b) {
        { a * b } -> std::same_as<std::remove_cvref_t<T>>;
        { b * a } -> std::same_as<std::remove_cvref_t<T>>;
        { a / b } -> std::same_as<std::remove_cvref_t<T>>;
        { a *= b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a /= b } -> std::same_as<std::remove_cvref_t<T>&>;
    }
);

// Dense, contiguously stored matrix of rank two with the arithmetic of VecArithmetic.
template <typename T>
concept MatArithmetic = (
    ScalarArithmetic<typename std::remove_cvref_t<T>::value_type> &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::rank_type r) {
        { std::remove_cvref_t<T>::rank() } -> std::same_as<typename std::remove_cvref_t<T>::rank_type>;
        { a.extent(r) } -> std::same_as<typename std::remove_cvref_t<T>::index_type>;
        { a.stride(r) } -> std::same_as<typename std::remove_cvref_t<T>::index_type>;
        { a.nrows() } -> std::same_as<typename std::remove_cvref_t<T>::index_type>;
        { a.ncols() } -> std::same_as<typename std::remove_cvref_t<T>::index_type>;
        { a.size() } -> std::same_as<typename std::remove_cvref_t<T>::size_type>;
        { a.data() } -> std::same_as<typename std::remove_cvref_t<T>::value_type*>;
    } &&

    (std::remove_cvref_t<T>::rank() == 2) &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::index_type i, typename std::remove_cvref_t<T>::index_type j) {
        { a[i] } -> std::same_as<typename std::remove_cvref_t<T>::value_type&>;
        { a[i, j] } -> std::same_as<typename std::remove_cvref_t<T>::value_type&>;
    } &&

    requires(std::remove_cvref_t<T> a, std::remove_cvref_t<T> b) {
        { a + b } -> std::same_as<std::remove_cvref_t<T>>;
        { a - b } -> std::same_as<std::remove_cvref_t<T>>;
        { -a } -> std::same_as<std::remove_cvref_t<T>>;
        { a += b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a -= b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a == b } -> std::convertible_to<bool>;
    } &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::value_type b) {
        { a * b } -> std::same_as<std::remove_cvref_t<T>>;
        { b * a } -> std::same_as<std::remove_cvref_t<T>>;
        { a / b } -> std::same_as<std::remove_cvref_t<T>>;
        { a *= b } -> std::same_as<std::remove_cvref_t<T>&>;
        { a /= b } -> std::same_as<std::remove_cvref_t<T>&>;
    }
);

template <typename T>
concept SparseMatArithmetic = (
    requires(std::remove_cvref_t<T> a) {
        { a.compress() } -> std::same_as<void>;
        { a.nrows() } -> std::same_as<typename std::remove_cvref_t<T>::size_type>;
        { a.ncols() } -> std::same_as<typename std::remove_cvref_t<T>::size_type>;
        { a.nnzs() } -> std::same_as<typename std::remove_cvref_t<T>::size_type>;
    } &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::size_type i, typename std::remove_cvref_t<T>::size_type j) {
        { a[i, j] } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
        { a.coeff(i, j) } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
        { a.eraseCoeff(i, j) } -> std::same_as<void>;
    } &&

    requires(std::remove_cvref_t<T> a, typename std::remove_cvref_t<T>::size_type i, typename std::remove_cvref_t<T>::size_type j, typename std::remove_cvref_t<T>::const_reference val) {
        { a.updateCoeff(i, j, val) } -> std::same_as<void>;
    }
);

template <typename T>
concept GeneralArithmetic = ScalarArithmetic<T> || VecArithmetic<T> || MatArithmetic<T>;

// A right-hand side b of A x = b that a decomposition of the matrix type M overwrites with x:
// - a dense vector of M's scalars;
// - a dense matrix of M's scalars, whose columns are solved for one by one; it shares the layout of
//   M when M has one;
// - a contiguous container that owns its elements, one per row: scalars, or vectors such as Vec2d,
//   which M's scalars multiply and divide. The const data() of a view points to mutable elements,
//   which rules it out: a decomposition solves in its own copy of b, and a copied view aliases.
template <typename T, typename M>
concept MatSolveRhs = (
    (VecArithmetic<T> || (
        MatArithmetic<T> && (
            !requires { typename std::remove_cvref_t<M>::layout_type; } ||
            std::same_as<typename std::remove_cvref_t<T>::layout_type, typename std::remove_cvref_t<M>::layout_type>
        )
    )) &&

    std::same_as<typename std::remove_cvref_t<T>::value_type, typename std::remove_cvref_t<M>::value_type>
) || (
    !VecArithmetic<T> && !MatArithmetic<T> &&

    std::default_initializable<typename std::remove_cvref_t<T>::value_type> &&

    requires(std::remove_cvref_t<T> a, const std::remove_cvref_t<T> b, std::size_t i) {
        { a.size() } -> std::convertible_to<std::size_t>;
        { a.data() } -> std::same_as<typename std::remove_cvref_t<T>::value_type*>;
        { b.data() } -> std::same_as<const typename std::remove_cvref_t<T>::value_type*>;
        { a[i] } -> std::same_as<typename std::remove_cvref_t<T>::value_type&>;
    } &&

    requires(const typename std::remove_cvref_t<T>::value_type a, const typename std::remove_cvref_t<T>::value_type b, const typename std::remove_cvref_t<M>::value_type c) {
        { a + b } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
        { a - b } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
        { c * a } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
        { a / c } -> std::same_as<typename std::remove_cvref_t<T>::value_type>;
    }
);

} // namespace basjoo::math

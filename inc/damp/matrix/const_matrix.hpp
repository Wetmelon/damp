// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/matrix/matrix.hpp"

/**
 * @file const_matrix.hpp
 * @brief Holds a matrix known at compile time, whose product with a vector has no term for a 0 and no multiply for a 1.
 *
 * Use a `ConstMatrix` for a matrix you know when you compile, in a tick you write yourself. A
 * `constexpr` design's `Law` stores its own matrices this way.
 */

#include "damp/backend.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {

namespace detail {

/** @brief The store that a damp::ConstMatrix is, of the matrix @p M: a user's by the name that holds its entries (named), and one of a design's Law by its own name. */
template<const auto& M>
using ConstMatrix = PatternMatrix<pattern_of<M>, typename damp::remove_cvref_t<decltype(M)>::value_type, ConstantValues<constant_values<M>>>;

} // namespace detail

/**
 * @brief Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1.
 *
 * Use it in a tick you write, in place of a `Matrix` member that never changes: a fixed
 * transform, a mixer, or a model. It reads the same, `A * x`, costs no RAM, and the compiler sees
 * every coefficient: a 0 is no code, and a 1 needs no multiply. Only exact zeros and ones go; an
 * entry of 1e-20 from a matrix exponential is a term like any other. @p M is a `Matrix` with static
 * storage, usable in constant expressions, and every entry of it finite.
 *
 * It is the store a `constexpr` design's `Law<kRes, T>` holds its matrices in: a `PatternMatrix`
 * on the pattern of M's zeros and ones, its other entries constants of the type. So it multiplies
 * a `ColVec` or a `Matrix`, and goes wherever a `PatternMatrix` does: `quadratic_form(F, P)`, or a
 * filter's `eskf.predict(F, dt)` and `kf.update(y, C, R)`, with @p M in the filter's scalar. `dense()` gives the dense matrix, and a
 * matrix whose numbers change at run time on a fixed shape is a `PatternMatrix` with members.
 *
 * @code
 * static constexpr Matrix kA{{1.0f, 0.5f, 0.0f}, {0.0f, 0.0f, 1.0f}};
 * const ConstMatrix<kA> A;
 * const auto y = A * x; // y₀ = x₀ + 0.5·x₁, y₁ = x₂: one multiply
 * @endcode
 *
 * @tparam M The matrix
 */
template<const auto& M>
using ConstMatrix = detail::ConstMatrix<detail::named<M>()>;

} // namespace damp

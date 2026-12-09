// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file operating_point.hpp
 * @brief OperatingPoint{.x, .u, .y}: a state, an input and an output at one point of a model
 *
 * The point a nonlinear model is linearized about (design::linearize), the one a trim finds
 * (design::trim), and the setpoint and bias a relay test oscillates about (design::relay_test).
 * Each field is a column, its size and the scalar deduced from what is given, and a field left out
 * is not given: `OperatingPoint{.x = {0.5, 0.0}}` gives x and no u or y.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @brief A state x, an input u and an output y at one point of a model: the point a model is
 *        linearized or trimmed about, and the option of the designs that take one
 *
 * @code
 * const auto lin = design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}});
 * const auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * const auto test = design::relay_test({.amplitude = 1.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}});
 * const auto there = design::linearize(pendulum, design::OperatingPoint{.x = x0, .u = u0}); // ColVecs in hand
 * @endcode
 *
 * The sizes and the scalar come from what is given, `.x = {θ, ω}` two states, as
 * `StateSpace{.A, .B, .C}` takes them: braces, or ColVecs already sized. A field not given has
 * size 0, and a design that needs it reads it from the model (design::linearize at the origin) or
 * says at compile time that it is missing.
 *
 * The guides match by position, as StateSpace's do, so the fields not given are the last ones,
 * `{.x}` or `{.x, .u}`; one left out ahead of a given one is written `{}`:
 * `OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}}`, a relay test's loop with no state. Written
 * without it, `{.u = …, .y = …}` reads as x and u and does not compile. The scalar is the first
 * given field's, a double for integer entries as in a Matrix literal, and the others are converted
 * to it; the fields are all braces or all ColVecs.
 *
 * On a design whose plant is a StateSpace (design::state_feedback, mpc, kalman, observer, mhe and
 * the model inverses) the option is the point the model is about, its fields left out filled: x
 * and u zero, y the model's C·x + D·u there. A linearization as the plant carries its own point,
 * and the option beside one does not compile.
 *
 * A law or a filter designed about a point takes and returns absolute values and works in
 * deviations from the point inside: each tick it subtracts the point from a reading once, keeps
 * its state as a deviation, and adds the point back to the command and to an estimate read out.
 * So the point costs no precision beyond the reading's own: a float reading near y_op already
 * carries half an ulp of y_op, and the subtraction adds at most half an ulp of the difference,
 * nothing when the reading is within a factor of two of the point. A point large against the
 * resolution the loop needs is the float reading's limit, not the law's: docs/known_limitations.md,
 * "A large operating point in float", gives it and its remedy.
 *
 * Such a law holds the point as a rest point: at x with u it commands u, and its filter predicts
 * no motion there. Given as an option beside a StateSpace, the point is a statement by the caller
 * that the StateSpace is the model of the deviations about it, and no design can check that: there
 * is no nonlinear model to ask. A linearization as the plant carries its own point and the
 * model's ẋ there (LinearizationResult::drift), and a design refuses one that is not at rest
 * (DesignStatus::not_at_rest).
 *
 * It is a design option, in design:: with the others, and a design's result holds it
 * (LinearizationResult::operating_point, TrimResult::operating_point,
 * RelayTestResult::operating_point), where the firmware reads it.
 *
 * @tparam NX States given (0: none)
 * @tparam NU Inputs given (0: none)
 * @tparam NY Outputs given (0: none)
 * @tparam T  Scalar type (float or double)
 */
template<size_t NX = 0, size_t NU = 0, size_t NY = 0, typename T = double>
    requires damp::is_floating_point_v<T>
struct OperatingPoint {
    using option_kind = kind::OperatingPoint; ///< Its kind of design option
    using scalar = T;                         ///< The scalar of x, u and y

    static constexpr size_t states = NX;  ///< States given (0: none)
    static constexpr size_t inputs = NU;  ///< Inputs given (0: none)
    static constexpr size_t outputs = NY; ///< Outputs given (0: none)

    ColVec<NX, T> x{}; ///< The state
    ColVec<NU, T> u{}; ///< The input
    ColVec<NY, T> y{}; ///< The output

    /** @brief The same point in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr OperatingPoint<NX, NU, NY, U> as() const {
        return OperatingPoint<NX, NU, NY, U>{x.template as<U>(), u.template as<U>(), y.template as<U>()};
    }
};

} // namespace design

namespace detail {

/**
 * @brief A field of an OperatingPoint left out ahead of one given, written `{}`:
 *        `OperatingPoint{.x = {}, .u = {…}}`
 *
 * It converts to the field's empty column: g++ 11 initializes the field from the guide's argument
 * as it converted it, where later g++ and clang initialize it from the `{}` written.
 */
struct NotGiven {
    /** @brief The empty column of the field left out. */
    template<typename T>
    constexpr operator ColVec<0, T>() const { // NOLINT(google-explicit-constructor): the field's `{}`
        return ColVec<0, T>{};
    }
};

/** @brief Whether every entry of @p point is finite: a design refuses one that is not, and a law's set_operating_point. */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool point_finite(const design::OperatingPoint<NX, NU, NY, T>& point) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    return mat::all_of(point.x, finite) && mat::all_of(point.u, finite) && mat::all_of(point.y, finite);
}

} // namespace detail

/** @brief A field left out, under the designs' own detail: OperatingPoint's deduction guides read it. */
namespace design::detail {

using ::damp::detail::NotGiven;

} // namespace design::detail

namespace design {

// From braces: `OperatingPoint{.x = {…}, .u = {…}}`. A braced list deduces the bound of a C array,
// not the size of a ColVec, so each guide takes its fields as `const S (&)[N]`, by position, one
// guide per list of fields in use (StateSpace's guides). The first field given gives the scalar.

/** @brief Sizes and scalar from the braces: x. */
template<size_t NX, typename SX>
OperatingPoint(const SX (&)[NX]) -> OperatingPoint<NX, 0, 0, detail::literal_scalar_t<SX>>;

/** @brief Sizes and scalar from the braces: x and u. */
template<size_t NX, size_t NU, typename SX, typename SU>
OperatingPoint(const SX (&)[NX], const SU (&)[NU]) -> OperatingPoint<NX, NU, 0, detail::literal_scalar_t<SX>>;

/** @brief Sizes and scalar from the braces: x, u and y. */
template<size_t NX, size_t NU, size_t NY, typename SX, typename SU, typename SY>
OperatingPoint(const SX (&)[NX], const SU (&)[NU], const SY (&)[NY]) -> OperatingPoint<NX, NU, NY, detail::literal_scalar_t<SX>>;

/** @brief Sizes and scalar from the braces: u, with `.x = {}`. */
template<size_t NU, typename SU>
OperatingPoint(detail::NotGiven, const SU (&)[NU]) -> OperatingPoint<0, NU, 0, detail::literal_scalar_t<SU>>;

/** @brief Sizes and scalar from the braces: u and y, with `.x = {}` (a relay test's loop). */
template<size_t NU, size_t NY, typename SU, typename SY>
OperatingPoint(detail::NotGiven, const SU (&)[NU], const SY (&)[NY]) -> OperatingPoint<0, NU, NY, detail::literal_scalar_t<SU>>;

/** @brief Sizes and scalar from the braces: y, with `.x = {}, .u = {}` (a trim's targets). */
template<size_t NY, typename SY>
OperatingPoint(detail::NotGiven, detail::NotGiven, const SY (&)[NY]) -> OperatingPoint<0, 0, NY, detail::literal_scalar_t<SY>>;

/** @brief Sizes and scalar from the braces: x and y, with `.u = {}`. */
template<size_t NX, size_t NY, typename SX, typename SY>
OperatingPoint(const SX (&)[NX], detail::NotGiven, const SY (&)[NY]) -> OperatingPoint<NX, 0, NY, detail::literal_scalar_t<SX>>;

// From ColVecs already sized: `OperatingPoint{.x = x0, .u = u0}`. A user-declared guide switches
// off the implicit aggregate deduction, so these restate it for the fields in use.

/** @brief Sizes and scalar from ColVecs: x. */
template<size_t NX, typename T>
OperatingPoint(Matrix<NX, 1, T>) -> OperatingPoint<NX, 0, 0, T>;

/** @brief Sizes and scalar from ColVecs: x and u. */
template<size_t NX, size_t NU, typename T>
OperatingPoint(Matrix<NX, 1, T>, Matrix<NU, 1, T>) -> OperatingPoint<NX, NU, 0, T>;

/** @brief Sizes and scalar from ColVecs: x, u and y. */
template<size_t NX, size_t NU, size_t NY, typename T>
OperatingPoint(Matrix<NX, 1, T>, Matrix<NU, 1, T>, Matrix<NY, 1, T>) -> OperatingPoint<NX, NU, NY, T>;

/** @brief Sizes and scalar from ColVecs: u, with `.x = {}`. */
template<size_t NU, typename T>
OperatingPoint(detail::NotGiven, Matrix<NU, 1, T>) -> OperatingPoint<0, NU, 0, T>;

/** @brief Sizes and scalar from ColVecs: u and y, with `.x = {}`. */
template<size_t NU, size_t NY, typename T>
OperatingPoint(detail::NotGiven, Matrix<NU, 1, T>, Matrix<NY, 1, T>) -> OperatingPoint<0, NU, NY, T>;

/** @brief Sizes and scalar from ColVecs: y, with `.x = {}, .u = {}`. */
template<size_t NY, typename T>
OperatingPoint(detail::NotGiven, detail::NotGiven, Matrix<NY, 1, T>) -> OperatingPoint<0, 0, NY, T>;

/** @brief Sizes and scalar from ColVecs: x and y, with `.u = {}`. */
template<size_t NX, size_t NY, typename T>
OperatingPoint(Matrix<NX, 1, T>, detail::NotGiven, Matrix<NY, 1, T>) -> OperatingPoint<NX, 0, NY, T>;

} // namespace design

} // namespace damp

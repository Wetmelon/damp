// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file operating_point.hpp
 * @brief OperatingPoint{.x, .u, .y}: a state, an input, and an output at one point of a model
 *
 * The point a nonlinear model is linearized about (design::linearize), the one a trim finds
 * (design::trim), and the setpoint and bias a relay test oscillates about (design::relay_test).
 * Each field is a column, its size and the scalar deduced from what is given, and a field left out
 * is not given: `OperatingPoint{.x = {0.5, 0.0}}` gives x and no u or y.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {

/**
 * @brief Gives the state x, input u, and output y that a model is linearized or trimmed about, or
 *        that a design's deviation model is about.
 *
 * @code
 * // pendulum: a PlantModel, x = [angle, rate], u = torque, y = angle; kTs: a relay test's period
 * const auto lin = design::linearize(pendulum, design::OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}});
 * const auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * const auto test = design::relay_test({.amplitude = 1.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}});
 * const auto there = design::linearize(pendulum, design::OperatingPoint{.x = x0, .u = u0}); // ColVecs in hand
 * @endcode
 *
 * The sizes and the scalar type come from the brace lists or `ColVec`s you give, as a
 * `StateSpace`'s do. A field left out has size 0. A design that needs it either fills it in
 * (`design::linearize` takes 0) or says at compile time that it is missing.
 *
 * Fields are matched by position, so leave out only the last ones: `{.x}` or `{.x, .u}`. Write
 * `{}` for a field you skip before one you give, as in
 * `OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}}` for a relay test, whose loop has no state.
 * Without the `.x = {}`, `{.u = ..., .y = ...}` is read as x and u and does not compile. The scalar
 * type is that of the first field given (`double` for integers), and the other fields are converted
 * to it. The fields are either all brace lists or all `ColVec`s.
 *
 * On a design whose plant is a `StateSpace` (`state_feedback`, `mpc`, `kalman`, `observer`, `mhe`,
 * and the model inverses), the option is the point that the model is about. There, `x` and `u` left
 * out are 0, and `y` left out is the model's `C·x + D·u`. A linearization as the plant carries its
 * own point, and the option beside one does not compile.
 *
 * A law or a filter designed about a point takes and returns absolute values, and works in
 * deviations from the point inside. Each tick subtracts the point from a reading once, keeps the
 * state as a deviation, and adds the point back to the command and to an estimate it returns. So
 * the point costs no precision beyond the reading's own: a `float` reading near `y_op` already
 * carries half an ulp of `y_op`. A point that is large against the resolution the loop needs is a
 * limit of the `float` reading, not of the law (see docs/known_limitations.md, "A large operating
 * point in float", for the remedy).
 *
 * @code
 * // A DC motor's speed held about 1000 rad/s, where 100 V holds it: the model is the deviation's
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace speed{.A = Matrix{{-20.0}}, .B = Matrix{{200.0}}, .C = Matrix{{1.0}}};
 * static constexpr auto kLqi = design::state_feedback(speed, kTs, design::LQRCost{.Q = 1.0, .R = 0.1},
 *                                                     design::IntegralAction{.Q = 100.0},
 *                                                     design::OperatingPoint{.x = {1000.0}, .u = {100.0}},
 *                                                     design::ActuatorLimits{.lower = {0.0}, .upper = {120.0}});
 * static constinit Law<kLqi, float>::Tunable law;
 * float speed_tick(float w_ref, float w) {
 *     return law.step(w_ref, ColVec{w}); // rad/s in, volts out, inside [0, 120] V
 * }
 * bool faster() { // at run time, the point a redesign moved to
 *     return law.set_operating_point(design::OperatingPoint{.x = {1500.0f}, .u = {150.0f}, .y = {1500.0f}});
 * }
 * @endcode
 *
 * At run time, `set_operating_point(op)` moves a law or a filter to another point of the same plant,
 * with `.x` and `.u` left out 0, and `.y` given where the runtime reads it (a filter's readings,
 * `y_ref` in y's units, output limits). The estimate and the limits stay where they are, and a
 * point with an entry that is not finite is refused (false, nothing changed).
 *
 * The law holds the point as a rest point: at `x_op` it commands `u_op`, and its filter predicts no
 * motion there. With a `StateSpace`, you state that the model is that of the deviations about this
 * point. No design can check it, because there is no nonlinear model to ask. A linearization
 * carries the model's ẋ at its point, and a design refuses one that is not at rest with
 * `DesignStatus::not_at_rest`.
 *
 * The results of `linearize`, `trim`, and `relay_test` hold their point in `operating_point`.
 *
 * A sampled simulation (`sim::simulate_sampled` and its siblings) reads `.u` alone: the input the
 * plant holds until the first command arrives, 0 when the option is left out. Pass the point the
 * law's design took, and a SIL that starts there with an `InputDelay` starts at rest.
 *
 * @tparam NX State dimension (0 if omitted)
 * @tparam NU Input dimension (0 if omitted)
 * @tparam NY Output dimension (0 if omitted)
 * @tparam T  Scalar type (`float` or `double`)
 */
template<size_t NX = 0, size_t NU = 0, size_t NY = 0, typename T = double>
    requires damp::is_floating_point_v<T>
struct OperatingPoint {
    using option_kind = kind::OperatingPoint; ///< Design option kind
    using scalar = T;                         ///< Scalar type of x, u, and y

    static constexpr size_t states = NX;  ///< State dimension (0 if omitted)
    static constexpr size_t inputs = NU;  ///< Input dimension (0 if omitted)
    static constexpr size_t outputs = NY; ///< Output dimension (0 if omitted)

    ColVec<NX, T> x{}; ///< State at the point, in x's units (left out: none given, which a design reads as 0)
    ColVec<NU, T> u{}; ///< Input at the point, in u's units (left out: none given, which a design reads as 0)
    ColVec<NY, T> y{}; ///< Output at the point, in y's units (left out: none given, which a design reads as C·x + D·u)

    /** @brief The same point in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr OperatingPoint<NX, NU, NY, U> as() const {
        return detail::convert<T, U>(*this);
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

/** @brief Whether a point of @p GU inputs and @p GY outputs is one a single-loop law takes: `.u` one entry, or none for 0, and `.y` one. */
template<size_t GU, size_t GY>
inline constexpr bool loop_point_fits = GU <= 1 && GY == 1;

} // namespace detail

/** @brief A field left out, which OperatingPoint's deduction guides read, and the size of a loop's point, under the designs' own detail. */
namespace design::detail {

using ::damp::detail::loop_point_fits;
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

/** @brief Sizes and scalar from the braces: x, u, and y. */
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

/** @brief Sizes and scalar from ColVecs: x, u, and y. */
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

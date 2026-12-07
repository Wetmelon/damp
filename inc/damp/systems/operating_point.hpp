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
#include "damp/matrix/matrix.hpp"

namespace damp {

/**
 * @brief A state x, an input u and an output y at one point of a model: the point a model is
 *        linearized or trimmed about, and the option of the designs that take one
 *
 * @code
 * const auto lin = design::linearize(pendulum, OperatingPoint{.x = {0.5, 0.0}, .u = {-4.7}});
 * const auto held = design::trim(pendulum, OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * const auto test = design::relay_test({.amplitude = 1.0}, kTs, OperatingPoint{.u = {0.25}, .y = {1.0}});
 * @endcode
 *
 * The sizes and the scalar come from the braces, `.x = {θ, ω}` two states, and a field left out
 * is not given: its size is 0, and a design that needs it reads it from the model (design::linearize
 * at the origin) or says at compile time that it is missing. The fields are written in their
 * order, x, u, y, and any may be left out. The entries of all three are of one type, a float or a
 * double; integers give double, as in a Matrix literal. From ColVecs already in hand, the sizes
 * come from them through operating_point(x0, u0) or operating_point(x0, u0, y0): a deduction
 * guide for that spelling would switch off the deduction from braces above, which C++20 forms
 * only for a class with none.
 *
 * It is a vocabulary type, in damp:: beside InputDelay and StateSpace: a design's result holds it
 * (LinearizationResult::operating_point, TrimResult::operating_point,
 * RelayTestResult::operating_point), and the firmware reads it there.
 *
 * This primary template is only the spelling the braces deduce from: every point is the partial
 * specialization below, whose fields are ColVecs.
 *
 * @tparam NX States given (0: none)
 * @tparam NU Inputs given (0: none)
 * @tparam NY Outputs given (0: none)
 * @tparam T  The entries' type as written (an integer reads as double)
 */
template<size_t NX = 0, size_t NU = 0, size_t NY = 0, typename T = double>
struct OperatingPoint {
    static_assert(damp::is_arithmetic_v<T>, "An operating point's entries are numbers: OperatingPoint{.x = {0.5, 0.0}, .u = {1.0}}.");
    T x[NX]{}; ///< The state, as written (deduction only)
    T u[NU]{}; ///< The input, as written (deduction only)
    T y[NY]{}; ///< The output, as written (deduction only)
};

/**
 * @brief An operating point's storage: x, u and y as ColVecs in the scalar of its entries
 *
 * @tparam NX States given (0: none)
 * @tparam NU Inputs given (0: none)
 * @tparam NY Outputs given (0: none)
 * @tparam T  The entries' type as written (an integer reads as double: @ref scalar)
 */
template<size_t NX, size_t NU, size_t NY, typename T>
    requires damp::is_arithmetic_v<T>
struct OperatingPoint<NX, NU, NY, T> {
    using option_kind = design::kind::OperatingPoint; ///< Its kind of design option
    using scalar = detail::literal_scalar_t<T>;       ///< The scalar of x, u and y: T, or double for an integer

    static constexpr size_t states = NX;  ///< States given (0: none)
    static constexpr size_t inputs = NU;  ///< Inputs given (0: none)
    static constexpr size_t outputs = NY; ///< Outputs given (0: none)

    ColVec<NX, scalar> x{}; ///< The state
    ColVec<NU, scalar> u{}; ///< The input
    ColVec<NY, scalar> y{}; ///< The output

    /** @brief The same point in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr OperatingPoint<NX, NU, NY, U> as() const {
        return OperatingPoint<NX, NU, NY, U>{x.template as<U>(), u.template as<U>(), y.template as<U>()};
    }
};

/**
 * @brief The point at the state @p x and the input @p u, its sizes and scalar from theirs: the
 *        spelling of a point from ColVecs already in hand, `operating_point(x0, u0)`
 */
template<size_t NX, size_t NU, typename T>
[[nodiscard]] constexpr OperatingPoint<NX, NU, 0, T> operating_point(const Matrix<NX, 1, T>& x, const Matrix<NU, 1, T>& u) {
    return OperatingPoint<NX, NU, 0, T>{.x = x, .u = u};
}

/** @brief The point at the state @p x, the input @p u and the output @p y, its sizes and scalar from theirs. */
template<size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr OperatingPoint<NX, NU, NY, T> operating_point(const Matrix<NX, 1, T>& x, const Matrix<NU, 1, T>& u, const Matrix<NY, 1, T>& y) {
    return OperatingPoint<NX, NU, NY, T>{.x = x, .u = u, .y = y};
}

} // namespace damp

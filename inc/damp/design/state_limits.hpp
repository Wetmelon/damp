// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_limits.hpp
 * @brief StateLimits, the limits on the states a QP design lists: a trailing option of
 *        design::mpc and design::mhe, soft by default in both; and Softness, how far a soft limit
 *        gives, in a StateLimits and an OutputLimits
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp::design {

/**
 * @struct Softness
 * @brief How readily the ends of an OutputLimits or a StateLimits give, the lower ones and the upper ones.
 *
 * One value per listed signal and end, in the signal's own units, from 0 up: 0 makes that end hard,
 * and left out it is 1. One slack @f$ \varepsilon \ge 0 @f$, shared by every soft end of the QP, moves
 * an end of softness V out by @f$ V \varepsilon @f$ at the cost @f$ \rho_\varepsilon \varepsilon^2 @f$, so a
 * violation v costs @f$ \rho_\varepsilon (v / V)^2 @f$: twice the softness, a quarter of the cost.
 *
 * The valid range is [0, ∞): every finite value from 0 up. A negative one, ±Inf or NaN is refused
 * (bad_weights).
 *
 * The useful range is a thousandth to ten times the signal's own range, upper − lower, whatever its
 * units, at the default slack weight of 10⁵:
 *
 * - below a thousandth the end is as good as hard, and in float a tick that starts past it can end
 *   Infeasible: give 0 for a hard end;
 * - the range itself is a good first value;
 * - past about a hundred times the range the end hardly holds.
 *
 * So the 1 of an end left out suits a signal whose range is between 0.1 and 1000. Give one to a
 * signal in other units (a speed in rpm), and to each of several in different units:
 *
 * @code
 * constexpr ColVec soft{2.0 * kSpeedMargin, 2.0 * kLean};
 * design::OutputLimits{.outputs = {1, 2}, .lower = {-kSpeedMargin, -kLean}, .upper = {kSpeedMargin, kLean}, .softness = {soft, soft}};
 * design::OutputLimits{.outputs = {0}, .lower = {0.0}, .upper = {1.0}, .softness = {.lower = {0.0}}}; // a hard floor, a soft ceiling
 * @endcode
 *
 * @note Compare with MATLAB®'s mpc object's MinECR and MaxECR, its equal concern for relaxation, which are over the signal's scale factor.
 */
template<size_t N, typename T = double>
struct Softness {
    ColVec<N, T> lower = Matrix<N, 1, T>::constant(T{1}); ///< Each lower end's [units of the signal], in [0, ∞): 0 makes it hard; left out, 1
    ColVec<N, T> upper = Matrix<N, 1, T>::constant(T{1}); ///< Each upper end's [units of the signal], in [0, ∞): 0 makes it hard; left out, 1

    /** @brief True when every value is in [0, ∞), so finite. */
    [[nodiscard]] constexpr bool valid() const {
        const auto in_range = [](T v) { return damp::finite_non_negative(v); };
        return mat::all_of(lower, in_range) && mat::all_of(upper, in_range);
    }

    /** @brief True when signal @p i has a hard end. */
    [[nodiscard]] constexpr bool hard(size_t i) const { return lower(i) == T{0} || upper(i) == T{0}; }

    /** @brief The same in scalar U. */
    template<typename U>
    [[nodiscard]] constexpr Softness<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct StateLimits
 * @brief Bounds the listed states, soft by default.
 *
 * lower and upper bound the NXC states of the design's model listed in states (a delayed model's
 * delay states come after the plant's states).
 * `StateLimits{.states = {2}, .lower = {-0.26}, .upper = {0.26}}` bounds state 2; states is an
 * array, so the limits take NXC from its list, and an end left out is unbounded. The QP carries
 * rows for the listed states alone, so a design without a StateLimits has none. It lists one state
 * at least: StateLimits<0> does not compile.
 *
 * Soft by default on every design that takes it (MATLAB®'s equal concern for
 * relaxation): one slack @f$ \varepsilon \ge 0 @f$, shared by every soft row of the QP, relaxes
 * each row to @f$ x_i \le \bar x_i + V_i\,\varepsilon @f$ at the cost
 * @f$ \rho_\varepsilon \varepsilon^2 @f$, so a violation v, in the state's own units, costs
 * @f$ \rho_\varepsilon (v / V_i)^2 @f$ whatever the distance between the limits.
 * @f$ V_i @f$ is the end's Softness, in [0, ∞): softness.lower(i) for the lower(i) rows and
 * softness.upper(i) for the upper(i) rows. A softness of 0 makes that end hard, and a larger one
 * relaxes it more readily relative to the others. @f$ \rho_\varepsilon @f$
 * is the design's slack penalty: MPCCost::slack_weight in design::mpc, 10⁵ by default, and 10⁵ in
 * design::mhe.
 *
 * A listed state left unbounded has its rows all the same, for set_limits to move at run time, in
 * the order of states. A design refuses an index past the model's states or listed twice, an end
 * NaN or ±Inf or a lower end above its upper one (invalid_parameter), and a negative or non-finite
 * softness (bad_weights).
 */
template<size_t NXC, typename T = double>
struct StateLimits {
    using option_kind = kind::StateLimits; ///< Its kind of design option
    static constexpr size_t listed = NXC;  ///< The states it bounds
    static_assert(NXC > 0, "StateLimits lists the states it bounds: .states = {i, ...}, at least one.");

    // An array, so bare braces give NXC.
    size_t           states[NXC]{};                                                        ///< The design's model's states it bounds, by index, each once
    ColVec<NXC, T>   lower = Matrix<NXC, 1, T>::constant(-damp::numeric_limits<T>::max()); ///< The lowest value of each listed state, soft by softness.lower [units of x]; left out, unbounded
    ColVec<NXC, T>   upper = Matrix<NXC, 1, T>::constant(damp::numeric_limits<T>::max());  ///< The highest value of each listed state, soft by softness.upper [units of x]; left out, unbounded
    Softness<NXC, T> softness{};                                                           ///< How readily each end gives [units of x], in [0, ∞) and best about the range upper − lower: 0 makes it hard; left out, 1
};

} // namespace damp::design

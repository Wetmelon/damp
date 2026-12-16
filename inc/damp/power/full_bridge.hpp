// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file full_bridge.hpp
 * @brief Single-phase full-bridge map (FullBridgeMap)
 *
 * Layer 3 only: average AC voltage command → two leg high-side duties.
 * Bipolar or unipolar switching is a timer setting (leg B complementary to leg A, or its own compare).
 *
 * @see HalfBridgeMap
 * @see CurrentStage
 * @see Holmes & Lipo, "Pulse Width Modulation for Power Converters" (2003), ch. 5
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief Single-phase full-bridge map: voltage command → two high-side duties (layer 3)
 *
 * @c duties[0] = leg A HS, @c duties[1] = leg B HS. Complementary LS on each
 * leg is hardware (dead-time elsewhere).
 *
 * The pole-to-pole average is @f$ v_{ab} = (d_a - d_b)\,V_{\mathrm{dc}} @f$, so
 * each leg carries half of the command.
 *
 * Each leg is clamped on its own:
 * @f[
 *   d_a = \mathrm{sat}\bigl(\tfrac12 + v^{\ast}/(2V_{\mathrm{dc}})\bigr),\quad
 *   d_b = \mathrm{sat}\bigl(\tfrac12 - v^{\ast}/(2V_{\mathrm{dc}})\bigr),
 * @f]
 * so @f$ d_b = 1 - d_a @f$ whenever neither clips. Bipolar or unipolar switching is chosen
 * in the timer, not in these numbers: leg B as the complementary output of leg A (bipolar),
 * or on its own compare with the same polarity (unipolar).
 *
 * When clipped, @c v_sat = (d_a − d_b)·V_dc from the realized duties.
 *
 * With no bus (V_dc ≤ 0 or not finite), duty limits that are not usable (@c valid), or a
 * non-finite command, both legs park at ½ and the output is flagged clipped with
 * @c v_sat = 0, so anti-windup sees that no voltage was applied.
 */
template<typename T = float>
struct FullBridgeMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 2; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< AC-side average voltage command for this PWM period [V]
    using Feedback = BridgeFeedback<T>;         ///< Period-average AC current and the bus (> 0)
    using Output = SwitchDuties<num_duties, T>; ///< [0] = leg A high side, [1] = leg B high side

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = T{1}}; ///< Each leg's duty limits; give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief Leg A's duty ½ + v/(2·V_dc) for a pole-to-pole command v (½ where V_dc is not finite and positive); leg B's is 1 less it. */
    [[nodiscard]] static constexpr T duty_ff(T v_dc, T v) {
        return detail::bridge_duty(v, damp::finite_positive(v_dc) ? static_cast<T>(0.5) / v_dc : T{0});
    }

    /** @brief AC voltage command → two clamped leg duties, clip flag and applied voltage */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        constexpr T kMid = static_cast<T>(0.5);
        const bool  has_bus = damp::finite_positive(fb.v_dc);
        const T     d_a = duty_ff(fb.v_dc, cmd.v);
        const auto  da = detail::limited_duty(d_a, duty_limits, has_bus, kMid);
        const auto  db = detail::limited_duty(T{1} - d_a, duty_limits, has_bus, kMid);
        const bool  clipped = da.clipped || db.clipped;
        return Output{
            .duties = ColVec<num_duties, T>{da.duty, db.duty},
            .clipped = clipped,
            .v_sat = clipped ? detail::finite_or_zero((da.duty - db.duty) * fb.v_dc) : T{0}, // v_ab = (d_a − d_b)·V_dc
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr FullBridgeMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<FullBridgeMap<float>>);

} // namespace damp::power

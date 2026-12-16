// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file half_bridge.hpp
 * @brief Single-phase half-bridge pole map (HalfBridgeMap)
 *
 * Layer 3 only: mid-referenced average voltage command → high-side duty.
 * Atomic AC pole for split-bus 1-phase, split-phase (M = 2), or multiphase
 * composition with CurrentStage.
 *
 * @f[
 *   d = \mathrm{sat}\bigl(\tfrac12 + v^{\ast}/V_{\mathrm{dc}}\bigr)
 * @f]
 *
 * @see FullBridgeMap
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
 * @brief Half-bridge pole map: voltage command → one high-side duty (layer 3)
 *
 * @c duties[0] is the high-side duty in [0, 1]; complementary low-side is
 * 1 − d in hardware (dead-time elsewhere). With no bus (V_dc ≤ 0) the duty
 * parks at ½ and the output is flagged clipped with @c v_sat = 0, so the
 * current stage's anti-windup sees that no voltage was applied.
 */
template<typename T = float>
struct HalfBridgeMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Pole-to-mid (or AC-side) average voltage command [V]
    using Feedback = BridgeFeedback<T>;         ///< Period-average leg current and the full bus, P to N (> 0)
    using Output = SwitchDuties<num_duties, T>; ///< High-side duty

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = T{1}}; ///< High-side duty's limits (a lower one for a bootstrap refresh); give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /**
     * @brief Mid-referenced duty: d = ½ + v/V_dc (½ where V_dc is not finite and positive)
     */
    [[nodiscard]] static constexpr T duty_ff(T v_dc, T v) {
        if (!damp::finite_positive(v_dc)) {
            return static_cast<T>(0.5);
        }
        return static_cast<T>(0.5) + (v / v_dc);
    }

    /**
     * @brief Voltage command → clamped high-side duty, clip flag and applied voltage
     *
     * No bus or invalid duty limits (see @c valid): duty ½ (zero average voltage), clipped, v_sat = 0.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        constexpr T kMid = static_cast<T>(0.5);
        const auto  d = detail::limited_duty(duty_ff(fb.v_dc, cmd.v), duty_limits, damp::finite_positive(fb.v_dc), kMid);
        return Output{
            .duties = ColVec<num_duties, T>{d.duty},
            .clipped = d.clipped,
            .v_sat = d.clipped ? detail::finite_or_zero((d.duty - kMid) * fb.v_dc) : T{0}, // v = (d − ½)·V_dc
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr HalfBridgeMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<HalfBridgeMap<float>>);

} // namespace damp::power

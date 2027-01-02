// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file half_bridge.hpp
 * @brief Turns the voltage of a half-bridge inverter, measured from the middle of its bus, into the duty of its high-side switch.
 *
 * The high side ties the output to the positive rail for d of the period, and the low side to the
 * negative one for the rest. From the middle of the bus the average is (d − ½)·V_dc, so the output
 * reaches ±V_dc/2.
 *
 * @see "Pulse Width Modulation for Power Converters: Principles and Practice" (Holmes & Lipo, 2003), ch. 3
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"  // IWYU pragma: export
#include "damp/power/dead_time.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief Turns the voltage of a half-bridge inverter into the duty of its high-side switch.
 *
 * It serves a load between the leg and the middle of a split bus: a single-phase inverter, each half
 * of a split-phase one, or one phase with its own current loop. The low side runs on the complement,
 * from the timer.
 *
 * @code
 * constexpr HalfBridgeMap<float> kLeg{.duty_limits = {.lower = 0.02f, .upper = 0.98f}};
 *
 * const float v = law.step(i_ref, i);                                // volts from the middle of the bus
 * const auto  out = kLeg.modulate({.v = v}, {.i = i, .v_dc = v_dc}); // out.duties[0] to the timer
 * law.back_calculate(out.v_sat);
 * @endcode
 *
 * A full bridge is a `BipolarHBridges<1>`: one command across both legs, and up to ±V_dc.
 */
template<typename T = float>
struct HalfBridgeMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Voltage of the leg from the middle of the bus
    using Output = SwitchDuties<num_duties, T>; ///< The high-side switch's duty

    /** @brief Holds the measurements the map reads. */
    struct Feedback {
        T i{};    ///< Current out of the leg [A], for the dead time
        T v_dc{}; ///< Voltage of the whole bus [V]
    };

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = T{1}}; ///< Limits of the duty, in [0, 1]: give both ends. An upper one below 1 refreshes a bootstrap supply
    DeadTime<T>  dead_time{};                               ///< Gate driver's dead time to correct for: off where left out

    /** @brief Returns whether the settings can be run: finite duty limits, 0 ≤ lower < upper ≤ 1, and a valid dead time. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits) && dead_time.valid(); }

    /**
     * @brief Returns the duty ½ + v/V_dc inside the limits, and the voltage it applies.
     *
     * The dead time's correction comes after the limits and stays inside them. `v_sat` leaves it out, as it
     * is what makes the leg apply that voltage.
     *
     * A bus that is not positive, limits that are not `valid()`, and a command that is not finite give the
     * duty ½, whose average is 0 V, and `clipped`.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        constexpr T kMid = static_cast<T>(0.5);
        const bool  has_bus = damp::finite_positive(fb.v_dc);
        const auto  d = detail::limited_duty(has_bus ? kMid + (cmd.v / fb.v_dc) : kMid, duty_limits, has_bus, kMid);
        T           duty = d.duty;
        if (dead_time.enabled() && has_bus && detail::duty_limits_valid(duty_limits)) {
            duty = duty_limits.saturate(detail::compensate_leg(duty, dead_time.leg_duties(ColVec<1, T>{fb.i})[0]));
        }
        return detail::switch_duties(ColVec<num_duties, T>{duty}, d.clipped, cmd.v, (d.duty - kMid) * fb.v_dc);
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr HalfBridgeMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<HalfBridgeMap<float>>);

} // namespace damp::power

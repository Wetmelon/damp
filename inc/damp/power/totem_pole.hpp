// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file totem_pole.hpp
 * @brief Turns the voltage across the inductor of a totem-pole power-factor corrector into the duties of its fast and its slow leg.
 *
 * The inductor runs from the line to the middle of a fast leg, which switches at the PWM frequency. The
 * neutral goes to the middle of a slow leg, which switches with the line: its low side is on for the
 * positive half-cycle and its high side for the negative one. So each half-cycle is a boost converter,
 * with no diode bridge in the current's way. The fast leg's two switches trade places at the crossing:
 * the low side is the boost's switch on the positive half-cycle, and the high side on the negative one.
 *
 * @see "Performance Evaluation of Bridgeless PFC Boost Rectifiers" (Huber, Jang & Jovanović, 2008),
 *      IEEE Trans. Power Electron. 23(3), for the topology
 * @see "Control Challenges in a Totem-Pole PFC" (Sun, 2017), Texas Instruments SLYT718, for the duties of
 *      each half-cycle and for the crossing
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/concepts.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief Turns the average voltage across a totem-pole corrector's inductor into the duties of both legs.
 *
 * Every quantity keeps its sign over the whole line cycle. The current loop in front sees one plant,
 * di/dt = v/L, through both half-cycles and the crossing, so its integral is not turned round there. Its
 * reference is i_ref = G·v_ac, with G = P/V_rms² for the power P that the bus voltage's loop commands. That
 * loop's plant is then 1/(C·V_dc·s) at every line voltage. The power pulses at twice the line's frequency and
 * the bus with it: a notch there, as a `design::MeasurementFilter`, keeps the ripple out of the current.
 *
 * @code
 * constexpr TotemPoleMap<float> kBridge{};
 *
 * const float v = law.step(g * v_ac, i); // volts across the inductor
 * const auto  out = kBridge.modulate({.v = v}, {.i = i, .v_ac = v_ac, .v_dc = v_dc, .positive = pll_positive});
 * law.back_calculate(out.v_sat);
 * @endcode
 *
 * At the crossing the fast leg's duty goes from one rail to the other while the slow leg commutates, and a
 * mismatch of the two puts the bus across the inductor. Turn all four switches off while the sign is
 * uncertain, and take `positive` from a PLL or from a comparator with hysteresis, never from one reading.
 * Keep the upper duty limit close to 1: until the line is above (1 − limit)·V_dc, nothing drives the current
 * up again.
 *
 * The dead time is not corrected. Its error, V_dc times the share of the period, holds its sign for a
 * half-cycle, and the current loop takes it out.
 *
 * A corrector behind a diode bridge is a `BoostMap` on the rectified voltage. Interleaved fast legs take the
 * same duty, on carriers shifted by a share of the period each.
 */
template<typename T = float>
struct TotemPoleMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 2; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Average voltage across the inductor, from the line to the fast leg
    using Output = SwitchDuties<num_duties, T>; ///< The high-side duties of the fast leg, [0], and of the slow leg, [1], which is 0 or 1. Each low side runs on the complement

    /** @brief Holds the measurements the map reads, each with its sign. */
    struct Feedback {
        T    i{};            ///< Inductor current, positive from the line into the fast leg [A]: the map does not read it, a current law does
        T    v_ac{};         ///< Line voltage, line to neutral [V]
        T    v_dc{};         ///< Voltage of the bus the corrector feeds [V]
        bool positive{true}; ///< Whether the line is in its positive half-cycle
    };

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Limits of the boost switch's duty, in [0, 1]: give both ends

    /** @brief Returns whether the duty limits can be run: finite, and 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /**
     * @brief Returns the duties that apply the command in the line's half-cycle, and the voltage they apply.
     *
     * The boost switch's duty is d = 1 ∓ (v_ac − v)/V_dc, minus on the positive half-cycle and plus on the
     * negative one. The fast leg's high side gets 1 − d on the positive half-cycle and d on the negative one.
     *
     * A bus that is not positive, limits that are not `valid()`, and a reading or a command that is not finite
     * give d = 0 and `clipped`. The other fast switch is then on for the whole period and ties the bus to the
     * line through L: turn both off on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const T    sign = fb.positive ? T{1} : T{-1};
        const auto boost = BoostMap<T>{.duty_limits = duty_limits}.modulate({.v = sign * cmd.v}, {.i = sign * fb.i, .v_in = sign * fb.v_ac, .v_out = fb.v_dc});
        const T    d = boost.duties[0];
        return {
            .duties = ColVec<num_duties, T>{fb.positive ? T{1} - d : d, fb.positive ? T{0} : T{1}},
            .clipped = boost.clipped,
            .v_sat = sign * boost.v_sat,
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr TotemPoleMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<TotemPoleMap<float>>);

} // namespace damp::power

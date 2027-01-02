// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file three_level.hpp
 * @brief Turns the voltages of three-level legs (NPC, T-type, or ANPC) into switch duties, and keeps the midpoint of their bus balanced.
 *
 * A three-level leg ties its output to the positive rail (P), to the midpoint of a split bus (O), or to
 * the negative rail (N). In a period it uses O and one rail, so a step is half the bus, and so is the
 * voltage its switches turn off.
 *
 * Two timer channels run a leg, each with its complement and its dead time. They are the same two for the
 * three topologies, which differ only in where the switches sit:
 *
 * | Switch | On in | Duty | NPC | T-type | ANPC |
 * | --- | --- | --- | --- | --- | --- |
 * | S1 | P | `duties[k]` | Outer, to the positive rail | Output to the positive rail | T1 |
 * | S2 | P and O | `duties[N + k]` | Inner, upper | The midpoint's switch, for the current out of the leg | T2 and T6 |
 * | S3 | O and N | The complement of S1 | Inner, lower | The midpoint's switch, for the current into the leg | T3 and T5 |
 * | S4 | N | The complement of S2 | Outer, to the negative rail | Output to the negative rail | T4 |
 *
 * T5 and T6 are the switches across an ANPC leg's upper and lower clamping diodes. Driven with T3 and T2,
 * both paths to the midpoint conduct in O, whatever the sign of the current, and in P and N each switch that
 * is off blocks half the bus. That is full-path clamping, which has the least loss of the usual schemes
 * where the switches are FETs. It does not move loss from one switch to another, as the schemes that
 * choose one path do.
 *
 * @see "A New Neutral-Point-Clamped PWM Inverter" (Nabae, Takahashi & Akagi, 1981), for the NPC leg
 * @see "Design and Implementation of a Highly Efficient Three-Level T-Type Converter for Low-Voltage
 *      Applications" (Schweizer & Kolar, 2013), for the T-type leg
 * @see "The Active NPC Converter and Its Loss-Balancing Control" (Brückner, Bernet & Güldner, 2005), for the
 *      ANPC leg and its other states
 * @see "New Modulation Scheme for Three-Level Active Neutral-Point-Clamped Converter With Loss and Stress
 *      Reduction" (Jiao & Lee, 2015), for the one O state with both paths on, and "SiC Cascode JFETs: A
 *      Comparative Analysis of Inverter Topologies and Modulation Techniques for Enhanced Efficiency"
 *      (onsemi AND90322), for its comparison with the others (PWM4)
 * @see "3L NPC, TNPC & ANPC Topology" (Semikron Danfoss AN 11-001), §4 and §7, for the allowed states and the
 *      order of switching
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"  // IWYU pragma: export
#include "damp/power/dead_time.hpp" // IWYU pragma: export

namespace damp::power {

/**
 * @brief Keeps the midpoint of a split bus at half its voltage, with an offset added to every leg's command.
 *
 * In O a leg draws its current out of the midpoint, and the two capacitors drift apart. A common offset on
 * all the legs moves time between O and a rail, and so that current, while the voltages between the legs
 * stay what they were.
 *
 * It is off where left out, and a `gain` of 2 suits most converters. What it is there for depends on the wiring:
 *
 * - On a three-phase converter with three wires, whose loops hold the voltages between the phases, the midpoint comes
 *   back slowly by itself while power flows out of the bus, and drifts slowly off while power flows in. A load on one half
 *   of the bus pushes it off for good. A gain of 0.6 was enough against these in simulations.
 * - Where a loop holds each leg's own voltage from the midpoint, as with the load's neutral wired there, each half of the
 *   bus feeds a constant power, and the half with less voltage is drained faster. While power flows out of the
 *   bus, the gain then has to exceed 0.8 to 1.35 times the peak phase voltage over V_dc/2, by the power factor, or the
 *   midpoint runs off to a rail. A gain of 2 exceeds it up to V_dc/√3.
 */
template<typename T = float>
struct NeutralPointBalance {
    T gain{};                           ///< Offset for each unit of the midpoint's error, both over V_dc/2: 0 turns it off
    T max_offset{static_cast<T>(0.15)}; ///< Largest offset, over V_dc/2

    /** @brief Returns whether the settings can be run: each finite, and none negative. */
    [[nodiscard]] constexpr bool valid() const { return damp::finite_non_negative(gain) && damp::finite_non_negative(max_offset); }

    /** @brief The same settings in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr NeutralPointBalance<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @brief The offset, over V_dc/2, that every leg adds to its command @p m to move the midpoint toward V_dc/2
 *
 * Averaged over a period the legs draw @f$ i_o = \sum_k (1 - |m_k|)\,i_k @f$ out of the midpoint, and
 * @f$ 2C\,\dot v_{mid} = -i_o @f$ for two equal capacitors. An offset m₀ changes that draw by
 * @f$ -m_0 S @f$, with the lever @f$ S = \sum_k \mathrm{sign}(m_k)\,i_k @f$. So
 * @f[
 *   m_0 = g\,e\,\frac{S}{\sum_k |i_k|}, \qquad e = \frac{V_{dc}/2 - v_{mid}}{V_{dc}/2},
 * @f]
 * moves the midpoint toward V_dc/2 for either sign of every current, and fades where the legs have no lever.
 * It is held inside @c max_offset and inside the headroom that keeps every leg in [−1, 1], so it never takes
 * voltage from a command that the bus can give.
 *
 * A leg alone has one lever, its own current, which turns round where the offset takes m through 0: the offset
 * stops there. Its headroom is the same both ways, so two such legs that carry a bridge's voltage, at m and −m,
 * add the same offset.
 *
 * @param m     Commands over V_dc/2
 * @param i     Currents out of the legs [A]
 * @param error The midpoint's error e
 * @param b     Gain and largest offset
 */
template<size_t N, typename T>
[[nodiscard]] constexpr T neutral_point_offset(const ColVec<N, T>& m, const ColVec<N, T>& i, T error, const NeutralPointBalance<T>& b) {
    if (!damp::finite_positive(b.gain) || !damp::finite_positive(b.max_offset)) {
        return T{0};
    }
    T lever{0};
    T i_sum{0};
    T highest = m[0];
    T lowest = m[0];
    for (size_t k = 0; k < N; ++k) {
        lever += static_cast<T>(damp::sgn(m[k])) * i[k];
        i_sum += damp::abs(i[k]);
        highest = damp::max(highest, m[k]);
        lowest = damp::min(lowest, m[k]);
    }
    const T raw = damp::finite_positive(i_sum) ? b.gain * error * (lever / i_sum) : T{0};
    if (!damp::isfinite(raw)) {
        return T{0};
    }
    T up = damp::clamp(T{1} - highest, T{0}, b.max_offset);
    T down = damp::clamp(T{1} + lowest, T{0}, b.max_offset);
    if constexpr (N == 1) {
        up = damp::min(damp::min(up, down), damp::abs(m[0]));
        down = up;
    }
    return damp::clamp(raw, -down, up);
}

} // namespace detail

/**
 * @brief Runs the PWM of N three-level legs on one split bus: NPC, T-type, or ANPC.
 *
 * One leg feeds a load that returns to the midpoint, two make a bridge at ±v/2, and three a three-phase
 * converter. Each command is a leg's voltage from the midpoint, up to ±V_dc/2. Three phases reach V_dc/√3
 * with the zero sequence of a `PWMScheme`, as a two-level inverter does:
 *
 * @code
 * constexpr ThreeLevelLegs<3, float> kInverter{.balance = {.gain = 2.0f}};
 *
 * const ColVec<3, float> v = inverse_clarke_transform(v_ab);
 * const float            v0 = modulation_zero_sequence(v, v_ab, v_dc, PWMScheme::SVPWM);
 * const auto             pwm = kInverter.modulate({v[0] + v0, v[1] + v0, v[2] + v0}, {.i = i_abc, .v_dc = v_dc, .v_mid = v_mid});
 * const auto             ccrs = pwm_center_aligned_ccrs(pwm.duties, kPeak); // S1 of a, b, and c, then S2 of each
 * const AlphaBeta<float> v_sat = clarke_transform(pwm.v_sat);               // for the current loops: v0 drops out
 * @endcode
 *
 * Compare both duties of a leg with one counter. The result is phase-disposition PWM, whose voltages
 * between the legs have the least distortion. A second counter that runs the other way gives phase
 * opposition instead.
 *
 * The output goes from P to N through O as long as a leg does not command the whole bus one way and the
 * whole bus the other way in the next period. Where a law can ask for that, hold its command a little
 * below V_dc/2.
 *
 * Balance the legs of one converter together, in one object. Three objects with a leg each would add three
 * different offsets, and the voltages between the legs would be wrong. The offset of a leg alone is a part
 * of its output voltage, which a current loop in front takes out again. What balances such a converter is a
 * small direct current, added to that loop's reference.
 *
 * A command is scaled by V_dc/2, not by the voltage of the half it uses, so with the midpoint off by 1 % a
 * leg's voltage is off by 1 % too, and the current loop corrects it.
 *
 * @tparam N Number of legs
 * @tparam T Scalar type
 */
template<size_t N, typename T = float>
struct ThreeLevelLegs {
    using scalar = T;                           ///< Scalar type
    static constexpr size_t num_duties = 2 * N; ///< Duty channels, two for each leg

    using Command = ColVec<N, T>; ///< Voltage of each leg from the midpoint [V]

    /** @brief Holds the legs' currents and the two voltages of the bus they share. */
    struct Feedback {
        ColVec<N, T> i{};     ///< Current out of each leg [A], for the balancing and the dead time
        T            v_dc{};  ///< Voltage of the whole bus, positive rail to negative rail [V]
        T            v_mid{}; ///< Voltage of the midpoint from the negative rail [V]
    };

    /** @brief Holds the duties, and what was applied. */
    struct Output {
        ColVec<num_duties, T> duties{};       ///< S1 of each leg, then S2 of each leg, in [0, 1]. S3 and S4 run on their complements
        bool                  clipped{false}; ///< True if a command was past ±V_dc/2, or the bus or a command cannot be used
        ColVec<N, T>          v_sat{};        ///< Voltage applied by each leg, without the balancing's offset [V]: the command, or ±V_dc/2 where it clipped
        T                     offset{};       ///< The balancing's offset on every leg, over V_dc/2
    };

    NeutralPointBalance<T> balance{};   ///< Balancing of the midpoint: off where left out
    DeadTime<T>            dead_time{}; ///< Gate driver's dead time to correct for: off where left out

    /** @brief Returns whether the settings can be run: a valid balance and a valid dead time. */
    [[nodiscard]] constexpr bool valid() const { return balance.valid() && dead_time.valid(); }

    /**
     * @brief Returns the duties that apply each leg's voltage.
     *
     * With m the command over V_dc/2, the offset included, S1 is on for max(m, 0) of the period and S2 for
     * min(1 + m, 1).
     *
     * A bus that is not positive and a command that is not finite put every leg in O, whose voltage is 0, with
     * `clipped`. A midpoint reading that is not finite turns the balancing off, and so does a current.
     */
    [[nodiscard]] constexpr Output modulate(const Command& v, const Feedback& fb) const {
        const T    half = fb.v_dc * static_cast<T>(0.5);
        const T    inv_half = damp::finite_positive(half) ? T{1} / half : T{0};
        Command    m = v * inv_half;
        const bool usable = damp::finite_positive(inv_half) && mat::all_of(m, [](T x) { return damp::isfinite(x); });
        if (!usable) {
            m = Command{};
        }

        const T    offset = detail::neutral_point_offset(m, fb.i, (half - fb.v_mid) * inv_half, balance);
        const auto blanking = dead_time.enabled() ? dead_time.leg_duties(fb.i) : ColVec<N, T>{};
        Output     out{.duties = {}, .clipped = !usable, .v_sat = {}, .offset = offset};
        for (size_t k = 0; k < N; ++k) {
            const T    raw = m[k] + offset;
            const T    level = damp::clamp(raw, T{-1}, T{1});
            const bool cut = detail::clamp_cut(level, raw);
            out.duties[k] = detail::compensate_leg(damp::max(level, T{0}), blanking[k]);
            out.duties[N + k] = detail::compensate_leg(damp::min(T{1} + level, T{1}), blanking[k]);
            out.clipped = out.clipped || cut;
            if (usable) {
                out.v_sat[k] = cut ? (level - offset) * half : v[k];
            }
        }
        return out;
    }

    /** @brief The same legs in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr ThreeLevelLegs<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(HardSwitchingConverter<ThreeLevelLegs<1, float>>);
static_assert(HardSwitchingConverter<ThreeLevelLegs<3, double>>);

} // namespace damp::power

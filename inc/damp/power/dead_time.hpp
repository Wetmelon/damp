// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file dead_time.hpp
 * @brief Corrects the duties of half-bridges for the voltage their dead time takes, from the sign of each current.
 *
 * Hardware inserts a blanking interval so the high- and low-side devices of a
 * half-bridge are never both on. During blanking both FETs/IGBTs are off and the
 * freewheel diode clamps the pole according to phase-current polarity. The mean
 * pole voltage therefore differs from the ideal duty × @f$ V_{dc} @f$ by a
 * current-signed volt-second error each PWM period.
 *
 * The correction adds the opposite error to the duties, so that the average voltage is the commanded one.
 *
 * Voltage-source stages compensate internally when given a @ref damp::power::DeadTime
 * (`ThreePhaseVSI::dead_time`, `BipolarHBridges::dead_time`): they already
 * receive the phase currents in their feedback.
 *
 * Two geometries are supported (DeadTimeBlanking):
 *
 * - Complementary (default) — what gate drivers and timer dead-time generators
 *   do: both turn-ons are delayed by @f$ T_d @f$. For @f$ i>0 @f$ the pole loses
 *   @f$ T_d @f$ at the rising edge; for @f$ i<0 @f$ it gains @f$ T_d @f$ at the
 *   falling edge (upper diode conducts), giving the bipolar average model
 *   @f$ \Delta v = -V_{dc}\,(T_d/T_s)\,\mathrm{sign}(i) @f$.
 * - DelayedTurnOn — software delayed-rise compares: only the high-side rising
 *   edge is delayed by @f$ T_d @f$; the low side turns on at the ideal falling
 *   edge. With @f$ i>0 @f$ the diode clamps the pole low during blanking, so
 *   the high pulse loses @f$ T_d @f$ each period and the average error is
 *   @f$ -V_{dc}\,T_d/T_s @f$. With @f$ i<0 @f$ the diode clamps high during
 *   the same window, so the ideal high is preserved (error ≈ 0).
 *
 * Compensation adds the opposite duty so the realized average tracks the
 * command (@ref damp::power::DeadTime::leg_duties). Near zero current the sign is
 * undefined (device voltage drop and measurement noise dominate), so the
 * correction ramps through zero over a current band (DeadTime::current_band).
 * The voltage-domain correction is its dual, @f$ \delta v = V_{dc}\,\delta d @f$
 * (e.g. for an observer's voltage). A duty already at a rail (DPWM clamp,
 * over-modulation) cannot take a correction that pushes it further out; that
 * part of the compensation is lost to the [0, 1] clamp.
 *
 * @note This is average volt-second compensation, not a device-physics SPICE
 *       model. It does not cancel instantaneous PWM ripple or IGBT/diode
 *       on-state drops (those need a separate resistance/Vce model).
 *
 * @see D. Leggate, R. J. Kerkman, "Pulse-based dead-time compensator for PWM
 *      voltage inverters," IEEE Trans. Ind. Electron., vol. 44, no. 2,
 *      pp. 191–197, Apr. 1997. doi:10.1109/41.564157
 * @see D. G. Holmes, T. A. Lipo, "Pulse Width Modulation for Power Converters:
 *      Principles and Practice," IEEE Press / Wiley, 2003, ch. 6.
 * @see modulation.hpp for the duties it corrects
 *
 * Example (FOC duty path):
 * @code
 * auto svm = modulation_duty_cycles(Vab_cmd, Vdc);
 * DeadTime<float> dt{.duration = Td, .pwm_frequency = 1.f / Ts, .current_band = 0.5f};
 * const ColVec<3, float> delta = dt.leg_duties(Iabc);
 * ColVec<3, float> duties = svm.duties;
 * for (size_t k = 0; k < 3; ++k) {
 *     duties[k] = damp::clamp(duties[k] + delta[k], 0.0f, 1.0f);
 * }
 * // → timer compares / CCR
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"

namespace damp::power {

namespace detail {
using ::damp::detail::invertible;         ///< The core's divisor test, named once in the power pack
using ::damp::detail::smooth_sign_scaled; ///< The core's smooth sign by a reciprocal band, named once in the power pack

/**
 * @brief Adds the dead-time increment to a leg's duty, inside [0, 1]. A leg parked on a rail
 * (DPWM clamp, over-modulation) does not switch, so it has no blanking error.
 */
template<typename T>
[[nodiscard]] constexpr T compensate_leg(T duty, T delta) {
    if (!(duty > T{0}) || !(duty < T{1})) {
        return duty;
    }
    return damp::clamp(duty + delta, T{0}, T{1});
}

} // namespace detail

/**
 * @brief Selects which edges the dead time delays.
 *
 * @see ::damp::power::DeadTime
 */
enum class DeadTimeBlanking : uint8_t {
    DelayedTurnOn, ///< High-side rising-edge delay only (software delayed-rise compares)
    Complementary, ///< Both turn-ons delayed (hardware dead-time) — bipolar sign(i) model; the default
};

/**
 * @brief Compensates the dead time of a gate driver, from its length, the PWM frequency, and the sign of each current.
 *
 * A @ref ThreePhaseVSI or a @ref BipolarHBridges "BipolarHBridges" given one adds the average
 * correction to each leg's duty, from the currents in its feedback, and one left at its
 * defaults is off. The ratio is @f$ r = T_d f_s @f$ (no division), clamped to [0, 1].
 *
 * Near the current zero-crossing the diode polarity is undefined (current
 * ripple, sensor noise). Instead of a hard sign or a deadband, the correction
 * uses @ref damp::smooth_sign over @c current_band: exact ±1 outside the band,
 * a C² odd ramp through zero inside it. Size the band to the current ripple
 * plus sense noise.
 *
 * @code
 * ThreePhaseVSI<float> vsi{
 *     .scheme    = PWMScheme::SVPWM,
 *     .dead_time = {.duration = 500e-9f, .pwm_frequency = 20e3f, .current_band = 0.3f},
 * };
 * @endcode
 *
 * @see Leggate & Kerkman, IEEE TIE 1997; Holmes & Lipo, 2003, ch. 6
 */
template<typename T = float>
struct DeadTime {
    T                duration{};                                ///< [s] blanking T_d per edge (0 → off)
    T                pwm_frequency{};                           ///< [Hz] carrier frequency f_s = 1/T_s (0 → off)
    T                current_band{};                            ///< [A] smooth-sign half-width around i = 0 (0 → hard sign)
    DeadTimeBlanking blanking{DeadTimeBlanking::Complementary}; ///< Blanking geometry of the gate driver

    /** @brief Returns the ratio r = T_d f_s ∈ [0, 1]; 0 when off or not finite. */
    [[nodiscard]] constexpr T ratio() const {
        const T r = duration * pwm_frequency;
        if (!damp::finite_positive(r)) {
            return T{0};
        }
        return damp::min(r, T{1});
    }

    /** @brief Returns true when the stage applies a correction (r > 0). */
    [[nodiscard]] constexpr bool enabled() const { return ratio() > T{0}; }

    /** @brief Returns true if the settings can be run: each finite and ≥ 0, and the blanking shorter than the period. The correction is off where the ratio is not finite or positive. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_non_negative(duration) && damp::finite_non_negative(pwm_frequency) && damp::finite_non_negative(current_band)
            && (duration * pwm_frequency < T{1});
    }

    /**
     * @brief Returns the duty increments δd of N half-bridge legs carrying the currents @p i.
     *
     * Complementary: @f$ r\,s(i) @f$; DelayedTurnOn: @f$ r\,(1 + s(i))/2 @f$, with
     * @f$ s @f$ the smooth sign. 0 when off, or on a leg whose current is not finite. The band is
     * divided by once for all the legs.
     *
     * @param i [A] leg currents, positive out of the pole
     * @return Duty increment per leg
     */
    template<size_t N>
    constexpr ColVec<N, T> leg_duties(const ColVec<N, T>& i) const {
        const T      r = ratio();
        ColVec<N, T> d = bridge_duties(i);
        if (blanking == DeadTimeBlanking::DelayedTurnOn) {
            for (size_t k = 0; k < N; ++k) {
                d[k] += damp::isfinite(i[k]) ? static_cast<T>(0.5) * r : T{0};
            }
        }
        return d;
    }

    /**
     * @brief Returns the duty increments for leg A of N bipolar H-bridges, where leg B = 1 − d_A.
     *
     * Leg B carries @f$ -i @f$, so a bridge needs
     * @f$ (\delta d(i) - \delta d(-i))/2 @f$ on leg A: @f$ r\,s(i) @f$ for
     * Complementary, @f$ r\,s(i)/2 @f$ for DelayedTurnOn.
     *
     * @param i [A] bridge currents, positive out of leg A
     * @return Duty increment for leg A, per bridge
     */
    template<size_t N>
    constexpr ColVec<N, T> bridge_duties(const ColVec<N, T>& i) const {
        const T      gain = (blanking == DeadTimeBlanking::Complementary) ? ratio() : static_cast<T>(0.5) * ratio();
        const bool   ramp = (current_band > T{0}) && detail::invertible(current_band); // else the plain sign
        const T      inv_band = ramp ? T{1} / current_band : T{0};
        ColVec<N, T> d{};
        for (size_t k = 0; k < N; ++k) {
            const T s = ramp ? detail::smooth_sign_scaled(i[k], inv_band) : static_cast<T>(damp::sgn(i[k]));
            d[k] = damp::isfinite(i[k]) ? gain * s : T{0};
        }
        return d;
    }

    /** @brief Converts the settings to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr DeadTime<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::power

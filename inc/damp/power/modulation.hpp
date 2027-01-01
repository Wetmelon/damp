// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file modulation.hpp
 * @brief Turns the voltage an inverter should apply into the duties of its half-bridges, by space-vector, sinusoidal, third-harmonic, or discontinuous PWM.
 *
 * It serves a motor drive, a grid-tied inverter, and an active front end alike. The Clarke
 * and Park transforms that give the voltage command are in @ref transforms.
 *
 * Continuous carrier PWM, where every leg switches each period, by the zero sequence added:
 * - SPWM — no injection
 * - SVPWM — min-max centering (svpwm_zero_sequence)
 * - THIPWM — classical 1/6 third-harmonic injection
 *
 * Discontinuous PWM (DPWM), where each phase is held on a rail for 120° of the fundamental in
 * total, a third fewer switch transitions at the same carrier:
 * - DPWMMAX / DPWMMIN — always clamp max high / min low (one 120° window)
 * - DPWM0 / DPWM1 / DPWM2 — two 60° windows (DPWM1 centered on phase peaks)
 * - DPWM3 — four 30° windows
 *
 * @ref damp::power::ThreePhaseVSI is the object a firmware holds: the scheme, the voltage a current
 * loop may ask for (@c vmax), the duty map, and the compensation of the gate driver's dead time. The
 * free functions it runs on can be called alone, and none of them has a state.
 *
 * @see A. M. Hava, R. J. Kerkman, T. A. Lipo, "Simple analytical and graphical
 *      methods for carrier-based PWM-VSI drives," IEEE Trans. Power Electron.,
 *      vol. 14, no. 1, pp. 49–61, 1999. doi:10.1109/63.737592
 * @see A. M. Hava, R. J. Kerkman, T. A. Lipo, "A high-performance generalized
 *      discontinuous PWM algorithm," IEEE Trans. Ind. Appl., vol. 34, no. 5,
 *      pp. 1059–1071, 1998. doi:10.1109/28.720446
 * @see D. G. Holmes, T. A. Lipo, "Pulse Width Modulation for Power Converters:
 *      Principles and Practice," IEEE Press / Wiley, 2003, ch. 5–6.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"  // IWYU pragma: export
#include "damp/power/dead_time.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @defgroup modulation Power-Electronics Modulation
 * @brief PWM and space-vector modulation helpers for inverter duty generation
 */

/**
 * @brief Selects the PWM scheme of a three-phase inverter.
 * @ingroup modulation
 *
 * Selects the zero-sequence (common-mode) injection used by
 * @ref modulation_duty_cycles. Continuous schemes (SPWM, SVPWM, and THIPWM) switch
 * every half-bridge every carrier period; discontinuous schemes (DPWM*) clamp
 * one phase to a DC rail for a fraction of the fundamental cycle.
 *
 * @see Hava et al., IEEE T-PEL 14(1), 1999 (CPWM/DPWM taxonomy)
 * @see Hava et al., IEEE T-IA 34(5), 1998 (DPWM0–3 / GDPWM)
 */
enum class PWMScheme : uint8_t {
    SPWM,    ///< Sinusoidal PWM — zero-sequence v₀ = 0
    SVPWM,   ///< Continuous SVPWM — min-max centering
    THIPWM,  ///< Third-harmonic injection v₀ = −(V/6) cos 3θ
    DPWMMAX, ///< Clamp largest phase high (120°/phase)
    DPWMMIN, ///< Clamp smallest phase low (120°/phase)
    DPWM0,   ///< 60° DPWM, windows lead DPWM1 by 30° (GDPWM ψ = 0; leading-PF loads)
    DPWM1,   ///< 60° DPWM, clamps centered on phase peaks (GDPWM ψ = π/6)
    DPWM2,   ///< 60° DPWM, windows lag DPWM1 by 30° (GDPWM ψ = π/3; lagging-PF loads)
    DPWM3,   ///< Intermediate-magnitude phase clamped to its rail: two 30° windows per half-cycle
};

/**
 * @brief Holds what a duty map returns, the half-bridge duties and an over-modulation flag.
 * @ingroup modulation
 *
 * The duties are always a usable command (clamped to [0, 1]); clipped reports
 * whether that clamping engaged, i.e. the requested voltage exceeded the
 * realizable hexagon (continuous schemes) or the scheme's rail geometry. It is
 * advisory, not a failure — hence a flag rather than a damp::optional wrapper.
 * A DPWM rail clamp lands on 0 or 1 up to rounding; overshoot within a few ulp
 * is clamped without raising the flag.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct ModulationDuties {
    ColVec<3, T> duties = {};     ///< [pu] half-bridge duties {a, b, c}, each in [0, 1]
    bool         clipped = false; ///< true if any duty was clamped (over-modulation)
};

/**
 * @brief Returns the fundamental's peak phase voltage in six-step operation, 2/π·V_dc [V].
 * @ingroup modulation
 *
 * Endpoint of overmodulation Mode II:
 * @f[
 *   V_{1,\mathrm{six\text{-}step}} = \frac{2}{\pi}\,V_{dc}
 * @f]
 *
 * @param v_dc DC bus voltage [V]
 * @return Fundamental peak of classical six-step [V]
 *
 * @see Holmes & Lipo, PWM for Power Converters, ch. 6
 */
template<typename T = float>
[[nodiscard]] constexpr T six_step_fundamental_voltage(T v_dc) {
    return (T{2} * v_dc) * damp::numbers::inv_pi_v<T>;
}

/**
 * @brief Returns the modulation index, |v_αβ| over the linear limit V_dc/√3.
 * @ingroup modulation
 *
 * @f[
 *   M = \frac{\|v_{\alpha\beta}\|}{V_{dc}/\sqrt{3}}
 * @f]
 * @f$ M \le 1 @f$ is the linear range for SVPWM/THIPWM/DPWM; @f$ M > 1 @f$
 * reaches past the inscribed circle (duties clamp once the vector leaves the
 * hexagon). Returns 0 if @p v_dc is non-positive or non-finite.
 *
 * @param v_ab αβ voltage command [V] (amplitude-invariant)
 * @param v_dc DC bus voltage [V]
 * @return Modulation index [-]
 */
template<typename T = float>
[[nodiscard]] constexpr T modulation_index(const AlphaBeta<T>& v_ab, T v_dc) {
    if (!damp::finite_positive(v_dc)) {
        return T{0};
    }
    const T v_lin = v_dc * damp::numbers::inv_sqrt3_v<T>;
    if (!(v_lin > T{0})) {
        return T{0};
    }
    return v_ab.abs() / v_lin;
}

/**
 * @brief Returns the zero sequence of space-vector PWM, which centers the three phases in the bus [V].
 * @ingroup modulation
 *
 * Returns the common-mode (zero-sequence) offset that, added equally to all
 * three phase references, centres them within the available bus and yields
 * continuous space-vector modulation (SVPWM). This is the offset that extends
 * the linear modulation range by 2/√3 (≈15.5%) over sinusoidal PWM without
 * affecting the line-to-line voltages.
 * @f[
 *   v_0 = -\frac{\max(v_a, v_b, v_c) + \min(v_a, v_b, v_c)}{2}
 * @f]
 *
 * @param v_abc Phase voltage references [V]
 * @return Zero-sequence offset to add to every phase [V]
 *
 * @see https://en.wikipedia.org/wiki/Space_vector_modulation
 * @see A. M. Hava, R. J. Kerkman, T. A. Lipo, "Simple analytical and graphical
 *      methods for carrier-based PWM-VSI drives," IEEE Trans. Power Electron.,
 *      vol. 14, no. 1, pp. 49-61, 1999. doi:10.1109/63.737592
 * @see D. G. Holmes, T. A. Lipo, "Pulse Width Modulation for Power Converters:
 *      Principles and Practice," IEEE Press, 2003, ch. 3.
 */
template<typename T = float>
[[nodiscard]] constexpr T svpwm_zero_sequence(const ColVec<3, T>& v_abc) {
    const auto [v_min, v_max] = damp::minmax({v_abc[0], v_abc[1], v_abc[2]});

    return -(v_max + v_min) / T{2};
}

/**
 * @brief Returns the zero sequence of third-harmonic injection, a sixth of the fundamental [V].
 * @ingroup modulation
 *
 * Classical THIPWM adds a third harmonic of amplitude @f$ V/6 @f$ to the phase
 * references, where @f$ V = \|v_{\alpha\beta}\| @f$ is the fundamental peak
 * (amplitude-invariant αβ) and @f$ \theta = \mathrm{atan2}(v_\beta, v_\alpha) @f$.
 * Phase a is @f$ V\cos\theta @f$, so the injection that flattens its peak is
 * @f[
 *   v_0 = -\frac{V}{6}\,\cos 3\theta,
 * @f]
 * giving a phase-reference peak of @f$ (\sqrt3/2)\,V @f$ (linear up to
 * @f$ V = V_{dc}/\sqrt3 @f$, the same limit as SVPWM).
 * Extends the linear range toward the SVPWM hexagon while remaining continuous
 * (all legs switch every carrier period). Does not depend on @f$ V_{dc} @f$.
 *
 * Computed without trigonometry: @f$ \cos 3\theta = 4\cos^3\theta - 3\cos\theta @f$ with
 * @f$ \cos\theta = v_\alpha/V @f$ gives
 * @f[
 *   v_0 = -v_\alpha\,\frac{v_\alpha^2 - 3 v_\beta^2}{6\,(v_\alpha^2 + v_\beta^2)} .
 * @f]
 * It is 0 for a command that is 0 or not finite.
 *
 * @param v_ab αβ voltage command [V] (amplitude-invariant)
 * @return Zero-sequence offset [V]
 *
 * @see Holmes & Lipo, PWM for Power Converters, ch. 5 (THI)
 * @see Hava et al., IEEE T-PEL 14(1), 1999
 */
template<typename T = float>
[[nodiscard]] constexpr T thipwm_zero_sequence(const AlphaBeta<T>& v_ab) {
    const T a2 = v_ab.alpha * v_ab.alpha;
    const T b2 = v_ab.beta * v_ab.beta;
    const T den = T{6} * (a2 + b2);
    return damp::finite_positive(den) ? -v_ab.alpha * ((a2 - (T{3} * b2)) / den) : T{0};
}

/**
 * @brief Returns the zero sequence a @ref PWMScheme adds to every phase [V].
 * @ingroup modulation
 *
 * Continuous schemes: SPWM is @f$ v_0 = 0 @f$; SVPWM is
 * @ref svpwm_zero_sequence; THIPWM is @ref thipwm_zero_sequence.
 *
 * Discontinuous schemes pick a common-mode offset that clamps one phase to a
 * DC rail:
 * @f[
 *   v_0 =
 *   \begin{cases}
 *     +V_{dc}/2 - v_{\max} & \text{high clamp (max phase duty = 1)} \\
 *     -V_{dc}/2 - v_{\min} & \text{low clamp (min phase duty = 0)}
 *   \end{cases}
 * @f]
 * With @f$ \theta @f$ the αβ angle of @p v_abc (phase a @f$ = V\cos\theta @f$):
 * - DPWMMAX — always high; DPWMMIN — always low
 * - DPWM1 — high when @f$ |v_{\max}| \ge |v_{\min}| @f$ (⇔ @f$ \cos 3\theta \ge 0 @f$):
 *   the largest-magnitude phase is clamped, windows centered on its peaks
 * - DPWM0 — high when @f$ \cos 3(\theta + \pi/6) = -\sin 3\theta \ge 0 @f$
 *   (windows lead DPWM1 by 30°)
 * - DPWM2 — high when @f$ \cos 3(\theta - \pi/6) = \sin 3\theta \ge 0 @f$
 *   (windows lag DPWM1 by 30°)
 * - DPWM3 — the intermediate-magnitude phase @f$ v_{\mathrm{mid}} @f$ is clamped
 *   to the rail of its own sign, @f$ v_0 = \mathrm{sign}(v_{\mathrm{mid}})\,V_{dc}/2
 *   - v_{\mathrm{mid}} @f$ (Hava 1999, §III-C). For a balanced set that is a
 *   high clamp exactly when @f$ |v_{\max}| < |v_{\min}| @f$, the complement of
 *   DPWM1: each phase clamps 30°–60° either side of its peaks.
 *
 * Hava's GDPWM places the 60° window from @f$ \psi @f$ to @f$ \psi + \pi/3 @f$
 * after the point where a phase becomes the maximum; DPWM0/1/2 are
 * @f$ \psi = 0, \pi/6, \pi/3 @f$, i.e. window centers at −30°, 0°, +30° from
 * the phase peak. The sign of @f$ \sin 3\theta @f$ is the sign of
 * @f$ (v_a - v_b)(v_b - v_c)(v_a - v_c) @f$ (no trig and no division).
 *
 * Every DPWM scheme stays linear up to @f$ V_{dc}/\sqrt3 @f$: either rail clamp
 * is feasible whenever @f$ v_{\max} - v_{\min} \le V_{dc} @f$.
 *
 * @param v_abc  Phase voltages [V] (balanced: v_a + v_b + v_c = 0)
 * @param v_ab   αβ command [V] (amplitude-invariant; used by THIPWM only)
 * @param v_dc   DC bus [V] (DPWM rail clamp; ignored by continuous schemes)
 * @param scheme Modulation scheme
 * @return Zero-sequence offset [V]
 *
 * @see "Simple analytical and graphical methods for carrier-based PWM-VSI
 *      drives" (Hava, Kerkman, Lipo, 1999), §III (magnitude tests, Figs. 6–7)
 * @see "A high-performance generalized discontinuous PWM algorithm"
 *      (Hava, Kerkman, Lipo, 1998) (GDPWM modulator angle ψ)
 */
template<typename T = float>
[[nodiscard]] constexpr T modulation_zero_sequence(const ColVec<3, T>& v_abc, const AlphaBeta<T>& v_ab, T v_dc, PWMScheme scheme) {
    const auto [v_min, v_max] = damp::minmax({v_abc[0], v_abc[1], v_abc[2]});
    const T high = (v_dc / T{2}) - v_max;
    const T low = -(v_dc / T{2}) - v_min;
    // The product of the line voltages is a positive multiple of sin 3θ; only its sign is read.
    const T sin3 = (v_abc[0] - v_abc[1]) * (v_abc[1] - v_abc[2]) * (v_abc[0] - v_abc[2]);

    switch (scheme) {
        case PWMScheme::SPWM:
            return T{0};
        case PWMScheme::SVPWM:
            return svpwm_zero_sequence(v_abc);
        case PWMScheme::THIPWM:
            return thipwm_zero_sequence(v_ab);
        case PWMScheme::DPWMMAX:
            return high;
        case PWMScheme::DPWMMIN:
            return low;
        case PWMScheme::DPWM0:
            return (sin3 <= T{0}) ? high : low;
        case PWMScheme::DPWM1:
            return (damp::abs(v_max) >= damp::abs(v_min)) ? high : low;
        case PWMScheme::DPWM2:
            return (sin3 >= T{0}) ? high : low;
        case PWMScheme::DPWM3:
            return (damp::abs(v_max) < damp::abs(v_min)) ? high : low;
    }
    return T{0};
}

/**
 * @brief Turns three phase voltages and a zero sequence into half-bridge duties inside [0, 1].
 * @ingroup modulation
 *
 * @f[
 *   d_x = \mathrm{sat}_{[0,1]}\!\left(\frac{1}{2} + \frac{v_x + v_0}{V_{dc}}\right)
 * @f]
 * @c clipped is raised when a raw duty leaves [0, 1] by more than
 * @f$ 8\,\varepsilon @f$; rounding of an exact rail clamp is not clipping. A duty within
 * @f$ 8\,\varepsilon @f$ of a rail is placed on it, so a DPWM-clamped leg is exactly 0 or 1
 * and dead-time compensation leaves it parked. A non-finite duty parks the leg at ½ and is
 * reported clipped.
 *
 * @param v_phase Phase voltages [V]
 * @param v_0     Zero-sequence offset [V]
 * @param v_dc    DC bus [V] (must be positive)
 * @return Duties and clip flag
 */
template<typename T = float>
[[nodiscard]] constexpr ModulationDuties<T>
duties_from_phase_voltages(const ColVec<3, T>& v_phase, T v_0, T v_dc) {
    const T inv_vdc = T{1} / v_dc;
    // Duties are normalized to [0, 1]. A DPWM rail clamp evaluates
    // ½ + (v_max + (V_dc/2 − v_max))/V_dc, which rounds to 1 ± a few ulp.
    const T tol = T{8} * eps<T>();

    ModulationDuties<T> result;
    for (size_t i = 0; i < 3; ++i) {
        const T    raw = static_cast<T>(0.5) + ((v_phase[i] + v_0) * inv_vdc);
        const bool finite = damp::isfinite(raw); // bit-pattern test: NaN survives -ffast-math compares
        result.clipped = result.clipped || !finite || (raw < -tol) || (raw > T{1} + tol);
        if (!finite) {
            result.duties[i] = static_cast<T>(0.5);
        } else {
            result.duties[i] = (raw < tol) ? T{0} : ((raw > T{1} - tol) ? T{1} : raw); // snap rail rounding onto the rail
        }
    }
    return result;
}

/**
 * @brief Turns an αβ voltage command into the three duties of a PWM scheme, space-vector PWM by default.
 * @ingroup modulation
 *
 * Inverse Clarke → scheme-selected zero-sequence v₀ → bus-midpoint duty map:
 * @f[
 *   d_x = \frac{1}{2} + \frac{v_x + v_0}{V_{dc}}, \qquad x \in \{a, b, c\}
 * @f]
 * The default, SVPWM, is min-max zero-sequence injection (svpwm_zero_sequence()).
 * Takes an amplitude-invariant αβ command (its magnitude is the peak phase volt);
 * a power-invariant AlphaBeta does not compile. Results are clamped to [0, 1];
 * clamping only engages in over-modulation.
 *
 * @param v_ab   αβ voltage command [V] (amplitude-invariant)
 * @param v_dc   DC bus voltage [V]
 * @param scheme Modulation scheme (default: continuous SVPWM)
 * @return ModulationDuties: {a,b,c} duties in [0, 1], and clipped when the command fell
 *         outside the realizable hexagon (over-modulation)
 *
 * @see "Simple analytical and graphical methods for carrier-based PWM-VSI drives"
 *      (Hava, Kerkman & Lipo, 1999), IEEE T-PEL 14(1), doi:10.1109/63.737592
 * @see Holmes & Lipo, PWM for Power Converters, ch. 5–6
 *
 * Example (FOC deploy — swap scheme without touching the current loop):
 * @code
 * const auto Vab = inverse_park_transform(Vdq, theta);
 * const auto out = modulation_duty_cycles(Vab, Vdc, PWMScheme::DPWM1);
 * // out.duties → timer CCR; out.clipped → optional overmod / FW feedback
 * @endcode
 */
template<typename T = float>
[[nodiscard]] constexpr ModulationDuties<T>
modulation_duty_cycles(const AlphaBeta<T>& v_ab, T v_dc, PWMScheme scheme = PWMScheme::SVPWM) {
    // Degenerate / reverse / non-finite bus: no meaningful duty map — park mid-rail (zero voltage).
    if (!damp::finite_positive(v_dc)) {
        return ModulationDuties<T>{.duties = {static_cast<T>(0.5), static_cast<T>(0.5), static_cast<T>(0.5)}, .clipped = true};
    }

    const ColVec<3, T> v_phase = inverse_clarke_transform(v_ab);
    const T            v_0 = modulation_zero_sequence(v_phase, v_ab, v_dc, scheme);
    return duties_from_phase_voltages(v_phase, v_0, v_dc);
}

/**
 * @brief Returns the duties of six-step operation at the command's angle, each 0 or 1.
 * @ingroup modulation
 *
 * Overmodulation Mode II endpoint: each phase is held at duty 0 or 1 for 180°
 * of the fundamental, 120° apart. Magnitude of @p v_ab is ignored (direction
 * only); use when the current loop / FW path has already decided on six-step.
 * @f[
 *   d_x = \begin{cases} 1 & \cos(\theta - \phi_x) \ge 0 \\ 0 & \text{otherwise} \end{cases}
 * @f]
 * with @f$ \phi_a = 0 @f$, @f$ \phi_b = 2\pi/3 @f$, @f$ \phi_c = -2\pi/3 @f$.
 *
 * @param v_ab αβ voltage command [V] (angle only; zero or non-finite vector → mid-rail)
 * @return Six-step duties; clipped is always true (non-linear)
 *
 * @see six_step_fundamental_voltage
 * @see Holmes & Lipo, PWM for Power Converters, ch. 6
 */
template<typename T = float>
[[nodiscard]] constexpr ModulationDuties<T> six_step_duty_cycles(const AlphaBeta<T>& v_ab) {
    const T mag = v_ab.abs();
    if (!damp::finite_positive(mag)) {
        return ModulationDuties<T>{.duties = {static_cast<T>(0.5), static_cast<T>(0.5), static_cast<T>(0.5)}, .clipped = true};
    }
    const T th = damp::atan2(v_ab.beta, v_ab.alpha);
    const T p120 = T{2} * damp::numbers::pi_v<T> / T{3};

    ModulationDuties<T> result;
    result.clipped = true;
    result.duties[0] = (damp::cos(th) >= T{0}) ? T{1} : T{0};
    result.duties[1] = (damp::cos(th - p120) >= T{0}) ? T{1} : T{0};
    result.duties[2] = (damp::cos(th + p120) >= T{0}) ? T{1} : T{0};
    return result;
}

/**
 * @brief Returns the largest peak phase voltage a scheme applies without clipping [V].
 * @ingroup modulation
 *
 * Sinusoidal PWM stops at @f$ V_{dc}/2 @f$; every zero-sequence scheme (SVPWM,
 * THIPWM, DPWM*) reaches the hexagon's inscribed circle @f$ V_{dc}/\sqrt{3} @f$,
 * ≈15.5 % more. Beyond it, duties hit [0, 1] and @c clipped becomes true.
 *
 * @see Holmes & Lipo, PWM for Power Converters, ch. 5
 *
 * @param v_dc   DC bus voltage [V]
 * @param scheme Carrier scheme
 * @return Peak phase (αβ magnitude) at the scheme's linear limit [V]
 */
template<typename T = float>
[[nodiscard]] constexpr T linear_voltage_limit(T v_dc, PWMScheme scheme) {
    return (scheme == PWMScheme::SPWM) ? (v_dc * static_cast<T>(0.5)) : (v_dc * damp::numbers::inv_sqrt3_v<T>);
}

/**
 * @brief Holds the measurements a three-phase stage reads, the bus voltage and the phase currents.
 * @ingroup modulation
 */
template<typename T = float>
struct VSIFeedback {
    ColVec<3, T> i_abc{}; ///< [A] phase currents, positive out of the pole (dead-time compensation)
    T            v_dc{};  ///< [V] DC bus voltage
};

/**
 * @brief Runs the PWM of a three-phase two-level inverter, with the dead time compensated.
 * @ingroup modulation
 *
 * Owns the carrier scheme and the voltage budget of the current loop, so
 * the loop asks the stage for @ref vmax instead of assuming a scheme.
 * Satisfies @ref VoltageSourceStage.
 *
 * Dead-time compensation is off by default. Give the stage the gate driver's
 * @ref DeadTime and it adds the average blanking correction to each duty from
 * the phase currents in its feedback (after the zero-sequence, clamped to
 * [0, 1]; a leg parked on a rail does not switch and is left alone). @c clipped
 * still reports only over-modulation of the command, and @c v_sat is the voltage
 * that the legs apply, for the current loop's `back_calculate`.
 *
 * The budget is the scheme's linear limit (@ref linear_voltage_limit(): V_dc/2
 * for SPWM, V_dc/√3 otherwise) times @c max_modulation. Values above 1 offer
 * over-modulation; the duties then clamp and @c clipped reports it.
 *
 * @tparam T Scalar type (embedded default: float)
 *
 * @code
 * ThreePhaseVSI<float> vsi{
 *     .scheme    = PWMScheme::DPWM1,
 *     .dead_time = {.duration = 500e-9f, .pwm_frequency = 20e3f, .current_band = 0.3f},
 * };
 * const float Vmax = vsi.vmax(Vdc);                 // budget for the dq current loop
 * const auto  pwm  = vsi.modulate(Vab, {.i_abc = Iabc, .v_dc = Vdc}); // αβ volts → duties
 *
 * // The voltage applied, for the loop of each axis, with what was added ahead of it
 * const auto v_sat = park_transform(pwm.v_sat, theta);
 * d_loop.back_calculate(v_sat.d, ahead.d);
 * q_loop.back_calculate(v_sat.q, ahead.q);
 * @endcode
 */
template<typename T = float>
struct ThreePhaseVSI {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 3; ///< Duty channels

    using Command = AlphaBeta<T>;    ///< αβ voltage command [V] (amplitude-invariant)
    using Feedback = VSIFeedback<T>; ///< Phase currents and bus voltage

    /** @brief Holds the legs' duties, and what was applied. */
    struct Output {
        ColVec<num_duties, T> duties{};       ///< Duties of the legs a, b, and c, in [0, 1]
        bool                  clipped{false}; ///< True if the command was past what the bus gives, or the bus or the command cannot be used
        AlphaBeta<T>          v_sat{};        ///< Voltage applied, without the dead time's correction [V]: the command, or what the duties give where it clipped
    };

    PWMScheme   scheme = PWMScheme::SVPWM; ///< Active carrier scheme
    T           max_modulation{T{1}};      ///< [-] fraction of the scheme's linear limit offered as budget
    DeadTime<T> dead_time{};               ///< Gate-driver dead-time to compensate (default off)

    /** @brief Returns true if the settings can be run: a finite budget fraction > 0, and a valid dead time. */
    [[nodiscard]] constexpr bool valid() const { return damp::finite_positive(max_modulation) && dead_time.valid(); }

    /** @brief Returns the voltage-vector magnitude [V] the current loop may command at bus @p v_dc (0 if v_dc ≤ 0 or non-finite). */
    [[nodiscard]] constexpr T vmax(T v_dc) const {
        if (!damp::finite_positive(v_dc)) {
            return T{0};
        }
        return max_modulation * linear_voltage_limit(v_dc, scheme);
    }

    /**
     * @brief Returns the duties that apply an αβ voltage command.
     * @param v_ab αβ voltage command [V]
     * @param fb   phase currents (used only for dead-time compensation) and bus voltage
     * @return The duties and the voltage they apply (mid-rail, clipped, and 0 V if v_dc ≤ 0)
     */
    [[nodiscard]] constexpr Output modulate(const Command& v_ab, const Feedback& fb) const {
        const auto pwm = modulation_duty_cycles(v_ab, fb.v_dc, scheme);
        Output     out{.duties = pwm.duties, .clipped = pwm.clipped, .v_sat = v_ab};
        if (!damp::finite_positive(fb.v_dc)) {
            out.v_sat = {};
            return out;
        }
        if (pwm.clipped) {
            out.v_sat = clarke_transform(ColVec<num_duties, T>(pwm.duties * fb.v_dc)); // what the legs have in common drops out
        }
        if (!dead_time.enabled()) {
            return out;
        }
        const ColVec<num_duties, T> delta = dead_time.leg_duties(fb.i_abc);
        for (size_t k = 0; k < num_duties; ++k) {
            out.duties[k] = detail::compensate_leg(out.duties[k], delta[k]);
        }
        return out;
    }
};

static_assert(VoltageSourceStage<ThreePhaseVSI<float>>);
static_assert(VoltageSourceStage<ThreePhaseVSI<double>>);

/**
 * @brief Runs the PWM of N bipolar H-bridges on one bus, for DC and two-phase machines.
 * @ingroup modulation
 *
 * One bridge runs a brushed DC motor or a single-phase inverter, and two a stepper (windings A and B) or a separately
 * excited motor (armature and field). Each bridge applies @f$ v = (2d-1)\,V_{dc} @f$, with
 * @f$ d @f$ the duty of leg A, and the budget per bridge is @c max_modulation · V_dc.
 * Satisfies @ref VoltageSourceStage.
 *
 * Dead-time compensation is off by default; with a @ref DeadTime each bridge's
 * leg-A duty gets @ref DeadTime::bridge_duties from its current (leg B stays the
 * complement, so the correction acts on both legs).
 *
 * @tparam N Number of bridges
 * @tparam T Scalar type (embedded default: float)
 */
template<size_t N, typename T = float>
struct BipolarHBridges {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = N; ///< Duty channels, one per bridge

    using Command = ColVec<N, T>; ///< Voltage command per bridge [V]

    /** @brief Holds the bridges' currents and the bus they share. */
    struct Feedback {
        ColVec<N, T> i{};    ///< [A] bridge currents, positive out of leg A (dead-time compensation)
        T            v_dc{}; ///< [V] DC bus voltage
    };

    /** @brief Holds the leg-A duties, and what was applied. */
    struct Output {
        ColVec<N, T> duties{};       ///< [0,1] leg-A duty per bridge (leg B is its complement)
        bool         clipped{false}; ///< True if a bridge voltage exceeded ±V_dc, or the bus or a command cannot be used
        ColVec<N, T> v_sat{};        ///< Voltage applied by each bridge, without the dead time's correction [V]: the command, or ±V_dc where it clipped
    };

    T           max_modulation{T{1}}; ///< [-] fraction of V_dc offered as budget
    DeadTime<T> dead_time{};          ///< Gate-driver dead-time to compensate (default off)

    /** @brief Returns true if the settings can be run: a finite budget fraction > 0, and a valid dead time. */
    [[nodiscard]] constexpr bool valid() const { return damp::finite_positive(max_modulation) && dead_time.valid(); }

    /** @brief Returns the bridge-voltage magnitude [V] the current loop may command at bus @p v_dc (0 if v_dc ≤ 0 or non-finite). */
    [[nodiscard]] constexpr T vmax(T v_dc) const { return damp::finite_positive(v_dc) ? max_modulation * v_dc : T{0}; }

    /**
     * @brief Returns the leg-A duties that apply the bridge voltages.
     * @param v  bridge voltage commands [V]
     * @param fb bridge currents (used only for dead-time compensation) and bus voltage
     * @return The duties and the voltages they apply (mid-rail, clipped, and 0 V if v_dc ≤ 0)
     */
    [[nodiscard]] constexpr Output modulate(const Command& v, const Feedback& fb) const {
        constexpr T            kMid = static_cast<T>(0.5);
        constexpr Bounds<1, T> kFull{.lower = T{0}, .upper = T{1}};

        const bool         has_bus = damp::finite_positive(fb.v_dc);
        const T            inv_2vdc = has_bus ? kMid / fb.v_dc : T{0};
        const ColVec<N, T> delta = dead_time.bridge_duties(fb.i);
        Output             out{};
        for (size_t k = 0; k < N; ++k) {
            const auto d = detail::limited_duty(detail::bridge_duty(v[k], inv_2vdc), kFull, has_bus, kMid);
            out.duties[k] = has_bus ? detail::compensate_leg(d.duty, delta[k]) : d.duty;
            out.clipped = out.clipped || d.clipped;
            out.v_sat[k] = d.clipped ? ((d.duty - kMid) * T{2} * (has_bus ? fb.v_dc : T{0})) : v[k];
        }
        return out;
    }
};

static_assert(VoltageSourceStage<BipolarHBridges<1, float>>);
static_assert(VoltageSourceStage<BipolarHBridges<2, double>>);

} // namespace damp::power

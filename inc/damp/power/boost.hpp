// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file boost.hpp
 * @brief Boost DC-DC converter in CCM: duty map (BoostMap) and averaged model (BoostModel)
 *
 * BoostMap is layer 3: @c modulate maps the averaged inductor-voltage command @c v to
 * duty (@f$ d = 1 - (V_{\mathrm{in}} - v)/V_{\mathrm{out}} @f$, saturated), the inverse
 * of @f$ v_L = V_{\mathrm{in}} - (1-d) V_{\mathrm{out}} @f$ (CCM,
 * @f$ M(D) = 1/(1-D) @f$). Pair with CurrentStage for the PI; use
 * design::inductor_current_pi for gains. Same plant sense names for DC-DC and
 * classic boost PFC (@c i, @c v_in, @c v_out); for PFC set
 * @c v_in = @f$ |v_{\mathrm{ac}}| @f$ and compose bus / template above.
 *
 * The map is a static inverse of the inductor equation; the right-half-plane
 * zero of the duty → output-voltage response does not enter the current loop
 * and is the outer voltage loop's concern (BoostModel has it). CCM only: in DCM
 * the off-interval is shorter than @f$ 1-d @f$ and the inverse no longer holds.
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and §8.2
 * @see "Duty-Ratio Feedforward for Digitally Controlled Boost PFC Converters"
 *      (Van de Sype et al., 2005)
 * @see CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"          // IWYU pragma: export
#include "damp/systems/operating_point.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief Boost CCM plant map: voltage command → duty (layer 3)
 *
 * @f$ d = \mathrm{sat}\bigl(1 - (V_{\mathrm{in}} - v)/V_{\mathrm{out}}\bigr) @f$.
 * With `Nb > 1`, every HF channel gets the same duty (equal current share).
 *
 * @tparam T  Scalar type
 * @tparam Nb Interleaved HF bridges sharing this inverse (equal duty on each
 *            channel). Program carriers at φₖ = 2πk/Nb in the timer.
 */
template<typename T = float, size_t Nb = 1>
struct BoostMap {
    static_assert(Nb >= 1, "BoostMap Nb (bridges per inductor) must be >= 1");

    using scalar = T;                        ///< Scalar type
    static constexpr size_t num_duties = Nb; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Averaged inductor-voltage command for this PWM period [V]
    using Feedback = DcDcFeedback<T>;           ///< Period-average inductor current, the input (≥ 0) and the output (> 0) voltage
    using Output = SwitchDuties<num_duties, T>; ///< HF duties, equal where Nb > 1

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< Duty limits, fraction of the period; give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief CCM inverse d = 1 − (V_in − v)/Vₒ, the conversion ratio at v = 0; 0 when Vₒ is not finite and positive. */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        return damp::finite_positive(v_out) ? T{1} - ((v_in - v) / v_out) : T{0};
    }

    /** @brief Averaged inductor voltage at duty @p d: v_L = V_in − (1 − d)·Vₒ. */
    [[nodiscard]] static constexpr T inductor_voltage(T v_in, T v_out, T d) { return v_in - ((T{1} - d) * v_out); }

    /**
     * @brief Voltage command → duty; when clipped, v_sat is the realized inductor voltage
     *
     * With V_out not finite and positive (the duty has no authority), duty limits that are
     * not usable (@c valid), or a reading or a command that is not finite, the switch is held off
     * (duty 0) and the output is clipped. @c v_sat is always finite.
     *
     * Duty 0 turns off the active switch only. A synchronous rectifier driven as its complement is
     * then on for the whole period and ties a charged output to the input through L: gate it off too
     * on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto d = detail::limited_duty(duty_ff(fb.v_in, fb.v_out, cmd.v), duty_limits, damp::finite_positive(fb.v_out));
        return Output{
            .duties = ColVec<num_duties, T>::constant(d.duty),
            .clipped = d.clipped,
            .v_sat = d.clipped ? detail::finite_or_zero(inductor_voltage(fb.v_in, fb.v_out, d.duty)) : T{0},
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BoostMap<U, Nb> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<BoostMap<float>>);
static_assert(SingleCurrentConverter<BoostMap<float, 2>>);

/**
 * @brief Models a boost converter's averaged CCM dynamics, x = [i_L, vₒ] and u = [d]
 *
 * @f[
 *   L\,\dot i_L = V_{\mathrm{in}} - (1-d)\,v_o, \qquad C\,\dot v_o = (1-d)\,i_L - v_o/R
 * @f]
 * It is a `damp::Dynamics`: design::linearize(model, output, model.rest_point(v_out)) gives
 * the plant a design takes, design::trim finds a point under other constraints, and the sim::
 * solvers run it. It averages the CCM intervals over a PWM period, without the switching ripple
 * and the losses.
 *
 * @code
 * constexpr BoostModel model{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
 * constexpr auto current = [](const ColVec<2>& x, const ColVec<1>&) { return ColVec{x(0)}; };
 * constexpr auto lin = design::linearize(model, current, model.rest_point(48.0));
 * constexpr auto res = design::state_feedback(lin, kTs, design::LQRCost{.Q = diag(1.0, 0.1), .R = 100.0});
 * @endcode
 *
 * @see "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), §7.2
 */
template<typename T = double>
struct BoostModel {
    T L{};    ///< Inductance [H]
    T C{};    ///< Output capacitance [F]
    T R{};    ///< Load resistance [Ω]
    T v_in{}; ///< Input voltage [V]

    /** @brief ẋ = f(x, u), averaged over a PWM period. */
    [[nodiscard]] constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return ColVec<2, T>{BoostMap<T>::inductor_voltage(v_in, x[1], u[0]) / L, (((T{1} - u[0]) * x[0]) - (x[1] / R)) / C};
    }

    /** @brief The rest point at the output voltage @p v_out [V], v_out ≥ V_in: d = 1 − V_in/v_out, i_L = Vo²/(R·V_in). */
    [[nodiscard]] constexpr design::OperatingPoint<2, 1, 0, T> rest_point(T v_out) const {
        return {.x = ColVec<2, T>{(v_out / R) * (v_out / v_in), v_out}, .u = ColVec<1, T>{BoostMap<T>::duty_ff(v_in, v_out)}, .y = {}};
    }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr BoostModel<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(Dynamics<BoostModel<double>, 2, 1, double>);

} // namespace damp::power

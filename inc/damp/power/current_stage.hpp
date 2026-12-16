// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file current_stage.hpp
 * @brief Current stage: PI + hard-switch map (layer 2), and its current-loop design
 *
 * The map is a SingleCurrentConverter (concepts.hpp): DcDcFeedback or a bridge's measurements in,
 * SwitchDuties out. On a DC-DC map @c Command::v is the averaged inductor voltage, so the PI acts
 * on the residual plant @f$ 1/(sL + R_L) @f$.
 *
 * ## Stage tick
 *
 * @code
 * v_pi  = PI(i_ref, y.i)
 * v*    = v_pi + v_ff          // optional voltage feedforward (default 0)
 * out   = map.modulate({v*}, y)
 * if clipped: PI.back_calculate(out.v_sat, v_ff)
 * @endcode
 *
 * Active damping, bus laws, and line shaping compose above into @p i_ref
 * (e.g. `step(i_fund + i_damp, y)`).
 *
 * Interleave (@f$ N_b @f$ bridges per inductor): one map with more switches, e.g.
 * `CurrentStage<BoostMap<float, 2>>` (equal HF duties); timer phases
 * @f$ 2\pi k/N_b @f$. Multiphase (@f$ M @f$ AC phases, each with its own
 * @f$ L @f$) is one CurrentStage per phase.
 *
 * @see CurrentRegulatedStage
 * @see HardSwitchingConverter
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/power/concepts.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Designs the PI of an inductor-current loop on 1/(L s + R) for the bandwidth ω, deployed at `Ts`
 *
 * At or above the plant pole R/L the PI places both poles at −ω, design::PolePlacement's pair at
 * a damping ratio of 1:
 * @f[ K_p = 2\omega L - R, \qquad K_i = \omega^2 L . @f]
 * Below it the PI zero cancels the plant pole and the loop closes on one pole at −ω, Kp = ωL and
 * Kᵢ = ωR, design::current_loop_pi's gains; the two agree at ω = R/L. So on an inductor with no
 * resistance (R = 0) this is a PI at every bandwidth, where the internal-model gains are a P,
 * which leaves an offset under an error in the voltages the map reads.
 *
 * @code
 * constexpr auto kCurrent = design::inductor_current_pi(L, 0.0, 2.0 * numbers::pi_v<double> * 5e3, kTs);
 * static constinit power::CurrentStage buck{kCurrent.as<float>(), power::BuckMap<float>{}};
 * @endcode
 *
 * @see "Model-based current control of AC machines using the internal model control method"
 *      (Harnefors & Nee, 1998), IEEE Trans. Ind. Appl. 34(1)
 *
 * @param L     [H] inductance (> 0)
 * @param R     [Ω] series resistance (≥ 0)
 * @param omega [rad/s] closed-loop bandwidth ω (> 0)
 * @param Ts    [s] sample period of the current loop (finite, > 0)
 * @param opts  The options, design::pid's, in any order, at most one of each kind.
 * @return The design, a @ref PIDResult with the gains, the limits the law starts with and Ts.
 *
 * @par Options
 * - `AntiWindup`: the integral unwinds by back-calculation; without it, it holds against a clamp (conditional integration).
 *
 * @par Errors
 * - `invalid_parameter`: L or ω is not finite and positive, or R is not finite and ≥ 0.
 * - `invalid_sample_time`: Ts is not finite and positive.
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr PIDResult<T>
inductor_current_pi(T L, damp::type_identity_t<T> R, damp::type_identity_t<T> omega, damp::type_identity_t<T> Ts, const Opts&... opts) {
    if (!damp::finite_positive(L) || !damp::finite_non_negative(R) || !damp::finite_positive(omega)) {
        return detail::refused<PIDResult<T>>(DesignStatus::invalid_parameter);
    }
    const T    wL = omega * L;
    const bool below_pole = wL < R;
    return pid(Parallel<T>{.Kp = below_pole ? wL : (T{2} * wL) - R, .Ki = below_pole ? omega * R : omega * wL}, Ts, opts...);
}

} // namespace damp::design

namespace damp::power {

/**
 * @brief Regulates a converter's current: a PI on the residual plant 1/(sL + R), then the map from
 *        its voltage command to duties
 *
 * set_gains retunes the PI from a new design, set_limits moves its limits and set_map replaces the
 * map, its duty limits included; the integral is kept. pi_control() and map() read them. A stage
 * whose PI is not valid() commands the feedforward alone.
 *
 * @tparam Map A SingleCurrentConverter, e.g. `BuckMap<float>`, `BoostMap<float, 2>`
 */
template<SingleCurrentConverter Map>
class CurrentStage {
public:
    using scalar = typename Map::scalar;     ///< Scalar type
    using Feedback = typename Map::Feedback; ///< The map's measurements
    using Output = typename Map::Output;     ///< The map's output

    static constexpr size_t num_duties = Map::num_duties; ///< Duty channels

    constexpr CurrentStage() = default;

    /**
     * @brief Construct from the current loop's PI design and a configured map
     *
     * The design is design::inductor_current_pi(L, R, ω, Ts), design::current_loop_pi or any design::pid PI
     * on the residual plant 1/(sL + R). A failed one is refused under constant evaluation.
     */
    constexpr CurrentStage(const design::PIDResult<scalar>& pid, const Map& map = {}) // NOLINT(google-explicit-constructor): assign-from-design
        : map_(map), pi_(pid) {}

    /** @brief Whether the PI has gains and the map usable settings. */
    [[nodiscard]] constexpr bool valid() const { return pi_.valid() && map_.valid(); }

    /**
     * @brief Retune the PI from a new design: it takes the design's gains, its integral and limits kept
     *
     * The gains are taken at the PI's own sample time (PIController::set_gains).
     *
     * @return false, nothing changed, for a failed design or gains the PI refuses
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
    [[nodiscard]] constexpr bool set_gains(const design::PIDResult<U>& pid) {
        return pid.success && pi_.set_gains(pid.gains.template as<scalar>());
    }

    /**
     * @brief Move the PI's limits, on its command, its move and its integral: PIController::set_limits
     *
     * The duty's own limits are the map's, set with set_map.
     *
     * @return false, nothing changed, when the PI refuses them
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::PIDLimits<scalar>& lim) { return pi_.set_limits(lim); }

    /**
     * @brief Replace the map, as with other duty limits
     *
     * @return false, nothing changed, when @p map is not valid()
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_map(const Map& map) {
        if (!map.valid()) {
            return false;
        }
        map_ = map;
        return true;
    }

    /** @brief The current PI: its gains(), limits(), i_term() and valid(). */
    [[nodiscard]] constexpr const PIController<scalar>& pi_control() const { return pi_; }

    /** @brief The map and its settings. */
    [[nodiscard]] constexpr const Map& map() const { return map_; }

    /**
     * @brief One control period
     *
     * @param r    Current reference [A]
     * @param y    Map feedback (@c y.i + plant fields)
     * @param v_ff Voltage feedforward after the PI [V] (default 0)
     * @return The map's output: duties, clipped and what else it reports
     */
    [[nodiscard]] constexpr Output step(scalar r, const Feedback& y, scalar v_ff = scalar{0}) {
        const scalar v_cmd = pi_.step(r, y.i) + v_ff;
        const Output out = map_.modulate(typename Map::Command{.v = v_cmd}, y);
        if (out.clipped) {
            pi_.back_calculate(out.v_sat, v_ff);
        }
        return out;
    }

    /**
     * @brief In place of @ref step while another source drives the switches
     *
     * The PI tracks its share of the applied averaged voltage @p v, so the next step at this
     * reference and these readings starts from it (PIController::track). On a DC-DC map @p v is
     * inductor_voltage at the duty that source runs.
     *
     * @param v    Applied averaged voltage, as @c Command::v [V]
     * @param r    Current reference [A]
     * @param y    Map feedback
     * @param v_ff Voltage feedforward the next step adds [V]
     */
    constexpr void track(scalar v, scalar r, const Feedback& y, scalar v_ff = scalar{0}) { pi_.track(v - v_ff, r, y.i); }

    /** @brief Clear the PI's state; keeps the gains, the limits and the map. */
    constexpr void reset() { pi_.reset(); }

private:
    Map                  map_{}; // layer 3
    PIController<scalar> pi_{};  // current → voltage command
};

} // namespace damp::power

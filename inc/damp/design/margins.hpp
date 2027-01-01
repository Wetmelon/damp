// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file margins.hpp
 * @brief Measures a designed law's gain, phase, and delay margins, its peak sensitivity, its disk
 *        margin, and its bandwidth on its plant, on a fixed frequency grid: design::loop_margins
 *        and design::Require.
 *
 * The loop is the one the firmware runs: the plant at the law's period, with the design's delays,
 * closed with the law's tick (the result's to_state_space()), broken at the plant's inputs. A
 * design given a Require computes these margins, carries them on its result (WithMargins), and is
 * refused with DesignStatus::margins_not_met when the loop misses one, so `static_assert(kRes)`
 * fails where a change of the plant erodes them. A design without one computes nothing and
 * returns the result it had.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/margins_design.hpp"
#include "damp/design/fopdt.hpp"
#include "damp/design/margins_types.hpp"      // IWYU pragma: export
#include "damp/design/measurement_filter.hpp" // IWYU pragma: export
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/law.hpp"

namespace damp::design {

/**
 * @brief Holds one loop's margins, broken at one plant input: gain, phase, and delay margins, the
 *        peak sensitivity, the balanced disk margin, and the bandwidth.
 *
 * A margin no crossing bounds is `numeric_limits<T>::max()`: a loop whose gain never crosses 1 has
 * no phase margin to lose, and one whose phase never reaches −180° no gain margin. A frequency is
 * in rad/s, and 0 where the quantity it locates is unbounded.
 */
template<typename T = double>
struct LoopMargins {
    T gain_margin_db{0};           ///< How far the loop gain can rise before the loop is unstable [dB]; max() where no rise makes it so
    T gain_reduction_margin_db{0}; ///< How far the loop gain can fall before the loop is unstable [dB], ≥ 0; max() where it can fall to 0
    T phase_crossover{0};          ///< [rad/s] Where the smaller of the two gain margins is read, L real and negative there

    T phase_margin{0};   ///< Phase the loop holds at its gain crossover [deg]: 180° − |∠L| where |L| = 1, lag or lead, the smallest of the crossings
    T gain_crossover{0}; ///< [rad/s] Where the phase margin is read
    T delay_margin{0};   ///< Extra delay the loop holds [s]: the lag 180° + ∠L that puts a crossover on −1, over its frequency, the smallest of the crossings

    T Ms{0};       ///< Peak sensitivity max|S| = 1/min|1 + L|, linear: the inverse of the Nyquist curve's closest approach to −1
    T Ms_omega{0}; ///< [rad/s] Where |S| peaks

    T disk_margin{0};         ///< Balanced disk margin α = 2/max|S − T|: what the loop holds of the gain and the phase varying together
    T disk_gain_margin_db{0}; ///< Gain margin the disk holds, either way [dB]: 20·log₁₀((2 + α)/(2 − α)); max() for α ≥ 2
    T disk_phase_margin{0};   ///< Phase margin the disk holds [deg], with the gain varying too: 2·atan(α/2)

    T bandwidth{0}; ///< [rad/s] Where |S| first rises past 1/√2, feedback's bandwidth ω_B; 0 where |S| starts above it
};

/**
 * @brief Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and
 *        whether the closed loop is stable.
 *
 * channel[i] is the loop broken at input i with the other inputs' loops closed: its loop
 * @f$ L_i = 1/S_{ii} - 1 @f$, @f$ S = (I + L)^{-1} @f$ the sensitivity at the plant's inputs, so it
 * holds for a change in that input's channel alone. The fields of the result itself are the worst
 * over the channels: the smallest of each margin, the largest Ms, and their frequencies where that
 * channel has them. A SISO law has one channel, which they repeat. The simultaneous (multiloop)
 * margin of a MIMO loop, a change in every channel at once, is a μ problem and is not computed: it
 * can be much smaller than every loop-at-a-time margin.
 *
 * @tparam N The plant's inputs, the law's commands
 * @tparam T Scalar
 */
template<size_t N, typename T = double>
struct [[nodiscard]] LoopMarginsResult : LoopMargins<T> {
    damp::array<LoopMargins<T>, N> channel{};                           ///< The margins at each plant input, the other loops closed
    bool                           stable{false};                       ///< The closed loop is stable, but for a mode the law's readings do not show that is at rest
    bool                           success{false};                      ///< status == DesignStatus::ok
    DesignStatus                   status{DesignStatus::not_converged}; ///< ok, or why the margins were not computed

    /** @brief True when the margins were computed (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Whether the margins were computed and meet every margin @p req asks for, at every input. */
    [[nodiscard]] constexpr bool meets(const Require& req) const {
        return success && !(this->phase_margin < static_cast<T>(req.phase_margin)) && !(this->gain_margin_db < static_cast<T>(req.gain_margin_db))
            && !(this->gain_reduction_margin_db < static_cast<T>(req.gain_margin_db)) && !(this->delay_margin < static_cast<T>(req.delay_margin))
            && !(this->disk_margin < static_cast<T>(req.disk_margin)) && !(static_cast<double>(this->Ms) > req.Ms);
    }
};

/**
 * @brief Holds a design's result and the margins its Require checked, `margins`: what a design given
 *        a Require returns.
 *
 * It is the result, so it deploys as one: `Law<kRes, T>`, a runtime built from it, and
 * `static_assert(kRes)` read the result, and `kRes.as<U>()` gives the result alone, in U. A design
 * without a Require returns its result as it was, which carries no margins and computes none.
 *
 * @tparam Result The design's result
 * @tparam N      The plant's inputs
 * @tparam T      Scalar
 */
template<typename Result, size_t N, typename T>
struct [[nodiscard]] WithMargins : Result {
    LoopMarginsResult<N, T> margins{}; ///< The loop's margins on the plant the design was on, which its Require checked
};

/**
 * @brief Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak
 *        sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input.
 *
 * Computes the gain, phase, and delay margins of a controller on its plant, and how sensitive the loop is
 * to an error in the model. The loop is the one the firmware runs: the plant sampled at the law's period with the design's
 * delays and the filter on its reading (the same InputDelay, OutputDelay, and MeasurementFilter
 * among @p opts), closed with the law's tick (`res.to_state_space()`), every limit inactive, and
 * broken at the plant's inputs. A law on a continuous plant designed without a period (a continuous
 * LQ gain) closes on the continuous plant.
 * Give the plant the law was designed on for its own margins, or another, a plant with a changed
 * parameter, to see how the margins move with it: the result says whether the loop is still stable.
 *
 * @code
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto kLqr = design::state_feedback(kPlant, kTs, design::LQRCost{.Q = kQ, .R = kR});
 * constexpr auto kM = design::loop_margins(kPlant, kLqr);
 * static_assert(kM.phase_margin > 45.0 && kM.Ms < 2.0);
 * @endcode
 *
 * A design given a design::Require computes the same margins and carries them as its result's
 * `margins`.
 *
 * A `design::series` runs its law's loop behind its filter: `loop_margins(plant, res.law, MeasurementFilter{res.filter})`
 * measures it, as on a loop with one input and one output a filter on the command and one on the reading
 * have the same margins.
 *
 * A `design::augment` has its terms in the loop, and its own design gives the margins with them: `loop_margins(plant, res)`.
 * A sum with a repetitive controller is refused, as its model would have a state for each sample of the period.
 *
 * @par Algorithm
 * At each of 256 frequencies log-spaced over eight decades, up to the Nyquist frequency π/Ts (on a
 * continuous loop, up to ten times a bound on the closed loop's poles, its largest row sum), and at
 * ω = 0, the loop at the plant's inputs is
 * @f[
 *   L = -K(z)\,\bigl(S (zI - A)^{-1} B + F z^{-1}\bigr), \qquad z = e^{j\omega T_s},
 * @f]
 * with (A, B) the sampled plant, z = S x + F u what the law reads, and K(z) the law's response from
 * its readings to u. A reading is taken before the tick's command, so a feedthrough is of the
 * command before. At input i, the others closed, the loop is @f$ L_i = 1/S_{ii} - 1 @f$ with
 * @f$ S = (I + L)^{-1} @f$. Between two frequencies, a gain crossover (|L| crossing 1), a crossing
 * of the negative real axis, and the bandwidth (|S| rising past 1/√2) are found by bisection on
 * log ω, at most 48 steps each, and the peaks of |S| and |S − 1/2| are refined by golden-section
 * search about their grid points. At z = −1, π/Ts on a sampled loop, L is real as at ω = 0, and a
 * negative one is a crossing too: the gain that takes a closed-loop pole out at −1. The delay states
 * of a Smith predictor are none of A_K's: its law is @f$ K = C/(1 - C E) @f$, C its primary's
 * response and E its models', the delay's whole periods a factor @f$ z^{-d} @f$ of E, so a long
 * delay costs no more. Each margin is the smallest over the crossings: the gain margins
 * the factors that bring a real-axis crossing to −1, the phase margin 180° − |∠L| at a crossover
 * (the closed loop is stable, so the smallest change of phase, lag or lead, that puts L on −1), and
 * the delay margin the lag that does, 180° + ∠L, over its crossover. The disk margin is the balanced
 * one (skew 0),
 * @f$ \alpha = 1/\max_\omega |S - 1/2| @f$.
 *
 * The work is bounded by the grid and the step caps, so it runs on the device as well as at compile
 * time. The stability check that comes first is by the closed loop's eigenvalues in double, and in
 * float by squaring its matrix in double, which needs no eigenvalue solver in flash. A peak
 * narrower than the grid's spacing (32 points a decade: a resonance of damping below about 0.03)
 * can hide between two points, so Ms can read low and the disk margin high there. On the host,
 * analysis::norm_hinf and analysis::disk_margin find the peak to a tolerance, from the
 * Hamiltonian's eigenvalues.
 *
 * @param plant The plant the law closes on, a `StateSpace` or a linearization, continuous or at the law's period.
 * @param res   The law's design, any linear law's result: design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback, or mpc's (its unconstrained law), or design::augment's or feedforward's on one of them.
 * @param opts  Trailing options, in any order, at most one of each kind: the design's InputDelay, OutputDelay, and MeasurementFilter.
 * @return The margins at each plant input and the worst of them (@ref LoopMarginsResult).
 *
 * @par Errors
 * - The design's own status, where it failed.
 * - `invalid_sample_time`: the plant is discrete at another period than the law's, or a continuous law is given a discrete plant, a delay, or a filter. Also a `MeasurementFilter` at another period, or a continuous one on a discrete plant.
 * - `not_stabilizable`: the law does not hold the plant: the closed loop has a pole outside the stability boundary.
 * - `invalid_parameter`: a continuous law reads an output with a feedthrough, an algebraic loop, or a term of a `design::augment` reads one beside a law on the measured state, which does not show it.
 *
 * @note Compare with MATLAB®'s allmargin(L) and diskmargin(L), and python-control's
 *       stability_margins(L), on the loop L at the plant's input.
 * @see "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), §2.4 (gain, phase, and
 *      delay margins, the peak sensitivity, and the bandwidth ω_B) and §9.3 (loop-at-a-time margins)
 * @see "An Introduction to Disk Margins" (Seiler, Packard & Gahinet, 2020), IEEE Control Systems
 *      Magazine 40(5)
 * @see analysis::disk_margin, analysis::loop_metrics for the host's analysis of a loop
 */
template<PlantModel P, typename R, typename... Opts>
[[nodiscard]] constexpr auto loop_margins(const P& plant, const R& res, const Opts&... opts) {
    using T = detail::plant_scalar_t<P>;
    constexpr size_t NU = detail::plant_inputs<P>;
    if constexpr (!detail::check_loop_margins<P, R, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(res);
        (static_cast<void>(opts), ...);
        return LoopMarginsResult<NU, T>{}; // the message says why: nothing further
    } else {
        return detail::margins_on_plant(detail::plant_of(plant), res, opts...);
    }
}

/**
 * @brief Measures a designed law's loop on a step test's FOPDT, its dead time exact: the margins
 *        loop_margins gives on a plant.
 *
 * The plant is @f$K e^{-Ls}/(\tau s + 1)@f$ behind the delays among @p opts, sampled at the law's
 * period: the lag and the fraction of a period of the dead time exact, as `InputDelay` samples it,
 * and the whole periods a factor @f$z^{-d}@f$ of the loop, not states, so a dead time of many
 * periods costs no larger matrices. The closed loop's stability is counted by the encirclements of
 * −1 (the Nyquist criterion) in place of the eigenvalues of d delay states.
 *
 * @code
 * constexpr double kTs = 0.5; // [s]
 * constexpr auto kModel = design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0};
 * constexpr auto kPi = design::pid(design::Parallel{.Kp = 1.2, .Ki = 0.04}, kTs);
 * constexpr auto kM = design::loop_margins(kModel, kPi);
 * static_assert(kM.phase_margin > 45.0);
 * @endcode
 *
 * @par Algorithm
 * The margins are read on loop_margins' grid. The winding count walks 1 + L(z) on the circle
 * @f$ |z| = 1 + 64\varepsilon @f$, which puts a law's integrator inside it, from θ = 0 to π: steps
 * log-spaced in θ, 32 a decade, cut where |L| > 1/2 so that @f$ z^{-d} @f$ turns 1 + L at most π/8
 * a step, and halved where the count turns more than a quarter turn. The phases of the plant's and
 * the law's determinants, which the loop's own solves give, are counted with 1 + L, so their poles
 * cancel, a law's integrator or resonance on the unit circle too, and the closed loop is stable
 * where the count is 0. A Smith predictor's determinant has the loop its primary closes on its own
 * models, so a pole that only the predictor holds is counted too. The walk evaluates the loop at most 32768 times, and a dead
 * time of more than 2²⁰ periods is refused.
 *
 * @param model The FOPDT the law closes on, a step test's fit: its K, its L, and its τ.
 * @param res   The law's design, a SISO law that reads the plant's output: design::pid, pr, lead_lag, adrc, or smith_predictor's, or design::augment's or feedforward's on one of them.
 * @param opts  Trailing options, in any order, at most one of each kind: an InputDelay or an OutputDelay the loop adds to L, and the MeasurementFilter it reads through.
 * @return The margins of the loop (@ref LoopMarginsResult).
 *
 * @par Errors
 * - The design's own status, where it failed.
 * - `invalid_parameter`: the law has no period, the model's τ is not finite and positive or its K is not finite, or the dead time is negative, not finite, or longer than 2²⁰ periods.
 * - `not_stabilizable`: the law does not hold the plant.
 * - `not_converged`: the winding count did not finish in its 32768 evaluations of the loop.
 *
 * @note Compare with MATLAB®'s allmargin(L) on a loop with an InputDelay, which reads the delay's
 *       phase exactly, and its Stable field.
 * @see "Feedback Systems" (Åström & Murray, 2008), §9.2 (the Nyquist criterion)
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the sampling of a system with a
 *      time delay, a fraction of a period among its states
 */
template<typename T, typename R, typename... Opts>
constexpr LoopMarginsResult<1, T> loop_margins(const FOPDT<T>& model, const R& res, const Opts&... opts) {
    if constexpr (!detail::check_fopdt_margins<T, R, Opts...>()) {
        static_cast<void>(model);
        static_cast<void>(res);
        (static_cast<void>(opts), ...);
        return LoopMarginsResult<1, T>{}; // the message says why: nothing further
    } else {
        const auto delayed = detail::delay_seconds<T>(opts...);
        return delayed ? detail::margins_on_fopdt(model, model.L + *delayed, res, detail::filter_of(opts...)) : detail::refused<LoopMarginsResult<1, T>>(DesignStatus::invalid_parameter);
    }
}

} // namespace damp::design

namespace damp::detail {

/** @brief A design with its margins deploys as its result: the type its runtime is looked up by. */
template<typename Result, size_t N, typename T>
struct design_type_of<design::WithMargins<Result, N, T>> {
    using type = Result; ///< The result
};

} // namespace damp::detail

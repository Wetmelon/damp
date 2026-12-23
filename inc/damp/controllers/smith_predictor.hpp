// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file smith_predictor.hpp
 * @brief Smith predictor dead-time compensator: design::smith_predictor(model, Ts, design::InputDelay<N>{θ},
 *        primary, opts...) → SmithPredictorResult → SmithPredictor, any SISO law as the primary
 *
 * Classic structure (Smith 1957): a primary controller @f$C@f$ designed for the
 * delay-free plant model @f$\hat{G}@f$ is wrapped with a parallel model path so the
 * feedback signal seen by @f$C@f$ is free of transport delay when the model matches.
 *
 * Plant: @f$ G_p(s) = G(s)\,e^{-s\theta} @f$. Internal model: the first-order
 * @f$ \hat{G}(s) = K/(\tau s + 1) @f$ under ZOH at @f$T_s@f$, twice: delay-free,
 * @f$\hat{y}^{+} = a\hat{y} + b\,u_k@f$, and with the input delay
 * @f$\theta = d\,T_s + \tau_f@f$ (@f$0 \le \tau_f < T_s@f$) the plant has, exact for a fraction
 * of a sample as discretize's InputDelay is,
 * @f$\hat{y}_d^{+} = a\hat{y}_d + b_{\mathrm{fresh}}u_{k-d} + b_{\mathrm{stale}}u_{k-d-1}@f$.
 * Per tick:
 *
 * @f[
 *   y_{\mathrm{pred}} = y + \hat{y} - \hat{y}_d,\quad
 *   u_k = C(r,\, y_{\mathrm{pred}})
 * @f]
 *
 * then both models step on the command. With @f$a = e^{-T_s/\tau}@f$,
 * @f$b = b_{\mathrm{fresh}} + b_{\mathrm{stale}} = K(1-a)@f$, so the two settle on the same
 * output, and @f$b_{\mathrm{stale}} = 0@f$ for a delay of whole samples.
 *
 * It is the dead-time compensator for a single loop whose delay spans many samples. The
 * state-space laws (LQR, LQI, LQG, LQGI, MPC) take an input delay of N samples in the
 * model `discretize(sys, Ts, design::InputDelay<N>{θ})` returns, one state per delay state. The classic Smith structure is
 * not internally stable for an open-loop unstable plant: the model path ŷ − ŷ_d runs open
 * loop, so the plant's unstable pole stays in the map from a load disturbance to the output.
 *
 * The primary @f$C@f$ is any SisoLaw (default PIController). The design packs a PID designed on
 * the delay-free model for the common process-control path; pass another primary with the
 * design's model when pairing Smith with ADRC, SMC, etc.
 *
 * Example: FOPDT process with a SIMC PI primary
 * @code
 * #include "damp/controllers/smith_predictor.hpp"
 *
 * using namespace damp;
 *
 * constexpr double kTs = 0.1;
 * // Plant G(s) = 1/(5s+1) · e^{−2s}, sampled at 10 Hz: 20 delay states
 * constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0},
 *                                             design::SIMC{.tau_c = 2.0});
 * static constinit SmithPredictor ctrl{sp.as<float>()}; // SmithPredictor<20, float>; a failed design does not compile
 * // In loop: float u = ctrl.step(r, y);
 * @endcode
 *
 * Example: another primary (any SisoLaw) with the design's model
 * @code
 * SmithPredictor smith{ADRC{adrc_design.as<float>()}, sp.as<float>()}; // sp's PID is not used
 * @endcode
 *
 * @see "Closer control of loops with dead time" (Smith, 1957), Chem. Eng. Prog. 53(5)
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.5 (Smith predictor)
 * @see "Control of Dead-time Processes" (Normey-Rico & Camacho, 2007): internal stability of the
 *      Smith structure on unstable plants
 * @see design::SIMC for the delay-free PI tuning used by the FOPDT designer
 * @see SisoLaw, Cascade — same primary/composition shape
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export
#include "damp/controllers/detail/smith_model.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp {
namespace design {

/**
 * @brief Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant
 *        model, and the input delay.
 *
 * Produced by `design::smith_predictor`. Its `PIDResult` is the primary, designed on the delay-free
 * model. Construct `SmithPredictor` from this result alone (its primary is then a `PIController`),
 * or from another primary and this result, which then gives the model alone.
 *
 * @tparam T     Scalar type (design default: double)
 * @tparam N     Delay states: the longest delay the runtime holds, in samples (the InputDelay's N)
 * @tparam Parts What the design holds beyond its model (damp::Holds): Holds::point, about an operating point, its primary's (an OperatingPoint option)
 */
template<typename T = double, size_t N = 1, Holds Parts = Holds::none>
struct [[nodiscard]] SmithPredictorResult {
    PIDResult<T, Parts> pid{}; ///< Primary PID, designed on the delay-free model at Ts, about the design's operating point where it took one

    T            a{T{0}};                             ///< Discrete first-order model pole a = exp(−Ts/τ)
    T            b{T{0}};                             ///< Delay-free model's gain on u[k], K(1 − a) (ZOH)
    T            b_fresh{T{0}};                       ///< Delayed model's gain on u[k−d], the input held from τf to the end of the period
    T            b_stale{T{0}};                       ///< Delayed model's gain on u[k−d−1], the input held before τf (0 for a delay of whole samples)
    size_t       delay_samples{0};                    ///< Whole-sample delay count d (≤ N)
    T            Ts{T{0}};                            ///< Fixed-rate tick sample period [s]
    T            K{T{0}};                             ///< Continuous plant static gain K, times a MeasurementFilter's gain at DC
    T            tau{T{0}};                           ///< Continuous plant time constant τ [s]
    T            delay{T{0}};                         ///< The delayed model's delay θ = d·Ts + τf [s]: the InputDelay's, and a MeasurementFilter's low-frequency delay
    bool         success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert all scalar fields to another precision
     * @tparam U Target scalar type
     */
    template<typename U>
    constexpr SmithPredictorResult<U, N, Parts> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief The continuous primary C(s): the packed PID's gains
     *
     * The delay is not in this rational map (Smith hides θ from C): C(s) is
     * `primary_pid().to_continuous_transfer_function()`. Failed designs, and a result whose Ts is
     * not finite and positive, return a zero PID.
     */
    constexpr PIDGains<T> primary_pid() const { return (success && damp::finite_positive(Ts)) ? pid.gains : PIDGains<T>{}; }

    /**
     * @brief The law as a discrete state-space block from [r; y] to u, what design::close_loop and the
     *        margins close on the plant
     *
     * The runtime's tick with the packed PID as the primary, which reads y + ŷ − ŷ_d. States: the PID's
     * two (PIDResult::to_state_space), the model's ŷ, the delayed model's ŷ_d, then the last N commands,
     * the newest first. The limits are not part of it. A failed design is the zero system.
     */
    [[nodiscard]] constexpr StateSpace<N + 4, 2, 1, T> to_state_space() const {
        constexpr size_t        NX = N + 4;
        StateSpace<NX, 2, 1, T> out{.Ts = Ts};
        if (!success) {
            return out;
        }
        const auto C = pid.to_state_space();
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                out.A(i, j) = C.A(i, j);
                out.B(i, j) = C.B(i, j);
            }
            out.A(i, 2) = C.B(i, 1);
            out.A(i, 3) = -C.B(i, 1);
            out.C(0, i) = C.C(0, i);
        }
        out.C(0, 2) = C.D(0, 1);
        out.C(0, 3) = -C.D(0, 1);
        out.D = C.D;
        //! Row i takes gain·u_{k−d}: this tick's command, or the one d ticks back among the last N.
        const auto feed = [&out](size_t i, size_t d, T gain) {
            if (d > N) {
                return;
            }
            if (d > 0) {
                out.A(i, 3 + d) += gain;
                return;
            }
            for (size_t j = 0; j < NX; ++j) {
                out.A(i, j) += gain * out.C(0, j);
            }
            for (size_t j = 0; j < 2; ++j) {
                out.B(i, j) += gain * out.D(0, j);
            }
        };
        out.A(2, 2) = a;
        feed(2, 0, b);
        out.A(3, 3) = a;
        feed(3, delay_samples, b_fresh);
        feed(3, delay_samples + 1, b_stale);
        for (size_t i = 0; i < N; ++i) {
            feed(4 + i, i, T{1});
        }
        return out;
    }

    /** @brief Delay-free FO model Ĝ(s) = K / (τ s + 1). */
    [[nodiscard]] constexpr TransferFunction<1, 2, T> plant_tf() const {
        return TransferFunction<1, 2, T>{
            .num = {K},
            .den = {tau, T{1}},
        };
    }
};

namespace detail {

/**
 * @brief The options design::smith_predictor takes after its primary: its PID's but the InputDelay,
 *        which is the predictor's own positional argument. The Require and the MeasurementFilter are the
 *        predictor's; it forwards the others to design::pid and its check.
 */
using smith_predictor_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup, kind::MeasurementFilter, kind::OperatingPoint, kind::Require>;

/** @brief Whether @p P is a PID in gains you have (Parallel, Standard), which design::pid takes in place of a model and a rule. */
template<typename P>
inline constexpr bool is_pid_gain_form = false;

/** @brief Parallel is. */
template<typename U>
inline constexpr bool is_pid_gain_form<Parallel<U>> = true;

/** @brief Standard is. */
template<typename U>
inline constexpr bool is_pid_gain_form<Standard<U>> = true;

/** @brief The primary @p pid packed with the model of @p model and @p seconds at @p Ts in N delay states; the first refusal's status. */
template<size_t N, typename T, Holds Parts>
constexpr SmithPredictorResult<T, N, Parts> smith_result(const PIDResult<T, Parts>& pid, const FOPDT<T>& model, T seconds, T Ts) {
    using Result = SmithPredictorResult<T, N, Parts>;
    const auto m = smith_model(model.K, model.tau, seconds, Ts, N);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    if (model.L != T{0} || !damp::isfinite(model.L)) {
        return refused<Result>(DesignStatus::invalid_parameter); // the dead time is the InputDelay's
    }
    if (!pid.success) {
        return refused<Result>(pid.status);
    }
    Result out{
        .pid = pid,
        .a = m.a,
        .b = m.b,
        .b_fresh = m.b_fresh,
        .b_stale = m.b_stale,
        .delay_samples = m.delay_samples,
        .Ts = Ts,
        .K = model.K,
        .tau = model.tau,
        .delay = seconds,
    };
    set_status(out, DesignStatus::ok);
    return out;
}

/**
 * @brief design::smith_predictor without its Require, the filter on its reading apart (NoFilter: none):
 *        the checks, the primary's design on the delay-free model, and the predictor's model
 *
 * The filter F is in the plant's reading and not in the models, so the delayed model takes it as
 * read_through does, a gain at DC and a delay, and ŷ_d matches the filtered reading of an exact plant
 * well below F's cutoff. What is left, (F(jω) − F(0)e^{−jωθ_f})G(jω)e^{−jωθ}, is of second order in ωθ_f,
 * where a model without the filter leaves the whole lag in the primary's feedback.
 */
template<typename T, size_t N, typename S, typename Primary, typename Filter, typename... Opts>
constexpr SmithPredictorResult<T, N, part_if(option_count<kind::OperatingPoint, Opts...> > 0, Holds::point)> smith_design(
    const FOPDT<T>&          model,
    damp::type_identity_t<T> Ts,
    const InputDelay<N, S>&  delay,
    const Primary&           primary,
    const Filter&            filter,
    const Opts&... opts
) {
    static_assert(detail::channel_delays<S, 1>, "A Smith predictor has one input: InputDelay<N>{theta}, a scalar delay.");
    constexpr bool kAmigo = damp::is_same_v<Primary, AMIGO>;
    static_assert(
        !kAmigo,
        "AMIGO tunes on the dead time L > 0, and a Smith predictor's primary sees the delay-free plant (L = 0): "
        "SIMC{.tau_c = ...} tunes it, or give the gains you have, Parallel{...} or Standard{...}."
    );
    constexpr bool kPrimary = kAmigo || detail::is_simc<Primary> || detail::is_pid_gain_form<Primary>;
    static_assert(
        kPrimary,
        "A Smith predictor's primary is the argument after the model, Ts and the delay: SIMC{.tau_c = ...} on the delay-free plant, "
        "or the gains you have, Parallel{...} or Standard{...}. Its options follow it, smith_predictor(model, Ts, delay, primary, opts...); "
        "the form without a primary (SIMC's PI, tau_c = tau) takes none."
    );
    constexpr bool kSecondDelay = detail::option_count<kind::InputDelay, Opts...> > 0;
    static_assert(
        !kSecondDelay,
        "A Smith predictor's delay is its third argument, smith_predictor(model, Ts, InputDelay<N>{theta}, primary, opts...): "
        "its primary is tuned on the delay-free plant and takes none."
    );
    constexpr bool kPointed = detail::option_count<kind::OperatingPoint, Opts...> > 0;
    using Result = SmithPredictorResult<T, N, detail::part_if(kPointed, Holds::point)>;
    FOPDT<T>           read{.K = model.K, .L = detail::channel_seconds<T>(delay.seconds, 0), .tau = model.tau}; // the plant with its delay, as the reading shows it
    const DesignStatus through = detail::read_through(read, filter, Ts);
    const T            seconds = read.L;
    const FOPDT<T>     plant{.K = read.K, .L = model.L, .tau = model.tau}; // delay-free: smith_result refuses an L
    if constexpr (kAmigo || !kPrimary || kSecondDelay) {
        static_cast<void>(primary); // the message says why: nothing further
        (static_cast<void>(opts), ...);
        return Result{};
    } else if (through != DesignStatus::ok) {
        return detail::refused<Result>(through);
    } else if constexpr (detail::is_pid_gain_form<Primary> && kPointed) {
        // The gains refuse a point of their own (no plant): the point is the model's, the FOPDT's, and the PID's options the rest.
        detail::check_siso_options<detail::smith_predictor_options, Opts...>();
        if constexpr (detail::check_model_point<detail::PidModel::step_test, Opts...>()) {
            const auto gains = detail::pid_with(Ts, [&](const detail::PIDOptions<T>& /*o*/) { return detail::pid_gains_tuning(primary); }, opts...);
            return detail::smith_result<N>(detail::pid_about(gains, detail::pid_model_point<T>(opts...)), plant, seconds, Ts);
        } else {
            return Result{};
        }
    } else if constexpr (detail::is_pid_gain_form<Primary>) {
        return detail::smith_result<N>(design::pid(primary, Ts, opts...), plant, seconds, Ts);
    } else {
        SIMC<T> rule{.mode = primary.mode};
        rule.tau_c = simc_time_constant(primary, held_dead_time(seconds, Ts)); // left out, as design::pid on the plant with its delay would take it
        return detail::smith_result<N>(design::pid(FOPDT<T>{.K = plant.K, .L = T{0}, .tau = plant.tau}, Ts, rule, opts...), plant, seconds, Ts);
    }
}

} // namespace detail

/**
 * @brief Designs a Smith predictor for a first-order plant with input dead time, its primary a PID
 *        tuned on the delay-free model or given by its gains.
 *
 * Designs a Smith predictor, the dead-time compensator for a single loop whose delay spans many
 * samples. Use it on a stable plant whose dead time is as long as its lag or longer, where a PID
 * tuned on the delay would be slow. It wraps a primary controller, designed for the delay-free
 * plant, with a parallel model path. The feedback the primary sees is then free of the delay when the model matches the plant.
 * The classic structure is not internally stable for an open-loop unstable plant: the model path
 * runs open loop, so the plant's unstable pole stays in the map from a load disturbance to the
 * output. Deploy as `Law<kRes, T>`, or construct a `SmithPredictor` with the result's PID or another
 * SISO law as its primary. The state-space laws (`LQR`, `LQI`, `LQG`, `LQGI`, `MPC`) take an
 * `InputDelay` in their own model instead, at the cost of one state per delay state.
 *
 * Give the delay-free plant @f$K / (\tau s + 1)@f$ as `FOPDT{.K, .tau}`, with `L = 0`. The dead time
 * goes in the `InputDelay<N>{theta}`, with @f$\theta \le N T_s@f$, and the model is exact for a
 * fraction of a sample. `N` is the number of delay states the runtime holds, and `SmithPredictor`
 * deduces it. A step test's `FOPDT{.K, .L, .tau}` moves its dead time into the delay:
 * `FOPDT{.K, .tau}` and `InputDelay<N>{L}`, with @f$N \ge L / T_s@f$.
 *
 * The primary is `design::pid` on the delay-free model at `Ts`: the rule `SIMC`, or the gains you
 * have, `Parallel` or `Standard`. Each takes the PID's options after it. `SIMC`'s `.tau_c` left out is the
 * plant's dead time, θ and the hold's half period, Ts/2, as on `design::pid`. A smaller one is faster, as the
 * predictor takes θ out of the loop, and tolerates less error in the modeled delay. Anything else in the
 * primary's place does not compile: `AMIGO`, which needs a dead time `L > 0`, another rule, or an
 * option given without a primary. The message says what the place takes.
 *
 * @code
 * constexpr double kTs = 0.1;
 * constexpr auto sp = design::smith_predictor(
 *     design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0}, design::SIMC{.tau_c = 2.0},
 *     design::ActuatorLimits{.lower = {0.0}, .upper = {10.0}});
 *
 * static constinit Law<sp, float> smith; // each tick: u = smith.step(r, y);
 * // A PI you have in place of the SIMC rule
 * constexpr auto sp_pi = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, kTs, design::InputDelay<10>{1.0},
 *                                                design::Parallel{.Kp = 2.0, .Ki = 0.4});
 * @endcode
 *
 * @note Compare with the textbook Smith structure: the primary controller is designed
 *       for @f$G(s)@f$ alone, and the dead time is compensated by the parallel model path.
 *
 * @param model Delay-free first-order plant K/(τs + 1), requiring L = 0.
 * @param Ts Controller sample period [s], finite and positive, converted to the model's scalar type.
 * @param delay Input delay θ [s], 0 ≤ θ ≤ N·Ts, in N delay states: a scalar, as there is one input (a ColVec does not compile).
 * @param primary PID tuning rule on the delay-free model (SIMC), or the PID's gains (Parallel, Standard).
 * @param opts Trailing options for the primary PID, in any order, at most one of each kind.
 * @return Design result (@ref SmithPredictorResult) holding the primary PID's design, the sampled
 *         model's coefficients, and the delay in whole samples.
 *
 * @par Options
 * - `ActuatorLimits`: the primary's. The command `step()` returns is the primary's, clamped into
 *   them, and the primary's memory holds against that clamp. Both models run on the clamped command.
 * - `ActuatorRateLimits`: the primary's. The primary holds against that clamp, and both models run
 *   on the clamped command.
 * - `DerivativeFilter`, `SetpointWeights`, `AntiWindup`: the primary PID's, as on `design::pid` with
 *   `SIMC`, `Parallel`, or `Standard`.
 * - `MeasurementFilter`: the filter on the reading, ahead of `step(r, y)`. The predictor compares the
 *   reading with its delayed model, so that model takes the filter as `design::pid`'s rules do, a dead
 *   time: its low-frequency delay, 1/(2π·fc) for a first-order low-pass, added to θ, and its gain at DC
 *   on `K`. The predictor then takes the filter's lag out of the feedback with the delay, and the runtime
 *   is the same. `SIMC`'s `.tau_c` left out has the lag in it. The `N` delay states hold both: give
 *   `InputDelay<N>` an `N` of at least the two over `Ts`. A `Require` measures the loop with the filter itself.
 * - `OperatingPoint`: the loop's point where the step test ran, `{.x = {}, .u = {u_op}, .y = {y_op}}`, which
 *   the `FOPDT` is a deviation model about: `.u` 0 where left out, `.y` required, and an `.x` refused
 *   at compile time. The primary PID is about it, as on `design::pid`, with gains you have too, and
 *   the models run on the command less `u_op`: `step(r, y)`, the limits, `model_output()`, and
 *   `operating_point()` are absolute, and at rest at the point the command is `u_op`.
 * - `Require`: the predictor's own, never its primary's: on the loop it runs, the model K/(τs + 1)
 *   sampled at `Ts` behind the delay, exact, and read through the `MeasurementFilter`, closed with
 *   the primary and both models, as `design::loop_margins` on an `FOPDT` measures it. It can
 *   hold less than the primary's loop on the delay-free model, as the predictor takes the delay out
 *   of the feedback only where its model's matches the plant's.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive, or a `MeasurementFilter` is designed at another period.
 * - `invalid_parameter`: `K` is zero or not finite, `tau` is not finite and positive, `L` is not 0,
 *   the delay is outside `[0, N * Ts]`, or a gain of the sampled model is not finite or `b` is 0.
 *   Also an operating point with an entry that is not finite, or a `MeasurementFilter` whose delay with θ is
 *   longer than `N * Ts`.
 * - `bad_filter`: a `MeasurementFilter` that is not stable, blocks DC, or leads at low frequency, which no
 *   dead time stands for. One whose own design failed gives its status.
 * - Any status of `design::pid`, where it refuses the primary.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * The plant is the delay-free plant G behind the input delay θ:
 * @f[
 *   G_p(s) = G(s)\,e^{-s\theta},\qquad \theta = d\,T_s + \tau_f,\quad 0 \le \tau_f < T_s .
 * @f]
 * The internal model is the first-order @f$\hat{G}(s) = K/(\tau s + 1)@f$ under ZOH at @f$T_s@f$. The
 * predictor runs it twice, without the delay and with it:
 * @f[
 *   \hat{y}^{+} = a\hat{y} + b\,u_k,\qquad
 *   \hat{y}_d^{+} = a\hat{y}_d + b_{\mathrm{fresh}}\,u_{k-d} + b_{\mathrm{stale}}\,u_{k-d-1} .
 * @f]
 * The delayed model is exact for a fraction of a sample, as `discretize`'s `InputDelay` is. Each tick
 * takes the delay out of the feedback and runs the primary controller @f$C@f$ on it,
 * @f[
 *   y_{\mathrm{pred}} = y + \hat{y} - \hat{y}_d,\qquad
 *   u_k = C(r,\, y_{\mathrm{pred}}),
 * @f]
 * then steps both models on the command @f$u_k@f$. Here @f$a = e^{-T_s/\tau}@f$ and
 * @f$b = b_{\mathrm{fresh}} + b_{\mathrm{stale}} = K(1 - a)@f$, so the two models settle on the same
 * output, and @f$b_{\mathrm{stale}} = 0@f$ for a delay of whole samples.
 *
 * With a `MeasurementFilter` @f$F(s)@f$ on y, the reading of an exact plant is @f$F G\,e^{-s\theta}u@f$, and
 * the delayed model runs at the gain @f$K F(0)@f$ and the delay @f$\theta + \theta_f@f$, with
 * @f[
 *   F(s) \approx F(0)\,e^{-\theta_f s},\qquad \theta_f = -F'(0)/F(0),
 * @f]
 * as on `design::pid`. What the predictor leaves in the feedback is of second order in
 * @f$\omega\theta_f@f$, where a model without the filter leaves the lag itself.
 *
 * @see "Closer control of loops with dead time" (Smith, 1957), Chem. Eng. Prog. 53(5)
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.5 (Smith predictor)
 * @see "Control of Dead-time Processes" (Normey-Rico & Camacho, 2007): internal stability of the
 *      Smith structure on unstable plants
 * @see design::SIMC — delay-free SIMC tuning (the hold's half period its only dead time)
 */
template<typename T, size_t N, typename S, typename Primary, typename... Opts>
constexpr detail::required_t<SmithPredictorResult<T, N, detail::part_if(detail::option_count<kind::OperatingPoint, Opts...> > 0, Holds::point)>, 1, T, Opts...> smith_predictor(
    const FOPDT<T>&          model,
    damp::type_identity_t<T> Ts,
    const InputDelay<N, S>&  delay,
    const Primary&           primary,
    const Opts&... opts
) {
    detail::at_most_one<kind::Require, detail::option_count<kind::Require, Opts...>>();
    detail::at_most_one<kind::MeasurementFilter, detail::option_count<kind::MeasurementFilter, Opts...>>();
    const auto design = [&](const auto&... rest) { return detail::smith_design(model, Ts, delay, primary, detail::filter_of(opts...), rest...); };
    const auto unfiltered = [&](const auto&... kept) { return detail::call_without<kind::MeasurementFilter>(design, kept...); };
    const auto res = detail::call_without<kind::Require>(unfiltered, opts...);
    if constexpr (detail::asks_no_margins<Opts...>) {
        return res;
    } else {
        const T dead = detail::channel_seconds<T>(delay.seconds, 0); // the plant's own, without the filter's
        return detail::required_by<1, T>(res, [&] { return detail::margins_on_fopdt(model, dead, res, detail::filter_of(opts...)); }, opts...);
    }
}

/**
 * @brief Designs a Smith predictor for a first-order plant with input dead time, its primary a SIMC
 *        PI on the delay-free model with τc = τ.
 *
 * Shorthand for `smith_predictor(model, Ts, delay, design::SIMC{.tau_c = model.tau})`. It takes no
 * options: to give some, name the primary first, `smith_predictor(model, Ts, delay, primary, opts...)`.
 * It is refused with the same statuses as that overload.
 *
 * @param model Delay-free first-order plant K/(τs + 1), requiring L = 0.
 * @param Ts Controller sample period [s], finite and positive, converted to the model's scalar type.
 * @param delay Input delay θ [s], 0 ≤ θ ≤ N·Ts, in N delay states: a scalar, as there is one input (a ColVec does not compile).
 * @return Design result (@ref SmithPredictorResult) holding the primary PI's design, the sampled
 *         model's coefficients, and the delay in whole samples.
 */
template<typename T, size_t N, typename S>
constexpr SmithPredictorResult<T, N> smith_predictor(const FOPDT<T>& model, damp::type_identity_t<T> Ts, const InputDelay<N, S>& delay) {
    return smith_predictor(model, Ts, delay, SIMC<T>{.tau_c = model.tau, .mode = PIDMode::PI});
}

/** @brief Refuses a call without `Ts`. */
template<typename T, size_t N, typename S, typename... Rest>
constexpr auto smith_predictor(const FOPDT<T>& model, const InputDelay<N, S>& delay, const Rest&... rest) {
    detail::refuse_without_ts<T, Rest...>();
    return smith_predictor(model, T{0}, delay, rest...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs a Smith predictor: a primary controller on the plant's output with the dead time
 *        taken out of the feedback.
 *
 * It runs the design's first-order model twice on the commands, without the delay (ŷ) and with it
 * (ŷ_d). The primary controller ticks on `y + ŷ − ŷ_d`, the measurement as it would be without the
 * dead time.
 *
 * @code
 * constexpr double kTs = 0.1;
 * constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0});
 * static constinit SmithPredictor smith{kRes.as<float>()};
 * // each tick:
 * float u = smith.step(r, y);
 * @endcode
 *
 * @par The primary
 * `SmithPredictor smith{res}` runs the design's PID as a `PIController`, and refuses one with a
 * derivative. For a full PID, name the primary or use `Law<kRes, T>`, whose primary has the terms
 * the design needs. `SmithPredictor smith{primary, res}` runs any other SISO law, such as an ADRC,
 * on the design's model, and the design's own PID is not used.
 *
 * The predictor's command is its primary's, so the limits are the primary's:
 * `actuator_limits()`, the other getters, and `set_limits()` forward to it. The gains are retuned through it too,
 * `smith.primary().set_gains(g)`. The models run on the clamped command.
 *
 * @par About an operating point
 * A design with an `OperatingPoint` runs about it, its primary's: r, y, the command, the limits, and
 * the models' outputs are absolute, and the models and the commands in flight are held less the
 * point inside. `set_operating_point(op)` moves it, and `reset()` leaves the models at rest there.
 *
 * @par Handing over
 * While another source drives the plant (an operator, another law), call `track(u, r, y)` in place
 * of `step(r, y)`. Both models run on u, and the primary tracks u at the prediction the next `step`
 * forms.
 *
 * @par A design that failed
 * A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()`
 * false, and `step()` returns 0.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick: the primary on y + ŷ − ŷ_d, then both models on its command |
 * | track(u, r, y) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command: the models and the primary take it |
 * | actuator_limits(), actuator_rate_limits(), integral_limits(), disturbance_limits(), demand_limit() | the primary's limits, those it has |
 * | set_limits(opts...) | changes the primary's limits given, and keeps the others |
 * | operating_point(), set_operating_point(op) | the point the predictor works about, its primary's, on a design about one; moves it at run time |
 * | primary() | the primary controller |
 * | model_output(), delayed_model_output() | ŷ, the model's output without the delay; ŷ_d, with it |
 * | last_command(), sample_time() | the last command; the primary's sample period |
 * | valid(), reset() | whether the design and the primary run; clears the models (at rest at the point, about one), the commands, and the primary |
 *
 * @tparam N        Delay states: the longest delay it holds, in samples, the `N` of the
 *                  design's `InputDelay<N>`
 * @tparam T        Scalar type (default: float)
 * @tparam Primary  The primary controller, any SISO law (default: a PIController)
 * @tparam Gains    Where the model lives: in the object (void, the default), or as `Law<kRes, T>`
 *                  and its `::Tunable` name it
 *
 * @see design::smith_predictor
 * @see SisoLaw
 * @see "Closer control of loops with dead time" (Smith, 1957), Chem. Eng. Prog. 53(5)
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.5 (Smith predictor)
 */
template<size_t N, typename T = float, typename Primary = PIController<T>, typename Gains = void>
    requires SisoLaw<Primary, T>
class SmithPredictor {
    static_assert(N >= 1, "SmithPredictor holds at least one delay state, as InputDelay<N> does.");
    using Store = detail::gain_store_t<Gains, detail::SmithGainSet<T>>; ///< The model's storage
    using GainSet = Store::Set;                                         ///< The set it holds: its type says which terms
    static constexpr bool kHeld = !Store::constant;                     ///< The model is members

public:
    static constexpr bool kPoint = requires(const Primary& p) { p.operating_point(); }; ///< The predictor works about its primary's operating point

private:
    friend struct detail::Access; // the hooks Cascade reads, and the model and the commands a converting constructor copies

    /** @brief Whether the predictor holds a limit of the option kind @p Kind: its primary's (detail::Access::holds_limit). */
    template<typename Kind>
    static constexpr bool holds_limit = detail::Access::holds_limit<Primary, Kind>;

    // ---- members ------------------------------------------------------------------------

    Primary                     primary_{};       ///< The primary law, tuned on the delay-free model
    damp::array<T, N + 1>       ring_{};          ///< The last N + 1 commands, the newest at head_, less u_op about a point
    size_t                      head_{0};         ///< Slot of the newest command
    [[no_unique_address]] Store k_{};             ///< The model's pole, gains, and whole samples of delay: members, or no storage on a constexpr design's Law<kRes, T>
    T                           y_hat_{T{0}};     ///< ŷ: the delay-free model's output, less y_op about a point
    T                           y_delayed_{T{0}}; ///< ŷ_d: the delayed model's output, what the measurement matches when the model is exact, less y_op about a point
    T                           u_cmd_{T{0}};     ///< The command the last step() returned, or the input track() recorded

    /** @brief Design succeeded, d ≤ N, the model finite, and b ≠ 0; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<GainSet::checked> valid_{false};

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned. */
    constexpr SmithPredictor() = default;

    /** @brief Runs a design in another scalar, converted to `T`. */
    template<typename U, size_t M, Holds Parts>
        requires(!damp::is_same_v<U, T>) && (M <= N) && damp::constructible_from<Primary, const design::PIDResult<T, Parts>&>
    constexpr SmithPredictor(const design::SmithPredictorResult<U, M, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SmithPredictor(damp::as<T>(result)) {}

    /**
     * @brief Runs a design of `design::smith_predictor`, its PID as the primary.
     *
     * The primary has to be a PID type, and one of fewer terms refuses a design that needs more. A
     * design of fewer delay states than `N` fits. A failed design does not compile when it is
     * constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.
     */
    template<size_t M, Holds Parts>
        requires(M <= N) && damp::constructible_from<Primary, const design::PIDResult<T, Parts>&>
    constexpr SmithPredictor(const design::SmithPredictorResult<T, M, Parts>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SmithPredictor(Primary(result.pid), result) {}

    /**
     * @brief Runs a primary controller of your own on a design's model.
     *
     * The models run about the primary's operating point, where it has one. A design about a point
     * needs a primary about one, a PID designed with it: the point would be lost on another.
     *
     * @param primary The primary controller, any SISO law. The design's PID is not used.
     * @param model   The design whose model, delay, and sample period the predictor runs on
     */
    template<size_t M, Holds Parts>
        requires(M <= N)
    constexpr SmithPredictor(const Primary& primary, const design::SmithPredictorResult<T, M, Parts>& model)
        : primary_(primary), u_cmd_(primary_.last_command()), valid_(model.success && take(model.a, model.b, model.b_fresh, model.b_stale, model.delay_samples)) {
        static_assert(
            !detail::has(Parts, Holds::point) || kPoint,
            "The design is about an operating point, which this primary does not hold: give a primary about it, "
            "a PID designed with the same OperatingPoint (its operating_point()), or construct from the design alone."
        );
        if (!model.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(model.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a model built by hand that is not finite, or b = 0
        }
    }

    /**
     * @brief Copies a predictor, with its live state, from another scalar or from a `Law<kRes, T>`.
     *
     * @tparam U         Source scalar type
     * @tparam PrimaryU  Source primary type, which @p Primary can be built from
     * @tparam G         Where the source's model lives
     */
    // Through detail::Access, which every specialization befriends: a constrained friend would redeclare this class without its requires clause.
    template<typename U, typename PrimaryU, typename G>
    constexpr explicit SmithPredictor(const SmithPredictor<N, U, PrimaryU, G>& other)
        requires(damp::constructible_from<Primary, const PrimaryU&> && kHeld)
        : primary_(other.primary()),
          head_(detail::Access::ring_head(other)),
          y_hat_(static_cast<T>(detail::Access::model_states(other).y_hat)),
          y_delayed_(static_cast<T>(detail::Access::model_states(other).y_delayed)),
          u_cmd_(static_cast<T>(other.last_command())) {
        for (size_t i = 0; i < N + 1; ++i) {
            ring_[i] = static_cast<T>(detail::Access::commands_in_flight(other)[i]);
        }
        const auto held = detail::Access::model_gains(other);
        valid_ = other.valid()
              && take(
                     static_cast<T>(detail::Access::model_pole(other)),
                     static_cast<T>(detail::Access::model_gain(other)),
                     static_cast<T>(held.fresh),
                     static_cast<T>(held.stale),
                     detail::Access::delay_samples(other)
              );
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick and returns the command.
     *
     * The primary runs on `y + ŷ − ŷ_d`, then both models step on its command.
     *
     * @param r Reference
     * @param y Measurement of the plant, with its dead time
     * @return The command u; 0 on a predictor that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        const T u = primary_.step(r, predicted(y));
        advance(u);
        u_cmd_ = u;
        return u;
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant, so that the
     *        next command starts from @p u.
     *
     * Both models step on @p u, then the primary tracks @p u at the prediction the next `step`
     * forms from @p y. A `step` at the same @p r and @p y then returns what the primary's own
     * `track` lands on: @p u clamped into its limits, for a primary with an integral.
     *
     * @param u The input applied to the plant
     * @param r Reference
     * @param y Measurement
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        advance(u);
        primary_.track(u, r, predicted(y));
        u_cmd_ = u;
    }

    /**
     * @brief Records the input the plant received, so that the models follow the plant and the
     *        primary does not wind up.
     *
     * The models take @p u_sat in place of the command just sent. Otherwise they would predict an
     * output the plant never produces. The primary is told the same. `last_command()` keeps the
     * command `step()` returned.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the law's command before the clamp
     *
     * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.5
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        const T applied = from_point(u_sat);
        const T excess = applied - ring_[head_];
        y_hat_ += k_->b * excess;
        if (k_->delay_samples == 0) {
            y_delayed_ += k_->b_fresh * excess; // no whole sample of delay: the delayed model has already stepped on this command
        }
        ring_[head_] = applied;
        primary_.back_calculate(u_sat, u_ff);
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the primary's limits on the command. */
    [[nodiscard]] constexpr auto actuator_limits() const { return primary_.actuator_limits(); }

    /** @brief Returns the primary's limits on the command's rate. */
    [[nodiscard]] constexpr auto actuator_rate_limits() const
        requires requires(const Primary& p) { p.actuator_rate_limits(); }
    {
        return primary_.actuator_rate_limits();
    }

    /** @brief Returns the primary's limits on the integral term, on one that has it. */
    [[nodiscard]] constexpr auto integral_limits() const
        requires requires(const Primary& p) { p.integral_limits(); }
    {
        return primary_.integral_limits();
    }

    /** @brief Returns the primary's limits on the disturbance estimate, on one that has it: an ADRC, or an LQG with a disturbance model. */
    [[nodiscard]] constexpr auto disturbance_limits() const
        requires requires(const Primary& p) { p.disturbance_limits(); }
    {
        return primary_.disturbance_limits();
    }

    /** @brief Returns the primary's limit on what its gain's outer terms ask of one state, on an LQ law. */
    [[nodiscard]] constexpr auto demand_limit() const
        requires requires(const Primary& p) { p.demand_limit(); }
    {
        return primary_.demand_limit();
    }

    /**
     * @brief Changes the primary's limits given, from the next tick on, and keeps the others.
     *
     * It takes the options that the primary's `set_limits` takes, `ActuatorLimits`, `ActuatorRateLimits`,
     * and `IntegralLimits` on a PID, or `DisturbanceLimits` on an ADRC, and refuses them (false, nothing changed) as it does.
     *
     * @param opts The limits to change
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename... Opts>
        requires requires(Primary& p, const Opts&... o) { p.set_limits(o...); }
    [[nodiscard]] constexpr bool set_limits(const Opts&... opts) {
        return primary_.set_limits(opts...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the command of the last `step()`, or the input the last `track()` recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief Returns the primary's sample period [s], at which the predictor ticks. */
    [[nodiscard]] constexpr T sample_time() const
        requires requires(const Primary& p) { p.sample_time(); }
    {
        return primary_.sample_time();
    }

    /** @brief Clears the primary, the commands in flight, and both models. */
    constexpr void reset() {
        primary_.reset();
        for (auto& u : ring_) {
            u = T{0};
        }
        head_ = 0;
        y_hat_ = T{0};
        y_delayed_ = T{0};
        u_cmd_ = primary_.last_command(); // at rest: 0, or u_op about a point
    }

    /**
     * @brief Returns whether the predictor and its primary run.
     *
     * False when default-constructed, and when built from a failed design: `step()` then returns 0.
     */
    [[nodiscard]] constexpr bool valid() const { return valid_ && primary_.valid(); }

    /** @brief Returns ŷ, the output of the model without the delay, in y's units (y_op at rest about a point). */
    [[nodiscard]] constexpr T model_output() const { return to_point(y_hat_); }
    /** @brief Returns ŷ_d, the output of the model with the delay, in y's units: the measurement itself where the model is exact. */
    [[nodiscard]] constexpr T delayed_model_output() const { return to_point(y_delayed_); }

    // ---- operating point ----------------------------------------------------------------

    /** @brief Returns the operating point the predictor works about, its primary's: u_op and y_op. */
    [[nodiscard]] constexpr auto operating_point() const
        requires kPoint
    {
        return primary_.operating_point();
    }

    /**
     * @brief Moves the predictor to another operating point, from the next tick on.
     *
     * @p op is the plant's point, which the primary takes (its `.u`, 0 when left out, and its `.y`).
     * The models and the commands in flight stay where they are, from the point, as the primary's
     * integral does. Refused (false, nothing changed) for an entry that is not finite. Absent on a
     * `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename Point>
        requires(kPoint && requires(Primary& p, const Point& op) { p.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        return primary_.set_operating_point(op);
    }
    /** @brief Returns the primary controller, to retune it or to read its state. */
    [[nodiscard]] constexpr Primary& primary() { return primary_; }
    /** @brief Returns the primary controller, to retune it or to read its state. */
    [[nodiscard]] constexpr const Primary& primary() const { return primary_; }

private:
    // ---- installing a design ------------------------------------------------------------

    /**
     * @brief Store the model of pole @p a, gains @p b, @p b_fresh, @p b_stale, and @p d whole
     *        periods when it runs in N delay states; on a `constexpr` design's Law<kRes, T>, whose model is
     *        the type's, whether it does
     */
    [[nodiscard]] constexpr bool take(T a, T b, T b_fresh, T b_stale, size_t d) {
        const auto set = detail::smith_gain_set<N, GainSet::checked, GainSet::parts>(a, b, b_fresh, b_stale, d);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_.set = *set;
        }
        return true;
    }

    // ---- the tick -----------------------------------------------------------------------

    /** @brief The command @p u as the models take it: less u_op, formed once, about a point; as it is without one. */
    [[nodiscard]] constexpr T from_point(T u) const {
        if constexpr (kPoint) {
            return detail::formed(u - static_cast<T>(primary_.operating_point().u(0)));
        } else {
            return u;
        }
    }

    /** @brief The model's output @p v (ŷ or ŷ_d) as read out: plus y_op about a point, a sum with the point. */
    [[nodiscard]] constexpr T to_point(T v) const {
        if constexpr (kPoint) {
            return static_cast<T>(primary_.operating_point().y(0)) + v;
        } else {
            return v;
        }
    }

    /**
     * @brief The reading the primary ticks on, @p y with the delay taken out, y + ŷ − ŷ_d
     *
     * About a point, ŷ − ŷ_d is a difference of deviations, added to the absolute y: a correction
     * to the reading, which the primary then takes less y_op once, as it does a sensor's.
     */
    [[nodiscard]] constexpr T predicted(T y) const {
        if constexpr (kPoint) {
            return y + (y_hat_ - y_delayed_);
        } else {
            return y + y_hat_ - y_delayed_;
        }
    }

    /** @brief Push @p u_abs as the newest command, less u_op about a point, and step both models on it. */
    constexpr void advance(T u_abs) {
        const T u = from_point(u_abs);
        head_ = detail::ring_next(head_, N);
        ring_[head_] = u;
        y_hat_ = (k_->a * y_hat_) + (k_->b * u);
        T delayed = (k_->a * y_delayed_) + (k_->b_fresh * ring_[detail::ring_back(head_, k_->delay_samples, N)]);
        if constexpr (GainSet::stale) { // a delay of whole samples on a `constexpr` design's Law: no term
            if (k_->delay_samples < N) {
                delayed += k_->b_stale * ring_[detail::ring_back(head_, k_->delay_samples + 1, N)];
            }
        }
        y_delayed_ = delayed;
    }

    // ---- the limits it holds ------------------------------------------------------------

    /** @brief Returns the primary's limits as it stores them (detail::Access). */
    [[nodiscard]] constexpr auto limits() const
        requires detail::Access::has_limits<Primary>
    {
        return detail::Access::limits(primary_);
    }

    /** @brief Returns the primary's limits on one tick's move, its rate limits times Ts. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const
        requires detail::Access::has_actuator_move<Primary>
    {
        return detail::Access::actuator_move(primary_);
    }

    // ---- the model ----------------------------------------------------------------------

    /** @brief Returns the model's discrete pole a. */
    [[nodiscard]] constexpr T model_pole() const { return k_->a; }
    /** @brief Returns the gain of the model without the delay, b = K(1 − a). */
    [[nodiscard]] constexpr T model_gain() const { return k_->b; }

    /** @brief Holds the gains of the model with the delay, on the commands d and d + 1 samples ago. */
    struct DelayedGains {
        T fresh{T{0}}; ///< On the command d samples ago
        T stale{T{0}}; ///< On the command d + 1 samples ago: 0 for a delay of whole samples
    };

    /** @brief Returns the gains of the model with the delay. */
    [[nodiscard]] constexpr DelayedGains model_gains() const {
        if constexpr (GainSet::stale) {
            return {k_->b_fresh, k_->b_stale};
        } else {
            return {k_->b_fresh, T{0}};
        }
    }
    /** @brief Returns the delay in whole samples, d. */
    [[nodiscard]] constexpr size_t delay_samples() const { return k_->delay_samples; }
    /** @brief Returns the last `N + 1` commands, the newest in slot `ring_head()`. */
    [[nodiscard]] constexpr const damp::array<T, N + 1>& commands_in_flight() const { return ring_; }
    /** @brief Returns the slot of the newest command in `commands_in_flight()`. */
    [[nodiscard]] constexpr size_t ring_head() const { return head_; }

    /** @brief Holds the models' outputs as the predictor does: from its operating point, about one. */
    struct ModelStates {
        T y_hat{T{0}};     ///< ŷ
        T y_delayed{T{0}}; ///< ŷ_d
    };

    /** @brief Returns ŷ and ŷ_d as held. */
    [[nodiscard]] constexpr ModelStates model_states() const { return {y_hat_, y_delayed_}; }
};

/** @brief Deduce the runtime from its design: its delay states and scalar, a PIController primary, about the design's point where it took one. */
template<typename T, size_t N, Holds Parts>
SmithPredictor(const design::SmithPredictorResult<T, N, Parts>&) -> SmithPredictor<N, T, PIController<T, Parts>>;

/** @brief Deduce the runtime from a primary and a design's model: its delay states and scalar, that primary. */
template<typename Primary, typename T, size_t N, Holds Parts>
SmithPredictor(const Primary&, const design::SmithPredictorResult<T, N, Parts>&) -> SmithPredictor<N, T, Primary>;

namespace detail {

/**
 * @brief A Smith predictor design deploys as SmithPredictor of its delay states, its primary (the
 *        part) its PID's own runtime: on the Law and ::Tunable the narrowest mode and the terms its
 *        gains need, on ::Dense the full PID. A delay of whole samples has no term on the command
 *        before the switch, and on the Law the tick reads the ring at a constant offset.
 *        ::Tunable retunes the primary with `primary().set_gains(g)`.
 */
template<typename U, size_t N, Holds Parts>
struct law_family<design::SmithPredictorResult<U, N, Parts>> : gain_set_family {
    /** @brief The primary's design. */
    template<size_t I>
        requires(I == 0)
    [[nodiscard]] static constexpr auto part(const design::SmithPredictorResult<U, N, Parts>& res) { return res.pid; }
    /** @brief The primary beside a model on @p Gains: on the same spelling. */
    template<const auto& Res, typename T, typename Gains>
    struct primary {
        using type = Gains::template sub<0, PIDController<T, PIDMode::PID, void, Parts>>; ///< The design's PID on its structure
    };
    /** @brief Beside a model on its own members: the full PID, which any Smith design of N delay states fits. */
    template<const auto& Res, typename T>
    struct primary<Res, T, void> {
        using type = PIDController<T, PIDMode::PID, void, Parts>; ///< Every term held, about the design's point where it took one
    };
    template<const auto& Res, typename T, typename Gains>
    using runtime = SmithPredictor<N, T, typename primary<Res, T, Gains>::type, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        constexpr auto d = damp::as<T>(Res);
        return smith_gain_set<N, Checked::where_declared, part_if(d.b_stale != T{0}, SmithParts::stale)>(d.a, d.b, d.b_fresh, d.b_stale, d.delay_samples);
    }
};

} // namespace detail

} // namespace damp

#pragma pop_macro("PI")

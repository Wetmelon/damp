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
 * SmithPredictor smith{ADRCController<1, float>{adrc_design}, sp.as<float>()}; // sp's PID is not used
 * @endcode
 *
 * @see O.J.M. Smith, "Closer control of loops with dead time," Chem. Eng. Prog., 1957
 * @see Åström & Hägglund, "Advanced PID Control" (2006), §7.5 (Smith predictor)
 * @see "Control of Dead-time Processes" (Normey-Rico & Camacho, 2007): internal stability of the
 *      Smith structure on unstable plants
 * @see design::SIMC for the delay-free PI tuning used by the FOPDT designer
 * @see SisoLaw, Cascade — same primary/composition shape
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/siso_command.hpp" // IWYU pragma: export (limits() returns its limits types)
#include "damp/controllers/detail/smith_model.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/filters/detail/ring.hpp"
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
 * @brief Smith predictor design result: the primary PID at Ts, the first-order model and the
 *        input delay it is sampled with
 *
 * Produced by @ref smith_predictor. The packed @ref PIDResult is the primary designed on the
 * delay-free model; construct @ref SmithPredictor from the result (a PIController primary), or
 * from another primary and the result, which then gives the model alone.
 *
 * @tparam T Scalar type (design default: double)
 * @tparam N Delay states: the longest delay the runtime holds, in samples (the InputDelay's)
 */
template<typename T = double, size_t N = 1>
struct [[nodiscard]] SmithPredictorResult {
    PIDResult<T> pid{}; ///< The primary, designed on the delay-free model at Ts

    T            a{T{0}};                             ///< The discrete first-order model's pole a = e^{−T_s/τ}
    T            b{T{0}};                             ///< The delay-free model's gain on u_k: K(1 − a) (ZOH)
    T            b_fresh{T{0}};                       ///< The delayed model's gain on u_{k−d}, held after the switch at τf
    T            b_stale{T{0}};                       ///< Its gain on u_{k−d−1}, held before the switch (0 for a delay of whole samples)
    size_t       delay_samples{0};                    ///< d, the delay's whole periods (≤ N)
    T            Ts{T{0}};                            ///< The sample period of the tick [s]
    T            K{T{0}};                             ///< The continuous plant's static gain K
    T            tau{T{0}};                           ///< The continuous plant's time constant τ [s]
    T            delay{T{0}};                         ///< The input delay θ = d·T_s + τf [s], the InputDelay's
    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Convert all scalar fields to another precision
     * @tparam U Target scalar type
     */
    template<typename U>
    [[nodiscard]] constexpr SmithPredictorResult<U, N> as() const {
        return SmithPredictorResult<U, N>{
            .pid = pid.template as<U>(),
            .a = static_cast<U>(a),
            .b = static_cast<U>(b),
            .b_fresh = static_cast<U>(b_fresh),
            .b_stale = static_cast<U>(b_stale),
            .delay_samples = delay_samples,
            .Ts = static_cast<U>(Ts),
            .K = static_cast<U>(K),
            .tau = static_cast<U>(tau),
            .delay = static_cast<U>(delay),
            .success = success,
            .status = status,
        };
    }

    /**
     * @brief The continuous primary C(s): the packed PID's gains
     *
     * The delay is not in this rational map (Smith hides θ from C). Failed
     * designs, and a result whose Ts is not finite and positive, return a zero PID.
     */
    [[nodiscard]] constexpr PIDGains<T> primary_pid() const { return (success && damp::finite_positive(Ts)) ? pid.gains : PIDGains<T>{}; }

    /** @brief Delay-free primary transfer function (the packed PID's). */
    [[nodiscard]] constexpr TransferFunction<3, 3, T> to_tf() const { return primary_pid().to_tf(); }

    /**
     * @brief Delay-free primary state-space (same map as PIDGains::to_ss)
     *
     * @return The realization, or nullopt when the primary has a derivative without a filter
     */
    [[nodiscard]] constexpr damp::optional<StateSpace<2, 1, 1, T>> to_ss() const { return primary_pid().to_ss(); }

    /** @brief Delay-free FO model Ĝ(s) = K / (τ s + 1). */
    [[nodiscard]] constexpr TransferFunction<1, 2, T> plant_tf() const {
        return TransferFunction<1, 2, T>{
            .num = {K},
            .den = {tau, T{1}},
        };
    }
};

namespace detail {

/** @brief The options design::smith_predictor takes after its primary: its PID's, which it forwards to design::pid and its check. */
using smith_predictor_options = pid_options;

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
template<size_t N, typename T>
[[nodiscard]] constexpr SmithPredictorResult<T, N> smith_result(const PIDResult<T>& pid, const FOPDT<T>& model, T seconds, T Ts) {
    const auto m = smith_model(model.K, model.tau, seconds, Ts, N);
    if (m.status != DesignStatus::ok) {
        return refused<SmithPredictorResult<T, N>>(m.status);
    }
    if (model.L != T{0} || !damp::isfinite(model.L)) {
        return refused<SmithPredictorResult<T, N>>(DesignStatus::invalid_parameter); // the dead time is the InputDelay's
    }
    if (!pid.success) {
        return refused<SmithPredictorResult<T, N>>(pid.status);
    }
    SmithPredictorResult<T, N> out{
        .pid = pid,
        .a = m.a,
        .b = m.b,
        .b_fresh = m.b_fresh,
        .b_stale = m.b_stale,
        .delay_samples = m.whole,
        .Ts = Ts,
        .K = model.K,
        .tau = model.tau,
        .delay = seconds,
    };
    set_status(out, DesignStatus::ok);
    return out;
}

} // namespace detail

/**
 * @brief A Smith predictor for a first-order plant whose input arrives late, its primary a PID on
 *        the delay-free model from a rule or from the gains you have.
 *
 * The Smith predictor, a dead-time compensator for a single loop whose delay spans many samples. A
 * primary law designed for the delay-free plant model is wrapped with a parallel model path, so
 * the feedback it sees is free of the transport delay when the model matches. The classic
 * structure is not internally stable for an open-loop unstable plant: the model path runs open
 * loop, so the plant's unstable pole stays in the map from a load disturbance to the output. The
 * design deploys as `Law<kRes, T>`, or as a SmithPredictor built from the result, its primary the
 * result's PID or another SISO law. The state-space laws (LQR, LQI, LQG, LQGI, MPC)
 * take an input delay in their model instead, one state per delay state.
 *
 * The model is the delay-free plant K/(τs + 1), `FOPDT{.K, .tau}` with L = 0: the dead time is the
 * InputDelay's, θ ≤ N·T_s, which sizes the runtime (N delay states, deduced by SmithPredictor) and
 * is exact for a fraction of a sample. The primary is `design::pid` on the delay-free model at
 * Ts: a rule (SIMC; AMIGO needs L > 0 and does not compile here) with the PID's options, or the
 * gains you have, Parallel or Standard, with the same options. Anything else in the primary's
 * place, an option given without a primary or a rule that does not tune an FOPDT, does not
 * compile, and says what the place takes.
 *
 * @code
 * constexpr double kTs = 0.1;
 * constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0},
 *                                             design::SIMC{.tau_c = 2.0}, design::InputLimits{.lower = {0.0}, .upper = {10.0}});
 * constexpr auto sp_pi = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, kTs, design::InputDelay<10>{1.0},
 *                                                design::Parallel{.Kp = 2.0, .Ki = 0.4});
 * @endcode
 *
 * @note Compare with the textbook Smith structure: primary controller designed
 *       for @f$G(s)@f$ only; the delay is restored by the parallel model path.
 *
 * @param model The delay-free plant K/(τs + 1): K finite and nonzero, τ finite and positive [s], L = 0.
 * @param Ts The law's sample period [s], finite and positive, in the model's scalar.
 * @param delay The input delay θ [s], 0 ≤ θ ≤ N·Ts, in N delay states: a scalar, as there is one input, so a ColVec does not compile.
 * @param primary The PID's rule on the delay-free model (SIMC), or its gains (Parallel, Standard).
 * @param opts The primary PID's options, in any order, at most one of each kind.
 * @return The design, a @ref SmithPredictorResult with the primary PID's design, the model's
 *         coefficients and the delay's whole samples.
 *
 * @par Options
 * - `InputLimits`: the primary's. The command step returns is the primary's, clamped into them,
 *   and the primary's memory holds against that clamp. Both models run on the clamped command.
 * - `InputRateLimits`: the primary's, a clamp on the command's move. Each tick the command is
 *   clamped into u_prev + [lower, upper]·Ts and the InputLimits, u_prev being the law's last
 *   command, back_calculate's u_sat − u_ff or track's u. The primary holds against that clamp as
 *   against the InputLimits', and both models run on the clamped command.
 * - `DerivativeFilter`, `SetpointWeights`, `AntiWindup`: the primary PID's, as on design::pid with
 *   SIMC or with gains given.
 *
 * @par Errors
 * - `invalid_sample_time`: Ts is not finite and positive.
 * - `invalid_parameter`: a plant with K zero or not finite or τ not finite and positive, an L
 *   other than 0, a delay outside [0, N·Ts], or a sampled model with a gain that is not finite or
 *   b = 0. A primary that design::pid refuses refuses the predictor with its status.
 *
 * @par Algorithm
 * The plant is G_p(s) = G(s)·e^{−sθ}, the delay-free plant G and the input delay θ.
 *
 * The internal model is the first-order
 * @f$\hat{G}(s) = K/(\tau s + 1)@f$ under ZOH at @f$T_s@f$, twice: delay-free,
 * @f$\hat{y}^{+} = a\hat{y} + b\,u_k@f$, and with the input delay
 * @f$\theta = d\,T_s + \tau_f@f$ (@f$0 \le \tau_f < T_s@f$) the plant has, exact for a fraction
 * of a sample as discretize's InputDelay is,
 * @f$\hat{y}_d^{+} = a\hat{y}_d + b_{\mathrm{fresh}}u_{k-d} + b_{\mathrm{stale}}u_{k-d-1}@f$.
 * Per tick
 * @f[
 *   y_{\mathrm{pred}} = y + \hat{y} - \hat{y}_d,\quad
 *   u_k = C(r,\, y_{\mathrm{pred}}),
 * @f]
 * then both models step on the command. With @f$a = e^{-T_s/\tau}@f$,
 * @f$b = b_{\mathrm{fresh}} + b_{\mathrm{stale}} = K(1-a)@f$, so the two settle on the same
 * output, and @f$b_{\mathrm{stale}} = 0@f$ for a delay of whole samples.
 *
 * @see O.J.M. Smith, "Closer control of loops with dead time," Chem. Eng. Prog., 1957
 * @see Åström & Hägglund, "Advanced PID Control" (2006), §7.5 (Smith predictor)
 * @see "Control of Dead-time Processes" (Normey-Rico & Camacho, 2007): internal stability of the
 *      Smith structure on unstable plants
 * @see design::SIMC — delay-free SIMC tuning (L = 0)
 */
template<typename T, size_t N, typename S, typename Primary, typename... Opts>
[[nodiscard]] constexpr SmithPredictorResult<T, N> smith_predictor(
    const FOPDT<T>&          model,
    damp::type_identity_t<T> Ts,
    const InputDelay<N, S>&  delay,
    const Primary&           primary,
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
    const T seconds = detail::channel_seconds<T>(delay.seconds, 0);
    if constexpr (kAmigo || !kPrimary) {
        static_cast<void>(primary); // the message says why: nothing further
        (static_cast<void>(opts), ...);
        return SmithPredictorResult<T, N>{};
    } else if constexpr (detail::is_pid_gain_form<Primary>) {
        return detail::smith_result<N>(pid(primary, Ts, opts...), model, seconds, Ts);
    } else {
        return detail::smith_result<N>(pid(FOPDT<T>{.K = model.K, .L = T{0}, .tau = model.tau}, Ts, primary, opts...), model, seconds, Ts);
    }
}

/**
 * @brief A Smith predictor for a first-order plant whose input arrives late, its primary SIMC's PI
 *        on the delay-free model with τc = τ.
 *
 * smith_predictor(model, Ts, delay, design::SIMC{.tau_c = model.tau}). It takes no options: with
 * them, the primary comes first, smith_predictor(model, Ts, delay, primary, opts...). It is
 * refused as that form is.
 *
 * @param model The delay-free plant K/(τs + 1): K finite and nonzero, τ finite and positive [s], L = 0.
 * @param Ts The law's sample period [s], finite and positive, in the model's scalar.
 * @param delay The input delay θ [s], 0 ≤ θ ≤ N·Ts, in N delay states: a scalar, as there is one input, so a ColVec does not compile.
 * @return The design, a @ref SmithPredictorResult with the primary PI's design, the model's
 *         coefficients and the delay's whole samples.
 */
template<typename T, size_t N, typename S>
[[nodiscard]] constexpr SmithPredictorResult<T, N> smith_predictor(const FOPDT<T>& model, damp::type_identity_t<T> Ts, const InputDelay<N, S>& delay) {
    return smith_predictor(model, Ts, delay, SIMC<T>{.tau_c = model.tau, .mode = PIDMode::PI});
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Smith predictor runtime: a SISO primary law + a first-order model run delay-free and delayed
 *
 * Per-tick dead-time compensator. Stores any SisoLaw primary (default PIController) and the
 * design's first-order ZOH model, run twice on the commands: delay-free, ŷ, and through the
 * input delay, ŷ_d, which reads the commands in flight from a ring of the last N + 1.
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y) | one tick: the primary on y + ŷ − ŷ_d, then both models on its command |
 * | track(u, r, y) | in place of step while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | a clamp after the law: the models and the primary take the input applied |
 * | limits(), set_limits(lim) | the primary's: its command is the predictor's |
 * | last_command(), valid(), reset() | the last command; whether the design ran and the primary runs; clear the models and the primary |
 * | model_output(), delayed_model_output(), primary() | ŷ; ŷ_d; the primary law |
 *
 * Matches the Cascade composition style: the Smith residual feeds
 * @c primary.step(r, y_pred); the primary type is a template parameter.
 *
 * The limits are the primary's (limits() and set_limits() forward to it): the predictor's
 * command is the primary's, clamped where the primary clamps (its InputLimits, and its move into
 * an InputRateLimits), and the models run on that clamped command. It has no gains() or
 * set_gains() of its own: the primary's are retuned through primary().set_gains(g).
 * back_calculate tells the primary too, so its next move is from the input applied. While another
 * source drives the plant, track(u, r, y) takes the place of
 * step(r, y): both models step on u, then the primary tracks u at the prediction the next
 * step forms from y, so step(r, y) at this r and y returns what the primary's own track lands on
 * (u clamped, for a PID primary). u is recorded as the command applied.
 *
 * @tparam N        Delay states: the longest delay it holds, in samples (the design's InputDelay<N>)
 * @tparam T        Scalar type (embedded default: float)
 * @tparam Primary  Primary controller (SisoLaw). Default:
 *                  PIController for the FOPDT/SIMC process path. Use
 *                  PIDController (full PID), ADRC, SMC, etc. when needed.
 * @tparam Gains    Where the model lives: void, the default, for members (detail::SmithGainSet), or the
 *                  constants of a `constexpr` design's Law<kRes, T> (detail::ConstantSmithGains)
 *
 * @see design::smith_predictor
 * @see SisoLaw
 * @see O.J.M. Smith (1957); Åström & Hägglund (2006), §7.5
 */
template<size_t N, typename T = float, typename Primary = PIController<T>, typename Gains = void>
    requires SisoLaw<Primary, T>
class SmithPredictor {
    static_assert(N >= 1, "SmithPredictor holds at least one delay state, as InputDelay<N> does.");
    using GainSet = damp::conditional_t<damp::is_same_v<Gains, void>, detail::SmithGainSet<T>, Gains>; ///< The model's storage
    static constexpr bool kHeld = !GainSet::constant;                                                  ///< The model is members

    Primary                                                  primary_{};
    damp::array<T, N + 1>                                    ring_{};          ///< The last N + 1 commands, the newest at head_
    size_t                                                   head_{0};         ///< Slot of the newest command
    [[no_unique_address]] GainSet                            k_{};             ///< The model's pole, gains and whole samples of delay: members, or no storage on a constexpr design's Law<kRes, T>
    T                                                        y_hat_{T{0}};     ///< ŷ: the delay-free model's output
    T                                                        y_delayed_{T{0}}; ///< ŷ_d: the delayed model's output, what the measurement matches when the model is exact
    T                                                        u_cmd_{T{0}};     ///< The command the last step() returned, or the input track() recorded
    [[no_unique_address]] detail::Validity<GainSet::checked> valid_{false};    ///< Design succeeded, d ≤ N, the model finite and b ≠ 0; always true, in no storage, on a `constexpr` design's Law and ::Tunable

    /** @brief Push @p u as the newest command and step both models on it. */
    constexpr void advance(T u) {
        head_ = detail::ring_next(head_, N);
        ring_[head_] = u;
        y_hat_ = (k_.a * y_hat_) + (k_.b * u);
        T delayed = (k_.a * y_delayed_) + (k_.b_fresh * ring_[detail::ring_back(head_, k_.delay_samples, N)]);
        if constexpr (GainSet::stale) { // a delay of whole samples on a `constexpr` design's Law: no term
            if (k_.delay_samples < N) {
                delayed += k_.b_stale * ring_[detail::ring_back(head_, k_.delay_samples + 1, N)];
            }
        }
        y_delayed_ = delayed;
    }

    /**
     * @brief Store the model of pole @p a, gains @p b, @p b_fresh, @p b_stale and @p d whole
     *        periods when it runs in N delay states; on a `constexpr` design's Law<kRes, T>, whose model is
     *        the type's, whether it does
     */
    [[nodiscard]] constexpr bool take(T a, T b, T b_fresh, T b_stale, size_t d) {
        const auto set = detail::smith_gain_set<N, GainSet::checked, GainSet::stale>(a, b, b_fresh, b_stale, d);
        if (!set) {
            return false;
        }
        if constexpr (kHeld) {
            k_ = *set;
        }
        return true;
    }

public:
    constexpr SmithPredictor() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U, size_t M>
        requires(!damp::is_same_v<U, T>) && (M <= N) && damp::constructible_from<Primary, const design::PIDResult<T>&>
    constexpr SmithPredictor(const design::SmithPredictorResult<U, M>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SmithPredictor(result.template as<T>()) {}

    /**
     * @brief From a design result: its PID as the primary and its model
     *
     * Requires @p Primary to be constructible from @ref design::PIDResult (true for PIController,
     * PIDController and @ref PController). A design of M ≤ N delay states fits.
     *
     * A failed design does not compile under constant evaluation; at run time the controller is
     * left invalid and @ref step returns zero.
     */
    template<size_t M>
        requires(M <= N) && damp::constructible_from<Primary, const design::PIDResult<T>&>
    constexpr SmithPredictor(const design::SmithPredictorResult<T, M>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : SmithPredictor(Primary(result.pid), result) {}

    /**
     * @brief From any primary law and a design's model: the design's PID is not used
     *
     * @param primary Primary controller instance (any SisoLaw: ADRC, SMC, a custom law, …)
     * @param model   The design whose model, delay and T_s the predictor runs on
     */
    template<size_t M>
        requires(M <= N)
    constexpr SmithPredictor(const Primary& primary, const design::SmithPredictorResult<T, M>& model)
        : primary_(primary), valid_(model.success && take(model.a, model.b, model.b_fresh, model.b_stale, model.delay_samples)) {
        if (!model.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(model.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        if (!valid_ && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_parameter); // a model built by hand that is not finite, or b = 0
        }
    }

    /**
     * @brief Cross-precision converting constructor
     *
     * Copies the primary, the models with the commands in flight, via public accessors (no
     * friend injection: a constrained friend redeclares this class without the @c requires
     * clause).
     *
     * @tparam U         Source scalar type
     * @tparam PrimaryU  Source primary type (must convert into @p Primary)
     * @tparam G         Source model storage: members, or a Law<kRes, T>'s
     */
    template<typename U, typename PrimaryU, typename G>
    constexpr explicit SmithPredictor(const SmithPredictor<N, U, PrimaryU, G>& other)
        requires(damp::constructible_from<Primary, const PrimaryU&> && kHeld)
        : primary_(other.primary()),
          head_(other.ring_head()),
          y_hat_(static_cast<T>(other.model_output())),
          y_delayed_(static_cast<T>(other.delayed_model_output())),
          u_cmd_(static_cast<T>(other.last_command())) {
        for (size_t i = 0; i < N + 1; ++i) {
            ring_[i] = static_cast<T>(other.commands_in_flight()[i]);
        }
        const auto held = other.model_gains();
        valid_ = other.valid()
              && take(static_cast<T>(other.model_pole()), static_cast<T>(other.model_gain()), static_cast<T>(held.fresh), static_cast<T>(held.stale), other.delay_samples());
    }

    /**
     * @brief One fixed-rate Smith predictor tick
     *
     * Forms the delay-compensated measurement y_pred = y + ŷ − ŷ_d, runs the primary
     * controller, then queues the command and steps both models on it.
     *
     * @param r Reference
     * @param y Plant measurement (includes true dead time)
     * @return Control command u (zero if the design was invalid)
     */
    [[nodiscard]] constexpr T step(T r, T y) {
        if (!valid_) {
            return T{0};
        }
        const T u = primary_.step(r, y + y_hat_ - y_delayed_);
        advance(u);
        u_cmd_ = u;
        return u;
    }

    /**
     * @brief In place of step(@p r, @p y) while another source drives the plant, @p u the input applied
     *
     * Both models step on @p u, then the primary tracks @p u at the prediction the next step forms
     * from @p y, y + ŷ − ŷ_d after the models moved, so step(@p r, @p y) at this r and y returns
     * what the primary's track lands on (u clamped into its limits, for a PID primary). @p u is
     * recorded as the command applied.
     */
    constexpr void track(T u, T r, T y) {
        if (!valid_) {
            return;
        }
        advance(u);
        primary_.track(u, r, y + y_hat_ - y_delayed_);
        u_cmd_ = u;
    }

    /**
     * @brief Record the input the plant received, @p u_sat, when a stage after this law clamped
     *        its command, and the feedforward @p u_ff added to the command before that clamp
     *
     * The internal models run on the input that reached the plant: the command just queued is
     * replaced by @p u_sat, and a model that has already stepped on it (the delay-free one, and
     * the delayed one with no whole sample of delay) is corrected, so the prediction ŷ − ŷ_d
     * stays the plant's, where a clamp the model did not see left it predicting an output the
     * plant never produced. The primary controller is told the same. last_command() keeps the
     * command step() returned.
     *
     * @see "Advanced PID Control" (Åström & Hägglund, 2006), §7.5
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (!valid_) {
            return;
        }
        const T excess = u_sat - ring_[head_];
        y_hat_ += k_.b * excess;
        if (k_.delay_samples == 0) {
            y_delayed_ += k_.b_fresh * excess; // no whole sample of delay: the delayed model has already stepped on this command
        }
        ring_[head_] = u_sat;
        primary_.back_calculate(u_sat, u_ff);
    }

    /** @brief The command the last step() returned, or the input the last track() recorded. */
    [[nodiscard]] constexpr T last_command() const { return u_cmd_; }

    /** @brief The primary's limits: the predictor's command is the primary's. */
    [[nodiscard]] constexpr auto limits() const { return primary_.limits(); }

    /** @brief [s] The primary's sample period, the predictor's tick: what its move limit, a rate, moves over. */
    [[nodiscard]] constexpr T sample_time() const
        requires requires(const Primary& p) { p.sample_time(); }
    {
        return primary_.sample_time();
    }

    /** @brief Whether the predictor holds a limit on its command: its primary's (detail::holds_input_limit_v). */
    static constexpr bool holds_input_limit = detail::holds_input_limit_v<Primary>;

    /** @brief Whether the predictor holds a limit on its command's move: its primary's (detail::holds_move_limit_v). */
    static constexpr bool holds_move_limit = detail::holds_move_limit_v<Primary>;

    /** @brief The primary's limits on one tick's move: limits().input_rate·T_s, formed where the limit was set. */
    [[nodiscard]] constexpr Bounds<1, T> input_move() const
        requires requires(const Primary& p) { p.input_move(); }
    {
        return primary_.input_move();
    }

    /**
     * @brief Set the primary's limits at run time; refused (false, nothing changed) as the primary refuses them.
     * @note One context owns a law: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename Limits>
        requires requires(Primary& p, const Limits& l) { p.set_limits(l); }
    [[nodiscard]] constexpr bool set_limits(const Limits& lim) {
        return primary_.set_limits(lim);
    }

    /** @brief Clear the primary, the commands in flight and both models. */
    constexpr void reset() {
        primary_.reset();
        for (auto& u : ring_) {
            u = T{0};
        }
        head_ = 0;
        y_hat_ = T{0};
        y_delayed_ = T{0};
        u_cmd_ = T{0};
    }

    /** @brief Whether the design succeeded, its delay fits N and the primary runs; false when default-constructed (no design): step() returns 0. */
    [[nodiscard]] constexpr bool valid() const { return valid_ && primary_.valid(); }
    /** @brief ŷ: the delay-free model's output, which the next tick adds to y. */
    [[nodiscard]] constexpr T model_output() const { return y_hat_; }
    /** @brief ŷ_d: the delayed model's output, what the measurement matches when the model is exact. */
    [[nodiscard]] constexpr T delayed_model_output() const { return y_delayed_; }
    /** @brief Discrete FO pole a. */
    [[nodiscard]] constexpr T model_pole() const { return k_.a; }
    /** @brief The delay-free model's gain b = K(1 − a). */
    [[nodiscard]] constexpr T model_gain() const { return k_.b; }

    /** @brief The delayed model's gains: on u_{k−d} and on u_{k−d−1}. */
    struct DelayedGains {
        T fresh{T{0}}; ///< On u_{k−d}
        T stale{T{0}}; ///< On u_{k−d−1}
    };

    /** @brief The delayed model's gains on u_{k−d} and u_{k−d−1}. */
    [[nodiscard]] constexpr DelayedGains model_gains() const {
        if constexpr (GainSet::stale) {
            return {k_.b_fresh, k_.b_stale};
        } else {
            return {k_.b_fresh, T{0}};
        }
    }
    /** @brief Delay d in whole samples. */
    [[nodiscard]] constexpr size_t delay_samples() const { return k_.delay_samples; }
    /** @brief The commands in flight: the last N + 1, the newest at ring_head(). */
    [[nodiscard]] constexpr const damp::array<T, N + 1>& commands_in_flight() const { return ring_; }
    /** @brief The slot of the newest command in flight. */
    [[nodiscard]] constexpr size_t ring_head() const { return head_; }
    /** @brief The primary controller. */
    [[nodiscard]] constexpr Primary& primary() { return primary_; }
    /** @brief The primary controller. */
    [[nodiscard]] constexpr const Primary& primary() const { return primary_; }
};

/** @brief Deduce the runtime from its design: its delay states and scalar, a PIController primary. */
template<typename T, size_t N>
SmithPredictor(const design::SmithPredictorResult<T, N>&) -> SmithPredictor<N, T>;

/** @brief Deduce the runtime from a primary and a design's model: its delay states and scalar, that primary. */
template<typename Primary, typename T, size_t N>
SmithPredictor(const Primary&, const design::SmithPredictorResult<T, N>&) -> SmithPredictor<N, T, Primary>;

namespace detail {

/** @brief Whether @p R is a Smith predictor design result. */
template<typename R>
inline constexpr bool is_smith_result = false;

/** @brief design::smith_predictor's result. */
template<typename U, size_t N>
inline constexpr bool is_smith_result<design::SmithPredictorResult<U, N>> = true;

/** @brief The delay states of a Smith predictor design. */
template<typename R>
inline constexpr size_t smith_delay_states = 0;

/** @brief design::smith_predictor's: its InputDelay's N. */
template<typename U, size_t N>
inline constexpr size_t smith_delay_states<design::SmithPredictorResult<U, N>> = N;

/** @brief A Smith predictor design (design::smith_predictor). */
template<const auto& Res>
concept smith_design = is_smith_result<design_t<Res>>;

} // namespace detail

/**
 * @brief Law<kRes, T> of a Smith predictor design made at start-up: refused where it is constructed, with a message
 *        that names `Law<kRes, T>::Dense`, the runtime it runs as
 *
 * It has no structure and no constants to fold (detail::StartUpLaw): deploy it as
 * `Law<kRes, T>::Dense law{kRes.as<T>()};`.
 */
template<const auto& Res, typename T>
    requires detail::smith_design<Res>
struct Law<Res, T> : detail::StartUpLaw<Res, SmithPredictor<detail::smith_delay_states<detail::design_t<Res>>, T, PIDController<T>>> {};

namespace detail {

/**
 * @brief The runtimes of a `constexpr` Smith predictor design: its PID in the narrowest mode and
 *        the structure its gains need (pid_runtime of the result's `pid`), with members
 *        (Law<kRes, T>) or on constants (with the model's ConstantSmithGains:
 *        Law<kRes, T>), and the full one
 */
template<const auto& Res, typename T>
struct smith_runtime {
    static constexpr size_t N = smith_delay_states<design_t<Res>>;                                             ///< The delay states
    using Primary = pid_runtime<Res.pid, T>;                                                                   ///< The primary's mode and structure
    using PrimaryGains = Primary::Gains;                                                                       ///< The primary's gains, the type's
    using ModelGains = ConstantSmithGains<Res, T, N>;                                                          ///< The model, the type's
    using on_constants = SmithPredictor<N, T, typename Primary::constants, ModelGains>;                        ///< The model and the primary's gains on constants
    using of_mode = SmithPredictor<N, T, typename Primary::members, SmithGainSet<T, true, ModelGains::stale>>; ///< The primary of the design's mode and structure, the model (its stale gain where the delay is not whole samples) and the gains members
    using type = SmithPredictor<N, T, PIDController<T>>;                                                       ///< The full PID primary, which any Smith design of N delay states fits
};

} // namespace detail

/**
 * @brief Law<kRes, T> of a `constexpr` Smith predictor design: the SmithPredictor whose primary is
 *        the design's PID in the narrowest mode its gains need, the model, the gains and the limits
 *        constants of the type
 *
 * The structure is the design's: its delay states and its PID's mode, as that PID's own Law<kRes,
 * T> runs it (SIMC's PI is a PIController), and a delay of whole samples has no term on the
 * command before the switch (b_stale = 0: no code and no RAM). The model's pole, gains and whole
 * samples of delay, and the primary's gains and limits, are constants of the type
 * (detail::ConstantSmithGains, detail::ConstantPIDGains on the result's `pid`), so the tick reads
 * the ring at a constant offset and folds the PID's coefficients. The commands in flight, both
 * models' outputs and the primary's memory are members. A failed design, or one whose model or PID
 * its runtime refuses, does not compile wherever the Law is declared. Nothing is assigned to it.
 * Beside it:
 * - `Law<kRes, T>::Tunable`: the same law with the model and the primary's gains and limits
 *   members, the primary's retuned within its mode with `primary().set_gains(g)` and its limits
 *   moved with set_limits.
 * - `Law<kRes, T>::Dense`: the SmithPredictor of the design's delay states with the full
 *   PIDController as its primary, which any such design fits: a primary that gains a term, a
 *   member a redesign assigns, `Law<kRes, T>::Dense law{kRes.as<T>()};`. It is built from either
 *   spelling, its state carried over.
 */
template<const auto& Res, typename T>
    requires(detail::smith_design<Res> && detail::constant_design<Res>)
struct Law<Res, T> : detail::ConstantLaw<Res, typename detail::smith_runtime<Res, T>::on_constants> {
    using Tunable = detail::TunableLaw<Res, typename detail::smith_runtime<Res, T>::of_mode>; ///< The same structure, its values members: set_gains and set_limits within it
    using Dense = detail::smith_runtime<Res, T>::type;                                        ///< The full PID primary: the type of a member a redesign assigns

    static_assert(detail::constant_design_runs<Res.success, Res.status, (Res.Ts > 0)>());
    static_assert(detail::smith_runtime<Res, T>::PrimaryGains::ok, "Law<kRes, T>: a gain of the Smith predictor's PID is not finite, a Tf or tracking_time is below 0, or a coefficient overflows at its Ts");
    static_assert(detail::smith_runtime<Res, T>::ModelGains::ok, "Law<kRes, T>: the Smith predictor's model is not finite, has b = 0, or does not fit its delay states");

    using detail::ConstantLaw<Res, typename detail::smith_runtime<Res, T>::on_constants>::operator=;
};

} // namespace damp

#pragma pop_macro("PI")

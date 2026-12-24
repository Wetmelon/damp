// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file adrc.hpp
 * @brief Designs and runs active disturbance rejection control: design::adrc(plant, Ts,
 *        ADRCSpec{…}, opts...) or design::adrc<NX>(ADRCSpec{…}, Ts, opts...) → a
 *        StateFeedbackResult → ADRC, an alias of StateFeedback.
 *
 * Linear ADRC: an extended-state observer (ESO) estimates the plant output, its derivatives, and
 * the total disturbance f on the model y⁽ⁿ⁾ = f + b₀u, and state feedback on that estimate cancels
 * f̂. That is a state-feedback law on a chain of integrators with an input disturbance and placed
 * poles, so design::adrc is design::state_feedback on that chain, and its law runs on the LQ
 * runtime under its own name, ADRC.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"   // IWYU pragma: export
#include "damp/design/actuator_limits.hpp"             // IWYU pragma: export
#include "damp/design/detail/sampled_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/margins.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/poles.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

namespace damp {

namespace design {

/**
 * @struct ADRCSpec
 * @brief Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant
 *        input gain b₀.
 *
 * Passed to `design::adrc`, for example `design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs)`,
 * or on a plant, `design::adrc(plant, kTs, ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0})`, where the order and a
 * `b0` left at 0 are the plant's. A law retunes with `set_gains(design::adrc(…))` at new bandwidths.
 *
 * Choose @f$\omega_c@f$ as the closed loop's bandwidth, and @f$\omega_o@f$ 3 to 10 times faster,
 * so that the estimate settles before the law acts on it; a faster observer passes more of the
 * sensor's noise to the command. The sampled loop's poles are at @f$e^{-\omega_c T_s}@f$ and the
 * observer's at @f$e^{-\omega_o T_s}@f$, the exact images of @f$-\omega_c@f$ and @f$-\omega_o@f$.
 * @f$b_0@f$ is the gain from the input to the n-th derivative of the output: @f$K_t / J@f$ for a
 * motor's speed (n = 1) or angle (n = 2) from its current, with torque constant @f$K_t@f$ and inertia
 * @f$J@f$. Where @f$b_0@f$ differs from the plant's, the rest of @f$b u@f$ is part of @f$f@f$, which
 * the observer estimates: check how far it may differ in a SIL.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct ADRCSpec {
    using option_kind = kind::ADRCSpec;            ///< The spec of design::adrc on a plant, the argument after the plant and Ts, never an option
    T                        bandwidth{};          ///< Controller bandwidth ωc [rad/s], > 0: every pole of the sampled loop at e^(−ωc·Ts)
    damp::type_identity_t<T> observer_bandwidth{}; ///< Observer bandwidth ωo [rad/s], > 0: every pole of the observer at e^(−ωo·Ts), as in design::eso

    /**
     * @brief Plant input gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite and nonzero (< 0 for a reverse-acting
     *        plant, as in design::eso); on a plant, left at 0 it is the plant's
     */
    damp::type_identity_t<T> b0{};

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ADRCSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::adrc takes: the state-feedback options that mean something on its chain. */
using adrc_options = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    kind::MeasuredDisturbance,
    kind::ActuatorLimits,
    kind::ActuatorRateLimits,
    kind::DisturbanceLimits,
    kind::Handover,
    kind::InitialEstimate,
    kind::OperatingPoint,
    kind::Require>;

/** @brief The spec design::adrc takes after a plant and Ts. */
using adrc_spec = spec_set<kind::ADRCSpec>;

/**
 * @brief The chain y⁽ⁿ⁾ = f + b₀u that an ADRC of order @p N is designed on, as a StateSpace: the
 *        states the output and its first n − 1 derivatives, b₀ on the last
 */
template<size_t N, typename T>
[[nodiscard]] constexpr StateSpace<N, 1, 1, T> adrc_chain(T b0) {
    StateSpace<N, 1, 1, T> chain{};
    for (size_t i = 0; i + 1 < N; ++i) {
        chain.A(i, i + 1) = T{1};
    }
    chain.B(N - 1, 0) = b0;
    chain.C(0, 0) = T{1};
    return chain;
}

/** @brief The shape @p s of design::state_feedback's result on the chain, of the family ADRC runs. */
[[nodiscard]] consteval LqShape adrc_shape(LqShape s) {
    s.family = LqFamily::adrc;
    return s;
}

/** @brief The result of design::adrc, design::state_feedback's on the chain (@p R) tagged LqFamily::adrc. */
template<typename R>
struct adrc_result {};

/** @brief Of a StateFeedbackResult. */
template<LqShape S, typename T, typename Observer>
struct adrc_result<StateFeedbackResult<S, T, Observer>> {
    using type = StateFeedbackResult<adrc_shape(S), T, Observer>; ///< The same design, its shape of the family ADRC runs
};

/**
 * @brief The design of an ADRC of order @p N, on @p Opts: design::state_feedback's on the chain, at every pole −ωc
 *        and every observer pole −ωo, about the loop's point among them placed on the chain (chain_point); a
 *        Require is not passed on, since the chain is not the plant whose loop it checks
 */
template<size_t N, typename T, typename... Opts>
[[nodiscard]] constexpr auto adrc_state_feedback(const ADRCSpec<T>& spec, T Ts, const Opts&... opts) {
    Poles<N, T>             loop{};
    ObserverPoles<N + 1, T> observer{};
    for (size_t i = 0; i < N; ++i) {
        loop.poles[i] = damp::complex<T>(-spec.bandwidth);
    }
    for (size_t i = 0; i < N + 1; ++i) {
        observer.poles[i] = damp::complex<T>(-spec.observer_bandwidth);
    }
    const auto chain = adrc_chain<N>(spec.b0);
    const auto on_chain = [&](const auto&... kept) { return ::damp::design::state_feedback(chain, Ts, loop, observer, InputDisturbance{}, kept...); };
    if constexpr (option_count<kind::OperatingPoint, Opts...> > 0) {
        const auto at = chain_point<N>(loop_point<T>(opts...));
        const auto about = [&](const auto&... kept) { return on_chain(kept..., at); };
        return call_without<kind::Require>([&](const auto&... kept) { return call_without<kind::OperatingPoint>(about, kept...); }, opts...);
    } else {
        return call_without<kind::Require>(on_chain, opts...);
    }
}

/** @brief The result of design::adrc of order @p N, in @p T, on @p Opts. */
template<size_t N, typename T, typename... Opts>
using adrc_result_t = adrc_result<damp::remove_cvref_t<decltype(adrc_state_feedback<N>(damp::declval<const ADRCSpec<T>&>(), T{}, damp::declval<const Opts&>()...))>>::type;

/** @brief The limit of the kind @p Kind among @p Opts is on one input, or there is none. */
template<typename Kind, typename... Opts>
consteval bool on_one_input() {
    if constexpr (option_count<Kind, Opts...> == 0) {
        return true;
    } else {
        return option_t<Kind, void, Opts...>::inputs == 1;
    }
}

/** @brief The options @p Opts are design::adrc's: of its kinds, one of each, a limit on one input. */
template<typename... Opts>
inline constexpr bool adrc_options_fit = adrc_options::known<Opts...> && adrc_options::unique<Opts...> && on_one_input<kind::ActuatorLimits, Opts...>()
                                      && on_one_input<kind::ActuatorRateLimits, Opts...>();

/** @brief The plant @p P as design::adrc reads its order and b₀: a linearization's StateSpace, else itself. */
template<typename P>
struct adrc_plant {
    using type = P; ///< A StateSpace or a TransferFunction
};
/** @brief A linearization's StateSpace. */
template<LinearizedModel P>
struct adrc_plant<P> {
    using type = plant_t<P>; ///< Its Jacobians at its point
};
/** @brief adrc_plant's type. */
template<typename P>
using adrc_plant_t = adrc_plant<P>::type;

/** @brief The order @p P gives an ADRC, at least 1; a plant of relative degree 0 does not compile. */
template<typename P>
consteval bool adrc_order_fits() {
    constexpr size_t n = chain_plant<P>::order;
    static_assert(
        n >= 1,
        "An ADRC's order is its plant's, at least 1: a StateSpace of n states whose relative degree is n, or a TransferFunction whose "
        "denominator's degree is n above its numerator's, y⁽ⁿ⁾ = f + b₀u with the rest of the plant in f."
    );
    return n >= 1;
}

/**
 * @brief design::adrc of order @p N once its options pass their checks: the design on the chain,
 *        tagged, or refused for a Ts, a bandwidth, or a b₀ out of its domain
 */
template<size_t N, typename T, typename... Opts>
[[nodiscard]] constexpr adrc_result_t<N, T, Opts...> adrc_designed(const ADRCSpec<T>& spec, T Ts, const Opts&... opts) {
    using Result = adrc_result_t<N, T, Opts...>;
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!damp::finite_positive(spec.bandwidth) || !damp::finite_positive(spec.observer_bandwidth) || !invertible(spec.b0)) {
        return refused<Result>(DesignStatus::invalid_parameter); // b₀ either sign, not 0, and 1/b₀ finite
    }
    const auto designed = adrc_state_feedback<N>(spec, Ts, opts...);
    Result     out = rebuild_as<Result, T, T>(designed);
    out.adrc_spec = spec; // what the user reads back: the plant's b₀ where it was left at 0
    return out;
}

/**
 * @brief design::adrc of order @p N on @p plant, a StateSpace or a TransferFunction, once its call
 *        compiles: designed on the chain with the plant's b₀, then the loop on the plant sampled at Ts
 *        certified, and its margins checked where a Require asks
 */
template<size_t N, typename P, typename T, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto adrc_on_plant(const P& plant, T Ts, const Spec& spec, const Opts&... opts) {
    using Result = adrc_result_t<N, T, Opts...>;
    using Out = required_t<Result, 1, T, Opts...>; // with a Require, the result and its margins on the plant
    ADRCSpec<T> g{.bandwidth = static_cast<T>(spec.bandwidth), .observer_bandwidth = static_cast<T>(spec.observer_bandwidth), .b0 = static_cast<T>(spec.b0)};
    if (const DesignStatus st = chain_spec(plant, Ts, g); st != DesignStatus::ok) {
        return Out{refused<Result>(st)};
    }
    const auto out = adrc_designed<N>(g, Ts, opts...);
    if (!out.success) {
        return Out{out};
    }
    const auto sys = *chain_realization(plant); // chain_spec refused a plant without one
    const auto model = sampled_model(sys, Ts, Domain::sampled, delays_of(opts...));
    if (model.status != DesignStatus::ok) {
        return Out{refused<Result>(model.status)};
    }
    if (!held_command_certificate(model.law)(out.to_state_space())) {
        return Out{refused<Result>(DesignStatus::not_stabilizable)};
    }
    return Out{required(sys, out, opts...)}; // the margins of the loop on the plant, behind its delays: not on the chain
}

} // namespace detail

/**
 * @brief Designs a linear ADRC law from controller and observer bandwidths and the plant gain,
 *        deployed at Ts.
 *
 * Designs a linear active disturbance rejection controller (ADRC), which estimates everything that
 * acts on a plant besides its own input, and cancels it. The plant is taken as the chain
 * @f$y^{(n)} = f + b_0 u@f$, where @f$f@f$, the total disturbance, holds the load, the model's
 * error, and the plant's own dynamics. An extended-state observer (ESO) estimates the output, its
 * derivatives, and @f$f@f$, with every pole at @f$-\omega_o@f$, and state feedback on that estimate,
 * every pole at @f$-\omega_c@f$, cancels @f$\hat f@f$. Use it on a plant you know only by its order
 * and its input's gain @f$b_0@f$, where a PID would need a model to tune: a constant load leaves no
 * offset, with no integrator. The template argument `NX` is the plant's order; on a plant,
 * `adrc(plant, Ts, ADRCSpec{…})`, the order and @f$b_0@f$ are the plant's, and the loop is
 * certified as it runs. Choose @f$\omega_c@f$ as the closed loop's bandwidth and @f$\omega_o@f$ 3 to
 * 10 times faster; `ADRCSpec` says more. Deploy as `Law<kRes, T>` or `ADRC law{res}`.
 *
 * The design is `design::state_feedback` on the chain, sampled at `Ts`, with `Poles` at
 * @f$-\omega_c@f$, `ObserverPoles` at @f$-\omega_o@f$, and an `InputDisturbance`, whose estimate is
 * @f$\hat f / b_0@f$: the result is a `StateFeedbackResult`, and its law runs on the same runtime as an
 * LQG, under the name `ADRC`, which takes no other design. `to_state_space()` is the law as a block
 * from [r; y] to u, which `design::close_loop` and the margins close on a plant. The scalar type follows `Ts`, so a braced spec needs
 * no template argument.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs,
 *                                       design::ActuatorLimits{.lower = -2.5, .upper = 2.5});
 * static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
 * @endcode
 *
 * A negative @f$b_0@f$ is a reverse-acting plant: the gain and the disturbance estimate take its
 * sign, so @f$y^{(n)} = f - \hat f + u_0@f$ whatever it is.
 *
 * @tparam NX Plant order n, at least 1.
 * @param spec Controller bandwidth ωc [rad/s], observer bandwidth ωo [rad/s], and plant input gain b₀.
 * @param Ts Controller sample period [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return A @ref StateFeedbackResult of the family `LqFamily::adrc`: the gain, the observer, the target that cancels f̂, and the spec it was designed from, `adrc_spec`.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `step()` returns. The observer runs on the clamped command,
 *   so its disturbance estimate does not wind up behind the clamp.
 * - `ActuatorRateLimits`: limits the command's move, and the observer runs on that clamped command
 *   too.
 * - `DisturbanceLimits`: bounds the disturbance estimate, in u's units: the most of a load, @f$f / b_0@f$, the law leans against.
 * - `InputDelay`: designs the law on the chain whose input arrives θ late. The observer carries the
 *   commands still on their way, its poles on them at 0.
 * - `OutputDelay`: designs the observer on readings that arrive θ late.
 * - `MeasuredDisturbance`: feeds a measured load forward. Its `B_d` is on the chain's states, the
 *   output and its derivatives, so a load @f$b_d d@f$ on @f$y^{(n)}@f$ is a `B_d` whose last entry is
 *   @f$b_d@f$; the law takes d before the reading, `step(r, d, y)`.
 * - `Handover`: fades the difference between the input given to `track()` and the law's own command.
 * - `InitialEstimate`: starts the observer from the output and its derivatives (then the delay
 *   states of an `InputDelay` or an `OutputDelay`), and optionally the disturbance estimate,
 *   which `reset()` returns to.
 * - `OperatingPoint`: the loop's input and output where it works, `{.x = {}, .u, .y}`. The chain is that of
 *   the deviations: its states at the point are `[y_op, 0, …, 0]`, and @f$\hat f@f$ is 0 where `u_op` holds
 *   `y_op`. Without one the observer finds `u_op` itself, as a load of `-u_op`.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `bandwidth` or `observer_bandwidth` is not finite and positive, `b0` is zero, subnormal, or not finite,
 *   or a limit is not a box.
 * - Any status `design::state_feedback` gives on the chain with these options.
 *
 * A `Require` does not compile here: without a plant there is no loop to check. Give the plant,
 * `adrc(plant, Ts, ADRCSpec{…}, Require{…})`, or measure the loop with `design::loop_margins(plant, res)`.
 *
 * @par Algorithm
 * The chain's states are the output and its first n − 1 derivatives,
 * @f[
 *   \dot x = \begin{bmatrix} 0 & I \\ 0 & 0 \end{bmatrix} x + \begin{bmatrix} 0 \\ b_0 \end{bmatrix} (u + d),\qquad y = x_1 ,
 * @f]
 * with @f$d = f / b_0@f$ the disturbance in u's units. Sampled with a zero-order hold, the gain K
 * places every pole of @f$\Phi - \Gamma K@f$ at @f$e^{-\omega_c T_s}@f$, and the observer, a
 * current estimator on @f$[x; d]@f$, every pole of its error at @f$e^{-\omega_o T_s}@f$, as the
 * discrete ESO of Miklosovic, Radke, and Gao does. The law is @f$u = -\hat d - K(\hat x - x_t)@f$,
 * @f$x_t = [r, 0, \dots, 0]@f$. For n = 2 at a small @f$\omega_c T_s@f$, K tends to the continuous
 * law's @f$[\omega_c^2, 2\omega_c] / b_0@f$.
 *
 * @see "From PID to Active Disturbance Rejection Control" (Han, 2009)
 * @see "Discrete implementation and generalization of the extended state observer"
 *      (Miklosovic, Radke & Gao, 2006), ACC: the current discrete ESO and its gains
 * @see design::state_feedback, design::eso
 */
template<size_t NX, typename T, typename... Opts>
    requires(!detail::design_option<T>)
[[nodiscard]] constexpr auto adrc(const ADRCSpec<T>& spec, T Ts, const Opts&... opts) {
    static_assert(NX >= 1, "An ADRC's order NX is the plant's, at least 1: design::adrc<1> for a first-order plant, design::adrc<2> for a second-order one.");
    detail::check_siso_options<detail::adrc_options, Opts...>();
    static_assert(
        detail::asks_no_margins<Opts...>,
        "An ADRC designed without a plant has no loop for a Require to check: give it the plant, adrc(plant, Ts, ADRCSpec{...}, Require{...}), or measure "
        "its loop on one with design::loop_margins(plant, res)."
    );
    if constexpr (NX < 1 || !detail::adrc_options_fit<Opts...> || !detail::asks_no_margins<Opts...> || !detail::check_loop_point<Opts...>()) {
        static_cast<void>(spec);
        static_cast<void>(Ts);
        (static_cast<void>(opts), ...);
        return detail::adrc_result_t<(NX < 1 ? 1 : NX), T>{}; // the message says why: nothing further
    } else {
        return detail::adrc_designed<NX>(spec, Ts, opts...);
    }
}

/** @brief Refuses a call without `Ts`. */
template<size_t NX, typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto adrc(const ADRCSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return adrc<NX>(spec, T{0}, opts...);
}

/**
 * @brief Designs a linear ADRC law on a continuous plant, its order and b₀ the plant's, and
 *        certifies the loop at Ts.
 *
 * The plant is the chain @f$y^{(n)} = f + b_0 u@f$ it acts as: a `StateSpace` of n states, its
 * @f$b_0 = C A^{n-1} B@f$, or a `TransferFunction` of relative degree n, its @f$b_0@f$ the ratio of
 * the leading coefficients. So the order is deduced, and a `b0` left at 0 in the spec is the
 * plant's; one given is used as given, a deliberate mismatch included. The law is the one the
 * form without a plant designs with that spec, on the chain, and the loop the firmware runs is
 * certified: the plant sampled at `Ts`, behind its delays, closed with the law's tick
 * (`to_state_space()`), every pole that the plant's output shows inside the unit circle. A plant
 * known only by its order and b₀ is the chain itself, the `TransferFunction` @f$b_0 / s^n@f$.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto kMotor = TransferFunction{.num = {20.0}, .den = {0.05, 1.0, 0.0}}; // 20/(s(0.05s + 1)): n = 2, b₀ = 400
 * constexpr auto kAdrc = design::adrc(kMotor, kTs, design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0},
 *                                     design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 * static constinit Law<kAdrc, float> adrc; // each tick: u = adrc.step(r, y);
 * @endcode
 *
 * @param plant Continuous SISO plant, a `StateSpace` of n states and relative degree n, or a `TransferFunction` of relative degree n.
 * @param Ts Controller sample period [s], finite and positive.
 * @param spec `ADRCSpec`, its type named: the bandwidths ωc and ωo, and `b0` left at 0 for the plant's.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return A @ref StateFeedbackResult of the family `LqFamily::adrc`, of the plant's order, its `adrc_spec` with the plant's b₀ where it was left at 0.
 *
 * @par Options
 * - `InputDelay`: designs the law on the chain whose input arrives θ late, and certifies it on the plant behind the same delay.
 * - `OutputDelay`: designs the observer on readings that arrive θ late, and certifies the law on the plant whose readings do.
 * - `Require`: checks the loop's margins on the plant itself, behind its delays (`design::loop_margins(plant, res)`), not on
 *   the chain the law is designed on, and returns the result with its `margins` (`WithMargins`).
 * - `OperatingPoint`: as without a plant, the point of the `StateSpace`; a linearization as the plant
 *   carries its own.
 *
 * It takes no `MeasurementFilter`: the observer filters the reading itself, at `observer_bandwidth`, and knows no other
 * filter's lag. Behind one, the loop is not the one certified, here or by a `Require`:
 * `design::loop_margins(plant, res, MeasurementFilter{filter})` measures it.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive, or the plant is discrete.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `invalid_parameter`: as without a plant, and for a `TransferFunction` with `den[0] = 0`, or a `StateSpace` whose relative degree is
 *   below its states (a feedthrough, or @f$C A^k B \neq 0@f$ for @f$k < n - 1@f$), so that it gives
 *   no @f$b_0@f$.
 * - `not_stabilizable`: the law does not hold the plant sampled at `Ts`.
 * - `margins_not_met`: with a `Require`, the loop on the plant misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::ChainPlant<detail::adrc_plant_t<P>>
[[nodiscard]] constexpr auto adrc(const P& plant, damp::type_identity_t<detail::chain_plant_scalar_t<detail::adrc_plant_t<P>>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    using Chain = detail::adrc_plant_t<P>;
    using T = detail::chain_plant_scalar_t<Chain>;
    constexpr bool   kFits = detail::adrc_spec::check<Spec>() && detail::adrc_order_fits<Chain>() && detail::check_siso_plant_point<P, Opts...>();
    constexpr size_t kOrder = kFits ? detail::chain_plant<Chain>::order : 1;
    if constexpr (!kFits) {
        static_cast<void>(plant);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return detail::required_t<detail::adrc_result_t<kOrder, T>, 1, T, Opts...>{}; // the message says why: nothing further
    } else {
        detail::check_siso_options<detail::adrc_options, Opts...>();
        if constexpr (!detail::adrc_options_fit<Opts...>) {
            return detail::required_t<detail::adrc_result_t<kOrder, T, Opts...>, 1, T, Opts...>{}; // the message says why: nothing further
        } else {
            const auto point = detail::siso_plant_point<T>(plant, opts...);
            if constexpr (!LinearizedModel<P>) {
                return detail::at_loop_point(point, [&](const auto&... at) { return detail::adrc_on_plant<kOrder>(plant, Ts, spec, at...); }, opts...);
            } else {
                const auto on_model = [&](const auto&... at) { return detail::adrc_on_plant<kOrder>(detail::plant_of(plant), Ts, spec, at...); };
                using Out = decltype(detail::at_loop_point(point, on_model, opts...));
                if (const DesignStatus st = detail::model_status(plant); st != DesignStatus::ok) {
                    return Out{detail::refused<Out>(st)};
                }
                return detail::at_loop_point(point, on_model, opts...);
            }
        }
    }
}

/** @brief Refuses a call without `Ts`. */
template<typename P, typename Spec = detail::Unspelled, typename... Opts>
    requires detail::ChainPlant<detail::adrc_plant_t<P>> && (!detail::gives_sample_time<Spec>)
constexpr auto adrc(const P& plant, const Spec& spec = Spec{}, const Opts&... opts) {
    detail::refuse_without_ts<P, Spec, Opts...>();
    return adrc(plant, detail::chain_plant_scalar_t<detail::adrc_plant_t<P>>{0}, spec, opts...);
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Runs an active disturbance rejection controller (ADRC), which estimates the total
 *        disturbance on a plant and cancels it: the `StateFeedback` of `design::adrc`.
 *
 * The observer estimates the output, its derivatives, and the total disturbance, and the law holds
 * the output at r and cancels the estimate, so a constant load leaves no offset and the law needs
 * no integrator. `ADRC law{res.as<float>()}` takes only `design::adrc`'s result, and
 * `Law<kRes, float>` of a `constexpr` design is the same law on the design's nonzeros. The two gains
 * to tune are the `bandwidth` of the law and the `observer_bandwidth`: a law retunes with
 * `set_gains(design::adrc(…))`, which keeps the estimate.
 *
 * `gains()` returns the gain K on the output and its derivatives, as on every `StateFeedback`, not the
 * `ADRCSpec` of the design. The law does not hold the spec: it would take RAM that no tick reads, and
 * `set_gains(K)` would leave it wrong. Read it on the design's result, `res.adrc_spec`, which on a
 * `Law<kRes, T>` is the constant `kRes.adrc_spec`.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * static constinit ADRC adrc{design::adrc<2>({.bandwidth = 20.0, .observer_bandwidth = 100.0, .b0 = 5.0}, kTs).as<float>()};
 * // each tick:
 * float u = adrc.step(r, y);
 * @endcode
 *
 * It is a SISO law (`SisoLaw`), with `StateFeedback`'s members: `step(r, y)`, `track(u, r, y)`,
 * `back_calculate(u_sat, u_ff)`, `actuator_limits()`, `disturbance_limits()`, and
 * `set_limits(opts...)`, `last_command()`, `last_status()`, `state_estimate()` (the output and its
 * derivatives), `disturbance_estimate()` (f̂ / b₀, in u's units), `reset()`, and `valid()`. The observer runs on the clamped command, or on the one
 * `back_calculate(u_sat)` records, so the estimate does not absorb what a limit cut off.
 *
 * @note Compare with the Active Disturbance Rejection Control block of MATLAB®'s Simulink Control
 *       Design, which takes the order, b₀, and the two bandwidths.
 * @see "Active Disturbance Rejection Control: A Paradigm Shift in Feedback Control System Design"
 *      (Gao, 2006), ACC
 *
 * @tparam S     The sizes and parts (LqShape) of design::adrc's result, its family LqFamily::adrc
 * @tparam Est   The observer: a FixedGainObserver on [x; d]
 * @tparam T     Scalar
 * @tparam Store Where the matrices live (in the object by default)
 */
template<LqShape S, typename Est, typename T, typename Store = detail::HeldGains>
    requires(S.family == LqFamily::adrc && S.ni == 0 && detail::runs_filter<Est>)
using ADRC = StateFeedback<S, Est, T, Store>;

} // namespace damp

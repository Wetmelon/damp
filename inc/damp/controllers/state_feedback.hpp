// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback.hpp
 * @brief design::state_feedback: the linear-quadratic state-feedback designs, the law picked by its options
 *
 * design::state_feedback(plant, [Ts,] weights, opts...) → StateFeedbackResult, which runs as
 * StateFeedback (`Law<kRes, T>`, or `StateFeedback law{res}`) of the kind its options name, each
 * kind's name an alias of it that takes only that kind's design (`LQI law{res}`). The weights are LQRWeights
 * {.Q, .R, .N}, the LQ gain, Poles{…}, the gain placed there, or Gain{.K}, the gain given; a
 * KalmanNoise among the options gives the law a Kalman filter, ObserverPoles{…} a placed one and
 * ObserverGain{.M} one given, any of them with any weights:
 *
 * | KalmanNoise (or ObserverPoles, ObserverGain) among the options | Other options | Kind |
 * | --- | --- | --- |
 * | — | none | LQR on the measured state (MATLAB®'s lqr, lqrd) |
 * | — | IntegralAction{.Q[, .outputs = {i, …}]}: its own cost, every output unless it lists them | LQI (lqi) |
 * | — | TrackedOutputs{{i, …}} | LQR holding the outputs at r through the steady-state target |
 * | KalmanNoise | none | LQG: LQR on a Kalman filter's estimate (lqg) |
 * | KalmanNoise | IntegralAction | LQGI (lqgtrack) |
 * | KalmanNoise | TrackedOutputs | LQG holding the outputs at r |
 * | KalmanNoise | a disturbance model | OFLQG: a filter on [x; d] and the target under d̂ |
 * | either | MeasuredDisturbance{Bd}, beside any of these (an LQI or LQGI with at most NU integrators) | the same law, its target under the d it reads each tick |
 *
 * With Ts, InputDelay<N>{θ} among the options designs any of these on the plant whose input
 * arrives θ late, and OutputDelay<M>{θ} the ones with a filter on readings that arrive θ late. The options trail in any order, at most one of each kind (design/options.hpp).
 * This header includes StateFeedback and the five names, so the law a design names deploys from it. The matlab::
 * aliases (lqr, dlqr, lqrd, lqi, lqg, lqgtrack) take MATLAB®'s arguments and call through.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/state_feedback_design.hpp"
#include "damp/controllers/law.hpp"
#include "damp/controllers/lqg.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqgi.hpp"                   // IWYU pragma: export
#include "damp/controllers/lqi.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqr.hpp"                    // IWYU pragma: export
#include "damp/controllers/oflqg.hpp"                  // IWYU pragma: export
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/input_limits.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp" // IWYU pragma: export
#include "damp/estimation/detail/placed_filter.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {
namespace design {
namespace detail {

/**
 * @brief The integrators of an IntegralAction as the design reads them, on a plant of NY outputs in
 *        its scalar @p T: Ci of the outputs it lists (every one, in order, when it lists none), its
 *        cost and tracking time; nullopt for an output out of range or listed twice. A list left
 *        out with NI ≠ NY, or one whose length is not NI, does not compile.
 */
template<size_t NY, typename T, typename TQ, typename TI, size_t NL>
[[nodiscard]] constexpr auto integrators_of(const ::damp::design::IntegralAction<TQ, TI, NL>& action) {
    constexpr size_t NI = ::damp::design::IntegralAction<TQ, TI, NL>::NI;
    static_assert(
        NI > 0,
        "IntegralAction::Q is the cost on the integrators: IntegralAction{.Q = ...}, a scalar for one, an NI x NI Matrix for more. "
        "Given one inside a template? There clang deduces nothing from a .Q set to a literal or a constant (llvm/llvm-project#114870): "
        "name the type, IntegralAction<double>{.Q = ...}."
    );
    static_assert(NI == 0 || SquareWeight<TQ, NI>, "IntegralAction::Q is NI x NI, one integrator per integrated output: a Matrix, or a scalar for one.");
    static_assert(NI <= NY, "IntegralAction::Q has one integrator per integrated output: at most one per measured output.");
    static_assert(
        NI == 0 || NI > NY || NL > 0 || NI == NY,
        "An IntegralAction that lists no outputs integrates every one, an integrator each, so its Q is NY x NY. "
        "To integrate fewer, list them, one per integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}."
    );
    static_assert(NL == 0 || NL == NI, "IntegralAction::outputs lists one output per integrator: as many as Q's NI.");
    damp::array<size_t, NI> outputs{};
    for (size_t i = 0; i < NI; ++i) {
        if constexpr (NL == 0) {
            outputs[i] = i; // left out: every output, in order
        } else if constexpr (NL == NI) {
            outputs[i] = action.outputs[i];
        }
    }
    const auto Ci = output_selector<NI, NY, T>(outputs);
    if (!Ci) {
        return damp::optional<Integrators<NI, NY, T>>{};
    }
    return damp::optional<Integrators<NI, NY, T>>{Integrators<NI, NY, T>{
        .Ci = *Ci,
        .Q = square_matrix<NI, T>(action.Q, Matrix<NI, NI, T>{}),
        .tracking_time = static_cast<T>(action.tracking_time),
    }};
}

/**
 * @brief The options of a state-feedback design: a filter spec (a KalmanNoise, ObserverPoles or an
 *        ObserverGain, one at most) makes it estimate the state, and r is held one way at most: by
 *        integrators (IntegralAction), a target (TrackedOutputs) or an estimated d (a disturbance
 *        model). Weights among them are the weights given twice, refused with their own message.
 */
using state_feedback_options = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    one_of<kind::IntegralAction, kind::TrackedOutputs, kind::Disturbance>,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::InputLimits,
    kind::InputRateLimits,
    kind::DisturbanceLimits,
    kind::DemandLimit,
    kind::Handover,
    kind::InnovationRecord,
    kind::OperatingPoint>;

/** @brief The weights of a plant @p P: LQRWeights of its sizes and scalar, the type braces in the weights' slot take. */
template<PlantModel P>
using plant_weights_t = LQRWeights<plant_states<P>, plant_inputs<P>, plant_scalar_t<P>>;

/** @brief The integrators of a state-feedback design's options: an IntegralAction's NI, else none. */
template<typename... Opts>
consteval size_t integrator_count() {
    using Action = option_t<kind::IntegralAction, Unset, Opts...>;
    if constexpr (is_unset<Action>) {
        return 0;
    } else {
        return Action::NI;
    }
}

/** @brief The gain a design's weights spec asks for: the LQ gain of LQRWeights. */
template<typename T>
[[nodiscard]] constexpr LQGain gain_spec_of(const LQGain& lq) {
    return lq;
}

/** @brief Poles: the gain placed there, in the plant's scalar. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr PlacedPoles<N, T> gain_spec_of(const Poles<N, U>& poles) {
    return {pole_list<T>(poles.poles)};
}

/** @brief Gain: the law's gain given, in the plant's scalar. */
template<typename T, size_t NU, size_t NK, typename U>
[[nodiscard]] constexpr Gain<NU, NK, T> gain_spec_of(const Gain<NU, NK, U>& given) {
    return {given.K.template as<T>()};
}

/**
 * @brief state_feedback_design_of once the options pass their checks: the options read by kind
 *        and the design on them (designed), its gain the LQ one, placed or given (@p gain), about
 *        the operating point @p point (an OperatingPoint, or NoPoint).
 */
template<Domain D, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename LawGain, typename Point, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_counted(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    T                                        Ts,
    const LQRWeights<NX, NU, T>&             weights,
    const LawGain&                           gain,
    const Point&                             point,
    const Opts&... opts
) {
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr size_t NI = integrator_count<Opts...>();
    constexpr size_t NDU = rate_limited_inputs<NU, Opts...>;
    const auto       filter = [&] {
        if constexpr (kFilter) {
            return filter_spec_of<NX, NU, NY, T, NW, NV>(opts...);
        } else {
            return Unset{};
        }
    }();
    const auto                                 offset_free = option<kind::Disturbance>(NoDisturbance{}, opts...);
    const auto                                 track = option<kind::TrackedOutputs>(NoDisturbance{}, opts...);
    const auto                                 measured = measured_of<NX, T>(opts...);
    const auto                                 delay = delays_of(opts...);
    const auto                                 handover = option<kind::Handover>(Unset{}, opts...);
    const auto                                 disturbance_limits = option<kind::DisturbanceLimits>(Unset{}, opts...); // the filter's d̂, sized by its disturbance model
    StateFeedbackLimits<NX, NU, T, NI, 0, NDU> limits{
        .input = input_limits_of<NU, T>(opts...),
        .demand = demand_terms_of<DemandTerms<NX + NI, T>>(opts...), // its outer terms may be the integrators
    };
    if constexpr (NDU > 0) {
        limits.input_rate = input_rate_limits_of<NU, T>(opts...);
    }
    const auto design = [&](const Integrators<NI, NY, T>& integ) {
        if constexpr (kFilter) {
            return designed<D>(noise_model(sys), Ts, weights, integ, limits, filter, offset_free, track, measured, delay, gain, handover, disturbance_limits, point);
        } else {
            return designed<D>(sys, Ts, weights, integ, limits, filter, offset_free, track, measured, delay, gain, handover, disturbance_limits, point);
        }
    };
    if constexpr (option_count<kind::IntegralAction, Opts...> > 0) { // there without a .Q too: integrators_of refuses it
        const auto action = the<kind::IntegralAction>(opts...);
        limits.integral = action.limits.template as<T>();
        const auto integ = integrators_of<NY, T>(action);
        auto       out = design(integ ? *integ : Integrators<NI, NY, T>{});
        if (!integ) {
            out = refused<decltype(out)>(DesignStatus::bad_weights); // an integrated output out of range or listed twice
        }
        return out;
    } else {
        return design(Integrators<0, NY, T>{});
    }
}

/**
 * @brief design::state_feedback in the plant's own domain (@p D plant) or at @p Ts: the LQ
 *        gain of @p lq (@p weights LQRWeights), placed at Poles or given as a Gain, on the
 *        measured state, or on a filter's estimate with a KalmanNoise, ObserverPoles or an
 *        ObserverGain among @p opts, about the point @p plant carries or an OperatingPoint among
 *        @p opts gives (plant_of, point_of).
 */
template<Domain D, PlantModel P, typename Weights, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_design_of(
    const P&                                                               plant,
    plant_scalar_t<P>                                                      Ts,
    const LQRWeights<plant_states<P>, plant_inputs<P>, plant_scalar_t<P>>& lq,
    const Weights&                                                         weights,
    const Opts&... opts
) {
    using T = plant_scalar_t<P>;
    constexpr size_t NX = plant_states<P>;
    constexpr size_t NU = plant_inputs<P>;
    constexpr size_t NY = plant_outputs<P>;
    constexpr size_t NW = plant_shape<plant_t<P>>::NW;
    constexpr size_t NV = plant_shape<plant_t<P>>::NV;
    const auto&      sys = plant_of(plant);
    check_held_outputs<NU, NY, integrator_count<Opts...>(), Opts...>(); // the target's: at most NU held
    constexpr bool kWeightsTwice = (GainSpec<Opts> || ...);
    static_assert(
        !kWeightsTwice,
        "The weights given twice: LQRWeights{...}, Poles{...} or Gain{.K = ...} is the one argument after the plant (and Ts), state_feedback(plant, [Ts,] weights, opts...)."
    );
    if constexpr (!kWeightsTwice) {
        state_feedback_options::check<Opts...>(); // the rest, once the weights are refused with their own message: one filter, r held one way
    }
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr bool   kApart = state_feedback_options::apart<Opts...>;        // one filter, r held one way: the option set's check says which two
    constexpr bool   kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_filtered<kFilter, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, kKalman, Opts...>() && check_point<P, Opts...>();
    constexpr bool   kOptionsFit = kModelFits && kApart;
    constexpr size_t NI = integrator_count<Opts...>();
    using FilterOption = option_t<kind::ObserverGain, option_t<kind::ObserverPoles, Unset, Opts...>, Opts...>;
    constexpr bool kGainCount = gain_spec_sized<Weights, NX, NU, NI, Opts...>;              // Poles' count, a Gain's size
    constexpr bool kFilterCount = filter_spec_sized<FilterOption, NX, NU, NY, NW, Opts...>; // ObserverPoles' count, an ObserverGain's size
    if constexpr (!kGainCount || !kFilterCount || !kOptionsFit) {
        if constexpr (!kModelFits) {
            // the model's message says why; a size is checked on a model that fits, one error per misuse
        } else if constexpr (!kGainCount) {
            static_cast<void>(check_gain_spec_size<Weights, NX, NU, NI, Opts...>());
        } else if constexpr (!kFilterCount) {
            static_cast<void>(check_filter_spec_size<FilterOption, NX, NU, NY, NW, Opts...>());
        }
        static_cast<void>(weights);
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(lq);
        (static_cast<void>(opts), ...);
        return StateFeedbackResult<NX, NU, T>{}; // the message says which: nothing further
    } else {
        auto out = state_feedback_counted<D>(sys, Ts, lq, gain_spec_of<T>(weights), point_of(plant, opts...), opts...);
        if constexpr (kFilter) {
            out.observer = recording_innovation<Opts...>(out.observer);
        }
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

} // namespace detail

/**
 * @brief The linear-quadratic state-feedback law in the plant's own time domain (DARE on a discrete plant; CARE on a continuous one with no option, a gain for analysis that no runtime runs): runs as StateFeedback, an LQR, LQI, LQG, LQGI or OFLQG as its options say.
 *
 * The cost is @p weights in the plant's own time domain: LQRWeights {.Q, .R, .N}, the same with
 * or without integral action, which brings its own cost. A law for a continuous plant is the
 * sampled form, state_feedback(plant, Ts, weights, opts…): on a continuous plant this form gives
 * the CARE gain alone, with no option, for analysis (StateFeedback refuses a continuous design), and
 * an option that needs a sampled model is refused with DesignStatus::invalid_sample_time. Poles{…} in their place places the gain
 * instead, and Gain{.K} gives it, with the same options (state_feedback(sys, poles, opts…),
 * state_feedback(sys, gain, opts…)). @p opts trail in any order, at most one of each kind:
 * - InputLimits{.lower, .upper}: the limits the law's command runs within, clamped into them
 *   (InputLimits).
 * - InputRateLimits{.lower, .upper}: the limits on the command's rate, in u's units per second:
 *   each tick the command is clamped into them times Ts about the input applied last tick, and
 *   into the InputLimits (InputRateLimits). The law's memory holds against both clamps.
 * - DemandLimit{.state, .outer, .lower, .upper}: a limit on what the outer terms, listed by index (the plant
 *   states, then the integrators), ask of one state (DemandLimit). The gain is the same without
 *   either.
 * - IntegralAction{.Q, .limits, .tracking_time, .outputs}: integrators on the listed
 *   outputs y = C·x + D·u, in that order (r follows it), every output when it lists none (then one
 *   integrator per output: a Q of another size with no list does not compile), with
 *   their cost .Q (NI × NI, a scalar for one), their limits and tracking time: runs as LQI,
 *   xi += Ts·(r − Ci·y).
 * - TrackedOutputs{{i, …}}: the listed outputs held at r through the model's steady-state target
 *   (x* = Nₓ·r, u* = Nᵤ·r): step(r, x). Refused with DesignStatus::singular when the steady state is
 *   not unique (NZ = NU) or none holds every r (NZ < NU), with not_converged when the target's
 *   least-squares solve does not converge (design::steady_state_target's), and with bad_weights for
 *   an index past the plant's outputs or listed twice; more tracked outputs than inputs does not
 *   compile, as no steady state holds them all, nor does a TrackedOutputs beside an IntegralAction,
 *   whose integrators hold r. A model error or a constant disturbance leaves an
 *   offset: an IntegralAction removes it.
 * - KalmanNoise{.Q, .R}: the law runs on a steady-state Kalman filter's estimate of the state
 *   (design::kalman's): LQG, LQGI with an IntegralAction. The noise is sized to the plant: Q NX × NX
 *   (the columns of G when it names them), R NY × NY; a noise of another size does not compile. It
 *   is the same with a disturbance model, whose own .walk the filter then reads.
 * - ObserverPoles{…}, in place of the KalmanNoise: the same filter on the same model, its gain
 *   placed. The poles are those of its error dynamics, (I − M·C)·A in the current form it runs
 *   (the same as A − L·C's, L = A·M), one per plant state and disturbance state; the delay
 *   states take theirs at 0. Refused as design::observer refuses them: invalid_parameter for a pole
 *   that is not finite, not_placeable or singular when the placement fails. Mixed with any weights:
 *   LQRWeights with ObserverPoles, Poles or a Gain with a KalmanNoise.
 * - ObserverGain{.M}, in place of the KalmanNoise: the same filter on the same model, its gain M
 *   given, one row per state of the filter's model (the plant's, the delay states', the
 *   disturbance's) and one column per reading; refused with invalid_parameter for an entry that
 *   is not finite and with not_stabilizable when (I − M·C)·A is not Schur stable (design::observer's
 *   check).
 * - A disturbance model, with a filter (a KalmanNoise, ObserverPoles or an ObserverGain): runs as
 *   OFLQG, the filter on [x; d] and the target under
 *   d̂. It says where d enters: InputDisturbance (B_d = B), OutputDisturbance (a bias on each
 *   reading), PlantDisturbance (the plant's own G and H) or CustomDisturbance (B_d and C_d given, with the
 *   outputs held offset-free); its .walk is the random walk of d (ND × ND), which a KalmanNoise's
 *   filter reads (a model without one does not compile there) and ObserverPoles or an ObserverGain
 *   do not. The filter's model is
 *   @f[
 *     x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad y_k = C x_k + C_d d_k + D u_k ,
 *   @f]
 *   and the target solves
 *   @f[
 *     \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *     \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *     =
 *     \begin{bmatrix} -B_d\hat d \\ r - C_{d,z}\hat d \end{bmatrix},
 *   @f]
 *   so the law is @f$ u = u_t - K(\hat x - x_t) @f$ with the plain gain. ND > NY does not
 *   compile; an augment the readings do not detect is refused with DesignStatus::not_detectable
 *   through a KalmanNoise and not_placeable (or singular) through ObserverPoles, and an
 *   ObserverGain whose error dynamics are not stable with not_stabilizable. A target needs a unique steady state
 *   for NZ = NU, else DesignStatus::singular, and more held outputs than inputs (a disturbance model that lists
 *   none, on a plant with more outputs than inputs) does not compile. An IntegralAction and a
 *   disturbance model are two offset-free choices, refused together. Without a filter a disturbance
 *   model does not compile: the filter is what estimates d.
 * - DisturbanceLimits{.lower, .upper}, with a disturbance model: the limits d̂ is clamped into
 *   after each update, one entry per disturbance state (DisturbanceLimits). The filter's gain is
 *   the same without them; without a disturbance model it does not compile.
 * - MeasuredDisturbance{.Bd}: a disturbance the law reads each tick, entering the plant's state
 *   through B_d (continuous with Ts, ZOH'd with the plant: d held over the period). The gain is the
 *   same; the target is the steady state under d, so the law is u = u_t(r, d) − K·(x − x_t(r, d)),
 *   the target the MPC poses its QP about. For a d held constant, as the MPC holds it over its
 *   horizon, that is the LQ-optimal law in the deviation from that steady state: no term beyond the
 *   target. A law whose r is not the target's takes the steady state under d that holds at 0 every
 *   output (a regulator, control(d)) or its integrated outputs (LQI, LQGI: d is fed forward, and the
 *   integrators hold r and take up what the model leaves). That is at most NU outputs, as any
 *   target's: a regulator on a plant with more outputs than inputs, or an LQI or LQGI with more
 *   integrators than inputs, does not compile under a MeasuredDisturbance; a regulator lists the
 *   ones it holds, TrackedOutputs{{i, …}} with r = 0. A filter
 *   takes d as a known input after u, its model's B [B, B_d] and its noise unchanged, and with a
 *   disturbance model the target is under [d̂; d], so d̂ estimates only what d does not account for.
 *   The runtime takes d after the reference and its feedforward: control(r, d), step(r, d, m),
 *   control(r, x_ref, u_ref, d), step(r, x_ref, u_ref, d, m). With an InputDelay d enters the
 *   plant, not the delay states.
 * - Handover{.fade_time}: the first command after the runtime's track(u, …) is u, the mismatch
 *   with the law's own decaying by exp(−Ts/fade_time) each tick (Handover), for the laws with
 *   nothing to preload: LQR, LQG and an OFLQG's transient (an LQI's or LQGI's preload is exact with
 *   NI ≥ NU; with it they fade what the preload leaves). The gain is the same; a fade_time that is not
 *   finite and positive is refused with DesignStatus::invalid_parameter.
 * - InputDelay<N>{θ}, on the sampled form state_feedback(plant, Ts, weights, …): the plant's input
 *   arrives θ late. The weights and the noise are the plant's, as without the delay; the cost is
 *   discretized exactly on the delayed model; a law on the measured state holds the inputs still on
 *   their way, a filter carries them. An InputDisturbance adds to u, so it reaches the plant through
 *   the delay states; a load on the plant itself, which acts at once, is CustomDisturbance{.Bd =
 *   sys.B, .Cd = sys.D}. A cross term N on a delayed input is refused with bad_weights: it pairs x(t)
 *   with a delay state that carries no input cost (N on an input with no delay is exact). On the
 *   discrete form a delay, input or output, does not compile: it is sampled with the plant.
 * - OutputDelay<M>{θ}, on the sampled form with a filter (LQG, LQGI, OFLQG): the readings
 *   arrive θ late. The filter is design::observer(plant, Ts, spec, …, OutputDelay<M>{θ})'s, which
 *   carries the delay states of the readings already taken, so the estimate is the current
 *   state; the gain is the plant's (the input-delayed plant's with an InputDelay too) and reads
 *   none of those delay states, and the target holds each at the steady output. update(y) takes
 *   the reading as it arrives. An LQGI's integrators integrate that late reading, so they agree
 *   with the gain's model at a steady state, not in a transient. A law on the measured state has
 *   no filter to carry the late readings and is refused at compile time.
 * - InnovationRecord{}, with a filter: it keeps its last innovation for estimator.innovation();
 *   without it a `constexpr` design's Law and ::Tunable hold none (InnovationRecord). Without a
 *   filter it does not compile.
 *
 * The LQ gain is refused with DesignStatus::bad_weights for an R that is not positive definite, a Q
 * or a joint cost [Q, N; Nᵀ, R] that is not positive semidefinite, or a mode on the stability
 * boundary the cost does not see; with not_stabilizable when (A, B) is not stabilizable; with
 * not_converged when the Riccati solve does not converge; and the discrete gain with singular when
 * R + BᵀSB is not positive definite. A discrete plant with an entry of A, B, C, D, G or H that is
 * not finite is refused with bad_weights.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto lqi = design::state_feedback(plant, kTs, {.Q = Q, .R = {R}}, IntegralAction{.Q = 80.0}, InputDelay<3>{0.022});
 * constexpr auto lqg = design::state_feedback(plant, kTs, {.Q = Q, .R = {R}}, KalmanNoise{.Q = Qn, .R = 0.01}, OutputDelay<2>{0.015});
 * constexpr auto oflqg = design::state_feedback(plant, kTs, {.Q = Q, .R = {R}}, KalmanNoise{.Q = Qn, .R = 0.01}, InputDisturbance{.walk = 0.25});
 * static constinit Law<lqi, float> law;
 * // each tick: law.update(x); u = law.control(r); write(sat(u)); law.back_calculate(sat(u)); law.predict();
 * @endcode
 * @note Compare with MATLAB®'s lqr(sys, Q, R, N), lqi, lqg(sys, QXU, QWV) and lqgtrack (the matlab::
 *       aliases); the offset-free law has none.
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, const detail::plant_weights_t<P>& weights, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::plant>(sys, detail::plant_scalar_t<P>{0}, weights, detail::LQGain{}, opts...);
}

/**
 * @brief The sampled-data linear-quadratic state-feedback law: the continuous plant, cost and noise densities, the law at @p Ts (ZOH, Van Loan), with the options of state_feedback(sys, weights, opts…).
 *
 * Refused with DesignStatus::invalid_sample_time when @p sys is already discrete or @p Ts is not
 * finite and positive, with bad_weights for an entry of A, B, C, D, G or H that is not finite, with
 * not_converged for a model that overflows within one period, and otherwise as
 * state_feedback(sys, weights, opts…).
 * @note Compare with MATLAB®'s lqrd(sys, Q, R, Ts) (matlab::lqrd).
 */
template<PlantModel P, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const detail::plant_weights_t<P>& weights, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::sampled>(sys, Ts, weights, detail::LQGain{}, opts...);
}

/**
 * @brief The state-feedback law placed at @p poles: the gain with eig(A − B·K) where they say, and
 *        every option of state_feedback(sys, weights, opts…), in the plant's own time domain.
 *
 * In place of the weights, Poles{…} (the placement kernel, design::detail::place_on: KNV, the Jordan construction,
 * Ackermann's gain for one input). The poles are the plant's states', then the integrators' of an
 * IntegralAction, z-plane on a discrete plant (s-plane, a continuous gain for analysis, on a
 * continuous one with no option that samples it); a wrong count does not compile. The options
 * are the LQ design's and mean the same: the target, the limits, the integrators (their .Q, a cost,
 * is not read: it sizes them), a filter (a KalmanNoise, ObserverPoles for a placed one, an ObserverGain for one given), a
 * disturbance model, a MeasuredDisturbance. The result is the LQ design's type, S zero, and runs
 * on the same runtime.
 *
 * Refused with DesignStatus::invalid_parameter for a pole that is not finite, not_placeable for a
 * mode the input does not reach or a pole repeated more times than placement takes (design::detail::place_gain),
 * singular for a rank-deficient B; the other statuses as the LQ design's.
 *
 * @code
 * constexpr auto placed = design::state_feedback(discrete_plant, design::Poles{0.9, 0.95});
 * static constinit Law<placed, float> law; // the LQR of the same shape
 * @endcode
 * @note Compare with MATLAB®'s place(A, B, p) and acker, then reg or lqgtrack's law around it.
 */
template<PlantModel P, size_t N, typename U, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, const Poles<N, U>& poles, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::plant>(sys, detail::plant_scalar_t<P>{0}, detail::plant_weights_t<P>{}, poles, opts...);
}

/**
 * @brief The sampled-data state-feedback law placed at @p poles: s-plane poles in rad/s, mapped
 *        to z = e^{s·Ts} on the ZOH model, with the options of state_feedback(sys, Ts, weights, opts…).
 *
 * The gain is the placement on the ZOH plant, poles mapped z = e^{s·Ts} (matlab::place on c2d(sys, Ts)), and on the law's model with its
 * integrators and an InputDelay's delay states otherwise: the delay states, which only hold the
 * commands still on their way, take their poles at 0 (deadbeat), on top of the list. With one
 * input the gain is unique; with several, a pole is placed at most NU times, so an InputDelay of
 * N ≥ 2 delay states per input is refused with not_placeable.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr double kTsFast = 0.001;
 * constexpr auto lqi = design::state_feedback(plant, kTs, design::Poles{-8.0, -12.0, -4.0}, IntegralAction{.Q = 80.0});
 * constexpr auto adrc_like = design::state_feedback(chain, kTsFast, design::Poles{-8.0, -8.0}, design::ObserverPoles{-40.0, -40.0, -40.0}, design::InputDisturbance{});
 * @endcode
 * @note Compare with MATLAB®'s place(A, B, exp(p·Ts)) on c2d(sys, Ts).
 */
template<PlantModel P, size_t N, typename U, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Poles<N, U>& poles, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::sampled>(sys, Ts, detail::plant_weights_t<P>{}, poles, opts...);
}

/**
 * @brief The state-feedback law of the gain @p gain, given: u = −K·[x; v; ξ] with every option of
 *        state_feedback(sys, weights, opts…), K checked on the law's model, in the plant's own time domain.
 *
 * In place of the weights, Gain{.K} (a gain from MATLAB®, a tuning tool or another design). K is
 * one row per input and one column per state of the law's model: the plant's states, then the
 * integrators of an IntegralAction, the columns the LQ design's K has (StateFeedbackResult::
 * state_gain(), integral_gain()); a wrong size does not compile. On a discrete plant K is the
 * discrete law's gain; on a continuous one with no option that samples it, the continuous gain,
 * for analysis. The options are the LQ design's and mean the same: the target, the limits, the
 * integrators (their .Q, a cost, is not read: it sizes them) and their anti-windup map, which is
 * formed from K, a filter (a KalmanNoise, ObserverPoles, an ObserverGain), a disturbance model, a
 * MeasuredDisturbance. The result is the LQ design's type, S zero, and runs on the same runtime.
 *
 * The gain is checked as design::observer checks an ObserverGain (design::detail::given_gain_on):
 * refused with DesignStatus::invalid_parameter for an entry that is not finite, and with
 * not_stabilizable when the loop it closes on the model, A − B·K with the integrators, is not
 * Schur stable (Hurwitz for the continuous gain); its eigenvalues are the result's @c e. The
 * other statuses are the LQ design's.
 *
 * @code
 * constexpr auto given = design::state_feedback(discrete_plant, design::Gain{.K = Matrix{{12.5, 4.2}}}, design::TrackedOutputs{{0}});
 * static constinit Law<given, float> law; // the LQR of the same shape
 * @endcode
 * @note Compare with MATLAB®'s reg(sys, K, L) and lqgreg(kest, K), which take a K of any origin.
 */
template<PlantModel P, size_t NG, size_t NK, typename U, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, const Gain<NG, NK, U>& gain, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::plant>(sys, detail::plant_scalar_t<P>{0}, detail::plant_weights_t<P>{}, gain, opts...);
}

/**
 * @brief The sampled-data state-feedback law of the gain @p gain, given: K the sampled law's gain at
 *        @p Ts, on the ZOH model, with the options of state_feedback(sys, Ts, weights, opts…).
 *
 * K is the discrete gain the law runs every Ts, not a continuous one: it is checked on the ZOH
 * model of the plant at Ts, as the LQ design's gain would be. Its columns are the law's model's,
 * as the LQ design's K: the plant's states, then the N·NU delay states of an InputDelay<N>
 * ([v(k−1); …; v(k−N)], the commands sent that have not reached the plant; delay_gain()), then the
 * integrators. A disturbance model's states and an OutputDelay's take none. The closed loop is
 * checked on that whole model, the delay states included.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto lqi = design::state_feedback(plant, kTs, {.Q = Q, .R = {R}}, IntegralAction{.Q = 80.0}, InputDelay<2>{0.015});
 * constexpr auto same = design::state_feedback(plant, kTs, design::Gain{.K = lqi.K}, IntegralAction{.Q = 80.0}, InputDelay<2>{0.015});
 * @endcode
 * @note Compare with MATLAB®'s lqgreg(kest, K) on c2d(sys, Ts).
 */
template<PlantModel P, size_t NG, size_t NK, typename U, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Gain<NG, NK, U>& gain, const Opts&... opts) {
    return detail::state_feedback_design_of<detail::Domain::sampled>(sys, Ts, detail::plant_weights_t<P>{}, gain, opts...);
}

} // namespace design
} // namespace damp

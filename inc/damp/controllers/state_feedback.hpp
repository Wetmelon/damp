// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_feedback.hpp
 * @brief design::state_feedback: the linear-quadratic state-feedback designs, the law picked by its options
 *
 * design::state_feedback(plant, [Ts,] spec, opts...) → StateFeedbackResult, which runs as
 * StateFeedback (`Law<kRes, T>`, or `StateFeedback law{res}`) of the kind its options name, each
 * kind's name an alias of it that takes only that kind's design (`LQI law{res}`). The spec is
 * LQRCost{.Q, .R, .N}, the LQ gain, Poles{…}, the gain placed there, or Gain{.K}, the gain given; a
 * KalmanNoise among the options gives the law a Kalman filter, ObserverPoles{…} a placed one and
 * ObserverGain{.M} one given, any of them with any spec:
 *
 * | KalmanNoise (or ObserverPoles, ObserverGain) among the options | Other options | Kind |
 * | --- | --- | --- |
 * | — | none | LQR on the measured state (MATLAB®'s lqr, lqrd) |
 * | — | IntegralAction{.Q[, .outputs = {i, …}]}: its own cost, every output unless it lists them | LQI (lqi) |
 * | — | TrackedOutputs{{i, …}} | LQR holding the outputs at r through the steady-state target |
 * | KalmanNoise | none | LQG: LQR on a Kalman filter's estimate (lqg) |
 * | KalmanNoise | IntegralAction | LQGI (lqgtrack) |
 * | KalmanNoise | TrackedOutputs | LQG holding the outputs at r |
 * | KalmanNoise | a disturbance model | LQG holding the outputs at r without offset: a filter on [x; d] and the target under d̂ |
 * | either | MeasuredDisturbance{Bd}, beside any of these (an LQI or LQGI with at most NU integrators) | the same law, its target under the d it reads each tick |
 *
 * With Ts, InputDelay<N>{θ} among the options designs any of these on the plant whose input
 * arrives θ late, and OutputDelay<M>{θ} the ones with a filter on readings that arrive θ late. The options trail in any order, at most one of each kind (design/options.hpp).
 * This header includes StateFeedback and the four names, so the law a design names deploys from it. The matlab::
 * aliases (lqr, dlqr, lqrd, lqi, lqg, lqgtrack) take MATLAB®'s arguments and call through.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/state_feedback_design.hpp"
#include "damp/controllers/law.hpp"
#include "damp/controllers/lqg.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqgi.hpp"                   // IWYU pragma: export
#include "damp/controllers/lqi.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqr.hpp"                    // IWYU pragma: export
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
 *        its scalar `T`: Ci of the outputs it lists (every one, in order, when it lists none), its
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
 *        model). A spec among them is the spec given twice, refused with their own message.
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
    kind::OperatingPoint>;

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

/** @brief The gain a design's spec asks for: the LQ gain of LQRCost. */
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
    const LQRCost<NX, NU, T>&                cost,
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
    const auto                                 offset_free = option<kind::Disturbance>(detail::Absent{}, opts...);
    const auto                                 track = option<kind::TrackedOutputs>(detail::Absent{}, opts...);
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
            return designed<D>(noise_model(sys), Ts, cost, integ, limits, filter, offset_free, track, measured, delay, gain, handover, disturbance_limits, point);
        } else {
            return designed<D>(sys, Ts, cost, integ, limits, filter, offset_free, track, measured, delay, gain, handover, disturbance_limits, point);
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
 * @brief design::state_feedback in the plant's own domain (@p D plant) or at `Ts`: the LQ
 *        gain of @p lq (@p spec LQGain), placed at Poles or given as a Gain, on the
 *        measured state, or on a filter's estimate with a KalmanNoise, ObserverPoles or an
 *        ObserverGain among @p opts, about the point @p plant carries or an OperatingPoint among
 *        @p opts gives (plant_of, point_of).
 */
template<Domain D, PlantModel P, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_design_of(
    const P&                                                            plant,
    plant_scalar_t<P>                                                   Ts,
    const LQRCost<plant_states<P>, plant_inputs<P>, plant_scalar_t<P>>& lq,
    const Spec&                                                         spec,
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
    constexpr bool kSpecTwice = (GainSpec<Opts> || ...);
    static_assert(
        !kSpecTwice,
        "The spec given twice: LQRCost{...}, Poles{...} or Gain{.K = ...} is the one argument after the plant (and Ts), state_feedback(plant, [Ts,] spec, opts...), never an option."
    );
    if constexpr (!kSpecTwice) {
        state_feedback_options::check<Opts...>(); // the rest, once the spec is refused with its own message: one filter, r held one way
    }
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr bool   kApart = state_feedback_options::apart<Opts...>;        // one filter, r held one way: the option set's check says which two
    constexpr bool   kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_filtered<kFilter, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, kKalman, Opts...>() && check_point<P, Opts...>();
    constexpr bool   kOptionsFit = kModelFits && kApart;
    constexpr size_t NI = integrator_count<Opts...>();
    using FilterOption = option_t<kind::ObserverGain, option_t<kind::ObserverPoles, Unset, Opts...>, Opts...>;
    constexpr bool kGainCount = gain_spec_sized<Spec, NX, NU, NI, Opts...>;                 // Poles' count, a Gain's size
    constexpr bool kFilterCount = filter_spec_sized<FilterOption, NX, NU, NY, NW, Opts...>; // ObserverPoles' count, an ObserverGain's size
    if constexpr (!kGainCount || !kFilterCount || !kOptionsFit) {
        if constexpr (!kModelFits) {
            // the model's message says why; a size is checked on a model that fits, one error per misuse
        } else if constexpr (!kGainCount) {
            static_cast<void>(check_gain_spec_size<Spec, NX, NU, NI, Opts...>());
        } else if constexpr (!kFilterCount) {
            static_cast<void>(check_filter_spec_size<FilterOption, NX, NU, NY, NW, Opts...>());
        }
        static_cast<void>(spec);
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(lq);
        (static_cast<void>(opts), ...);
        return StateFeedbackResult<NX, NU, T>{}; // the message says which: nothing further
    } else {
        auto out = state_feedback_counted<D>(sys, Ts, lq, gain_spec_of<T>(spec), point_of(plant, opts...), opts...);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

/** @brief The kinds design::state_feedback's spec takes: LQRCost, Poles or Gain, by its type. */
using state_feedback_spec = spec_set<kind::GainSpec>;

/**
 * @brief An LQRCost sized to the plant: NX states and NU inputs. A compile error otherwise, the
 *        sizes its template arguments.
 */
template<size_t kStatesExpected, size_t kInputsExpected, size_t kStatesGiven, size_t kInputsGiven>
consteval bool lq_cost_size() {
    static_assert(
        kStatesExpected == kStatesGiven && kInputsExpected == kInputsGiven,
        "LQRCost is sized to the plant (the comparison: its states and inputs == the cost's): .Q NX x NX, .R NU x NU, .N NX x NU. "
        "A field left out takes its size from the others; a lone .Q or .R, which the deduction guides cannot tell apart, sizes both (NX = NU): "
        "give both, or name the type, LQRCost<NX, NU>{...}."
    );
    return kStatesExpected == kStatesGiven && kInputsExpected == kInputsGiven;
}

/**
 * @brief design::state_feedback's two forms, once the spec in its slot is read: an LQRCost sized
 *        to the plant, in its scalar, for the LQ gain; Poles or a Gain for one placed or given.
 *        Anything else there, bare braces included, does not compile (state_feedback_spec). @p sys
 *        is a StateSpace or a linearization that carries its point (PlantModel).
 */
template<Domain D, PlantModel P, typename Spec, typename... Opts>
[[nodiscard]] constexpr auto state_feedback_spec_of(const P& sys, plant_scalar_t<P> Ts, const Spec& spec, const Opts&... opts) {
    using T = plant_scalar_t<P>;
    constexpr size_t NX = plant_states<P>;
    constexpr size_t NU = plant_inputs<P>;
    if constexpr (!state_feedback_spec::check<Spec>()) {
        static_cast<void>(sys);
        static_cast<void>(Ts);
        static_cast<void>(spec);
        (static_cast<void>(opts), ...);
        return StateFeedbackResult<NX, NU, T>{}; // the message says why: nothing further
    } else if constexpr (is_lq_cost<Spec>) {
        if constexpr (!lq_cost_size<NX, NU, Spec::states, Spec::inputs>()) {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return StateFeedbackResult<NX, NU, T>{}; // the message says why: nothing further
        } else {
            return state_feedback_design_of<D>(sys, Ts, spec.template as<T>(), LQGain{}, opts...);
        }
    } else {
        return state_feedback_design_of<D>(sys, Ts, LQRCost<NX, NU, T>{}, spec, opts...);
    }
}

} // namespace detail

/**
 * @brief The state-feedback law in the plant's own time domain: the LQ gain of a cost (the DARE
 *        gain on a discrete plant, the CARE gain on a continuous one, for analysis), placed at
 *        poles, or given.
 *
 * The linear-quadratic state-feedback law, run as the kind its options pick: an LQR on the
 * measured state, an LQI with an IntegralAction, an LQG or LQGI with a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), and an LQG with a filter and a disturbance model, which holds
 * r without offset. It deploys as StateFeedback, as `Law<kRes, T>` or `StateFeedback law{res}`;
 * the aliases LQR, LQI, LQG and LQGI each take only their own kind's design (`LQI law{res}`).
 *
 * This form takes the plant as it is. On a discrete plant an LQRCost is a cost per sample,
 * @f$ \sum_k x_k^T Q x_k + u_k^T R u_k + 2 x_k^T N u_k @f$, and the gain solves the DARE at the
 * plant's period. On a continuous plant it gives the gain alone, the CARE gain of a cost, with no
 * option, for analysis: StateFeedback refuses a continuous design, and an option that needs a
 * sampled model is refused with DesignStatus::invalid_sample_time. A law for a continuous plant is
 * the sampled form, state_feedback(plant, Ts, spec, opts…).
 *
 * The spec is the argument after the plant, one of three kinds, recognized by its type:
 * - LQRCost{.Q, .R, .N}: the LQ gain of that cost, in the plant's own time domain, the same with
 *   or without integral action, which brings its own cost. Its sizes come from its fields, and a
 *   cost of another size than the plant's does not compile.
 * - Poles{…}: the gain placed there, eig(A − B·K) where they say. The poles are the plant's
 *   states', then the integrators' of an IntegralAction: z-plane on a discrete plant, s-plane on a
 *   continuous one with no option that samples it (a continuous gain, for analysis). A wrong count
 *   does not compile. A disturbance model's states take none, since the target cancels them.
 * - Gain{.K}: the gain given (from MATLAB®, a tuning tool or another design), u = −K·[x; v; ξ]. K
 *   has one row per input and one column per state of the law's model: the plant's states, then the
 *   integrators of an IntegralAction, the columns the LQ design's K has
 *   (StateFeedbackResult::state_gain(), integral_gain()). A wrong size does not compile. On a
 *   discrete plant K is the discrete law's gain; on a continuous one with no option that samples
 *   it, the continuous gain, for analysis. An IntegralAction's anti-windup map is formed from K,
 *   and the eigenvalues of the loop it closes are the result's @c e.
 *
 * Bare braces name no kind and do not compile, nor does anything else in the spec's place. Placed
 * or given, the gain takes every option and means the same by it; the result is the LQ design's
 * type, with S zero, and runs on the same runtime.
 *
 * The plant is a StateSpace or a linearization, which carries its operating point. About a point,
 * the linearization's or an OperatingPoint option's, the gain, the filter and the target are the
 * deviation model's, and the law runs in absolute units: update takes the absolute state or
 * reading, r is in y's units, a planned trajectory without r is absolute, and the command, its
 * limits, the estimate and the target are absolute. x_ref and u_ref beside r are a difference from
 * the target. A linearization that failed is refused with its own status.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr auto kLqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::IntegralAction{.Q = 80.0}, design::InputDelay<3>{0.022});
 * constexpr auto kLqg = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::KalmanNoise{.Q = Qn, .R = 0.01}, design::OutputDelay<2>{0.015});
 * constexpr auto kLqgLoad = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::KalmanNoise{.Q = Qn, .R = 0.01}, design::InputDisturbance{.walk = 0.25});
 * constexpr auto kPlaced = design::state_feedback(discrete_plant, design::Poles{0.9, 0.95});
 * constexpr auto kGiven = design::state_feedback(discrete_plant, design::Gain{.K = Matrix{{12.5, 4.2}}}, design::TrackedOutputs{{0}});
 * static constinit Law<kLqi, float> law;
 * // each tick: law.update(x); u = law.control(r); write(sat(u)); law.back_calculate(sat(u)); law.predict();
 * @endcode
 *
 * @param sys The plant, a StateSpace or a linearization that carries its operating point: discrete, or continuous, for the gain alone without `Ts` and sampled with `Ts`.
 * @param spec The gain's spec, in the plant's time domain: the LQ cost LQRCost{.Q, .R, .N}, a cost per sample on a discrete plant, the integrands of the cost on a continuous one; Poles{…}, in the z-plane on a discrete plant, the s-plane [rad/s] on a continuous one, the plant's states' then the integrators'; or Gain{.K}, one row per input and one column per state of the law's model, with `Ts` the sampled law's gain.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref StateFeedbackResult, with the gain, the closed-loop poles, the status, and the filter, integrators and target its options add.
 *
 * @par Options
 * - `InputLimits`: the command control returns is clamped into them, per input, and the law's
 *   memory holds against that clamp. The gain is the same without them.
 * - `InputRateLimits`: a clamp on the command's move. Each tick the command is clamped into
 *   u_prev + [lower, upper]·Ts and the InputLimits, u_prev being the law's share of the input
 *   applied last tick (back_calculate's u_sat − u_ff, else the last command). The law's memory
 *   holds against that clamp as against the InputLimits'.
 * - `DemandLimit`: a limit on what the outer terms, listed by index (the plant states, then the
 *   integrators), ask of one state, its ends values of that state: absolute about an operating
 *   point, as the InputLimits are. The gain is the same without it.
 * - `IntegralAction`: integrators on the listed outputs y = C·x + D·u, in that order (r follows
 *   it), every output when it lists none, with their cost .Q (NI × NI, a scalar for one), their
 *   limits and tracking time. The law runs as LQI, or LQGI with a filter: ξ += Ts·(r − Ci·y). The
 *   LQRCost is the same with or without it: the integrators bring their own cost. With Poles or a
 *   Gain in place of the cost, .Q is not read: it only sizes the integrators.
 * - `TrackedOutputs`: the listed outputs held at r through the model's steady-state target
 *   (x* = Nₓ·r, u* = Nᵤ·r), ticked as step(r, x). A model error or a constant disturbance leaves
 *   an offset: an IntegralAction removes it. More tracked outputs than inputs does not compile, as
 *   no steady state holds them all, and neither does a TrackedOutputs beside an IntegralAction,
 *   whose integrators hold r.
 * - `KalmanNoise`: the law runs on a steady-state Kalman filter's estimate of the state
 *   (design::kalman's): LQG, or LQGI with an IntegralAction. The noise is sized to the plant: Q is
 *   NX × NX (the columns of G when the plant names them) and R is NY × NY; a noise of another size
 *   does not compile. With a disturbance model the filter also reads the model's .walk.
 * - `ObserverPoles`: in place of the KalmanNoise, the same filter on the same model with its gain
 *   placed. The poles are those of its error dynamics, (I − M·C)·A in the current form it runs
 *   (the same as A − L·C's, L = A·M), one per plant state and disturbance state; the delay states
 *   take theirs at 0. It mixes with any spec: an LQRCost with ObserverPoles, or Poles or a Gain
 *   with a KalmanNoise.
 * - `ObserverGain`: in place of the KalmanNoise, the same filter on the same model with its gain
 *   M given: one row per state of the filter's model (the plant's, the delay states', the
 *   disturbance's) and one column per reading.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: with a
 *   filter, the law is an LQG whose filter estimates [x; d], and the law holds r at the target
 *   under d̂, u = u_t − K·(x̂ − x_t) with the plain gain (see Algorithm). Without a filter a
 *   disturbance model does not compile: the filter is what estimates d. ND > NY does not compile,
 *   and neither do more held outputs than inputs (a disturbance model that lists none, on a plant
 *   with more outputs than inputs). An IntegralAction and a disturbance model are two offset-free
 *   choices, refused together.
 * - `DisturbanceLimits`: with a disturbance model, the filter's d̂ is clamped into them after each
 *   update. The filter's gain is the same without them; without a disturbance model it does not
 *   compile.
 * - `MeasuredDisturbance`: the gain is the same, and the target is the steady state under the d
 *   the law reads each tick, so the law is u = u_t(r, d) − K·(x − x_t(r, d)). For a d held
 *   constant, as the MPC holds it over its horizon, that is the LQ-optimal law in the deviation
 *   from that steady state. A law whose r is not the target's takes the steady state under d that
 *   holds every output at 0 (a regulator, control(d)) or its integrated outputs (LQI, LQGI: d is
 *   fed forward, and the integrators hold r and take up what the model leaves). That is at most
 *   NU outputs: a regulator on a plant with more outputs than inputs, or an LQI or LQGI with more
 *   integrators than inputs, does not compile under a MeasuredDisturbance; a regulator lists the
 *   ones it holds, TrackedOutputs{{i, …}} with r = 0. A filter takes d as a known input after u,
 *   and with a disturbance model the target is under [d̂; d], so d̂ estimates only what d does not
 *   account for. The runtime takes d after the reference and its feedforward: control(r, d),
 *   step(r, d, m), control(r, x_ref, u_ref, d), step(r, x_ref, u_ref, d, m). With an InputDelay,
 *   d enters the plant, not the delay states.
 * - `Handover`: the first command after the runtime's track(u, …) is u, and the mismatch with the
 *   law's own command decays by exp(−Ts/fade_time) each tick. It is for the laws with nothing to
 *   preload: LQR, LQG and the transient of an LQG with a disturbance model. An LQI's or LQGI's
 *   preload is exact with NI ≥ NU; with a Handover they fade what the preload leaves. The gain is
 *   the same.
 * - `InputDelay`: on the sampled form only, the plant's input arrives θ late. The cost and the
 *   noise are the plant's, as without the delay, and the cost is discretized exactly on the
 *   delayed model. A law on the measured state holds the inputs still on their way; a filter
 *   carries them. An InputDisturbance adds to u, so it reaches the plant through the delay states;
 *   a load on the plant itself, which acts at once, is CustomDisturbance{.Bd = sys.B, .Cd = sys.D}.
 * - `OutputDelay`: on the sampled form with a filter (LQG, LQGI), the readings arrive θ
 *   late. The filter is design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})'s, which carries
 *   the delay states of the readings already taken, so the estimate is the current state. The gain
 *   is the plant's (the input-delayed plant's with an InputDelay too) and reads none of those delay
 *   states, and the target holds each at the steady output. update(y) takes the reading as it
 *   arrives. An LQGI's integrators integrate that late reading, so they agree with the gain's model
 *   at a steady state, not in a transient. A law on the measured state has no filter to carry the
 *   late readings and does not compile.
 * - `OperatingPoint`: the point a StateSpace plant's model is about, its fields left out filled (x
 *   and u zero, y the model's C·x + D·u there). The law runs about it in absolute units, as about a
 *   linearization's point, and the result carries it (StateFeedbackResult::operating_point).
 *   Beside a linearization, which carries its own point, it does not compile.
 *
 * @par Errors
 * - `bad_weights`: R is not positive definite, Q, or the joint cost [Q, N; Nᵀ, R], is not positive
 *   semidefinite, or a mode on the stability boundary is one the cost does not see. Also an entry
 *   of A, B, C, D, G or H that is not finite on a discrete plant, an integrated or tracked output
 *   past the plant's outputs or listed twice, and a cross term N on a delayed input (it pairs x(t)
 *   with a delay state that carries no input cost; N on an input with no delay is exact).
 * - `not_stabilizable`: (A, B) is not stabilizable, a Gain's loop A − B·K with the integrators is
 *   not Schur stable (Hurwitz for the continuous gain), or an ObserverGain's error dynamics
 *   (I − M·C)·A are not Schur stable.
 * - `not_converged`: the Riccati solve does not converge, or a target's least-squares solve does
 *   not.
 * - `singular`: R + BᵀSB is not positive definite (the discrete gain), or a target's steady state
 *   is not unique (NZ = NU) or none holds every r (NZ < NU). Also a rank-deficient B under Poles,
 *   and a placement that fails through ObserverPoles.
 * - `not_detectable`: a disturbance model whose augment the readings do not detect, through a
 *   KalmanNoise.
 * - `not_placeable`: Poles on a mode the input does not reach, or a pole repeated more times than
 *   placement takes; ObserverPoles whose placement fails, including a disturbance augment the
 *   readings do not detect.
 * - `invalid_parameter`: a pole of Poles or ObserverPoles, or an entry of a Gain or an
 *   ObserverGain, that is not finite; a Handover fade_time that is not finite and positive; an
 *   operating point with an entry that is not finite.
 * - `invalid_sample_time`: an option that needs a sampled model, on a continuous plant without Ts.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the law would hold x_op with u_op, where the model moves.
 *
 * @par Algorithm
 * The LQ gain solves the algebraic Riccati equation on the law's model: the plant, then an
 * InputDelay's delay states, then the integrators. Poles are placed with the method of Kautsky,
 * Nichols and Van Dooren, the Jordan construction for a repeated pole, and Ackermann's formula for
 * one input. A Gain is checked as design::observer checks an ObserverGain: its entries, then the
 * eigenvalues of the loop it closes on the law's model. With a disturbance model the filter's
 * model is
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * and the target solves
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ r - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * so the law is @f$ u = u_t - K(\hat x - x_t) @f$ with the plain gain.
 *
 * @note Compare with MATLAB®'s lqr(sys, Q, R, N), lqi, lqg(sys, QXU, QWV) and lqgtrack (the matlab::
 *       aliases), place(A, B, p) and acker, and reg(sys, K, L) or lqgreg(kest, K) for a K of any
 *       origin; the offset-free law has none.
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto state_feedback(const P& sys, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::state_feedback_spec_of<detail::Domain::plant>(sys, detail::plant_scalar_t<P>{0}, spec, opts...);
}

/**
 * @brief The sampled-data state-feedback law: the continuous plant, cost and noise densities, and
 *        the law at Ts (ZOH, Van Loan).
 *
 * The plant is discretized with a zero-order hold, and the cost and the noise densities with Van
 * Loan's method, so the LQ gain is the exact sampled-data LQ gain at Ts. An LQRCost is continuous:
 * Q and R weigh @f$ \int x^T Q x + u^T R u + 2 x^T N u \, dt @f$. The same cost on a discrete plant
 * is a cost per sample, about the continuous cost times Ts. The specs and the options are those of
 * state_feedback(sys, spec, opts…) and mean the same; InputDelay and OutputDelay are taken on this
 * form only.
 *
 * Poles{…} are s-plane poles in rad/s, mapped to z = e^{s·Ts} on the ZOH model (matlab::place on
 * c2d(sys, Ts)), and placed on the law's model with its integrators and an InputDelay's delay
 * states. The delay states, which only hold the commands still on their way, take their poles at 0
 * (deadbeat), on top of the list. With one input the gain is unique; with several, a pole is
 * placed at most NU times.
 *
 * Gain{.K} is the discrete gain the law runs every Ts, not a continuous one: it is checked on the
 * ZOH model of the plant at Ts, as the LQ design's gain would be. Its columns are the law's
 * model's, as the LQ design's K: the plant's states, then the N·NU delay states of an InputDelay<N>
 * ([v(k−1); …; v(k−N)], the commands sent that have not reached the plant; delay_gain()), then
 * the integrators. A disturbance model's states and an OutputDelay's take none. The closed loop
 * is checked on that whole model, the delay states included.
 *
 * @code
 * constexpr double kTs = 0.01;
 * constexpr double kTsFast = 0.001;
 * constexpr auto lqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::IntegralAction{.Q = 80.0}, design::InputDelay<2>{0.015});
 * constexpr auto same = design::state_feedback(plant, kTs, design::Gain{.K = lqi.K}, design::IntegralAction{.Q = 80.0}, design::InputDelay<2>{0.015});
 * constexpr auto placed = design::state_feedback(plant, kTs, design::Poles{-8.0, -12.0, -4.0}, design::IntegralAction{.Q = 80.0});
 * constexpr auto adrc_like = design::state_feedback(chain, kTsFast, design::Poles{-8.0, -8.0}, design::ObserverPoles{-40.0, -40.0, -40.0}, design::InputDisturbance{});
 * @endcode
 *
 * @param sys The plant, a StateSpace or a linearization that carries its operating point: discrete, or continuous, for the gain alone without `Ts` and sampled with `Ts`.
 * @param Ts The law's sample period [s], finite and positive.
 * @param spec The gain's spec, in the plant's time domain: the LQ cost LQRCost{.Q, .R, .N}, a cost per sample on a discrete plant, the integrands of the cost on a continuous one; Poles{…}, in the z-plane on a discrete plant, the s-plane [rad/s] on a continuous one, the plant's states' then the integrators'; or Gain{.K}, one row per input and one column per state of the law's model, with `Ts` the sampled law's gain.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref StateFeedbackResult at Ts, with S zero for Poles or a Gain.
 *
 * @par Errors
 * - `invalid_sample_time`: sys is already discrete, or Ts is not finite and positive.
 * - `bad_weights`: an entry of A, B, C, D, G or H is not finite.
 * - `not_converged`: the model overflows within one period.
 * - `not_placeable`: Poles with an InputDelay of N ≥ 2 delay states per input on a plant with
 *   several inputs, whose delay poles at 0 repeat more than NU times.
 *
 * @note Compare with MATLAB®'s lqrd(sys, Q, R, Ts) (matlab::lqrd), place(A, B, exp(p·Ts)) on
 *       c2d(sys, Ts), and lqgreg(kest, K) on c2d(sys, Ts).
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::state_feedback_spec_of<detail::Domain::sampled>(sys, Ts, spec, opts...);
}

} // namespace design
} // namespace damp

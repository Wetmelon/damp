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
 * KalmanNoise among the options gives the law a Kalman filter, ObserverPoles{…} a placed one, and
 * ObserverGain{.M} one given, any of them with any spec:
 *
 * | KalmanNoise (or ObserverPoles, ObserverGain) among the options | Other options | Kind |
 * | --- | --- | --- |
 * | — | none | LQR on the measured state (MATLAB®'s lqr, lqrd) |
 * | — | IntegralAction{.Q[, .outputs = {i, …}]}: its own cost, every output unless it lists them | LQI (lqi) |
 * | — | TrackedOutputs{{i, …}} | LQR holding the outputs at y_ref through the steady-state target |
 * | KalmanNoise | none | LQG: LQR on a Kalman filter's estimate (lqg) |
 * | KalmanNoise | IntegralAction | LQGI (lqgtrack) |
 * | — or KalmanNoise | TrackedOutputs{{0, 1}}, IntegralAction{.Q, .outputs = {0}} | LQI or LQGI: output 0 integrated, output 1 in feedforward alone |
 * | KalmanNoise | the same and InputDisturbance{{1}} | LQGI: output 0 without offset by its integrator, output 1 by d̂ |
 * | KalmanNoise | TrackedOutputs | LQG holding the outputs at y_ref |
 * | KalmanNoise | a disturbance model | LQG holding the outputs at y_ref without offset: a filter on [x; d] and the target under d̂ |
 * | either | MeasuredDisturbance{Bd}, beside any of these (at most NU tracked outputs) | the same law, its target under the d it reads each tick |
 *
 * With Ts, InputDelay<N>{θ} among the options designs any of these on the plant whose input
 * arrives θ late, and OutputDelay<M>{θ} the ones with a filter on readings that arrive θ late. The options trail in any order, at most one of each kind (design/options.hpp).
 * This header includes StateFeedback and the four names, so the law a design names deploys from it. The matlab::
 * aliases (lqr, dlqr, lqrd, lqi, lqg, lqgtrack) take MATLAB®'s arguments and call through.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/state_feedback_design.hpp"
#include "damp/controllers/lqg.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqgi.hpp"                   // IWYU pragma: export
#include "damp/controllers/lqi.hpp"                    // IWYU pragma: export
#include "damp/controllers/lqr.hpp"                    // IWYU pragma: export
#include "damp/controllers/state_feedback_runtime.hpp" // IWYU pragma: export
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export
#include "damp/design/anti_windup.hpp"     // IWYU pragma: export
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/margins.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/setpoint_weights.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {
namespace design {
namespace detail {

/**
 * @brief @p action on the outputs @p track lists (a TrackedOutputs, or Absent): itself where it
 *        lists its own or @p track none
 */
template<typename TQ, size_t NL, typename TE, size_t NP, typename Track>
[[nodiscard]] constexpr auto integrating(const ::damp::design::IntegralAction<TQ, NL, TE, NP>& action, const Track& track) {
    constexpr size_t NZ = outputs_listed<Track>;
    if constexpr (NL == 0 && NZ > 0) {
        ::damp::design::IntegralAction<TQ, NZ, TE, NP> out{};
        out.Q = action.Q;
        out.integral_max = action.integral_max;
        for (size_t i = 0; i < NZ; ++i) {
            out.outputs[i] = track.outputs[i];
        }
        if constexpr (NP > 0) {
            for (size_t i = 0; i < NP; ++i) {
                out.paired_inputs[i] = action.paired_inputs[i];
            }
        }
        return out;
    } else {
        static_cast<void>(track);
        return action;
    }
}

/** @brief The options of @p Opts on integrators, IntegralLimits, AntiWindup, and SetpointWeights, have an IntegralAction beside them to act on, or there are none. */
template<typename... Opts>
inline constexpr bool integral_options_apply = option_count<kind::IntegralAction, Opts...> > 0
                                            || (option_count<kind::IntegralLimits, Opts...> + option_count<kind::AntiWindup, Opts...> + option_count<kind::SetpointWeights, Opts...>) == 0;

/**
 * @brief The compile-time check of the counts of an IntegralAction among @p Opts on a plant of @p NY
 *        outputs: a .Q, square, one integrator per output it lists, or per tracked one where it
 *        lists none
 * @return They fit, or there is no IntegralAction and no option on its integrators (integral_options_apply)
 */
template<size_t NY, typename... Opts>
consteval bool check_integrated() {
    using Action = option_t<kind::IntegralAction, Absent, Opts...>;
    if constexpr (damp::is_same_v<Action, Absent>) {
        static_assert(
            integral_options_apply<Opts...>,
            "IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators, and an LQ law has none without an IntegralAction: "
            "give IntegralAction{.Q = ...} beside them. An ActuatorLimits bounds the whole command."
        );
        return integral_options_apply<Opts...>;
    } else {
        constexpr size_t NI = Action::NI;
        constexpr size_t NL = Action::listed;
        constexpr size_t NP = Action::paired;
        constexpr size_t NT = outputs_listed<option_t<kind::TrackedOutputs, Absent, Opts...>>; // the outputs a TrackedOutputs beside it lists
        using Weight = damp::remove_cvref_t<decltype(Action{}.Q)>;
        using Tolerance = damp::remove_cvref_t<decltype(Action{}.integral_max)>;
        constexpr bool one = is_unset<Weight> || is_unset<Tolerance>;
        constexpr bool square = NI == 0 || !one || (is_unset<Weight> ? IntegralTolerance<Tolerance, NI> : SquareWeight<Weight, NI>);
        constexpr bool counted = NI == 0 || !square || NI <= NY;
        constexpr bool sized = NI == 0 || !square || !counted;
        constexpr bool listed = sized || NL == 0 || NL == NI;
        constexpr bool paired = sized || NP == 0 || NP == NI;
        constexpr bool tracked = sized || NL > 0 || NT == 0 || NI == NT;
        constexpr bool every = sized || NL > 0 || NT > 0 || NI == NY;
        static_assert(one, "IntegralAction weighs its integrators by .Q or by .integral_max, Bryson's rule: give one, not both.");
        static_assert(
            NI > 0 || !one,
            "IntegralAction::Q is the cost on the integrators: IntegralAction{.Q = ...}, a scalar for one, an NI x NI Matrix for more, "
            "or IntegralAction{.integral_max = ...}, the largest acceptable integral of each error, a scalar for one, a ColVec for more. "
            "Given one inside a template? There clang deduces nothing from a .Q set to a literal or a constant (llvm/llvm-project#114870): "
            "declare the option outside the template and pass it in, or name the type, IntegralAction<double>{.Q = ...} or IntegralAction<design::Unset, 0, double>{.integral_max = ...}."
        );
        static_assert(
            square,
            "IntegralAction::Q is NI x NI, one integrator per integrated output: a Matrix, or a scalar for one. "
            "IntegralAction::integral_max has one floating-point entry per integrator: a ColVec, or a scalar for one."
        );
        static_assert(counted, "IntegralAction::Q has one integrator per integrated output: at most one per measured output.");
        static_assert(listed, "IntegralAction::outputs lists one output per integrator: as many as Q's NI.");
        static_assert(paired, "IntegralAction::paired_inputs lists one input per integrator: as many as Q's NI.");
        static_assert(
            tracked,
            "An IntegralAction that lists no outputs integrates every output of the TrackedOutputs beside it, an integrator each, so its Q is NZ x NZ for the NZ listed there. "
            "To integrate fewer, list them, one per integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}."
        );
        static_assert(
            every,
            "An IntegralAction that lists no outputs integrates every one, an integrator each, so its Q is NY x NY. "
            "To integrate fewer, list them, one per integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}."
        );
        return one && NI > 0 && square && counted && listed && paired && tracked && every;
    }
}

/**
 * @brief The integrators of an IntegralAction as the design reads them, on a plant of NY outputs in
 *        its scalar `T`: Ci of the outputs it lists (every one, in order, when it lists none), its
 *        cost, tracking time, and the inputs it pairs them with; nullopt for an output out of range
 *        or listed twice. Its counts are check_integrated's.
 */
template<size_t NY, typename T, typename TQ, size_t NL, typename TE, size_t NP>
[[nodiscard]] constexpr auto integrators_of(const ::damp::design::IntegralAction<TQ, NL, TE, NP>& action) {
    constexpr size_t        NI = ::damp::design::IntegralAction<TQ, NL, TE, NP>::NI;
    damp::array<size_t, NI> outputs{};
    for (size_t i = 0; i < NI; ++i) {
        if constexpr (NL == 0) {
            outputs[i] = i; // left out: every output, in order
        } else {
            outputs[i] = action.outputs[i];
        }
    }
    const auto Ci = output_selector<NI, NY, T>(outputs);
    if (!Ci) {
        return damp::optional<Integrators<NI, NY, T>>{};
    }
    Integrators<NI, NY, T> integ{
        .Ci = *Ci,
        .Q = integral_weight<NI, T>(action.Q, action.integral_max),
    };
    if constexpr (NP > 0) {
        for (size_t i = 0; i < NI; ++i) {
            integ.paired_inputs[i] = action.paired_inputs[i];
        }
        integ.paired = true;
    }
    return damp::optional<Integrators<NI, NY, T>>{integ};
}

/**
 * @brief The options of a state-feedback design: a filter spec (a KalmanNoise, ObserverPoles, or an
 *        ObserverGain, one at most) makes it estimate the state, and y_ref, the tracked outputs' (TrackedOutputs), held in
 *        feedforward, with what it leaves taken out by integrators (IntegralAction), by an
 *        estimated d (a disturbance model), or by each on its own share of the tracked outputs. A spec among them is the spec given twice, refused with their own message.
 */
using state_feedback_options = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    kind::IntegralAction,
    kind::IntegralLimits,
    kind::AntiWindup,
    kind::SetpointWeights,
    kind::Disturbance,
    kind::TrackedOutputs,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::ActuatorLimits,
    kind::ActuatorRateLimits,
    kind::DisturbanceLimits,
    kind::DemandLimit,
    kind::Handover,
    kind::OperatingPoint,
    kind::InitialEstimate,
    kind::Require>;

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

/** @brief The gain a design's spec asks for, @p kPoles the poles a placed one lists: the LQ gain of LQRCost. */
template<typename T, size_t kPoles>
[[nodiscard]] constexpr LQGain gain_spec_of(const LQGain& lq) {
    return lq;
}

/** @brief Poles: the gain placed there, in the plant's scalar. */
template<typename T, size_t kPoles, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> gain_spec_of(const Poles<kPoles, U>& poles) {
    return {pole_list<T>(poles.poles)};
}

/** @brief JordanPoles: the gain placed there in that structure. */
template<typename T, size_t kPoles, size_t NB, typename U>
[[nodiscard]] constexpr PlacedPoles<kPoles, T> gain_spec_of(const JordanPoles<NB, U>& spec) {
    return placed_blocks<kPoles, T>(spec);
}

/** @brief Gain: the law's gain given, in the plant's scalar. */
template<typename T, size_t kPoles, size_t NU, size_t NK, typename U>
[[nodiscard]] constexpr Gain<NU, NK, T> gain_spec_of(const Gain<NU, NK, U>& given) {
    return {damp::as<T>(given.K)};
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
    constexpr size_t NC = demand_cap_count<Opts...>();
    const auto       filter = [&] {
        if constexpr (kFilter) {
            return filter_spec_of<NX, NU, NY, T, NW, NV>(opts...);
        } else {
            return Unset{};
        }
    }();
    const auto offset_free = option<kind::Disturbance>(detail::Absent{}, opts...);
    const auto track = option<kind::TrackedOutputs>(detail::Absent{}, opts...);
    const auto measured = measured_of<NX, T>(opts...);
    const auto delay = delays_of(opts...);
    const auto handover = option<kind::Handover>(Unset{}, opts...);
    const auto disturbance_limits = option<kind::DisturbanceLimits>(Unset{}, opts...); // the filter's d̂, sized by its disturbance model
    const auto start = option<kind::InitialEstimate>(Unset{}, opts...);                // the filter's x̂₀
    static_assert(
        kFilter || option_count<kind::InitialEstimate, Opts...> == 0,
        "InitialEstimate starts the law's filter, which a filter spec (KalmanNoise, ObserverPoles or ObserverGain) gives: a law on the measured state estimates nothing."
    );
    detail::StateFeedbackLimits<LqShape{.nx = NX, .nu = NU, .ni = NI, .ndu = NDU, .nc = NC}, T> limits{
        .actuator = actuator_limits_of<NU, T>(opts...),
        .demand = demand_terms_of<DemandTerms<NX + NI, T, NC>>(opts...), // its outer terms may be the integrators
    };
    if constexpr (NDU > 0) {
        limits.actuator_rate = actuator_rate_limits_of<NU, T>(opts...);
    }
    const auto design = [&](const Integrators<NI, NY, T>& integ, const auto& tracked) {
        const auto share = offset_free_share<NY, T>(target_spec_of(offset_free, tracked), option<kind::IntegralAction>(detail::Absent{}, opts...), offset_free);
        if constexpr (kFilter) {
            return designed<D>(noise_model(sys), Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share, start);
        } else {
            return designed<D>(sys, Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share, start);
        }
    };
    if constexpr (option_count<kind::IntegralAction, Opts...> > 0) {
        const auto action = integrating(the<kind::IntegralAction>(opts...), track);
        limits.integral = integral_limits_of<NU, T>(opts...);
        auto integ = integrators_of<NY, T>(action);
        bool weighted = true; // a derivative's weight is a PID's: an LQ law has no derivative of y_ref to weight
        if (integ) {
            integ->tracking_time = tracking_time_of<T>(opts...);
            if constexpr (option_count<kind::SetpointWeights, Opts...> > 0) {
                const auto w = the<kind::SetpointWeights>(opts...);
                integ->reference_weight = static_cast<T>(w.b);
                weighted = damp::isfinite(w.c) && w.c == decltype(w.c){1};
            }
        }
        auto out = design(integ ? *integ : Integrators<NI, NY, T>{}, tracked_of(opts...));
        if (!integ) {
            out = refused<decltype(out)>(DesignStatus::bad_index_lists); // an integrated output out of range or listed twice
        } else if (!weighted) {
            out = refused<decltype(out)>(DesignStatus::invalid_parameter);
        }
        return out;
    } else {
        return design(Integrators<0, NY, T>{}, track);
    }
}

/**
 * @brief design::state_feedback in the plant's own domain (@p D plant) or at `Ts`: the LQ
 *        gain of @p lq (@p spec LQGain), placed at Poles or given as a Gain, on the
 *        measured state, or on a filter's estimate with a KalmanNoise, ObserverPoles, or an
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
        "The spec given twice: LQRCost{...}, BrysonWeights{...}, Poles{...} or Gain{.K = ...} is the one argument after the plant (and Ts), "
        "state_feedback(plant, [Ts,] spec, opts...), never an option."
    );
    if constexpr (!kSpecTwice) {
        state_feedback_options::check<Opts...>(); // the rest, once the spec is refused with its own message: one filter
    }
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr bool   kApart = state_feedback_options::apart<Opts...>;        // one filter: the option set's check says which two
    constexpr bool   kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_filtered<kFilter ? LawFilter::held : LawFilter::none, Opts...>()
                               && check_disturbance<NX, NU, NY, T, NW, NV, kKalman ? Walk::read : Walk::unread, Opts...>() && check_point<P, Opts...>()
                               && check_integrated<NY, Opts...>();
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
        return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says which: nothing further
    } else {
        auto out = state_feedback_counted<D>(sys, Ts, lq, gain_spec_of<T, NX + NI>(spec), point_of(plant, opts...), opts...);
        if (const DesignStatus model = model_status(plant); model != DesignStatus::ok) {
            out = refused<decltype(out)>(model); // a linearization that failed: refused as any failed design
        }
        return out;
    }
}

/** @brief The kinds design::state_feedback's spec takes: LQRCost, BrysonWeights, Poles, or Gain, by its type. */
using state_feedback_spec = spec_set<kind::GainSpec, kind::BrysonWeights>;

/**
 * @brief BrysonWeights @p Weights sized to the plant: a tolerance per state (or per output) and per input,
 *        and none on the moves, which an LQ gain's cost does not weigh. A compile error otherwise, the
 *        sizes its template arguments.
 */
template<typename Weights, size_t kStates, size_t kInputs, size_t kOutputs, size_t kStatesGiven, size_t kInputsGiven, size_t kOutputsGiven>
consteval bool bryson_size() {
    if constexpr (!bryson_spelled<Weights>()) {
        return false; // the message says why
    } else {
        constexpr bool moves = bryson_weighs_moves<Weights>;
        constexpr bool states = kOutputsGiven > 0 || kStatesGiven == kStates;
        constexpr bool outputs = kOutputsGiven == 0 || kOutputsGiven == kOutputs;
        constexpr bool inputs = kInputsGiven == 0 || kInputsGiven == kInputs;
        static_assert(
            !moves,
            "BrysonWeights::du_max weighs the moves of the command, which design::mpc's cost does and an LQ gain's does not: "
            "leave it out here. An ActuatorRateLimits bounds how fast the command moves."
        );
        static_assert(states, "BrysonWeights::x_max lists one tolerance per state of the plant (the comparison: the plant's states == the entries given).");
        static_assert(outputs, "BrysonWeights::y_max lists one tolerance per output of the plant (the comparison: the plant's outputs == the entries given).");
        static_assert(inputs, "BrysonWeights::u_max lists one tolerance per input of the plant (the comparison: the plant's inputs == the entries given).");
        return !moves && states && outputs && inputs;
    }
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
        return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
    } else if constexpr (is_lq_cost<Spec>) {
        if constexpr (!lq_cost_size<NX, NU, Spec::states, Spec::inputs>()) {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
        } else {
            return state_feedback_design_of<D>(sys, Ts, damp::as<T>(spec), LQGain{}, opts...);
        }
    } else if constexpr (is_bryson<Spec>) {
        if constexpr (!bryson_size<Spec, NX, NU, plant_outputs<P>, Spec::states, Spec::inputs, Spec::outputs>()) {
            static_cast<void>(sys);
            static_cast<void>(Ts);
            (static_cast<void>(opts), ...);
            return StateFeedbackResult<LqShape{.nx = NX, .nu = NU}, T>{}; // the message says why: nothing further
        } else {
            const auto& plant = plant_of(sys);
            const auto  lq = bryson_cost<NX, NU>(spec, plant.C, plant.D);
            auto        out = state_feedback_design_of<D>(sys, Ts, lq.cost, LQGain{}, opts...);
            if (!lq.valid) {
                out = refused<decltype(out)>(DesignStatus::bad_weights); // a tolerance NaN, −∞, or not positive
            }
            return out;
        }
    } else {
        return state_feedback_design_of<D>(sys, Ts, LQRCost<NX, NU, T>{}, spec, opts...);
    }
}

} // namespace detail

/**
 * @brief Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost,
 *        placed at poles, or given.
 *
 * Designs an LQR, LQI, LQG, or LQGI, or a state-feedback law whose gain is placed or given, that
 * regulates the plant to zero or holds its outputs at `y_ref`. The law is `u = u* − K·(x − x*)`,
 * where `(x*, u*)` is zero for a regulator, and the steady state that holds `y_ref` otherwise. The
 * options pick its kind:
 * an LQR on the measured state, an LQI with an `IntegralAction`, an LQG or LQGI with a filter
 * (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), and an LQG with a filter and a disturbance
 * model, which holds `y_ref` without offset. Every kind deploys as `StateFeedback`:
 * `Law<kRes, T>` or `StateFeedback law{res}`. The aliases `LQR`, `LQI`, `LQG`, and `LQGI` each take
 * only their own kind's design, as in `LQI law{res}`. The guide compares the ways to hold `y_ref`
 * (docs/guide.md, "LQR with TrackedOutputs, or LQI").
 *
 * @code
 * // A DC motor: x = [angle, speed], u = voltage, y = angle
 * constexpr double kTs = 0.001; // [s]
 * constexpr StateSpace motor{
 *     .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
 *     .B = Matrix{{0.0}, {200.0}},
 *     .C = Matrix{{1.0, 0.0}},
 * };
 * constexpr auto cost = design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1};
 *
 * // One call per kind of law, from the continuous plant at kTs: the options pick the kind
 * constexpr auto kLqr = design::state_feedback(motor, kTs, cost, design::TrackedOutputs{{0}});
 * constexpr auto kLqi = design::state_feedback(
 *     motor, kTs, cost, design::IntegralAction{.Q = 1000.0},
 *     design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
 *
 * constexpr auto kLqg = design::state_feedback(
 *     motor, kTs, cost, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
 *     design::InputDisturbance{.walk = 1.0});
 *
 * constexpr auto kPlaced = design::state_feedback(motor, kTs, design::Poles{-30.0, -40.0}, design::TrackedOutputs{{0}});
 *
 * // The LQI in float: each tick, the angle held at angle_ref, the voltage inside ±12 V
 * static constinit Law<kLqi, float> law;
 * float motor_tick(float angle_ref, const ColVec<2, float>& x) {
 *     return law.step(angle_ref, x);
 * }
 * // The LQG reads the angle alone: law.step(angle_ref, angle)
 * @endcode
 *
 * This form takes the plant as it is. On a discrete plant an `LQRCost` is a cost per sample,
 * @f$ \sum_k x_k^\top Q x_k + u_k^\top R u_k + 2 x_k^\top N u_k @f$, and the gain solves the DARE
 * at the plant's sample period. On a continuous plant this form gives the continuous gain alone,
 * for analysis (the CARE gain, for a cost). `StateFeedback` refuses a continuous design, and an
 * option that needs a sampled model is refused with `DesignStatus::invalid_sample_time`. To design
 * a law for a continuous plant, call `state_feedback(plant, Ts, spec, opts…)`.
 *
 * The spec is the argument after the plant, recognized by its type:
 * - `LQRCost`: the LQ gain of that cost. The cost is the same with or without integral action,
 *   which brings its own.
 * - `BrysonWeights`: the LQ gain of the cost its tolerances stand for, the same design as that
 *   `LQRCost`'s.
 * - `Poles`: the gain that places `eig(A − B·K)` at the listed poles. List one per plant state,
 *   then one per integrator of an `IntegralAction`. A wrong count does not compile. A disturbance
 *   model's states take none, since the target cancels them.
 * - `JordanPoles`: the same poles as Jordan blocks, with the structure given and the freedom of
 *   several inputs spent on a chosen objective.
 * - `Gain`: the gain you give, from MATLAB®, a tuning tool, or another design. An `IntegralAction`'s
 *   anti-windup map is formed from it.
 *
 * Bare braces do not compile in the spec's place, and neither does any other type. A placed or
 * given gain takes the same options as an LQ gain, with the same meaning. The result has the same
 * type, with `S` zero, and runs on the same runtime.
 *
 * The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating point. About
 * a point, from the linearization or from an `OperatingPoint` option, the gain, the filter, and the
 * target are designed on the deviation model, and the law runs in absolute units. `update()` takes
 * the absolute state or reading, and `y_ref` is in the units of `y`. The command, its limits, the
 * estimate, and the target are absolute too, and so is a planned trajectory given without `y_ref`.
 * Beside `y_ref`, `x_ref` and `u_ref` are a difference from the target. A linearization that failed
 * is refused with its own status.
 *
 * @code
 * // The motor of the first example, sampled at kTs: this form takes it as it is, its poles in the z-plane
 * constexpr auto sampled = discretize(motor, kTs).value();
 * constexpr auto kPlacedZ = design::state_feedback(sampled, design::Poles{0.97, 0.96});
 * constexpr auto kGiven = design::state_feedback(
 *     sampled, design::Gain{.K = Matrix{{12.5, 0.4}}}, design::TrackedOutputs{{0}});
 *
 * // On the continuous plant: the CARE gain alone, for analysis
 * constexpr auto kAnalysis = design::state_feedback(motor, cost);
 * @endcode
 *
 * @param sys Discrete plant, or a continuous one for the gain alone: a `StateSpace`, or a linearization, which carries its operating point.
 * @param spec Gain spec, in the plant's time domain: an `LQRCost` or `BrysonWeights` (per sample on a discrete plant), `Poles` or `JordanPoles` (in the z-plane on a discrete plant), or a `Gain`.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return A @ref StateFeedbackResult with the gain, the closed-loop poles, the status, and the filter, integrators, and target its options add.
 *
 * @par Options
 * - `ActuatorLimits`: clamps the command `control()` returns, per input. The integrators hold
 *   against that clamp, and the filter and the delay states run on the clamped command. The gain is
 *   the same without it (docs/guide.md, "Limits and anti-windup").
 * - `ActuatorRateLimits`: clamps the command's move from `u_prev`, the law's share of the input
 *   applied last tick. That is `u_sat − u_ff` from `back_calculate()`, else the last command.
 * - `DemandLimit`: limits what the outer terms ask of one state. `.outer` lists those terms by
 *   index, the plant states and then the integrators. The ends are values of that state, absolute
 *   about an operating point as the `ActuatorLimits` are. The gain is the same without it.
 *   `DemandLimits` in its place nests several caps on one state, the smallest clamped first.
 * - `IntegralAction`: adds an integrator on each output it lists, `ξ += Ts·(y_ref − Ci·y)` with
 *   `y = C·x + D·u`. The law is then an LQI, or an LQGI with a filter. Its list is some of the
 *   tracked outputs, or every one when left out. Without a `TrackedOutputs` or a disturbance model,
 *   its list is itself the tracked outputs, with `y_ref` in that order (every output when left
 *   out). A tracked output that it leaves out gets no integrator, and settles at `y_ref` at any
 *   weight of `SetpointWeights` when there is no load. It carries the integrators' cost `.Q` (a matrix with a
 *   row and a column per integrator, or a scalar for one), so the `LQRCost` is the same with or
 *   without it. With `Poles` or a `Gain`, `.Q` is not read: it only sizes the integrators. The
 *   guide says when to use it in place of a `TrackedOutputs` alone (docs/guide.md, "LQR with
 *   TrackedOutputs, or LQI").
 * - `IntegralLimits`: limits the integrators' share of the command, `−K_ξ·ξ`, one range per input, beside
 *   an `IntegralAction`. The gain is the same without it. With fewer integrators than inputs a share can
 *   stay past its range.
 * - `AntiWindup`: sets the tracking time the integrators unwind over after a clamp, beside an
 *   `IntegralAction`. Without it they hold against the clamp by conditional integration.
 * - `SetpointWeights`: `.b` is the share of `y_ref`'s steady-state feedforward in the command, beside an
 *   `IntegralAction`. The integrators supply the rest. A `.c` other than 1 is refused, since the law has no
 *   derivative of `y_ref`.
 * - `TrackedOutputs`: holds the listed outputs at `y_ref` through the model's steady-state target
 *   (`x* = Nₓ·y_ref`, `u* = Nᵤ·y_ref`), ticked as `step(y_ref, x)`. More tracked outputs than
 *   inputs do not compile, since no steady state holds them all. An `IntegralAction` or a
 *   disturbance model beside it acts on every tracked output, or on the ones in its own `.outputs`.
 *   An output that neither acts on is tracked in feedforward alone, so a load leaves an offset on
 *   it.
 * - `KalmanNoise`: runs the law on a steady-state Kalman filter's estimate of the state, as
 *   `design::kalman` designs it. The law is an LQG, or an LQGI with an `IntegralAction`. The noise
 *   is sized to the plant: `Q` has a row and a column per state, or per column of `G` when the
 *   plant names one, and `R` per reading, or per column of `H`. Another size does not compile.
 * - `ObserverPoles`, `ObserverJordanPoles`: in place of a `KalmanNoise`, the same filter on the
 *   same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the
 *   same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state.
 *   The delay states take theirs at 0. It goes with any spec of the law's gain.
 * - `ObserverGain`: in place of a `KalmanNoise`, the same filter on the same model with its
 *   innovation gain `M` given. `M` has one row per state of the filter's model (the plant's, the
 *   delay states, the disturbance's) and one column per reading.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: with a
 *   filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at
 *   the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). More
 *   disturbance states than readings do not compile, and neither do more held outputs than inputs (a model that lists none, on a
 *   plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the
 *   outputs the model lists, or off every tracked one when it lists none. Beside an
 *   `IntegralAction`, each lists its own outputs, with none in both: the integrators take the
 *   offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated
 *   outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two,
 *   every output is tracked, with `y_ref` in the order of `y`.
 * - `MeasuredDisturbance`: moves the steady-state target with the `d` read each tick, and leaves
 *   the gain as it is. For a constant `d`, this is the LQ-optimal law in the deviation from the
 *   steady state under `d`. An LQI or LQGI takes the steady state under `d` that holds its
 *   integrated outputs, so `d` is fed forward and the integrators take up what the model leaves.
 * - `InputDelay`: the cost is discretized exactly on the delayed model. A law on the measured state
 *   holds the commands still on their way. A filter carries them in its model (docs/guide.md,
 *   "Delays").
 * - `OutputDelay`: the filter is that of
 *   `design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})`. The gain is the plant's (the
 *   input-delayed plant's with an `InputDelay` too) and reads none of the late readings' delay
 *   states. The target holds those states at the steady output. The integrators of an LQGI
 *   integrate the late reading, so they agree with the gain's model at a steady state and not in a
 *   transient.
 * - `OperatingPoint`: the law runs about the point in absolute units, as about a linearization's,
 *   and the result carries it (`StateFeedbackResult::operating_point`).
 * - `InitialEstimate`: x̂₀ of the law's filter, which the law's `reset()` returns to, as
 *   `estimator.reset(x0)` takes it. Only a law with a filter spec takes it.
 * - `Handover`: fades the difference between the input given to `track()` and the law's own
 *   command, after the integrators of an LQI or LQGI have taken what they can. An LQR, or an LQG
 *   without a disturbance model, has nothing to preload, and starts from the input applied this way
 *   alone (docs/guide.md, "Bumpless transfer").
 *
 * @par Errors
 * - `bad_weights`: `R` has an entry that is not finite or is not positive semidefinite, `Q` or the
 *   joint cost `[Q, N; Nᵀ, R]` is not positive semidefinite, or the cost does not see a mode on the
 *   stability boundary. A singular `R`, `R = 0` for cheap control included, is taken on a discrete
 *   plant where `R + BᵀSB` is positive definite; the gain alone of a continuous plant divides by `R`
 *   and needs it positive definite. Also an input with no weight in `R` that moves no state, and a
 *   cross term `N` on a delayed input (it pairs `x(t)` with a delay state that carries no input cost).
 *   `N` on an input with no delay is exact.
 * - `non_finite_model`: an entry of `A`, `B`, `C`, `D`, `G`, or `H` is not finite on a discrete plant,
 *   or of a disturbance model's or a `MeasuredDisturbance`'s `B_d` or `C_d`.
 * - `bad_index_lists`: an option lists an output out of range or twice, an `IntegralAction` or a
 *   disturbance model lists one that the `TrackedOutputs` does not, both list the same one, or an
 *   `IntegralAction` lists every tracked output in another order than that of `y_ref`, or pairs an
 *   integrator with an input out of range, listed twice, or that it does not move.
 * - `not_stabilizable`: `(A, B)` is not stabilizable, the loop `A − B·K` of a `Gain`, integrators
 *   included, is not Schur stable (Hurwitz for the continuous gain), or the error dynamics
 *   `(I − M·C)·A` of an `ObserverGain` are not Schur stable.
 * - `not_converged`: the Riccati solve or a target's least-squares solve does not converge.
 * - `singular`: `R + BᵀSB` is not positive definite (the discrete LQ gain), the target's steady
 *   state is not unique (as many tracked outputs as inputs), or none holds every `y_ref` (fewer
 *   tracked outputs than inputs). Also a rank-deficient
 *   `B` under `Poles`, and a rank-deficient `C` under `ObserverPoles`.
 * - `not_detectable`: the readings do not detect the disturbance model's augmented states, with a
 *   `KalmanNoise`.
 * - `not_placeable`: `Poles` on a mode the input does not reach, or a complex pole without its
 *   conjugate. `JordanPoles` that ask for more blocks at a pole than inputs, or a structure the
 *   plant does not admit. `ObserverPoles` whose placement fails, as it does when the readings do
 *   not detect a disturbance model's states. Also `Poles`, `JordanPoles`, or `ObserverPoles` that the
 *   gain misses by more than 5 % for rounding, as it can where the plant's modes are many decades
 *   apart or an input barely reaches one: leave the fast modes out of the model, or design in double.
 * - `invalid_parameter`: an entry of `Poles`, `ObserverPoles`, a `Gain`, or an `ObserverGain` that
 *   is not finite. `JordanPoles` or `ObserverJordanPoles` whose blocks do not add up to the poles
 *   placed, whose `.objective_weight` is outside `[0, 1]`, or whose weight is below 1 with the
 *   objective `Separated`, which has no search to weight. A limit that is not a box. An
 *   `AntiWindup::tracking_time` that is negative or not finite. A `SetpointWeights` with a `.b` that is not
 *   finite or a `.c` other than 1. A `Handover::fade_time` that is not finite and positive. An operating point or an
 *   `InitialEstimate` with an entry that is not finite.
 * - `invalid_sample_time`: an option that needs a sampled model, on a continuous plant without
 *   `Ts`.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium of its model
 *   (`LinearizationResult::drift`). The law would hold `x_op` with `u_op`, where the model moves.
 * - `output_offset`: the plant is a linearization without an `OperatingPoint` whose output at the
 *   origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @par Algorithm
 * The LQ gain solves the algebraic Riccati equation on the law's model: the plant, then the delay
 * states of an `InputDelay`, then the integrators. Poles are placed through their eigenvectors.
 * With several inputs the eigenvectors are turned apart, which lowers the condition number of the
 * eigenvector matrix, and so how far the poles move when the plant differs from the model. A pole
 * repeated more times than there are inputs takes Jordan chains. Clustered poles on one input take
 * Ackermann's formula. A `Gain` is checked as `design::observer` checks an `ObserverGain`: its
 * entries, then the eigenvalues of the loop it closes on the law's model.
 *
 * With a disturbance model, the filter's model is
 * @f[
 *   x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad y_k = C x_k + C_d d_k + D u_k ,
 * @f]
 * and the steady-state target solves
 * @f[
 *   \begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
 *   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
 *   =
 *   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
 * @f]
 * so the law is @f$ u = u_t - K(\hat x - x_t) @f$, with the same gain as without the disturbance
 * model.
 *
 * @note Compare with MATLAB®'s `lqr(sys, Q, R, N)`, `lqi`, `lqg(sys, QXU, QWV)`, and `lqgtrack` (the
 *       `matlab::` aliases), `place(A, B, p)` and `acker`, and `reg(sys, K, L)` or
 *       `lqgreg(kest, K)` for a `K` of any origin. The offset-free LQG has no MATLAB® equivalent.
 * @see "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings,
 *      2003), AIChE Journal 49(2)
 * @see "Offset-free reference tracking with model predictive control" (Maeder, Borrelli &
 *      Morari, 2009), Automatica 45(9)
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
[[nodiscard]] constexpr auto state_feedback(const P& sys, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::required(detail::plant_of(sys), detail::state_feedback_spec_of<detail::Domain::plant>(sys, detail::plant_scalar_t<P>{0}, spec, opts...), opts...);
}

/**
 * @brief Designs a sampled-data state-feedback law at Ts from a continuous plant, a continuous cost,
 *        and noise densities.
 *
 * The plant is discretized with a zero-order hold, and the cost and the process noise with Van
 * Loan's method, so the LQ gain is the exact sampled-data LQ gain at `Ts`. Here an `LQRCost`
 * weights the integral @f$ \int (x^\top Q x + u^\top R u + 2 x^\top N u)\, dt @f$. The same cost on
 * a discrete plant is a cost per sample, about the continuous one times `Ts`. The specs and the
 * options are those of `state_feedback(sys, spec, opts…)` and mean the same.
 *
 * Poles are placed on the law's discrete model, with its integrators and the delay states of an
 * `InputDelay`. The delay states only hold the commands still on their way. They take their poles
 * at 0 (deadbeat), in addition to the ones you list, as Jordan chains where there are more delay
 * states than inputs.
 *
 * @code
 * // motor, cost, and kTs as in the first example
 * // An LQI on the motor whose voltage arrives 2.5 ms late, held as 3 delay states
 * constexpr auto kLate = design::state_feedback(
 *     motor, kTs, cost, design::IntegralAction{.Q = 1000.0}, design::InputDelay<3>{0.0025});
 *
 * // The same law from its gain, as from another tool: K's columns are the states, the delay states, then the integrator
 * constexpr auto kSame = design::state_feedback(
 *     motor, kTs, design::Gain{.K = kLate.K}, design::IntegralAction{.Q = 1000.0}, design::InputDelay<3>{0.0025});
 *
 * // Poles in the s-plane [rad/s]: one per plant state, then one per integrator
 * constexpr auto kPlacedI = design::state_feedback(
 *     motor, kTs, design::Poles{-30.0, -40.0, -20.0}, design::IntegralAction{.Q = 1000.0});
 *
 * // As an ADRC does: a placed filter on the angle alone, which estimates the load and takes it off
 * constexpr auto kAdrcLike = design::state_feedback(
 *     motor, kTs, design::Poles{-30.0, -40.0}, design::ObserverPoles{-200.0, -200.0, -200.0},
 *     design::InputDisturbance{});
 * @endcode
 *
 * @param sys Continuous plant: a `StateSpace`, or a linearization, which carries its operating point.
 * @param Ts Sample period of the law [s], finite and positive.
 * @param spec Gain spec: an `LQRCost` or `BrysonWeights` (the weights of the continuous integral), `Poles` or `JordanPoles` in the s-plane [rad/s], or a `Gain`, the sampled law's gain at Ts.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return A @ref StateFeedbackResult at Ts, with S zero for Poles or a Gain.
 *
 * @par Errors
 * - `invalid_sample_time`: `sys` is already discrete, or `Ts` is not finite and positive.
 * - `non_finite_model`: an entry of `A`, `B`, `C`, `D`, `G`, or `H` is not finite.
 * - `bad_weights`: the weights, sampled with the plant, as on a discrete plant. A singular `R`,
 *   `R = 0` included, is taken: the sampled cost weighs the input through `Q` over the period.
 * - `not_converged`: the model overflows within one sample period.
 * - `margins_not_met`: with a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a
 *   `Require` field out of its domain is `invalid_parameter`.
 *
 * @note Compare with MATLAB®'s `lqrd(sys, Q, R, Ts)` (`matlab::lqrd`), `place(A, B, exp(p·Ts))` on
 *       `c2d(sys, Ts)`, and `lqgreg(kest, K)` on `c2d(sys, Ts)`.
 */
template<PlantModel P, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto state_feedback(const P& sys, damp::type_identity_t<detail::plant_scalar_t<P>> Ts, const Spec& spec = Spec{}, const Opts&... opts) {
    return detail::required(detail::plant_of(sys), detail::state_feedback_spec_of<detail::Domain::sampled>(sys, Ts, spec, opts...), opts...);
}

} // namespace design
} // namespace damp

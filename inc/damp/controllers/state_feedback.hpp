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
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp" // IWYU pragma: export
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp" // IWYU pragma: export

namespace damp {
namespace design {
namespace detail {

/**
 * @brief @p action on the outputs @p track lists (a TrackedOutputs, or Absent): itself where it
 *        lists its own or @p track none
 */
template<typename TQ, typename TI, size_t NL, typename Track>
[[nodiscard]] constexpr auto integrating(const ::damp::design::IntegralAction<TQ, TI, NL>& action, const Track& track) {
    constexpr size_t NZ = outputs_listed<Track>;
    if constexpr (NL == 0 && NZ > 0) {
        ::damp::design::IntegralAction<TQ, TI, NZ> out{};
        out.Q = action.Q;
        out.limits = action.limits;
        out.tracking_time = action.tracking_time;
        out.reference_weight = action.reference_weight;
        for (size_t i = 0; i < NZ; ++i) {
            out.outputs[i] = track.outputs[i];
        }
        return out;
    } else {
        static_cast<void>(track);
        return action;
    }
}

/**
 * @brief The compile-time check of the counts of an IntegralAction among @p Opts on a plant of @p NY
 *        outputs: a .Q, square, one integrator per output it lists, or per tracked one where it
 *        lists none
 * @return They fit, or there is no IntegralAction
 */
template<size_t NY, typename... Opts>
consteval bool check_integrated() {
    using Action = option_t<kind::IntegralAction, Absent, Opts...>;
    if constexpr (damp::is_same_v<Action, Absent>) {
        return true;
    } else {
        constexpr size_t NI = Action::NI;
        constexpr size_t NL = Action::listed;
        constexpr size_t NT = outputs_listed<option_t<kind::TrackedOutputs, Absent, Opts...>>; // the outputs a TrackedOutputs beside it lists
        constexpr bool   square = NI == 0 || SquareWeight<damp::remove_cvref_t<decltype(Action{}.Q)>, NI>;
        constexpr bool   counted = NI == 0 || !square || NI <= NY;
        constexpr bool   sized = NI == 0 || !square || !counted;
        constexpr bool   listed = sized || NL == 0 || NL == NI;
        constexpr bool   tracked = sized || NL > 0 || NT == 0 || NI == NT;
        constexpr bool   every = sized || NL > 0 || NT > 0 || NI == NY;
        static_assert(
            NI > 0,
            "IntegralAction::Q is the cost on the integrators: IntegralAction{.Q = ...}, a scalar for one, an NI x NI Matrix for more. "
            "Given one inside a template? There clang deduces nothing from a .Q set to a literal or a constant (llvm/llvm-project#114870): "
            "name the type, IntegralAction<double>{.Q = ...}."
        );
        static_assert(square, "IntegralAction::Q is NI x NI, one integrator per integrated output: a Matrix, or a scalar for one.");
        static_assert(counted, "IntegralAction::Q has one integrator per integrated output: at most one per measured output.");
        static_assert(listed, "IntegralAction::outputs lists one output per integrator: as many as Q's NI.");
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
        return NI > 0 && square && counted && listed && tracked && every;
    }
}

/**
 * @brief The integrators of an IntegralAction as the design reads them, on a plant of NY outputs in
 *        its scalar `T`: Ci of the outputs it lists (every one, in order, when it lists none), its
 *        cost and tracking time; nullopt for an output out of range or listed twice. Its counts
 *        are check_integrated's.
 */
template<size_t NY, typename T, typename TQ, typename TI, size_t NL>
[[nodiscard]] constexpr auto integrators_of(const ::damp::design::IntegralAction<TQ, TI, NL>& action) {
    constexpr size_t        NI = ::damp::design::IntegralAction<TQ, TI, NL>::NI;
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
    return damp::optional<Integrators<NI, NY, T>>{Integrators<NI, NY, T>{
        .Ci = *Ci,
        .Q = square_matrix<NI, T>(action.Q, Matrix<NI, NI, T>{}),
        .tracking_time = static_cast<T>(action.tracking_time),
        .reference_weight = static_cast<T>(action.reference_weight),
    }};
}

/**
 * @brief The options of a state-feedback design: a filter spec (a KalmanNoise, ObserverPoles or an
 *        ObserverGain, one at most) makes it estimate the state, and y_ref, the tracked outputs' (TrackedOutputs), held in
 *        feedforward, with what it leaves taken out by integrators (IntegralAction), by an
 *        estimated d (a disturbance model), or by each on its own share of the tracked outputs. A spec among them is the spec given twice, refused with their own message.
 */
using state_feedback_options = option_set<
    kind::InputDelay,
    kind::OutputDelay,
    kind::IntegralAction,
    kind::Disturbance,
    kind::TrackedOutputs,
    kind::MeasuredDisturbance,
    one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>,
    kind::ActuatorLimits,
    kind::ActuatorRateLimits,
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
        .actuator = actuator_limits_of<NU, T>(opts...),
        .demand = demand_terms_of<DemandTerms<NX + NI, T>>(opts...), // its outer terms may be the integrators
    };
    if constexpr (NDU > 0) {
        limits.actuator_rate = actuator_rate_limits_of<NU, T>(opts...);
    }
    const auto design = [&](const Integrators<NI, NY, T>& integ, const auto& tracked) {
        const auto share = offset_free_share<NY, T>(target_spec_of(offset_free, tracked), option<kind::IntegralAction>(detail::Absent{}, opts...), offset_free);
        if constexpr (kFilter) {
            return designed<D>(noise_model(sys), Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share);
        } else {
            return designed<D>(sys, Ts, cost, integ, limits, filter, offset_free, tracked, measured, delay, gain, handover, disturbance_limits, point, share);
        }
    };
    if constexpr (option_count<kind::IntegralAction, Opts...> > 0) {
        const auto action = integrating(the<kind::IntegralAction>(opts...), track);
        limits.integral = action.limits.template as<T>();
        const auto integ = integrators_of<NY, T>(action);
        auto       out = design(integ ? *integ : Integrators<NI, NY, T>{}, tracked_of(opts...));
        if (!integ) {
            out = refused<decltype(out)>(DesignStatus::bad_output_lists); // an integrated output out of range or listed twice
        }
        return out;
    } else {
        return design(Integrators<0, NY, T>{}, track);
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
        state_feedback_options::check<Opts...>(); // the rest, once the spec is refused with its own message: one filter
    }
    constexpr bool   kFilter = (FilterSpec<Opts> || ...);
    constexpr bool   kApart = state_feedback_options::apart<Opts...>;        // one filter: the option set's check says which two
    constexpr bool   kKalman = option_count<kind::KalmanNoise, Opts...> > 0; // a Kalman filter reads a disturbance model's walk
    constexpr bool   kModelFits = check_delays<D, Opts...>() && check_filtered<kFilter, Opts...>() && check_disturbance<NX, NU, NY, T, NW, NV, kKalman, Opts...>() && check_point<P, Opts...>() && check_integrated<NY, Opts...>();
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
        auto out = state_feedback_counted<D>(sys, Ts, lq, gain_spec_of<T, NX + NI>(spec), point_of(plant, opts...), opts...);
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
 * @brief Designs the state-feedback law in the plant's own time domain, its gain from a cost (the
 *        DARE gain on a discrete plant, the CARE gain on a continuous one, for analysis), placed at
 *        poles, or given.
 *
 * The linear-quadratic state-feedback law, run as the kind its options pick: an LQR on the
 * measured state, an LQI with an IntegralAction, an LQG or LQGI with a filter (a KalmanNoise,
 * ObserverPoles or an ObserverGain), and an LQG with a filter and a disturbance model, which holds
 * y_ref without offset. It deploys as StateFeedback, as `Law<kRes, T>` or `StateFeedback law{res}`;
 * the aliases LQR, LQI, LQG and LQGI each take only their own kind's design (`LQI law{res}`).
 *
 * This form takes the plant as it is. On a discrete plant an LQRCost is a cost per sample,
 * @f$ \sum_k x_k^T Q x_k + u_k^T R u_k + 2 x_k^T N u_k @f$, and the gain solves the DARE at the
 * plant's period. On a continuous plant it gives the gain alone, the CARE gain of a cost, with no
 * option, for analysis: StateFeedback refuses a continuous design, and an option that needs a
 * sampled model is refused with DesignStatus::invalid_sample_time. A law for a continuous plant is
 * the sampled form, state_feedback(plant, Ts, spec, opts…).
 *
 * The spec is the argument after the plant, recognized by its type:
 * - LQRCost: the LQ gain of that cost, the same with or without integral action, which brings its
 *   own cost.
 * - Poles: the gain placed there, eig(A − B·K) where they say. The poles are the plant's states',
 *   then the integrators' of an IntegralAction, and a wrong count does not compile. A disturbance
 *   model's states take none, since the target cancels them.
 * - JordanPoles: the same poles as Jordan blocks, with the structure and what several inputs'
 *   freedom is spent on given.
 * - Gain: the gain given (from MATLAB®, a tuning tool or another design). An IntegralAction's
 *   anti-windup map is formed from K.
 *
 * Bare braces name no kind and do not compile, nor does anything else in the spec's place. Placed
 * or given, the gain takes every option and means the same by it; the result is the LQ design's
 * type, with S zero, and runs on the same runtime.
 *
 * The plant is a StateSpace or a linearization, which carries its operating point. About a point,
 * the linearization's or an OperatingPoint option's, the gain, the filter and the target are the
 * deviation model's, and the law runs in absolute units: update takes the absolute state or
 * reading, y_ref is in y's units, a planned trajectory without y_ref is absolute, and the command, its
 * limits, the estimate and the target are absolute. x_ref and u_ref beside y_ref are a difference from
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
 * // each tick: law.update(x); u = law.control(y_ref); write(sat(u)); law.back_calculate(sat(u)); law.predict();
 * @endcode
 *
 * @param sys The plant, a StateSpace or a linearization that carries its operating point: discrete, or continuous for the gain alone.
 * @param spec The gain's spec, in the plant's time domain: an LQRCost, a cost per sample on a discrete plant; Poles or JordanPoles, in the z-plane on a discrete plant; or a Gain.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref StateFeedbackResult, with the gain, the closed-loop poles, the status, and the filter, integrators and target its options add.
 *
 * @par Options
 * - `ActuatorLimits`: the command control returns is clamped into them, per input, and the law's
 *   memory holds against that clamp. The gain is the same without them.
 * - `ActuatorRateLimits`: u_prev is the law's share of the input applied last tick, back_calculate's
 *   u_sat − u_ff, else the last command.
 * - `DemandLimit`: a limit on what the outer terms, listed by index (the plant states, then the
 *   integrators), ask of one state, its ends values of that state: absolute about an operating
 *   point, as the ActuatorLimits are. The gain is the same without it.
 * - `IntegralAction`: integrators on the listed outputs y = C·x + D·u: some of the tracked ones,
 *   or every one when it lists none. Without a TrackedOutputs or a disturbance model its own list is
 *   the tracked outputs, y_ref in that order, and every output when it lists none. The tracked outputs it leaves out get
 *   no integrator, and settle at y_ref at any .reference_weight. It has their cost .Q (NI × NI, a scalar for one), their
 *   limits and tracking time. The law runs as LQI, or LQGI with a filter: ξ += Ts·(y_ref − Ci·y). The
 *   LQRCost is the same with or without it: the integrators bring their own cost. With Poles or a
 *   Gain in place of the cost, .Q is not read: it only sizes the integrators.
 * - `TrackedOutputs`: the listed outputs held at y_ref through the model's steady-state target
 *   (x* = Nₓ·y_ref, u* = Nᵤ·y_ref), ticked as step(y_ref, x). More tracked outputs than inputs does not
 *   compile, as no steady state holds them all.
 *   An IntegralAction and a disturbance model beside it act on the tracked outputs, every one, or
 *   the ones each lists in its own .outputs. One neither lists is tracked in feedforward alone, so
 *   a load leaves an offset on it.
 * - `KalmanNoise`: the law runs on a steady-state Kalman filter's estimate of the state
 *   (design::kalman's): LQG, or LQGI with an IntegralAction. The noise is sized to the plant: Q is
 *   NX × NX (the columns of G when the plant names them) and R is NY × NY; a noise of another size
 *   does not compile.
 * - `ObserverPoles`, `ObserverJordanPoles`: in place of the KalmanNoise, the same filter on the same model with its gain
 *   placed. The poles are those of its error dynamics, (I − M·C)·A in the current form it runs
 *   (the same as A − L·C's, L = A·M), one per plant state and disturbance state; the delay states
 *   take theirs at 0. It mixes with any spec: an LQRCost with ObserverPoles, or Poles or a Gain
 *   with a KalmanNoise.
 * - `ObserverGain`: in place of the KalmanNoise, the same filter on the same model with its gain
 *   M given: one row per state of the filter's model (the plant's, the delay states', the
 *   disturbance's) and one column per reading.
 * - `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`: with a
 *   filter, the law is an LQG whose filter estimates [x; d], and the law holds y_ref at the target
 *   under d̂, u = u_t − K·(x̂ − x_t) with the plain gain (see Algorithm). ND > NY does not compile,
 *   and neither do more held outputs than inputs (a disturbance model that lists none, on a plant
 *   with more outputs than inputs). Beside a TrackedOutputs, d̂ corrects the target for the outputs
 *   the model lists, every tracked one when it lists none. Beside an IntegralAction each lists its
 *   own outputs, none in both: the integrators take the offset off theirs, d̂ off its own. The
 *   target under d̂ holds the integrated ones too, so the two do not work against each other. Without
 *   a TrackedOutputs beside the two, every output is tracked, y_ref in y's order.
 * - `MeasuredDisturbance`: the gain is the same. For a d held constant, as the MPC holds it over
 *   its horizon, the law is the LQ-optimal law in the deviation from the steady state under d. An
 *   LQI or LQGI takes the steady state under d that holds its integrated outputs: d is fed
 *   forward, and the integrators take up what the model leaves.
 * - `InputDelay`: the cost is discretized exactly on the delayed model. A law on the measured state
 *   holds the inputs still on their way; a filter carries them.
 * - `OutputDelay`: the filter is design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})'s.
 *   The gain is the plant's (the input-delayed plant's with an InputDelay too) and reads none of the
 *   readings' delay states, and the target holds each at the steady output. An LQGI's integrators
 *   integrate the late reading, so they agree with the gain's model at a steady state, not in a
 *   transient.
 * - `OperatingPoint`: the law runs about it in absolute units, as about a linearization's point,
 *   and the result carries it (StateFeedbackResult::operating_point).
 *
 * @par Errors
 * - `bad_weights`: R is not positive definite, Q, or the joint cost [Q, N; Nᵀ, R], is not positive
 *   semidefinite, or a mode on the stability boundary is one the cost does not see. Also an entry
 *   of A, B, C, D, G or H that is not finite on a discrete plant, and a cross term N on a delayed
 *   input (it pairs x(t) with a delay state that carries no input cost; N on an input with no delay
 *   is exact).
 * - `bad_output_lists`: a TrackedOutputs, an IntegralAction or a disturbance model lists an output
 *   past the plant's or one twice, an IntegralAction or a disturbance model lists one the TrackedOutputs
 *   does not, both list the same one, or an IntegralAction lists every tracked output in another
 *   order than y_ref's.
 * - `not_stabilizable`: (A, B) is not stabilizable, a Gain's loop A − B·K with the integrators is
 *   not Schur stable (Hurwitz for the continuous gain), or an ObserverGain's error dynamics
 *   (I − M·C)·A are not Schur stable.
 * - `not_converged`: the Riccati solve does not converge, or a target's least-squares solve does
 *   not.
 * - `singular`: R + BᵀSB is not positive definite (the discrete gain), or a target's steady state
 *   is not unique (NZ = NU) or none holds every y_ref (NZ < NU). Also a rank-deficient B under Poles,
 *   and a placement that fails through ObserverPoles.
 * - `not_detectable`: a disturbance model whose augment the readings do not detect, through a
 *   KalmanNoise.
 * - `not_placeable`: Poles on a mode the input does not reach, or a complex pole without its
 *   conjugate; JordanPoles that ask for more blocks at a pole than inputs, or a structure the plant
 *   does not admit; ObserverPoles whose placement fails, including a disturbance augment the
 *   readings do not detect.
 * - `invalid_parameter`: a pole of Poles or ObserverPoles, or an entry of a Gain or an
 *   ObserverGain, that is not finite; JordanPoles or ObserverJordanPoles whose blocks do not add up
 *   to the poles placed, or whose objective_weight is outside [0, 1], or below 1 with no objective to
 *   weigh (Separated); a Handover fade_time that is not finite and positive; an
 *   operating point with an entry that is not finite.
 * - `invalid_sample_time`: an option that needs a sampled model, on a continuous plant without Ts.
 * - `not_at_rest`: a linearization as the plant whose point is not an equilibrium of its model
 *   (LinearizationResult::drift): the law would hold x_op with u_op, where the model moves.
 * - `output_offset`: a linearization without an OperatingPoint whose output at the origin,
 *   h(0, 0), is not 0: the law, about no point, would take it for a deviation.
 *
 * @par Algorithm
 * The LQ gain solves the algebraic Riccati equation on the law's model: the plant, then an
 * InputDelay's delay states, then the integrators. Poles are placed through their eigenvectors:
 * with several inputs they are turned apart, which lowers the condition
 * number of the eigenvector matrix and so how far the poles move with the plant, and a pole
 * repeated more times than there are inputs takes Jordan chains. Clustered poles on one input
 * take Ackermann's formula. A Gain is checked as design::observer checks an ObserverGain: its entries, then the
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
 *   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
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
 * @brief Designs the sampled-data state-feedback law at Ts from a continuous plant, cost and noise
 *        densities (ZOH, Van Loan).
 *
 * The plant is discretized with a zero-order hold, and the cost and the noise densities with Van
 * Loan's method, so the LQ gain is the exact sampled-data LQ gain at Ts. An LQRCost is continuous:
 * Q and R weigh @f$ \int x^T Q x + u^T R u + 2 x^T N u \, dt @f$. The same cost on a discrete plant
 * is a cost per sample, about the continuous cost times Ts. The specs and the options are those of
 * state_feedback(sys, spec, opts…) and mean the same.
 *
 * Poles are placed on the law's model with its integrators and an InputDelay's delay states. The
 * delay states, which only hold the commands still on their way, take their poles at 0 (deadbeat),
 * on top of the list, as chains where there are more of them than inputs.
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
 * @param sys The continuous plant, a StateSpace or a linearization that carries its operating point.
 * @param Ts The law's sample period [s], finite and positive.
 * @param spec The gain's spec: a continuous LQRCost, the cost's integrands; Poles or JordanPoles in the s-plane [rad/s]; or a Gain, the sampled law's gain at Ts.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref StateFeedbackResult at Ts, with S zero for Poles or a Gain.
 *
 * @par Errors
 * - `invalid_sample_time`: sys is already discrete, or Ts is not finite and positive.
 * - `bad_weights`: an entry of A, B, C, D, G or H is not finite.
 * - `not_converged`: the model overflows within one period.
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

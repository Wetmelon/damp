// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/pid_design.hpp"

/**
 * @file pid_tuning.hpp
 * @brief The design behind design::pid: the options it takes and the checks of a call, what each rule
 *        tunes on (tune), and the gains deployed at Ts, about a point where one is given. The math of
 *        the rules is pid_rules.hpp's
 */

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/detail/pid_rules.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/fopdt.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/poles.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/parts.hpp"
#include "damp/identification/frequency_response_types.hpp" // FRFPoint
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

// Arduino.h defines PI as a macro, which would rewrite PIDMode::PI: set aside for this header.
#pragma push_macro("PI")
#undef PI

namespace damp {
namespace design {

// the models, the rules, and the derivative's filter, which pid_design.hpp defines
template<typename T>
struct Ultimate;
template<typename T>
struct Parallel;
template<typename T>
struct Standard;
template<typename T>
struct SIMC;
struct AMIGO;
template<typename T>
struct LoopShape;
template<typename T>
struct PolePlacement;
template<typename T>
struct DerivativeFilter;

namespace detail {

/**
 * @brief The options design::pid takes. A rule or Poles among them is the rule given twice, and an
 *        IntegralAction is an LQ design's: check_pid_options and check_siso_options refuse each with
 *        its own message.
 */
using pid_options = option_set<
    kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup, kind::InputDelay, kind::MeasurementFilter,
    kind::OperatingPoint, kind::Handover, kind::Require>;

/** @brief Whether design::pid's options @p Opts take a Handover: its result and its law hold the fade. */
template<typename... Opts>
inline constexpr bool pid_handover = option_count<kind::Handover, Opts...> > 0;

/** @brief The result of design::pid with the options @p Opts, in the scalar @p T, about the point @p Point (NoPoint: none). */
template<typename T, typename Point, typename... Opts>
using pid_result_t = PIDResult<T, part_if(has_point<Point>, Holds::point) | part_if(pid_handover<Opts...>, Holds::handover)>;

/**
 * @brief The point design::pid runs about on a step test's model (an FOPDT, an Ultimate, or a
 *        TransferFunction), in its scalar @p T: the loop's input and output, where @p Opts take an
 *        OperatingPoint; NoPoint where they do not
 */
template<typename T, typename... Opts>
using pid_model_point_t = loop_point_t<T, Opts...>;

/** @brief The model design::pid tunes on: a step or relay test's (an FOPDT, an Ultimate, or a TransferFunction), or a plant. */
enum class PidModel : uint8_t {
    step_test, ///< An FOPDT, an Ultimate, or a TransferFunction: its point is the loop's input and output
    plant,     ///< A StateSpace, or a model that samples one: check_point checks its point
};

/** @brief Whether design::pid takes the gains as given (Parallel or Standard) or tunes them with a rule on a model. */
enum class PidGains : uint8_t {
    tuned, ///< A rule on a model: pid(model, Ts, rule, opts...)
    given, ///< The gains themselves, with no plant: pid(gains, Ts, opts...)
};

/**
 * @brief The compile-time check of the point a step test's model takes: the loop's `.u` and `.y`,
 *        `.y` given, and no `.x`, as the model has no states
 * @tparam M The model: a plant's point is check_point's, nothing here
 * @return It passes, or no point is given
 */
template<PidModel M, typename... Opts>
consteval bool check_model_point() {
    if constexpr (M == PidModel::plant || option_count<kind::OperatingPoint, Opts...> == 0) { // a plant's point: check_point's
        return true;
    } else {
        return check_loop_point<Opts...>();
    }
}

/** @brief The point a step test's model runs about, among @p opts (check_model_point's), in @p T: `.u` left out is 0; NoPoint where none is given. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr pid_model_point_t<T, Opts...> pid_model_point(const Opts&... opts) {
    return loop_point<T>(opts...);
}

/**
 * @brief The design @p result about @p point, the loop's u_op and y_op where it is one, refused with
 *        invalid_parameter for an entry that is not finite; @p result as it is about NoPoint
 */
template<typename T, Holds Parts, typename Point>
    requires(!has(Parts, Holds::point))
constexpr PIDResult<T, Parts | part_if(has_point<Point>, Holds::point)> pid_about(const PIDResult<T, Parts>& result, const Point& point) {
    if constexpr (!has_point<Point>) {
        static_cast<void>(point);
        return result;
    } else {
        using Result = PIDResult<T, Parts | Holds::point>;
        if (result.success && !point_finite(point)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        Result out{.gains = result.gains, .limits = result.limits, .Ts = result.Ts, .success = result.success, .status = result.status};
        out.operating_point = OperatingPoint<0, 1, 1, T>{.x = {}, .u = damp::as<T>(point.u), .y = damp::as<T>(point.y)};
        if constexpr (Result::kHandover) {
            out.fade_time = result.fade_time;
        }
        return out;
    }
}

/** @brief A PID design's options as it reads them, in its scalar `T`: left out, their defaults. */
template<typename T>
struct PIDOptions {
    PIDLimits<T> limits{};        ///< ActuatorLimits, ActuatorRateLimits, and IntegralLimits
    T            Tf{T{0}};        ///< DerivativeFilter::Tf
    bool         filtered{false}; ///< A DerivativeFilter is given
    T            b{T{1}};         ///< SetpointWeights::b
    T            c{T{1}};         ///< SetpointWeights::c
    bool         weighted{false}; ///< A SetpointWeights is given
    T            tracking_time{}; ///< AntiWindup::tracking_time
    T            fade_time{T{1}}; ///< Handover::fade_time (1 without a Handover, which nothing reads)

    /** @brief Every number in its domain: Tf and the tracking time finite and ≥ 0, the weights finite, the fade time finite and > 0, the limits boxes. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_non_negative(Tf) && damp::isfinite(b) && damp::isfinite(c) && damp::finite_non_negative(tracking_time) && damp::finite_positive(fade_time)
            && limits.actuator.valid() && limits.actuator_rate.valid() && limits.integral.valid();
    }
};

/** @brief The options among @p opts, read by kind into the design's scalar @p T. */
template<typename T, typename... Opts>
[[nodiscard]] constexpr PIDOptions<T> pid_options_of(const Opts&... opts) {
    PIDOptions<T> o{};
    o.limits.actuator = siso_actuator_limits_of<T>(opts...);           // unbounded without one
    o.limits.actuator_rate = siso_actuator_rate_limits_of<T>(opts...); // unbounded without one
    o.limits.integral = siso_integral_limits_of<T>(opts...);           // unbounded without one
    o.tracking_time = tracking_time_of<T>(opts...);                    // 0 without an AntiWindup
    if constexpr (option_count<kind::DerivativeFilter, Opts...> > 0) {
        o.Tf = static_cast<T>(the<kind::DerivativeFilter>(opts...).Tf);
        o.filtered = true;
    }
    if constexpr (option_count<kind::SetpointWeights, Opts...> > 0) {
        const auto w = the<kind::SetpointWeights>(opts...);
        o.b = static_cast<T>(w.b);
        o.c = static_cast<T>(w.c);
        o.weighted = true;
    }
    if constexpr (pid_handover<Opts...>) {
        o.fade_time = static_cast<T>(the<kind::Handover>(opts...).fade_time); // finite_positive in T too: a double that underflows a float is refused
    }
    (static_cast<void>(opts), ...);
    return o;
}

/**
 * @brief The compile-time check of design::pid's options: their kinds, one of each, one input, no
 *        IntegralAction (check_siso_options names AntiWindup in its place), no OutputDelay (the
 *        loop's delay is an InputDelay), and no rule among them (@p G given: the call took gains,
 *        Parallel or Standard, which take none, and no InputDelay or MeasurementFilter, as there is no plant)
 */
template<PidGains G, typename... Opts>
consteval void check_pid_options() {
    constexpr bool kGains = G == PidGains::given;
    constexpr bool kRule = ((OptionOf<Opts, kind::Rule> || OptionOf<Opts, kind::GainSpec>) || ...);
    constexpr bool kLate = option_count<kind::OutputDelay, Opts...> > 0;
    constexpr bool kDelayed = kGains && (option_count<kind::InputDelay, Opts...> > 0);
    constexpr bool kFiltered = kGains && !reads_unfiltered<Opts...>;
    constexpr bool kPointed = kGains && (option_count<kind::OperatingPoint, Opts...> > 0);
    constexpr bool kRequired = kGains && !asks_no_margins<Opts...>;
    static_assert(
        !kRequired,
        "Gains you have are not tuned on a plant, so there is no loop for a Require to check: give the model and a rule, pid(plant, Ts, rule, Require{...}), "
        "or measure the gains' loop on a plant with design::loop_margins(plant, res)."
    );
    static_assert(
        !kPointed,
        "Gains you have are not tuned on a plant, so there is no plant's operating point to work about: "
        "give the model you tuned on with it, pid(model, Ts, rule, OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}) on an FOPDT or a TransferFunction, "
        "a StateSpace with the OperatingPoint, or its linearization."
    );
    static_assert(
        !kLate,
        "A PID's loop has one delay, which the design takes as InputDelay<N>{theta}: "
        "the computation, the hold, and a late reading all add to it, pid(plant, Ts, rule, InputDelay<N>{theta})."
    );
    static_assert(
        !kDelayed,
        "Gains you have are not tuned on a plant, so there is no loop for an InputDelay to delay: give the model and a rule, pid(model, Ts, rule, InputDelay<N>{theta})."
    );
    static_assert(
        !kFiltered,
        "Gains you have are not tuned on a plant, so there is no loop for a MeasurementFilter to lag: give the model and a rule, "
        "pid(model, Ts, rule, MeasurementFilter{filter}), or measure the gains' loop with it, design::loop_margins(plant, res, MeasurementFilter{filter})."
    );
    if constexpr (!kRule && !kLate && !kDelayed && !kFiltered && !kPointed && !kRequired) {
        check_siso_options<pid_options, Opts...>(); // the rest, once a rule or a delay is refused with its own message
    }
    if constexpr (kGains) {
        static_assert(
            !kRule,
            "Gains take no rule: Parallel{...} and Standard{...} are the gains, pid(gains, Ts, opts...); a rule tunes a model, pid(model, Ts, rule, opts...)."
        );
    } else {
        static_assert(
            !kRule,
            "The rule given twice: SIMC{...}, AMIGO{}, LoopShape{...}, PolePlacement{...} or Poles{...} is the one argument after the model and Ts, pid(model, Ts, rule, opts...)."
        );
    }
}

/** @brief A PID on a relay test's Ultimate by the rule @p Rule takes the options @p Opts: a Require with AMIGO alone, which assumes the FOPDT through the point. */
template<typename Rule, typename... Opts>
inline constexpr bool ultimate_require_fits = damp::is_same_v<Rule, AMIGO> || asks_no_margins<Opts...>;

/** @brief Refuses a Require on LoopShape at a relay test's Ultimate, whose one point of the loop is no plant to check it on. */
template<typename Rule, typename... Opts>
consteval void check_ultimate_required() {
    static_assert(
        ultimate_require_fits<Rule, Opts...>,
        "LoopShape at an Ultimate knows one point of the loop, which is no plant for a Require to check: AMIGO, which assumes the FOPDT through the "
        "point and the static gain, checks its margins there, pid(Ultimate{.Ku, .Tu, .K}, Ts, AMIGO{}, Require{...}); or measure the law's loop on a "
        "plant with design::loop_margins(plant, res)."
    );
}

/** @brief Refuses a Require on a measured frequency response, which is no model that a loop could be closed on. */
template<typename... Opts>
consteval void check_measured_required() {
    static_assert(
        asks_no_margins<Opts...>,
        "LoopShape on a measured frequency response knows the plant at the points alone, which is no model for a Require to close the loop on: measure the loop with the law "
        "in it, and read its margins with design::margins_from_frf(table)."
    );
}

/** @brief Whether @p R is SIMC. */
template<typename R>
inline constexpr bool is_simc = false;

/** @brief SIMC is. */
template<typename U>
inline constexpr bool is_simc<SIMC<U>> = true;

/** @brief Whether @p R is LoopShape. */
template<typename R>
inline constexpr bool is_loop_shape = false;

/** @brief LoopShape is. */
template<typename U>
inline constexpr bool is_loop_shape<LoopShape<U>> = true;

/** @brief Whether @p R is PolePlacement. */
template<typename R>
inline constexpr bool is_pole_placement = false;

/** @brief PolePlacement is. */
template<typename U>
inline constexpr bool is_pole_placement<PolePlacement<U>> = true;

/** @brief What a model is, as a rule reads it: none of design::pid's. */
template<typename M>
struct pid_model {
    static constexpr bool   fopdt = false;    ///< An FOPDT
    static constexpr bool   ultimate = false; ///< An Ultimate
    static constexpr bool   measured = false; ///< A measured frequency response
    static constexpr bool   plant = false;    ///< A continuous StateSpace or TransferFunction
    static constexpr size_t order = 0;        ///< A plant's order (its states, its denominator's degree)
    static constexpr bool   all_pole = false; ///< A plant whose form has no zero (a StateSpace's is checked at run time)
    static constexpr bool   sampled = false;  ///< A discrete plant (SampledPlant)
};

/** @brief An FOPDT. */
template<typename U>
struct pid_model<FOPDT<U>> : pid_model<void> {
    static constexpr bool fopdt = true; ///< An FOPDT
};

/** @brief An Ultimate. */
template<typename U>
struct pid_model<Ultimate<U>> : pid_model<void> {
    static constexpr bool ultimate = true; ///< An Ultimate
};

/** @brief A measured frequency response. */
template<typename U, size_t N>
struct pid_model<damp::array<FRFPoint<U>, N>> : pid_model<void> {
    static constexpr bool measured = true; ///< A measured frequency response
};

/** @brief A SISO StateSpace. */
template<SISOModel Sys>
struct pid_model<Sys> : pid_model<void> {
    static constexpr bool   plant = true;        ///< A continuous StateSpace or TransferFunction
    static constexpr size_t order = Sys::states; ///< A plant's order: its states
    static constexpr bool   all_pole = true;     ///< A plant whose form has no zero: checked at run time (all_pole_tf)
};

/** @brief A discrete plant, whose period is the law's: the model of design::pid's form without Ts. */
template<SISOModel Sys>
struct SampledPlant {
    const Sys& sys; ///< The plant
};

/** @brief A discrete plant. */
template<SISOModel Sys>
struct pid_model<SampledPlant<Sys>> : pid_model<Sys> {
    static constexpr bool sampled = true; ///< A discrete plant
};

/** @brief A TransferFunction of denominator degree ND − 1, all-pole when its numerator is a constant. */
template<size_t NN, size_t ND, typename U>
struct pid_model<TransferFunction<NN, ND, U>> : pid_model<void> {
    static constexpr bool   plant = true;       ///< A continuous StateSpace or TransferFunction
    static constexpr size_t order = ND - 1;     ///< A plant's order: its denominator's degree
    static constexpr bool   all_pole = NN == 1; ///< A plant whose form has no zero: num = {b₀}
};

/** @brief Whether design::pid takes @p Model only with Ts: a continuous model that is no PlantModel (an FOPDT, an Ultimate, a TransferFunction), or gains. */
template<typename Model>
inline constexpr bool pid_needs_ts = !PlantModel<Model> && (pid_model<Model>::fopdt || pid_model<Model>::ultimate || pid_model<Model>::measured || pid_model<Model>::plant);

/** @brief Gains in parallel form. */
template<typename T>
inline constexpr bool pid_needs_ts<Parallel<T>> = true;

/** @brief Gains in standard form. */
template<typename T>
inline constexpr bool pid_needs_ts<Standard<T>> = true;

/**
 * @brief A model in its loop, behind design::pid's InputDelay and read through its MeasurementFilter,
 *        one or both: what SIMC, AMIGO, and LoopShape tune with them
 */
template<typename Model, typename Delay, typename Filter>
struct LoopModel {
    const Model& model;  ///< The model without them
    Delay        delay;  ///< The InputDelay, or NoDelay
    Filter       filter; ///< The MeasurementFilter, or NoFilter
};

/** @brief A model in its loop: the model's, as a rule reads it. */
template<typename M, typename Delay, typename Filter>
struct pid_model<LoopModel<M, Delay, Filter>> : pid_model<M> {};

/**
 * @brief Whether the delay among @p Opts fits the rule @p Rule on the model @p Model: none, or an
 *        InputDelay with one delay to SIMC or AMIGO on an FOPDT or to LoopShape on a continuous
 *        plant; refused at compile time with why when it does not
 */
template<typename Rule, typename Model, typename... Opts>
consteval bool pid_delay_fits() {
    if constexpr (option_count<kind::InputDelay, Opts...> == 0) {
        return true;
    } else {
        using M = pid_model<Model>;
        constexpr bool kOne = channel_delays<decltype(option_t<kind::InputDelay, void, Opts...>::seconds), 1>;
        static_assert(kOne, "A PID has one input: InputDelay<N>{theta}, a scalar delay.");
        if constexpr (M::sampled) {
            static_assert(
                !M::sampled,
                "A delay is sampled with the plant: give the continuous plant and Ts, pid(plant, Ts, rule, InputDelay<N>{theta}), "
                "or design on the model discretize(plant, Ts, InputDelay<N>{theta}) returns."
            );
            return false;
        } else if constexpr (M::ultimate) {
            static_assert(!M::ultimate, "A relay test's ultimate point is measured through the loop's delay, which it holds already: no InputDelay.");
            return false;
        } else if constexpr (M::measured) {
            static_assert(!M::measured, "A measured frequency response has the loop's delay in its phase already: no InputDelay.");
            return false;
        } else if constexpr (is_pole_placement<Rule> || is_poles<Rule>) {
            static_assert(
                !is_pole_placement<Rule> && !is_poles<Rule>,
                "PolePlacement and Poles place the poles of the plant without a delay: "
                "tune a delayed loop by LoopShape{...}, which certifies it, or give the delay in an FOPDT's .L."
            );
            return false;
        } else {
            return kOne;
        }
    }
}

/** @brief Whether the rule @p Rule on the model @p Model tunes a loop with a filter on its reading: SIMC, AMIGO, and LoopShape, and not on an Ultimate or a measured response, whose test ran with the filter in the loop. */
template<typename Rule, typename Model>
inline constexpr bool tunes_through_filter = !pid_model<Model>::ultimate && !pid_model<Model>::measured && !is_pole_placement<Rule> && !is_poles<Rule>;

/** @brief Whether the MeasurementFilter among @p Opts, if any, fits the rule @p Rule on the model @p Model (tunes_through_filter); refused at compile time with why when it does not. */
template<typename Rule, typename Model, typename... Opts>
consteval bool pid_filter_fits() {
    constexpr bool kFits = option_count<kind::MeasurementFilter, Opts...> == 0 || tunes_through_filter<Rule, Model>;
    static_assert(
        kFits || !pid_model<Model>::ultimate,
        "A relay test's ultimate point is measured through the filter on the reading, which it holds already: run the test with the filter in the loop, and give no "
        "MeasurementFilter."
    );
    static_assert(
        kFits || !pid_model<Model>::measured,
        "A frequency response is measured through the filter on the reading, which it holds already: push the filtered reading to the estimator, and give no MeasurementFilter."
    );
    static_assert(
        kFits || pid_model<Model>::ultimate || pid_model<Model>::measured,
        "PolePlacement and Poles place the poles of the plant without a filter on its reading: tune the loop by LoopShape{...}, which certifies it with the "
        "MeasurementFilter, or by SIMC{...} or AMIGO{} on an FOPDT."
    );
    return kFits;
}

/** @brief Whether the rule @p Rule takes the model @p Model; refused at compile time, with the models it takes, when it does not. */
template<typename Rule, typename Model>
consteval bool pid_rule_fits() {
    using M = pid_model<Model>;
    if constexpr (M::sampled && !is_loop_shape<Rule> && !is_poles<Rule>) {
        static_assert(
            !damp::is_same_v<Rule, Rule>,
            "Without Ts the plant is discrete, and a PID on it is tuned by LoopShape{...} or, with one state, Poles{...}: pid(plant, rule, opts...). "
            "The other rules take a continuous model and Ts."
        );
        return false;
    } else if constexpr (is_simc<Rule>) {
        static_assert(M::fopdt, "SIMC tunes an FOPDT model: pid(FOPDT{.K = ..., .L = ..., .tau = ...}, Ts, SIMC{.tau_c = ...}).");
        return M::fopdt;
    } else if constexpr (damp::is_same_v<Rule, AMIGO>) {
        static_assert(M::fopdt || M::ultimate, "AMIGO tunes an FOPDT model, FOPDT{.K, .L, .tau}, or a relay test's Ultimate{.Ku, .Tu, .K} with its static gain.");
        return M::fopdt || M::ultimate;
    } else if constexpr (is_loop_shape<Rule>) {
        constexpr bool ok = (M::plant && M::order >= 1) || M::ultimate || M::measured;
        static_assert(ok, "LoopShape fits the frequency response of a StateSpace or TransferFunction with a pole, a relay test's Ultimate{.Ku, .Tu}, or a measured response, a table of FRFPoint.");
        return ok;
    } else if constexpr (is_pole_placement<Rule>) {
        constexpr bool ok = M::plant && M::all_pole && (M::order == 1 || M::order == 2);
        static_assert(
            ok,
            "PolePlacement places the poles of a first- or second-order all-pole plant: "
            "a StateSpace of one or two states, or TransferFunction{.num = {b0}, .den = {a1, a0}} or {.num = {b0}, .den = {a2, a1, a0}}."
        );
        return ok;
    } else if constexpr (is_poles<Rule>) {
        constexpr bool ok = M::plant && M::all_pole && (M::order == 1);
        constexpr bool count = (listed_by<kind::GainSpec, Rule> == 2) || (listed_by<kind::GainSpec, Rule> == 3);
        static_assert(ok, "Poles places a first-order plant sampled at Ts: a StateSpace of one state, or TransferFunction{.num = {b0}, .den = {a1, a0}}.");
        static_assert(!ok || count, "Poles on a first-order plant: two for a PI, three for a PID.");
        return ok && count;
    } else {
        static_assert(
            !damp::is_same_v<Rule, Rule>,
            "The rule after the model and Ts: SIMC{...}, AMIGO{}, LoopShape{...}, PolePlacement{...} or Poles{...}, pid(model, Ts, rule, opts...)."
        );
        return false;
    }
}

/** @brief Whether the options @p Opts fit the rule `Rule`: refused at compile time with why when they do not. */
template<typename Rule, typename... Opts>
consteval bool pid_options_fit() {
    constexpr bool kFilter = option_count<kind::DerivativeFilter, Opts...> > 0;
    if constexpr (damp::is_same_v<Rule, AMIGO>) {
        static_assert(!kFilter, "AMIGO is a PI rule: there is no derivative for a DerivativeFilter to filter.");
    } else if constexpr (is_pole_placement<Rule>) {
        static_assert(!kFilter, "PolePlacement places the derivative filter's pole itself, at 10 omega, and a first-order plant's PI has no derivative: no DerivativeFilter.");
    } else if constexpr (is_poles<Rule>) {
        static_assert(!kFilter, "Poles places the sampled law with an unfiltered derivative, exact at Ts: no DerivativeFilter.");
    }
    return !kFilter || !(damp::is_same_v<Rule, AMIGO> || is_pole_placement<Rule> || is_poles<Rule>);
}

/** @brief LoopShape's spec with the filter and the weights among the options. */
template<typename T, typename U>
[[nodiscard]] constexpr LoopSpec<T> loop_spec_of(const LoopShape<U>& rule, const PIDOptions<T>& o) {
    return LoopSpec<T>{
        .crossover = static_cast<T>(rule.crossover),
        .phase_margin = static_cast<T>(rule.phase_margin),
        .mode = rule.mode,
        .Tf = o.Tf,
        .b = o.b,
        .c = o.c,
    };
}

/** @brief The dead time @p L with @p more after it; an @p L to refuse as it is, which a delay added to it would hide */
template<typename T>
[[nodiscard]] constexpr T dead_time_with(T L, T more) {
    return damp::finite_non_negative(L) ? L + more : L;
}

/**
 * @brief The dead time a continuous rule tunes on: the model's @p L and the half period, Ts/2, by which
 *        a command held over @p Ts lags one that is not; an @p L or a @p Ts to refuse as it is
 */
template<typename T>
[[nodiscard]] constexpr T held_dead_time(T L, T Ts) {
    return damp::finite_positive(Ts) ? dead_time_with(L, Ts / T{2}) : L;
}

/**
 * @brief Reads the FOPDT @p m through @p filter (NoFilter: as it is), as a loop at @p Ts well below the
 *        filter's cutoff sees it: its gain at DC on K, and its low-frequency delay on L (filter_lag)
 * @return ok; filter_status's; or bad_filter for a filter that no dead time stands for
 */
template<typename T, typename Filter>
constexpr DesignStatus read_through(FOPDT<T>& m, const Filter& filter, T Ts) {
    if constexpr (!damp::is_same_v<Filter, NoFilter>) {
        const auto model = reading_filter(filter.filter);
        if (const DesignStatus st = filter_status(model, Ts); st != DesignStatus::ok) {
            return st;
        }
        const auto lag = filter_lag(model.sys);
        if (!lag) {
            return DesignStatus::bad_filter;
        }
        m.K *= static_cast<T>(lag->gain);
        m.L = dead_time_with(m.L, static_cast<T>(lag->delay));
    }
    return DesignStatus::ok;
}

/** @brief The closed-loop time constant of @p rule: its τc, or the dead time @p L where it is left out. */
template<typename T, typename U>
[[nodiscard]] constexpr T simc_time_constant(const SIMC<U>& rule, T L) {
    return end_left_out(rule.tau_c, -damp::numeric_limits<U>::max()) ? L : static_cast<T>(rule.tau_c);
}

/** @brief SIMC on an FOPDT: τc left out is the dead time the rule tunes on, the hold's half period in it. */
template<typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const FOPDT<T>& m, const SIMC<U>& rule, T Ts, const PIDOptions<T>& /*o*/) {
    const T L = held_dead_time<T>(m.L, Ts);
    return simc_gains(m.K, L, m.tau, simc_time_constant(rule, L), rule.mode);
}

/** @brief AMIGO on an FOPDT. */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> tune(const FOPDT<T>& m, const AMIGO& /*rule*/, T Ts, const PIDOptions<T>& /*o*/) {
    return amigo_pi(m.K, held_dead_time<T>(m.L, Ts), m.tau);
}

/** @brief AMIGO on an ultimate point and its static gain: a relay test measures through the hold, so its dead time has it. */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> tune(const Ultimate<T>& m, const AMIGO& /*rule*/, T /*Ts*/, const PIDOptions<T>& /*o*/) {
    return amigo_from_ultimate(m.K, m.Ku, m.Tu);
}

/** @brief LoopShape at an ultimate point, measured through the hold: the sampled law's fit there. */
template<typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const Ultimate<T>& m, const LoopShape<U>& rule, T Ts, const PIDOptions<T>& o) {
    if (!damp::finite_positive(Ts)) {
        return refused<PIDTuning<T>>(DesignStatus::invalid_sample_time);
    }
    if (!damp::isfinite(m.K)) {
        return pid_invalid<T>();
    }
    LoopSpec<T> spec = loop_spec_of(rule, o);
    spec.Ts = Ts;
    return loop_shape_ultimate(m.Ku, m.Tu, spec);
}

/**
 * @brief The response at @p omega [rad/s] of the plant measured in @p table, between the nearest valid points below and above it; nothing outside them
 *
 * The magnitude is interpolated as a power of the frequency, and the phase by its logarithm, the short way around, which is
 * exact on a slope of any number of decades per decade. The points may be in any order.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<damp::complex<T>> measured_response(const damp::array<FRFPoint<T>, N>& table, T omega) {
    const T            f = omega / (T{2} * damp::numbers::pi_v<T>);
    const T            rounding = T{8} * eps<T>() * f; // of a crossover given as 2π times a point's frequency
    const FRFPoint<T>* below = nullptr;
    const FRFPoint<T>* above = nullptr;
    for (const FRFPoint<T>& p : table) {
        if (!p.valid || !damp::finite_positive(p.frequency) || !damp::finite_positive(p.magnitude) || !damp::isfinite(p.phase)) {
            continue;
        }
        if (p.frequency <= f + rounding && (below == nullptr || p.frequency > below->frequency)) {
            below = &p;
        }
        if (p.frequency >= f - rounding && (above == nullptr || p.frequency < above->frequency)) {
            above = &p;
        }
    }
    if (below == nullptr || above == nullptr) {
        return damp::nullopt;
    }
    const T share = (above->frequency > below->frequency) ? damp::clamp(damp::log(f / below->frequency) / damp::log(above->frequency / below->frequency), T{0}, T{1}) : T{0};
    const T magnitude = below->magnitude * damp::exp(share * damp::log(above->magnitude / below->magnitude));
    const T phase = (below->phase + (share * damp::wrap(above->phase - below->phase, T{-180}, T{180}))) * (damp::numbers::pi_v<T> / T{180});
    return damp::complex<T>{magnitude * damp::cos(phase), magnitude * damp::sin(phase)};
}

/** @brief LoopShape on a plant's measured response: the sampled law's fit at the crossover, as at an ultimate point. */
template<size_t N, typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const damp::array<FRFPoint<T>, N>& table, const LoopShape<U>& rule, T Ts, const PIDOptions<T>& o) {
    if (!damp::finite_positive(Ts)) {
        return refused<PIDTuning<T>>(DesignStatus::invalid_sample_time);
    }
    LoopSpec<T> spec = loop_spec_of(rule, o);
    spec.Ts = Ts;
    if (N == 1 && spec.crossover == T{0}) {
        spec.crossover = T{2} * damp::numbers::pi_v<T> * table[0].frequency; // the one point there is
    }
    const T nyquist = damp::numbers::pi_v<T> / Ts;
    if (!damp::finite_positive(spec.crossover) || spec.crossover > static_cast<T>(0.99) * nyquist || !valid_loop_spec(spec)) {
        return pid_invalid<T>();
    }
    const auto P = measured_response(table, spec.crossover);
    return P ? fit_to_response(*P, spec) : pid_invalid<T>();
}

/**
 * @brief SIMC or AMIGO on an FOPDT in its loop: the delay added to its dead time L, within the
 *        InputDelay's N·Ts, and read through the filter (read_through)
 */
template<typename T, typename Delay, typename Filter, typename Rule>
[[nodiscard]] constexpr PIDTuning<T> tune(const LoopModel<FOPDT<T>, Delay, Filter>& m, const Rule& rule, T Ts, const PIDOptions<T>& o) {
    FOPDT<T> seen = m.model;
    if constexpr (!damp::is_same_v<Delay, NoDelay>) {
        const T theta = channel_seconds<T>(m.delay.seconds, 0);
        if (!split_delay(theta, Ts, input_delay_states<Delay>)) {
            return pid_invalid<T>(); // negative, not finite, or longer than N·Ts
        }
        seen.L = dead_time_with(seen.L, theta);
    }
    if (const DesignStatus st = read_through(seen, m.filter, Ts); st != DesignStatus::ok) {
        return refused<PIDTuning<T>>(st);
    }
    return tune(seen, rule, Ts, o);
}

/**
 * @brief LoopShape on a continuous StateSpace behind the input delay @p delay (NoDelay: none) and read
 *        through @p filter (NoFilter: none): loop_shape_sampled's fit and certificate on the plant
 *        sampled at Ts by a zero-order hold, with the states of both
 */
template<SISOModel Sys, typename U, typename Delay, typename Filter>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar> loop_shape_at(
    const Sys&                              sys,
    const LoopShape<U>&                     rule,
    typename Sys::scalar                    Ts,
    const PIDOptions<typename Sys::scalar>& o,
    const Delay&                            delay,
    const Filter&                           filter
) {
    const auto sampled = filtered_model(sys, Ts, Domain::sampled, delay, filter); // refuses a delay outside [0, N·Ts], and a filter at another period
    if (sampled.status != DesignStatus::ok) {
        return refused<PIDTuning<typename Sys::scalar>>(sampled.status);
    }
    return loop_shape_sampled(sampled.law, loop_spec_of(rule, o));
}

/** @brief LoopShape on a StateSpace, sampled at Ts. */
template<SISOModel Sys, typename U>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const Sys& sys, const LoopShape<U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& o) {
    return loop_shape_at(sys, rule, Ts, o, NoDelay{}, NoFilter{});
}

/** @brief LoopShape on a StateSpace in its loop. */
template<SISOModel Sys, typename Delay, typename Filter, typename U>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const LoopModel<Sys, Delay, Filter>& m, const LoopShape<U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& o) {
    return loop_shape_at(m.model, rule, Ts, o, m.delay, m.filter);
}

/** @brief LoopShape on a TransferFunction: its controllable realization. */
template<size_t NN, size_t ND, typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const TransferFunction<NN, ND, T>& tf, const LoopShape<U>& rule, T Ts, const PIDOptions<T>& o) {
    const auto sys = tf.to_state_space();
    if (!sys) {
        return pid_invalid<T>(); // den[0] = 0
    }
    return loop_shape_at(*sys, rule, Ts, o, NoDelay{}, NoFilter{});
}

/** @brief LoopShape on a TransferFunction in its loop: its controllable realization. */
template<size_t NN, size_t ND, typename T, typename Delay, typename Filter, typename U>
[[nodiscard]] constexpr PIDTuning<T>
tune(const LoopModel<TransferFunction<NN, ND, T>, Delay, Filter>& m, const LoopShape<U>& rule, T Ts, const PIDOptions<T>& o) {
    const auto sys = m.model.to_state_space();
    if (!sys) {
        return pid_invalid<T>(); // den[0] = 0
    }
    return loop_shape_at(*sys, rule, Ts, o, m.delay, m.filter);
}

/** @brief PolePlacement on a first-order transfer function: the PI. */
template<typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const TransferFunction<1, 2, T>& tf, const PolePlacement<U>& rule, T Ts, const PIDOptions<T>& /*o*/) {
    return pole_pair_pi(tf, static_cast<T>(rule.omega_n), static_cast<T>(rule.damping_ratio), static_cast<T>(rule.omega_i), Ts);
}

/** @brief PolePlacement on a second-order transfer function: the PD or PID. */
template<typename T, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const TransferFunction<1, 3, T>& tf, const PolePlacement<U>& rule, T Ts, const PIDOptions<T>& /*o*/) {
    return pole_placement_pid(tf, static_cast<T>(rule.omega_n), static_cast<T>(rule.damping_ratio), static_cast<T>(rule.omega_i), Ts);
}

/** @brief PolePlacement on a StateSpace: its all-pole transfer function. */
template<SISOModel Sys, typename U>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const Sys& sys, const PolePlacement<U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& o) {
    const auto all_pole = all_pole_tf(sys);
    if (all_pole.status != DesignStatus::ok) {
        return refused<PIDTuning<typename Sys::scalar>>(all_pole.status);
    }
    return tune(all_pole.tf, rule, Ts, o);
}

/** @brief Poles on a first-order transfer function, sampled at Ts. */
template<typename T, size_t N, typename U>
[[nodiscard]] constexpr PIDTuning<T> tune(const TransferFunction<1, 2, T>& tf, const Poles<N, U>& rule, T Ts, const PIDOptions<T>& /*o*/) {
    return sampled_placement<N>(tf, pole_list<T>(rule.poles), Ts);
}

/** @brief Poles on a first-order StateSpace: its all-pole transfer function. */
template<SISOModel Sys, size_t N, typename U>
    requires(Sys::states == 1)
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const Sys& sys, const Poles<N, U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& o) {
    const auto all_pole = all_pole_tf(sys);
    if (all_pole.status != DesignStatus::ok) {
        return refused<PIDTuning<typename Sys::scalar>>(all_pole.status);
    }
    return tune(all_pole.tf, rule, Ts, o);
}

/** @brief LoopShape on a discrete plant: the sampled law's fit. */
template<SISOModel Sys, typename U>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const SampledPlant<Sys>& plant, const LoopShape<U>& rule, typename Sys::scalar /*Ts*/, const PIDOptions<typename Sys::scalar>& o) {
    return loop_shape_sampled(plant.sys, loop_spec_of(rule, o));
}

/** @brief LoopShape on a discrete plant read through a filter: the sampled law's fit on both. */
template<SISOModel Sys, typename Filter, typename U>
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const LoopModel<SampledPlant<Sys>, NoDelay, Filter>& m, const LoopShape<U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& o) {
    const auto read = filtered_model(m.model.sys, Ts, Domain::plant, NoDelay{}, m.filter); // refuses a continuous filter
    return (read.status == DesignStatus::ok) ? loop_shape_sampled(read.law, loop_spec_of(rule, o)) : refused<PIDTuning<typename Sys::scalar>>(read.status);
}

/** @brief Poles on a discrete plant of one state, G(z) = CB/(z − A). */
template<SISOModel Sys, size_t N, typename U>
    requires(Sys::states == 1)
[[nodiscard]] constexpr PIDTuning<typename Sys::scalar>
tune(const SampledPlant<Sys>& plant, const Poles<N, U>& rule, typename Sys::scalar Ts, const PIDOptions<typename Sys::scalar>& /*o*/) {
    using T = Sys::scalar;
    const T b = plant.sys.C(0, 0) * plant.sys.B(0, 0);
    if (plant.sys.D(0, 0) != T{0} || !valid_static_gain(b)) {
        return pid_invalid<T>(); // as on a continuous plant: a feedthrough, or no path from u to y
    }
    return place_sampled(T{1} - plant.sys.A(0, 0), b, pole_list<T>(rule.poles), Ts);
}

/**
 * @brief A rule's gains deployed at @p Ts with the options `o`: the filter and weights they give,
 *        their tracking time, and limits; the rule's status when it failed
 *
 * Refused with invalid_parameter for a gain that is not finite, or one whose per-tick coefficient
 * (Kᵢ·Ts, K_d/(Ts + T_f), 1/T_t) overflows, which the runtime would refuse.
 */
template<Holds Parts, typename T>
constexpr PIDResult<T, Parts> pid_deployed(const PIDTuning<T>& tuning, T Ts, const PIDOptions<T>& o) {
    using Result = PIDResult<T, Parts>;
    if (!tuning.success) {
        return refused<Result>(tuning.status);
    }
    PIDGains<T> g = tuning.gains;
    if (o.filtered) {
        g.Tf = o.Tf;
    }
    if (o.weighted) {
        g.b = o.b;
        g.c = o.c;
    }
    g.tracking_time = o.tracking_time;
    if (!pid_gain_set<PIDMode::PID>(g, Ts)) { // the runtime's own check: every gain in its domain, every coefficient finite
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{.gains = g, .limits = o.limits, .Ts = Ts};
    if constexpr (Result::kHandover) {
        out.fade_time = o.fade_time;
    }
    set_status(out, DesignStatus::ok);
    return out;
}

/** @brief Gains you have in parallel form, as a rule would give them. */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> pid_gains_tuning(const Parallel<T>& gains) {
    return tuned(PIDGains<T>{.Kp = gains.Kp, .Ki = gains.Ki, .Kd = gains.Kd});
}

/** @brief Gains you have in standard form, in parallel (Kᵢ = K_p/Tᵢ, 0 for Tᵢ = 0, and K_d = K_p·T_d); refused for a Tᵢ or a T_d that is negative, or a number not finite. */
template<typename T>
[[nodiscard]] constexpr PIDTuning<T> pid_gains_tuning(const Standard<T>& gains) {
    if (!damp::finite_non_negative(gains.Ti) || !damp::finite_non_negative(gains.Td) || !damp::isfinite(gains.Kp)) {
        return pid_invalid<T>();
    }
    const T Ki = (gains.Ti > T{0}) ? (gains.Kp / gains.Ti) : T{0};
    return tuned(PIDGains<T>{.Kp = gains.Kp, .Ki = Ki, .Kd = gains.Kp * gains.Td});
}

/** @brief design::pid once its call compiles: Ts, the options, then the gains @p tune_at gives (from the options) deployed at Ts. */
template<typename T, typename Tune, typename... Opts>
[[nodiscard]] constexpr pid_result_t<T, NoPoint, Opts...> pid_with(T Ts, const Tune& tune_at, const Opts&... opts) {
    using Result = pid_result_t<T, NoPoint, Opts...>;
    const PIDOptions<T> o = pid_options_of<T>(opts...);
    if (!damp::finite_positive(Ts)) {
        return refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!o.valid()) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    return pid_deployed<part_if(pid_handover<Opts...>, Holds::handover)>(tune_at(o), Ts, o);
}

/** @brief design::pid of a rule on a model: the rule and the options checked at compile time, then designed. */
template<typename T, typename Model, typename Rule, typename... Opts>
[[nodiscard]] constexpr pid_result_t<T, NoPoint, Opts...> pid_of(const Model& model, T Ts, const Rule& rule, const Opts&... opts) {
    check_pid_options<PidGains::tuned, Opts...>();
    constexpr bool kPlant = is_state_space_v<Model> || pid_model<Model>::sampled; // its point checked by check_point
    constexpr bool kPointFits = check_model_point<kPlant ? PidModel::plant : PidModel::step_test, Opts...>();
    constexpr bool kFits = kPointFits && pid_rule_fits<Rule, Model>() && pid_options_fit<Rule, Opts...>() && pid_delay_fits<Rule, Model, Opts...>()
                        && pid_filter_fits<Rule, Model, Opts...>();
    if constexpr (!kFits) {
        static_cast<void>(model);
        static_cast<void>(rule);
        static_cast<void>(Ts);
        (static_cast<void>(opts), ...);
        return pid_result_t<T, NoPoint, Opts...>{}; // the message says which: nothing further
    } else if constexpr (option_count<kind::InputDelay, Opts...> + option_count<kind::MeasurementFilter, Opts...> > 0) {
        const LoopModel<Model, option_t<kind::InputDelay, NoDelay, Opts...>, option_t<kind::MeasurementFilter, NoFilter, Opts...>> loop{
            model, option<kind::InputDelay>(NoDelay{}, opts...), filter_of(opts...)
        };
        return pid_with(Ts, [&](const PIDOptions<T>& o) { return tune(loop, rule, Ts, o); }, opts...);
    } else {
        return pid_with(Ts, [&](const PIDOptions<T>& o) { return tune(model, rule, Ts, o); }, opts...);
    }
}

/** @brief The result of design::pid on the plant @p P with the options @p Opts: about the point the plant carries or an OperatingPoint among them gives, with a Handover's fade where they take one. */
template<PlantModel P, typename... Opts>
using pid_plant_result_t = pid_result_t<plant_scalar_t<P>, decltype(point_of(damp::declval<const P&>(), damp::declval<const Opts&>()...)), Opts...>;

/**
 * @brief design::pid on a plant: one input and one output, its model not refused (model_status),
 *        its point checked and finite, then @p design on its StateSpace, about that point
 *
 * The law reads the point's u and y, the loop's; the plant's x there is the model's alone.
 */
template<PlantModel P, typename Design, typename... Opts>
[[nodiscard]] constexpr pid_plant_result_t<P, Opts...> pid_on_plant(const P& plant, const Design& design, const Opts&... opts) {
    using Result = pid_plant_result_t<P, Opts...>;
    constexpr bool kSiso = plant_inputs<P> == 1 && plant_outputs<P> == 1;
    static_assert(
        kSiso,
        "A PID has one input and one output: a StateSpace<NX, 1, 1>, or a closed loop with one reference driven and one output read (DrivenReferences{i}, OuterOutputs{j})."
    );
    if constexpr (!kSiso || !check_point<P, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(design);
        (static_cast<void>(opts), ...);
        return Result{};
    } else {
        if (const DesignStatus st = model_status(plant); st != DesignStatus::ok) {
            return refused<Result>(st);
        }
        const auto point = point_of(plant, opts...);
        if (!point_finite(point)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
        return pid_about(design(plant_of(plant)), point);
    }
}

} // namespace detail
} // namespace design
} // namespace damp

#pragma pop_macro("PI")

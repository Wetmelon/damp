// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file options.hpp
 * @brief Trailing design options recognized by their kind: at most one of each kind, in any
 *        order, each with its default when absent.
 *
 * A design call takes its model features as a trailing pack, `fn(sys, …, opts...)`. Each option
 * type names its kind, `using option_kind = design::kind::InputLimits;`, a tag of design::kind,
 * and OptionOf<O, Kind> tests it. Each design lists the kinds it takes in one place,
 * `using fn_options = option_set<Kinds...>;` in its header's design::detail, and checks its call
 * against that list: option_set<Kinds...>::check<Opts...>() refuses at compile time an option of
 * no listed kind, the error naming the kinds listed, and a kind given twice, with that kind's
 * message. tests/test_option_table.cpp pins the lists, and tools/option_table.py prints them as
 * the option matrices of docs/design_calls.md. A kind a design refuses with a message of its own
 * (its weights or its rule given among the options) is not listed: the design refuses it first
 * and checks the rest only without it, one error per misuse.
 *
 * option<Kind>(fallback, opts...) returns the option of that kind, or the fallback, with its own
 * type, so the sizes it carries (a count of listed outputs) are template arguments the design
 * reads; the<Kind>(opts...) returns one that is there, inside an `if constexpr` that tested it.
 *
 * @code
 * using fn_options = design::detail::option_set<design::kind::KalmanNoise>; // what fn takes
 *
 * template<typename... Opts>
 * constexpr auto fn(const Sys& sys, const Opts&... opts) {
 *     fn_options::check<Opts...>();
 *     const auto noise = design::detail::option<design::kind::KalmanNoise>(design::KalmanNoise<NX, NY>{}, opts...);
 *     // noise is the KalmanNoise given, or the fallback without one
 * }
 * @endcode
 */

#include "damp/backend.hpp"

namespace damp::design {

/**
 * @brief The kinds of trailing design option: the tag each option type names as its option_kind.
 *        Each tag's comment starts with the option types of the kind, as a call spells them.
 */
namespace kind {

struct InputLimits {};          ///< InputLimits: the command's limits
struct InputRateLimits {};      ///< InputRateLimits: the move's limits
struct DisturbanceLimits {};    ///< DisturbanceLimits: the disturbance estimate's limits
struct OperatingPointLimits {}; ///< OperatingPointLimits: an extremum-seeking law's operating point's limits
struct DemandLimit {};          ///< DemandLimit: what an LQ gain's outer terms ask of a state
struct IntegralAction {};       ///< IntegralAction: integrators on r − y
struct TrackedOutputs {};       ///< TrackedOutputs: the outputs the target holds at r
struct Disturbance {};          ///< InputDisturbance, OutputDisturbance, PlantDisturbance, CustomDisturbance or NoDisturbance: a disturbance model
struct MeasuredDisturbance {};  ///< MeasuredDisturbance: a disturbance read each tick
struct KalmanNoise {};          ///< KalmanNoise: a Kalman filter's noise
struct ObserverPoles {};        ///< ObserverPoles: a placed filter's poles
struct ObserverGain {};         ///< ObserverGain: a filter's gain, given
struct InputDelay {};           ///< InputDelay: the input arrives late
struct OutputDelay {};          ///< OutputDelay: the reading arrives late
struct Handover {};             ///< Handover: an LQ law's fade after track()
struct Weights {};              ///< LQRWeights, Poles or Gain: the weights, which are an argument, never an option
struct OutputLimits {};         ///< OutputLimits: an MPC's bounded outputs
struct StateLimits {};          ///< StateLimits: an MPC's or an MHE's bounded states
struct Terminal {};             ///< DareCost, InvariantSet or TerminalWeight: an MPC's terminal ingredient (none: the DARE cost)
struct QPIterations {};         ///< QPIterations: a QP's iteration budget
struct Rule {};                 ///< SIMC, AMIGO, LoopShape or PolePlacement: a PID's tuning rule, which is an argument, never an option
struct DerivativeFilter {};     ///< DerivativeFilter: a PID's derivative filter
struct SetpointWeights {};      ///< SetpointWeights: a PID's setpoint weights
struct AntiWindup {};           ///< AntiWindup: a PID's or a PR's tracking time and the clamp on its memory
struct Harmonics {};            ///< Harmonics: a PR law's resonances, at harmonics of its fundamental
struct ArrivalCost {};          ///< RecursiveArrival: an MHE's arrival weight propagated each tick
struct ParameterLimits {};      ///< ParameterLimits: the box an RLS projects its estimate into
struct InitialEstimate {};      ///< InitialEstimate: the estimate an RLS or an EncoderTracker starts from
struct InnovationDeadband {};   ///< InnovationDeadband: an innovation a DOB takes as 0
struct InnovationRecord {};     ///< InnovationRecord: a filter's runtime keeps its last innovation
struct InterpolatePosition {};  ///< InterpolatePosition: an EncoderTracker's position() is its loop's sub-count estimate
struct OperatingPoint {};       ///< OperatingPoint: the setpoint and the bias a relay test oscillates about
struct LimitCycle {};           ///< LimitCycle: the half-periods a relay test discards and measures, and their spread
struct Timeout {};              ///< Timeout: how long an experiment may run before it fails

} // namespace kind

/**
 * @struct InitialEstimate
 * @brief The estimate a recursive estimator starts from, one entry per state or parameter: among
 *        design::rls's, design::first_order_plant_estimator's and design::encoder_tracker's options
 *
 * `InitialEstimate{1.25, -0.5}`, the count from the list and the scalar from its first entry, an
 * integer's double (or `InitialEstimate{{1.25, -0.5}}`, @ref values in its braces, the scalar
 * theirs); left out, 0. For an RLS, θ₀: a prior from a nameplate starts the
 * estimate near the answer, and p₀ says how far the data may move it, projected into the
 * ParameterLimits. For an EncoderTracker, [position (counts), speed (counts/s)]. Another count than
 * the design's parameters (two for an EncoderTracker) does not compile. The design refuses an entry
 * that is not finite with invalid_parameter.
 */
template<size_t NP = 1, typename T = double>
struct InitialEstimate {
    static constexpr size_t parameters = NP;   ///< The parameters it gives
    using option_kind = kind::InitialEstimate; ///< Its kind of design option
    T values[NP] = {};                         ///< The starting estimate, one entry per state or parameter
};

/** @brief InitialEstimate{1.25, -0.5}: NP from the list, the scalar from its first entry (double for an integer), as Poles{…}'s. */
template<typename P, typename... Rest>
    requires(damp::is_arithmetic_v<P> && (damp::is_arithmetic_v<Rest> && ...))
InitialEstimate(P, Rest...) -> InitialEstimate<1 + sizeof...(Rest), damp::conditional_t<damp::is_integral_v<P>, double, P>>;
/** @brief InitialEstimate{{1.25, -0.5}} and InitialEstimate{.values = {…}}: NP and the scalar from the braces. */
template<size_t NP, typename T>
InitialEstimate(T (&&)[NP]) -> InitialEstimate<NP, T>;

/** @brief An option of the kind @p Kind: a type that names it, `using option_kind = Kind;`. */
template<typename O, typename Kind>
concept OptionOf = requires { typename damp::remove_cvref_t<O>::option_kind; } && damp::is_same_v<typename damp::remove_cvref_t<O>::option_kind, Kind>;

namespace detail {

/** @brief How many of @p Opts are of the kind @p Kind. */
template<typename Kind, typename... Opts>
inline constexpr size_t option_count = (size_t{0} + ... + (OptionOf<Opts, Kind> ? size_t{1} : size_t{0}));

/** @brief A type carried as a value, so that a fold over a call's options can pick one (option_t). */
template<typename Kind, typename T>
struct OptionPick {
    using type = T; ///< The type picked so far
};

/** @brief The left side when it is of the kind @p Kind, else the right: folded over the options onto a default, the first option of the kind. */
template<typename Kind, typename L, typename R>
[[nodiscard]] constexpr auto operator|(OptionPick<Kind, L> left, OptionPick<Kind, R> right) {
    if constexpr (OptionOf<L, Kind>) {
        return left;
    } else {
        return right;
    }
}

/** @brief The type of the first option of the kind @p Kind among @p Opts (a design takes at most one), else @p Default. */
template<typename Kind, typename Default, typename... Opts>
using option_t = typename decltype((OptionPick<Kind, damp::remove_cvref_t<Opts>>{} | ... | OptionPick<Kind, Default>{}))::type;

/**
 * @brief The option of the kind @p Kind among @p opts, which hold one: for code inside an
 *        `if constexpr` that tested it is there.
 * @return A copy of the first option of the kind, with its own type, so its sizes are known
 */
template<typename Kind, typename... Opts>
[[nodiscard]] constexpr option_t<Kind, void, Opts...> the(const Opts&... opts) {
    static_assert(option_count<Kind, Opts...> > 0, "the<Kind>(opts...) reads an option the call holds: test option_count<Kind, Opts...> first.");
    const option_t<Kind, void, Opts...>* found = nullptr;
    bool                                 first = true; // a flag, not found == nullptr: g++ does not fold a temporary's address compared to null
    ([&] {
        if constexpr (damp::is_same_v<damp::remove_cvref_t<Opts>, option_t<Kind, void, Opts...>>) {
            if (first) { // the first's type: a second, of either type, is at_most_one's to refuse, not a second error here
                found = &opts;
                first = false;
            }
        }
    }(), ...);
    return *found;
}

/** @brief How many entries the option of the kind @p Kind among @p Opts lists (its `listed`): none without one. */
template<typename Kind, typename... Opts>
inline constexpr size_t listed_by = [] {
    if constexpr (option_count<Kind, Opts...> == 0) {
        return size_t{0};
    } else {
        return option_t<Kind, void, Opts...>::listed;
    }
}();

/** @brief Copy a limits option's index list (OutputLimits::outputs, StateLimits::states) into a design's array. */
template<size_t N>
constexpr void copy_listed(damp::array<size_t, N>& to, const size_t (&from)[N]) {
    for (size_t i = 0; i < N; ++i) {
        to[i] = from[i];
    }
}

/** @brief Each index of @p list is below @p N and listed once. */
template<size_t N, size_t M>
[[nodiscard]] constexpr bool indices_valid(const damp::array<size_t, M>& list) {
    for (size_t i = 0; i < M; ++i) {
        if (list[i] >= N) {
            return false;
        }
        for (size_t j = 0; j < i; ++j) {
            if (list[j] == list[i]) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief The option of the kind @p Kind among @p opts, or @p fallback when none is.
 * @return A copy of the option, with its own type (option_t), so its sizes are known
 */
template<typename Kind, typename Default, typename... Opts>
[[nodiscard]] constexpr option_t<Kind, Default, Opts...> option(const Default& fallback, const Opts&... opts) {
    if constexpr (option_count<Kind, Opts...> == 0) {
        (static_cast<void>(opts), ...);
        return fallback;
    } else {
        static_cast<void>(fallback);
        return the<Kind>(opts...);
    }
}

/**
 * @brief Refuses, at compile time, @p N options of the kind @p Kind when that is more than one,
 *        with the kind's message: the spelling of the one that holds them all.
 */
template<typename Kind, size_t N>
consteval void at_most_one() {
    if constexpr (damp::is_same_v<Kind, kind::InputLimits>) {
        static_assert(N <= 1, "One InputLimits bounds every input: InputLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::InputRateLimits>) {
        static_assert(N <= 1, "One InputRateLimits bounds every input's move: InputRateLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::DisturbanceLimits>) {
        static_assert(N <= 1, "One DisturbanceLimits bounds every disturbance state: DisturbanceLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OperatingPointLimits>) {
        static_assert(N <= 1, "One OperatingPointLimits bounds the operating point: OperatingPointLimits{.lower = {lo}, .upper = {hi}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OutputLimits>) {
        static_assert(N <= 1, "One OutputLimits lists every bounded output: OutputLimits{.outputs = {i, ...}, .lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::StateLimits>) {
        static_assert(N <= 1, "One StateLimits lists every bounded state: StateLimits{.states = {i, ...}, .lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Terminal>) {
        static_assert(N <= 1, "One terminal option: none or DareCost{} for the DARE cost, InvariantSet<N>{.target_margin = ...} for that cost and its set, or TerminalWeight{.Qy = ...} for the plain cost.");
    } else if constexpr (damp::is_same_v<Kind, kind::QPIterations>) {
        static_assert(N <= 1, "One QP budget: QPIterations{n}.");
    } else if constexpr (damp::is_same_v<Kind, kind::TrackedOutputs>) {
        static_assert(N <= 1, "One TrackedOutputs lists every output the target holds at r: TrackedOutputs{{i, ...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Disturbance>) {
        static_assert(N <= 1, "One disturbance model: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance{.Bd = ..., .Cd = ...}, a column per disturbance.");
    } else if constexpr (damp::is_same_v<Kind, kind::MeasuredDisturbance>) {
        static_assert(N <= 1, "One MeasuredDisturbance carries every measured input: MeasuredDisturbance{.Bd = Bd}, a column of Bd per input.");
    } else if constexpr (damp::is_same_v<Kind, kind::DerivativeFilter>) {
        static_assert(N <= 1, "One derivative filter: DerivativeFilter{.Tf = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::SetpointWeights>) {
        static_assert(N <= 1, "One SetpointWeights carries both weights: SetpointWeights{.b = ..., .c = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::AntiWindup>) {
        static_assert(N <= 1, "One AntiWindup carries the tracking time and the clamp on the law's memory: AntiWindup{.tracking_time = ..., .limits = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Harmonics>) {
        static_assert(N <= 1, "One Harmonics lists every resonance: Harmonics{{1, 5, 7}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::ParameterLimits>) {
        static_assert(N <= 1, "One ParameterLimits bounds every parameter: ParameterLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::InitialEstimate>) {
        static_assert(N <= 1, "One InitialEstimate gives every parameter its starting value: InitialEstimate{{theta1, ...}}.");
    } else {
        static_assert(N <= 1, "An option given twice: each kind of option is given at most once.");
    }
}

/** @brief @p Opt is of one of the kinds @p Kinds. */
template<typename Opt, typename... Kinds>
inline constexpr bool option_of_kinds = (OptionOf<Opt, Kinds> || ...);

/**
 * @brief The refusal of the option @p Given by a design that takes the kinds @p Kinds: does not
 *        compile, and its error names both
 *
 * The requirement that fails is option_of_kinds<Given, Kinds...>, so the error prints the option
 * given and then every kind the design takes, whole: g++ in the note after the error ("evaluates
 * to false"), clang in the error ("due to requirement"). The kinds print as types, which clang
 * does not shorten as it does a string. Three kinds are not named after their option types, so
 * a design that takes one says what they are.
 */
template<typename Given, typename... Kinds>
consteval void refuse_option() {
    constexpr bool kNamedApart = ((damp::is_same_v<Kinds, kind::Disturbance> || damp::is_same_v<Kinds, kind::Terminal> || damp::is_same_v<Kinds, kind::ArrivalCost>) || ...);
    if constexpr (sizeof...(Kinds) == 0) {
        static_assert(option_of_kinds<Given, Kinds...>, "This design takes no options: option_of_kinds<the option given> names no kind after it.");
    } else if constexpr (kNamedApart) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "An option of a type this design does not take: the options are recognized by type, and option_of_kinds<the option given, kind::...> names the kinds it takes. "
            "kind::Disturbance is InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance, kind::Terminal DareCost, InvariantSet or TerminalWeight, "
            "kind::ArrivalCost RecursiveArrival; every other kind is its option's name."
        );
    } else {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "An option of a type this design does not take: the options are recognized by type, and option_of_kinds<the option given, kind::...> names the kinds it takes."
        );
    }
}

/** @brief A type carried as a value, so that a fold over a call's options can pick the first of no kind of @p Set (unlisted_t). */
template<typename Set, typename T>
struct UnlistedPick {
    using type = T; ///< The type picked so far
};

/** @brief The left side when it is of no kind of @p Set, else the right: folded over the options onto void, the first such option. */
template<typename Set, typename L, typename R>
[[nodiscard]] constexpr auto operator|(UnlistedPick<Set, L> left, UnlistedPick<Set, R> right) {
    if constexpr (Set::template listed<L>) {
        return right;
    } else {
        return left;
    }
}

/** @brief The first of @p Opts of no kind @p Set lists, else void: the option a design's refusal names. */
template<typename Set, typename... Opts>
using unlisted_t = typename decltype((UnlistedPick<Set, damp::remove_cvref_t<Opts>>{} | ... | UnlistedPick<Set, void>{}))::type;

/**
 * @brief The kinds of option a design takes, each design's list in one place
 *        (`using fn_options = option_set<…>;`): check<Opts...>() refuses, at compile time, a
 *        number, an option of no listed kind and a kind given twice (at_most_one)
 *
 * The refusal of an option of no listed kind names the first such option and the kinds listed
 * (refuse_option): `option_of_kinds<DerivativeFilter<double>, kind::InputLimits, kind::Harmonics>`.
 * A kind the design refuses with a message of its own is not listed, and the design checks its
 * options only without it, so a misuse gives one error.
 */
template<typename... Kinds>
struct option_set {
    /** @brief How many kinds the design takes. */
    static constexpr size_t size = sizeof...(Kinds);

    /** @brief The design takes the kind @p Kind. */
    template<typename Kind>
    static constexpr bool takes = (damp::is_same_v<Kind, Kinds> || ...);

    /** @brief @p Opt is of a listed kind. */
    template<typename Opt>
    static constexpr bool listed = option_of_kinds<Opt, Kinds...>;

    /** @brief Every option is of a listed kind. */
    template<typename... Opts>
    static constexpr bool known = (listed<Opts> && ...);

    /** @brief No kind is given twice. */
    template<typename... Opts>
    static constexpr bool unique = ((option_count<Kinds, Opts...> <= 1) && ...);

    /** @brief The compile-time check of a call's options. */
    template<typename... Opts>
    static constexpr void check() {
        constexpr bool numbers = (damp::is_integral_v<damp::remove_cvref_t<Opts>> || ...);
        static_assert(!numbers, "A number is not an option: a QP's iteration budget is QPIterations{n}, and an MPC's terminal set's room InvariantSet<N>{...}.");
        if constexpr (!numbers && !known<Opts...>) {
            refuse_option<unlisted_t<option_set, Opts...>, Kinds...>();
        }
        (at_most_one<Kinds, option_count<Kinds, Opts...>>(), ...);
    }
};

} // namespace detail

} // namespace damp::design

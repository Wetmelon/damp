// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file options.hpp
 * @brief Recognizes a design's trailing options by their kind: at most one of each kind, in any
 *        order, each with its default when absent.
 *
 * A design call takes its model features as a trailing pack, `fn(sys, …, opts...)`. Each option
 * type is in damp::design, wherever else it is taken (InputDelay in discretize, StateLimits in a
 * law's limits), and names its kind, `using option_kind = design::kind::ActuatorLimits;`, a tag of
 * design::kind, and OptionOf<O, Kind> tests it. Each design lists the kinds it takes in one place,
 * `using fn_options = option_set<Kinds...>;` in its header's design::detail, and checks its call
 * against that list: option_set<Kinds...>::check<Opts...>() refuses at compile time an option of
 * no listed kind, the error naming the kinds listed, a kind given twice, with that kind's
 * message, two options of a group of kinds that exclude each other, listed as
 * `one_of<kind::A, kind::B>`, with the pair's message, and an option without another that it needs,
 * listed as `needs<kind::A, kind::B>`, with a message that says why and what to add.
 * tests/test_option_table.cpp pins the lists, and tools/option_table.py prints them as the option
 * matrices of docs/design_calls.md, a group's rows marked and what a kind needs under them. A kind
 * a design refuses with a message of its own (its spec or its rule given among
 * the options) is not listed: the design refuses it first and checks the rest only without it,
 * one error per misuse.
 *
 * The spec before the options (state_feedback's LQRCost, BrysonWeights, Poles, or Gain, observer's
 * KalmanNoise, ObserverPoles, or ObserverGain, mpc's MPCCost or BrysonWeights, and the lead-lag
 * designs', dob's, adrc's, and eso's specs) is recognized by its kind too: each design lists the kinds its spec's
 * slot takes, `using fn_spec = spec_set<Kinds...>;`, and spec_set<Kinds...>::check<Spec>() refuses
 * an argument of no listed kind there with a message naming them. Bare braces name no type, so
 * they reach the slot as Unspelled, the slot's default, and are refused the same way.
 *
 * option<Kind>(fallback, opts...) returns the option of that kind, or the fallback, with its own
 * type, so the sizes it carries (a count of listed outputs) are template arguments the design
 * reads; the<Kind>(opts...) returns one that is there, inside an `if constexpr` that tested it.
 *
 * @code
 * using fn_options = design::detail::option_set<design::kind::InputDelay>; // what fn takes
 *
 * template<typename... Opts>
 * constexpr auto fn(const Sys& sys, const Opts&... opts) {
 *     fn_options::check<Opts...>();
 *     const auto delay = design::detail::option<design::kind::InputDelay>(NoDelay{}, opts...);
 *     // delay is the InputDelay given, or the fallback without one
 * }
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"

namespace damp::design {

/**
 * @brief Names the kinds of trailing design option: the tag each option type gives as its
 *        option_kind. Each tag's comment starts with the option types of the kind, as a call spells
 *        them.
 */
namespace kind {

struct ActuatorLimits {};        ///< ActuatorLimits: bounds on the control command
struct ActuatorRateLimits {};    ///< ActuatorRateLimits: bounds on the command's rate
struct ActuatorCurve {};         ///< ActuatorCurve: what an actuator gives at each of its commands
struct DeadZone {};              ///< DeadZone: the commands around 0 at which an actuator does nothing
struct IntegralLimits {};        ///< IntegralLimits: bounds on the integral's share of the command
struct DisturbanceLimits {};     ///< DisturbanceLimits: bounds on the disturbance estimate
struct OptimumLimits {};         ///< OptimumLimits: bounds on an extremum-seeking controller's estimate of the optimum
struct IntegralAction {};        ///< IntegralAction: integral states on y_ref − y
struct TrackedOutputs {};        ///< TrackedOutputs: the outputs held at y_ref
struct Disturbance {};           ///< InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance: a model of an unmeasured disturbance
struct MeasuredDisturbance {};   ///< MeasuredDisturbance: a disturbance measured each tick
struct KalmanNoise {};           ///< KalmanNoise: a Kalman filter's process and measurement noise
struct ObserverPoles {};         ///< ObserverPoles or ObserverJordanPoles: a pole-placed filter's error poles
struct ObserverGain {};          ///< ObserverGain: a filter's gain, given
struct InputDelay {};            ///< InputDelay: input transport delay
struct OutputDelay {};           ///< OutputDelay: measurement transport delay
struct MeasurementFilter {};     ///< MeasurementFilter: the filter on the reading, part of the loop
struct Handover {};              ///< Handover: the fade of a law's command after track()
struct GainSpec {};              ///< LQRCost, Poles, JordanPoles, or Gain: design::state_feedback's spec, the argument after the plant (and Ts), never an option
struct MPCCost {};               ///< MPCCost: design::mpc's cost, the argument after the plant (and Ts), never an option
struct BrysonWeights {};         ///< BrysonWeights: design::state_feedback's or design::mpc's cost from tolerances, in the same place, never an option
struct ExplicitRange {};         ///< ExplicitRange: design::explicit_mpc's range of the parameter, the argument after the MPC design, never an option
struct DOBSpec {};               ///< DOBSpec: design::dob's Q filter, the argument after the plant (and Ts), never an option
struct LeadSpec {};              ///< LeadSpec: design::lead's spec, the argument after the plant (and Ts), never an option
struct LagSpec {};               ///< LagSpec: design::lag's spec, the argument after the plant (and Ts), never an option
struct LeadLagSpec {};           ///< LeadLagSpec: design::lead_lag's spec, the argument after the plant (and Ts), never an option
struct ADRCSpec {};              ///< ADRCSpec: design::adrc's spec, the argument after the plant and Ts, never an option
struct ESOSpec {};               ///< ESOSpec: design::eso's spec, the argument after the plant and Ts, never an option
struct OutputLimits {};          ///< OutputLimits: bounds on an MPC's outputs
struct StateLimits {};           ///< StateLimits: bounds on an MPC's or an MHE's states, or on the reference of an LQ law's state
struct CoupledLimits {};         ///< CoupledLimits: bounds on combinations of an MPC's inputs, moves, and outputs
struct Terminal {};              ///< DARECost, InvariantSet, or TerminalCost: an MPC's terminal cost or set (left out, the DARE cost)
struct IntegerInputs {};         ///< IntegerInputs: the inputs of an MPC that take integer values
struct HoldSteps {};             ///< HoldSteps: the periods an MPC holds each planned move
struct SwitchHysteresis {};      ///< SwitchHysteresis: how far past a boundary a table of MPC designs switches
struct DisturbancePreview {};    ///< DisturbancePreview: an MPC's tick takes its measured disturbance over the horizon
struct SlackWeight {};           ///< SlackWeight: the price of an MPC's soft limits
struct AllocationCost {};        ///< AllocationCost: which axis gives way first, and each actuator's share of the work, in a control allocation
struct QPIterations {};          ///< QPIterations: a QP's iteration limit per tick
struct Rule {};                  ///< SIMC, AMIGO, LoopShape, or PolePlacement: a PID's tuning rule, the argument after the model (and Ts), never an option
struct DerivativeFilter {};      ///< DerivativeFilter: a PID's derivative filter
struct SetpointWeights {};       ///< SetpointWeights: the weights on the setpoint beside a PID's integral or an LQ law's integrators
struct AntiWindup {};            ///< AntiWindup: the tracking time a law's integral unwinds over after a clamp
struct Harmonics {};             ///< Harmonics: a PR law's resonances at harmonics of its fundamental
struct RobustnessFilter {};      ///< BinomialFilter: a repetitive controller's robustness filter on its internal model
struct ArrivalCost {};           ///< RecursiveArrival: an MHE's arrival weight, propagated each tick
struct ParameterLimits {};       ///< ParameterLimits: the bounds an RLS or a parameter estimator keeps its parameters in
struct ParameterWalk {};         ///< ParameterWalk: how fast a parameter estimator's parameters may drift
struct InitialEstimate {};       ///< InitialEstimate: the estimate a recursive estimator starts from
struct InitialCovariance {};     ///< InitialCovariance: the error covariance a recursive Kalman filter or an MHE's arrival starts from
struct InnovationGate {};        ///< InnovationGate: the largest normalized innovation squared of a reading that a law's filter or an MHE takes
struct SigmaPoints {};           ///< SigmaPoints: where an unscented Kalman filter's sigma points lie, and their weights
struct InnovationDeadband {};    ///< InnovationDeadband: the size below which an InnovationDOB ignores an innovation
struct ComplementaryEstimate {}; ///< OrientationEstimate or ScalarEstimate: what a complementary filter estimates
struct ReferenceFrame {};        ///< ReferenceFrame: the navigation frame, NED or ENU, an orientation filter estimates in
struct FrequencyLimits {};       ///< FrequencyLimits: the frequency band a SOGI-FLL or a PLL tracks in
struct PLLInput {};              ///< ThreePhase, SinglePhase, or PositiveSequence: the signal a PLL locks to
struct InterpolatePosition {};   ///< InterpolatePosition: an EncoderTracker's position() returns its loop's sub-count estimate
struct OperatingPoint {};        ///< OperatingPoint: the point a model is linearized or trimmed about, a relay test oscillates about, or a design works about
struct JacobianStep {};          ///< JacobianStep: the relative step of a central-difference Jacobian
struct RestTolerance {};         ///< RestTolerance: the drift a linearization or a trim accepts as rest, and the output error it accepts as 0
struct FixedStates {};           ///< FixedStates: the states a trim holds at the point's values
struct FixedInputs {};           ///< FixedInputs: the inputs a trim holds at the point's values
struct StateDerivative {};       ///< StateDerivative: the ẋ a trim solves for in place of 0
struct LimitCycle {};            ///< LimitCycle: the half-periods a relay test discards and averages, and the spread it allows
struct Timeout {};               ///< Timeout: how long a relay test may run before it fails
struct DrivenReferences {};      ///< DrivenReferences: the references of an inner law that the outer command drives
struct InnerOutputs {};          ///< InnerOutputs: the plant outputs that the inner law of a closed inner loop reads
struct OuterOutputs {};          ///< OuterOutputs: the plant outputs that the outer law of a closed inner loop reads
struct InnerTicks {};            ///< InnerTicks: the inner loop's ticks per tick of the outer loop
struct Separation {};            ///< Separation: how many times faster than its outer loop a cascade's inner loop is, or the cascade is refused
struct LogStride {};             ///< LogStride: the integration steps per sample that a sampled simulation records
struct TickJitter {};            ///< TickJitter: how late the ticks of a sampled simulation fire
struct Require {};               ///< Require: the margins a law's loop must have on the plant it was designed on, or the design is refused
struct ArmPoseNoise {};          ///< ArmPoseNoise: design::serial_arm_pose's noise, the argument after the chain, never an option
struct LinkAttitude {};          ///< LinkAttitude: an attitude filter on one link of an arm-pose filter
struct LinkLevels {};            ///< LinkLevels: each link's accelerometer as a level in an arm-pose filter
struct IMUMounts {};             ///< IMUMounts: each IMU's orientation on its link in an arm-pose filter
struct StartBoundary {};         ///< StartBoundary: the state a planned move starts from, design::trajectory's first argument, never an option
struct EndBoundary {};           ///< EndBoundary: the state it ends in, its second one
struct CornerRadius {};          ///< CornerRadius: how far from a waypoint a move under limits may round its corner
struct Waypoints {};             ///< Waypoints: the points it passes between
struct VelocityLimit {};         ///< VelocityLimit: the velocity limit of a move
struct AccelerationLimit {};     ///< AccelerationLimit: its acceleration limit
struct DecelerationLimit {};     ///< DecelerationLimit: its acceleration limit where it slows down
struct JerkLimit {};             ///< JerkLimit: its jerk limit, which makes it an S-curve
struct SnapLimit {};             ///< SnapLimit: its snap limit, which smooths the S-curve further
struct Times {};                 ///< Times: when a planned move passes each of its points after the start
struct JointLimits {};           ///< JointLimits: the velocity and acceleration limits of each joint that moves a tool along a path
struct PathSpeeds {};            ///< PathSpeeds: the tool's speed at each end of its path

} // namespace kind

/**
 * @struct InitialEstimate
 * @brief Starts a recursive estimator from the estimate given, one entry per state or parameter.
 *
 * Write it as `InitialEstimate{1.25, -0.5}` or `InitialEstimate{{1.25, -0.5}}`, with a number
 * for one entry, `InitialEstimate{1.25}` or `InitialEstimate{.values = 1.25}`, or with a `ColVec` you
 * have, `InitialEstimate{x0}`. The count comes
 * from the list or the column, and the scalar from its first entry (`double` for an integer in a list). Left out, the
 * estimate starts from 0, or from the plant's point on a design about one. The runtime starts from
 * x̂₀, and its `reset()` returns to it. A count other than the design's states or parameters does
 * not compile, and an entry that is not finite is refused with `DesignStatus::invalid_parameter`.
 *
 * A filter built from its model takes it in its constructor: a `KalmanFilter`, an `ExtendedKalmanFilter`, an
 * `UnscentedKalmanFilter`, and a `FixedGainObserver`, one entry per state of the model. An entry that is not
 * finite does not compile there when constant-evaluated, and at run time the filter is not `valid()`.
 *
 * On a filter (a Kalman filter, an observer, an MHE, and the filter of an LQG, an LQGI, or an MPC)
 * the entries are the `x0` of the runtime's `reset(x0)`, in the same frame: absolute, as
 * `state_estimate()` reports it: the plant's states, then an InputDelay's delay states and an
 * OutputDelay's late readings. A Kalman filter or an observer with a disturbance model takes those
 * alone, d̂ then starting from 0, or those and then d̂₀; an MHE takes every state of its model, d̂
 * included, as its `reset(x0)` does. About an operating point x̂₀ stays where it is when
 * `set_operating_point(op)` moves the point, as the estimate and the limits do; without it the filter
 * starts from the point, wherever it is. A design that leaves it out costs its `Law` no code and no
 * memory.
 *
 * @tparam NP     The entries, one per state or parameter
 * @tparam T      The scalar, which the design converts to its own
 * @tparam Values What the entries are written as, a list or a `ColVec` (deduced)
 */
template<size_t NP = 1, typename T = double, typename Values = detail::ListField<NP, T>>
struct InitialEstimate {
    static constexpr size_t parameters = NP;   ///< Number of initial values
    using option_kind = kind::InitialEstimate; ///< Design option kind
    Values values{};                           ///< Starting estimate, one entry per state or parameter (default 0)
};

/** @brief InitialEstimate{1.25, -0.5}: NP from the list, the scalar from its first entry (double for an integer), as Poles{…}'s. */
template<typename P, typename... Rest>
    requires(damp::is_arithmetic_v<P> && (damp::is_arithmetic_v<Rest> && ...))
InitialEstimate(P, Rest...) -> InitialEstimate<1 + sizeof...(Rest), damp::conditional_t<damp::is_integral_v<P>, double, P>>;
/** @brief InitialEstimate{{1.25, -0.5}} and InitialEstimate{.values = {…}}: NP and the scalar from the braces. */
template<size_t NP, typename T>
InitialEstimate(T (&&)[NP]) -> InitialEstimate<NP, T>;
/** @brief InitialEstimate{x0}: NP and the scalar from a column in hand. */
template<MatrixLike V>
    requires(V::cols() == 1)
InitialEstimate(V) -> InitialEstimate<V::rows(), typename V::value_type, ColVec<V::rows(), typename V::value_type>>;

/**
 * @brief Stands for the type of a field left out, in an option or a cost whose template parameters are its fields' types.
 *
 * Deduction gives it, so a call that leaves `.Q` out, `IntegralAction{.integral_max = 0.004}`, never writes it.
 * A type that is named in full does: `IntegralAction<Unset, 0, double>`, and
 * `MPCCost<Unset, double>` for the default `.Qy`.
 *
 * Bare braces in a field whose type is its value's, and an `MPCCost`'s weight given after one left out,
 * reach the converting constructor, which does not compile and says what to write instead.
 */
struct Unset {
    /** @brief Constructs the value of a field left out. */
    constexpr Unset() = default;

    /** @brief Refuses at compile time a value whose type was not deduced, and says what to write. */
    template<typename U>
    constexpr Unset(const U& value) { // NOLINT(google-explicit-constructor): implicit, so bare braces reach the message
        static_cast<void>(value);
        static_assert(
            sizeof(U) == 0,
            "This field's type comes from its value, and bare braces carry none: write the weight as a scalar or a Matrix "
            "(80.0, diag(1.0, 2.0), Matrix<2, 2>{...}). On an MPCCost, write {} for a weight left out ahead of one given: "
            "MPCCost{.Qy = {}, .Rdu = 0.1}."
        );
    }
};

/** @brief Names the kind `Kind` as its own, which makes it an option of that kind: `using option_kind = Kind;`. */
template<typename O, typename Kind>
concept OptionOf = requires { typename damp::remove_cvref_t<O>::option_kind; } && damp::is_same_v<typename damp::remove_cvref_t<O>::option_kind, Kind>;

} // namespace damp::design

namespace damp::detail {

namespace kind = ::damp::design::kind; // the kinds, as a design names them

using design::OptionOf;

/** @brief @p O stands for its kind left out (Absent, `static constexpr bool leaves_out_kind = true;`): no check counts it as given. */
template<typename O>
inline constexpr bool leaves_out_kind = requires { requires damp::remove_cvref_t<O>::leaves_out_kind; };

/** @brief How many of @p Opts are of the kind @p Kind. */
template<typename Kind, typename... Opts>
inline constexpr size_t option_count = (size_t{0} + ... + (OptionOf<Opts, Kind> ? size_t{1} : size_t{0}));

/** @brief How many of @p Opts give an option of the kind @p Kind: those of it but one that stands for it left out (leaves_out_kind), which no group or filter check counts. */
template<typename Kind, typename... Opts>
inline constexpr size_t given_count = (size_t{0} + ... + ((OptionOf<Opts, Kind> && !leaves_out_kind<Opts>) ? size_t{1} : size_t{0}));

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
using option_t = decltype((OptionPick<Kind, damp::remove_cvref_t<Opts>>{} | ... | OptionPick<Kind, Default>{}))::type;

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

/** @brief None of @p Opts is a Require: what a design without a loop to check (no plant, or gains alone) takes. */
template<typename... Opts>
inline constexpr bool asks_no_margins = option_count<kind::Require, Opts...> == 0;

/** @brief None of @p Opts is a MeasurementFilter: what a design without a loop to put it in (no plant) takes. */
template<typename... Opts>
inline constexpr bool reads_unfiltered = option_count<kind::MeasurementFilter, Opts...> == 0;

/** @brief @p f called with no options left: the end of call_without's walk. */
template<typename Kind, typename F>
[[nodiscard]] constexpr auto call_without(const F& f) {
    return f();
}

/**
 * @brief @p f called with @p opts but those of the kind @p Kind, in their order: a design that reads
 *        that kind itself forwards the rest to the design it wraps.
 */
template<typename Kind, typename F, typename O, typename... Rest>
[[nodiscard]] constexpr auto call_without(const F& f, const O& first, const Rest&... rest) {
    if constexpr (OptionOf<O, Kind>) {
        static_cast<void>(first);
        return call_without<Kind>(f, rest...);
    } else {
        return call_without<Kind>([&f, &first](const auto&... kept) { return f(first, kept...); }, rest...);
    }
}

/** @brief @p Kind is a filter spec's: a KalmanNoise, ObserverPoles, or an ObserverGain. */
template<typename Kind>
inline constexpr bool filter_kind = damp::is_same_v<Kind, kind::KalmanNoise> || damp::is_same_v<Kind, kind::ObserverPoles> || damp::is_same_v<Kind, kind::ObserverGain>;

/**
 * @brief Refuses, at compile time, @p N options of the kind @p Kind when that is more than one,
 *        with the kind's message: the spelling of the one that holds them all.
 */
template<typename Kind, size_t N>
consteval void at_most_one() {
    if constexpr (damp::is_same_v<Kind, kind::ActuatorLimits>) {
        static_assert(N <= 1, "One ActuatorLimits bounds every input: ActuatorLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::ActuatorRateLimits>) {
        static_assert(N <= 1, "One ActuatorRateLimits bounds every input's move: ActuatorRateLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::IntegralLimits>) {
        static_assert(N <= 1, "One IntegralLimits bounds the integral's share of every input: IntegralLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::DisturbanceLimits>) {
        static_assert(N <= 1, "One DisturbanceLimits bounds every disturbance state: DisturbanceLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OptimumLimits>) {
        static_assert(N <= 1, "One OptimumLimits bounds the estimate of the optimum: OptimumLimits{.lower = lo, .upper = hi}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OutputLimits>) {
        static_assert(N <= 1, "One OutputLimits lists every bounded output: OutputLimits{.outputs = {i, ...}, .lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::StateLimits>) {
        static_assert(N <= 1, "One StateLimits lists every bounded state: StateLimits{.states = {i, ...}, .lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::CoupledLimits>) {
        static_assert(N <= 1, "One CoupledLimits holds every combination it limits, one per row: CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, -1.0}}, .upper = {a, b}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Terminal>) {
        static_assert(
            N <= 1,
            "One terminal option: none or DARECost{} for the DARE cost, InvariantSet<N>{.target_margin = ...} for that cost and its set, or "
            "TerminalCost{.Qy = ...} for the plain cost."
        );
    } else if constexpr (damp::is_same_v<Kind, kind::SlackWeight>) {
        static_assert(N <= 1, "One SlackWeight prices every soft limit: SlackWeight{1e6}.");
    } else if constexpr (damp::is_same_v<Kind, kind::AllocationCost>) {
        static_assert(N <= 1, "One AllocationCost weighs every axis and every actuator: AllocationCost{.Qy = ..., .Ru = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::QPIterations>) {
        static_assert(N <= 1, "One QP budget: QPIterations{n}.");
    } else if constexpr (damp::is_same_v<Kind, kind::IntegerInputs>) {
        static_assert(N <= 1, "One IntegerInputs lists every input that takes integer values: IntegerInputs{j, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::HoldSteps>) {
        static_assert(N <= 1, "One HoldSteps gives the periods every planned move is held: HoldSteps{1, 1, 2, 6}.");
    } else if constexpr (damp::is_same_v<Kind, kind::SwitchHysteresis>) {
        static_assert(N <= 1, "One SwitchHysteresis holds at every boundary of the table: SwitchHysteresis{.margin = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::DisturbancePreview>) {
        static_assert(N <= 1, "One DisturbancePreview covers every measured input: DisturbancePreview{}.");
    } else if constexpr (damp::is_same_v<Kind, kind::IntegralAction>) {
        static_assert(N <= 1, "One IntegralAction carries every integrator: IntegralAction{.Q = ..., .outputs = {i, ...}}, one integrated output per integrator.");
    } else if constexpr (damp::is_same_v<Kind, kind::TrackedOutputs>) {
        static_assert(N <= 1, "One TrackedOutputs lists every output the target holds at y_ref: TrackedOutputs{{i, ...}}.");
    } else if constexpr (filter_kind<Kind>) {
        static_assert(N <= 1, "One filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, or an ObserverGain for one given, not two.");
    } else if constexpr (damp::is_same_v<Kind, kind::Disturbance>) {
        static_assert(N <= 1, "One disturbance model: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance{.Bd = ..., .Cd = ...}, a column per disturbance.");
    } else if constexpr (damp::is_same_v<Kind, kind::MeasuredDisturbance>) {
        static_assert(N <= 1, "One MeasuredDisturbance carries every measured input: MeasuredDisturbance{.Bd = Bd}, a column of Bd per input.");
    } else if constexpr (damp::is_same_v<Kind, kind::DerivativeFilter>) {
        static_assert(N <= 1, "One derivative filter: DerivativeFilter{.Tf = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::SetpointWeights>) {
        static_assert(N <= 1, "One SetpointWeights carries both weights: SetpointWeights{.b = ..., .c = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::AntiWindup>) {
        static_assert(N <= 1, "One AntiWindup sets the tracking time: AntiWindup{.tracking_time = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Harmonics>) {
        static_assert(N <= 1, "One Harmonics lists every resonance: Harmonics{{1, 5, 7}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::ParameterLimits>) {
        static_assert(N <= 1, "One ParameterLimits bounds every parameter: ParameterLimits{.lower = {...}, .upper = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::ParameterWalk>) {
        static_assert(N <= 1, "One ParameterWalk gives every parameter its walk: ParameterWalk{.walk = {q1, ...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::InitialEstimate>) {
        static_assert(N <= 1, "One InitialEstimate gives every state or parameter its starting value: InitialEstimate{{x1, ...}}, or InitialEstimate{x0} from a ColVec.");
    } else if constexpr (damp::is_same_v<Kind, kind::InitialCovariance>) {
        static_assert(N <= 1, "One InitialCovariance gives the whole starting covariance: InitialCovariance{.P0 = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::InnovationGate>) {
        static_assert(N <= 1, "One InnovationGate is the filter's threshold: InnovationGate{.max_nis = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::SigmaPoints>) {
        static_assert(N <= 1, "One SigmaPoints carries the spread and both weights: SigmaPoints{.alpha = ..., .beta = ..., .kappa = ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OperatingPoint>) {
        static_assert(N <= 1, "One OperatingPoint holds the whole point: OperatingPoint{.x = {...}, .u = {...}, .y = {...}}.");
    } else if constexpr (damp::is_same_v<Kind, kind::FixedStates>) {
        static_assert(N <= 1, "One FixedStates lists every state held fixed: FixedStates{i, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::FixedInputs>) {
        static_assert(N <= 1, "One FixedInputs lists every input held fixed: FixedInputs{i, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::RestTolerance>) {
        static_assert(N <= 1, "One RestTolerance holds every tolerance: RestTolerance{.drift = {...}, .output = {...}}, one entry per state and one per output.");
    } else if constexpr (damp::is_same_v<Kind, kind::DrivenReferences>) {
        static_assert(N <= 1, "One DrivenReferences lists every inner reference the outer command drives: DrivenReferences{i, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::InnerOutputs>) {
        static_assert(N <= 1, "One InnerOutputs lists every plant output the inner law reads: InnerOutputs{i, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::OuterOutputs>) {
        static_assert(N <= 1, "One OuterOutputs lists every plant output the outer law reads: OuterOutputs{j, ...}.");
    } else if constexpr (damp::is_same_v<Kind, kind::Require>) {
        static_assert(N <= 1, "One Require holds every margin the loop must have: Require{.phase_margin = ..., .gain_margin_db = ..., .Ms = ...}.");
    } else {
        static_assert(N <= 1, "An option given twice: each kind of option is given at most once.");
    }
}

/**
 * @brief Kinds of option that exclude each other, an entry of a design's option_set: the design
 *        takes each, and a call gives at most one option of them
 *
 * `option_set<kind::ActuatorLimits, one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>>`
 * takes an ActuatorLimits and one filter spec. Its check refuses two of a group with the message of
 * the first two given, in the group's order (refuse_together), once no kind is given twice. A
 * group is a design's, not a kind's: kind::Disturbance is one way to hold y_ref in
 * design::state_feedback, beside an IntegralAction, and alone in
 * design::observer. tools/option_table.py marks a group's rows in the option matrices.
 */
template<typename... Kinds>
struct one_of {
    static_assert(sizeof...(Kinds) >= 2, "A group of options that exclude each other has two kinds or more: one_of<kind::A, kind::B, ...>.");
};

/** @brief A law's filter: one of its gain specs at most, the group design::state_feedback and design::mpc list, and what their options on a filter need. */
using one_filter = one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>;

/**
 * @brief A kind of option that needs others, an entry of a design's option_set: the design takes the
 *        kind @p Kind, and a call that gives an option of it gives one of each of @p Needed too
 *
 * `option_set<kind::InputDelay, one_filter, needs<kind::OutputDelay, one_filter>>` takes an
 * OutputDelay beside a filter spec: a kind after the first is needed itself, and a group (one_of)
 * any one of its kinds. The check refuses an option without one that it needs with the message of
 * the relation (refuse_unmet), once per call. As a group is, a need is a design's, not a kind's: a
 * DisturbanceLimits needs a disturbance model in design::kalman, and design::adrc, whose observer
 * always holds one, lists the kind alone. Two kinds may need each other, and a group may hold a
 * kind with its needs, `one_of<kind::A, needs<kind::B, kind::C>>`. tools/option_table.py
 * prints the needs under the option matrices, and the site's call builder offers an option once
 * what it needs is chosen.
 */
template<typename Kind, typename... Needed>
struct needs {
    static_assert(sizeof...(Needed) >= 1, "An option that needs others names them after its own kind: needs<kind::A, kind::B, one_of<kind::C, kind::D>>.");
};

/**
 * @brief Refuses, at compile time, an option of the kind @p A beside one of the kind @p B, two of a
 *        group (one_of), when @p Opts hold both, with the pair's message: what each does, and
 *        which to give.
 */
template<typename A, typename B, typename... Opts>
consteval void refuse_together() {
    constexpr bool kApart = given_count<A, Opts...> == 0 || given_count<B, Opts...> == 0;
    if constexpr (filter_kind<A> && filter_kind<B>) {
        static_assert(kApart, "One filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, or an ObserverGain for one given, not two.");
    } else if constexpr (damp::is_same_v<A, kind::Times> && damp::is_same_v<B, kind::VelocityLimit>) {
        static_assert(kApart, "design::trajectory takes limits, for the least time, or Times, and not both.");
    } else {
        static_assert(kApart, "Two options that exclude each other: a design takes one option of each group, one_of<kind::...> in its option_set.");
    }
}

template<typename Entry>
struct set_entry;

/**
 * @brief Refuses, at compile time, an option without one that it needs, @p Need the entry that says so
 *        (needs), when @p Opts leave it out, with the relation's message: why it is needed, and what to add.
 */
template<typename Need, typename... Opts>
consteval void refuse_unmet() {
    constexpr bool kMet = set_entry<Need>::template met<Opts...>;
    if constexpr (damp::is_same_v<Need, needs<kind::Disturbance, one_filter>>) {
        static_assert(kMet, "A disturbance model is estimated by the law's filter: give one among the options, a KalmanNoise, ObserverPoles, or an ObserverGain.");
    } else if constexpr (damp::is_same_v<Need, needs<kind::OutputDelay, one_filter>>) {
        static_assert(kMet, "An OutputDelay is a late reading: it needs a filter to carry it among the options, a KalmanNoise, ObserverPoles, or an ObserverGain.");
    } else if constexpr (damp::is_same_v<Need, needs<kind::InitialEstimate, one_filter>>) {
        static_assert(
            kMet,
            "InitialEstimate starts the law's filter: give one among the options, a KalmanNoise, ObserverPoles, or an ObserverGain. A law on the measured state "
            "estimates nothing."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::InnovationGate, kind::KalmanNoise>>) {
        static_assert(
            kMet,
            "InnovationGate compares a reading's innovation with the covariance that the noise gives it: give the law's filter a KalmanNoise among the options. "
            "ObserverPoles and an ObserverGain say nothing of the noise."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::DisturbanceLimits, kind::Disturbance>>) {
        static_assert(
            kMet,
            "DisturbanceLimits bounds a disturbance model's estimate d̂: give the model among the options, an InputDisturbance, OutputDisturbance, PlantDisturbance, "
            "or CustomDisturbance."
        );
    } else if constexpr (
        damp::is_same_v<Need, needs<kind::IntegralLimits, kind::IntegralAction>> || damp::is_same_v<Need, needs<kind::AntiWindup, kind::IntegralAction>>
        || damp::is_same_v<Need, needs<kind::SetpointWeights, kind::IntegralAction>>
    ) {
        static_assert(
            kMet,
            "IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators, and an LQ law has none without an IntegralAction: "
            "give IntegralAction{.Q = ...} beside them. An ActuatorLimits bounds the whole command."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::InnovationGate, kind::ArrivalCost>>) {
        static_assert(
            kMet,
            "InnovationGate leaves a reading out of an MHE's window, and the covariance of the estimate then grows past the steady-state one: give the RecursiveArrival "
            "that propagates it among the options."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::InitialCovariance, kind::ArrivalCost>>) {
        static_assert(
            kMet,
            "InitialCovariance starts an MHE's arrival covariance, which only a RecursiveArrival propagates: give design::RecursiveArrival{} beside it. Without one the "
            "steady-state covariance weights the arrival on every tick."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::DisturbancePreview, kind::MeasuredDisturbance>>) {
        static_assert(
            kMet,
            "DisturbancePreview lets a tick take the measured disturbance d over the horizon: give the design a MeasuredDisturbance{.Bd = Bd} beside it, which says where d enters."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::CornerRadius, kind::Waypoints, kind::VelocityLimit, kind::AccelerationLimit>>) {
        static_assert(
            kMet, "design::trajectory: a CornerRadius rounds the corners of a move through Waypoints under limits: give it those beside it. With Times the move is a spline, which has no corners."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::VelocityLimit, kind::AccelerationLimit>> || damp::is_same_v<Need, needs<kind::AccelerationLimit, kind::VelocityLimit>>) {
        static_assert(kMet, "design::trajectory takes a VelocityLimit and an AccelerationLimit together, or Times in place of both: one left out would be no limit at all.");
    } else if constexpr (
        damp::is_same_v<Need, needs<kind::DecelerationLimit, kind::VelocityLimit, kind::AccelerationLimit>>
        || damp::is_same_v<Need, needs<kind::JerkLimit, kind::VelocityLimit, kind::AccelerationLimit>>
    ) {
        static_assert(
            kMet, "design::trajectory: a DecelerationLimit or a JerkLimit needs a VelocityLimit and an AccelerationLimit beside it, as one left out would be no limit at all, and takes no Times."
        );
    } else if constexpr (damp::is_same_v<Need, needs<kind::SnapLimit, kind::JerkLimit>>) {
        static_assert(kMet, "design::trajectory: a SnapLimit needs a JerkLimit beside it, as one left out would be no limit at all.");
    } else {
        static_assert(
            set_entry<Need>::template met<Opts...>,
            "An option without one that it needs: needs<the option's kind, kind::...> names what to give beside it, one option of each, or of a one_of<...> any one."
        );
    }
}

/** @brief A call's options @p Opts, for a walk over a group's kinds: which are given, and the first two given together refused. */
template<typename... Opts>
struct GivenOptions {
    /** @brief An option of the kind @p Kind is given. */
    template<typename Kind>
    static constexpr bool has = given_count<Kind, Opts...> > 0;

    /** @brief Refuses the kind @p Kind, given, beside the first of @p Next, @p Rest that is. */
    template<typename Kind, typename Next, typename... Rest>
    static consteval void refuse_beside() {
        if constexpr (has<Next>) {
            refuse_together<Kind, Next, Opts...>();
        } else if constexpr (sizeof...(Rest) > 0) {
            refuse_beside<Kind, Rest...>();
        }
    }

    /** @brief Refuses the first two of the kinds @p Kind, @p Rest given, in that order: one error however many are. */
    template<typename Kind, typename... Rest>
    static consteval void refuse_first_two() {
        if constexpr (sizeof...(Rest) > 0) {
            if constexpr (has<Kind> && (has<Rest> || ...)) {
                refuse_beside<Kind, Rest...>();
            } else {
                refuse_first_two<Rest...>();
            }
        }
    }

    /** @brief Refuses the first of the entries @p Entry, @p Rest of a design's list given without what it needs: one error, as several may need the one left out. */
    template<typename Entry, typename... Rest>
    static consteval void refuse_first_unmet() {
        if constexpr (!set_entry<Entry>::template met<Opts...>) {
            set_entry<Entry>::template refuse<Opts...>();
        } else if constexpr (sizeof...(Rest) > 0) {
            refuse_first_unmet<Rest...>();
        }
    }
};

/** @brief An entry of an option_set, a kind: the kinds it stands for, itself, and its check, at most one option of it. */
template<typename Entry>
struct set_entry {
    using kind_type = Entry; ///< Its kind

    static constexpr size_t size = 1; ///< The kinds it stands for

    /** @brief It stands for the kind @p Kind. */
    template<typename Kind>
    static constexpr bool has = damp::is_same_v<Kind, Entry>;

    /** @brief @p Opt is of its kind. */
    template<typename Opt>
    static constexpr bool lists = OptionOf<Opt, Entry>;

    /** @brief Its kind is given once at most. */
    template<typename... Opts>
    static constexpr bool unique = option_count<Entry, Opts...> <= 1;

    /** @brief No two options of a group are given: a kind alone is in none. */
    template<typename... Opts>
    static constexpr bool apart = true;

    /** @brief An option of its kind is given. */
    template<typename... Opts>
    static constexpr bool given = given_count<Entry, Opts...> > 0;

    /** @brief Its option, given, has what it needs: a kind listed alone needs nothing. */
    template<typename... Opts>
    static constexpr bool met = true;

    /** @brief The kinds @p A and @p B exclude each other here: a kind alone excludes none. */
    template<typename A, typename B>
    static constexpr bool excludes = false;

    /** @brief The compile-time check of a call's options @p Opts: its kind at most once. */
    template<typename... Opts>
    static consteval void check() {
        at_most_one<Entry, option_count<Entry, Opts...>>();
    }
};

/** @brief A group (one_of): the kinds of its entries, each alone or with what it needs, each given once at most, and one of them at most. */
template<typename... Entries>
struct set_entry<one_of<Entries...>> {
    static constexpr size_t size = sizeof...(Entries); ///< The kinds it stands for

    /** @brief It stands for the kind @p Kind. */
    template<typename Kind>
    static constexpr bool has = (set_entry<Entries>::template has<Kind> || ...);

    /** @brief @p Opt is of one of its kinds. */
    template<typename Opt>
    static constexpr bool lists = (set_entry<Entries>::template lists<Opt> || ...);

    /** @brief Each of its kinds is given once at most. */
    template<typename... Opts>
    static constexpr bool unique = (set_entry<Entries>::template unique<Opts...> && ...);

    /** @brief One of its kinds is given at most. */
    template<typename... Opts>
    static constexpr bool apart = (size_t{0} + ... + (set_entry<Entries>::template given<Opts...> ? size_t{1} : size_t{0})) <= 1;

    /** @brief An option of one of its kinds is given. */
    template<typename... Opts>
    static constexpr bool given = (set_entry<Entries>::template given<Opts...> || ...);

    /** @brief Its option, given, has what it needs. */
    template<typename... Opts>
    static constexpr bool met = (set_entry<Entries>::template met<Opts...> && ...);

    /** @brief The kinds @p A and @p B, two of its kinds, exclude each other. */
    template<typename A, typename B>
    static constexpr bool excludes = !damp::is_same_v<A, B> && has<A> && has<B>;

    /** @brief The compile-time check of a call's options @p Opts: each kind at most once, then one kind at most, with the message of the first two given. */
    template<typename... Opts>
    static consteval void check() {
        (set_entry<Entries>::template check<Opts...>(), ...);
        if constexpr (unique<Opts...>) { // a kind given twice has its own message: one error per misuse
            GivenOptions<Opts...>::template refuse_first_two<typename set_entry<Entries>::kind_type...>();
        }
    }

    /** @brief Refuses its option given without what it needs. */
    template<typename... Opts>
    static consteval void refuse() {
        GivenOptions<Opts...>::template refuse_first_unmet<Entries...>();
    }
};

/** @brief A kind that needs others (needs): the kind, as one listed alone, and what is given beside it. */
template<typename Kind, typename... Needed>
struct set_entry<needs<Kind, Needed...>> : set_entry<Kind> {
    /** @brief No option of its kind is given, or one of each entry that it needs is too. */
    template<typename... Opts>
    static constexpr bool met = !set_entry<Kind>::template given<Opts...> || (set_entry<Needed>::template given<Opts...> && ...);

    /** @brief Refuses its option given without what it needs. */
    template<typename... Opts>
    static consteval void refuse() {
        refuse_unmet<needs<Kind, Needed...>, Opts...>();
    }
};

/** @brief A type that names a kind of design option (`using option_kind = …;`): what a call's trailing pack holds. */
template<typename O>
concept design_option = requires { typename damp::remove_cvref_t<O>::option_kind; };

/**
 * @brief The trailing arguments start with an option, or there are none: the overload of a design
 *        whose second argument may be either a model (a measurement h) or its first option.
 */
template<typename... Opts>
inline constexpr bool starts_with_option = true;

/** @brief The first trailing argument is an option. */
template<typename O, typename... Rest>
inline constexpr bool starts_with_option<O, Rest...> = design_option<O>;

/** @brief A call's arguments after its spec or its plant, @p Rest, start with its sample time, a number. */
template<typename... Rest>
inline constexpr bool gives_sample_time = false;

/** @brief The first of them is a number. */
template<typename First, typename... Rest>
inline constexpr bool gives_sample_time<First, Rest...> = damp::is_arithmetic_v<First>;

/**
 * @brief Refuses, at compile time, a call of a sampled design without its sample time.
 *
 * A design that has no form without `Ts` calls it in an overload that takes the call without one:
 * the compiler's "no matching function" would not say what is missing.
 *
 * @tparam T    The design's scalar or plant: the check waits for the call
 * @tparam Rest The call's arguments after its spec or its plant
 */
template<typename T, typename... Rest>
consteval void refuse_without_ts() {
    static_assert(
        gives_sample_time<Rest...>,
        "The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: "
        "design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...)."
    );
}

/** @brief @p Opt is of one of the kinds @p Kinds, an option_set's entries: a kind, alone or with what it needs (needs), or a group's kinds (one_of). */
template<typename Opt, typename... Kinds>
inline constexpr bool option_of_kinds = (set_entry<Kinds>::template lists<Opt> || ...);

/** @brief The kind @p O names (`using option_kind = …;`), else void: no option. */
template<typename O>
struct option_kind_of {
    using type = void; ///< No option
};

/** @brief An option's kind. */
template<typename O>
    requires requires { typename O::option_kind; }
struct option_kind_of<O> {
    using type = O::option_kind; ///< The kind it names
};

/**
 * @brief The refusal of an option @p Given of one of the library's kinds by a design that takes
 *        the kinds @p Kinds, with a message that names the option's type and the designs that take
 *        it, or where the call takes it instead
 * @return Whether @p Given is of a library kind (refused here), else false: refuse_option's general message
 */
template<typename Given, typename... Kinds>
consteval bool refuse_known_option() {
    using K = option_kind_of<Given>::type;
    if constexpr (damp::is_same_v<K, kind::ActuatorLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ActuatorLimits bounds a law's command: an option of design::state_feedback, mpc, nmpc, pid, smith_predictor, pr, lead_lag, smc, stsmc, adrc, esc, "
            "relay_test, series, augment, feedforward, actuator_map, and control_allocation, not of this design; a repetitive controller runs under design::augment's, "
            "and a PLL's frequency is bounded by FrequencyLimits (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ActuatorRateLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ActuatorRateLimits bounds a law's move: an option of design::state_feedback, mpc, nmpc, pid, smith_predictor, pr, lead_lag, smc, stsmc, adrc, series, augment, feedforward, and actuator_map, not of this design; "
            "a repetitive controller runs under design::augment's (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::DisturbanceLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "DisturbanceLimits bounds a disturbance estimate: an option of design::state_feedback, mpc, kalman, observer, mhe, and parameter_estimator with a disturbance model, and "
            "of design::adrc, dob, and innovation_dob, not of this design; clamp an ESO's where you use it, disturbance_estimate() "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::OptimumLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "OptimumLimits bounds an extremum-seeking law's estimate of the optimum: an option of design::esc, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Handover>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "Handover fades a law's first command after track(): an option of design::state_feedback, adrc, pid, smith_predictor, pr, and the lead-lag designs, not of "
            "this design. A super-twisting law's integral holds all of the input tracked, an ActuatorRateLimits ramps an SMC's command from it, and a "
            "composite hands over with its law's Handover (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::IntegralAction>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "IntegralAction makes an LQ law an LQI or LQGI: an option of design::state_feedback, not of this design. An MPC holds y_ref without offset through "
            "a disturbance model and a filter: InputDisturbance{.walk = ...} and KalmanNoise{.Q = ..., .R = ...} "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::TrackedOutputs>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "TrackedOutputs lists the outputs held at y_ref: an option of design::state_feedback, mpc, output_inverse, and trim, not of this design. On "
            "design::close_loop, the plant outputs the inner law reads are InnerOutputs{i, ...} "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Disturbance>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "A disturbance model (InputDisturbance, OutputDisturbance, PlantDisturbance, CustomDisturbance) is an option of design::state_feedback, mpc, "
            "observer, kalman, mhe, and parameter_estimator, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::MeasuredDisturbance>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "MeasuredDisturbance is an option of design::state_feedback, adrc, mpc, observer, kalman, and mhe, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::KalmanNoise> || damp::is_same_v<K, kind::ObserverPoles> || damp::is_same_v<K, kind::ObserverGain>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "KalmanNoise, ObserverPoles and ObserverGain give an LQ law or an MPC its filter: options of design::state_feedback and mpc, not of this design. A "
            "filter's own design takes its noise, poles or gain in the spec's slot: design::observer(plant, kTs, spec) "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InputDelay>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InputDelay is an option of design::state_feedback, adrc, mpc, observer, kalman, mhe, state_feedforward, output_inverse, close_loop, pid, lead, lag, "
            "lead_lag, and loop_margins, and of the sampled simulations, not of this design. Another SISO law's dead time is its model's, or a Smith predictor's: "
            "design::smith_predictor(model, kTs, InputDelay<N>{L}, rule) (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::OutputDelay>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "OutputDelay is carried by a filter: an option of design::observer, kalman, mhe, adrc, close_loop, and loop_margins, and of design::state_feedback and "
            "mpc with a filter, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::MeasurementFilter>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "MeasurementFilter puts the filter on the reading in the loop a law is tuned on: an option of design::pid, lead, lag, lead_lag, smith_predictor, and "
            "loop_margins, not of this design. An estimator reads the raw reading, ahead of a filter that the firmware runs, and a design on a StateSpace takes a "
            "continuous filter in its plant, series(plant, filter); loop_margins(plant, res, MeasurementFilter{...}) measures an ADRC behind one "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Require>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "Require checks the margins of a law's loop on the plant it is designed on: an option of design::state_feedback, mpc, pid, smith_predictor, lead, lag, "
            "lead_lag, and adrc, not of this design. Give it to a composite's own law, and where design::series puts a filter in that loop, give the law's design "
            "MeasurementFilter{filter} beside it (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::OutputLimits> || damp::is_same_v<K, kind::Terminal>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "OutputLimits and a terminal option (DARECost, InvariantSet, TerminalCost) are options of design::mpc, not of this design; an LQ law bounds its "
            "states with an ActionGovernor (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::IntegerInputs>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "IntegerInputs lists the inputs that take integer values: an option of design::mpc, whose QP plans on the integers, not of this design. Round another "
            "law's command where it is applied, and record what went out with back_calculate "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::CoupledLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "CoupledLimits limits combinations of an MPC's inputs, moves, and outputs: an option of design::mpc, whose QP holds them, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::SlackWeight>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "SlackWeight prices the soft limits of an MPC: an option of design::mpc, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::HoldSteps>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "HoldSteps gives the periods an MPC's plan holds each move: an option of design::mpc, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::SwitchHysteresis>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "SwitchHysteresis says how far past a boundary a table of MPC designs switches: an option of design::schedule, after the design function, not of this "
            "design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::DisturbancePreview>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "DisturbancePreview lets an MPC's tick take the measured disturbance over its horizon: an option of design::mpc, not of this design, which plans over none "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::StateLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "StateLimits bounds a state of the model: an option of design::state_feedback, mpc, nmpc, and mhe, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::QPIterations>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "QPIterations is an option of design::mpc, nmpc, mhe, and control_allocation, the designs that solve a QP, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::AllocationCost>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "AllocationCost is an option of design::control_allocation, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::DerivativeFilter>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "DerivativeFilter is an option of design::pid and smith_predictor, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::SetpointWeights>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "SetpointWeights is an option of design::pid, smith_predictor, foc, and state_feedback with an IntegralAction, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::IntegralLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "IntegralLimits bounds the integral's share of the command: an option of design::pid, smith_predictor, pr, and state_feedback with an IntegralAction, and of their laws' set_limits, not of this call "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::AntiWindup>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "AntiWindup is an option of design::pid, smith_predictor, pr, and state_feedback with an IntegralAction, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::RobustnessFilter>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "BinomialFilter is an option of design::repetitive, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Harmonics>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "Harmonics is an option of design::pr, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ArrivalCost>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "RecursiveArrival is an option of design::mhe, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ParameterLimits>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ParameterLimits is an option of design::rls, first_order_plant_estimator, and parameter_estimator, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ParameterWalk>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ParameterWalk is an option of design::parameter_estimator, not of this design: a disturbance model has its own .walk "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InitialEstimate>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InitialEstimate is an option of design::kalman, observer, mhe, adrc, rls, first_order_plant_estimator, parameter_estimator, and encoder_tracker, of state_feedback and "
            "mpc with a filter, and of a KalmanFilter, an ExtendedKalmanFilter, an UnscentedKalmanFilter, and a FixedGainObserver built from a model, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InnovationGate>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InnovationGate is an option of state_feedback and mpc with a KalmanNoise, and of mhe with a RecursiveArrival, not of this design; a filter alone takes it with the reading, update(y, gate) "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InitialCovariance>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InitialCovariance is an option of design::kalman and of design::observer with a KalmanNoise, the covariance the recursive KalmanFilter starts "
            "from, of design::mhe with a RecursiveArrival, of design::parameter_estimator, and of a KalmanFilter, an ExtendedKalmanFilter, an UnscentedKalmanFilter, and an ErrorStateKalmanFilter built from a model or a noise, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::SigmaPoints>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "SigmaPoints is an option of an UnscentedKalmanFilter, the only filter that draws sigma points, not of this one "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InnovationDeadband>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InnovationDeadband is an option of design::innovation_dob, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::InterpolatePosition>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "InterpolatePosition is an option of design::encoder_tracker, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::OperatingPoint>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "OperatingPoint is an option of design::linearize, trim, relay_test, state_feedback, mpc, nmpc, pid, lead, lag, lead_lag, pr, smc, stsmc, adrc, smith_predictor, observer, kalman, mhe, "
            "state_feedforward and output_inverse, and of the sampled simulations, not of this design: a composite works about its law's point, "
            "and elsewhere the model is in deviations from its point, and so is the law "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::JacobianStep>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "JacobianStep is an option of design::linearize and trim, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::RestTolerance>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "RestTolerance is an option of design::linearize, trim, and nmpc, not of this design: a design on a linearization reads the tolerance linearize was given, "
            "design::fn(design::linearize(f, h, OperatingPoint{...}, RestTolerance{...}), kTs, ...) (option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::FixedStates> || damp::is_same_v<K, kind::FixedInputs> || damp::is_same_v<K, kind::StateDerivative>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "FixedStates, FixedInputs and StateDerivative are options of design::trim, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::LimitCycle> || damp::is_same_v<K, kind::Timeout>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "LimitCycle and Timeout are options of design::relay_test, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (
        damp::is_same_v<K, kind::DrivenReferences> || damp::is_same_v<K, kind::InnerOutputs> || damp::is_same_v<K, kind::OuterOutputs>
        || damp::is_same_v<K, kind::InnerTicks>
    ) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "DrivenReferences, InnerOutputs, OuterOutputs, and InnerTicks are options of design::close_loop, and the first and the last of design::cascade, not of "
            "this design: they say what the closed inner loop is to the outer design, which takes the model close_loop returns as its plant "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Separation>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "Separation is an option of design::cascade, which holds both loops, not of this design: design::cascade(outer, close_loop(plant, inner), Separation{5}) "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::LinkAttitude> || damp::is_same_v<K, kind::LinkLevels> || damp::is_same_v<K, kind::IMUMounts>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "LinkAttitude, LinkLevels, and IMUMounts are options of design::serial_arm_pose, not of this design "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (
        damp::is_same_v<K, kind::StartBoundary> || damp::is_same_v<K, kind::EndBoundary> || damp::is_same_v<K, kind::Waypoints> || damp::is_same_v<K, kind::CornerRadius>
        || damp::is_same_v<K, kind::SnapLimit> || damp::is_same_v<K, kind::Times>
    ) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "Waypoints, CornerRadius, SnapLimit, and Times are options of design::trajectory, not of this design, and a StartBoundary and an EndBoundary are its "
            "first two arguments: design::trajectory(StartBoundary{...}, EndBoundary{...}, opts...) "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (
        damp::is_same_v<K, kind::VelocityLimit> || damp::is_same_v<K, kind::AccelerationLimit> || damp::is_same_v<K, kind::DecelerationLimit>
        || damp::is_same_v<K, kind::JerkLimit>
    ) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "VelocityLimit, AccelerationLimit, DecelerationLimit, and JerkLimit are options of design::trajectory, of design::cartesian_move, whose tool they limit, and of "
            "a JerkLimitedAxis, not of this design. The joints of a path take JointLimits{.velocity = {...}, .acceleration = {...}} "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::JointLimits> || damp::is_same_v<K, kind::PathSpeeds>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "JointLimits is an option of design::cartesian_move and design::topp, and PathSpeeds of design::topp, not of this design: they are for a tool's path through "
            "your inverse kinematics. design::trajectory limits an axis with VelocityLimit and AccelerationLimit "
            "(option_of_kinds<the option given, kind::...> names the kinds it takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ArmPoseNoise>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ArmPoseNoise is design::serial_arm_pose's noise, the argument after the chain, never an option: "
            "design::serial_arm_pose(chain, ArmPoseNoise{...}, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::GainSpec>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "LQRCost, Poles and Gain are design::state_feedback's spec, the argument after the plant and its Ts, never an option: "
            "design::state_feedback(plant, kTs, spec, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::MPCCost>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "MPCCost is design::mpc's cost, the argument after the plant and its Ts, never an option: design::mpc<NP, NC>(plant, kTs, MPCCost{...}, opts...) "
            "(option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::BrysonWeights>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "BrysonWeights is the cost of design::state_feedback and design::mpc, the argument after the plant and its Ts, never an option: "
            "design::state_feedback(plant, kTs, BrysonWeights{...}, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::DOBSpec>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "DOBSpec is design::dob's spec, the argument after the plant and its Ts, never an option: design::dob(plant, kTs, spec, opts...) "
            "(option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::LeadSpec> || damp::is_same_v<K, kind::LagSpec> || damp::is_same_v<K, kind::LeadLagSpec>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "LeadSpec, LagSpec and LeadLagSpec are the lead-lag designs' specs, the argument after the plant and its Ts, or before Ts without a plant, never an "
            "option: design::lead(plant, kTs, LeadSpec{...}, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::ADRCSpec> || damp::is_same_v<K, kind::ESOSpec>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "ADRCSpec and ESOSpec are design::adrc's and design::eso's specs, the argument after the plant and its Ts, or before Ts without a plant, never an "
            "option: design::adrc(plant, kTs, ADRCSpec{...}, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, kind::Rule>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "SIMC, AMIGO, LoopShape and PolePlacement are a PID's rule, the argument after the model and its Ts, never an option: "
            "design::pid(model, kTs, rule, opts...) (option_of_kinds<the option given, kind::...> names the kinds this design takes)."
        );
    } else if constexpr (damp::is_same_v<K, void>) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "An argument after the design's own that is no option: each option type names its kind (using option_kind = design::kind::...;), and "
            "option_of_kinds<the argument given, kind::...> names the kinds this design takes."
        );
    } else {
        return false;
    }
    return true;
}

/**
 * @brief The refusal of the option @p Given by a design that takes the kinds `Kinds`: does not
 *        compile, and its error names both
 *
 * The requirement that fails is option_of_kinds<Given, Kinds...>, so the error prints the option
 * given and then every kind the design takes, whole: g++ in the note after the error ("evaluates
 * to false"), clang in the error ("due to requirement"). The kinds print as types, which clang
 * does not shorten as it does a string. The message names the option given, by its type, and the
 * designs that take it (refuse_known_option); C++20 takes only a literal there, so the kinds this
 * design takes are the note's. An option of a kind of its own, or no option, gets the general
 * message; three kinds are not named after their option types, so a design that takes one says
 * what they are.
 */
template<typename Given, typename... Kinds>
consteval void refuse_option() {
    constexpr bool kNamedApart = (set_entry<Kinds>::template has<kind::Disturbance> || ...) || (set_entry<Kinds>::template has<kind::Terminal> || ...)
                              || (set_entry<Kinds>::template has<kind::ArrivalCost> || ...);
    if constexpr (refuse_known_option<Given, Kinds...>()) {
        // the option's own message, given
    } else if constexpr (sizeof...(Kinds) == 0) {
        static_assert(option_of_kinds<Given, Kinds...>, "This design takes no options: option_of_kinds<the option given> names no kind after it.");
    } else if constexpr (kNamedApart) {
        static_assert(
            option_of_kinds<Given, Kinds...>,
            "An option of a type this design does not take: the options are recognized by type, and option_of_kinds<the option given, kind::...> names the kinds it takes. "
            "kind::Disturbance is InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance, kind::Terminal DARECost, InvariantSet or TerminalCost, "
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
using unlisted_t = decltype((UnlistedPick<Set, damp::remove_cvref_t<Opts>>{} | ... | UnlistedPick<Set, void>{}))::type;

/**
 * @brief The kinds of option a design takes, each design's list in one place
 *        (`using fn_options = option_set<…>;`): check<Opts...>() refuses, at compile time, a
 *        number, an option of no listed kind, a kind given twice (at_most_one), two options of
 *        a group (one_of, refuse_together), and an option without one that it needs (needs, refuse_unmet)
 *
 * An entry is a kind, a kind and what it needs, `needs<kind::A, kind::B>`, or a group of kinds that
 * exclude each other, `one_of<kind::A, kind::B>`: the design takes each of the group's kinds, one at
 * most in a call. takes, listed, known, and unique read the kinds of all three alike, apart and
 * excludes read the groups, and met the needs.
 *
 * The refusal of an option of no listed kind names the first such option and the entries listed
 * (refuse_option): `option_of_kinds<DerivativeFilter<double>, kind::ActuatorLimits, kind::Harmonics>`.
 * A kind the design refuses with a message of its own is not listed, and the design checks its
 * options only without it, so a misuse gives one error.
 */
template<typename... Kinds>
struct option_set {
    /** @brief How many kinds the design takes, a group's each. */
    static constexpr size_t size = (size_t{0} + ... + set_entry<Kinds>::size);

    /** @brief The design takes the kind @p Kind, alone or in a group. */
    template<typename Kind>
    static constexpr bool takes = (set_entry<Kinds>::template has<Kind> || ...);

    /** @brief The kinds @p A and @p B are in one group: a call gives one of them at most. */
    template<typename A, typename B>
    static constexpr bool excludes = (set_entry<Kinds>::template excludes<A, B> || ...);

    /** @brief @p Opt is of a listed kind. */
    template<typename Opt>
    static constexpr bool listed = option_of_kinds<Opt, Kinds...>;

    /** @brief Every option is of a listed kind. */
    template<typename... Opts>
    static constexpr bool known = (listed<Opts> && ...);

    /** @brief No kind is given twice. */
    template<typename... Opts>
    static constexpr bool unique = (set_entry<Kinds>::template unique<Opts...> && ...);

    /** @brief No two options of one group are given. */
    template<typename... Opts>
    static constexpr bool apart = (set_entry<Kinds>::template apart<Opts...> && ...);

    /** @brief Every option is given with what it needs. A design that goes on past its check asks it first: one error per misuse. */
    template<typename... Opts>
    static constexpr bool met = (set_entry<Kinds>::template met<Opts...> && ...);

    /** @brief No option is a number (a count, a bool): a number goes in an option's field. */
    template<typename... Opts>
    static constexpr bool numberless = !(damp::is_integral_v<damp::remove_cvref_t<Opts>> || ...);

    /** @brief The compile-time check of a call's options. */
    template<typename... Opts>
    static constexpr void check() {
        static_assert(numberless<Opts...>, "A number is not an option: a QP's iteration budget is QPIterations{n}, and an MPC's terminal set's room InvariantSet<N>{...}.");
        if constexpr (numberless<Opts...> && !known<Opts...>) {
            refuse_option<unlisted_t<option_set, Opts...>, Kinds...>();
        }
        (set_entry<Kinds>::template check<Opts...>(), ...);
        if constexpr (apart<Opts...> && !met<Opts...>) { // of two that exclude each other, one goes, and what it needs with it
            GivenOptions<Opts...>::template refuse_first_unmet<Kinds...>();
        }
    }
};

} // namespace damp::detail

namespace damp::design::detail {

// A design reads its options with these, and a law's set_limits its own.
using ::damp::detail::asks_no_margins;
using ::damp::detail::at_most_one;
using ::damp::detail::call_without;
using ::damp::detail::copy_listed;
using ::damp::detail::design_option;
using ::damp::detail::filter_kind;
using ::damp::detail::given_count;
using ::damp::detail::gives_sample_time;
using ::damp::detail::indices_valid;
using ::damp::detail::leaves_out_kind;
using ::damp::detail::listed_by;
using ::damp::detail::needs;
using ::damp::detail::one_filter;
using ::damp::detail::one_of;
using ::damp::detail::option;
using ::damp::detail::option_count;
using ::damp::detail::option_kind_of;
using ::damp::detail::option_of_kinds;
using ::damp::detail::option_set;
using ::damp::detail::option_t;
using ::damp::detail::reads_unfiltered;
using ::damp::detail::refuse_without_ts;
using ::damp::detail::starts_with_option;
using ::damp::detail::the;
using ::damp::detail::unlisted_t;

/**
 * @brief What a spec's slot holds when the call gives it bare braces: a type of no kind, the
 *        slot's default, which spec_set refuses with the slot's message
 *
 * Its fields take any value under the names the specs' fields have, in their order (LQRCost's Q,
 * R, N, Gain's K, ObserverGain's M, MPCCost's Qy, Rdu, and Ru, the tolerances of BrysonWeights, the lead-lag specs' phase_boost, crossover,
 * dc_gain_boost, and margin_factor, DOBSpec's bandwidth, ESOSpec's bandwidth and b0, ADRCSpec's
 * observer_bandwidth between them, ArmPoseNoise's seven),
 * each a value, a list, or a matrix literal in braces (AnyField), so designated braces of any spec,
 * and plain braces of up to 26 entries (a list of poles, in one pair of braces or two), reach that
 * refusal rather than "no matching function". It is never designed with.
 */
struct Unspelled {
    AnyField Q{};                  ///< LQRCost's and KalmanNoise's
    AnyField R{};                  ///< LQRCost's and KalmanNoise's
    AnyField N{};                  ///< LQRCost's
    AnyField K{};                  ///< Gain's
    AnyField M{};                  ///< ObserverGain's
    AnyField Qy{};                 ///< MPCCost's
    AnyField Rdu{};                ///< MPCCost's
    AnyField Ru{};                 ///< MPCCost's
    AnyField x_max{};              ///< BrysonWeights'
    AnyField y_max{};              ///< BrysonWeights'
    AnyField u_max{};              ///< BrysonWeights'
    AnyField du_max{};             ///< BrysonWeights'
    AnyField phase_boost{};        ///< LeadSpec's and LeadLagSpec's
    AnyField crossover{};          ///< LeadSpec's, LagSpec's, and LeadLagSpec's
    AnyField dc_gain_boost{};      ///< LagSpec's and LeadLagSpec's
    AnyField margin_factor{};      ///< LagSpec's and LeadLagSpec's
    AnyField bandwidth{};          ///< DOBSpec's, ADRCSpec's, and ESOSpec's
    AnyField observer_bandwidth{}; ///< ADRCSpec's
    AnyField b0{};                 ///< ADRCSpec's and ESOSpec's
    AnyField angle_walk{};         ///< ArmPoseNoise's
    AnyField length_walk{};        ///< ArmPoseNoise's
    AnyField initial_angle_std{};  ///< ArmPoseNoise's
    AnyField initial_length_std{}; ///< ArmPoseNoise's
    AnyField angle_std{};          ///< ArmPoseNoise's
    AnyField length_std{};         ///< ArmPoseNoise's
    AnyField position_std{};       ///< ArmPoseNoise's
};

/**
 * @brief The kinds a design takes in its spec's slot, the argument after the plant (and Ts), each
 *        design's list in one place (`using fn_spec = spec_set<…>;`): check<Spec>() refuses, at
 *        compile time, an argument of no listed kind there, bare braces (Unspelled) included
 *
 * The requirement that fails is option_of_kinds<Spec, Kinds...>, so the error prints the type
 * given, Unspelled for bare braces, and the kinds the slot takes; the message is the slot's, and
 * names their types and how to spell them. A spec spelled out carries its kind, so a slot of
 * several kinds needs no default, and a reader of the call sees which it is.
 */
template<typename... Kinds>
struct spec_set {
    /** @brief @p Spec is of a kind the slot takes. */
    template<typename Spec>
    static constexpr bool takes = option_of_kinds<Spec, Kinds...>;

    /** @brief The compile-time check of the argument in the slot. @return It is of a listed kind */
    template<typename Spec>
    static consteval bool check() {
        if constexpr (damp::is_same_v<spec_set, spec_set<kind::GainSpec, kind::BrysonWeights>>) {
            static_assert(
                takes<Spec>,
                "design::state_feedback's spec, after the plant (and Ts), names its type: LQRCost{.Q = ..., .R = ...} for the LQ gain "
                "(BrysonWeights{.x_max = {...}, .u_max = {...}} with its weights from tolerances), "
                "Poles{p, ...} for a gain placed there (JordanPoles{.blocks = {...}} with its structure), or Gain{.K = ...} for a gain given; a filter's "
                "KalmanNoise, ObserverPoles or ObserverGain goes among the options after it. "
                "Bare braces name none (option_of_kinds<the argument given, kind::...>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>>) {
            static_assert(
                takes<Spec>,
                "design::observer's spec, after the plant (and Ts), names its type: KalmanNoise{.Q = ..., .R = ...} for the steady-state Kalman gain, "
                "ObserverPoles{p, ...} for a gain placed there (ObserverJordanPoles{.blocks = {...}} with its structure), or ObserverGain{.M = ...} for a gain "
                "given. Bare braces name none (option_of_kinds<the argument given, kind::...>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::KalmanNoise>>) {
            static_assert(
                takes<Spec>,
                "The noise, after the plant (and Ts), names its type: design::kalman(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...), "
                "design::mhe<NH>(plant, kTs, KalmanNoise{...}, opts...), design::parameter_estimator(model, nominal, kTs, KalmanNoise{...}, opts...). Bare braces name none (option_of_kinds<the argument given, kind::KalmanNoise>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::MPCCost, kind::BrysonWeights>>) {
            static_assert(
                takes<Spec>,
                "design::mpc's cost, after the plant (and Ts), names its type: MPCCost{.Qy = ..., .Rdu = ...}, or MPCCost{} for its defaults "
                "(BrysonWeights{.y_max = {...}, .du_max = {...}} with its weights from tolerances). "
                "Bare braces name none (option_of_kinds<the argument given, kind::...>)."
            );
        } else if constexpr (
            damp::is_same_v<spec_set, spec_set<kind::LeadSpec>> || damp::is_same_v<spec_set, spec_set<kind::LagSpec>>
            || damp::is_same_v<spec_set, spec_set<kind::LeadLagSpec>>
        ) {
            static_assert(
                takes<Spec>,
                "A lead-lag design's spec, after the plant (and Ts), names its type: design::lead(plant, kTs, LeadSpec{.phase_boost = ..., .crossover = ...}), "
                "lag(plant, kTs, LagSpec{.crossover = ..., .dc_gain_boost = ...}), "
                "lead_lag(plant, kTs, LeadLagSpec{...}). Bare braces name none (option_of_kinds<the argument given, kind::...>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::ADRCSpec>> || damp::is_same_v<spec_set, spec_set<kind::ESOSpec>>) {
            static_assert(
                takes<Spec>,
                "The spec, after the plant and Ts, names its type: design::adrc(plant, kTs, ADRCSpec{.bandwidth = ..., .observer_bandwidth = ...}), design::eso(plant, kTs, ESOSpec{.bandwidth = ...}), "
                "b0 left out for the plant's. Bare braces name none (option_of_kinds<the argument given, kind::...>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::DOBSpec>>) {
            static_assert(
                takes<Spec>,
                "design::dob's Q filter, after the plant (and Ts), names its type: DOBSpec{.bandwidth = ...}. "
                "Bare braces name none (option_of_kinds<the argument given, kind::DOBSpec>)."
            );
        } else if constexpr (damp::is_same_v<spec_set, spec_set<kind::ArmPoseNoise>>) {
            static_assert(
                takes<Spec>,
                "design::serial_arm_pose's noise, after the chain, names its type: ArmPoseNoise{.angle_walk = ..., .angle_std = ...}. "
                "Bare braces name none (option_of_kinds<the argument given, kind::ArmPoseNoise>)."
            );
        } else {
            static_assert(takes<Spec>, "The spec after the plant (and Ts) names its type, one of the kinds its slot takes: option_of_kinds<the argument given, kind::...>.");
        }
        return takes<Spec>;
    }
};

} // namespace damp::design::detail

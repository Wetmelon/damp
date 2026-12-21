// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file close_loop.hpp
 * @brief design::close_loop: a designed inner law closed on its plant, as the plant of an outer design
 *
 * The result, ClosedLoopModel, is a PlantModel, so design::pid, design::state_feedback and design::mpc
 * take it in their form without Ts. The inner law enters through its result's to_state_space().
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/inner_ticks.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design {

/**
 * @brief Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.
 *
 * Lists zero-based indices into the inner law's reference vector `r`, each once. Entry `k` of the
 * outer command drives the `k`-th listed reference. The references you leave out stay yours to set,
 * and the model holds them where they are. Without this option, the outer command drives every
 * reference, in order. Listing more indices than the inner law has references does not compile. An
 * index that is out of range or listed twice is refused with `DesignStatus::bad_index_lists`. The
 * count is deduced from `DrivenReferences{0, 2}` or `DrivenReferences{.references = {0, 2}}`.
 *
 * It picks among the inner law's references, where `InnerOutputs` and `OuterOutputs` pick among the
 * plant's outputs. An inner LQ law that holds a current and a flux at its references, with the
 * outer loop commanding the current alone, takes `DrivenReferences{0}`: the flux reference stays
 * where you set it. The cascade on the `design::close_loop` page shows the other options at work.
 *
 * @tparam N Number of driven inner references
 */
template<size_t N>
struct DrivenReferences {
    static_assert(N >= 1, "DrivenReferences lists at least one inner reference: DrivenReferences{0}.");
    static constexpr size_t listed = N;         ///< Number of listed references
    using option_kind = kind::DrivenReferences; ///< Design option kind
    size_t references[N]{};                     ///< Indices of the inner law's references, each once, in the outer command's order
};

/** @brief DrivenReferences{0, 2}: deduces N from the index list. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
DrivenReferences(I, Rest...) -> DrivenReferences<1 + sizeof...(Rest)>;
/** @brief DrivenReferences{{0, 2}} and DrivenReferences{.references = {0, 2}}: deduces N from braces. */
template<size_t N>
DrivenReferences(size_t (&&)[N]) -> DrivenReferences<N>;

/**
 * @brief Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`.
 *
 * Lists zero-based indices of the plant's outputs, each once, one per reading of the inner law, in
 * the order the law reads them. Name them when the inner law reads fewer outputs than the plant
 * has: a PID on the current of a motor whose plant also gives its speed reads `InnerOutputs{0}`.
 * Without this option, the inner law reads every output, in order. A law on the measured state
 * reads the state and takes no `InnerOutputs`. Only `design::close_loop` takes it: which of its
 * readings a law holds at its reference is its own design's `TrackedOutputs`.
 * A list of another length than the inner law's readings does not compile. An index that is out of
 * range or listed twice is refused with `DesignStatus::bad_index_lists`. The count is deduced from
 * `InnerOutputs{0, 1}` or `InnerOutputs{.outputs = {0, 1}}`.
 *
 * @code
 * // A DC motor: x = y = [current, speed], u = voltage
 * constexpr StateSpace motor{
 *     .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
 * constexpr double kTs = 1e-4; // [s] the current loop's period
 * static constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
 * // The current loop reads the current, the speed loop the speed, every 10th tick
 * static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
 * static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};
 * float current_tick(float w_ref, float w, float i) {
 *     return cascade.step(w_ref, w, i); // the speed loop on every 10th call, the current loop on each
 * }
 * @endcode
 *
 * @tparam N Number of plant outputs the inner law reads
 */
template<size_t N>
struct InnerOutputs {
    static_assert(N >= 1, "InnerOutputs lists at least one plant output: InnerOutputs{0}.");
    static constexpr size_t listed = N;     ///< Number of listed outputs
    using option_kind = kind::InnerOutputs; ///< Design option kind
    size_t outputs[N]{};                    ///< Indices of the plant's outputs, each once, in the order the inner law reads them
};

/** @brief InnerOutputs{0, 2}: deduces N from the index list. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
InnerOutputs(I, Rest...) -> InnerOutputs<1 + sizeof...(Rest)>;
/** @brief InnerOutputs{{0, 2}} and InnerOutputs{.outputs = {0, 2}}: deduces N from braces. */
template<size_t N>
InnerOutputs(size_t (&&)[N]) -> InnerOutputs<N>;

/**
 * @brief Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`.
 *
 * Lists zero-based indices of the plant's outputs, each once. They become the outputs of the
 * closed-loop model, in the listed order. Without this option, the outer law reads every output.
 * It is the outer loop's reading in a cascade, and only `design::close_loop` takes it: a filter's
 * readings are the plant's `C`, and an input you measure but don't command is a
 * `MeasuredDisturbance`.
 * Listing more indices than the plant has outputs does not compile. An index that is out of range
 * or listed twice is refused with `DesignStatus::bad_index_lists`. The count is deduced from
 * `OuterOutputs{1, 2}` or `OuterOutputs{.outputs = {1, 2}}`.
 *
 * @code
 * // A DC motor: x = y = [current, speed], u = voltage
 * constexpr StateSpace motor{
 *     .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
 * constexpr double kTs = 1e-4; // [s] the current loop's period
 * static constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
 * // The current loop reads the current, the speed loop the speed, every 10th tick
 * static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
 * static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};
 * float current_tick(float w_ref, float w, float i) {
 *     return cascade.step(w_ref, w, i); // the speed loop on every 10th call, the current loop on each
 * }
 * @endcode
 *
 * @tparam N Number of plant outputs the outer law reads
 */
template<size_t N>
struct OuterOutputs {
    static_assert(N >= 1, "OuterOutputs lists at least one plant output: OuterOutputs{0}.");
    static constexpr size_t listed = N;     ///< Number of listed outputs
    using option_kind = kind::OuterOutputs; ///< Design option kind
    size_t outputs[N]{};                    ///< Indices of the plant's outputs, each once, in the outer law's order
};

/** @brief OuterOutputs{0, 2}: deduces N from the index list. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
OuterOutputs(I, Rest...) -> OuterOutputs<1 + sizeof...(Rest)>;
/** @brief OuterOutputs{{0, 2}} and OuterOutputs{.outputs = {0, 2}}: deduces N from braces. */
template<size_t N>
OuterOutputs(size_t (&&)[N]) -> OuterOutputs<N>;

/**
 * @brief Holds a closed inner loop as the plant of an outer design: a discrete model from the
 *        driven inner references to the outputs the outer law reads.
 *
 * `design::close_loop` returns it. It is a `PlantModel`, so an outer design takes it like any
 * discrete plant, in its form without `Ts`. Its states are the plant's, then the delay states of an
 * `InputDelay` and an `OutputDelay`, then the inner law's. About an operating point (a
 * linearization as the plant, or an inner law designed about a point), it carries that point with
 * the driven references' values there as its `.u`, and an outer LQ law or MPC on it works in
 * absolute units.
 *
 * @tparam Plant Plant model type, as given
 * @tparam Inner Inner law's design result type
 * @tparam NX    Closed-loop states
 * @tparam NU    Inner references the outer command drives
 * @tparam NY    Outputs the outer law reads
 * @tparam Point OperatingPoint, or detail::NoPoint
 */
template<typename Plant, typename Inner, size_t NX, size_t NU, size_t NY, typename T, typename Point>
struct [[nodiscard]] ClosedLoopModel {
    static constexpr bool about_point = detail::has_point<Point>; ///< Whether a design on it runs about its point

    // No outer design reads plant or inner: they are kept for design::cascade (#88), which reaches the
    // innermost of three loops through the plant and runs the inner law under the outer one.
    Plant                     plant{};                             ///< The plant, as given
    Inner                     inner{};                             ///< The inner law's result, as given
    StateSpace<NX, NU, NY, T> loop{};                              ///< The closed inner loop at the outer period, in deviations from the point where there is one
    damp::array<size_t, NU>   references{};                        ///< Inner reference indices driven by the outer command (DrivenReferences)
    damp::array<size_t, NY>   outputs{};                           ///< Plant output indices the outer law reads (OuterOutputs)
    size_t                    inner_ticks{1};                      ///< Inner-loop ticks per outer-loop tick (InnerTicks)
    Point                     operating_point{};                   ///< The point: the states (the inner law's at rest there), the driven references as .u and the measured outputs as .y
    bool                      success{false};                      ///< True when status == DesignStatus::ok
    DesignStatus              status{DesignStatus::not_converged}; ///< DesignStatus::ok, or the reason closing the loop failed

    /** @brief True when the loop was closed (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same model in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using PlantU = decltype(damp::as<U>(plant));
        using InnerU = decltype(damp::as<U>(inner));
        using PointU = decltype(damp::as<U>(operating_point));
        const ClosedLoopModel<PlantU, InnerU, NX, NU, NY, U, PointU> out = detail::convert<T, U>(*this);
        return out;
    }

    /** @brief The closed inner loop, the model an outer design runs on. */
    [[nodiscard]] constexpr const StateSpace<NX, NU, NY, T>& to_state_space() const { return loop; }

    /** @brief True on a success: close_loop refuses a plant whose point is not at rest. */
    [[nodiscard]] constexpr bool at_rest() const { return success; }

    /** @brief True on a success: close_loop refuses a linearization about no point whose output there is not 0. */
    [[nodiscard]] constexpr bool reads_zero() const { return success; }
};

namespace detail {

/** @brief The options design::close_loop takes. */
using close_loop_options = option_set<kind::DrivenReferences, kind::InnerOutputs, kind::OuterOutputs, kind::InnerTicks, kind::InputDelay, kind::OutputDelay>;

/** @brief A block's inputs and outputs, from a law's to_state_space(). */
template<typename R>
using law_shape = plant_shape<damp::remove_cvref_t<decltype(damp::declval<const R&>().to_state_space())>>;

/** @brief Whether @p R is an LQ law's or an MPC's result. */
template<typename R>
concept state_law_result = requires { R::kReferences; R::kEstimated; };

/** @brief Whether @p R is a SISO law's result: it holds the limits on its command, its own or its packed PID's (a Smith predictor's), which a filter's, a model's, and a bare gain do not. */
template<typename R>
concept siso_law_result = !state_law_result<R> && (requires(const R& r) { r.limits.actuator; } || requires(const R& r) { r.pid.limits.actuator; });

/** @brief What a result is as an inner loop: no law, with no reference. */
template<typename R>
struct InnerLaw {
    static constexpr size_t references = 0; ///< None: close_loop refuses it
};

/** @brief A SISO law's: one reference and one reading. */
template<siso_law_result R>
struct InnerLaw<R> {
    static constexpr size_t references = 1;      ///< Its reference r, first among its block's inputs
    static constexpr bool   reads_state = false; ///< Whether it reads its model's state, not the plant's outputs
};

/** @brief An LQ law's or an MPC's: its references, the state read where no filter estimates it. */
template<state_law_result R>
struct InnerLaw<R> {
    static constexpr size_t references = R::kReferences;  ///< Its references y_ref, first among its block's inputs
    static constexpr bool   reads_state = !R::kEstimated; ///< Whether it reads its model's state, not the plant's outputs
};

/** @brief Whether the inner law @p R was designed about an operating point. */
template<typename R>
inline constexpr bool law_has_point = false;

/** @brief An LQ law's, an MPC's, or a PID's. */
template<typename R>
    requires requires { R::kPoint; }
inline constexpr bool law_has_point<R> = R::kPoint;

/** @brief A Smith predictor's: its packed PID's. */
template<typename R>
    requires(!requires { R::kPoint; }) && requires { damp::remove_cvref_t<decltype(damp::declval<const R&>().pid)>::kPoint; }
inline constexpr bool law_has_point<R> = damp::remove_cvref_t<decltype(damp::declval<const R&>().pid)>::kPoint;

/** @brief The operating point the inner law @p r was designed about: its own, or its packed PID's (a Smith predictor's). */
template<typename R>
[[nodiscard]] constexpr const auto& law_point(const R& r) {
    if constexpr (requires { r.operating_point; }) {
        return r.operating_point;
    } else {
        return r.pid.operating_point;
    }
}

/** @brief An operating point's sizes, read at compile time. */
template<typename P>
struct point_shape;

/** @brief An OperatingPoint's. */
template<size_t NX_, size_t NU_, size_t NY_, typename T>
struct point_shape<OperatingPoint<NX_, NU_, NY_, T>> {
    static constexpr size_t NX = NX_; ///< States
    static constexpr size_t NY = NY_; ///< Outputs
};

/**
 * @brief Whether the inner law @p R's point, where it has one, can be placed on the plant @p P: all of
 *        it where the plant carries none, else what the law reads, @p NZ outputs or the states
 */
template<typename P, typename R, size_t NZ>
[[nodiscard]] consteval bool places_point() {
    if constexpr (!law_has_point<R>) {
        return true;
    } else {
        using Point = point_shape<damp::remove_cvref_t<decltype(law_point(damp::declval<const R&>()))>>;
        if constexpr (!carries_point<P>()) {
            return Point::NX == plant_states<P> && Point::NY == plant_outputs<P>;
        } else {
            return InnerLaw<R>::reads_state ? Point::NX == plant_states<P> : Point::NY == NZ;
        }
    }
}

/** @brief The compile-time check of design::close_loop's call: the law, then its sizes against the plant's and the options. */
template<typename P, typename R, typename... Opts>
consteval bool check_close_loop() {
    if constexpr (!requires(const R& r) { r.to_state_space(); r.success; r.status; } || !(siso_law_result<R> || state_law_result<R>)) {
        static_assert(
            !damp::is_same_v<R, R>,
            "close_loop(plant, inner, opts...) takes a linear law's design as its inner: the result of design::pid, pr, lead_lag, adrc, smith_predictor, "
            "state_feedback or mpc, which has a to_state_space()."
        );
        return false;
    } else if constexpr (InnerLaw<R>::references == 0) {
        static_assert(
            InnerLaw<R>::references > 0,
            "The inner law takes no reference for an outer command to drive: give its design an IntegralAction, a TrackedOutputs, or a disturbance model."
        );
        return false;
    } else {
        using Law = law_shape<R>;
        using Delay = decltype(delays_of(damp::declval<const Opts&>()...));
        constexpr size_t NR = InnerLaw<R>::references;
        constexpr size_t NY = plant_outputs<P>;
        constexpr size_t NZ = Law::NU - NR;
        constexpr size_t kInnerListed = listed_by<kind::InnerOutputs, Opts...>;
        constexpr bool   kReads = InnerLaw<R>::reads_state;
        constexpr bool   kInputs = Law::NY == plant_inputs<P>;
        constexpr bool   kState = !kReads || NZ == plant_states<P> + delay_states<Delay, plant_inputs<P>, NY>;
        constexpr bool   kOutputs = kReads || NZ == ((kInnerListed > 0) ? kInnerListed : NY);
        constexpr bool   kInnerRead = !kReads || option_count<kind::InnerOutputs, Opts...> == 0;
        constexpr bool   kFeeds = listed_by<kind::DrivenReferences, Opts...> <= NR;
        constexpr bool   kOuterRead = listed_by<kind::OuterOutputs, Opts...> <= NY;
        constexpr bool   kPoints = !carries_point<P>() || law_has_point<R> || NR == Law::NY;
        constexpr bool   kHeld = !siso_law_result<R> || !law_has_point<R> || carries_point<P>();
        constexpr bool   kPlaced = !kHeld || places_point<P, R, NZ>();
        static_assert(kInputs, "The inner law commands the plant's inputs: its design and the plant given to close_loop have the same number of them.");
        static_assert(
            kState,
            "The inner law reads the state of its model: give close_loop the plant it was designed on and the same InputDelay, and no OutputDelay, which only a "
            "filter carries."
        );
        static_assert(
            kOutputs,
            "The inner law reads another number of outputs than the plant has, or than InnerOutputs lists: name them with InnerOutputs{i, ...}, the plant "
            "outputs the inner law reads, one per reading."
        );
        static_assert(kInnerRead, "The inner law reads the plant's state, not its outputs: no InnerOutputs on close_loop.");
        static_assert(kFeeds, "DrivenReferences lists more references than the inner law has.");
        static_assert(kOuterRead, "OuterOutputs lists more outputs than the plant has.");
        static_assert(kPoints, "The plant is linearized about a point and the inner law was designed about none: design the inner law on the same linearization.");
        static_assert(
            kHeld,
            "The inner law was designed about an operating point, its u_op and y_op, which holds none of the plant's states: give close_loop the linearization "
            "of the plant about the same point, which carries them."
        );
        static_assert(
            kPlaced,
            "The inner law was designed about a point of another plant, in its states or its outputs: give close_loop the linearization of the whole plant, "
            "which carries its own point, or the plant the inner law was designed on."
        );
        return kInputs && kState && kOutputs && kInnerRead && kFeeds && kOuterRead && kPoints && kHeld && kPlaced;
    }
}

/**
 * @brief Sets @p out's references and outputs from close_loop's lists, each the option's or every
 *        index without one (selected_outputs)
 * @return the inner law's readings the same way, InnerOutputs' plant outputs or its model's states,
 *         or nullopt where a list holds an index out of range or twice, @p out then unchanged
 */
template<typename P, typename R, size_t NX, size_t NF, size_t NM, typename T, typename Point, typename... Opts>
[[nodiscard]] constexpr auto close_loop_lists(ClosedLoopModel<P, R, NX, NF, NM, T, Point>& out, const Opts&... opts) {
    constexpr size_t               NR = InnerLaw<R>::references;
    constexpr size_t               NY = plant_outputs<P>;
    constexpr size_t               NZ = law_shape<R>::NU - NR;
    constexpr size_t               kDriven = listed_by<kind::DrivenReferences, Opts...>;
    constexpr size_t               kMeasured = listed_by<kind::OuterOutputs, Opts...>;
    constexpr size_t               kRead = listed_by<kind::InnerOutputs, Opts...>;
    damp::array<size_t, kDriven>   driven{};
    damp::array<size_t, kMeasured> measured{};
    damp::array<size_t, kRead>     read{};
    if constexpr (kDriven > 0) {
        copy_listed(driven, the<kind::DrivenReferences>(opts...).references);
    }
    if constexpr (kMeasured > 0) {
        copy_listed(measured, the<kind::OuterOutputs>(opts...).outputs);
    }
    if constexpr (kRead > 0) {
        copy_listed(read, the<kind::InnerOutputs>(opts...).outputs);
    }
    const auto references = selected_outputs<NR>(driven); // each the list, or every index without one
    const auto outputs = selected_outputs<NY>(measured);
    auto       reads = selected_outputs<(InnerLaw<R>::reads_state ? NZ : NY)>(read);
    if (references && outputs && reads) {
        out.references = *references;
        out.outputs = *outputs;
    } else {
        reads.reset(); // a list refused: out takes none of them
    }
    return reads;
}

/**
 * @brief The plant at the inner law's period @p Ts, its delays in it: sampled where it is
 *        continuous, as given where it is discrete
 * @return its SampledModel, whose status is invalid_sample_time where @p Ts is not finite and
 *         positive or a discrete plant has another period, else sampled_model's
 */
template<typename P, typename T, typename... Opts>
[[nodiscard]] constexpr auto plant_at_inner_period(const P& plant, T Ts, const Opts&... opts) {
    constexpr size_t                             NU = plant_inputs<P>;
    constexpr size_t                             NY = plant_outputs<P>;
    const auto&                                  given = plant_of(plant);
    const bool                                   discrete = given.Ts != T{0};
    const StateSpace<plant_states<P>, NU, NY, T> quiet{.A = given.A, .B = given.B, .C = given.C, .D = given.D, .Ts = given.Ts};
    if (!damp::finite_positive(Ts) || !damp::isfinite(given.Ts) || (discrete && !(damp::abs(given.Ts - Ts) <= T{8} * eps<T>() * Ts))) {
        decltype(sampled_model(quiet, Ts, Domain::plant, delays_of(opts...))) out{};
        out.status = DesignStatus::invalid_sample_time;
        return out;
    }
    return sampled_model(quiet, Ts, discrete ? Domain::plant : Domain::sampled, delays_of(opts...));
}

/**
 * @brief The closed inner loop at the outer period: the plant at the inner law's period, closed on
 *        @p law, from the driven @p references to the @p outputs the outer law reads, its command
 *        held over @p ticks inner ticks
 *
 * Refused with plant_at_inner_period's status, invalid_parameter where an output the inner law
 * @p reads or the outer law reads has a feedthrough, not_stabilizable where the inner loop does not
 * hold the modes its readings show (holds_what_it_reads), or resample's status.
 */
template<typename R, typename P, size_t NC, size_t NB, size_t NU, typename T, size_t NZ, size_t NF, size_t NM, typename... Opts>
constexpr auto closed_inner_loop(
    const P&                         plant,
    const StateSpace<NC, NB, NU, T>& law,
    const damp::array<size_t, NZ>&   reads,
    const damp::array<size_t, NF>&   references,
    const damp::array<size_t, NM>&   outputs,
    size_t                           ticks,
    const Opts&... opts
) {
    constexpr size_t NR = InnerLaw<R>::references;
    constexpr size_t NY = plant_outputs<P>;
    constexpr size_t NXS = plant_states<P> + delay_states<decltype(delays_of(opts...)), NU, NY>;
    using Result = DiscretizationResult<NXS + NC, NF, NM, T>;
    const auto sampled = plant_at_inner_period(plant, law.Ts, opts...);
    if (sampled.status != DesignStatus::ok) {
        return refused<Result>(sampled.status);
    }
    const auto& sys = sampled.law;

    const Matrix<NM, NY, T> y_measured = *output_selector<NM, NY, T>(outputs);
    Matrix<NZ, NXS, T>      S{};
    Matrix<NZ, NU, T>       fed_through{};
    if constexpr (InnerLaw<R>::reads_state) {
        S = Matrix<NZ, NXS, T>::identity();
    } else {
        const Matrix<NZ, NY, T> y_read = *output_selector<NZ, NY, T>(reads);
        S = y_read * sys.C;
        fed_through = y_read * sys.D;
    }
    const auto zero = [](T v) { return v == T{0}; };
    if (!mat::all_of(fed_through, zero) || !mat::all_of(Matrix<NM, NU, T>(y_measured * sys.D), zero)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if (!holds_what_it_reads<HiddenModes::left_to_outer, NR>(sys.A, sys.B, S, law)) {
        return refused<Result>(DesignStatus::not_stabilizable);
    }

    //! The loop from every reference to the plant's states, then the channels the outer law uses.
    const auto                            closed = closed_on<NR>(sys.A, sys.B, S, law);
    const Matrix<NF, NR, T>               r_driven = *output_selector<NF, NR, T>(references);
    const StateSpace<NXS + NC, NF, NM, T> loop{.A = closed.A, .B = closed.B * r_driven.transpose(), .C = y_measured * sys.C * closed.C, .Ts = law.Ts};
    return resample(loop, static_cast<T>(ticks) * law.Ts);
}

/**
 * @brief The plant's point @p own where the plant carries one, else the inner law's, its outputs the
 *        plant's @p reads where the law reads outputs (places_point: the sizes are the plant's)
 */
template<typename P, typename T, typename R, size_t NZ>
[[nodiscard]] constexpr auto point_to_close(const P& plant, const R& inner, const damp::array<size_t, NZ>& reads) {
    if constexpr (carries_point<P>()) {
        static_cast<void>(inner);
        static_cast<void>(reads);
        return damp::as<T>(plant.operating_point);
    } else {
        static_cast<void>(plant);
        const auto given = damp::as<T>(law_point(inner));
        auto       op = given;
        if constexpr (InnerLaw<R>::reads_state) {
            static_cast<void>(reads);
        } else {
            for (size_t i = 0; i < NZ; ++i) {
                op.y(reads[i]) = given.y(i);
            }
        }
        return op;
    }
}

/**
 * @brief Whether the inner law @p inner, where it was designed about a point, rests at the plant's @p op:
 *        its own point has the same u, and the same states or outputs @p reads, what it reads
 *
 * To rounding in the coarser of the two scalars, an output's relative to the terms of @p C x that sum to it.
 */
template<typename R, size_t NZ, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool rests_at(const R& inner, const OperatingPoint<NX, NU, NY, T>& op, const Matrix<NY, NX, T>& C, const damp::array<size_t, NZ>& reads) {
    if constexpr (law_has_point<R>) {
        using U = damp::remove_cvref_t<decltype(law_point(inner).u(0))>;
        const auto own = damp::as<T>(law_point(inner));
        const T    tol = T{16} * damp::max(eps<T>(), static_cast<T>(eps<U>()));
        const auto same = [tol](T a, T b, T terms) { return damp::abs(a - b) <= tol * (damp::abs(a) + damp::abs(b) + terms); };
        bool       rests = true;
        for (size_t i = 0; i < NU; ++i) {
            rests = rests && same(own.u(i), op.u(i), T{0});
        }
        if constexpr (InnerLaw<R>::reads_state) {
            for (size_t i = 0; i < NX; ++i) {
                rests = rests && same(own.x(i), op.x(i), T{0});
            }
        } else {
            for (size_t i = 0; i < NZ; ++i) {
                T terms{0};
                for (size_t j = 0; j < NX; ++j) {
                    terms += damp::abs(C(reads[i], j) * op.x(j));
                }
                rests = rests && same(own.y(i), op.y(reads[i]), terms);
            }
        }
        return rests;
    } else {
        return true;
    }
}

/**
 * @brief Where an inner law about no point rests, its block @p law reading @p z: its states x_c and
 *        r, from (I − A_c)·x_c = B_r·r + B_z·z and C_c·x_c + D_r·r + D_z·z = @p u_op (closed_point)
 * @return [x_c; r], or nullopt where no r makes the law command u_op
 */
template<size_t NR, size_t NC, size_t NU, typename T, size_t NZ>
[[nodiscard]] constexpr auto law_rest(const StateSpace<NC, NR + NZ, NU, T>& law, const ColVec<NZ, T>& z, const ColVec<NU, T>& u_op) {
    static_assert(NR == NU, "check_close_loop refuses the rest.");
    constexpr size_t    N = NC + NR;
    Matrix<N, N, T>     lhs = Matrix<N, N, T>::identity();
    Matrix<N, 1, T>     rhs{};
    const ColVec<NC, T> xc = mat::block<NC, NZ>(law.B, 0, NR) * z;
    const ColVec<NU, T> u = mat::block<NU, NZ>(law.D, 0, NR) * z;
    for (size_t i = 0; i < NC; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            lhs(i, j) -= law.A(i, j);
        }
        for (size_t j = 0; j < NR; ++j) {
            lhs(i, NC + j) = -law.B(i, j);
        }
        rhs(i, 0) = xc(i);
    }
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < NC; ++j) {
            lhs(NC + i, j) = law.C(i, j);
        }
        for (size_t j = 0; j < NR; ++j) {
            lhs(NC + i, NC + j) = law.D(i, j);
        }
        rhs(NC + i, 0) = u_op(i) - u(i);
    }
    return mat::solve(lhs, rhs);
}

/**
 * @brief The point of the closed loop: the sampled plant's states at @p op, the inner law's, and r
 *
 * An inner law about the point has its block in deviations: its states rest at 0, and r at the value
 * its outputs have there, at its own point, which is the plant's (rests_at). A law about none (a PID on a linearization) rests where its block gives
 * u_op from z_op, the outputs @p reads, or on a measured state the sampled plant's states: @f$ (I - A_c) x_c = B_r r + B_z z_{op} @f$, @f$ C_c x_c + D_r r + D_z z_{op} = u_{op} @f$,
 * which an integral action solves with r = y_op. Singular when no r does.
 */
template<size_t NID, size_t NXS, size_t NR, size_t NZ, size_t NC, typename R, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr damp::optional<OperatingPoint<NXS + NC, NR, NY, T>>
closed_point(const OperatingPoint<NX, NU, NY, T>& op, const R& inner, const StateSpace<NC, NR + NZ, NU, T>& law, const damp::array<size_t, NZ>& reads) {
    OperatingPoint<NXS + NC, NR, NY, T> out{};
    out.y = op.y;
    const auto on_model = filter_point<NXS, NU, NID>(op);
    for (size_t i = 0; i < NXS; ++i) {
        out.x(i) = on_model.x(i);
    }
    if constexpr (law_has_point<R>) {
        static_cast<void>(law);
        static_cast<void>(reads);
        if constexpr (siso_law_result<R>) {
            out.u(0) = static_cast<T>(law_point(inner).y(0)); // r − y_op and y − y_op: r = y_op
        } else {
            out.u = ColVec<NR, T>(damp::as<T>(inner.reference_map) * damp::as<T>(inner.operating_point.y));
        }
        return out;
    } else {
        static_cast<void>(inner);
        ColVec<NZ, T> z{};
        for (size_t i = 0; i < NZ; ++i) {
            if constexpr (InnerLaw<R>::reads_state) {
                z(i) = on_model.x(i); // the measured state's law reads the states, NZ of them
            } else {
                z(i) = op.y(reads[i]);
            }
        }
        const auto rest = law_rest<NR>(law, z, op.u);
        if (!rest) {
            return damp::nullopt;
        }
        for (size_t i = 0; i < NC; ++i) {
            out.x(NXS + i) = (*rest)(i, 0);
        }
        for (size_t i = 0; i < NR; ++i) {
            out.u(i) = (*rest)(NC + i, 0);
        }
        return out;
    }
}

/**
 * @brief Places the closed loop's point on @p out: the plant's or the inner law's (point_to_close),
 *        where the inner law rests (rests_at), with its driven references and the outer law's outputs
 * @return ok; invalid_parameter where the inner law was designed about another point; singular
 *         where no reference makes the inner law command u_op (closed_point)
 */
template<size_t NID, size_t NXS, size_t NR, typename P, typename R, size_t NX, size_t NF, size_t NM, typename T, typename Point, size_t NC, size_t NB, size_t NU, size_t NZ>
constexpr DesignStatus place_closed_point(
    ClosedLoopModel<P, R, NX, NF, NM, T, Point>& out,
    const P&                                     plant,
    const R&                                     inner,
    const StateSpace<NC, NB, NU, T>&             law,
    const damp::array<size_t, NZ>&               reads
) {
    const auto op = point_to_close<P, T>(plant, inner, reads);
    if (!rests_at(inner, op, plant_of(plant).C, reads)) {
        return DesignStatus::invalid_parameter;
    }
    const auto point = closed_point<NID, NXS, NR>(op, inner, law, reads);
    if (!point) {
        return DesignStatus::singular;
    }
    out.operating_point.x = point->x;
    for (size_t j = 0; j < NF; ++j) {
        out.operating_point.u(j) = point->u(out.references[j]);
    }
    for (size_t i = 0; i < NM; ++i) {
        out.operating_point.y(i) = point->y(out.outputs[i]);
    }
    return DesignStatus::ok;
}

} // namespace detail

/**
 * @brief Closes a designed inner controller around its plant to form a discrete plant model for
 *        outer-loop design.
 *
 * Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer
 * design. An outer loop drives the inner loop's reference, so its plant is the closed inner loop and
 * not the plant behind it. The model combines the inner law's discrete tick (its result's
 * `to_state_space()`) with the sampled plant and its delays. Its inputs are the inner references
 * the outer command drives, and its outputs are the plant outputs the outer law reads. Pass it to
 * the outer design as a discrete plant, with no `Ts`. An inner `MPC` enters as its unconstrained
 * law, which is exact while no constraint is active.
 *
 * A single-loop inner law (PID, PR, lead-lag, ADRC, or Smith predictor) reads one output. On a plant
 * with several, name that output with `InnerOutputs`. One designed about an operating point (a
 * PID or a Smith predictor with an `OperatingPoint`) holds only its `u_op` and `y_op`, so its plant
 * is the linearization about the same point, and the model carries it, with `y_op` as the
 * reference's value there. An inner design or a linearization that failed is refused with its own
 * status.
 *
 * @code
 * // A DC motor: x = y = [current, speed], u = voltage
 * constexpr StateSpace motor{
 *     .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * // Its winding alone, the back-EMF left out: the current loop's model
 * constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
 *
 * constexpr double kTs = 1e-4; // [s] the current loop's period
 * static constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
 * // The current loop closed on the motor: from i_ref to the speed, at the speed loop's 1 ms
 * static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
 * @endcode
 *
 * @param plant Plant the inner law drives: a `StateSpace`, continuous or discrete at the inner law's period, or a linearization carrying its operating point.
 * @param inner Inner law's design result. Its sample period is the inner loop's.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return A @ref ClosedLoopModel holding the plant, the inner result, and the discrete closed-loop model.
 *
 * @par Options
 * - `InputDelay`: the delay of the plant's input. It can be the one the inner law was designed with
 *   or a different one.
 * - `OutputDelay`: the delay of the plant's readings, including those the outer law reads.
 *
 * @par Errors
 * - `not_stabilizable`: the inner loop is not stable on the modes of this plant that the inner
 *   law's readings show. Any other mode, such as the position outside a speed loop, is left to the
 *   outer design, even one that grows. An outer `design::pid` takes a mode its own reading does not
 *   show only where that mode does not grow.
 * - `non_finite_model`: an entry of the plant is not finite.
 * - `bad_index_lists`: an index of `DrivenReferences`, `InnerOutputs`, or `OuterOutputs` is out
 *   of range or listed twice.
 * - `invalid_sample_time`: the inner law has no sample period, or a discrete plant has a different
 *   one.
 * - `invalid_parameter`: one of three cases. (1) `InnerTicks` is 0. (2) An output that the inner or
 *   the outer law reads has a feedthrough (`D ≠ 0`). A reading is taken before the tick's command,
 *   so it holds `D` times the previous command: give the plant that command as a state, with `D` in
 *   its `C`. (3) The inner law was designed about a different point than the plant's, with another
 *   `u` or other values of what the law reads.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium.
 * - `output_offset`: the plant is a linearization without an `OperatingPoint` whose output at the
 *   origin is not 0.
 * - `singular`: at the operating point, no reference makes the inner law command `u_op`.
 * - `not_converged`: the model overflows within one period.
 *
 * @par Algorithm
 * Samples the plant with a zero-order hold at the inner period, and closes the loop on it exactly.
 *
 * With `InnerTicks{N}`, the model is @f$ \Phi = A^N @f$ and @f$ \Gamma = \sum_{k<N} A^k B @f$: the
 * outer command is held over the `N` inner ticks, as in MATLAB®'s `d2d` of a zero-order-hold model.
 * The model assumes that the outer command reaches the inner law on the tick that computes it. If
 * your inner loop reads the outer command one tick later, the real loop has one inner period of
 * delay more than the model.
 *
 * @note Compare with MATLAB®'s `d2d(feedback(G * C, 1), N * Ts)`.
 * @see Cascade, which runs a SISO outer law around a SISO inner one, both at one period
 */
template<PlantModel P, typename Inner, typename... Opts>
[[nodiscard]] constexpr auto close_loop(const P& plant, const Inner& inner, const Opts&... opts) {
    detail::close_loop_options::template check<Opts...>();
    if constexpr (!detail::check_close_loop<P, Inner, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(inner);
        (static_cast<void>(opts), ...);
        return ClosedLoopModel<P, Inner, 1, 1, 1, detail::plant_scalar_t<P>, detail::NoPoint>{}; // the message says which: nothing further
    } else {
        using T = detail::plant_scalar_t<P>;
        using Delay = decltype(detail::delays_of(opts...));
        constexpr size_t NU = detail::plant_inputs<P>;
        constexpr size_t NY = detail::plant_outputs<P>;
        constexpr size_t NXS = detail::plant_states<P> + detail::delay_states<Delay, NU, NY>;
        constexpr size_t NC = detail::law_shape<Inner>::NX;
        constexpr size_t NR = detail::InnerLaw<Inner>::references;
        constexpr size_t kDriven = detail::listed_by<kind::DrivenReferences, Opts...>;
        constexpr size_t kMeasured = detail::listed_by<kind::OuterOutputs, Opts...>;
        constexpr size_t NF = (kDriven > 0) ? kDriven : NR;
        constexpr size_t NM = (kMeasured > 0) ? kMeasured : NY;
        constexpr bool   kPoint = detail::carries_point<P>() || detail::law_has_point<Inner>;
        using Point = damp::conditional_t<kPoint, OperatingPoint<NXS + NC, NF, NM, T>, detail::NoPoint>;

        ClosedLoopModel<P, Inner, NXS + NC, NF, NM, T, Point> out{.plant = plant, .inner = inner};
        out.inner_ticks = detail::option<kind::InnerTicks>(InnerTicks{}, opts...).per_outer_tick;
        if (!inner.success) {
            return detail::set_status(out, inner.status);
        }
        if (const DesignStatus st = detail::model_status(plant); st != DesignStatus::ok) {
            return detail::set_status(out, st);
        }
        const auto reads = detail::close_loop_lists(out, opts...);
        if (!reads) {
            return detail::set_status(out, DesignStatus::bad_index_lists);
        }
        if (out.inner_ticks == 0) {
            return detail::set_status(out, DesignStatus::invalid_parameter);
        }

        const auto law = damp::as<T>(inner.to_state_space());
        const auto slow = detail::closed_inner_loop<Inner>(plant, law, *reads, out.references, out.outputs, out.inner_ticks, opts...);
        if (!slow) {
            return detail::set_status(out, slow.status);
        }
        if constexpr (kPoint) {
            if (const DesignStatus st = detail::place_closed_point<detail::input_delay_states<Delay>, NXS, NR>(out, plant, inner, law, *reads); st != DesignStatus::ok) {
                return detail::set_status(out, st);
            }
        }
        out.loop = *slow;
        return detail::set_status(out, DesignStatus::ok);
    }
}

} // namespace damp::design

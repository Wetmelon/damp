// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file close_loop.hpp
 * @brief Closes a designed inner law on its plant, as the plant of an outer design:
 *        design::close_loop.
 *
 * The result, ClosedLoopModel, is a PlantModel, so design::pid, design::state_feedback and design::mpc
 * take it in their form without Ts. The inner law enters through its result's to_state_space().
 */

#include "damp/backend.hpp"
#include "damp/design/detail/close_loop_design.hpp"
#include "damp/design/detail/law_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/inner_ticks.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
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
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
 * // The current loop reads the current, the speed loop the speed, every 10th tick
 * constexpr auto kInner = design::close_loop(
 *     motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 *
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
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
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
 * // The current loop reads the current, the speed loop the speed, every 10th tick
 * constexpr auto kInner = design::close_loop(
 *     motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 *
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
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

    /** @brief Returns true on a success: close_loop refuses a plant whose point is not at rest. */
    [[nodiscard]] constexpr bool at_rest() const { return success; }

    /** @brief Returns true on a success: close_loop refuses a linearization about no point whose output there is not 0. */
    [[nodiscard]] constexpr bool reads_zero() const { return success; }
};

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
 * reference's value there. A plant without a point does not compile with it. An LQ law or an `MPC`
 * about a point holds the states there too, so on a plant without a point the model carries the
 * law's. An inner design or a linearization that failed is refused with its own status.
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
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
 * // The current loop closed on the motor: from i_ref to the speed, at the speed loop's 1 ms
 * constexpr auto kInner = design::close_loop(
 *     motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 *
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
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
 * @see Cascade, which runs a SISO outer law around a SISO inner one, at one period or on one tick in N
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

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
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/design/disturbance.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp" // IWYU pragma: export
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/realization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design {

/**
 * @brief Names the references of the inner loop that the outer command drives, as in `DrivenReferences{0}`.
 *
 * The indices of the inner law's r, each once; the outer command's entry k drives the k-th listed. The
 * references left out stay the caller's, and the model holds them where they are. Without it the outer
 * command drives every reference, in order. More indices than the inner law has references do not
 * compile, and one past them or listed twice is refused with bad_weights. The count is deduced,
 * `DrivenReferences{0, 2}` or `DrivenReferences{.references = {0, 2}}`.
 *
 * @tparam N The references listed
 */
template<size_t N>
struct DrivenReferences {
    static_assert(N >= 1, "DrivenReferences lists at least one inner reference: DrivenReferences{0}.");
    static constexpr size_t listed = N;         ///< The references listed
    using option_kind = kind::DrivenReferences; ///< Its kind of design option
    size_t references[N]{};                     ///< Indices of the inner law's references, each once, in the outer command's order
};

/** @brief DrivenReferences{0, 2}: N from the indices. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
DrivenReferences(I, Rest...) -> DrivenReferences<1 + sizeof...(Rest)>;
/** @brief DrivenReferences{{0, 2}} and DrivenReferences{.references = {0, 2}}: N from the braces. */
template<size_t N>
DrivenReferences(size_t (&&)[N]) -> DrivenReferences<N>;

/**
 * @brief Names the plant outputs that the outer law reads, as in `MeasuredOutputs{1}`.
 *
 * The indices of the plant's outputs, each once; they are the model's outputs, in that order. Without
 * it the outer law reads every output. More indices than the plant has outputs do not compile, and one
 * past them or listed twice is refused with bad_output_lists. The count is deduced, `MeasuredOutputs{1, 2}` or
 * `MeasuredOutputs{.outputs = {1, 2}}`.
 *
 * @tparam N The outputs listed
 */
template<size_t N>
struct MeasuredOutputs {
    static_assert(N >= 1, "MeasuredOutputs lists at least one plant output: MeasuredOutputs{0}.");
    static constexpr size_t listed = N;        ///< The outputs listed
    using option_kind = kind::MeasuredOutputs; ///< Its kind of design option
    size_t outputs[N]{};                       ///< Indices of the plant's outputs, each once, in the outer law's order
};

/** @brief MeasuredOutputs{0, 2}: N from the indices. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
MeasuredOutputs(I, Rest...) -> MeasuredOutputs<1 + sizeof...(Rest)>;
/** @brief MeasuredOutputs{{0, 2}} and MeasuredOutputs{.outputs = {0, 2}}: N from the braces. */
template<size_t N>
MeasuredOutputs(size_t (&&)[N]) -> MeasuredOutputs<N>;

/**
 * @brief Runs the outer loop once every so many ticks of the inner loop, as in `InnerTicks{10}`.
 *
 * A count, not a time. The model is then at that many inner periods with the outer command held over
 * those inner ticks, which is what the two loops do at run time, so it is exact. Without it the outer
 * loop runs at the inner period.
 */
struct InnerTicks {
    using option_kind = kind::InnerTicks; ///< Its kind of design option
    size_t per_outer_tick{1};             ///< The inner loop's ticks per tick of the outer loop, at least 1 (default 1); 0 is refused with invalid_parameter
};

/**
 * @brief A closed inner loop as the plant of an outer design: a discrete model from the inner
 *        references the outer command drives to the outputs the outer law reads
 *
 * design::close_loop's result, and a PlantModel: a design takes it in its form without Ts, as any
 * discrete plant. Its states are the plant's, then the delay states of an InputDelay and an
 * OutputDelay, then the inner law's. About an operating point (a linearization as the plant, or an
 * inner law designed about one) it carries the point, the driven references' values there as its .u, and
 * an outer LQ law or MPC on it works in absolute units.
 *
 * @tparam Plant The plant's type, as given
 * @tparam Inner The inner law's result
 * @tparam NX    States
 * @tparam NU    References the outer command drives
 * @tparam NY    Outputs the outer law reads
 * @tparam Point OperatingPoint, or detail::NoPoint
 */
template<typename Plant, typename Inner, size_t NX, size_t NU, size_t NY, typename T, typename Point>
struct [[nodiscard]] ClosedLoopModel {
    static constexpr bool about_point = detail::has_point<Point>; ///< Whether a design on it runs about its point

    Plant                     plant{};                             ///< The plant, as given. No outer design reads it: it is kept for design::cascade (#88), which reaches the innermost of three loops through it
    Inner                     inner{};                             ///< The inner law's result, as given. No outer design reads it: it is kept for design::cascade (#88), which runs it under the outer law
    StateSpace<NX, NU, NY, T> loop{};                              ///< The closed inner loop at the outer period, in deviations from the point about one
    damp::array<size_t, NU>   references{};                        ///< The inner references the outer command drives (DrivenReferences)
    damp::array<size_t, NY>   outputs{};                           ///< The plant outputs the outer law reads (MeasuredOutputs)
    size_t                    inner_ticks{1};                      ///< The inner loop's ticks per tick of the outer loop (InnerTicks)
    Point                     operating_point{};                   ///< The point: the states (the inner law's at rest there), the driven references and the measured outputs
    bool                      success{false};                      ///< status == DesignStatus::ok
    DesignStatus              status{DesignStatus::not_converged}; ///< ok, or why the loop was refused

    /** @brief True when the loop was closed (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same model in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using PlantU = decltype(plant.template as<U>());
        using InnerU = decltype(inner.template as<U>());
        using PointU = decltype(operating_point.template as<U>());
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
using close_loop_options = option_set<kind::DrivenReferences, kind::MeasuredOutputs, kind::InnerTicks, kind::TrackedOutputs, kind::InputDelay, kind::OutputDelay>;

/** @brief A block's inputs and outputs, from a law's to_state_space(). */
template<typename R>
using law_shape = plant_shape<damp::remove_cvref_t<decltype(damp::declval<const R&>().to_state_space())>>;

/** @brief Whether @p R is an LQ law's or an MPC's result. */
template<typename R>
concept state_law_result = requires { R::kReferences; R::kEstimated; };

/** @brief Whether @p R is a SISO law's result: it holds the limits on its command, its own or its packed PID's (a Smith predictor's), which a filter's, a model's and a bare gain do not. */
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

/** @brief An LQ law's or an MPC's. */
template<typename R>
    requires requires { R::kPoint; }
inline constexpr bool law_has_point<R> = R::kPoint;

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
        using Point = point_shape<damp::remove_cvref_t<decltype(damp::declval<const R&>().operating_point)>>;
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
        static_assert(!damp::is_same_v<R, R>, "close_loop(plant, inner, opts...) takes a linear law's design as its inner: the result of design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback or mpc, which has a to_state_space().");
        return false;
    } else if constexpr (InnerLaw<R>::references == 0) {
        static_assert(InnerLaw<R>::references > 0, "The inner law takes no reference for an outer command to drive: give its design an IntegralAction, a TrackedOutputs or a disturbance model.");
        return false;
    } else {
        using Law = law_shape<R>;
        using Delay = decltype(delays_of(damp::declval<const Opts&>()...));
        constexpr size_t NR = InnerLaw<R>::references;
        constexpr size_t NY = plant_outputs<P>;
        constexpr size_t NZ = Law::NU - NR;
        constexpr size_t kTracked = listed_by<kind::TrackedOutputs, Opts...>;
        constexpr bool   kReads = InnerLaw<R>::reads_state;
        constexpr bool   kInputs = Law::NY == plant_inputs<P>;
        constexpr bool   kState = !kReads || NZ == plant_states<P> + delay_states<Delay, plant_inputs<P>, NY>;
        constexpr bool   kOutputs = kReads || NZ == ((kTracked > 0) ? kTracked : NY);
        constexpr bool   kTrackedRead = !kReads || option_count<kind::TrackedOutputs, Opts...> == 0;
        constexpr bool   kFeeds = listed_by<kind::DrivenReferences, Opts...> <= NR;
        constexpr bool   kMeasures = listed_by<kind::MeasuredOutputs, Opts...> <= NY;
        constexpr bool   kPoints = !carries_point<P>() || law_has_point<R> || NR == Law::NY;
        constexpr bool   kPlaced = places_point<P, R, NZ>();
        static_assert(kInputs, "The inner law commands the plant's inputs: its design and the plant given to close_loop have the same number of them.");
        static_assert(kState, "The inner law reads the state of its model: give close_loop the plant it was designed on and the same InputDelay, and no OutputDelay, which only a filter carries.");
        static_assert(kOutputs, "The inner law reads fewer outputs than the plant has: name them with TrackedOutputs{i}, the plant outputs the inner loop holds at its r, one per reading.");
        static_assert(kTrackedRead, "The inner law reads the plant's state, not its outputs: no TrackedOutputs on close_loop.");
        static_assert(kFeeds, "DrivenReferences lists more references than the inner law has.");
        static_assert(kMeasures, "MeasuredOutputs lists more outputs than the plant has.");
        static_assert(kPoints, "The plant is linearized about a point and the inner law was designed about none: design the inner law on the same linearization.");
        static_assert(kPlaced, "The inner law was designed about a point of another plant, in its states or its outputs: give close_loop the linearization of the whole plant, which carries its own point, or the plant the inner law was designed on.");
        return kInputs && kState && kOutputs && kTrackedRead && kFeeds && kMeasures && kPoints && kPlaced;
    }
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
        return plant.operating_point.template as<T>();
    } else {
        static_cast<void>(plant);
        const auto given = inner.operating_point.template as<T>();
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
        using U = damp::remove_cvref_t<decltype(inner.operating_point.u(0))>;
        const auto own = inner.operating_point.template as<T>();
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
        out.u = ColVec<NR, T>(inner.reference_map.template as<T>() * inner.operating_point.y.template as<T>());
        return out;
    } else {
        static_cast<void>(inner);
        static_assert(NR == NU, "check_close_loop refuses the rest.");
        constexpr size_t N = NC + NR;
        Matrix<N, N, T>  lhs = Matrix<N, N, T>::identity();
        Matrix<N, 1, T>  rhs{};
        ColVec<NZ, T>    z{};
        for (size_t i = 0; i < NZ; ++i) {
            if constexpr (InnerLaw<R>::reads_state) {
                z(i) = on_model.x(i); // the measured state's law reads the states, NZ of them
            } else {
                z(i) = op.y(reads[i]);
            }
        }
        const ColVec<NC, T> xc = law.B.template block<NC, NZ>(0, NR).to_matrix() * z;
        const ColVec<NU, T> u = law.D.template block<NU, NZ>(0, NR).to_matrix() * z;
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
            rhs(NC + i, 0) = op.u(i) - u(i);
        }
        const auto rest = mat::solve(lhs, rhs);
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

} // namespace detail

/**
 * @brief Closes a designed inner law on its plant, as the plant of an outer loop's design.
 *
 * An outer loop drives the inner loop's reference, so its plant is the closed inner loop and not the
 * plant behind it. The model holds the inner law's discrete tick (its result's to_state_space()) on the
 * sampled plant, its delays included, and says which references the outer command drives and which
 * outputs the outer law reads. The outer design takes it as a discrete plant, with no Ts. An MPC inner
 * law enters as its unconstrained law, exact while no constraint binds.
 *
 * A single-loop inner law (a PID, a PR, a lead-lag, an ADRC or a Smith predictor) reads one output, so
 * on a plant with several TrackedOutputs names it.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
 * constexpr auto kInner = design::close_loop(motor, kCurrent, design::TrackedOutputs{0}, design::MeasuredOutputs{1}, design::InnerTicks{10}); // i_ref to speed, at 1 ms
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
 * @endcode
 *
 * @param plant The plant the inner law drives: a StateSpace, continuous or discrete at the inner law's period, or a linearization that carries its operating point.
 * @param inner The inner law's design, its sample period the inner loop's.
 * @param opts The options, in any order, at most one of each kind.
 * @return The closed loop, a @ref ClosedLoopModel, with the plant, the inner result and the discrete model.
 *
 * @par Options
 * - `TrackedOutputs`: the plant outputs the inner law reads and holds at its r, for a law that reads
 *   fewer than the plant has. Without it the law reads every output, in order. A law on the measured
 *   state reads the state and takes none.
 * - `InputDelay`: the delay of the plant's input, the one the inner law was designed with or another.
 * - `OutputDelay`: the delay of the plant's readings, the outer law's among them.
 *
 * @par Errors
 * - the inner design's own status, when it failed, and the linearization's.
 * - `not_stabilizable`: the inner loop is not stable on the modes of this plant that the inner law's
 *   readings show. Any other mode, such as the position outside a speed loop, is left to the outer
 *   design, even one that grows: there design::pid takes one its own reading does not show only where
 *   it does not grow.
 * - `bad_weights`: an index of DrivenReferences is out of range or listed twice, or a plant entry is not finite.
 * - `bad_output_lists`: an index of MeasuredOutputs or TrackedOutputs is out of range or listed twice.
 * - `invalid_sample_time`: the inner law has no period, or a discrete plant has another.
 * - `invalid_parameter`: an InnerTicks of 0, or an output the inner or the outer law reads has a
 *   feedthrough (D ≠ 0): a reading is taken before the tick's command, so it holds D times the command
 *   before it. Give the plant that command as a state, and D in its C. Or an inner law designed about
 *   another point than the plant's: another u, or other values of what the law reads.
 * - `not_at_rest`: the plant is a linearization whose point is not an equilibrium.
 * - `singular`: about a point, no reference makes the inner law command u_op there.
 * - `not_converged`: the model overflows within one period.
 *
 * @par Algorithm
 * The plant is sampled with a zero-order hold at the inner period, and the loop closed on it exactly.
 * With an InnerTicks of N the model is @f$ \Phi = A^N @f$ and @f$ \Gamma = \sum_{k<N} A^k B @f$, the
 * outer command held over the N inner ticks, as MATLAB®'s d2d of a zero-order-hold model. The outer
 * command is taken to reach the inner law on the tick that computes it. A cascade whose inner tick
 * reads the outer command a tick later has one inner period of delay more than the model.
 *
 * @note Compare with MATLAB®'s d2d(feedback(G*C, 1), N*Ts).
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
        using Law = detail::InnerLaw<Inner>;
        using Delay = decltype(detail::delays_of(opts...));
        constexpr size_t NU = detail::plant_inputs<P>;
        constexpr size_t NY = detail::plant_outputs<P>;
        constexpr size_t NXS = detail::plant_states<P> + detail::delay_states<Delay, NU, NY>;
        constexpr size_t NC = detail::law_shape<Inner>::NX;
        constexpr size_t NR = Law::references;
        constexpr size_t NZ = detail::law_shape<Inner>::NU - NR;
        constexpr size_t kDriven = detail::listed_by<kind::DrivenReferences, Opts...>;
        constexpr size_t kMeasured = detail::listed_by<kind::MeasuredOutputs, Opts...>;
        constexpr size_t kTracked = detail::listed_by<kind::TrackedOutputs, Opts...>;
        constexpr size_t NF = (kDriven > 0) ? kDriven : NR;
        constexpr size_t NM = (kMeasured > 0) ? kMeasured : NY;
        constexpr bool   kPoint = detail::carries_point<P>() || detail::law_has_point<Inner>;
        using Point = damp::conditional_t<kPoint, OperatingPoint<NXS + NC, NF, NM, T>, detail::NoPoint>;

        ClosedLoopModel<P, Inner, NXS + NC, NF, NM, T, Point> out{.plant = plant, .inner = inner};

        out.inner_ticks = detail::option<kind::InnerTicks>(InnerTicks{}, opts...).per_outer_tick;
        damp::array<size_t, kDriven>   driven{};
        damp::array<size_t, kMeasured> measured{};
        damp::array<size_t, kTracked>  tracked{};
        if constexpr (kDriven > 0) {
            detail::copy_listed(driven, detail::the<kind::DrivenReferences>(opts...).references);
        }
        if constexpr (kMeasured > 0) {
            detail::copy_listed(measured, detail::the<kind::MeasuredOutputs>(opts...).outputs);
        }
        if constexpr (kTracked > 0) {
            detail::copy_listed(tracked, detail::the<kind::TrackedOutputs>(opts...).outputs);
        }

        if (!inner.success) {
            return detail::set_status(out, inner.status);
        }
        if (const DesignStatus st = detail::model_status(plant); st != DesignStatus::ok) {
            return detail::set_status(out, st);
        }
        const auto references = detail::selected_outputs<NR>(driven); // each the list, or every index without one
        const auto outputs = detail::selected_outputs<NY>(measured);
        const auto reads = detail::selected_outputs<(Law::reads_state ? NZ : NY)>(tracked);
        if (!references) {
            return detail::set_status(out, DesignStatus::bad_weights);
        }
        if (!outputs || !reads) {
            return detail::set_status(out, DesignStatus::bad_output_lists);
        }
        out.references = *references;
        out.outputs = *outputs;
        if (out.inner_ticks == 0) {
            return detail::set_status(out, DesignStatus::invalid_parameter);
        }

        //! The plant at the inner law's period, its delays in it.
        const auto  law = inner.to_state_space().template as<T>();
        const auto& given = detail::plant_of(plant);
        const bool  discrete = given.Ts != T{0};
        if (!damp::finite_positive(law.Ts) || !damp::isfinite(given.Ts) || (discrete && !(damp::abs(given.Ts - law.Ts) <= T{8} * eps<T>() * law.Ts))) {
            return detail::set_status(out, DesignStatus::invalid_sample_time);
        }
        const StateSpace<detail::plant_states<P>, NU, NY, T> quiet{.A = given.A, .B = given.B, .C = given.C, .D = given.D, .Ts = given.Ts};

        const auto sampled = detail::sampled_model(quiet, law.Ts, discrete ? detail::Domain::plant : detail::Domain::sampled, detail::delays_of(opts...));
        if (sampled.status != DesignStatus::ok) {
            return detail::set_status(out, sampled.status);
        }
        const auto& sys = sampled.law;

        const Matrix<NM, NY, T> y_measured = *detail::output_selector<NM, NY, T>(*outputs);
        Matrix<NZ, NXS, T>      S{};
        Matrix<NZ, NU, T>       fed_through{};
        if constexpr (Law::reads_state) {
            S = Matrix<NZ, NXS, T>::identity();
        } else {
            const Matrix<NZ, NY, T> y_read = *detail::output_selector<NZ, NY, T>(*reads);
            S = y_read * sys.C;
            fed_through = y_read * sys.D;
        }
        const auto zero = [](T v) { return v == T{0}; };
        if (!mat::all_of(fed_through, zero) || !mat::all_of(Matrix<NM, NU, T>(y_measured * sys.D), zero)) {
            return detail::set_status(out, DesignStatus::invalid_parameter);
        }
        if (!detail::holds_what_it_reads<detail::HiddenModes::left_to_outer, NR>(sys.A, sys.B, S, law)) {
            return detail::set_status(out, DesignStatus::not_stabilizable);
        }

        //! The loop from every reference to the plant's states, then the channels the outer law uses.
        const auto                            closed = detail::closed_on<NR>(sys.A, sys.B, S, law);
        const Matrix<NF, NR, T>               r_driven = *detail::output_selector<NF, NR, T>(*references);
        const StateSpace<NXS + NC, NF, NM, T> loop{.A = closed.A, .B = closed.B * r_driven.transpose(), .C = y_measured * sys.C * closed.C, .Ts = law.Ts};
        const auto                            slow = resample(loop, static_cast<T>(out.inner_ticks) * law.Ts);
        if (!slow) {
            return detail::set_status(out, slow.status);
        }
        if constexpr (kPoint) {
            const auto op = detail::point_to_close<P, T>(plant, inner, *reads);
            if (!detail::rests_at(inner, op, quiet.C, *reads)) {
                return detail::set_status(out, DesignStatus::invalid_parameter);
            }
            const auto point = detail::closed_point<detail::input_delay_states<Delay>, NXS, NR>(op, inner, law, *reads);
            if (!point) {
                return detail::set_status(out, DesignStatus::singular);
            }
            out.operating_point.x = point->x;
            for (size_t j = 0; j < NF; ++j) {
                out.operating_point.u(j) = point->u(out.references[j]);
            }
            for (size_t i = 0; i < NM; ++i) {
                out.operating_point.y(i) = point->y(out.outputs[i]);
            }
        }
        out.loop = *slow;
        return detail::set_status(out, DesignStatus::ok);
    }
}

} // namespace damp::design

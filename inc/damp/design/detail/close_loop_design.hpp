// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/close_loop.hpp"

/**
 * @file close_loop_design.hpp
 * @brief The design behind design::close_loop: the options it takes and the checks of a call, the inner
 *        loop closed on its plant and resampled, and the point the outer design runs about
 */

#include "damp/backend.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/law_loop.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/detail/point_plant.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design {

// the closed loop as a plant, which close_loop.hpp defines
template<typename Plant, typename Inner, size_t NX, size_t NU, size_t NY, typename T, typename Point>
struct [[nodiscard]] ClosedLoopModel;

namespace detail {

/** @brief The plant of no inner loop. */
struct NoPlant {};

/** @brief The options design::close_loop takes. */
using close_loop_options = option_set<kind::DrivenReferences, kind::InnerOutputs, kind::OuterOutputs, kind::InnerTicks, kind::InputDelay, kind::OutputDelay>;

/** @brief The plant that a closed loop of @p NX states on the plant @p P has its inner law @p R on, at the law's period: from its commands to what it reads. */
template<typename P, typename R, size_t NX, typename T>
struct inner_plant_of {
    using type = NoPlant; ///< None, in a call close_loop refused
};

/** @brief A linear law's: the states of the plant and of its delays, the closed loop's without the law's. */
template<typename P, typename R, size_t NX, typename T>
    requires((siso_law_result<R> || state_law_result<R>) && NX > law_model_t<R>::states)
struct inner_plant_of<P, R, NX, T> {
    using type = StateSpace<NX - law_model_t<R>::states, plant_inputs<P>, law_model_t<R>::inputs - InnerLaw<R>::references, T>; ///< Its model
};

/** @brief Whether the inner law @p R was designed about an operating point: a sum's, its law. */
template<typename R>
inline constexpr bool law_has_point = [] {
    if constexpr (sum_result<R>) {
        return law_has_point<loop_design_t<R>>;
    } else {
        return false;
    }
}();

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
    if constexpr (sum_result<R>) {
        return law_point(loop_design(r));
    } else if constexpr (requires { r.operating_point; }) {
        return r.operating_point;
    } else {
        return r.pid.operating_point;
    }
}

/**
 * @brief Whether the plant @p P gives the states at the point the inner law @p R was designed about,
 *        where it has one: a SISO law's point holds only u_op and y_op, so the plant carries its own
 */
template<typename P, typename R>
inline constexpr bool point_has_states = !siso_law_result<R> || !law_has_point<R> || carries_point<P>();

/**
 * @brief Whether the inner law @p R's point, where it has one, can be placed on the plant @p P: all of
 *        it where the plant carries none, else what the law reads, @p NZ outputs or the states
 */
template<typename P, typename R, size_t NZ>
[[nodiscard]] consteval bool places_point() {
    if constexpr (!law_has_point<R>) {
        return true;
    } else {
        using Point = damp::remove_cvref_t<decltype(law_point(damp::declval<const R&>()))>;
        if constexpr (!carries_point<P>()) {
            return Point::states == plant_states<P> && Point::outputs == plant_outputs<P>;
        } else {
            return InnerLaw<R>::reads_state ? Point::states == plant_states<P> : Point::outputs == NZ;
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
            "state_feedback or mpc, or of design::augment or feedforward on one, which has a to_state_space(). A sum with a repetitive controller has none: "
            "it would have a state for each sample of the controller's period."
        );
        return false;
    } else if constexpr (InnerLaw<R>::references == 0) {
        static_assert(
            InnerLaw<R>::references > 0,
            "The inner law takes no reference for an outer command to drive: give its design an IntegralAction, a TrackedOutputs, or a disturbance model."
        );
        return false;
    } else {
        using Law = law_model_t<R>;
        using Delay = decltype(delays_of(damp::declval<const Opts&>()...));
        constexpr size_t NR = InnerLaw<R>::references;
        constexpr size_t NY = plant_outputs<P>;
        constexpr size_t NZ = Law::inputs - NR;
        constexpr size_t kInnerListed = listed_by<kind::InnerOutputs, Opts...>;
        constexpr bool   kReads = InnerLaw<R>::reads_state;
        constexpr bool   kInputs = Law::outputs == plant_inputs<P>;
        constexpr bool   kState = !kReads || NZ == plant_states<P> + delay_states<Delay, plant_inputs<P>, NY>;
        constexpr bool   kOutputs = kReads || NZ == ((kInnerListed > 0) ? kInnerListed : NY);
        constexpr bool   kInnerRead = !kReads || option_count<kind::InnerOutputs, Opts...> == 0;
        constexpr bool   kFeeds = listed_by<kind::DrivenReferences, Opts...> <= NR;
        constexpr bool   kOuterRead = listed_by<kind::OuterOutputs, Opts...> <= NY;
        constexpr bool   kPoints = !carries_point<P>() || law_has_point<R> || NR == Law::outputs;
        constexpr bool   kHeld = point_has_states<P, R>;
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
    constexpr size_t               NZ = law_model_t<R>::inputs - NR;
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
 * @brief The closed inner loop at the outer period: the plant at the inner law's period, closed on
 *        @p law, from the driven @p references to the @p outputs the outer law reads, its command
 *        held over @p ticks inner ticks; that plant, from the commands to what the law reads, is @p inner_plant
 *
 * Refused with plant_at_inner_period's status, invalid_parameter where an output the inner law
 * @p reads or the outer law reads has a feedthrough, not_stabilizable where the inner loop does not
 * hold the modes its readings show (holds_what_it_reads), or resample's status.
 */
template<typename R, typename P, StateSpaceModel InnerPlant, StateSpaceModel Law, size_t NZ, size_t NF, size_t NM, typename... Opts>
constexpr auto closed_inner_loop(
    InnerPlant&                    inner_plant,
    const P&                       plant,
    const Law&                     law,
    const damp::array<size_t, NZ>& reads,
    const damp::array<size_t, NF>& references,
    const damp::array<size_t, NM>& outputs,
    size_t                         ticks,
    const Opts&... opts
) {
    constexpr size_t NXS = InnerPlant::states;
    constexpr size_t NC = Law::states;
    constexpr size_t NU = Law::outputs;
    using T = Law::scalar;
    constexpr size_t NR = InnerLaw<R>::references;
    constexpr size_t NY = plant_outputs<P>;
    using Result = DiscretizationResult<StateSpace<NXS + NC, NF, NM, T>>;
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
        if (misses_feedthrough<R>(sys)) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    } else {
        const Matrix<NZ, NY, T> y_read = *output_selector<NZ, NY, T>(reads);
        S = y_read * sys.C;
        fed_through = y_read * sys.D;
    }
    const auto zero = [](T v) { return v == T{0}; };
    if (!mat::all_of(fed_through, zero) || !mat::all_of(Matrix<NM, NU, T>(y_measured * sys.D), zero)) {
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    if (!holds_what_it_reads<HiddenModes::left_to_outer, NR, TimeDomain::discrete>(sys.A, sys.B, S, law)) {
        return refused<Result>(DesignStatus::not_stabilizable);
    }
    inner_plant = {.A = sys.A, .B = sys.B, .C = S, .Ts = law.Ts};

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
            const auto& own = loop_design(inner);
            out.u = ColVec<NR, T>(damp::as<T>(own.reference_map) * damp::as<T>(own.operating_point.y));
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
template<size_t NID, size_t NXS, size_t NR, typename P, typename R, size_t NX, size_t NF, size_t NM, typename T, typename Point, StateSpaceModel Law, size_t NZ>
constexpr DesignStatus place_closed_point(
    ClosedLoopModel<P, R, NX, NF, NM, T, Point>& out,
    const P&                                     plant,
    const R&                                     inner,
    const Law&                                   law,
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

} // namespace damp::design

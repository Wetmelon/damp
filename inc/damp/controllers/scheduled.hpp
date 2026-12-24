// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file scheduled.hpp
 * @brief Runs a table of designs over one scheduling variable, its gains interpolated between grid
 *        points, or for an MPC the nearest point's design selected: design::schedule, ScheduleResult,
 *        and Scheduled, which Law<kTable, T> deploys.
 *
 * docs/design/gain_scheduling.md gives the reasons: the interpolation, the bumpless handover, what
 * a scheduled Law stores, why an MPC's designs are switched, and how MATLAB®, wpimath, and Julia
 * schedule gains.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/detail/schedule_tables.hpp"
#include "damp/controllers/scheduled_types.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace design {
namespace detail {
using ::damp::detail::schedulable_design;
using ::damp::detail::schedule_family;
using ::damp::detail::selected_design;

using schedule_options = option_set<kind::SwitchHysteresis>; ///< The kinds of option schedule takes, on a table whose law switches designs

/** @brief Whether a table of @p Design takes the options @p Opts: any that schedule lists where its law switches designs, none where it blends their gains. */
template<typename Design, typename... Opts>
concept schedule_switches = selected_design<Design> || sizeof...(Opts) == 0;
} // namespace detail

/**
 * @brief Designs a table of designs over one scheduling variable, one at each grid point, for a law
 *        that interpolates their gains, or for an MPC switches between them.
 *
 * Builds a table of designs over one scheduling variable, one per grid point, which a law
 * interpolates between as the variable moves, such as a motor's loop whose plant moves with speed.
 * It calls @p design_fn at each point and checks every design, so a table
 * that deploys is one whose every point succeeded.
 *
 * Deploy it as `Law<kTable, T>`, and give the law the scheduling variable
 * with `set_schedule(p)` before its tick: the gains are interpolated linearly between the two grid
 * points about p, and clamped to the grid outside it. A gain equal at two neighbouring points stays
 * that value between them, so a zero of the structure stays one.
 *
 * @code
 * constexpr double kTs = 1e-4; // [s]
 * // A PI per speed, each designed on the current loop's plant at that speed
 * static constexpr auto kTable = design::schedule({0.0, 500.0, 1000.0}, [](double w) {
 *     return design::pid(current_loop_at(w), kTs, design::LoopShape{.crossover = 2000.0});
 * });
 * static constinit Law<kTable, float> law; // the table in flash, the gains in force in RAM
 *
 * law.set_schedule(speed); // each tick, then
 * const float u = law.step(r, y);
 * @endcode
 *
 * Every design has the type @p design_fn returns, so the same sizes and the same options' kinds. What
 * a law holds beside its gains must be the same at every point: the sample period, the limits, the
 * outputs `y_ref` holds and those the integrators read, and an MPC's bounded outputs and states and its integer inputs. The
 * operating point may move from point to point, as a linearization's does: the law blends the plant's
 * point and moves to it with `set_operating_point`, a PID taking the move of u_op back from its I term
 * and a filter keeping its estimate absolute. The designs scheduled are `design::pid`,
 * `design::state_feedback` (an LQR, an LQI, an LQG, or an LQGI), `design::observer`, `design::kalman`,
 * and `design::mpc`. A filter's table blends its model A, B, C, D and its gain, and its estimate stays
 * where it is on a change of schedule, but for an MPC's with a disturbance model, which moves onto the
 * model switched to.
 *
 * The QPs of two MPC designs have no blend that is a design, so the law of a table of `design::mpc`
 * runs one of them at a time, that of the grid point nearest the variable. `set_schedule(p)` switches
 * it, and with a `SwitchHysteresis` only once p is past the boundary by a margin. Each design has its
 * own plant, cost, softness of its limits, terminal option, and operating point, and its QP is formed
 * and factored with the table: a switch copies it. The next move starts from the input applied, so `Rdu` and an
 * `ActuatorRateLimits` hold across the switch.
 *
 * @code
 * // A valve whose gain rises with the pressure, and noise of 0.05 bar on the pressure read
 * static constexpr auto kTable = design::schedule({1.0, 2.0, 4.0}, [](double bar) {
 *     return design::mpc<20, 4>(flow_at(bar), kTs, design::MPCCost{}, design::ActuatorLimits{.lower = 0.0, .upper = 1.0}, design::TrackedOutputs{});
 * }, design::SwitchHysteresis{.margin = 0.1});
 * @endcode
 *
 * @param points    The scheduling variable at each grid point, finite and strictly increasing, as a
 *                  braced list: `{0.0, 500.0, 1000.0}`. The table holds it in the designs' scalar.
 * @param design_fn The design at a point: a callable that takes the point and returns a design
 * @param opts      Trailing options, in any order, at most one of each kind: a SwitchHysteresis, on a
 *                  table of `design::mpc` designs
 * @return The table, a @ref ScheduleResult with the points and every design
 *
 * @par Errors
 * - `invalid_parameter`: a point is not finite, or not above the one before it, or a
 *   SwitchHysteresis's margin is not finite, negative, or not below half the gap under a point.
 * - `not_schedulable`: a design differs from point 0's in more than its gains: its sample period,
 *   its limits (a StateLimits' state and terms too), its handover, the outputs `y_ref` holds or its integrators read, the
 *   outputs or states an MPC's limits list, its integer inputs, a filter's start about no point, or a
 *   filter's point on its model that no plant's point places there (its delay states not at the
 *   point's u and its late readings' not at its y).
 * - Any other status: the design at `failed_point` failed with it.
 *
 * @note Compare with MATLAB®'s Varying PID Controller block fed by lookup tables, and its LPV System
 *       block, which interpolate on a sampling grid, with its Multiple MPC Controllers block, which
 *       switches between MPCs, and with wpimath's LTV controllers, whose LQR gains are a table over
 *       velocity interpolated linearly and clamped.
 */
template<typename U, size_t NP, typename F, typename... Opts>
[[nodiscard]] constexpr auto schedule(const U (&points)[NP], F&& design_fn, const Opts&... opts) {
    using P = damp::conditional_t<damp::is_integral_v<U>, double, U>; // {0, 500, 1000} are numbers too
    using Design = detail::design_alone_t<damp::remove_cvref_t<decltype(design_fn(static_cast<P>(points[0])))>>;
    static_assert(detail::schedulable_design<Design>,
                  "design::schedule: this design has no scheduled law. The designs scheduled are design::pid, design::state_feedback, "
                  "design::observer, design::kalman, and design::mpc. An explicit MPC's regions are one design's: schedule the design::mpc it is made from.");
    detail::schedule_options::check<Opts...>();
    static_assert(detail::schedule_switches<Design, Opts...>,
                  "design::schedule: a SwitchHysteresis is for a table of design::mpc designs, whose law switches from one to the next. The gains of this design "
                  "are interpolated between grid points, with no switch to hold: leave it out.");
    using T = detail::design_scalar_t<Design>;
    ScheduleResult<Design, NP, T> res{};
    for (size_t i = 0; i < NP; ++i) {
        res.points(i) = static_cast<T>(points[i]);
        res.designs[i] = detail::design_alone(design_fn(static_cast<P>(points[i])));
    }
    const auto fail = [&res](size_t i, DesignStatus status) {
        res.success = false;
        res.status = status;
        res.failed_point = i;
        return res;
    };
    res.hysteresis = static_cast<T>(detail::option<kind::SwitchHysteresis>(SwitchHysteresis{}, opts...).margin);
    if (const size_t i = detail::grid_failure<T>(res.points, res.hysteresis); i < NP) {
        return fail(i, DesignStatus::invalid_parameter);
    }
    for (size_t i = 0; i < NP; ++i) {
        if (!res.designs[i].success) {
            return fail(i, res.designs[i].status);
        }
    }
    for (size_t i = 1; i < NP; ++i) {
        if (!detail::schedule_family<Design>::same_rest(res.designs[0], res.designs[i])) {
            return fail(i, DesignStatus::not_schedulable);
        }
    }
    res.success = true;
    res.status = DesignStatus::ok;
    res.failed_point = NP;
    return res;
}

} // namespace design

namespace detail {

/** @brief The grid point whose design a law that switches designs runs. */
struct ActivePoint {
    size_t point{0}; ///< Its index
};

/** @brief None: the law's gains are a blend. */
struct NoActivePoint {};

} // namespace detail

/**
 * @brief Runs a table of designs over one scheduling variable, its gains interpolated between grid
 *        points as the variable moves, or for an MPC the nearest point's design switched to.
 *
 * Deploy a table of `design::schedule` as `Law<kTable, T>`, and before each tick give it the
 * scheduling variable with `set_schedule(p)`: the gains are a share of the way between the two grid
 * points about p, linearly, and clamped to the grid outside it. Every tick form, the limits, `track`,
 * `back_calculate`, and the operating point are the unscheduled law's, which this derives from.
 *
 * @code
 * static constinit Law<kTable, float> law;
 * if (!law.set_schedule(speed)) { } // refused (a NaN speed): the law keeps its gains
 * const float u = law.step(r, y);
 * @endcode
 *
 * The command stays continuous as the gains move. A PID's integral state is its I term, Kᵢ·∫e in
 * u's units, which a change of gains leaves as it is. An LQ law's integrators hold ξ = ∫e, so after
 * each blend ξ moves through the new gain's (∂u/∂ξ)⁺ to keep K_ξ·ξ, their share of the command, as
 * it was. The state feedback and the target's feedforward move with the table, as the plant does.
 * A filter's model and gain move with it too, and its estimate stays where it is, d̂ included, as the
 * model moves with the plant: only the next prediction and correction change. A Kalman design's observer blends the whitener its `nis()` reads.
 *
 * @par A table of MPC designs
 * The law runs the design of the grid point nearest p, and `set_schedule(p)` switches it where p
 * passes the boundary halfway to the next point, by more than the table's `SwitchHysteresis` where
 * it has one. There is one `MPC`, whose QP, target, operating point, and filter's model and gain the
 * switch replaces with the new design's, a copy: no QP is formed and no matrix factored. What the law
 * remembers is in the plant's own units and stays:
 * - the input applied, from which the next move starts, so the command moves by what the new
 *   design's plan asks, inside the limits on `u` and its rate;
 * - the filter's estimate of the state, and an input target set;
 * - the limits in force, a `set_limits` included, and the solver's warm start. The softness is the design's in force, which the getter
 *   returns with the limits: after a switch between designs of another softness, read the option again before you set it.
 *
 * The estimate of a disturbance, d̂, moves on a switch. It holds what the model leaves out of the
 * plant, and the next model leaves out something else, so the law takes the d̂ with which that model
 * predicts the same motion and the same reading as the last one did, from the input applied. A loop at
 * rest stays at rest, and one in motion keeps the motion the filter saw. The state's estimate moves
 * with it where d̂ alone cannot do that: with an `OutputDisturbance`, with an input's delay states, which
 * hold u + d̂, and where a state that is not measured rests elsewhere on the next model. The law takes
 * the plant not to have changed at the switch, as it has not where the variable crosses the middle
 * between two points. A plant that does jump with the variable, such as a gear shift, is learned by d̂
 * again. With fewer disturbances than readings, no estimate may match both the motion and every
 * reading, and the law takes the closest. A d̂ past its `DisturbanceLimits` is clamped at the next update.
 * Before the first reading, and after a reset, a switch leaves the estimate as it was given. Where you start
 * the filter with a d̂ of your own, `estimator.reset(x0, d0)`, call `set_schedule(p)` first.
 *
 * The tick that switches costs the copy, and its QP starts from the last active set, whose rows mean
 * the same in every design. `active_point()` is the point whose design runs. A point or a filter's gain set by hand lasts until the next switch. With
 * an `InvariantSet` each design's plan stays feasible under that design alone: a switch may leave the
 * state outside the next design's set, and `last_qp_status()` says so.
 *
 * | Member | What it is |
 * | --- | --- |
 * | `set_schedule(p)` | interpolates the gains at the scheduling variable p, clamped to the grid, or switches an MPC to the design nearest p; false, nothing changed, for a p that is not finite or a law that is not `valid()` |
 * | `schedule()` | the scheduling variable in force, clamped to the grid: point 0's until the first `set_schedule` |
 * | `active_point()` | the index of the grid point whose design runs (a table of `design::mpc` designs) |
 * | `set_gains(table)` | installs another table of the same type, at the scheduling variable in force (`::Tunable` and `::Dense`, and not of an MPC's) |
 * | the unscheduled law's | the tick, `track`, `back_calculate`, the limits and their getters, and the rest, except its `set_gains`: the gains are the table's |
 *
 * `Law<kTable, T>` holds the table as constants of the type, in flash, and runs a `::Tunable` of the
 * union of the points' structures, the gains in force in RAM: an MPC's table holds every design's QP
 * in flash, and its law one of them in RAM. `::Tunable` and `::Dense` hold the table as members, beside
 * the law on dense members.
 *
 * @note Compare with MATLAB®'s Varying PID Controller block, whose I gain sits before its integrator
 *       for the same reason.
 *
 * @tparam Live  The law that runs: the family's runtime the table's gains go to
 * @tparam Table The table's slot: a member (detail::HeldValue) or a constant of the type
 *               (detail::TypeConstant) of a detail::GainTable or a detail::RegimeTable
 */
template<typename Live, typename Table>
class Scheduled : public Live {
    using Held = damp::remove_cvref_t<decltype(damp::declval<const Table&>().value())>; ///< The table: a detail::GainTable, or a detail::RegimeTable
    using T = Held::Scalar;                                                             ///< The runtime's scalar
    using Design = Held::point_design;                                                  ///< The point's design type
    using Family = detail::schedule_family<Design>;                                     ///< What the family schedules
    static constexpr size_t NP = Held::kPoints;                                         ///< Grid points
    static constexpr bool   kSelects = Held::selects;                                   ///< The law runs one point's design, not a blend

    using Active = damp::conditional_t<kSelects, detail::ActivePoint, detail::NoActivePoint>; ///< The point whose design runs, or none

    [[no_unique_address]] Table  table_{};  ///< The points and the gains: members, or no storage on a `constexpr` table's Law
    T                            p_{};      ///< The scheduling variable in force, clamped to the grid
    [[no_unique_address]] Active active_{}; ///< The point whose design runs (kSelects)

public:
    /** @brief Constructs a law with no table: `valid()` is false until a table is assigned. */
    constexpr Scheduled() = default;

    /**
     * @brief Runs a table of `design::schedule`, in any scalar, at its first point.
     *
     * A failed table, or one with two points the runtime's scalar does not tell apart, does not
     * compile when it is constant-evaluated, the error naming its status (`invalid_parameter` for the
     * points), and at run time leaves `valid()` false.
     */
    template<typename D, typename U>
        requires damp::is_same_v<detail::design_in<D, T>, Design>
    constexpr Scheduled(const design::ScheduleResult<D, NP, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Live(start(result)), table_(table_of(result)), p_(static_cast<T>(result.points(0))) {
        const design::DesignStatus status = detail::table_status_in<T>(result);
        if (status != design::DesignStatus::ok && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(status); // constant-evaluated (constinit / constexpr): a failed table does not compile
        }
    }

    // ---- the schedule -------------------------------------------------------------------

    /**
     * @brief Interpolates the gains at the scheduling variable @p p, or switches an MPC to the design
     *        nearest it, from the next tick on.
     *
     * The gains are a share of the way between the two grid points about @p p, each entry linearly,
     * and a @p p outside the grid takes the nearest end's. The command stays continuous: a PID's I
     * term stays, and an LQ law's integrators keep their share of the command. An MPC keeps the design
     * it runs until @p p passes a boundary, and then the next move starts from the input applied.
     *
     * @return false, nothing changed, for a @p p that is not finite, on a law that is not `valid()`,
     *         and where the live law refuses the gains (an LQ gain whose integrators' maps cannot be
     *         formed)
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_schedule(T p) {
        if (!damp::isfinite(p) || !Live::valid()) {
            return false;
        }
        const Held& tab = table_.value();
        const T     at = damp::clamp(p, tab.points(0), tab.points(NP - 1));
        if constexpr (kSelects) {
            const size_t next = tab.select(at, active_.point);
            if (next != active_.point && !Family::install(static_cast<Live&>(*this), tab.regimes[next])) {
                return false;
            }
            active_.point = next;
        } else {
            size_t seg = 0;
            for (size_t k = 1; k + 1 < NP; ++k) {
                seg += static_cast<size_t>(at >= tab.points(k));
            }
            const T t = damp::clamp((at - tab.points(seg)) * tab.inv_span(seg), T{0}, T{1});
            if (!Family::install(static_cast<Live&>(*this), Family::blend(tab.gains[seg], tab.gains[seg + 1], t))) {
                return false;
            }
        }
        p_ = at;
        return true;
    }

    /** @brief Returns the index of the grid point whose design runs, 0 until a `set_schedule` switches it (a table of `design::mpc` designs). */
    [[nodiscard]] constexpr size_t active_point() const
        requires(kSelects)
    {
        return active_.point;
    }

    /** @brief Returns the scheduling variable in force, clamped to the grid: the first point's until the first `set_schedule`. */
    [[nodiscard]] constexpr T schedule() const { return p_; }

    /**
     * @brief Installs another table of the same type, in any scalar, at the scheduling variable in
     *        force: its gains, with the limits and the law's memory kept. A law that is not `valid()`
     *        starts as one built from the table, with its limits.
     *
     * Absent on `Law<kTable, T>`, whose table is constants of the type.
     *
     * @return false, nothing changed, for a failed table, one with two points the runtime's scalar
     *         does not tell apart, one for another `sample_time()` than a running law's, or gains the
     *         live law refuses
     */
    template<typename D, typename U>
        requires(!Table::constant && !kSelects && damp::is_same_v<detail::design_in<D, T>, Design>)
    [[nodiscard]] constexpr bool set_gains(const design::ScheduleResult<D, NP, U>& result) {
        if (detail::table_status_in<T>(result) != design::DesignStatus::ok) {
            return false;
        }
        if (!Live::valid()) {
            *this = Scheduled(result);
            return Live::valid();
        }
        if (detail::design_period<T>(result.designs[0]) != Live::sample_time()) {
            return false; // the points agree in theirs (same_rest)
        }
        const Held before = table_.value();
        const T    p = p_;
        table_.set(detail::gain_table_of<T>(result));
        if (!set_schedule(p)) {
            table_.set(before);
            return false;
        }
        return true;
    }

private:
    /** @brief The live law at the table's first point: built from its design, or not valid() for a table that does not run in T. */
    template<typename D, typename U>
    [[nodiscard]] static constexpr Live start(const design::ScheduleResult<D, NP, U>& result) {
        if (detail::table_status_in<T>(result) != design::DesignStatus::ok) {
            return Live{};
        }
        if constexpr (kSelects) {
            return Live(detail::design_for<Live, T>(result.designs[0])); // an MPC's Law holds no rows for a limit on u its designs leave out
        } else {
            return Live(damp::as<T>(result.designs[0]));
        }
    }

    /** @brief The table's slot from @p result: the points and gains in T as members, or nothing where they are constants of the type. */
    template<typename D, typename U>
    [[nodiscard]] static constexpr Table table_of(const design::ScheduleResult<D, NP, U>& result) {
        if constexpr (Table::constant) {
            static_cast<void>(result);
            return Table{};
        } else {
            return Table(detail::schedule_table_of<Live, T>(result));
        }
    }
};

namespace detail {

/** @brief The table's runtime on dense members: the point's design's ::Dense, the table as members. */
template<typename D, size_t NP, typename T, typename Live = law_dense<design_type<D>, T>::type>
using scheduled_dense_t = Scheduled<Live, HeldValue<schedule_table_t<Live, D, NP, T>>>;

/** @brief The runtime of the `constexpr` table @p Res: a ::Tunable on the union of the points' structures, and the table as constants of the type. */
template<const auto& Res, typename T, typename Live = law_runtime<schedule_envelope<Res>, T, Storage::members>::type>
using scheduled_constant_t = Scheduled<Live, TypeConstant<schedule_table_in<Res, T, Live>>>;

/**
 * @brief A table of designs deploys as Scheduled. Law<kTable, T> holds the table as constants of the
 *        type and runs a ::Tunable on the union of the points' structures; ::Tunable and ::Dense hold
 *        the table as members, beside the point design's ::Dense.
 */
template<typename D, size_t NP, typename U>
struct law_family<design::ScheduleResult<D, NP, U>> {
    template<const auto& Res, typename T>
    using dense = scheduled_dense_t<D, NP, T>; ///< On dense members
    template<const auto& Res, typename T>
    using tunable = scheduled_dense_t<D, NP, T>; ///< The table as members: set_gains(table) replaces it
    template<const auto& Res, typename T>
    using constant = scheduled_constant_t<Res, T>; ///< The table as constants of the type
};

} // namespace detail

/** @brief Runs a table on dense members: `Scheduled law{kTable.as<float>()};`. */
template<typename D, size_t NP, typename U>
Scheduled(const design::ScheduleResult<D, NP, U>&) -> Scheduled<typename detail::law_dense<detail::design_type<D>, U>::type, detail::HeldValue<detail::schedule_table_t<typename detail::law_dense<detail::design_type<D>, U>::type, D, NP, U>>>;

} // namespace damp

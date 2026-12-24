// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file access.hpp
 * @brief The one door to a runtime's internals: the members another part of the library reads,
 *        which a user has no use for
 *
 * A runtime keeps such a member private and names detail::Access a friend; the library's internals
 * and the tests read it through Access, and nothing else does. Access names no runtime, so a
 * runtime of every scalar, store, and size befriends it with one declaration, a converting
 * constructor reading another specialization included.
 *
 * | Member | Who reads it |
 * | --- | --- |
 * | `at_command()` | a law reading the deviation a filter stores (KalmanFilter, FixedGainObserver), in place |
 * | `shift_inputs(...)` | Sum and Prefilter, moving the point a disturbance observer's or a filter's inputs are taken about (DOB, the filters) |
 * | `limit_disturbance(...)` | an LQ law and an MPC clamping their filter's d̂ into the law's box (FixedGainObserver) |
 * | `anchor_from_point(...)` | a target anchoring a FixedGainObserver's disturbance on its move from the point |
 * | `schedule_admits(...)`, `take_schedule(...)` | Scheduled, installing a blend of a table's filters on a FixedGainObserver |
 * | `regime(...)`, `take_regime(...)` | Scheduled, putting another design of a table in force on an MPC |
 * | `refit(...)`, `refit_filter(...)` | Scheduled, moving the estimate of an MPC's filter onto another design's model, through the MPC |
 * | `take_prepared(...)` | an MPC's QP (TickSolver), giving its warm-started solver another design's factor and rows |
 * | `active_row(first, last)` | an MPC, on the rows its warm-started solver had active in the last solve |
 * | `limits()`, `take_limits(lim)`, `holds_limit<Kind>` | set_limits(opts...) (design/detail/limit_options.hpp), and the laws that run others, on a law's limits as it stores them |
 * | `same_rows(option)` | set_limits(opts...), on a limit option with a list, a softness, or rows, which are the design's (MPC, MHE) |
 * | `actuator_move()` | the composites, on a law's move limit |
 * | `added_command()` | a sum's to_state_space(), on the design of a law with a filter or a model in it: what its block's states take of the terms' command |
 * | `reference_cut()` | Cascade, on an inner law that a limit inside it kept from its reference: an LQ law with integrators, an MPC, or a cascade |
 * | `model_pole()`, `model_gain()`, `model_gains()`, `delay_samples()`, `commands_in_flight()`, `ring_head()`, `model_states()` | SmithPredictor's converting constructor |
 *
 * Each is a forward, so reading through Access costs nothing.
 */

namespace damp::detail {

/** @brief Reads the members a runtime keeps private for the library's internals (detail::Access is its friend). */
struct Access {
    /** @brief Returns the deviation a filter stores, in place. */
    template<typename F>
    [[nodiscard]] static constexpr decltype(auto) at_command(const F& filter) {
        return filter.at_command();
    }

    /** @brief Takes a runtime's inputs from the next tick on as though they had always been higher by the arguments, with no transient (DOB, Biquad, BiquadCascade, LowPass, FirstOrderSection, FirFilter). */
    template<typename F, typename... A>
    static constexpr decltype(auto) shift_inputs(F& runtime, const A&... args) {
        return runtime.shift_inputs(args...);
    }

    /** @brief Anchors a filter's disturbance on its move from the point (FixedGainObserver::anchor_from_point). */
    template<typename F, typename... A>
    static constexpr void anchor_from_point(F& filter, const A&... args) {
        filter.anchor_from_point(args...);
    }

    /** @brief Clamps a filter's disturbance estimate into the box of the law that runs it (FixedGainObserver::limit_disturbance). */
    template<typename F, typename Box>
    static constexpr void limit_disturbance(F& filter, const Box& lim) {
        filter.limit_disturbance(lim);
    }

    /** @brief Whether a FixedGainObserver's stores have a place for a scheduled blend's model, gain, and whitener (FixedGainObserver::schedule_admits). */
    template<typename F, typename... A>
    [[nodiscard]] static constexpr bool schedule_admits(const F& filter, const A&... args) {
        return filter.schedule_admits(args...);
    }

    /** @brief Installs a scheduled blend's model, gain, and whitener on a FixedGainObserver, its estimate kept (FixedGainObserver::take_schedule). */
    template<typename F, typename... A>
    [[nodiscard]] static constexpr bool take_schedule(F& filter, const A&... args) {
        return filter.take_schedule(args...);
    }

    /** @brief Moves a FixedGainObserver's estimate onto the model it switches to next (FixedGainObserver::refit). */
    template<typename F, typename... A>
    static constexpr void refit(F& filter, const A&... args) {
        filter.refit(args...);
    }

    /** @brief The same through the MPC that runs the filter, which knows the input applied (MPCCore::refit_filter). */
    template<typename L, typename... A>
    static constexpr void refit_filter(L& law, const A&... args) {
        law.refit_filter(args...);
    }

    /** @brief Returns what an MPC takes of its design, for another MPC of its type to put in force (MPCCore::regime). */
    template<typename L>
    [[nodiscard]] static constexpr auto regime(const L& law) {
        return law.regime();
    }

    /** @brief Puts another design's regime in force on an MPC, its memory and its limits kept (MPCCore::take_regime). */
    template<typename L, typename Regime>
    static constexpr void take_regime(L& law, const Regime& next) {
        law.take_regime(next);
    }

    /** @brief Gives a warm-started solver what another has prepared, its last active set kept (WarmStartActiveSetSolver::On::take_prepared). */
    template<typename S>
    static constexpr void take_prepared(S& solver, const S& other) {
        solver.take_prepared(other);
    }

    /** @brief Whether the design @p R says what its block's states take of a command added to its own, added_command(): one without a filter or a model takes nothing. */
    template<typename R>
    static constexpr bool takes_added_command = requires(const R& r) { r.added_command(); };

    /** @brief What the states of a design's to_state_space() take per unit of a command added to its own ahead of the plant (takes_added_command). */
    template<typename R>
    [[nodiscard]] static constexpr auto added_command(const R& r) {
        return r.added_command();
    }

    /** @brief Whether the solver @p S says which rows its last solve had active, active_row(first, last). */
    template<typename S>
    static constexpr bool has_active_rows = requires(const S& solver) { solver.active_row(0U, 0U); };

    /** @brief Whether one of the rows from @p first up to @p last was active in the last solve of a solver that says it (has_active_rows). */
    template<typename S>
    [[nodiscard]] static constexpr bool active_row(const S& solver, size_t first, size_t last) {
        return solver.active_row(first, last);
    }

    /** @brief Whether the law @p L holds a limit of the option kind @p Kind: its holds_limit<Kind>, or true for a law that does not say. */
    template<typename L, typename Kind>
    static constexpr bool holds_limit = [] {
        if constexpr (requires { L::template holds_limit<Kind>; }) {
            return static_cast<bool>(L::template holds_limit<Kind>);
        } else {
            return true;
        }
    }();

    /** @brief Whether the law @p L gives its limits as it stores them, limits(). */
    template<typename L>
    static constexpr bool has_limits = requires(const L& law) { law.limits(); };

    /** @brief Returns the limits in force of a law that has them (has_limits), in their storage: every kind, those it does not hold unbounded. */
    template<typename L>
        requires has_limits<L>
    [[nodiscard]] static constexpr auto limits(const L& law) {
        return law.limits();
    }

    /** @brief Puts a whole storage of limits in force on a law; false, nothing changed, where it refuses them. */
    template<typename L, typename Limits>
    [[nodiscard]] static constexpr bool take_limits(L& law, const Limits& lim) {
        return law.take_limits(lim);
    }

    /** @brief Whether what the limit option @p o holds beside its box, a list, a softness, or rows, is what the law's design has: its same_rows(o), or true for a law whose limits are boxes alone. */
    template<typename L, typename Option>
    [[nodiscard]] static constexpr bool same_rows(const L& law, const Option& o) {
        if constexpr (requires { law.same_rows(o); }) {
            return law.same_rows(o);
        } else {
            static_cast<void>(law);
            static_cast<void>(o);
            return true;
        }
    }

    /** @brief Whether the law @p L gives the box on one tick's move, actuator_move(). */
    template<typename L>
    static constexpr bool has_actuator_move = requires(const L& law) { law.actuator_move(); };

    /** @brief Returns the box on one tick's move of a law that has one (has_actuator_move). */
    template<typename L>
    [[nodiscard]] static constexpr auto actuator_move(const L& law) {
        return law.actuator_move();
    }

    /** @brief Whether the law @p L says that a limit inside it kept it from its reference, reference_cut(): a Cascade, or an LQ law or an MPC with a limit on a state or an output that it can tell. */
    template<typename L>
    static constexpr bool has_reference_cut = requires(const L& law) { law.reference_cut(); };

    /** @brief Returns whether a limit inside the law kept it from its reference (has_reference_cut). */
    template<typename L>
    [[nodiscard]] static constexpr bool reference_cut(const L& law) {
        return law.reference_cut();
    }

    /** @brief Returns a SmithPredictor's model pole a. */
    template<typename P>
    [[nodiscard]] static constexpr auto model_pole(const P& p) {
        return p.model_pole();
    }

    /** @brief Returns a SmithPredictor's model gain b. */
    template<typename P>
    [[nodiscard]] static constexpr auto model_gain(const P& p) {
        return p.model_gain();
    }

    /** @brief Returns a SmithPredictor's model gains with the delay, fresh and stale. */
    template<typename P>
    [[nodiscard]] static constexpr auto model_gains(const P& p) {
        return p.model_gains();
    }

    /** @brief Returns a SmithPredictor's delay in whole samples. */
    template<typename P>
    [[nodiscard]] static constexpr auto delay_samples(const P& p) {
        return p.delay_samples();
    }

    /** @brief Returns a SmithPredictor's last `N + 1` commands, in place. */
    template<typename P>
    [[nodiscard]] static constexpr decltype(auto) commands_in_flight(const P& p) {
        return p.commands_in_flight();
    }

    /** @brief Returns the slot of a SmithPredictor's newest command. */
    template<typename P>
    [[nodiscard]] static constexpr auto ring_head(const P& p) {
        return p.ring_head();
    }

    /** @brief Returns a SmithPredictor's model outputs ŷ and ŷ_d as it holds them: from its operating point, on one about a point. */
    template<typename P>
    [[nodiscard]] static constexpr auto model_states(const P& p) {
        return p.model_states();
    }
};

} // namespace damp::detail

namespace damp::design::detail {

using ::damp::detail::Access; // a sum's block reads its law's result through it

} // namespace damp::design::detail

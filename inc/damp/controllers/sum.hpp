// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sum.hpp
 * @brief Adds terms to a law's command, behind one clamp: design::augment and design::feedforward →
 *        design::SumResult → Sum.
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/controllers/feedforward.hpp" // IWYU pragma: export (design::feedforward with a matrix gives its result)
#include "damp/design/actuator_limits.hpp"  // IWYU pragma: export
#include "damp/design/detail/law_loop.hpp"
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/filters/fir.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

namespace detail {

/** @brief The design @p R has a block, to_state_space(): a linear law's, a filter's, or a disturbance observer's. A repetitive controller has none, as its states are its period's samples. */
template<typename R>
concept has_block = requires(const R& r) { r.to_state_space(); };

/**
 * @brief The map from what the law of the design @p r reads, @p NZ readings, to the output the terms beside it
 *        read: the reading of a SISO law, or the output an LQ law tracks (tracked_map), without the feedthrough
 *        on a measured state
 */
template<size_t NZ, typename R>
[[nodiscard]] constexpr auto output_read_by_terms(const R& r) {
    if constexpr (requires { r.tracked_map(0, 0); }) {
        constexpr size_t                                                   NX = R::kEstimated ? NZ : R::kStates; // the delay states after the plant's give no output
        Matrix<1, NZ, damp::remove_cvref_t<decltype(r.tracked_map(0, 0))>> out{};
        for (size_t i = 0; i < NX; ++i) {
            out(0, i) = r.tracked_map(0, i);
        }
        return out;
    } else {
        static_assert(NZ == 1, "A SISO law has one reading.");
        return Matrix<1, 1, design_scalar_t<R>>::identity();
    }
}

/** @brief The law of the design @p r as a part of a sum, on its own inputs. */
template<typename R>
[[nodiscard]] constexpr auto summed_law(const R& r) {
    const auto                                      law = r.to_state_space();
    SummedPart<damp::remove_cvref_t<decltype(law)>> out{.law = law};
    if constexpr (Access::takes_added_command<R>) {
        out.others = Access::added_command(r);
    }
    return out;
}

/**
 * @brief The term of the design @p r as a part of the sum on [r; z], @p y the map from z to the output: a term on
 *        the error, a feedforward of r, or a disturbance observer, which takes off its estimate and is told
 *        the plant's input, its own command among it
 */
template<size_t NZ, typename R, typename T>
[[nodiscard]] constexpr auto summed_term(const R& r, const Matrix<1, NZ, T>& y) {
    const auto       block = damp::as<T>(r.to_state_space());
    constexpr size_t NX = decltype(block)::states;

    SummedPart<StateSpace<NX, 1 + NZ, 1, T>> out{.law = {.A = block.A, .C = block.C, .Ts = block.Ts}};
    if constexpr (observer_design<R>) {
        const Matrix<NX, 1, T> Bu = mat::block<NX, 1>(block.B, 0, 0);
        out.others = Bu;
        out.law.A = Matrix<NX, NX, T>(block.A - (Bu * block.C));
        mat::block<NX, NZ>(out.law.B, 0, 1) = Matrix<NX, NZ, T>(Matrix<NX, 1, T>(mat::block<NX, 1>(block.B, 0, 1) - (Bu * block.D(0, 1))) * y);
        out.law.C = -block.C;
        mat::block<1, NZ>(out.law.D, 0, 1) = Matrix<1, NZ, T>(y * -block.D(0, 1));
    } else {
        mat::block<NX, 1>(out.law.B, 0, 0) = mat::block<NX, 1>(block.B, 0, 0);
        out.law.D(0, 0) = block.D(0, 0);
        if constexpr (decltype(block)::inputs == 2) {
            mat::block<NX, NZ>(out.law.B, 0, 1) = Matrix<NX, NZ, T>(mat::block<NX, 1>(block.B, 0, 1) * y);
            mat::block<1, NZ>(out.law.D, 0, 1) = Matrix<1, NZ, T>(y * block.D(0, 1));
        }
    }
    return out;
}

/** @brief The part @p so_far with the terms added to it, one after the other: none left. */
template<typename Part, size_t NZ, typename T>
[[nodiscard]] constexpr Part with_terms(const Part& so_far, const Matrix<1, NZ, T>& /*y*/) {
    return so_far;
}

/** @brief The next one added, then the rest. */
template<typename Part, size_t NZ, typename T, typename Term, typename... Rest>
[[nodiscard]] constexpr auto with_terms(const Part& so_far, const Matrix<1, NZ, T>& y, const Term& term, const Rest&... rest) {
    return with_terms(summed(so_far, summed_term(term, y)), y, rest...);
}

} // namespace detail

/**
 * @brief Holds a law's design, the designs of the terms added to its command, and the limits on the sum, checked together.
 *
 * It deploys as a `Law`, as each of its parts does.
 *
 * @tparam T     The law's scalar
 * @tparam Inner The law's design
 * @tparam Terms The terms' designs
 */
template<typename T, typename Inner, typename... Terms>
struct [[nodiscard]] SumResult {
    static constexpr size_t parts = 1 + sizeof...(Terms);               ///< The law and the terms
    static constexpr size_t kReferences = detail::references_of<Inner>; ///< The reference r

    Inner                    law{};                                   ///< The law's design
    damp::tuple<Terms...>    terms{};                                 ///< The terms' designs, in the call's order
    detail::CommandLimits<T> limits{};                                ///< The limits on the sum, the input the plant gets
    T                        Ts{};                                    ///< [s] The sample period of every part
    bool                     success{false};                          ///< status == DesignStatus::ok
    DesignStatus             status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The law's design, part 0, or the I-th term's, from 1. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        if constexpr (I == 0) {
            return law;
        } else {
            return damp::get<I - 1>(terms);
        }
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        return [&]<size_t... I>(damp::index_sequence<I...> /*terms*/) {
            SumResult<U, decltype(damp::as<U>(law)), decltype(damp::as<U>(damp::get<I>(terms)))...> out{
                .law = damp::as<U>(law),
                .terms = {damp::as<U>(damp::get<I>(terms))...},
                .limits = damp::as<U>(limits),
                .Ts = static_cast<U>(Ts)
            };
            return detail::set_composite_status(out, status); // a filter may lose its poles in U
        }(damp::make_index_sequence<sizeof...(Terms)>{});
    }

    /**
     * @brief Returns the law and its terms as one discrete state-space block from [r; y] to u, what `design::close_loop`
     *        and `design::loop_margins` close on the plant.
     *
     * The runtime's tick with no limit active. y is what the law reads, as in its own block: the state on a
     * law that measures it, and the output its terms read is then C·x. The states are the law's, then each
     * term's in the call's order. A failed design's is the zero system. A sum with a repetitive controller has no block.
     */
    [[nodiscard]] constexpr auto to_state_space() const
        requires(detail::has_block<Inner> && (detail::has_block<Terms> && ...))
    {
        auto out = parts_together().law;
        if (!success) {
            out = {.Ts = Ts};
        }
        return out;
    }

private:
    friend struct detail::Access; // added_command()

    /** @brief The parts' blocks as one (detail::summed). */
    [[nodiscard]] constexpr auto parts_together() const {
        const auto own = detail::summed_law(law);
        const auto y = detail::output_read_by_terms<decltype(own.law)::inputs - 1>(detail::loop_design(law));
        return [&]<size_t... I>(damp::index_sequence<I...> /*terms*/) {
            return detail::with_terms(own, y, damp::get<I>(terms)...);
        }(damp::make_index_sequence<sizeof...(Terms)>{});
    }

    /** @brief What the block's states take per unit of a command added to the sum, where the sum is the law of another. */
    [[nodiscard]] constexpr auto added_command() const { return parts_together().others; }
};

namespace detail {

/** @brief The options design::augment takes. */
using augment_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;

/** @brief The options design::feedforward takes. */
using feedforward_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;

/** @brief Whether a sum takes the law @p R: one command and one reference, and neither an MPC, which plans over the actuator's range, nor a cascade, which has no one reading to give the terms, nor an observer, whose step(y, u) is no law's. */
template<typename R>
inline constexpr bool sum_takes_law = one_command<R> && references_of<R> == 1 && !cascade_design<R> && !requires(const R& r) { point_design(r).mpc; };

/** @brief A design that runs on the error, by step(e) and track(u, e), and about no operating point: a repetitive controller, a PR, or a lead-lag. */
template<typename R>
inline constexpr bool error_term = [] {
    if constexpr (requires(const R& r) { r.gains.lead_samples; }) {
        return true; // its runtime's buffer needs the design itself
    } else if constexpr (one_command<R> && !siso_about_point<R>) {
        return requires(typename law_dense<design_type<R>, double>::type& law, double e) { law.step(e); law.track(e, e); };
    } else {
        return false;
    }
}();

/** @brief Whether design::augment takes the terms @p Terms: one at least, each on the error or a disturbance observer, and one observer at most. */
template<typename... Terms>
inline constexpr bool augment_takes_terms = sizeof...(Terms) > 0 && ((error_term<Terms> || observer_design<Terms>) && ...) && (size_t{0} + ... + (observer_design<Terms> ? size_t{1} : size_t{0})) <= 1;

/** @brief Whether design::feedforward takes @p F as what it runs on the reference: the design of a filter of one signal, or a number, a gain. */
template<typename F>
inline constexpr bool feedforward_takes = damp::is_arithmetic_v<F> || signal_filter_design<F>;

/** @brief Whether design::feedforward takes the law @p R: one with a command and a reference, or more of either, and neither an MPC, which plans over the actuator's range, nor a cascade, which takes it on one of its laws. */
template<typename R>
inline constexpr bool feedforward_takes_law = stage_commands<R> > 0 && references_of<R> > 0 && !cascade_design<R> && !requires(const R& r) { point_design(r).mpc; };

/** @brief Whether @p F is a gain from the @p NR references of a law to its @p NU commands: a matrix with a row for each command and a column for each reference. */
template<typename F, size_t NU, size_t NR>
inline constexpr bool feedforward_matrix = [] {
    if constexpr (damp::MatrixLike<F>) {
        return F::rows() == NU && F::cols() == NR;
    } else {
        return false;
    }
}();

/** @brief Whether the law of the design @p R gives a term beside it y at its operating point: it is about none, or it holds the point's one y (a law on a measured state holds no y). */
template<typename R>
inline constexpr bool sum_point_known = [] {
    using Point = damp::remove_cvref_t<decltype(point_design(damp::declval<const R&>()))>;
    using Runtime = law_dense<design_type<Point>, double>::type;
    if constexpr (requires(const Runtime& held) { held.operating_point(); }) {
        return decltype(damp::declval<const Runtime&>().operating_point().y)::rows() == 1;
    } else {
        return true;
    }
}();

/** @brief The sum of @p law and @p terms under the limits in @p opts: the periods and the limits checked, then @p own, the design call's own check. */
template<typename Inner, typename... Terms, typename... Opts>
[[nodiscard]] constexpr auto sum_of(const Inner& law, const damp::tuple<Terms...>& terms, DesignStatus own, const Opts&... opts) {
    using T = design_scalar_t<Inner>;
    SumResult<T, Inner, Terms...> out{
        .law = law,
        .terms = terms,
        .limits = {.actuator = siso_actuator_limits_of<T>(opts...), .actuator_rate = siso_actuator_rate_limits_of<T>(opts...)},
        .Ts = law_period(law)
    };
    const bool one_period = [&]<size_t... I>(damp::index_sequence<I...> /*terms*/) {
        return (same_period(damp::get<I>(terms).Ts, out.Ts) && ...);
    }(damp::make_index_sequence<sizeof...(Terms)>{});
    return set_composite_status(out, !out.limits.valid() ? DesignStatus::invalid_parameter : (one_period ? own : DesignStatus::invalid_sample_time));
}

/** @brief design::augment's split of its trailing arguments: the terms, @p terms so far, up to the first option, and then the design. */
template<typename Inner, typename... Terms, typename... Opts>
[[nodiscard]] constexpr auto augment_with(const Inner& law, const damp::tuple<Terms...>& terms, const Opts&... opts) {
    constexpr bool kLaw = sum_takes_law<Inner>;
    constexpr bool kTerms = augment_takes_terms<Terms...>;
    check_map_last<Inner>();
    static_assert(
        kLaw || has_actuator_map<Inner>,
        "design::augment(law, terms..., opts...) takes a law with one command and one reference first: a SISO law's design, or an LQ law's of a plant "
        "with one input and one tracked output. An MPC plans its inputs without the terms' share, and a cascade takes the terms on its outer or its inner law."
    );
    static_assert(
        kTerms,
        "design::augment(law, terms..., opts...) adds terms that run beside the law: one disturbance observer (design::dob), and any number that run on the error, "
        "a repetitive controller, a PR, or a lead-lag about no operating point."
    );
    check_siso_options<augment_options, Opts...>();
    if constexpr (kLaw && kTerms) {
        constexpr bool kPoint = (error_term<Terms> && ...) || sum_point_known<Inner>;
        static_assert(
            kPoint,
            "A disturbance observer beside a law about an operating point reads y less the point's, which the law has to hold: "
            "a SISO law does, and an LQ law with a filter (KalmanNoise) on a plant with one output. An LQ law on a measured state holds x and u alone."
        );
        return sum_of(law, terms, DesignStatus::ok, opts...);
    } else {
        return SumResult<double, Inner>{}; // the message says why: nothing further
    }
}

/** @brief The next argument is a term: it joins @p terms. */
template<typename Inner, typename... Terms, typename Next, typename... Rest>
    requires(!design_option<Next>)
[[nodiscard]] constexpr auto augment_with(const Inner& law, const damp::tuple<Terms...>& terms, const Next& next, const Rest&... rest) {
    return [&]<size_t... I>(damp::index_sequence<I...> /*terms*/) {
        return augment_with(law, damp::tuple<Terms..., design_alone_t<Next>>{damp::get<I>(terms)..., design_alone(next)}, rest...);
    }(damp::make_index_sequence<sizeof...(Terms)>{});
}

} // namespace detail

/**
 * @brief Designs a law with terms added to its command, a disturbance observer or terms on the error, ahead of the actuator's limits.
 *
 * Adds terms that run beside a law to its command, u = u_fb(r, y) + Σ uᵢ, and clamps the sum. A disturbance
 * observer (`design::dob`) adds the estimate of a disturbance at the plant's input, with its sign changed. A
 * repetitive controller, a PR, or a lead-lag adds its output on the error r − y, such as a PR at a harmonic
 * that a PID leaves. No part winds up behind the clamp, and none takes up what another one pushes.
 *
 * The law has one command and one reference: a SISO law, or an LQ law of a plant with one input and one
 * tracked output. A term on the error, or an observer, belongs to one loop, an input paired with an output, which a
 * coupled plant does not have: there an LQ law's or an MPC's `InputDisturbance` is the observer. An MPC is refused, as it plans its inputs over the actuator's range without the terms'
 * share, and so is a second law with an integral, such as a PID as a term: how two integrals of one error
 * share a command is not determined.
 *
 * Each term is in the feedback loop, so the margins of the law's own design are not the ones of the loop that runs.
 *
 * @code
 * constexpr double     kTs = 1e-3;
 * constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
 * constexpr auto       kDob = design::dob(kPlant, kTs, design::DOBSpec{.bandwidth = 200.0});
 * constexpr auto       kSpeed = design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0});
 * constexpr auto       kDrive = design::augment(kSpeed, kDob, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 *
 * static constinit Law<kDrive, float> drive; // the designs and the limits are constants of the type
 * float u = drive.step(r, y);                // each period: the PID, the observer, the clamp on their sum
 * @endcode
 *
 * @par Options
 * - `ActuatorLimits`: the actuator's, on the sum. Give them here and not to the parts.
 * - `ActuatorRateLimits`: the actuator's, on the sum.
 *
 * It takes no `Require`, and one on the law's design does not cover the terms. `design::loop_margins(plant, kDrive)`
 * measures the loop that runs, terms included. It takes no sum with a repetitive controller, whose model would have a
 * state for each sample of its period: see `design::repetitive` for the condition its loop has to meet.
 *
 * @par Errors
 * - `invalid_sample_time`: a term is designed at another sample period than the law.
 * - `invalid_parameter`: a limit is not a box.
 * - Any status of the law's design or a term's that failed, the law's first.
 *
 * @par Algorithm
 * With @f$v@f$ the input that went out and @f$e = v - \sum u_i@f$ what the clamp cut off, the parts are told
 * shares of @f$e@f$ that add up to it, and each corrects itself on its share by back-calculation, by
 * @f$\min(T_s/T_t, 1)@f$ of it with @f$T_t@f$ its tracking time. The law first gives up what it alone asked
 * past @f$v@f$. The rest of @f$e@f$, which no part asked alone, is shared in proportion to each part's room:
 * a term on the error can give up its own command, down to 0, and the law its own, down to its rest, 0 or the
 * operating point's u, or to @f$v@f$ where that is farther. Each part gives up the same fraction of its room,
 * so the shares add up to @f$e@f$, or to all the room there is where an observer's estimate went past the limit.
 *
 * Shares that add up to @f$e@f$ correct the sum by @f$e@f$ a tick at most, as back-calculation corrects one
 * law. Told of all of @f$e@f$, each part would take the others' excess for its own, and N parts with short
 * tracking times would correct the sum N times over: the input swings to the other limit, and three parts
 * chatter for as long as the clamp lasts. Bounded by its room, no part takes up what another one pushes: a PR
 * does not grow behind the law, and a repetitive controller does not drift against it. The law goes first,
 * as its integral holds the command's level, and a term's memory rings when it is corrected. The observer is
 * told the plant's input instead, which its estimate needs, and so is an estimator in the law.
 *
 * Back-calculation is Åström and Hägglund's. The split between the parts is Damp's own, chosen on runs of a
 * PI beside a PR, two PRs, a repetitive controller, and a lag, at tracking times from Ts to 50 ms.
 *
 * @param law  The design of the law, with one command and one reference
 * @param rest The designs of the terms, at the law's sample period, then the options, in any order, at most one of each kind
 * @return A @ref SumResult, which holds the designs and the limits
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation
 */
template<typename Inner, typename... Rest>
[[nodiscard]] constexpr auto augment(const Inner& law, const Rest&... rest) {
    return detail::augment_with(detail::design_alone(law), damp::tuple<>{}, rest...);
}

/**
 * @brief Designs a law with a feedforward of its reference added to its command, ahead of the actuator's limits.
 *
 * Adds a feedforward of the reference to a law's command, u = F(r) + u_fb(r, y), and clamps the sum, so that a
 * step of the reference moves the actuator at once and the law corrects what is left. F is a gain, such as
 * 1 over the plant's gain at DC, or a filter: a low-pass, a model of your own such as the plant's inverse
 * behind a roll-off (`design::to_coeffs`), or an FIR filter. It is outside the feedback loop: the law answers
 * a disturbance as it does alone, and its margins stay the ones of its own design.
 *
 * The law's integral then holds only what F leaves, the model's error and the disturbance, and it does not
 * take F for a saturation. It still gathers r − y while y is on its way, so a step of r overshoots by that
 * much: a `design::prefilter` ahead of the whole law smooths the step for F and the law alike.
 *
 * The law is a SISO law, or an LQ law with a tracked output. On an LQ law with several commands or references F is a
 * matrix, with a row for each command and a column for each reference: `Matrix{{2.0, 0.0}, {0.1, 1.5}}` for two and
 * two. A filter as F takes a law with one of each. An LQ law with `TrackedOutputs` feeds its reference forward already,
 * at the gain that holds the output there, so give it a filter with a gain of 0 at DC, or none. An MPC is refused, as it plans its inputs over the
 * actuator's range without F's share. For a feedforward from a planned state or trajectory, use
 * `design::state_feedforward` or `design::output_inverse`, and report its command as `back_calculate`'s `u_ff`.
 *
 * @code
 * constexpr double     kTs = 1e-3;
 * constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{5.0}}, .C = Matrix{{1.0}}}; // 5/(s + 10): 0.5 at DC
 * constexpr auto       kSpeed = design::pid(kPlant, kTs, design::LoopShape{.crossover = 5.0});
 * constexpr auto       kDrive = design::feedforward(kSpeed, 1.0 / 0.5, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 *
 * static constinit Law<kDrive, float> drive; // both designs and the limits are constants of the type
 * float u = drive.step(r, y);                // each period: 2·r, the PID, the clamp on their sum
 *
 * // An LQI with two inputs and two references
 * constexpr auto kBoth = design::feedforward(kLqi, Matrix{{2.0, 0.0}, {0.1, 1.5}}, design::ActuatorLimits{.lower = {-12.0, -5.0}, .upper = {12.0, 5.0}});
 * @endcode
 *
 * @par Options
 * - `ActuatorLimits`: the actuator's, on the sum. Give them here and not to the law.
 * - `ActuatorRateLimits`: the actuator's, on the sum. A step of r through a gain steps the command.
 *
 * It takes no `Require`: F is outside the feedback loop, so one on the law's own design covers the loop that runs.
 *
 * @par Errors
 * - `bad_filter`: the filter is not stable.
 * - `invalid_sample_time`: the filter is designed at another sample period than the law.
 * - `invalid_parameter`: a gain that is not finite, or a limit that is not a box.
 * - Any status of the law's design or the filter's that failed, the law's first.
 *
 * @par Algorithm
 * The law is told of the clamp as `design::augment` tells it: of the part of what the clamp cut off that takes
 * its own command toward 0, or the operating point's u, and by no more than takes it there. The rest is F's,
 * which has nothing to unwind, as a stable filter does not wind up. Told of all of it, a law with a short
 * tracking time would discharge its integral by F's excess, and take as long to charge it again. With several commands
 * each one's cut is split so, and the law is told of them all at once.
 *
 * @param law  The design of the law, with a reference or several
 * @param ff   The gain from r to u, a number, or the design of a filter at the law's sample period; with several commands or references a matrix
 * @param opts Trailing options, in any order, at most one of each kind
 * @return A @ref SumResult, which holds both designs and the limits, or with a matrix a @ref FeedforwardResult
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), ch. 5: feedforward
 */
template<typename LawDesign, typename Forward, typename... Opts>
[[nodiscard]] constexpr auto feedforward(const LawDesign& law, const Forward& ff, const Opts&... opts) {
    using Inner = detail::design_alone_t<LawDesign>;
    constexpr size_t NU = detail::stage_commands<Inner>;
    constexpr size_t NR = detail::references_of<Inner>;
    constexpr bool   kLaw = detail::feedforward_takes_law<Inner>;
    constexpr bool   kOne = NU <= 1 && NR <= 1;
    constexpr bool   kForward = !kOne || detail::feedforward_takes<Forward>;
    constexpr bool   kMatrix = kOne || detail::feedforward_matrix<Forward, NU, NR>;
    detail::check_map_last<Inner>();
    static_assert(
        kLaw || detail::has_actuator_map<Inner>,
        "design::feedforward(law, ff, opts...) takes a law with a reference first: a SISO law's design, or an LQ law's with a tracked output (TrackedOutputs{i}, or an IntegralAction). "
        "An MPC plans its inputs without the feedforward's share, and a cascade takes it on its outer or its inner law."
    );
    static_assert(
        kForward,
        "design::feedforward(law, ff, opts...) runs ff on the reference: a number, the gain from r to u, or a filter's design, a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter."
    );
    static_assert(
        !kLaw || kMatrix,
        "design::feedforward(law, F, opts...) takes the gain from the references to the commands of a law with several of either as a Matrix, with a row for each command and a column for each reference: "
        "Matrix{{2.0, 0.0}, {0.1, 1.5}} for two and two."
    );
    detail::check_command_options<NU, detail::feedforward_options, Opts...>();
    if constexpr (kLaw && !kOne && kMatrix) {
        using T = detail::design_scalar_t<Inner>;
        FeedforwardResult<T, Inner, NU, NR> out{.law = detail::design_alone(law), .gain = damp::as<T>(ff), .limits = detail::command_limits_of<NU, T>(opts...), .Ts = detail::law_period(law)};
        return detail::set_composite_status(out, (out.limits.valid() && mat::all_of(out.gain, [](const T& v) { return damp::isfinite(v); })) ? DesignStatus::ok : DesignStatus::invalid_parameter);
    } else if constexpr (kLaw && kOne && kForward) {
        constexpr bool kPoint = detail::sum_point_known<Inner>;
        static_assert(
            kPoint,
            "A feedforward beside a law about an operating point runs on r less the point's y, which the law has to hold: "
            "a SISO law does, and an LQ law with a filter (KalmanNoise) on a plant with one output. An LQ law on a measured state holds x and u alone."
        );
        if constexpr (damp::is_arithmetic_v<Forward>) {
            using T = detail::design_scalar_t<Inner>;
            const T         gain = static_cast<T>(ff);
            FirResult<1, T> tap{.b = {gain}, .n_taps = 1, .Ts = detail::law_period(law)}; // a filter with one tap
            static_cast<void>(detail::set_status(tap, damp::isfinite(gain) ? DesignStatus::ok : DesignStatus::invalid_parameter));
            return detail::sum_of(detail::design_alone(law), damp::tuple<FirResult<1, T>>{tap}, DesignStatus::ok, opts...);
        } else {
            return detail::sum_of(detail::design_alone(law), damp::tuple<Forward>{ff}, detail::signal_filter(ff).stable ? DesignStatus::ok : DesignStatus::bad_filter, opts...);
        }
    } else {
        return SumResult<double, Inner>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

/** @brief A sum's members, counted by hand, since the count by braces is ambiguous on a tuple of one term: with_members does not compile on another number. */
template<typename T, typename Inner, typename... Terms>
inline constexpr size_t member_count<design::SumResult<T, Inner, Terms...>> = 6;

/** @brief What a sum reads of its design beside its parts: its period. */
template<typename T, SisoShape Siso = SisoShape{}>
struct SumSet {
    static constexpr SisoShape siso = Siso;            ///< The limits held
    static constexpr Checked   checked = Siso.checked; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T Ts{}; ///< [s] The sample period

    /** @brief The set of the design @p res. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<SumSet> of(const R& res) {
        return SumSet{.Ts = static_cast<T>(res.Ts)};
    }
};

/** @brief A sum's term is a disturbance observer. */
template<typename P>
concept ObserverTerm = requires(const P& term) { term.disturbance_estimate(); };

/** @brief A sum's term is a feedforward, a filter on the reference: it follows no command (track), as a term on the error does. */
template<typename P>
concept FeedforwardTerm = !ObserverTerm<P> && !requires(P& term) { term.track(0.0F, 0.0F); };

} // namespace detail

/**
 * @brief Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator.
 *
 * Call it as you call the law: `step(r, y)`. Where the law does not read y itself, as an LQ law that reads
 * the state, y comes first and the law's own reading after it: `step(r, y, x)`. Beside a feedforward alone,
 * which reads r and no y, the tick is the law's own: `step(r, x)`.
 *
 * @code
 * static constinit Law<kDrive, float> drive; // kDrive = design::augment(kSpeed, kDob, design::ActuatorLimits{…})
 * float u = drive.step(r, y);                // each period: the input for the plant, inside the limits
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, y), step(r, y, m), step(r, m) | one tick: the law, the terms, then the limits on their sum |
 * | track(u, r, y), track(u, r, y, m), track(u, r, m) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the limits changed it |
 * | actuator_limits(), actuator_rate_limits() | the limits on the sum; the law's own are `law().actuator_limits()` |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | last_command() | the last input returned |
 * | saturated() | whether that input is at a limit, on it or on its rate |
 * | last_status() | what the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one |
 * | operating_point(), set_operating_point(op) | the law's point, and moves it |
 * | valid(), sample_time() | whether every part runs; their sample period |
 * | reset() | every part at rest |
 * | set_gains(res) | installs another design of the same parts, or nothing; the terms move with the law's point as on `set_operating_point` |
 * | law(), `part<I>()` | the law; the I-th term, from 1, with its own functions, such as an observer's estimate; a feedforward is `part<1>()` |
 *
 * @par Anti-windup
 * The parts learn once a tick what the clamp cut off, each its share (`design::augment`, Algorithm), at the
 * start of the next `step` or with `back_calculate`. Between the two, `law().i_term()` still shows the
 * integral before that.
 *
 * @par Handing over
 * With `track(u, …)` the law tracks what the terms leave of u, so the next `step` at the same arguments
 * starts from u. A term on the error starts from 0, and a repetitive controller then adds the correction it
 * had learned. A disturbance observer keeps estimating while another source drives the plant. A feedforward rests
 * at r, with its gain at DC times r.
 *
 * @par About an operating point
 * The law alone adds the point's u. A disturbance observer runs on u and y less the point's, and a feedforward
 * on r less the point's y, so at the point the plant gets the point's u. The limits are absolute.
 *
 * `set_operating_point(op)` moves the law as its own `set_operating_point` does, a PID's command by the
 * change of the point's u, and takes the observer and the feedforward along with no transient: the observer's
 * estimate stays where it is, and a feedforward moves at once by its gain at DC times the change of r less the
 * point's y. So a feedforward at the plant's inverse gain takes back a PID's move on a new point at rest on the
 * plant, and the input stays where it is.
 *
 * @see design::augment, design::feedforward
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the designs and the limits live, set by `Law<kRes, T>` or deduced from the design
 * @tparam N     The number of parts, the law and its terms
 */
template<typename T, typename Store, size_t N>
class Sum : public detail::ClampedComposite<Sum<T, Store, N>, T, Store, N> {
    using Core = detail::ClampedComposite<Sum, T, Store, N>;
    friend Core; // its report() and rest()
    using Core::cmd_;
    using Inner = Core::Inner; ///< The law

    /** @brief The law reads @p M alone after r: its tick is not one of y and M, as a PID's step(r, y, dt) is. */
    template<typename M>
    static constexpr bool kOwnReading = requires(Inner& in, T r, const M& m) { in.step(r, m); } && !requires(Inner& in, T r, const M& m) { in.step(r, r, m); };

    /** @brief The term @p P unwinds against the clamp: a term on the error. An observer is told the plant's input, and a feedforward has nothing to unwind. */
    template<typename P>
    static constexpr bool kUnwinds = !detail::ObserverTerm<P> && !detail::FeedforwardTerm<P>;

    /** @brief A term runs on a difference from the law's operating point: a disturbance observer, on y and u less the point's, or a feedforward, on r less its y. */
    static constexpr bool kTermAbout = Core::kPoint && []<size_t... I>(damp::index_sequence<I...> /*terms*/) {
        return (!kUnwinds<typename Store::template sub<I + 1, void>> || ...);
    }(damp::make_index_sequence<N - 1>{});

    /** @brief A term unwinds against the clamp (kUnwinds), and shares what it cut off with the law. */
    static constexpr bool kShares = []<size_t... I>(damp::index_sequence<I...> /*terms*/) {
        return (kUnwinds<typename Store::template sub<I + 1, void>> || ...);
    }(damp::make_index_sequence<N - 1>{});

    /** @brief Every term is a feedforward, which reads r alone: beside a law on its own reading, nothing reads y. */
    static constexpr bool kForwardOnly = []<size_t... I>(damp::index_sequence<I...> /*terms*/) {
        return (detail::FeedforwardTerm<typename Store::template sub<I + 1, void>> && ...);
    }(damp::make_index_sequence<N - 1>{});

    // ---- members ------------------------------------------------------------------------

    damp::array<T, N> asked_{}; ///< Each part's last command, the law's first

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Sum() { rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Sum(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {
        rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the law, the terms, and the limits on their sum, and returns the input for the plant.
     *
     * @param r The reference
     * @param y The reading
     * @return The input, inside the limits; 0 on a law that is not `valid()`
     */
    [[nodiscard]] constexpr T step(T r, T y)
        requires requires(Inner& in) { in.step(r, y); }
    {
        return tick(r, y, y);
    }

    /** @brief Runs one tick on a law that does not read y: @p y for the terms, then the law's own reading @p m, such as the state x. */
    template<typename M>
        requires(kOwnReading<M> && !kForwardOnly)
    [[nodiscard]] constexpr T step(T r, T y, const M& m) {
        return tick(r, y, m);
    }

    /** @brief Runs one tick on a law that does not read y, beside a feedforward, which reads none either: the law's own reading @p m, such as the state x. */
    template<typename M>
        requires(kOwnReading<M> && kForwardOnly)
    [[nodiscard]] constexpr T step(T r, const M& m) {
        return tick(r, T{0}, m); // which no term reads
    }

    /**
     * @brief Takes the place of `step(r, y)` while another source drives the plant, so that the next input
     *        starts from @p u.
     *
     * @param u The input applied to the plant
     * @param r The reference
     * @param y The reading
     */
    constexpr void track(T u, T r, T y)
        requires requires(Inner& in) { in.track(u, r, y); }
    {
        follow(u, r, y, y);
    }

    /** @brief Takes the place of `step(r, y, m)` while another source drives the plant. */
    template<typename M>
        requires(kOwnReading<M> && !kForwardOnly)
    constexpr void track(T u, T r, T y, const M& m) {
        follow(u, r, y, m);
    }

    /** @brief Takes the place of `step(r, m)` while another source drives the plant. */
    template<typename M>
        requires(kOwnReading<M> && kForwardOnly)
    constexpr void track(T u, T r, const M& m) {
        follow(u, r, T{0}, m); // which no term reads
    }

    // ---- the point and the gains --------------------------------------------------------

    /**
     * @brief Moves the law to another operating point, from the next tick on, as the law's own
     *        `set_operating_point` does; a disturbance observer's estimate stays where it is.
     *
     * @return False, nothing changed, where the law refuses the point
     */
    template<typename Point>
        requires requires(Core& core, const Point& op) { core.set_operating_point(op); }
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        return carrying_terms([&] { return Core::set_operating_point(op); });
    }

    /**
     * @brief Installs another design of the same parts, from the next tick on: the limits (`set_limits`) and the
     *        memory stay, and a disturbance observer's estimate stays where it is when the law's point moves.
     *
     * @return False, nothing changed, for a design a part refuses
     */
    template<detail::composite_result R>
        requires requires(Core& core, const R& r) { core.set_gains(r); }
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        return carrying_terms([&] { return Core::set_gains(result); });
    }

    // ---- parts --------------------------------------------------------------------------

    using Core::law;

private:
    // ---- the tick's parts ---------------------------------------------------------------

    /** @brief One tick on the reading @p y for the terms, and @p m for the law. */
    template<typename M>
    [[nodiscard]] constexpr T tick(T r, T y, const M& m) {
        if (!this->valid()) {
            return T{0};
        }
        this->settle();
        asked_[0] = law().step(r, m);
        each_term([&](auto& term, T& asked) {
            using Term = damp::remove_cvref_t<decltype(term)>;
            if constexpr (detail::ObserverTerm<Term>) {
                asked = term.step(about(y), T{0});
            } else if constexpr (detail::FeedforwardTerm<Term>) {
                asked = term.step(about(r));
            } else {
                asked = term.step(r - y);
            }
        });
        this->pending_ = true;
        return cmd_.emit(total());
    }

    /** @brief track's tick: the terms on the error from 0, a feedforward at rest at @p r, the observer as it is, and the law on what they leave of @p u. */
    template<typename M>
    constexpr void follow(T u, T r, T y, const M& m) {
        if (!this->valid()) {
            return;
        }
        this->settle();
        asked_[0] = cmd_.saturate(u);
        each_term([&](auto& term, T& asked) {
            using Term = damp::remove_cvref_t<decltype(term)>;
            if constexpr (detail::ObserverTerm<Term>) {
                asked = term.step(about(y), T{0});
            } else if constexpr (detail::FeedforwardTerm<Term>) {
                static_cast<void>(term.reset(about(r))); // the arguments are the application's to check
                asked = term.step(about(r));
            } else {
                asked = T{0};
                term.track(asked, r - y);
            }
            asked_[0] -= asked;
        });
        law().track(asked_[0], r, m);
        cmd_.hand_over(u);
        tell_parts(u, T{0}, T{0});
    }

    /** @brief @p on(term, its command) for each term. */
    template<typename On>
    constexpr void each_term(const On& on) {
        [&]<size_t... I>(damp::index_sequence<I...> /*terms*/) {
            const auto one = [&](auto&& term, T& asked) { on(term, asked); };
            (one(this->template part<I + 1>(), asked_[I + 1]), ...);
        }(damp::make_index_sequence<N - 1>{});
    }

    /** @brief @p y, a reading or the reference, less the operating point's y, formed once; as it is without a point. */
    [[nodiscard]] constexpr T about(T y) const {
        if constexpr (Core::kPoint) {
            return detail::formed(y - law().operating_point().y(0));
        } else {
            return y;
        }
    }

    /**
     * @brief @p move(), which may move the law's point, then the terms that run on a difference from it
     *        taken about the new one with no transient: false where @p move() is
     *
     * Each such term takes its inputs as though they had always been taken about the new point (detail::Access::
     * shift_inputs): an observer's estimate stays where it is, and a feedforward moves at once by its gain at DC
     * times the change of r − y_op.
     */
    template<typename Move>
    [[nodiscard]] constexpr bool carrying_terms(const Move& move) {
        if constexpr (kTermAbout) {
            const bool runs = this->valid(); // a term that has not run starts at rest at the new point
            const auto from = law().operating_point();
            if (!move()) {
                return false;
            }
            const auto to = law().operating_point();
            const T    dy = detail::formed(from.y(0) - to.y(0)); // how far y − y_op moved
            const T    du = detail::formed(from.u(0) - to.u(0));
            each_term([&](auto& term, T /*asked*/) {
                using Term = damp::remove_cvref_t<decltype(term)>;
                if (runs) {
                    if constexpr (detail::ObserverTerm<Term>) {
                        detail::Access::shift_inputs(term, dy, du);
                    } else if constexpr (detail::FeedforwardTerm<Term>) {
                        detail::Access::shift_inputs(term, dy);
                    }
                }
            });
            return true;
        } else {
            return move();
        }
    }

    // ---- anti-windup --------------------------------------------------------------------

    /** @brief The parts' commands together, before the limits. */
    [[nodiscard]] constexpr T total() const {
        T sum = asked_[0];
        for (size_t i = 1; i < N; ++i) {
            sum += asked_[i];
        }
        return sum;
    }

    /** @brief Tells the parts that the plant received @p u_sat, @p u_ff of it added after the sum: what a clamp cut off, past the rounding of the sum. */
    constexpr void report(T u_sat, T u_ff) {
        const T sum = total();
        const T cut = (u_sat - u_ff) - sum;
        const T tol = T{4} * eps<T>() * (damp::abs(u_sat) + damp::abs(u_ff) + damp::abs(sum));
        tell_parts(u_sat, u_sat - u_ff, (damp::abs(cut) > tol) ? cut : T{0});
    }

    /** @brief Tells the parts of @p u_sat, and each of its share of @p cut, off a sum of which @p sent went out (design::augment, Algorithm). */
    constexpr void tell_parts(T u_sat, T sent, T cut) {
        const T at = this->absolute(T{0});
        const T down = damp::min(at, sent); // as far as the law goes: to its rest, or to the input that went out where that is farther
        const T up = damp::max(at, sent);
        T       rest{0}; // what no part asked alone
        T       share{0};
        if constexpr (kShares) {
            const T past = detail::toward(cut, sent - asked_[0], sent - asked_[0]); // what the law alone asked past the input that went out
            const T held = asked_[0] + past;
            rest = cut - past;
            const T own = reach(rest, down - held, up - held);
            T       room = own;
            each_term([&](auto& term, T asked) {
                if constexpr (kUnwinds<damp::remove_cvref_t<decltype(term)>>) {
                    room += reach(rest, -asked, -asked);
                }
            });
            share = (damp::abs(room) > damp::abs(rest)) ? rest / room : T{1}; // the same fraction of every part's room
            law().back_calculate(u_sat, u_sat - held - (share * own));
        } else {
            law().back_calculate(u_sat, u_sat - asked_[0] - detail::toward(cut, down - asked_[0], up - asked_[0])); // the law's room is all there is
        }
        each_term([&](auto& term, T asked) {
            using Term = damp::remove_cvref_t<decltype(term)>;
            if constexpr (detail::ObserverTerm<Term>) {
                term.back_calculate(this->deviation(u_sat));
            } else if constexpr (kUnwinds<Term>) {
                term.back_calculate(asked + (share * reach(rest, -asked, -asked)));
            }
        });
    }

    /** @brief The farthest a part goes in @p cut's direction: down to @p lower or up to @p upper, 0 where its bound is behind it. */
    [[nodiscard]] static constexpr T reach(T cut, T lower, T upper) { return (cut < T{0}) ? damp::min(lower, T{0}) : damp::max(upper, T{0}); }

    /** @brief The record of a law that has run no tick: the input at rest, 0 or the operating point's u. */
    constexpr void rest() {
        asked_ = {};
        asked_[0] = this->absolute(T{0});
        cmd_.hand_over(asked_[0]);
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Inner, typename... Terms>
Sum(const design::SumResult<T, Inner, Terms...>&)
    -> Sum<T, detail::dense_composite_store_t<design::SumResult<T, Inner, Terms...>, T, detail::SumSet<T>>, 1 + sizeof...(Terms)>;

namespace detail {

/** @brief A law with terms or a feedforward added to its command deploys as Sum. */
template<typename U, typename Inner, typename... Terms>
struct law_family<design::SumResult<U, Inner, Terms...>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Sum<T, composite_store_t<Res, T, Gains, SumSet<T>>, 1 + sizeof...(Terms)>; ///< The runtime on a gain store
    /** @brief The period, on the design's limits. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return SumSet<T, siso_shape_of(Res)>::of(Res);
    }
};

} // namespace detail

} // namespace damp

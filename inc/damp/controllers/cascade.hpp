// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cascade.hpp
 * @brief Runs an outer law around an inner one: design::cascade → design::CascadeResult → Cascade.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/cascade_laws.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/detail/separation_design.hpp"
#include "damp/design/driven_references.hpp" // IWYU pragma: export
#include "damp/design/inner_ticks.hpp"       // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/separation.hpp" // IWYU pragma: export
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/detail/masked_gains.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)

namespace damp {

namespace design {

/**
 * @brief Holds the designs of an outer law and of the inner one it commands, checked together.
 *
 * It deploys as a `Law`, as each of its parts does, and it is a law's design itself: the inner one of
 * another cascade, or the law of `design::prefilter`, `design::series`, or `design::actuator_map`.
 *
 * @tparam T     The inner law's scalar
 * @tparam Outer The outer law's design
 * @tparam Inner The inner law's design
 * @tparam ND    The inner references the outer command drives
 */
template<typename T, typename Outer, typename Inner, size_t ND>
struct [[nodiscard]] CascadeResult {
    static constexpr size_t parts = 2;                                  ///< The outer law and the inner one
    static constexpr size_t kReferences = detail::references_of<Outer>; ///< The references the outer law takes
    static constexpr size_t kDriven = ND;                               ///< The inner references its command drives

    Outer                   outer{};                                 ///< The outer law's design
    Inner                   inner{};                                 ///< The inner law's design
    damp::array<size_t, ND> references{};                            ///< The inner references the outer command drives, in its order (DrivenReferences)
    size_t                  inner_ticks{1};                          ///< The inner law's ticks per tick of the outer law (InnerTicks)
    T                       Ts{};                                    ///< [s] The inner law's sample period, at which the cascade ticks
    bool                    success{false};                          ///< status == DesignStatus::ok
    DesignStatus            status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The outer law's design, part 0, or the inner law's, part 1. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        if constexpr (I == 0) {
            return outer;
        } else {
            return inner;
        }
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        CascadeResult<U, decltype(damp::as<U>(outer)), decltype(damp::as<U>(inner)), ND> out = detail::convert<T, U>(*this);
        return detail::set_composite_status(out, status); // an MPC's QP may not factor in U
    }
};

template<typename Outer, typename Inner, typename... Opts>
[[nodiscard]] constexpr auto cascade(const Outer& outer, const Inner& inner, const Opts&... opts);

namespace detail {

/** @brief The options design::cascade takes. */
using cascade_options = option_set<kind::DrivenReferences, kind::InnerTicks, kind::Separation>;

/** @brief A closed inner loop, as design::close_loop returns it: the inner law, with the references driven and the ticks. */
template<typename R>
concept closed_loop_model = requires(const R& r) { r.plant; r.inner; r.loop; r.references; r.inner_ticks; };

/** @brief The design of the law that runs inside @p inner: itself, or a closed loop's inner law, on a plant that is a closed loop itself the cascade of the two. */
template<typename Inner>
[[nodiscard]] constexpr auto cascaded_law(const Inner& inner) {
    if constexpr (!closed_loop_model<Inner>) {
        return design_alone_t<Inner>{design_alone(inner)};
    } else if constexpr (closed_loop_model<damp::remove_cvref_t<decltype(inner.plant)>>) {
        return ::damp::design::cascade(inner.inner, inner.plant);
    } else {
        return cascaded_law(inner.inner);
    }
}

/** @brief The type of cascaded_law's of @p Inner. */
template<typename Inner>
using cascaded_law_t = decltype(cascaded_law(damp::declval<const Inner&>()));

/** @brief Whether design::cascade takes @p Outer as its outer law: a law's design, with one command or more. */
template<typename Outer>
inline constexpr bool cascade_takes_outer = commands_of<Outer> > 0;

/** @brief Whether design::cascade takes @p Inner as its inner law: a law's design with a reference to drive, or such a law's closed loop. */
template<typename Inner>
inline constexpr bool cascade_takes_inner = commands_of<cascaded_law_t<Inner>> > 0 && references_of<cascaded_law_t<Inner>> > 0;

/** @brief Whether the options @p Opts have something to say on @p Inner: a closed loop says itself which references are driven, and on which ticks. */
template<typename Inner, typename... Opts>
inline constexpr bool cascade_options_apply = option_count<kind::DrivenReferences, Opts...> + option_count<kind::InnerTicks, Opts...> == 0 || !closed_loop_model<Inner>;

/** @brief Whether a Separation among @p Opts has both loops to measure: @p Inner is a closed loop. */
template<typename Inner, typename... Opts>
inline constexpr bool separation_has_loops = option_count<kind::Separation, Opts...> == 0 || closed_loop_model<Inner>;

/** @brief Whether a Separation among @p Opts can measure the loop of the outer law @p Outer on @p Inner: a linear law's design, on that closed loop. */
template<typename Outer, typename Inner, typename... Opts>
inline constexpr bool separation_measures_outer = [] {
    if constexpr (option_count<kind::Separation, Opts...> > 0 && closed_loop_model<Inner>) {
        return closes_on<Outer, damp::remove_cvref_t<decltype(damp::declval<const Inner&>().loop)>>;
    } else {
        return true;
    }
}();

/** @brief The inner references driven: a closed loop's, those a DrivenReferences lists, or every one. */
template<typename Inner, typename... Opts>
inline constexpr size_t cascade_driven = [] {
    if constexpr (closed_loop_model<Inner>) {
        return decltype(damp::declval<const Inner&>().references){}.size();
    } else {
        constexpr size_t kListed = listed_by<kind::DrivenReferences, Opts...>;
        return (kListed > 0) ? kListed : references_of<cascaded_law_t<Inner>>;
    }
}();

/** @brief Whether each command of the outer law drives a reference the inner law has. */
template<typename Outer, typename Inner, typename... Opts>
inline constexpr bool cascade_commands_fit = commands_of<Outer> == cascade_driven<Inner, Opts...> && cascade_driven<Inner, Opts...> <= references_of<cascaded_law_t<Inner>>;

/** @brief Whether the inner law's reading says where its references are: one that measures the state about an operating point has no y there, and the outer law's command at its own point gives it. */
template<typename Outer, typename Inner>
inline constexpr bool cascade_point_known = !(reads_state<cascaded_law_t<Inner>> && reference_about_point<cascaded_law_t<Inner>>) || command_about_point<Outer>;

/** @brief The compile-time check of design::cascade's call: each law, then their sizes, the options, and their points. */
template<typename Outer, typename Inner, typename... Opts>
consteval bool check_cascade() {
    constexpr bool kOuter = cascade_takes_outer<Outer>;
    constexpr bool kInner = cascade_takes_inner<Inner>;
    constexpr bool kOptions = cascade_options_apply<Inner, Opts...>;
    constexpr bool kLoops = separation_has_loops<Inner, Opts...>;
    static_assert(kOuter, "design::cascade(outer, inner, opts...) takes the outer law's design first: a SISO law's, an LQ law's, an MPC's, or a composite law's.");
    static_assert(
        kInner,
        "design::cascade(outer, inner, opts...) takes the inner law second, its design or its closed loop (design::close_loop), with a reference for the outer command "
        "to drive: a SISO law, or an LQ law or an MPC with an IntegralAction, a TrackedOutputs, or a disturbance model."
    );
    static_assert(kOptions, "A closed loop (design::close_loop) says which inner references are driven and on how many ticks: give it the DrivenReferences and the InnerTicks, not design::cascade.");
    static_assert(
        kLoops,
        "design::Separation compares the inner loop with the outer one, and an inner law's own design has no plant to close a loop on: give design::cascade the closed loop, "
        "design::close_loop(plant, inner, opts...), that the outer law was designed on."
    );
    if constexpr (kOuter && kInner && kOptions && kLoops) {
        constexpr bool kFits = cascade_commands_fit<Outer, Inner, Opts...>;
        constexpr bool kPoint = cascade_point_known<Outer, Inner>;
        static_assert(
            kFits,
            "design::cascade: the outer law's commands and the inner references they drive differ in number. DrivenReferences{i, ...} lists the references driven, one per "
            "command, on design::close_loop where the inner is its closed loop, or on design::cascade."
        );
        static_assert(
            kPoint,
            "The inner law measures the state about an operating point, which does not give its outputs' values there: design the outer law about the point too, on the "
            "inner law's closed loop (design::close_loop), which carries it."
        );
        constexpr bool kMeasured = !kFits || separation_measures_outer<Outer, Inner, Opts...>;
        static_assert(
            kMeasured,
            "design::Separation measures the outer law's loop on the closed inner loop: the outer law is a linear law's design (design::pid, pr, lead_lag, adrc, smith_predictor, "
            "state_feedback, or mpc) that reads that loop's outputs, or its state with no InputDelay of the outer design's own."
        );
        return kFits && kPoint && kMeasured;
    } else {
        return false;
    }
}

/** @brief The references @p inner's outer command drives, and its ticks per outer tick: a closed loop's, the ticks of the loops inside it counted too, or the options', in @p out. */
template<typename Result, typename Inner, typename... Opts>
constexpr void take_driven(Result& out, const Inner& inner, const Opts&... opts) {
    if constexpr (closed_loop_model<Inner>) {
        out.references = inner.references;
        out.inner_ticks = inner.inner_ticks;
        if constexpr (closed_loop_model<damp::remove_cvref_t<decltype(inner.plant)>>) {
            out.inner_ticks *= out.inner.inner_ticks; // of the middle law, each of them ticks of the innermost
        }
    } else {
        out.inner_ticks = option<kind::InnerTicks>(InnerTicks{}, opts...).per_outer_tick;
        if constexpr (listed_by<kind::DrivenReferences, Opts...> > 0) {
            copy_listed(out.references, the<kind::DrivenReferences>(opts...).references);
        } else {
            for (size_t k = 0; k < out.references.size(); ++k) {
                out.references[k] = k;
            }
        }
    }
}

/** @brief Whether the outer law ticks where the inner one reads its reference: on an inner cascade, at whole ticks of its own outer law. */
template<typename Inner>
[[nodiscard]] constexpr bool ticks_meet(size_t inner_ticks, const Inner& inner) {
    if constexpr (cascade_design<Inner>) {
        return inner.inner_ticks == 0 || inner_ticks % inner.inner_ticks == 0; // 0: that cascade failed
    } else {
        static_cast<void>(inner_ticks);
        static_cast<void>(inner);
        return true;
    }
}

/** @brief design::cascade's own check of @p out, its two laws and their timing taken: ok, or the first thing wrong. */
template<typename Result>
constexpr DesignStatus cascade_status(const Result& out) {
    using Inner = damp::remove_cvref_t<decltype(out.inner)>;
    using T = damp::remove_cvref_t<decltype(out.Ts)>;
    if (!indices_valid<references_of<Inner>>(out.references)) {
        return DesignStatus::bad_index_lists;
    }
    if (out.inner_ticks == 0) {
        return DesignStatus::invalid_parameter;
    }
    if (!damp::finite_positive(out.Ts) || !same_period(law_period(out.outer), static_cast<T>(out.inner_ticks) * out.Ts) || !ticks_meet(out.inner_ticks, out.inner)) {
        return DesignStatus::invalid_sample_time;
    }
    if (!one_tracked_map(out.inner)) {
        return DesignStatus::not_schedulable;
    }
    return (tracked_feeds_through(out.inner, out.references) || !points_agree(out.outer, out.inner, out.references)) ? DesignStatus::invalid_parameter : DesignStatus::ok;
}

} // namespace detail

/**
 * @brief Designs a cascade: an outer law whose commands are the references of an inner law, deployed as one law.
 *
 * Runs an outer law around an inner one, each of any kind and of any number of inputs and outputs, as one
 * law. The outer law's command is the inner law's reference: a speed loop around a current loop, a voltage
 * loop around the currents of an inverter, or an LQG on the position around a servo's own loops. Both are
 * designed on their own, the outer one on the closed inner loop that `design::close_loop` gives, and the
 * cascade checks that they fit, runs each at its period, and keeps the outer law from winding up while the
 * inner one is on a limit.
 *
 * Give it the closed loop the outer law was designed on: the inner law, the references driven, and the
 * ticks come from it. With the inner law's own design, give the last two as options.
 *
 * @code
 * // A DC motor: x = y = [current, speed], u = voltage
 * constexpr StateSpace motor{
 *     .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
 * constexpr design::ActuatorLimits kVolts{.lower = -24.0, .upper = 24.0};
 * constexpr design::ActuatorLimits kAmps{.lower = -5.0, .upper = 5.0};
 *
 * constexpr double kTs = 1e-4; // [s] the current loop's period
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0}, kVolts);
 * // The current loop closed on the motor, and the speed loop on it, at one tick in 10
 * constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI}, kAmps);
 *
 * constexpr auto kDrive = design::cascade(kSpeed, kInner); // or cascade(kSpeed, kCurrent, design::InnerTicks{10})
 * static constinit Law<kDrive, float> drive;
 * float v = drive.step(w_ref, w, i); // each tick of the current loop
 * @endcode
 *
 * @par Three loops
 * The inner law may be a cascade, whose tick then takes a measurement for each law, `step(r, m_position, m_speed, m_current)`:
 * @code
 * constexpr auto kDrive = design::cascade(kSpeed, kCurrent, design::InnerTicks{10});      // the speed law on one tick in 10
 * constexpr auto kServo = design::cascade(kPosition, kDrive, design::InnerTicks{100});    // the position law on one in 100 of the same
 * @endcode
 * The closed loop of a closed loop, `design::close_loop(kInner, kSpeed, …)`, gives the same law, `design::cascade(kPosition, kSpeedLoop)`.
 *
 * @par Options
 * - `DrivenReferences`: only beside an inner law's own design, as a closed loop names them already. The references left out are
 *   the cascade's own: its tick takes them after the outer law's reference.
 * - `InnerTicks`: only beside an inner law's own design, as a closed loop has its ticks already.
 * - `Separation`: only with the inner law's closed loop, and an outer law with a linear loop to measure, as
 *   `design::loop_margins` takes it. The result then carries the ratio found and the two bandwidths, a @ref WithSeparation.
 *
 * @par Errors
 * - `bad_index_lists`: a `DrivenReferences` lists an index out of range, or one twice.
 * - `invalid_sample_time`: the outer law's sample period is not `InnerTicks` times the inner law's, or
 *   around an inner cascade not a whole number of ticks of its outer law.
 * - `invalid_parameter`: `InnerTicks` is 0; the outer law's command and the inner references it drives have other
 *   values at the operating points of the two designs; or a driven reference holds an output that is the
 *   input's too (`D ≠ 0`), of an inner law that measures the state.
 * - `margins_not_met`: with a `Separation`, the inner loop is not that many times faster than the outer one (the result's
 *   `separation` says how many), or one of the two has no bandwidth. `invalid_parameter` for a ratio that is not finite and above 0, and
 *   `not_stabilizable` where the outer law does not hold the closed inner loop.
 * - `not_schedulable`: the inner law is a table of designs (`design::schedule`) on a measured state, and the outputs its references
 *   hold are another map of that state at another point.
 * - Any status of the outer law's design, the inner law's, or the closed loop's that failed, the outer law's first.
 *
 * @par Algorithm
 * The outer law runs on one tick in N of the inner law, and the inner law on every one, on the outer
 * command held in between, which is the timing of the closed loop's model.
 *
 * While a command of the inner law is on a limit, or a limit on a state or an output inside that law is
 * active, the inner loop cannot follow its references. The outer law is told so once in its tick, by
 * back-calculation: of each channel, that its command was where the output it drives is, and no further
 * back than the last command the inner loop could follow. With @f$c@f$ the
 * outer command, @f$c_h@f$ the last one that went out with the inner law on no limit, and @f$y@f$ the output,
 * @f[
 *   c_{told} = \mathrm{clamp}\left(y,\; \min(c, c_h),\; \max(c, c_h)\right).
 * @f]
 * So a channel whose output still follows its command is not held for a limit on an input that has little to do with it,
 * and one whose output does not is held where the inner loop is: the external reset of a process cascade,
 * applied while the inner loop is limited. Two axes of current loops inside speed loops, the first at its voltage limit for 5 s and the
 * second stepped, at an outer tracking time of 0.05 s, give on the second speed an integral of the absolute error of:
 *
 * | Coupling of the axes | This rule | Every channel held at @f$c_h@f$ | None |
 * | --- | --- | --- | --- |
 * | 0 | 0.57 | 5.65 | 0.73 |
 * | 5 % | 0.74 | 5.60 | 3.00 |
 * | 30 % | 1.85 | 6.11 | 21.8 |
 *
 * @param outer The design of the outer law, one command per inner reference it drives
 * @param inner The inner law's closed loop (`design::close_loop`), or its design: a law with references
 * @param opts  Trailing options, in any order, at most one of each kind
 * @return A @ref CascadeResult, which holds both designs, with a `Separation` a @ref WithSeparation, which holds its bandwidths too
 *
 * @see design::close_loop, whose closed loop is the outer design's plant
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: anti-windup by tracking
 * @see "Process Control Systems" (Shinskey, 1996): external reset feedback in a cascade
 */
template<typename Outer, typename Inner, typename... Opts>
[[nodiscard]] constexpr auto cascade(const Outer& outer, const Inner& inner, const Opts&... opts) {
    using Commands = detail::design_alone_t<Outer>;
    detail::cascade_options::template check<Opts...>();
    if constexpr (detail::check_cascade<Commands, Inner, Opts...>()) {
        using Law = detail::cascaded_law_t<Inner>;
        CascadeResult<detail::design_scalar_t<Law>, Commands, Law, detail::cascade_driven<Inner, Opts...>> out{.outer = detail::design_alone(outer), .inner = detail::cascaded_law(inner)};
        out.Ts = detail::law_period(out.inner);
        detail::take_driven(out, inner, opts...);
        DesignStatus own = detail::cascade_status(out);
        if constexpr (detail::closed_loop_model<Inner>) {
            own = inner.success ? own : inner.status;
        }
        detail::set_composite_status(out, own);
        return detail::separated(out, out.outer, inner, opts...);
    } else {
        return CascadeResult<double, Commands, Inner, 1>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

/** @brief The sizes of a cascade: its driven references, its laws' commands and arguments, and what the outputs those references hold are read from. */
struct CascadeShape {
    size_t        driven{1};           ///< The inner references the outer command drives, one per command
    size_t        references{1};       ///< The inner law's references
    size_t        commands{1};         ///< The inner law's commands
    size_t        reading{1};          ///< The entries of the measurement the driven references are compared with
    size_t        outer_references{1}; ///< The outer law's references; 0 for a regulator, whose tick takes none
    TickArguments outer{};             ///< What the outer law's tick takes after its reference
    TickArguments inner{};             ///< What the inner law's takes
    bool          about_point{false};  ///< That measurement is a state read about an operating point
    bool          filtered{false};     ///< A filter reads that measurement, and refuses one that is not finite

    /** @brief The inner references the outer command does not drive, which the cascade's tick takes. */
    [[nodiscard]] constexpr size_t left_out() const { return references - driven; }
    /** @brief The place of the outer law's first argument after its reference: past r, and the references left out. */
    [[nodiscard]] constexpr size_t outer_at() const { return ((outer_references > 0) ? size_t{1} : size_t{0}) + ((left_out() > 0) ? size_t{1} : size_t{0}); }
    /** @brief The place of the inner law's first argument after its references. */
    [[nodiscard]] constexpr size_t inner_at() const { return outer_at() + outer.count; }
    /** @brief The arguments of the cascade's tick. */
    [[nodiscard]] constexpr size_t arguments() const { return inner_at() + inner.count; }
};

/** @brief The shape of the design @p R, a CascadeResult. */
template<typename R>
inline constexpr CascadeShape cascade_shape = [] {
    using Outer = part_design_t<R, 0>;
    using Inner = part_design_t<R, 1>;
    return CascadeShape{
        .driven = R::kDriven,
        .references = references_of<Inner>,
        .commands = commands_of<Inner>,
        .reading = reading_size<Inner>,
        .outer_references = references_of<Outer>,
        .outer = tick_arguments<Outer>,
        .inner = tick_arguments<Inner>,
        .about_point = reads_state<Inner> && reference_about_point<Inner>,
        .filtered = filter_reads<Inner>
    };
}();

/** @brief What a cascade holds beside its laws: where each inner reference comes from, the ticks, and the map from the inner law's measurement to the outputs its driven references hold. */
template<typename T, CascadeShape S, typename Map = Matrix<S.driven, S.reading, T>, Checked C = Checked::at_run_time>
struct CascadeSet {
    static constexpr CascadeShape shape = S;   ///< The sizes
    static constexpr Checked      checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    damp::array<size_t, S.references> source{};       ///< By inner reference: the outer command it is, or past those (S.driven) the reference left out
    size_t                            inner_ticks{1}; ///< The inner law's ticks per tick of the outer law
    [[no_unique_address]] Map         tracked{};      ///< The outputs the driven references hold, per unit of the inner law's measurement

    /** @brief The set of the design @p res: nullopt for a count of 0, a list that is not one, or a map with no place in the store. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<CascadeSet> of(const R& res) {
        const auto map = tracked_of<T>(res.inner, res.references);
        CascadeSet set{.inner_ticks = res.inner_ticks};
        for (size_t& from : set.source) {
            from = S.references; // no one's yet
        }
        for (size_t k = 0; k < S.driven; ++k) {
            const size_t j = res.references[k];
            if (j >= S.references || set.source[j] < S.references) {
                return damp::nullopt;
            }
            set.source[j] = k;
        }
        size_t next = S.driven;
        for (size_t& from : set.source) {
            if (from == S.references) {
                from = next++;
            }
        }
        if (res.inner_ticks == 0 || !store_admits<Map>(map)) {
            return damp::nullopt;
        }
        set.tracked = Map(map);
        return set;
    }
};

/** @brief The map of the `constexpr` cascade @p Res, whose nonzeros its Law's and its ::Tunable's store hold. */
template<const auto& Res, typename T>
inline constexpr auto cascade_tracked = tracked_of<T>(Res.inner, Res.references);

/** @brief Which of a cascade's optional members an Off stands in for (Off, maybe). */
enum class CascadeSlot : uint8_t {
    outer_move, ///< The base of the outer command's next move (an outer law without an ActuatorRateLimits)
    inner_move, ///< The base of the inner command's next move (an inner law without one)
    outer_cut,  ///< Whether the outer command's last move was on a limit (an outer law without one)
};

} // namespace detail

/**
 * @brief Runs an outer law and the inner law it commands, as `design::cascade` designs them.
 *
 * Call it at the inner law's period, with each law's measurement, the outer one's first: `step(r, m_outer, m_inner)`.
 * A measurement is what that law's own `step` takes: a reading y of a SISO law, the readings of an LQG, or the state x of an LQI.
 *
 * @code
 * static constinit Law<kDrive, float> drive; // kDrive = design::cascade(kSpeed, kInner)
 * float v = drive.step(w_ref, w, i);         // each tick of the current loop: the speed loop on one in inner_ticks()
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, [r_inner,] m_outer, m_inner) | one tick: the outer law on its tick, then the inner law on its command; `r_inner` are the inner references a `DrivenReferences` leaves out, in order, where there are some |
 * | track(u, r, [r_inner,] m_outer, m_inner) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the cascade clamped the command |
 * | actuator_limits(), actuator_rate_limits(), integral_limits(), disturbance_limits(), state_limits() | the inner law's limits, those it has; the outer law's are `outer().actuator_limits()` |
 * | set_limits(opts...) | changes the inner law's limits given, and keeps the others |
 * | last_command() | the command of the last `step`, or the input the last `track` recorded |
 * | saturated() | the inner law's, on one that has it: whether the last command is at a limit |
 * | last_status() | what the inner law's filter did with the last reading (`UpdateStatus`), on a law that runs on one |
 * | operating_point() | the inner law's point, which the command is about |
 * | valid(), sample_time() | whether both laws run; the inner law's period |
 * | inner_ticks() | the inner law's ticks per tick of the outer law |
 * | reset() | both laws at rest; the next `step` runs the outer law |
 * | set_gains(res) | installs another design of `design::cascade`, or nothing |
 * | outer(), inner() | the two laws, each with its own functions |
 *
 * @par The arguments
 * What each law takes after its reference goes in its place: a law with a `MeasuredDisturbance` takes d ahead of its
 * measurement, `step(r, d, m_outer, m_inner)` with one on the outer law. An outer regulator has no r, `step(m_outer, m_inner)`, and an
 * inner cascade takes both its laws' measurements, `step(r, m_position, m_speed, m_current)`. The outer law's arguments
 * are read on its own ticks alone.
 *
 * @par Limits and anti-windup
 * The command is the inner law's, so its limits are the cascade's. The outer law's limits bound the inner references (a
 * current, a speed), and are set on it, `outer().set_limits(…)`. While the inner command is on its `ActuatorLimits` or its
 * `ActuatorRateLimits`, or a clamp was reported with `back_calculate`, the outer law is told once in its tick where the
 * inner loop is (`design::cascade`, Algorithm). In a cascade of three, the outermost law is told of the middle law's limits
 * too.
 *
 * A limit inside the inner law can hold it off its reference while its command is inside its own limits. The outer law
 * is told in the same way where the inner law can say so:
 * - an LQ law with integrators, while its `StateLimits` clamps the reference of its state;
 * - an MPC on its default solver, while an `OutputLimits`, a `StateLimits`, or a `CoupledLimits` is active in its plan.
 *
 * An LQ law without integrators, an explicit MPC, and an MPC with an `IntegerInputs` or on another solver do not say it:
 * give the outer law an `ActuatorLimits` that keeps the reference where the inner law can hold it.
 *
 * @par Handing over
 * `track(u, …)` is the manual mode of a process cascade: the driven references follow the outputs they hold, so the
 * outer law tracks those outputs, and the inner law tracks u. The next `step` at the same arguments returns u where both laws
 * have an integral to preload, or a `Handover`, and stay inside their limits.
 *
 * @par About an operating point
 * Every argument and the command are absolute. The two laws have a point each, the plant's and that of the closed
 * inner loop, so a cascade moves with `inner().set_operating_point(op)` and `outer().set_operating_point(op)`, one after the other,
 * and has no `set_operating_point` of its own.
 *
 * @see design::cascade
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the two designs live, set by `Law<kRes, T>` or deduced from the design
 */
template<typename T, typename Store>
class Cascade : public detail::CompositeCore<T, Store, 2, 1> {
    using Core = detail::CompositeCore<T, Store, 2, 1>;
    using Outer = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<0>())>; ///< The outer law
    using Inner = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<1>())>; ///< The inner law

    // the sizes
    static constexpr detail::CascadeShape S = Store::Set::shape; ///< The cascade's

    using Driven = ColVec<S.driven, T>;                                        ///< The references driven, or the outputs they hold
    using Input = ColVec<S.commands, T>;                                       ///< The inputs of the plant
    using OuterArguments = damp::make_index_sequence<S.outer.count>;           ///< The outer law's after its reference
    using InnerArguments = damp::make_index_sequence<S.inner.count>;           ///< The inner law's after its references
    static constexpr size_t kMeasurement = S.inner_at() + S.inner.measurement; ///< The place of the measurement the driven references are compared with

    /** @brief The law @p L holds a box on its command. */
    template<typename L>
    static constexpr bool kBounded = detail::tells_limit<design::kind::ActuatorLimits, L> && detail::Access::holds_limit<L, design::kind::ActuatorLimits>;

    /** @brief The law @p L holds a box on its command's move. */
    template<typename L>
    static constexpr bool kMoves = detail::Access::has_actuator_move<L> && detail::Access::holds_limit<L, design::kind::ActuatorRateLimits>;

    /** @brief Whether the laws' ticks take the arguments @p A in their places. */
    template<typename... A, size_t... O, size_t... I>
    [[nodiscard]] static consteval bool takes(damp::index_sequence<O...> /*outer*/, damp::index_sequence<I...> /*inner*/) {
        if constexpr (sizeof...(A) != S.arguments()) {
            return false;
        } else if constexpr (S.outer_references > 0) {
            return requires(Outer& outer, Inner& inner, const damp::conditional_t<(S.references == 1), T, ColVec<S.references, T>>& ref, const A&... a) {
                outer.step(detail::nth_argument<0>(a...), detail::nth_argument<S.outer_at() + O>(a...)...);
                inner.step(ref, detail::nth_argument<S.inner_at() + I>(a...)...);
            };
        } else {
            return requires(Outer& outer, Inner& inner, const damp::conditional_t<(S.references == 1), T, ColVec<S.references, T>>& ref, const A&... a) {
                outer.step(detail::nth_argument<S.outer_at() + O>(a...)...);
                inner.step(ref, detail::nth_argument<S.inner_at() + I>(a...)...);
            };
        }
    }

    // ---- members ------------------------------------------------------------------------

    Driven r_{};    ///< The outer law's last command: the inner references it drives
    Driven held_{}; ///< Its last one that went out with the inner law on no limit
    Driven y_{};    ///< The outputs those references hold, at the last tick's measurement
    Input  u_{};    ///< The command the last step returned, or the input track recorded

    [[no_unique_address]] detail::maybe<kMoves<Outer>, Driven, detail::CascadeSlot::outer_move> outer_from_{}; ///< The base of the outer command's next move
    [[no_unique_address]] detail::maybe<kMoves<Inner>, Input, detail::CascadeSlot::inner_move>  from_{};       ///< The base of the inner command's next move

    size_t tick_{0};    ///< The inner tick within the outer one: the outer law runs at 0
    bool   cut_{false}; ///< The inner law was on a limit in this outer tick, and the outer law told

    [[no_unique_address]] detail::maybe<kMoves<Outer>, bool, detail::CascadeSlot::outer_cut> outer_cut_{}; ///< The outer command was on a limit of its own, where its move has one: a box is read off the command (reference_cut)

public:
    using Command = detail::reported_t<S.commands, T>; ///< The command: a number on an inner law with one input, else a ColVec

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Cascade() { rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Cascade(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {
        rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the outer law on one in `inner_ticks()` and the inner law on its command, and returns the inner law's command.
     *
     * @param a r, then the inner references the outer law does not drive where there are some, then what the outer law's own
     *          `step` takes after its reference, such as its measurement, then what the inner law's takes
     * @return The inner law's command; 0 on a law that is not `valid()`
     */
    template<typename... A>
        requires(takes<A...>(OuterArguments{}, InnerArguments{}))
    [[nodiscard]] constexpr Command step(const A&... a) {
        if (!this->valid()) {
            return Command{};
        }
        if (outer_tick()) {
            if (!cut_) {
                held_ = r_; // the inner law was on no limit since: the inner loop could follow it
            }
            cut_ = false;
            r_ = outer_step(OuterArguments{}, a...);
            if constexpr (kMoves<Outer>) {
                outer_cut_ = on_limit(outer(), r_, outer_from_);
                outer_from_ = r_;
            }
        }
        const Command u = inner_step(InnerArguments{}, a...);
        u_ = u;
        if (!detail::reading_rejected(inner())) { // the outputs of the last reading its filter took, as after one that is not finite
            follow(detail::nth_argument<kMeasurement>(a...));
        }
        const bool on = on_limit(inner(), u_, from_) || detail::reference_cut(inner());
        if constexpr (kMoves<Inner>) {
            from_ = u_;
        }
        if (on && !cut_) {
            hold_outer();
        }
        return u;
    }

    /**
     * @brief Takes the place of `step(…)` while another source drives the plant, so that the next command
     *        starts from @p u.
     *
     * The outer law tracks the outputs its references hold, on the ticks `step` would run it, and the inner
     * law tracks @p u with its references there.
     *
     * @param u The input applied to the plant
     * @param a What `step` takes
     */
    template<typename... A>
        requires(takes<A...>(OuterArguments{}, InnerArguments{}))
    constexpr void track(const Command& u, const A&... a) {
        if (!this->valid()) {
            return;
        }
        follow(detail::nth_argument<kMeasurement>(a...));
        if (outer_tick()) {
            outer_track(OuterArguments{}, a...);
        }
        r_ = y_;
        held_ = y_;
        inner_track(InnerArguments{}, u, a...);
        u_ = u;
        if constexpr (kMoves<Outer>) {
            outer_from_ = y_;
            outer_cut_ = false;
        }
        if constexpr (kMoves<Inner>) {
            from_ = u_;
        }
        cut_ = false;
    }

    /**
     * @brief Records the input the plant received, and what was added to the command before the clamp, so that
     *        neither law winds up against a clamp after the cascade.
     *
     * The inner law takes both. Where the clamp cut the command off, the outer law is told too, as of the
     * inner law's own limits.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the command before the clamp
     */
    constexpr void back_calculate(const Command& u_sat, const Command& u_ff = Command{}) {
        if (!this->valid()) {
            return;
        }
        inner().back_calculate(u_sat, u_ff);
        const Input sat = u_sat;
        const Input ff = u_ff;
        bool        clamped = false;
        for (size_t j = 0; j < S.commands; ++j) {
            const T asked = u_(j) + ff(j);
            clamped = clamped || damp::abs(sat(j) - asked) > T{4} * eps<T>() * (damp::abs(sat(j)) + damp::abs(asked));
        }
        if constexpr (kMoves<Inner>) {
            from_ = Input(sat - ff);
        }
        if (clamped && !cut_) {
            hold_outer();
        }
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the command of the last `step(…)`, or the input the last `track(…)` recorded; at rest, the operating point's u, or 0. */
    [[nodiscard]] constexpr Command last_command() const { return reported(u_); }

    /** @brief Returns the inner law's `saturated()`, on one that has it: whether the cascade's last command is at a limit. The outer law's is `outer().saturated()`. */
    [[nodiscard]] constexpr bool saturated() const
        requires requires(const Inner& law) { law.saturated(); }
    {
        return inner().saturated();
    }

    /** @brief Returns the inner law's ticks per tick of the outer law. */
    [[nodiscard]] constexpr size_t inner_ticks() const { return this->data().inner_ticks; }

    /** @brief Resets both laws and the record of the last tick; the next `step` runs the outer law. */
    constexpr void reset() {
        Core::reset();
        rest();
    }

    /** @brief Returns the operating point the inner law works about, the plant's; the outer law's is `outer().operating_point()`. */
    [[nodiscard]] constexpr auto operating_point() const
        requires requires(const Inner& in) { in.operating_point(); }
    {
        return inner().operating_point();
    }

    /**
     * @brief Installs another design of `design::cascade`, from the next tick on: the limits (`set_limits`) and the
     *        memory of both laws stay. A cascade that is not `valid()` starts as one built from @p result.
     *
     * @return False, nothing changed, for a design a law refuses
     */
    template<detail::composite_result R>
        requires requires(Core& core, const R& r) { core.set_gains(r); }
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        const bool runs = this->valid();
        if (!Core::set_gains(result)) {
            return false;
        }
        if (!runs) {
            rest();
        }
        return true;
    }

    // ---- the laws -----------------------------------------------------------------------

    /** @brief Returns the outer law, with its own functions: its gains, its limits, an estimator. */
    [[nodiscard]] constexpr decltype(auto) outer() { return this->template part<0>(); }
    /** @brief Returns the outer law, read only. */
    [[nodiscard]] constexpr decltype(auto) outer() const { return this->template part<0>(); }
    /** @brief Returns the inner law, with its own functions. */
    [[nodiscard]] constexpr decltype(auto) inner() { return this->template part<1>(); }
    /** @brief Returns the inner law, read only. */
    [[nodiscard]] constexpr decltype(auto) inner() const { return this->template part<1>(); }

private:
    friend struct detail::Access; // reference_cut()

    /** @brief Whether a law of the cascade was on a limit this outer tick, so the outer law could not hold its reference: what a cascade around it reads. */
    [[nodiscard]] constexpr bool reference_cut() const {
        if constexpr (kMoves<Outer>) {
            return cut_ || outer_cut_;
        } else {
            return cut_ || on_limit(outer(), r_, outer_from_); // only a cascade around this one asks: its Law alone does not compute it
        }
    }

    // ---- the tick's parts ---------------------------------------------------------------

    /** @brief A vector as the laws report it and take it: the number itself for one entry. */
    template<size_t N>
    [[nodiscard]] static constexpr detail::reported_t<N, T> reported(const ColVec<N, T>& v) {
        if constexpr (N == 1) {
            return v(0);
        } else {
            return v;
        }
    }

    /** @brief Whether this tick runs the outer law, and on to the next tick of the count. */
    [[nodiscard]] constexpr bool outer_tick() {
        const bool now = tick_ == 0;
        tick_ = (tick_ + 1 >= this->data().inner_ticks) ? size_t{0} : tick_ + 1;
        return now;
    }

    /** @brief The outer law's tick on its arguments of the cascade's: its command. */
    template<size_t... O, typename... A>
    [[nodiscard]] constexpr Driven outer_step(damp::index_sequence<O...> /*arguments*/, const A&... a) {
        if constexpr (S.outer_references > 0) {
            return outer().step(detail::nth_argument<0>(a...), detail::nth_argument<S.outer_at() + O>(a...)...);
        } else {
            return outer().step(detail::nth_argument<S.outer_at() + O>(a...)...);
        }
    }

    /** @brief The outer law's track, at the outputs its references hold; an extremum seeker's takes them alone. */
    template<size_t... O, typename... A>
    constexpr void outer_track(damp::index_sequence<O...> /*arguments*/, const A&... a) {
        if constexpr (S.outer_references > 0) {
            outer().track(reported(y_), detail::nth_argument<0>(a...), detail::nth_argument<S.outer_at() + O>(a...)...);
        } else if constexpr (requires { outer().track(reported(y_), detail::nth_argument<S.outer_at() + O>(a...)...); }) {
            outer().track(reported(y_), detail::nth_argument<S.outer_at() + O>(a...)...);
        } else {
            outer().track(reported(y_));
        }
    }

    /** @brief The inner law's tick on the references and its arguments of the cascade's. */
    template<size_t... I, typename... A>
    [[nodiscard]] constexpr Command inner_step(damp::index_sequence<I...> /*arguments*/, const A&... a) {
        return inner().step(inner_references(a...), detail::nth_argument<S.inner_at() + I>(a...)...);
    }

    /** @brief The inner law's track of @p u there. */
    template<size_t... I, typename... A>
    constexpr void inner_track(damp::index_sequence<I...> /*arguments*/, const Command& u, const A&... a) {
        inner().track(u, inner_references(a...), detail::nth_argument<S.inner_at() + I>(a...)...);
    }

    /** @brief The inner law's references: the outer command, and those the tick takes itself, each in its place. */
    template<typename... A>
    [[nodiscard]] constexpr auto inner_references(const A&... a) const {
        if constexpr (S.references == 1) {
            (static_cast<void>(a), ...);
            return r_(0);
        } else if constexpr (S.left_out() == 0) {
            (static_cast<void>(a), ...);
            return in_place(r_, Driven{}, damp::make_index_sequence<S.references>{});
        } else {
            const ColVec<S.left_out(), T> given = detail::nth_argument<S.outer_at() - 1>(a...);
            return in_place(r_, given, damp::make_index_sequence<S.references>{});
        }
    }

    /** @brief Each inner reference from its source: an entry of @p driven, or past them one of @p given. */
    template<size_t NG, size_t... J>
    constexpr ColVec<S.references, T> in_place(const Driven& driven, const ColVec<NG, T>& given, damp::index_sequence<J...> /*references*/) const {
        const auto& source = this->data().source;
        return ColVec<S.references, T>{((source[J] < S.driven) ? driven(source[J]) : given(source[J] - S.driven))...};
    }

    /** @brief Takes the outputs the driven references hold at the inner law's measurement @p m: the last ones stay where its filter refuses that reading, not finite. */
    constexpr void follow(const ColVec<S.reading, T>& m) {
        const Driven y = followed(m);
        if constexpr (S.filtered) {
            for (size_t k = 0; k < S.driven; ++k) {
                y_(k) = damp::isfinite(y(k)) ? y(k) : y_(k);
            }
        } else {
            y_ = y;
        }
    }

    /** @brief The outputs the driven references hold, at the inner law's measurement @p m: on a state read about a point, the outer law's command there and the state's move from it. */
    [[nodiscard]] constexpr Driven followed(const ColVec<S.reading, T>& m) const {
        if constexpr (S.about_point) {
            const auto at = detail::reference_point_of(inner());
            const auto rest = outer().operating_point();
            return Driven(rest.u + Driven(this->data().tracked * detail::formed(ColVec<S.reading, T>(m - at.x))));
        } else {
            return Driven(this->data().tracked * m);
        }
    }

    // ---- the limits ---------------------------------------------------------------------

    /** @brief Whether the command @p u of the law @p law is on its box, or its move from @p from on the move's, on some channel, to a few ulps: an unbounded end, ±max(), is never reached. */
    template<typename L, size_t N, typename From>
    [[nodiscard]] static constexpr bool on_limit(const L& law, const ColVec<N, T>& u, const From& from) {
        bool on = false;
        if constexpr (kBounded<L>) {
            const auto box = detail::told_limit<design::kind::ActuatorLimits>(law);
            for (size_t j = 0; j < N; ++j) {
                const T tol = T{4} * eps<T>() * damp::abs(u(j));
                on = on || u(j) >= box.upper(j) - tol || u(j) <= box.lower(j) + tol;
            }
        }
        if constexpr (kMoves<L>) {
            const auto box = detail::Access::actuator_move(law); // the rate over the law's period, formed where the limit was set
            for (size_t j = 0; j < N; ++j) {
                const T move = u(j) - from(j);
                const T tol = T{4} * eps<T>() * (damp::abs(u(j)) + damp::abs(from(j)));
                on = on || move >= box.upper(j) - tol || move <= box.lower(j) + tol;
            }
        }
        static_cast<void>(law);
        static_cast<void>(u);
        static_cast<void>(from);
        return on;
    }

    /** @brief The inner law is on a limit: the outer law is told, once in its tick, where the inner loop is, no further back than its last command that loop could follow (design::cascade, Algorithm). */
    constexpr void hold_outer() {
        cut_ = true;
        Driven told{};
        for (size_t k = 0; k < S.driven; ++k) {
            told(k) = damp::clamp(y_(k), damp::min(held_(k), r_(k)), damp::max(held_(k), r_(k)));
        }
        outer().back_calculate(reported(told));
        if constexpr (kMoves<Outer>) {
            outer_from_ = told;
        }
    }

    // ---- at rest ------------------------------------------------------------------------

    /** @brief The command @p law starts from, its last one: the point's u on a law about one, 0 on one that says neither. */
    template<size_t N, typename L>
    static constexpr ColVec<N, T> start_of(const L& law) {
        if constexpr (requires { law.last_command(); }) {
            return law.last_command();
        } else if constexpr (requires { law.operating_point().u(0); }) {
            return law.operating_point().u;
        } else {
            static_cast<void>(law);
            return {};
        }
    }

    /** @brief The records of the last tick where the two laws rest, and the count at the outer law's tick. */
    constexpr void rest() {
        r_ = start_of<S.driven>(outer());
        held_ = r_;
        y_ = r_;
        u_ = start_of<S.commands>(inner());
        if constexpr (kMoves<Outer>) {
            outer_from_ = r_;
            outer_cut_ = false;
        }
        if constexpr (kMoves<Inner>) {
            from_ = u_;
        }
        tick_ = 0;
        cut_ = false;
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Outer, typename Inner, size_t ND>
Cascade(const design::CascadeResult<T, Outer, Inner, ND>&) -> Cascade<
    T,
    detail::dense_composite_store_t<
        design::CascadeResult<T, Outer, Inner, ND>, T, detail::CascadeSet<T, detail::cascade_shape<design::CascadeResult<T, Outer, Inner, ND>>>>>;

namespace detail {

/** @brief A cascade deploys as Cascade. */
template<typename U, typename Outer, typename Inner, size_t ND>
struct law_family<design::CascadeResult<U, Outer, Inner, ND>> : composite_family {
    static constexpr CascadeShape kShape = cascade_shape<design::CascadeResult<U, Outer, Inner, ND>>; ///< Its sizes

    template<const auto& Res, typename T, typename Gains>
    using runtime = Cascade<T, composite_store_t<Res, T, Gains, CascadeSet<T, kShape>>>; ///< The runtime on a gain store
    /** @brief The references driven, the ticks, and the nonzeros of the map to the outputs they hold. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return CascadeSet<T, kShape, MaskedOf<cascade_tracked<Res, T>>, Checked::where_declared>::of(Res);
    }
};

} // namespace detail

} // namespace damp

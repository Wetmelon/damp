// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file series.hpp
 * @brief A filter on a law's command, and the actuator's limits after it: design::series → design::SeriesResult → Series
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/design/actuator_limits.hpp" // IWYU pragma: export (limits() returns a CommandLimits)
#include "damp/design/detail/siso_actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace design {

/**
 * @brief Holds a law's design, the filter's on its command, and the limits after the filter, checked together.
 *
 * It deploys as a `Law`, as each of its parts does.
 *
 * @tparam T      The law's scalar
 * @tparam Inner  The law's design
 * @tparam FilterDesign The filter's design
 */
template<typename T, typename Inner, typename FilterDesign>
struct [[nodiscard]] SeriesResult {
    static constexpr size_t parts = 2;                                  ///< The law and the filter
    static constexpr size_t kReferences = detail::references_of<Inner>; ///< The references the law takes

    Inner            law{};                                   ///< The law's design
    FilterDesign     filter{};                                ///< The filter's design
    CommandLimits<T> limits{};                                ///< The limits after the filter, on the input the plant gets
    T                dc_gain{};                               ///< The filter's gain at DC, g₀
    T                direct{};                                ///< The filter's direct term, d₀: what a tick's output takes of the same tick's input
    T                Ts{};                                    ///< [s] The sample period of both
    bool             success{false};                          ///< status == DesignStatus::ok
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The law's design, part 0, or the filter's, part 1. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        if constexpr (I == 0) {
            return law;
        } else {
            return filter;
        }
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        SeriesResult<U, decltype(damp::as<U>(law)), decltype(damp::as<U>(filter))> out = detail::convert<T, U>(*this);
        return detail::set_composite_status(out, status); // a filter may lose its poles in U
    }
};

namespace detail {

/** @brief The options design::series takes. */
using series_options = option_set<kind::ActuatorLimits, kind::ActuatorRateLimits>;

} // namespace detail

/**
 * @brief Designs a law whose command goes through a filter, then through the actuator's limits.
 *
 * Puts a filter on a law's command, ahead of the actuator's limits, and keeps the law from winding up
 * behind both. Use it for a notch at a resonance of the plant, as servo drives place one, for a low-pass
 * that keeps noise off the actuator, or for a lead section. The plant's input is the filtered command,
 * clamped: a clamp ahead of the filter would let the filter's overshoot past the actuator's limit.
 *
 * The filter is a notch, a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter,
 * with any positive gain at DC. The law has one command: any SISO law, an LQ law or an MPC of a plant with
 * one input, or another composite law. A law with several inputs is refused at compile time; run a filter
 * on each command after the law's tick, and report the input applied with `back_calculate`.
 *
 * The filter is inside the feedback loop, so its lag takes phase from the law's margins. Give the same
 * filter to `design::pid` as a `MeasurementFilter`: on a loop with one input and one output a filter on the
 * command and one on the reading have the same margins. `design::loop_margins` takes it too.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kNotch = design::notch({.center = 80.0, .Q = 1.0}, kTs);
 * constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs);
 * constexpr auto   kDrive = design::series(kSpeed, kNotch, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
 *
 * static constinit Law<kDrive, float> drive; // both designs and the limits are constants of the type
 * float u = drive.step(r, y);                // each period: the PID, the notch, the clamp
 * @endcode
 *
 * @par Options
 * - `ActuatorLimits`: the actuator's, on the filter's output. Give them here and not to the law: the law's
 *   own limits bound what it asks of the filter, and hold it before the actuator is at its limit.
 * - `ActuatorRateLimits`: the actuator's, on the filter's output.
 *
 * @par Errors
 * - `bad_filter`: the filter is not stable, or its gain at DC is not above 0. Behind a high-pass, a constant
 *   command would not reach the plant, and behind a negative gain the loop's sign would change.
 * - `invalid_sample_time`: the filter is designed at another sample period than the law.
 * - `invalid_parameter`: a limit is not a box.
 * - Any status of the law's design or the filter's that failed, the law's first.
 *
 * @par Algorithm
 * The law is told of the clamp by back-calculation. With @f$y@f$ the filter's output, @f$v@f$ the
 * clamped one, @f$g_0@f$ the filter's gain at DC, and @f$d_0@f$ its direct term, the law's command
 * @f$u@f$ is taken as cut by
 * @f[
 *   e = \frac{v - y}{\max(g_0, |d_0|)},
 * @f]
 * and by no more than takes it to @f$v / g_0@f$, the command that holds the filter at the limit. The first
 * bound needs no inverse of the filter, so a small direct term, or none, does not amplify the correction.
 * The second one keeps the correction stable through the filter's lag: without it, a short tracking time
 * behind a second-order low-pass unwinds the law on an output that answers later, and the integral
 * oscillates and grows. The filter's own state is not corrected, as a stable filter does not wind up.
 *
 * @param law    The design of the law, with one command
 * @param filter The design of the filter, at the law's sample period
 * @param opts   Trailing options, in any order, at most one of each kind
 * @return A @ref SeriesResult, which holds both designs and the limits
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation
 * @see "Modern Anti-windup Synthesis" (Zaccarian & Teel, 2011): the correction as a feedback loop of its own
 */
template<typename Inner, typename FilterDesign, typename... Opts>
[[nodiscard]] constexpr auto series(const Inner& law, const FilterDesign& filter, const Opts&... opts) {
    constexpr bool kLaw = detail::one_command<Inner>;
    constexpr bool kFilter = detail::signal_filter_design<FilterDesign>;
    static_assert(
        kLaw,
        "design::series(law, filter, opts...) takes a law with one command first: a SISO law's design, or an LQ law's or an MPC's of a plant with one input. "
        "For several inputs, run a filter on each command after the law's tick, and report the input applied with back_calculate."
    );
    static_assert(kFilter, "design::series(law, filter, opts...) takes a filter's design second: a notch, a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter.");
    detail::check_siso_options<detail::series_options, Opts...>();
    if constexpr (kLaw && kFilter) {
        using T = damp::remove_cvref_t<decltype(detail::law_period(law))>;
        const auto f = detail::signal_filter(filter);

        SeriesResult<T, Inner, FilterDesign> out{
            .law = law,
            .filter = filter,
            .limits = {.actuator = detail::siso_actuator_limits_of<T>(opts...), .actuator_rate = detail::siso_actuator_rate_limits_of<T>(opts...)},
            .dc_gain = static_cast<T>(f.dc),
            .direct = static_cast<T>(f.direct),
            .Ts = detail::law_period(law)
        };

        const bool fits = f.stable && f.dc > damp::sqrt(eps<decltype(f.dc)>()) * damp::abs(f.direct); // a washout's sum may round to a little above 0

        if (!out.limits.valid()) {
            return detail::set_composite_status(out, DesignStatus::invalid_parameter);
        }
        return detail::set_composite_status(out, !detail::same_period(filter.Ts, out.Ts) ? DesignStatus::invalid_sample_time : (fits ? DesignStatus::ok : DesignStatus::bad_filter));
    } else {
        return SeriesResult<double, Inner, FilterDesign>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

/** @brief What a series reads of its filter's gains, and its period. */
template<typename T, SisoShape Siso = SisoShape{}>
struct SeriesSet {
    static constexpr SisoShape siso = Siso;            ///< The limits held
    static constexpr Checked   checked = Siso.checked; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T inv_dc{T{1}}; ///< 1/g₀: the law's command per unit of the filter's output at rest
    T share{T{1}};  ///< 1/max(g₀, |d₀|): the law's share of what the clamp cut off
    T Ts{};         ///< [s] The sample period

    /** @brief The set of the design @p res: nullopt for a gain that is not above 0, or whose inverse is not finite, in T. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<SeriesSet> of(const R& res) {
        if (!damp::finite_positive(static_cast<T>(res.dc_gain))) {
            return damp::nullopt; // a failed design's
        }
        const T         dc = static_cast<T>(res.dc_gain);
        const SeriesSet set{.inv_dc = T{1} / dc, .share = T{1} / damp::max(dc, damp::abs(static_cast<T>(res.direct))), .Ts = static_cast<T>(res.Ts)};
        return damp::finite_positive(set.inv_dc) && damp::finite_positive(set.share) ? damp::optional{set} : damp::nullopt;
    }
};

} // namespace detail

/**
 * @brief Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them.
 *
 * Call it as you call the law: `step(…)` with the arguments of the law's own `step`, `step(r, y)` on a SISO
 * law and `step(r, x)` on an LQI.
 *
 * @code
 * static constinit Law<kDrive, float> drive; // kDrive = design::series(kSpeed, kNotch, design::ActuatorLimits{…})
 * float u = drive.step(r, y);                // each period: the input for the plant, inside the limits
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(…) | one tick: the law, the filter on its command, then the limits |
 * | track(u, …) | in place of `step` while another source drives the plant |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the limits changed it |
 * | limits(), set_limits(lim) | the limits after the filter; the law's own are `law().limits()` |
 * | last_command(), last_status() | the last input returned, and whether the last tick was taken |
 * | operating_point(), set_operating_point(op) | the law's point, and moves it |
 * | valid(), sample_time() | whether both run; their sample period |
 * | reset() | the law and the filter at rest |
 * | set_gains(res) | installs another design of `design::series`, or nothing |
 * | law(), filter() | the two parts: the law with its own functions, the filter to read |
 *
 * @par Anti-windup
 * The law learns once a tick what the clamp cut off, at the start of the next `step` or with
 * `back_calculate`. Between the two, `law().i_term()` still shows the integral before that. An estimator in the
 * law takes the input the plant received, and not the law's command ahead of the filter.
 *
 * @par Handing over
 * `track(u, …)` puts the filter at rest with its output at u, and the law tracks the command that holds it
 * there, so the next `step` at the same arguments starts from u.
 *
 * @par About an operating point
 * The filter runs on the law's command less the point's u, so at the point the plant gets that u whatever
 * the filter's gain at DC is. The limits are absolute. `set_operating_point(op)` moves the input by the
 * difference of the points' u at once, as on the law alone.
 *
 * @par A NaN or infinite argument
 * On a SISO law it refuses the tick: the law and the filter keep their memory, and `step` returns the last
 * input, inside the limits. An LQ law or an MPC refuses it itself, and the filter runs on with the command
 * the law holds, as their time update does.
 *
 * @see design::series
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the two designs and the limits live, set by `Law<kRes, T>` or deduced from the design
 */
template<typename T, typename Store>
class Series : public detail::CompositeCore<T, Store, 2, 2> {
    using Core = detail::CompositeCore<T, Store, 2, 2>;
    using Inner = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<0>())>; ///< The law
    using Fixed = detail::fixed_limits_t<Store>;                                             ///< void, the limits members; or the constants of the type they are
    using Command = detail::SisoCommand<T, Store::Set::siso, Fixed>;                         ///< The limits held, and the record of the input returned

    static constexpr bool kSiso = SisoController<Inner, T>;                                  ///< The law's tick is step(r, y)
    static constexpr bool kPoint = requires(const Inner& in) { in.operating_point().u(0); }; ///< The law is about an operating point

    friend struct detail::Access; // the hooks Cascade and the composites read

    static constexpr bool holds_actuator_limit = Command::holds_actuator;  ///< The limits on u are held
    static constexpr bool holds_move_limit = Command::holds_actuator_rate; ///< The limits on u's rate are held

    // ---- members ------------------------------------------------------------------------

    T                             asked_{};        ///< The law's last command, or the one its last track() took
    T                             filtered_{};     ///< The filter's last output, before the limits
    [[no_unique_address]] Command cmd_{};          ///< The limits, the last input returned, and the last tick's status
    bool                          pending_{false}; ///< The law has not learned what became of its last command

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Series() { rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Series(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result), cmd_(limited(result)) {
        rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the law, the filter on its command, and the limits, and returns the input for the plant.
     *
     * @param m What the law's own `step` takes: r and y, or y_ref and x. A SISO law's `step(r, y, dt)` is not
     *          here, as the filter runs at the design's sample period.
     * @return The input, inside the limits; 0 on a law that is not `valid()`
     */
    template<typename... M>
        requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, const M&... m) { in.step(m...); })
    [[nodiscard]] constexpr T step(const M&... m) {
        if (!this->valid()) {
            return T{0};
        }
        if (!takes(m...)) {
            return cmd_.held();
        }
        settle();
        asked_ = law().step(m...);
        filtered_ = absolute(part_filter().step(deviation(asked_)));
        pending_ = true;
        return cmd_.emit(filtered_);
    }

    /**
     * @brief Takes the place of `step(…)` while another source drives the plant, so that the next input
     *        starts from @p u.
     *
     * @param u The input applied to the plant
     * @param m What the law's own `track` takes after its u: r and y, or y_ref and x
     */
    template<typename... M>
        requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, T u, const M&... m) { in.track(u, m...); })
    constexpr void track(T u, const M&... m) {
        if (!this->valid()) {
            return;
        }
        const bool ok = takes(u, m...) && cmd_.takes(u);
        if (kSiso && !ok) {
            return;
        }
        settle();
        if (!ok) {
            law().track(u, m...); // the law refuses it, and runs its time update
            return;
        }
        const T still = this->data().inv_dc * deviation(cmd_.saturate(u)); // the filter's input that holds its output at u
        asked_ = absolute(still);
        filtered_ = u;
        law().track(asked_, m...);
        part_filter().reset(still);
        cmd_.hand_over(u);
        pending_ = true; // the plant got u, not the command the law tracked
    }

    /**
     * @brief Records the input the plant received, where a stage after the limits changed it.
     *
     * Call it in the same tick as `step`. The law then learns of both clamps at once.
     *
     * @param u_sat The input the plant received
     * @param u_ff  What was added to the input `step` returned before that stage
     */
    constexpr void back_calculate(T u_sat, T u_ff = T{0}) {
        if (this->valid() && cmd_.applied(u_sat, u_ff)) {
            report(u_sat, u_ff);
        }
    }

    // ---- limits -------------------------------------------------------------------------

    /** @brief Returns the limits after the filter: the design's, or the last ones `set_limits` took. */
    [[nodiscard]] constexpr design::CommandLimits<T> limits() const { return {.actuator = cmd_.actuator(), .actuator_rate = cmd_.actuator_rate()}; }

    /**
     * @brief Changes the limits after the filter, from the next tick on.
     *
     * Refused (false, nothing changed) for a limit that is not a box. A `Law<kRes, T>::Tunable` also refuses
     * to bound what its design left unbounded.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_limits(const design::CommandLimits<T>& lim)
        requires damp::is_same_v<Fixed, void>
    {
        return cmd_.set(lim.actuator, lim.actuator_rate, this->data().Ts);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the input of the last `step`, or the one the last `track` recorded. */
    [[nodiscard]] constexpr T last_command() const { return cmd_.last(); }

    /** @brief Returns what the last tick did: `ok`, or `refused` where an argument was NaN or ±Inf, and on a law that is not `valid()`. */
    [[nodiscard]] constexpr UpdateStatus last_status() const {
        if (!this->valid() || cmd_.status() != UpdateStatus::ok) {
            return UpdateStatus::refused;
        }
        if constexpr (!kSiso && ReportsUpdateStatus<Inner>) {
            return law().last_status();
        } else {
            return UpdateStatus::ok;
        }
    }

    /** @brief Returns the sample period [s]. */
    [[nodiscard]] constexpr T sample_time() const { return this->data().Ts; }

    /** @brief Resets the law and puts the filter at rest: its output at 0, or at the point's u about an operating point. */
    constexpr void reset() {
        Core::reset();
        cmd_.reset();
        rest();
    }

    // ---- the design ---------------------------------------------------------------------

    /**
     * @brief Installs another design of `design::series`, from the next tick on.
     *
     * The limits (`set_limits`) and the memory stay. A law that is not `valid()`, such as one
     * default-constructed, starts with the design's limits. Refused (false, nothing changed) for a failed
     * design, or one a part refuses.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<detail::composite_result R>
        requires requires(Core& core, const R& r) { core.set_gains(r); }
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        const bool runs = this->valid();
        settle();
        if (!Core::set_gains(result)) {
            return false;
        }
        if (!runs) {
            cmd_ = limited(result);
            rest();
        }
        return true;
    }

    // ---- operating point ----------------------------------------------------------------

    /** @brief Returns the operating point the law works about, as the law's own does. */
    [[nodiscard]] constexpr auto operating_point() const
        requires kPoint
    {
        return law().operating_point();
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * The filter's memory stays, a move from the point's u, so at rest the input moves by the difference of
     * the points' u. Refused (false, nothing changed) as the law refuses it.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename Point>
        requires(kPoint && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        settle(); // about the point the command was formed at
        return law().set_operating_point(op);
    }

    // ---- parts --------------------------------------------------------------------------

    /** @brief Returns the law, with its own functions: its gains, its limits, an estimator. */
    [[nodiscard]] constexpr decltype(auto) law() { return this->template part<0>(); }
    /** @brief Returns the law, read only. */
    [[nodiscard]] constexpr decltype(auto) law() const { return this->template part<0>(); }
    /** @brief Returns the filter, to read. Change it with `set_gains(res)`, as the anti-windup reads its gain at DC. */
    [[nodiscard]] constexpr decltype(auto) filter() const { return this->template part<1>(); }

private:
    /** @brief The filter, to run. */
    [[nodiscard]] constexpr decltype(auto) part_filter() { return this->template part<1>(); }

    /** @brief Whether the tick on @p x runs, kept as its status: every one finite on a SISO law, and always on another, which refuses its own arguments. */
    template<typename... X>
    [[nodiscard]] constexpr bool takes(const X&... x) {
        if constexpr (kSiso) {
            return cmd_.takes(x...);
        } else {
            return cmd_.takes();
        }
    }

    /** @brief The law is told of its last command, once: what the limits made of it, where back_calculate has not said. */
    constexpr void settle() {
        if (pending_) {
            report(cmd_.last(), T{0});
        }
    }

    /**
     * @brief Tells the law that the plant received @p u_sat, @p u_ff of it added after the filter: its command
     *        cut by its share of what the filter's output lost, and by no more than takes it to the command that
     *        holds the filter there (design::series, Algorithm)
     */
    constexpr void report(T u_sat, T u_ff) {
        pending_ = false;
        const T sent = u_sat - u_ff; // the filter's share of it
        const T room = (this->data().inv_dc * deviation(sent)) - deviation(asked_);
        const T excess = damp::clamp(this->data().share * (sent - filtered_), damp::min(room, T{0}), damp::max(room, T{0}));
        law().back_calculate(u_sat, u_sat - asked_ - excess);
    }

    /** @brief The command @p u less the operating point's, formed once; as it is without a point. */
    [[nodiscard]] constexpr T deviation(T u) const {
        if constexpr (kPoint) {
            return detail::formed(u - law().operating_point().u(0));
        } else {
            return u;
        }
    }

    /** @brief The deviation @p v plus the operating point's u; as it is without a point. */
    [[nodiscard]] constexpr T absolute(T v) const {
        if constexpr (kPoint) {
            return v + law().operating_point().u(0);
        } else {
            return v;
        }
    }

    /** @brief The limits of the design @p result, nothing sent yet. */
    template<typename R>
    [[nodiscard]] static constexpr Command limited(const R& result) {
        return Command{damp::as<T>(result.limits.actuator), damp::as<T>(result.limits.actuator_rate), static_cast<T>(result.Ts)};
    }

    /** @brief The record of a law that has run no tick: the input at rest, 0 or the operating point's u. */
    constexpr void rest() {
        asked_ = absolute(T{0});
        filtered_ = asked_;
        pending_ = false;
        cmd_.hand_over(asked_);
    }

    /** @brief The limits on one tick's move, formed where the limit was set. */
    [[nodiscard]] constexpr Bounds<1, T> actuator_move() const { return cmd_.actuator_move(); }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Inner, typename FilterDesign>
Series(const design::SeriesResult<T, Inner, FilterDesign>&)
    -> Series<T, detail::dense_composite_store_t<design::SeriesResult<T, Inner, FilterDesign>, T, detail::SeriesSet<T>>>;

namespace detail {

/** @brief A law with a filter on its command deploys as Series. */
template<typename U, typename Inner, typename FilterDesign>
struct law_family<design::SeriesResult<U, Inner, FilterDesign>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Series<T, composite_store_t<Res, T, Gains, SeriesSet<T>>>; ///< The runtime on a gain store
    /** @brief The filter's gains as the anti-windup reads them, on the design's limits. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return SeriesSet<T, siso_shape_of(Res)>::of(Res);
    }
};

} // namespace detail

} // namespace damp

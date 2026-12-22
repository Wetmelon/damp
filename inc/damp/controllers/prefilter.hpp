// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file prefilter.hpp
 * @brief A filter on a law's reference: design::prefilter → design::PrefilterResult → Prefilter
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export (last_status())
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp" // IWYU pragma: export (operating_point() returns one)

namespace damp {

namespace design {

/**
 * @brief Holds a law's design and the filter's on its reference, checked together.
 *
 * It deploys as a `Law`, as each of its parts does. A loop that reads the law alone, such as
 * `design::loop_margins(plant, res.law)`, takes `law`: the filter is outside the feedback loop.
 *
 * @tparam T      The law's scalar
 * @tparam FilterDesign The filter's design
 * @tparam Inner  The law's design
 */
template<typename T, typename FilterDesign, typename Inner>
struct [[nodiscard]] PrefilterResult {
    static constexpr size_t parts = 2;       ///< The filter and the law
    static constexpr size_t kReferences = 1; ///< The reference r

    FilterDesign filter{};                                ///< The filter's design
    Inner        law{};                                   ///< The law's design
    T            Ts{};                                    ///< [s] The sample period of both
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The filter's design, part 0, or the law's, part 1. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        if constexpr (I == 0) {
            return filter;
        } else {
            return law;
        }
    }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        PrefilterResult<U, decltype(damp::as<U>(filter)), decltype(damp::as<U>(law))> out = detail::convert<T, U>(*this);
        return detail::set_composite_status(out, status); // a filter may lose its poles in U
    }
};

namespace detail {

/** @brief Whether design::prefilter takes the filter @p FilterDesign: the design of a filter of one signal. */
template<typename FilterDesign>
inline constexpr bool prefilter_takes_filter = signal_filter_design<FilterDesign>;

/** @brief Whether design::prefilter takes the law @p R: one with one reference. */
template<typename R>
inline constexpr bool prefilter_takes_law = references_of<R> == 1;

/** @brief The sample period of the law's design @p r: an MPC's its QP's, and a table's its designs'. */
template<typename R>
[[nodiscard]] constexpr auto law_period(const R& r) {
    if constexpr (requires { r.Ts; }) {
        return r.Ts;
    } else if constexpr (requires { r.mpc.Ts; }) {
        return r.mpc.Ts;
    } else {
        return law_period(r.designs[0]);
    }
}

} // namespace detail

/**
 * @brief Designs a law whose reference goes through a filter first.
 *
 * It puts a filter on a law's reference, so that a step of the setpoint reaches the law smoothed. The
 * filter is outside the feedback loop: the law answers a disturbance as it does alone, and its
 * margins stay the ones of its own design. Use it to take the overshoot off a step of the
 * reference, or to keep the step from driving the command into its limit, without a slower loop.
 *
 * The filter is a low-pass (`design::lowpass_1st`, `design::lowpass_2nd`, `design::lowpass<N>`), an
 * FIR filter, or a model of your own (`design::to_coeffs`, `design::second_order_sections`), such as
 * the response you want of the loop. The law has one reference: any SISO law, an LQ law or an MPC
 * with one tracked output, or another composite law. A law with several references is refused at
 * compile time; run a filter of its own on each of them ahead of its tick.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 5.0}, kTs);
 * constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});
 * constexpr auto   kLoop = design::prefilter(kSmooth, kSpeed);
 *
 * static constinit Law<kLoop, float> loop; // both designs are constants of the type
 * float u = loop.step(r, y);               // each period: the PID takes the filtered r
 * @endcode
 *
 * @par Errors
 * - `bad_filter`: the filter is not stable, or its gain at DC is not 1, to √ε of its scalar. Another gain
 *   would scale the setpoint: at 0.9 the output would settle at 0.9·r. A high-pass has a gain of 0.
 *   Scale the numerator of a filter of your own, and use a low-pass with a ripple of 0 dB at DC.
 * - `invalid_sample_time`: the filter is designed at another sample period than the law.
 * - Any status of the filter's design or the law's that failed, the filter's first.
 *
 * @param filter The design of the filter, at the law's sample period
 * @param law    The design of the law, with one reference
 * @return A @ref PrefilterResult, which holds both designs
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §5.3: setpoint filtering
 */
template<typename FilterDesign, typename Inner>
[[nodiscard]] constexpr auto prefilter(const FilterDesign& filter, const Inner& law) {
    constexpr bool kFilter = detail::prefilter_takes_filter<FilterDesign>;
    constexpr bool kLaw = detail::prefilter_takes_law<Inner>;
    static_assert(kFilter, "design::prefilter(filter, law) takes a filter's design first: a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter.");
    static_assert(
        kLaw,
        "design::prefilter filters one reference: give it a law with one, a SISO law's design or an LQ law's or an MPC's with one tracked output "
        "(TrackedOutputs{i}, or an IntegralAction). For several references, run a filter on each ahead of the law's tick."
    );
    if constexpr (kFilter && kLaw) {
        using T = damp::remove_cvref_t<decltype(detail::law_period(law))>;
        PrefilterResult<T, FilterDesign, Inner> out{.filter = filter, .law = law, .Ts = detail::law_period(law)};

        const auto f = detail::signal_filter(filter);
        using F = damp::remove_cvref_t<decltype(f.dc)>;
        const bool fits = f.stable && damp::abs(f.dc - F{1}) <= damp::sqrt(eps<F>()); // past the rounding of its taps, however many

        const T    tol = T{8} * damp::max(eps<T>(), static_cast<T>(eps<F>())) * out.Ts; // a period rounded in the coarser of the two scalars is the same period
        const bool paced = damp::abs(static_cast<T>(filter.Ts) - out.Ts) <= tol;

        const DesignStatus own = !paced ? DesignStatus::invalid_sample_time : (fits ? DesignStatus::ok : DesignStatus::bad_filter);
        return detail::set_composite_status(out, own);
    } else {
        return PrefilterResult<double, FilterDesign, Inner>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

/** @brief The law's design @p r that holds the operating point: a composite's law's, a table's first, a Smith predictor's PID, or itself. */
template<typename R>
[[nodiscard]] constexpr const auto& point_design(const R& r) {
    if constexpr (requires { R::parts; r.law; }) {
        return point_design(r.law);
    } else if constexpr (requires { r.designs[0]; }) {
        return point_design(r.designs[0]);
    } else if constexpr (requires { r.pid; }) {
        return r.pid;
    } else {
        return r;
    }
}

/** @brief The map from the plant's y to the one reference of the law's design @p r: an LQ law's, or 1; no column on a design about no point. */
template<typename R>
[[nodiscard]] constexpr auto reference_from_y(const R& r) {
    if constexpr (requires { r.reference_map(0, 0); r.operating_point.y(0); }) {
        return r.reference_map;
    } else if constexpr (siso_about_point<R>) {
        return Matrix<1, 1, damp::remove_cvref_t<decltype(r.operating_point.y(0))>>::identity();
    } else {
        return NoPart{};
    }
}

/** @brief Whether the law's design @p R is about an operating point its reference has a value at. */
template<typename R>
inline constexpr bool reference_about_point = !damp::is_same_v<decltype(reference_from_y(point_design(damp::declval<const R&>()))), NoPart>;

/** @brief The reference at the operating point of a law about one, where its filter rests, and the map that moves it with the point. */
template<typename T, size_t NY, Checked C = Checked::at_run_time>
struct PrefilterSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    Matrix<1, NY, T> from_y{}; ///< The reference's outputs in y
    T                rest{};   ///< The reference at the point: from_y·y_op

    /** @brief The set of the design @p res: nullopt for a point that is not finite in T. */
    template<typename R>
    [[nodiscard]] static constexpr damp::optional<PrefilterSet> of(const R& res) {
        const auto&  at = point_design(res);
        PrefilterSet set{.from_y = damp::as<T>(reference_from_y(at))};
        set.rest = ColVec<1, T>(set.from_y * damp::as<T>(at.operating_point.y))(0);
        return damp::isfinite(set.rest) ? damp::optional{set} : damp::nullopt;
    }
};

/** @brief The set of a prefilter on the law's design @p R: none about no point. */
template<typename R, typename T, Checked C = Checked::at_run_time>
struct prefilter_set {
    using type = NoOperatorData<T, C>; ///< Nothing
};

/** @brief About one: its PrefilterSet. */
template<typename R, typename T, Checked C>
    requires reference_about_point<R>
struct prefilter_set<R, T, C> {
    using type = PrefilterSet<T, decltype(reference_from_y(point_design(damp::declval<const R&>())))::cols(), C>; ///< The set
};

template<typename R, typename T, Checked C = Checked::at_run_time>
using prefilter_set_t = prefilter_set<R, T, C>::type;

} // namespace detail

/**
 * @brief Runs a law on a filtered reference, as `design::prefilter` designs it.
 *
 * Call it as you call the law: `step(r, …)` with the arguments of the law's own `step`, `step(r, y)` on a
 * SISO law and `step(r, x)` on an LQI. The law gets the filtered r and the rest as it is.
 *
 * @code
 * static constinit Law<kLoop, float> loop; // kLoop = design::prefilter(kSmooth, kSpeed)
 * float u = loop.step(r, y);               // each period
 * float shown = loop.filter().last_output(); // the reference the PID took, to plot
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, …) | one tick: the filter on r, then the law |
 * | track(u, r, …) | in place of `step` while another source drives the plant; the filter rests at r |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | limits(), set_limits(lim) | the law's limits |
 * | last_command(), last_status() | the law's last command, and whether its last tick was taken |
 * | operating_point(), set_operating_point(op) | the law's point, and moves it |
 * | valid(), sample_time() | whether both run; their sample period |
 * | reset() | the filter and the law at rest |
 * | set_gains(res) | installs another design of `design::prefilter`, or nothing |
 * | filter(), law() | the two parts, each with its own functions |
 *
 * @par Handing over
 * `track(u, r, …)` puts the filter at rest at r, so the next `step` at the same arguments starts from u, as
 * the law's own does. A change of r after that is filtered.
 *
 * @par About an operating point
 * r is absolute, as the law takes it. The filter starts at rest at the reference's value at the point, and so
 * does `reset()`. `set_operating_point(op)` leaves the filter where it is, so the reference does not jump.
 *
 * @par A NaN or infinite argument
 * It does not reach the filter. The law refuses the tick as it does alone, and `last_status()` says so. On
 * a SISO law a reading that is not finite holds the filter with the law. An LQ law's or an MPC's filter
 * runs on with a finite r, as those laws' time update does.
 *
 * An LQG that splits its tick into `update`, `control`, and `predict` runs its filter as a `Law` of its own:
 * `u = law.control(filter.step(r))`.
 *
 * @see design::prefilter
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the two designs live, set by `Law<kRes, T>` or deduced from the design
 */
template<typename T, typename Store>
class Prefilter : public detail::CompositeCore<T, Store, 2> {
    using Core = detail::CompositeCore<T, Store, 2>;
    using Inner = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<1>())>; ///< The law

    static constexpr bool kPoint = requires(const Store::Set& set) { set.rest; }; ///< The law is about an operating point

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Prefilter() { rest(); }

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Prefilter(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {
        rest();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the filter on @p r and then the law, and returns the command.
     *
     * @param r The reference, before the filter
     * @param m What the law's own `step` takes after its reference: y, or x
     * @return The law's command; 0 on a law that is not `valid()`
     */
    template<typename... M>
        requires requires(Inner& in, T ref, const M&... m) { in.step(ref, m...); }
    [[nodiscard]] constexpr auto step(T r, const M&... m) {
        using Command = damp::remove_cvref_t<decltype(law().step(r, m...))>;
        if (!this->valid()) {
            return Command{};
        }
        return Command(law().step(taken(r, m...) ? filter().step(r) : r, m...)); // a bad argument goes to the law, which refuses it
    }

    /**
     * @brief Takes the place of `step(r, …)` while another source drives the plant, so that the next
     *        command starts from @p u.
     *
     * @param u The input applied to the plant
     * @param r The reference, where the filter rests
     * @param m What the law's own `track` takes after its reference: y, or x
     */
    template<typename U, typename... M>
        requires requires(Inner& in, const U& applied, T ref, const M&... m) { in.track(applied, ref, m...); }
    constexpr void track(const U& u, T r, const M&... m) {
        if (!this->valid()) {
            return;
        }
        law().track(u, r, m...);
        if (taken(r, m...) && law().last_status() == UpdateStatus::ok) {
            filter().reset(r);
        }
    }

    /** @brief Records the input the plant received, and what was added to the command before the clamp, as the law's own `back_calculate` does. */
    template<typename... U>
        requires requires(Inner& in, const U&... u) { in.back_calculate(u...); }
    constexpr void back_calculate(const U&... u) {
        law().back_calculate(u...);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Resets the law and puts the filter at rest: at 0, or at the reference's value at the operating point. */
    constexpr void reset() {
        Core::reset();
        rest();
    }

    // ---- operating point ----------------------------------------------------------------

    /** @brief Returns the operating point the law works about, as the law's own does. */
    [[nodiscard]] constexpr auto operating_point() const
        requires requires(const Inner& in) { in.operating_point(); }
    {
        return law().operating_point();
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * The filter keeps its output, so the reference the law takes does not jump. Refused (false, nothing
     * changed) as the law refuses it.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename Point>
        requires(kPoint && !Store::constant && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        if (!law().set_operating_point(op)) {
            return false;
        }
        this->data().rest = ColVec<1, T>(this->data().from_y * damp::as<T>(op.y))(0);
        return true;
    }

    // ---- parts --------------------------------------------------------------------------

    /** @brief Returns the filter, with its own functions. */
    [[nodiscard]] constexpr decltype(auto) filter() { return this->template part<0>(); }
    /** @brief Returns the filter, read only. */
    [[nodiscard]] constexpr decltype(auto) filter() const { return this->template part<0>(); }
    /** @brief Returns the law, with its own functions: its gains, its limits, an estimator. */
    [[nodiscard]] constexpr decltype(auto) law() { return this->template part<1>(); }
    /** @brief Returns the law, read only. */
    [[nodiscard]] constexpr decltype(auto) law() const { return this->template part<1>(); }

private:
    /** @brief Whether the filter takes the tick on @p r and the law's other arguments @p m: a finite r, and on a SISO law, which a bad reading holds, all of them. */
    template<typename... M>
    [[nodiscard]] static constexpr bool taken(T r, const M&... m) {
        if constexpr (SisoController<Inner, T>) {
            return damp::isfinite(r) && (damp::isfinite(m) && ...);
        } else {
            return damp::isfinite(r);
        }
    }

    /** @brief The filter at rest where the law rests: at the point's reference on a law about one. */
    constexpr void rest() {
        if constexpr (kPoint) {
            filter().reset(this->data().rest);
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename FilterDesign, typename Inner>
Prefilter(const design::PrefilterResult<T, FilterDesign, Inner>&)
    -> Prefilter<T, detail::dense_composite_store_t<design::PrefilterResult<T, FilterDesign, Inner>, T, detail::prefilter_set_t<Inner, T>>>;

namespace detail {

/** @brief A law with a prefilter deploys as Prefilter. */
template<typename U, typename FilterDesign, typename Inner>
struct law_family<design::PrefilterResult<U, FilterDesign, Inner>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Prefilter<T, composite_store_t<Res, T, Gains, prefilter_set_t<Inner, T>>>; ///< The runtime on a gain store
    /** @brief The reference at the point. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return prefilter_set_t<Inner, T, Checked::where_declared>::of(Res);
    }
};

} // namespace detail

} // namespace damp

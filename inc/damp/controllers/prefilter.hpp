// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file prefilter.hpp
 * @brief Filters a law's reference: design::prefilter → design::PrefilterResult → Prefilter.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/channels.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/per_channel.hpp" // IWYU pragma: export (design::per_channel, for a law with several references)
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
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
 * @tparam Inner  The law's design
 * @tparam FilterDesign The filter's design
 */
template<typename T, typename Inner, typename FilterDesign>
struct [[nodiscard]] PrefilterResult {
    static constexpr size_t parts = 2;                                  ///< The law and the filter
    static constexpr size_t kReferences = detail::references_of<Inner>; ///< The references the law takes

    Inner        law{};                                   ///< The law's design
    FilterDesign filter{};                                ///< The filter's design, or a `per_channel` of them
    T            Ts{};                                    ///< [s] The sample period of both
    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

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
        PrefilterResult<U, decltype(damp::as<U>(law)), decltype(damp::as<U>(filter))> out = detail::convert<T, U>(*this);
        return detail::set_composite_status(out, status); // a filter may lose its poles in U
    }
};

namespace detail {

/** @brief Whether design::prefilter takes the filter @p FilterDesign: the design of a filter of one signal, or a per_channel of them. */
template<typename FilterDesign>
inline constexpr bool prefilter_takes_filter = filters_channels<FilterDesign>;

/** @brief Whether design::prefilter takes the law @p R: one with a reference. */
template<typename R>
inline constexpr bool prefilter_takes_law = references_of<R> > 0;

/** @brief Whether the filter @p filter is one for a reference of a law at the period @p Ts [s]: ok, or what is wrong with it. */
template<typename FilterDesign, typename T>
constexpr DesignStatus reference_filter_status(const FilterDesign& filter, T Ts) {
    const auto f = signal_filter(filter);
    using F = damp::remove_cvref_t<decltype(f.dc)>;
    const bool fits = f.stable && damp::abs(f.dc - F{1}) <= damp::sqrt(eps<F>()); // past the rounding of its taps, however many
    return !filter_runs_at(filter, Ts) ? DesignStatus::invalid_sample_time : (fits ? DesignStatus::ok : DesignStatus::bad_filter);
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
 * the response you want of the loop. The law is any SISO law, an LQ law or an MPC with a tracked output,
 * or another composite law. On one with several references, list a filter for each with
 * `design::per_channel`, and `design::Through{}` for a reference that goes to the law as it is.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 5.0}, kTs);
 * constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
 * constexpr auto   kLoop = design::prefilter(kSpeed, kSmooth);
 *
 * static constinit Law<kLoop, float> loop; // both designs are constants of the type
 * float u = loop.step(r, y);               // each period: the PID takes the filtered r
 *
 * // A law with two references, and as many inputs as the plant has
 * constexpr auto kBoth = design::prefilter(kLqi, design::per_channel(kSmooth, kSmooth));
 * static constinit Law<kBoth, float> both;
 * const ColVec<2, float> v = both.step({r0, r1}, x);
 * @endcode
 *
 * @par Errors
 * - `bad_filter`: the filter is not stable, or its gain at DC is not 1, to √ε of its scalar. Another gain
 *   would scale the setpoint: at 0.9 the output would settle at 0.9·r. A high-pass has a gain of 0.
 *   Scale the numerator of a filter of your own, and use a low-pass with a ripple of 0 dB at DC.
 * - `invalid_sample_time`: the filter is designed at another sample period than the law.
 * - Any status of the law's design or the filter's that failed, the law's first.
 *
 * @param law    The design of the law, with a reference or several
 * @param filter The design of the filter, at the law's sample period, or with several references a `design::per_channel` of one for each
 * @return A @ref PrefilterResult, which holds both designs
 *
 * @see "Advanced PID Control" (Åström & Hägglund, 2006), §5.3: setpoint filtering
 */
template<typename LawDesign, typename FilterDesign>
[[nodiscard]] constexpr auto prefilter(const LawDesign& law, const FilterDesign& filter) {
    using Inner = detail::design_alone_t<LawDesign>;
    constexpr bool kLaw = detail::prefilter_takes_law<Inner>;
    constexpr bool kFilter = detail::prefilter_takes_filter<FilterDesign>;
    static_assert(
        kLaw,
        "design::prefilter(law, filter) takes a law with a reference first: a SISO law's design, or an LQ law's or an MPC's with a tracked output "
        "(TrackedOutputs{i}, or an IntegralAction)."
    );
    static_assert(
        kFilter,
        "design::prefilter(law, filter) takes a filter's design second: a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter, "
        "or on a law with several references design::per_channel of them, one for each."
    );
    if constexpr (kLaw && kFilter) {
        constexpr size_t kReferences = detail::references_of<Inner>;
        if constexpr (detail::check_channels<kReferences, FilterDesign>()) {
            using T = detail::design_scalar_t<Inner>;
            PrefilterResult<T, Inner, FilterDesign> out{.law = detail::design_alone(law), .filter = filter, .Ts = detail::law_period(law)};
            const DesignStatus                      own = detail::first_failed_channel<kReferences>([&](auto i) { return detail::reference_filter_status(detail::part_of_channel<decltype(i)::value>(filter), out.Ts); });
            return detail::set_composite_status(out, own);
        } else {
            return PrefilterResult<double, Inner, FilterDesign>{}; // the message says why: nothing further
        }
    } else {
        return PrefilterResult<double, Inner, FilterDesign>{}; // the message says why: nothing further
    }
}

} // namespace design

namespace detail {

} // namespace detail

/**
 * @brief Runs a law on a filtered reference, as `design::prefilter` designs it.
 *
 * Call it as you call the law: `step(r, …)` with the arguments of the law's own `step`, `step(r, y)` on a
 * SISO law and `step(r, x)` on an LQI. The law gets the filtered r and the rest as it is. On a law with several
 * references r is a `ColVec`.
 *
 * @code
 * static constinit Law<kLoop, float> loop; // kLoop = design::prefilter(kSpeed, kSmooth)
 * float u = loop.step(r, y);               // each period
 * float shown = loop.filter().last_output(); // the reference the PID took, to plot; about a point, its difference from the point's
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(r, …) | one tick: the filter on r, then the law |
 * | track(u, r, …) | in place of `step` while another source drives the plant; the filter rests at r |
 * | back_calculate(u_sat, u_ff) | records the input the plant received, where a stage after the law clamped the command |
 * | actuator_limits(), actuator_rate_limits(), integral_limits(), disturbance_limits(), state_limits() | the law's limits, those it has |
 * | set_limits(opts...) | changes the limits given, and keeps the others |
 * | last_command() | the law's last command |
 * | saturated() | the law's, on one that has it: whether that command is at a limit |
 * | last_status() | what the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one |
 * | operating_point(), set_operating_point(op) | the law's point, and moves it |
 * | valid(), sample_time() | whether both run; their sample period |
 * | reset() | the filter and the law at rest |
 * | set_gains(res) | installs another design of `design::prefilter`, or nothing |
 * | law(), filter() | the two parts, each with its own functions; with several references the filter is a `PerChannel`, and `filter().part<1>()` the second one's |
 *
 * @par Handing over
 * `track(u, r, …)` puts the filter at rest at r, so the next `step` at the same arguments starts from u, as
 * the law's own does. A change of r after that is filtered.
 *
 * @par About an operating point
 * r is absolute, as the law takes it. The filter runs on r less the reference's value at the point, so a small
 * step far from 0 keeps its resolution in float, and it starts at rest there, as `reset()` leaves it. With
 * `set_operating_point(op)` or a redesign about another point, the reference the law takes stays where it is and
 * the filter goes on from there.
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
class Prefilter : public detail::CompositeCore<T, Store, 2, 0> {
    using Core = detail::CompositeCore<T, Store, 2, 0>;
    using Inner = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<0>())>;  ///< The law
    using Filter = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<1>())>; ///< The filter, or a PerChannel of them

    static constexpr size_t kReferences = detail::entries_filtered<Filter>;         ///< The references
    static constexpr bool   kPoint = requires(const Store::Set& set) { set.rest; }; ///< The law is about an operating point

    using References = damp::make_index_sequence<kReferences>;
    using Vector = damp::conditional_t<kReferences == 1, T, const ColVec<kReferences, T>&>; ///< The references as an argument: a number by value

public:
    using Reference = detail::reported_t<kReferences, T>;                    ///< The reference: a number on a law with one, else a ColVec
    using Command = detail::reported_t<detail::commands_given<Inner, T>, T>; ///< The command: a number on a law with one, else a ColVec

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`. */
    constexpr Prefilter() = default;

    /** @brief Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`. */
    template<detail::composite_result R>
    constexpr Prefilter(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one tick, the filter on @p r and then the law, and returns the command.
     *
     * @param r The reference, before the filter
     * @param m What the law's own `step` takes after its reference: y, or x
     * @return The law's command; 0 on a law that is not `valid()`
     */
    template<typename... M>
        requires requires(Inner& in, const Reference& ref, const M&... m) { in.step(ref, m...); }
    [[nodiscard]] constexpr auto step(Vector r, const M&... m) {
        using Returned = damp::remove_cvref_t<decltype(law().step(r, m...))>;
        if (!this->valid()) {
            return Returned{};
        }
        if constexpr (kReferences == 1) {
            return Returned(law().step(reference<0>(filter().step(about<0>(r))), m...));
        } else {
            return Returned(law().step(filtered(r, References{}), m...));
        }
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
        requires requires(Inner& in, const U& applied, const Reference& ref, const M&... m) { in.track(applied, ref, m...); }
    constexpr void track(const U& u, Vector r, const M&... m) {
        if (!this->valid()) {
            return;
        }
        law().track(u, r, m...);
        rest_at(r, References{});
    }

    /** @brief Records the input the plant received, and what was added to the command before the clamp, as the law's own `back_calculate` does. */
    template<typename... U>
        requires requires(Inner& in, const U&... u) { in.back_calculate(u...); }
    constexpr void back_calculate(const U&... u) {
        law().back_calculate(u...);
    }

    // ---- the point and the gains --------------------------------------------------------

    /** @brief Returns the operating point the law works about, as the law's own does. */
    [[nodiscard]] constexpr auto operating_point() const
        requires requires(const Inner& in) { in.operating_point(); }
    {
        return law().operating_point();
    }

    /**
     * @brief Moves the law to another operating point, from the next tick on.
     *
     * The reference the law takes does not jump. Refused (false, nothing changed) as the law refuses it.
     *
     * @note One context owns a law: call this between ticks, from the context that runs them
     *       (docs/guide.md, "Who owns a law").
     */
    template<typename Point>
        requires(kPoint && !Store::constant && requires(Inner& in, const Point& op) { in.set_operating_point(op); })
    [[nodiscard]] constexpr bool set_operating_point(const Point& op) {
        return carrying_filter([&] {
            if (!law().set_operating_point(op)) {
                return false;
            }
            this->data().move_to(damp::as<T>(op.y));
            return true;
        });
    }

    /**
     * @brief Installs another design of `design::prefilter`, from the next tick on: the limits (`set_limits`) and
     *        the memory stay, and the reference the law takes does not jump where the design is about another point.
     *
     * @return False, nothing changed, for a design a part refuses
     */
    template<detail::composite_result R>
        requires requires(Core& core, const R& r) { core.set_gains(r); }
    [[nodiscard]] constexpr bool set_gains(const R& result) {
        return carrying_filter([&] { return Core::set_gains(result); });
    }

    // ---- parts --------------------------------------------------------------------------

    /** @brief Returns the law, with its own functions: its gains, its limits, an estimator. */
    [[nodiscard]] constexpr decltype(auto) law() { return this->template part<0>(); }
    /** @brief Returns the law, read only. */
    [[nodiscard]] constexpr decltype(auto) law() const { return this->template part<0>(); }
    /** @brief Returns the filter, with its own functions. */
    [[nodiscard]] constexpr decltype(auto) filter() { return this->template part<1>(); }
    /** @brief Returns the filter, read only. */
    [[nodiscard]] constexpr decltype(auto) filter() const { return this->template part<1>(); }

private:
    /** @brief The filter on the @p I-th reference. */
    template<size_t I>
    [[nodiscard]] constexpr decltype(auto) filter_of() {
        auto&& all = filter();
        return detail::part_of_channel<I>(all);
    }

    /** @brief The @p I-th reference goes to the law as it is. */
    template<size_t I>
    static constexpr bool kPasses = damp::is_same_v<damp::remove_cvref_t<decltype(damp::declval<Prefilter&>().template filter_of<I>())>, detail::NoPart>;

    /** @brief The @p I-th reference @p r as the filter takes it: less its value at the point, formed once; as it is without a point. */
    template<size_t I>
    [[nodiscard]] constexpr T about(T r) const {
        if constexpr (kPoint) {
            return detail::formed(r - detail::at_channel<I>(this->data().rest));
        } else {
            return r;
        }
    }

    /** @brief The filter's output @p v as the law takes its @p I-th reference: plus the reference's value at the point; as it is without one. */
    template<size_t I>
    [[nodiscard]] constexpr T reference(T v) const {
        if constexpr (kPoint) {
            return v + detail::at_channel<I>(this->data().rest);
        } else {
            return v;
        }
    }

    /** @brief The @p I-th reference @p r through its filter. */
    template<size_t I>
    [[nodiscard]] constexpr T one_filtered(T r) {
        if constexpr (kPasses<I>) {
            return r;
        } else {
            return reference<I>(filter_of<I>().step(about<I>(r)));
        }
    }

    /** @brief The filter on the @p I-th reference at rest on it. */
    template<size_t I>
    constexpr void one_at_rest(T r) {
        if constexpr (kPasses<I>) {
            static_cast<void>(r);
        } else {
            static_cast<void>(filter_of<I>().reset(about<I>(r))); // the arguments are the application's to check
        }
    }

    /** @brief The filter on the @p I-th reference as though its input had always been taken less another value at the point, @p from the last one. */
    template<size_t I>
    constexpr void one_carried(T from) {
        if constexpr (!kPasses<I>) {
            detail::Access::shift_inputs(filter_of<I>(), detail::formed(from - detail::at_channel<I>(this->data().rest)));
        } else {
            static_cast<void>(from);
        }
    }

    /** @brief The references @p r through their filters. */
    template<size_t... I>
    [[nodiscard]] constexpr Reference filtered(const Reference& r, damp::index_sequence<I...> /*references*/) {
        return Reference{one_filtered<I>(r(I))...};
    }

    /** @brief Every filter at rest on its reference in @p r. */
    template<size_t... I>
    constexpr void rest_at(const Reference& r, damp::index_sequence<I...> /*references*/) {
        (one_at_rest<I>(detail::at_channel<I>(r)), ...);
    }

    /** @brief Every filter carried from the references @p from at the last point. */
    template<size_t... I>
    constexpr void carry(const Reference& from, damp::index_sequence<I...> /*references*/) {
        (one_carried<I>(detail::at_channel<I>(from)), ...);
    }

    /**
     * @brief @p move(), which may move the point's reference, then the filter as though its input had always been
     *        taken less the new one, so its output plus that stays where it was: false where @p move() is
     */
    template<typename Move>
    [[nodiscard]] constexpr bool carrying_filter(const Move& move) {
        if constexpr (kPoint) {
            const bool      runs = this->valid(); // a filter that has not run starts at rest at the new point
            const Reference from = this->data().rest;
            if (!move()) {
                return false;
            }
            if (runs) {
                carry(from, References{});
            }
            return true;
        } else {
            return move();
        }
    }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T, typename Inner, typename FilterDesign>
Prefilter(const design::PrefilterResult<T, Inner, FilterDesign>&)
    -> Prefilter<T, detail::dense_composite_store_t<design::PrefilterResult<T, Inner, FilterDesign>, T, detail::point_reference_t<Inner, T>>>;

namespace detail {

/** @brief A law with a prefilter deploys as Prefilter. */
template<typename U, typename Inner, typename FilterDesign>
struct law_family<design::PrefilterResult<U, Inner, FilterDesign>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = Prefilter<T, composite_store_t<Res, T, Gains, point_reference_t<Inner, T>>>; ///< The runtime on a gain store
    /** @brief The reference at the point. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return point_reference_t<Inner, T, Checked::where_declared>::of(Res);
    }
};

} // namespace detail

} // namespace damp

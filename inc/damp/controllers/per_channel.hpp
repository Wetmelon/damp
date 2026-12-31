// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file per_channel.hpp
 * @brief Lists one part for each command or reference of a law with several, for the operators that take one part on a
 *        law with one: design::per_channel → design::PerChannelResult → PerChannel.
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

namespace design {

/**
 * @brief Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel`.
 *
 * It has no state, and costs no code and no RAM.
 *
 * @code
 * constexpr auto kDrive = design::series(kLqg, design::per_channel(kNotch, design::Through{})); // a notch on the first command alone
 * @endcode
 */
struct Through {
    static constexpr bool         success = true;            ///< There is nothing to fail
    static constexpr DesignStatus status = DesignStatus::ok; ///< Ok

    /** @brief Returns itself, as it holds no scalar. */
    template<typename U>
    [[nodiscard]] constexpr Through as() const {
        return {};
    }
};

namespace detail {

/** @brief What a part of a design::per_channel is of: a filter's design (void), or a design option of the kind it names; Through agrees with each. */
template<typename Part>
using channel_part_kind = option_kind_of<Part>::type;

/** @brief Whether @p Part is one that design::per_channel can list: a filter's design, an actuator's curve or its dead zone, or Through. */
template<typename Part>
inline constexpr bool channel_part = damp::is_same_v<Part, Through> || signal_filter_design<Part> || OptionOf<Part, kind::ActuatorCurve> || OptionOf<Part, kind::DeadZone>;

/** @brief The kind of the first of @p Parts that is not Through: void for a filter, and for no such part. */
template<typename... Parts>
struct first_channel_kind {
    using type = void; ///< None
};
/** @brief The first one's, or the rest's after a Through. */
template<typename Part, typename... Rest>
struct first_channel_kind<Part, Rest...> {
    using type = damp::conditional_t<damp::is_same_v<Part, Through>, first_channel_kind<Rest...>, option_kind_of<Part>>::type; ///< The kind
};

/** @brief Whether @p Parts are parts of one kind, Through beside them. */
template<typename... Parts>
inline constexpr bool channel_parts_agree = (channel_part<Parts> && ...)
                                         && ((damp::is_same_v<Parts, Through> || damp::is_same_v<channel_part_kind<Parts>, typename first_channel_kind<Parts...>::type>) && ...);

/** @brief The kind of a per_channel of filters, which is no option. */
struct NoOption {};

/** @brief The option kind of a per_channel of @p Parts: theirs, an actuator's curve where every one is Through, since an actuator without a curve is one in the law's unit, and NoOption for filters. */
template<typename... Parts>
using channels_kind = damp::conditional_t<(signal_filter_design<Parts> || ...), NoOption, damp::conditional_t<(damp::is_same_v<Parts, Through> && ...), kind::ActuatorCurve, typename first_channel_kind<Parts...>::type>>;

/** @brief The scalar of the first filter of @p Parts: double without one, and for options, which each design reads in its own. */
template<typename... Parts>
struct filters_scalar {
    using type = double; ///< None
};
/** @brief The first's. */
template<signal_filter_design Part, typename... Rest>
struct filters_scalar<Part, Rest...> {
    using type = damp::remove_cvref_t<decltype(signal_filter(damp::declval<const Part&>()).dc)>; ///< The scalar
};
/** @brief The rest's, after a Through. */
template<typename... Rest>
struct filters_scalar<Through, Rest...> : filters_scalar<Rest...> {};

} // namespace detail

/**
 * @brief Holds one part for each channel of a law, in the channels' order.
 *
 * One of filters deploys as a `Law`, as each of them does, and runs without a law too.
 *
 * @tparam Parts The parts: filters' designs, actuators' curves, or their dead zones, and `Through`
 */
template<typename... Parts>
struct [[nodiscard]] PerChannelResult {
    static constexpr size_t parts = sizeof...(Parts); ///< The channels

    /** @brief Says whether every part is a filter's design or `Through`, so that the list runs as a `Law`. */
    static constexpr bool filters = ((detail::signal_filter_design<Parts> || damp::is_same_v<Parts, Through>) && ...);

    using scalar = detail::filters_scalar<Parts...>::type; ///< The filters' scalar, the first one's
    using option_kind = detail::channels_kind<Parts...>;   ///< Design option kind: a list of curves goes where one curve does

    damp::tuple<Parts...> channels{};                              ///< The parts, in the channels' order
    bool                  success{false};                          ///< status == DesignStatus::ok
    DesignStatus          status{DesignStatus::invalid_parameter}; ///< ok, or why the first part that failed did

    /** @brief True when every part's design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The I-th channel's part. */
    template<size_t I>
        requires(I < parts)
    [[nodiscard]] constexpr const auto& part() const {
        return damp::get<I>(channels);
    }

    /** @brief The same parts in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        return [&]<size_t... I>(damp::index_sequence<I...> /*channels*/) {
            PerChannelResult<decltype(damp::as<U>(damp::get<I>(channels)))...> out{.channels = {damp::as<U>(damp::get<I>(channels))...}};
            return detail::set_composite_status(out, status); // a filter may lose its poles in U
        }(damp::make_index_sequence<parts>{});
    }
};

namespace detail {

/** @brief The channels that @p Part lists a part for: those of a per_channel, else 0. */
template<typename Part>
inline constexpr size_t channels_listed = 0;
/** @brief A per_channel's. */
template<typename... Parts>
inline constexpr size_t channels_listed<PerChannelResult<Parts...>> = sizeof...(Parts);

/** @brief Whether @p Part is a filter's design, or a per_channel of filters: what a filter's slot on a law with one channel, or with several, takes. */
template<typename Part>
inline constexpr bool filters_channels = signal_filter_design<Part>;
/** @brief A per_channel of filters, some of them or all Through. */
template<typename... Parts>
inline constexpr bool filters_channels<PerChannelResult<Parts...>> = PerChannelResult<Parts...>::filters;

/** @brief Whether @p Part gives a part to each of the @p N channels of a law: itself on one channel, a per_channel of N on more. */
template<size_t N, typename Part>
inline constexpr bool part_for_each = channels_listed<Part> == ((N > 1) ? N : 0);

/** @brief The compile-time check of an operator's part on a law with @p N channels, its commands or its references: part_for_each, with a message for one part on several and one for another count. */
template<size_t N, typename Part>
consteval bool check_channels() {
    constexpr bool kListed = N <= 1 || channels_listed<Part> > 0;
    constexpr bool kCount = !kListed || part_for_each<N, Part>;
    static_assert(
        kListed,
        "This law has several channels, and this is a part for one: give a part for each, in the channels' order, design::per_channel(a, b), with design::Through{} for a channel "
        "that is left as it is. design::series and design::actuator_map take one for each command, and design::prefilter one for each reference."
    );
    static_assert(
        kCount,
        "design::per_channel(a, b, ...) lists another number of parts than the law has channels: one for each command on design::series and design::actuator_map, and one for each "
        "reference on design::prefilter. A law with one takes the part itself, without per_channel."
    );
    return kListed && kCount;
}

/** @brief What a composite checks of a channel without a filter: a gain of 1. */
[[nodiscard]] constexpr SignalFilter<double> signal_filter(const Through& /*through*/) { return {.stable = true, .dc = 1.0, .direct = 1.0}; }

/** @brief Whether the filter @p filter of a channel is designed at the period @p Ts [s]; one without a filter runs at any. */
template<typename FilterDesign, typename T>
[[nodiscard]] constexpr bool filter_runs_at(const FilterDesign& filter, T Ts) {
    if constexpr (damp::is_same_v<FilterDesign, Through>) {
        static_cast<void>(filter);
        static_cast<void>(Ts);
        return true;
    } else {
        return same_period(filter.Ts, Ts);
    }
}

/** @brief The first of @p status_of(I) that is not ok, I an integral_constant, over @p N channels. */
template<size_t N, typename F>
constexpr DesignStatus first_failed_channel(const F& status_of) {
    return [&]<size_t... I>(damp::index_sequence<I...> /*channels*/) {
        DesignStatus status = DesignStatus::ok;
        ((status = (status == DesignStatus::ok) ? status_of(damp::integral_constant<size_t, I>{}) : status), ...);
        return status;
    }(damp::make_index_sequence<N>{});
}

} // namespace detail

/**
 * @brief Lists one part for each channel of a law with several commands or references, in the channels' order.
 *
 * Lists a filter, an actuator curve, or a dead zone for each channel of a controller with several commands or
 * references. It goes where one part goes on a controller with one: `design::series` takes a filter for each command, `design::prefilter` a filter for each
 * reference, and `design::actuator_map` a curve, a dead zone, or both for each command. `design::Through{}` leaves a
 * channel as it is.
 *
 * One part alone is refused on such a law, and so is a list of another length than the law's channels. To put the same
 * filter on every channel, list it once for each.
 *
 * @code
 * constexpr auto kLqg = design::state_feedback(kPlant, kTs, kCost, kNoise, design::TrackedOutputs{0, 1}); // two inputs, two references
 *
 * // a notch on the first command, none on the second, and a clamp on each
 * constexpr auto kDrive = design::series(kLqg, design::per_channel(kNotch, design::Through{}), design::ActuatorLimits{.lower = {-12.0, -5.0}, .upper = {12.0, 5.0}});
 * // a low-pass on each reference
 * constexpr auto kLoop = design::prefilter(kDrive, design::per_channel(kSmooth, kSmooth));
 *
 * static constinit Law<kLoop, float> loop;
 * const ColVec<2, float> u = loop.step({r0, r1}, y); // each period
 * @endcode
 *
 * The parts are of one kind: filters, curves, or dead zones. On `design::actuator_map` the curves go in one list and the
 * dead zones in another.
 *
 * @par Errors
 * - Any status of a part's design that failed, the first one's.
 *
 * @param parts The parts, two at least: the designs of filters, `ActuatorCurve`s, or `DeadZone`s, and `Through`
 * @return A @ref PerChannelResult, which holds the parts
 */
template<typename... Parts>
[[nodiscard]] constexpr auto per_channel(const Parts&... parts) {
    constexpr bool kSeveral = sizeof...(Parts) > 1;
    constexpr bool kAgree = detail::channel_parts_agree<Parts...>;
    static_assert(kSeveral, "design::per_channel(a, b, ...) lists a part for each channel of a law with two or more: a law with one takes the part itself.");
    static_assert(
        kAgree,
        "design::per_channel(a, b, ...) lists parts of one kind, in the channels' order: designs of filters, ActuatorCurves, or DeadZones, with design::Through{} for a channel that takes "
        "none. On design::actuator_map the curves go in one per_channel and the dead zones in another."
    );
    PerChannelResult<Parts...> out{.channels = {parts...}};
    if constexpr ((detail::design_option<Parts> || ...)) {
        static_cast<void>(detail::set_status(out, DesignStatus::ok)); // options: the design that takes them checks them
    } else {
        static_cast<void>(detail::set_composite_status(out, DesignStatus::ok));
    }
    return out;
}

} // namespace design

/**
 * @brief Runs a filter for each entry of a vector, as `design::per_channel` lists them.
 *
 * `Series::filter()` and `Prefilter::filter()` return one on a law with several channels. It runs on its own too: an
 * LQG that splits its tick into `update`, `control`, and `predict` filters its references with one.
 *
 * @code
 * static constexpr auto kSmoothed = design::per_channel(kSmooth, design::Through{});
 * static constinit Law<kSmoothed, float> smooth;
 * const auto u = law.control(smooth.step({r0, r1})); // each period
 * @endcode
 *
 * | Member | What it is |
 * | --- | --- |
 * | step(x) | one tick: each filter on its entry; an entry with a `design::Through` as it is |
 * | reset(), reset(x) | every filter at rest, on 0 or on x |
 * | `part<I>()` | the I-th channel's filter, with its own functions |
 * | valid() | whether every filter runs |
 * | set_gains(res) | installs another list of the same kinds of filters, or nothing |
 *
 * @see design::per_channel
 *
 * @tparam T     Scalar type, float or double
 * @tparam Store Where the filters' designs live, set by `Law<kRes, T>` or deduced from the design
 * @tparam N     The number of channels
 */
template<typename T, typename Store, size_t N>
class PerChannel : public detail::CompositeCore<T, Store, N, N> {
    using Core = detail::CompositeCore<T, Store, N, N>;
    using Channels = damp::make_index_sequence<N>;

    /** @brief The @p I-th channel has no filter. */
    template<size_t I>
    static constexpr bool kPasses = damp::is_same_v<typename Store::template sub<I, void>, detail::NoPart>;

public:
    /** @brief Constructs the filters of a `constexpr` design, whose type holds them; without a design they are not `valid()`. */
    constexpr PerChannel() = default;

    /** @brief Constructs the filters from their designs. A failed one does not compile when constant-evaluated, and at run time leaves them not `valid()`. */
    template<detail::composite_result R>
    constexpr PerChannel(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {}

    /**
     * @brief Runs one tick: each filter on its entry of @p x.
     *
     * @return The filtered entries; 0 where the filters are not `valid()`
     */
    constexpr ColVec<N, T> step(const ColVec<N, T>& x) {
        if (!this->valid()) {
            return {};
        }
        return each_step(x, Channels{});
    }

    using Core::reset;

    /**
     * @brief Starts every filter at rest on a constant input @p x.
     *
     * @return False, nothing changed, for an entry that is not finite
     */
    [[nodiscard]] constexpr bool reset(const ColVec<N, T>& x) {
        for (size_t i = 0; i < N; ++i) {
            if (!damp::isfinite(x(i))) {
                return false;
            }
        }
        return each_reset(x, Channels{});
    }

private:
    /** @brief The @p I-th filter's tick. */
    template<size_t I>
    [[nodiscard]] constexpr T one_step(T x) {
        if constexpr (kPasses<I>) {
            return x;
        } else {
            return this->template part<I>().step(x);
        }
    }

    /** @brief The @p I-th filter at rest on @p x. */
    template<size_t I>
    [[nodiscard]] constexpr bool one_reset(T x) {
        if constexpr (kPasses<I>) {
            static_cast<void>(x);
            return true;
        } else {
            return this->template part<I>().reset(x);
        }
    }

    /** @brief Every filter's tick. */
    template<size_t... I>
    constexpr ColVec<N, T> each_step(const ColVec<N, T>& x, damp::index_sequence<I...> /*channels*/) {
        return ColVec<N, T>{one_step<I>(x(I))...};
    }

    /** @brief Every filter at rest. */
    template<size_t... I>
    [[nodiscard]] constexpr bool each_reset(const ColVec<N, T>& x, damp::index_sequence<I...> /*channels*/) {
        return (one_reset<I>(x(I)) && ...);
    }
};

/** @brief Deduce the runtime from its design, in the scalar of the filters. */
template<typename... Parts>
PerChannel(const design::PerChannelResult<Parts...>&) -> PerChannel<
    typename design::PerChannelResult<Parts...>::scalar,
    detail::dense_composite_store_t<design::PerChannelResult<Parts...>, typename design::PerChannelResult<Parts...>::scalar>,
    sizeof...(Parts)>;

namespace detail {

/** @brief The entries that the runtime @p Filter filters: a PerChannel's, else 1. */
template<typename Filter>
inline constexpr size_t entries_filtered = 1;
/** @brief A PerChannel's. */
template<typename T, typename Store, size_t N>
inline constexpr size_t entries_filtered<PerChannel<T, Store, N>> = N;

/** @brief A per_channel's members, counted by hand, as a sum's are (SumResult): the count by braces is ambiguous on a tuple. */
template<typename... Parts>
inline constexpr size_t member_count<design::PerChannelResult<Parts...>> = 3;

/** @brief A channel without a filter runs as nothing, on every spelling. */
template<>
struct law_family<design::Through> : law_family<NoPart> {};

/** @brief A filter for each channel deploys as PerChannel. */
template<typename... Parts>
    requires(design::PerChannelResult<Parts...>::filters)
struct law_family<design::PerChannelResult<Parts...>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = PerChannel<T, composite_store_t<Res, T, Gains>, sizeof...(Parts)>; ///< The runtime on a gain store
};

} // namespace detail

} // namespace damp

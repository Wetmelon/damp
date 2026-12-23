// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file limit_options.hpp
 * @brief A law's limits set and read at run time as the options its design takes: the storage they
 *        are held in, a box as an option and an option as a box, and set_limits(opts...) itself
 *
 * A law or an estimator holds its limits in one struct, its *storage* (CommandLimits,
 * PIDLimits, RLSLimits, …), which its design's result holds too, as `.limits`. The storage is the
 * library's: a user reads and sets each limit as the option that the design call took. A class with
 * limits then has, with detail::Access as its friend:
 *
 * - private, `limits()`, the storage of the limits in force, and `take_limits(lim)`, which puts a
 *   whole storage in force or refuses it (false, nothing changed);
 * - private, `holds_limit<Kind>`, false for a kind of limit that a `constexpr` design's Law and its
 *   ::Tunable have no place for, as the design left the option out;
 * - public, a getter per kind, `actuator_limits()`, `limit_option<design::ActuatorLimits<1, T>>(limits())`;
 * - public, `set_limits(opts...)`, which is set_limit_options<Kinds>(*this, opts...) with the kinds
 *   the law holds.
 *
 * limit_member names the storage's member of each kind, and lay_over puts an option on it. A demand
 * limit takes an overload of lay_over of its own, and demand_option is its getter's. What another option
 * holds beside its box (an index list, a softness, the rows of a CoupledLimits) stays the design's: such
 * a law has, private, `same_rows(option)`, which refuses another.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/access.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::detail {

// ---- the storage --------------------------------------------------------------------

/**
 * @brief The limits of a SISO law on its command and on the command's move, as it holds them.
 *
 * The laws with these two limits and no other: SMCController, STSMCController, LeadLagController,
 * SwitchedController, and the operators' own clamp (Series, Sum, ActuatorMap). A law with a limit on its
 * memory too has a storage of its own: PIDLimits, PRLimits, and ESCLimits.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct CommandLimits {
    Bounds<1, T> actuator{};      ///< The command u [lower, upper], unbounded by default
    Bounds<1, T> actuator_rate{}; ///< The command's rate [lower, upper], in u's units per second, unbounded by default

    /** @brief Whether every limit is a box: its ends finite, the lower at most the upper. */
    [[nodiscard]] constexpr bool valid() const { return actuator.valid() && actuator_rate.valid(); }

    /** @brief The same limits in another scalar (an unbounded end stays one). */
    template<typename U>
    [[nodiscard]] constexpr CommandLimits<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

// ---- a box and its option --------------------------------------------------------------

/**
 * @brief Whether a limit option's end was left out: its first entry still holds its default, the
 *        other end's unbounded value (+max() on a lower end, −max() on an upper one), which no
 *        end of its own takes (no_end). A NaN entry is not the mark, so the design still refuses it.
 */
template<typename U>
[[nodiscard]] constexpr bool end_left_out(U first, U mark) {
    if constexpr (damp::floating_point<U>) {
        if (!damp::isfinite(first)) {
            return false; // a NaN end is given: the design refuses it
        }
    }
    return first == mark;
}

/**
 * @brief The box of the ends @p lower and @p upper of an actuator limit on N entries, each a
 *        EndField, in the scalar `T`: an end left out is unbounded, and Bounds::as keeps an
 *        unbounded end one
 */
template<size_t N, typename T, typename Field>
[[nodiscard]] constexpr Bounds<N, T> limit_box(const Field& lower, const Field& upper) {
    using U = damp::remove_cvref_t<decltype(lower[0])>;
    using S = damp::conditional_t<damp::floating_point<U>, U, T>; // integer ends read as T
    const bool   has_lower = !end_left_out(lower[0], damp::numeric_limits<U>::max());
    const bool   has_upper = !end_left_out(upper[0], -damp::numeric_limits<U>::max());
    Bounds<N, S> box{}; // unbounded
    for (size_t i = 0; i < N; ++i) {
        if (has_lower) {
            box.lower(i) = static_cast<S>(lower[i]);
        }
        if (has_upper) {
            box.upper(i) = static_cast<S>(upper[i]);
        }
    }
    return damp::as<T>(box);
}

/** @brief The entries of a limit option at each end: what it lists (a CoupledLimits' rows), or its count, the first template argument of the others. */
template<typename Option>
inline constexpr size_t limit_entries = [] {
    if constexpr (requires { Option::listed; }) {
        return Option::listed;
    } else {
        return size_t{0};
    }
}();
/** @brief The count of ActuatorLimits<N, T> and the like. */
template<template<size_t, typename> class Option, size_t N, typename T>
inline constexpr size_t limit_entries<Option<N, T>> = N;
/** @brief A DemandLimit's one cap: its first argument counts its outer terms. */
template<size_t M, typename T>
inline constexpr size_t limit_entries<design::DemandLimit<M, T>> = 1;
/** @brief The caps of a DemandLimits. */
template<size_t K, size_t M, typename T>
inline constexpr size_t limit_entries<design::DemandLimits<K, M, T>> = K;

/** @brief The channels of the box @p Box. */
template<typename Box>
inline constexpr size_t box_size = 0;
/** @brief The channels of a Bounds<N, T>. */
template<size_t N, typename T>
inline constexpr size_t box_size<Bounds<N, T>> = N;
/** @brief The caps of a demand limit's DemandTerms<N, T, C>. */
template<size_t N, typename T, size_t C>
inline constexpr size_t box_size<DemandTerms<N, T, C>> = C;

/** @brief The member of a storage @p lim that holds the limit of the option kind @p Kind: one line per kind. */
template<typename Kind, typename Limits>
[[nodiscard]] constexpr auto& limit_member(Limits& lim) {
    if constexpr (damp::is_same_v<Kind, kind::ActuatorLimits>) {
        return lim.actuator;
    } else if constexpr (damp::is_same_v<Kind, kind::ActuatorRateLimits>) {
        return lim.actuator_rate;
    } else if constexpr (damp::is_same_v<Kind, kind::IntegralLimits>) {
        if constexpr (requires { lim.resonant; }) {
            return lim.resonant; // a PR's integral term is its resonant terms' sum
        } else {
            return lim.integral;
        }
    } else if constexpr (damp::is_same_v<Kind, kind::DisturbanceLimits>) {
        return lim.disturbance;
    } else if constexpr (damp::is_same_v<Kind, kind::DemandLimit>) {
        return lim.demand;
    } else if constexpr (damp::is_same_v<Kind, kind::OutputLimits>) {
        return lim.output;
    } else if constexpr (damp::is_same_v<Kind, kind::StateLimits>) {
        return lim.state;
    } else if constexpr (damp::is_same_v<Kind, kind::CoupledLimits>) {
        return lim.coupled;
    } else if constexpr (damp::is_same_v<Kind, kind::OptimumLimits>) {
        return lim.optimum;
    } else if constexpr (damp::is_same_v<Kind, kind::FrequencyLimits>) {
        return lim; // a PLL's and a SOGI-FLL's band: the option is the storage
    } else {
        static_assert(damp::is_same_v<Kind, kind::ParameterLimits>, "limit_member: a kind of limit with no member of its own: add its line.");
        return lim.parameters;
    }
}

/**
 * @brief The option @p Option of its kind's box in the storage @p lim, as a law's getter returns it: both
 *        ends given, an unbounded one at its ∓max(), so set_limits takes it back as it is
 */
template<typename Option, typename Limits>
[[nodiscard]] constexpr Option limit_option(const Limits& lim) {
    const auto& box = limit_member<typename Option::option_kind>(lim);
    Option      o{};
    for (size_t i = 0; i < limit_entries<Option>; ++i) {
        o.lower[i] = box.lower(i);
        o.upper[i] = box.upper(i);
    }
    return o;
}

/** @brief Puts the band @p o in place of a PLL's or a SOGI-FLL's @p lim, in its scalar. */
template<typename Limits, OptionOf<kind::FrequencyLimits> Band>
constexpr void lay_over(Limits& lim, const Band& o) {
    lim = damp::as<damp::remove_cvref_t<decltype(lim.lower)>>(o);
}

/** @brief Puts the option @p o on its kind's box in the storage @p lim, in the storage's scalar: an end left out is unbounded. */
template<typename Limits, typename Option>
constexpr void lay_over(Limits& lim, const Option& o) {
    auto& box = limit_member<typename Option::option_kind>(lim);
    box = limit_box<limit_entries<Option>, damp::remove_cvref_t<decltype(box.lower(0))>>(o.lower, o.upper);
}

/**
 * @brief The demand limit @p terms as the option an LQ law's getter returns: a DemandLimit for one cap, a
 *        DemandLimits, innermost first, for more
 *
 * Each `.outer` has a place for every one of the N terms: the cap's own list, in order, then `none` in the
 * places left over, which lay_over reads as no term. A limit that is off is one whose state is left out.
 */
template<size_t N, typename T, size_t C>
[[nodiscard]] constexpr auto demand_option(const DemandTerms<N, T, C>& terms) {
    constexpr size_t none = DemandTerms<N, T, C>::none;
    const auto       cap = [&](size_t c) {
        design::DemandLimit<N, T> d{};
        size_t                    listed = 0;
        for (size_t j = 0; j < N; ++j) {
            d.outer[j] = none;
        }
        for (size_t j = 0; j < N; ++j) {
            if (terms.state != none && terms.outer(c, j)) {
                d.outer[listed++] = j;
            }
        }
        d.state = terms.state;
        d.lower = terms.lim.lower(c);
        d.upper = terms.lim.upper(c);
        return d;
    };
    if constexpr (C == 1) {
        return cap(0);
    } else {
        return [&]<size_t... I>(damp::index_sequence<I...>) { return design::DemandLimits(cap(I)...); }(damp::make_index_sequence<C>{});
    }
}

/**
 * @brief Puts the caps @p d on the demand limit in the storage @p lim, or turns it off, where each cap
 *        leaves out its state and both ends (DemandLimit<1>{})
 *
 * The places of an `.outer` after its first that hold `none` list no term (demand_option). A list the law
 * cannot use, or a cap with an end and no state, leaves the storage's limit unusable, which take_limits refuses.
 */
template<typename Limits, size_t C, size_t M, typename U>
constexpr void lay_over(Limits& lim, const design::DemandLimits<C, M, U>& d) {
    using Terms = damp::remove_cvref_t<decltype(lim.demand)>;
    auto listed = d;
    bool off = true;
    for (auto& cap : listed.caps) {
        off = off && cap.state == Terms::none && end_left_out(cap.lower, -damp::numeric_limits<U>::max()) && end_left_out(cap.upper, damp::numeric_limits<U>::max());
        while (cap.terms > 1 && cap.outer[cap.terms - 1] == Terms::none) {
            --cap.terms;
        }
    }
    lim.demand = off ? Terms{} : Terms(listed);
}

/** @brief Puts the demand limit @p d on the storage @p lim, as the one cap of a DemandLimits. */
template<typename Limits, size_t M, typename U>
constexpr void lay_over(Limits& lim, const design::DemandLimit<M, U>& d) {
    lay_over(lim, design::DemandLimits(d));
}

// ---- the limits of a law that another law runs -------------------------------------------

/**
 * @brief The box of a law's ActuatorLimits or ActuatorRateLimits, @p Kind, for a law that runs it: as the
 *        law stores it, or by its getter on a law of the user's own; a box of no channel from one that
 *        tells none (tells_limit)
 */
template<typename Kind, typename L>
[[nodiscard]] constexpr auto told_limit(const L& law) {
    constexpr bool kRate = damp::is_same_v<Kind, kind::ActuatorRateLimits>;
    static_assert(kRate || damp::is_same_v<Kind, kind::ActuatorLimits>, "told_limit: a limit on the command or on its rate.");
    if constexpr (kRate && requires { Access::limits(law).actuator_rate.lower(0); }) {
        return Access::limits(law).actuator_rate;
    } else if constexpr (!kRate && requires { Access::limits(law).actuator.lower(0); }) {
        return Access::limits(law).actuator;
    } else if constexpr (kRate && requires { law.actuator_rate_limits(); }) {
        const auto o = law.actuator_rate_limits();
        return limit_box<1, damp::remove_cvref_t<decltype(o.lower[0])>>(o.lower, o.upper);
    } else if constexpr (!kRate && requires { law.actuator_limits(); }) {
        const auto o = law.actuator_limits();
        return limit_box<1, damp::remove_cvref_t<decltype(o.lower[0])>>(o.lower, o.upper);
    } else {
        static_cast<void>(law);
        return Bounds<0, float>{};
    }
}

/** @brief Whether the law @p L tells its limit of the kind @p Kind to a law that runs it (told_limit). */
template<typename Kind, typename L>
inline constexpr bool tells_limit = box_size<decltype(told_limit<Kind>(damp::declval<const L&>()))> > 0;

// ---- set_limits(opts...) --------------------------------------------------------------

/** @brief The law @p L has a place for a limit of the kind of each option of @p Opts (Access::holds_limit). */
template<typename L, typename... Opts>
inline constexpr bool limits_held = (Access::holds_limit<L, typename Opts::option_kind> && ...);

/** @brief Each option of @p Opts has as many entries at its ends as its kind's box in the storage @p Limits. */
template<typename Limits, typename... Opts>
inline constexpr bool limits_fit = ((limit_entries<Opts> == box_size<damp::remove_cvref_t<decltype(limit_member<typename Opts::option_kind>(damp::declval<Limits&>()))>>) && ...);

/**
 * @brief A law's set_limits(opts...): the options @p opts laid over the limits in force, the kinds left
 *        out as they are, and all of them put in force or none (its take_limits)
 *
 * An option of a kind not among @p Kinds does not compile, nor a second one of a kind, with the message
 * that a design call gives (option_set::check). Nor does one the law has no place for (limits_held), or
 * one of another size (limits_fit).
 *
 * @tparam Kinds The option_set of the limits the law has
 * @return false, nothing changed, where take_limits refuses them, or an option's list, softness, or rows are not the design's
 */
template<typename Kinds, typename L, typename... Opts>
[[nodiscard]] constexpr bool set_limit_options(L& law, const Opts&... opts) {
    Kinds::template check<Opts...>();
    if constexpr (Kinds::template known<Opts...> && Kinds::template unique<Opts...>) { // the rest, once that is refused with its own message
        static_assert(
            limits_held<L, Opts...>,
            "This law has no place for a limit of this kind: its design left the option out, so its Law and ::Tunable hold none, or the law has no such term (a P's integral). "
            "Give the limit in the design call, or run the ::Dense, which holds the limits that a design leaves out. An MPC's and an MHE's ::Dense holds those on u and on the disturbance alone: "
            "give its limit on a rate, an output, a state, or a combination in the design call, its ends left out where they are set later."
        );
        auto           lim = Access::limits(law);
        constexpr bool kFit = limits_fit<decltype(lim), Opts...>;
        static_assert(kFit || !limits_held<L, Opts...>, // one the law does not hold has its own message, above
                      "A limit given to set_limits has one entry for each that the law bounds, at each end given: .upper = {a, b} for two, a bare number for one alone. "
                      "A demand limit has as many caps as the design's.");
        if constexpr (kFit) {
            if (!(Access::same_rows(law, opts) && ...)) {
                return false;
            }
            (lay_over(lim, opts), ...);
            return Access::take_limits(law, lim);
        }
    }
    (static_cast<void>(opts), ...);
    return false;
}

} // namespace damp::detail

namespace damp::design::detail {

using ::damp::detail::CommandLimits;
using ::damp::detail::end_left_out;
using ::damp::detail::limit_box;

} // namespace damp::design::detail

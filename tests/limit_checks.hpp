// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// What set_limits(opts...) and the getters promise on every law and estimator (#701), checked on a runtime
// and one good option per kind it has; and the limits of a SISO law for a test that runs them all.

#include <cstddef>

#include "damp/control.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

namespace damp::test {

/** The limit of @p law of the kind of the option @p Option, by the kind's getter. */
template<typename Option, typename L>
constexpr auto limit_of(const L& law) {
    using K = Option::option_kind;
    namespace kind = design::kind;
    if constexpr (damp::is_same_v<K, kind::ActuatorLimits>) {
        return law.actuator_limits();
    } else if constexpr (damp::is_same_v<K, kind::ActuatorRateLimits>) {
        return law.actuator_rate_limits();
    } else if constexpr (damp::is_same_v<K, kind::IntegralLimits>) {
        return law.integral_limits();
    } else if constexpr (damp::is_same_v<K, kind::DisturbanceLimits>) {
        return law.disturbance_limits();
    } else if constexpr (damp::is_same_v<K, kind::OptimumLimits>) {
        return law.optimum_limits();
    } else if constexpr (damp::is_same_v<K, kind::ParameterLimits>) {
        return law.parameter_limits();
    } else {
        static_assert(damp::is_same_v<K, kind::FrequencyLimits>, "limit_of: add the kind's getter");
        return law.frequency_limits();
    }
}

/** An end's entry @p i, a number where the option has one channel by its type (FrequencyLimits). */
template<typename End>
constexpr auto& end_at(End& end, size_t i) {
    if constexpr (requires { end[i]; }) {
        return end[i];
    } else {
        static_cast<void>(i);
        return end;
    }
}

/** Two options of one kind hold the same ends, exactly: they are copies. */
template<typename Option>
bool same_ends(const Option& a, const Option& b) {
    constexpr size_t n = damp::max(detail::limit_entries<Option>, size_t{1});
    bool             same = true;
    for (size_t i = 0; i < n; ++i) {
        same = same && end_at(a.lower, i) == end_at(b.lower, i) && end_at(a.upper, i) == end_at(b.upper, i);
    }
    return same;
}

/**
 * @p law's set_limits and its getters, with @p good, one option per kind it has, in its scalar and other
 * than the ones in force: a getter's option goes back in and changes nothing, one kind set leaves the
 * others, several are all or nothing, and an end that is NaN or ±Inf or a box whose ends cross is refused.
 */
template<typename L, typename... Options>
void check_limits(L law, const Options&... good) {
    const L    before = law;
    const auto same = [](const L& a, const L& b) { return (same_ends(limit_of<Options>(a), limit_of<Options>(b)) && ...); };
    static_assert((damp::is_same_v<decltype(limit_of<Options>(law)), Options> && ...), "each getter returns the design's option, in the law's scalar");

    CHECK((law.set_limits(limit_of<Options>(law)) && ...));
    CHECK(law.set_limits(limit_of<Options>(law)...));
    CHECK(same(law, before));

    const auto each = [&]<typename Option>(const Option& one) {
        CHECK_FALSE(same_ends(limit_of<Option>(before), one)); // or the checks below would show nothing
        L moved = before;
        REQUIRE(moved.set_limits(one));
        CHECK(same_ends(limit_of<Option>(moved), one));
        REQUIRE(moved.set_limits(limit_of<Option>(before))); // its own back: the others never moved
        CHECK(same(moved, before));

        using T = damp::remove_cvref_t<decltype(end_at(one.lower, 0))>;
        const auto refused = [&](const Option& bad) {
            L other = before;
            CHECK_FALSE(other.set_limits(bad));
            CHECK(same(other, before));
            if constexpr (sizeof...(Options) > 1) { // beside the good options of the other kinds: none is taken
                const auto beside = [&]<typename G>(const G& g) {
                    if constexpr (damp::is_same_v<G, Option>) {
                        return bad;
                    } else {
                        return g;
                    }
                };
                CHECK_FALSE(other.set_limits(beside(good)...));
                CHECK(same(other, before));
            }
        };
        constexpr size_t last = damp::max(detail::limit_entries<Option>, size_t{1}) - 1;
        for (const T wild : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            Option bad = one;
            end_at(bad.lower, last) = wild;
            refused(bad);
            bad = one;
            end_at(bad.upper, last) = wild;
            refused(bad);
        }
        Option crossed = one;
        end_at(crossed.lower, last) = end_at(one.upper, last) + T{1};
        refused(crossed);
    };
    (each(good), ...);

    REQUIRE(law.set_limits(good...));
    CHECK((same_ends(limit_of<Options>(law), good) && ...));
}

/** The limits on the command and its rate set to none, those @p law holds: true, as neither can be refused. */
template<typename L>
bool unbound_command(L& law) {
    bool taken = true;
    if constexpr (detail::limits_held<L, design::ActuatorLimits<>>) {
        taken = law.set_limits(design::ActuatorLimits<>{});
    }
    if constexpr (detail::limits_held<L, design::ActuatorRateLimits<>>) {
        taken = law.set_limits(design::ActuatorRateLimits<>{}) && taken;
    }
    return taken;
}

// ---- the limits of any SISO law ---------------------------------------------------------
// An ADRC is an LQ law, which reads and takes its limits as one struct until stage 2 of #701: these go then.

/** @p law's limits on its command. */
template<typename L>
auto actuator_limits(const L& law) {
    if constexpr (requires { law.actuator_limits(); }) {
        return law.actuator_limits();
    } else {
        const auto box = law.limits().actuator;
        return design::ActuatorLimits<1, damp::remove_cvref_t<decltype(box.lower(0))>>{.lower = box.lower(0), .upper = box.upper(0)};
    }
}

/** @p law's limits on its command's rate. */
template<typename L>
auto actuator_rate_limits(const L& law) {
    if constexpr (requires { law.actuator_rate_limits(); }) {
        return law.actuator_rate_limits();
    } else {
        const auto box = law.limits().actuator_rate;
        return design::ActuatorRateLimits<1, damp::remove_cvref_t<decltype(box.lower(0))>>{.lower = box.lower(0), .upper = box.upper(0)};
    }
}

/** @p law's limits set to @p opts, the others kept. */
template<typename L, typename... Options>
bool set_limits(L& law, const Options&... opts) {
    if constexpr (requires { law.actuator_limits(); }) {
        return law.set_limits(opts...);
    } else {
        auto lim = law.limits();
        (detail::lay_over(lim, opts), ...);
        return law.set_limits(lim);
    }
}

} // namespace damp::test

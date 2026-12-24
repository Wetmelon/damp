// expect-error: An option without one that it needs
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A need with no message of its own, on a list that no design has (design/options.hpp, refuse_unmet).
#include "plants.hpp"

using Options = design::detail::option_set<
    design::kind::ActuatorLimits, design::detail::needs<design::kind::ActuatorRateLimits, design::kind::ActuatorLimits>>;

/** @brief A design that bounds a move only inside a range. */
template<typename... Opts>
constexpr bool bounded(const Opts&... /*opts*/) {
    Options::check<Opts...>();
    return true;
}

static_assert(bounded(
    design::ActuatorRateLimits{.lower = -1.0, .upper = 1.0}
#ifdef FIXED
    ,
    design::ActuatorLimits{.lower = -5.0, .upper = 5.0}
#endif
));

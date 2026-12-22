// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A filter design that takes no options, without its Ts (design/options.hpp, refuse_without_ts).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kPeak = design::peaking({.frequency = 10.0, .gain_db = 6.0, .Q = 1.0}, kTs);
#else
constexpr auto kPeak = design::peaking({.frequency = 10.0, .gain_db = 6.0, .Q = 1.0});
#endif

// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A spec-first design without its Ts, its spec in braces, an option after it (design/options.hpp,
// refuse_without_ts).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kPr = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 3.0}, kTs, design::AntiWindup{.tracking_time = 0.1});
#else
constexpr auto kPr = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 3.0}, design::AntiWindup{.tracking_time = 0.1});
#endif

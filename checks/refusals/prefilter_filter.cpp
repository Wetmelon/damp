// expect-error: takes a filter's design first
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A prefilter's two designs in the wrong order (design::detail::prefilter_takes_filter).
#include "plants.hpp"

constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::prefilter(kSmooth, kPid);
#else
constexpr auto kLoop = design::prefilter(kPid, kSmooth);
#endif

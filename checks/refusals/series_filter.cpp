// expect-error: takes a filter's design second
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A series's two designs in the wrong order (design::detail::signal_filter_design).
#include "plants.hpp"

constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::series(kPid, kSmooth);
#else
constexpr auto kLoop = design::series(kSmooth, kPid);
#endif

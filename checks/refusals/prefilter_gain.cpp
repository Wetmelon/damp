// expect-error: its gain at DC is not 1 ahead of a law
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A prefilter that would scale the setpoint (DesignStatus::bad_filter).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kFilter = design::lowpass_1st({.cutoff = 2.0}, kTs);
#else
constexpr auto kFilter = design::highpass_1st({.cutoff = 2.0}, kTs);
#endif
constexpr auto              kLoop = design::prefilter(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;

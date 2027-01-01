// expect-error: or not above 0 after one
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A series whose filter blocks a constant command (DesignStatus::bad_filter).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kFilter = design::lowpass_1st({.cutoff = 2.0}, kTs);
#else
constexpr auto kFilter = design::highpass_1st({.cutoff = 2.0}, kTs);
#endif
constexpr auto              kLoop = design::series(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;

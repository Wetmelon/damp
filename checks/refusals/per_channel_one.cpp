// expect-error: a law with one takes the part itself
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A list of one part (design::per_channel).
#include "plants.hpp"

constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::series(kPid, kSmooth);
#else
constexpr auto kLoop = design::series(kPid, design::per_channel(kSmooth));
#endif

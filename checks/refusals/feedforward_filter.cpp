// expect-error: runs ff on the reference
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A law, not a gain or a filter, as the feedforward of a law (design::detail::feedforward_takes).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kForward = design::lowpass_1st({.cutoff = 5.0}, kTs);
#else
constexpr auto kForward = design::pid(design::Parallel{.Kp = 1.0}, kTs);
#endif
constexpr auto kLoop = design::feedforward(kForward, kPid);

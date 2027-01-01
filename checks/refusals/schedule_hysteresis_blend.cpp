// expect-error: a SwitchHysteresis is for a table of design::mpc designs
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A SwitchHysteresis on a table of PIDs, whose gains are interpolated (controllers/scheduled.hpp,
// schedule_switches).
#include "plants.hpp"

constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

#ifdef FIXED
constexpr auto kTable = design::schedule({0.0, 1.0}, pi_at);
#else
constexpr auto kTable = design::schedule({0.0, 1.0}, pi_at, design::SwitchHysteresis{.margin = 0.1});
#endif

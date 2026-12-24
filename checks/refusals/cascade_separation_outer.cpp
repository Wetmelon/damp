// expect-error: design::Separation measures the outer law's loop on the closed inner loop
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Separation with an outer law that has no linear loop, a prefilter around a PI (design::detail::separation_measures_outer).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs));
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
#ifdef FIXED
constexpr auto kDrive = design::cascade(kPi, kLoop, design::Separation{});
#else
constexpr auto kDrive = design::cascade(design::prefilter(kPi, design::lowpass_1st({.cutoff = 1.0}, kTs)), kLoop, design::Separation{});
#endif

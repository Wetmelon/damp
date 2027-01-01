// expect-error: takes a linear law's design as its inner
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A repetitive controller as the inner law, whose model would have as many states as its period has samples
// (design/detail/close_loop_design.hpp, check_close_loop).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
#ifdef FIXED
constexpr auto kInner = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
#else
constexpr auto kInner = design::repetitive({.frequency = 5.0}, kTs);
#endif
constexpr auto kLoop = design::close_loop(kLag, kInner);

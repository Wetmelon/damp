// expect-error: A sum with a repetitive controller has none
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A repetitive controller beside the inner law, whose model would have as many states as its period has samples
// (design/detail/close_loop_design.hpp, check_close_loop).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
#ifdef FIXED
constexpr auto kInner = design::augment(kPi, design::dob(kLag, kTs, design::DOBSpec{.bandwidth = 20.0}));
#else
constexpr auto kInner = design::augment(kPi, design::repetitive({.frequency = 5.0}, kTs));
#endif
constexpr auto kLoop = design::close_loop(kLag, kInner);

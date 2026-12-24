// expect-error: takes the outer law's design first
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A closed loop, the plant of the outer design, given as the outer law (design::detail::cascade_takes_outer).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto       kLoop = design::close_loop(kLag, kInner);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, kTs);
#ifdef FIXED
constexpr auto kDrive = design::cascade(kOuter, kLoop);
#else
constexpr auto kDrive = design::cascade(kLoop, kInner);
#endif

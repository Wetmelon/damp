// expect-error: takes the inner law second
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A cascade on an inner regulator, which takes no reference for the outer command to drive
// (design::detail::cascade_takes_inner).
#include "plants.hpp"

constexpr auto kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kInner = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
#else
constexpr auto kInner = design::state_feedback(kCart, kTs, kCost);
#endif
constexpr auto kDrive = design::cascade(kOuter, kInner);

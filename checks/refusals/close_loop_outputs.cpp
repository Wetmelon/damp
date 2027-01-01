// expect-error: The inner law reads another number of outputs than the plant has, or than InnerOutputs lists
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An inner law that reads fewer outputs than the plant has, without InnerOutputs
// (design/detail/close_loop_design.hpp, check_close_loop).
#include "plants.hpp"

constexpr auto kInner = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
#ifdef FIXED
constexpr auto kLoop = design::close_loop(kCartBoth, kInner, design::InnerOutputs{0});
#else
constexpr auto kLoop = design::close_loop(kCartBoth, kInner);
#endif

// expect-error: give design::cascade the closed loop, design::close_loop(plant, inner, opts...)
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Separation beside the inner law's own design, which has no loop to compare (design::detail::separation_has_loops).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
#ifdef FIXED
constexpr auto kDrive = design::cascade(kOuter, design::close_loop(kLag, kInner), design::Separation{});
#else
constexpr auto kDrive = design::cascade(kOuter, kInner, design::Separation{});
#endif

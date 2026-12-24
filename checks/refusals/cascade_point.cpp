// expect-error: design the outer law about the point too
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An inner law on the measured state about an operating point, under an outer law about none
// (design::detail::cascade_point_known).
#include "plants.hpp"

constexpr design::OperatingPoint kPoint{.x = {2.0, 0.0}, .u = {0.0}, .y = {2.0}};
constexpr auto                   kInner = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 10.0}, kPoint);
constexpr StateSpace             kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
#ifdef FIXED
constexpr auto kOuter = design::pid(kLag, kTs, design::LoopShape{.crossover = 1.0}, design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}});
#else
constexpr auto kOuter = design::pid(kLag, kTs, design::LoopShape{.crossover = 1.0});
#endif
constexpr auto kDrive = design::cascade(kOuter, kInner);

// expect-error: reads y less the point's
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A disturbance observer beside a law about a point that holds no y of it (design::detail::sum_point_known).
#include "plants.hpp"

constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kDob = design::dob(kLag, kTs, design::DOBSpec{.bandwidth = 20.0});
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
#ifdef FIXED
constexpr auto kLaw = design::pid(kLag, kTs, design::LoopShape{.crossover = 3.0}, kAt);
#else
constexpr auto kLaw = design::state_feedback(kLag, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 1.0}, design::IntegralAction{.Q = 2.0}, kAt);
#endif
constexpr auto kLoop = design::augment(kLaw, kDob);

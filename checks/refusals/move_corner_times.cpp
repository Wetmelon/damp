// expect-error: a CornerRadius rounds the corners of a move through Waypoints under limits
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A CornerRadius on a move through Waypoints at Times, a spline, which has no corners (design/options.hpp, refuse_unmet).
#include "damp/motion_pack.hpp"

using namespace damp;
using namespace damp::design;

constexpr StartBoundary kFrom{ColVec{0.0, 0.0}, kZero};
constexpr EndBoundary   kTo{ColVec{0.2, 0.1}, kZero};

#ifdef FIXED
constexpr auto kMove = design::trajectory(kFrom, kTo, Waypoints{ColVec{0.2, 0.0}}, Times{0.4, 0.8});
#else
constexpr auto kMove = design::trajectory(kFrom, kTo, Waypoints{ColVec{0.2, 0.0}}, Times{0.4, 0.8}, CornerRadius{0.01});
#endif

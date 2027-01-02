// expect-error: design::nmpc needs the point that it brings the plant to
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A nonlinear MPC without the point that it brings the plant to
// (controllers/nmpc.hpp, nmpc_point_given).
#include "damp/control.hpp"

using namespace damp;

constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

#ifdef FIXED
constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, kRest);
#else
constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
#endif

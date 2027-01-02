// expect-error: design::nmpc's cost, after the model and Ts, is an LQR's
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Poles where a nonlinear MPC takes a cost
// (controllers/nmpc.hpp, nmpc_cost).
#include "damp/control.hpp"

using namespace damp;

constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

#ifdef FIXED
constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, kRest);
#else
constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::Poles{-3.0, -4.0}, kRest);
#endif

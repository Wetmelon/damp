// expect-error: design::nmpc takes its model as an object
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A function where a nonlinear MPC takes a struct or a lambda
// (controllers/nmpc.hpp, nmpc).
#include "damp/control.hpp"

using namespace damp;

constexpr ColVec<2> lever(const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; }

constexpr auto kCost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

#ifdef FIXED
constexpr auto kRes = design::nmpc<10>([](const ColVec<2>& x, const ColVec<1>& u) { return lever(x, u); }, 0.05, kCost, kRest);
#else
constexpr auto kRes = design::nmpc<10>(lever, 0.05, kCost, kRest);
#endif

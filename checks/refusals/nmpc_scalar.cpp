// expect-error: The tick of a nonlinear MPC calls the model in its own scalar
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A nonlinear MPC deployed in float on a model that takes double alone
// (controllers/nmpc.hpp, NMPC).
#include "damp/control.hpp"

using namespace damp;

struct Lever {
#ifdef FIXED
    template<typename T>
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
#else
    constexpr ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
#endif
        return {x[1], damp::sin(x[0]) + u[0]};
    }
};

constexpr auto kRes = design::nmpc<10>(Lever{}, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0});

Law<kRes, float> law;

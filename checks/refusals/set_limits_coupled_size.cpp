// expect-error: The CoupledLimits given to set_limits has the design's rows
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A CoupledLimits set at run time whose matrix has another number of columns than the plant has inputs (#701).
#include "damp/control.hpp"

using namespace damp;

constexpr double     kTs = 0.1;
constexpr StateSpace kTank{.A = Matrix{{0.98}}, .B = Matrix{{0.05, 0.05}}, .C = Matrix{{1.0}}, .Ts = kTs};
constexpr auto       kLevel = design::mpc<10, 3>(
    kTank, design::MPCCost{.Qy = 1.0, .Rdu = diag(0.1, 0.1), .Ru = diag(0.01, 0.01)}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}}
);

bool lower_budget(Law<kLevel, float>& law) {
#ifdef FIXED
    return law.set_limits(design::CoupledLimits{.Eu = Matrix{{1.0f, 1.0f}}, .upper = {4.0f}});
#else
    return law.set_limits(design::CoupledLimits{.Eu = Matrix{{1.0f}}, .upper = {4.0f}});
#endif
}

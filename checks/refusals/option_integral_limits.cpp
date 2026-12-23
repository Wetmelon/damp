// expect-error: IntegralLimits bounds the integral's share of the command: an option of design::pid
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// IntegralLimits given to an MPC, which has no integrators: a disturbance model takes the offset out.
#include "plants.hpp"

inline constexpr design::MPCCost kMpcCost{.Qy = 10.0, .Rdu = 0.1};
#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 3>(kCart, kTs, kMpcCost, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
#else
constexpr auto kMpc = design::mpc<10, 3>(kCart, kTs, kMpcCost, design::IntegralLimits{.lower = -1.0, .upper = 1.0});
#endif

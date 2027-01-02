// expect-error: A law with IntegerInputs searches the integer plans with its own solver
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Another QP solver named to an MPC with an IntegerInputs (controllers/detail/mpc_core.hpp, MPCCore).
#include "plants.hpp"

constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});

#ifdef FIXED
inline MPC law{kMpc.as<float>()};
#else
inline MPC law{kMpc.as<float>(), ADMMSolver{}};
#endif

// expect-error: CoupledLimits limits one combination per row
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A CoupledLimits whose .Eu has a column for one input of a plant with two (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

constexpr StateSpace kPair{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 3>(kPair, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}});
#else
constexpr auto kMpc = design::mpc<8, 3>(kPair, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = Matrix{{1.0}}, .upper = {5.0}});
#endif

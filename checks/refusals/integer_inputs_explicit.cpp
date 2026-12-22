// expect-error: An explicit MPC's regions hold the QP's continuous minimizer
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An explicit MPC of a design with an IntegerInputs (controllers/explicit_mpc.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}});
#else
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});
#endif

inline auto solve() {
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
}

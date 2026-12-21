// expect-error: ExplicitRange is sized on the design
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An ExplicitRange not sized to the MPC design (controllers/explicit_mpc.hpp).
#include "plants.hpp"

constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}});

inline auto solve() {
#ifdef FIXED
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
#else
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
#endif
}

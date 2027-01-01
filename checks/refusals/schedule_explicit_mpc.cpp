// expect-error: this design has no scheduled law
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A table of explicit MPCs, whose regions are one design's (controllers/scheduled.hpp, schedule).
#include "plants.hpp"

constexpr auto mpc_at(double p) { return design::mpc<10, 1>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}); }

inline auto table() {
#ifdef FIXED
    return design::schedule({1.0, 2.0}, mpc_at);
#else
    return design::schedule({1.0, 2.0}, [](double p) {
        return design::explicit_mpc<8, 8>(
            mpc_at(p), design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}}
        );
    });
#endif
}

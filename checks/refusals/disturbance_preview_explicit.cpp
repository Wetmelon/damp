// expect-error: An explicit MPC's regions are solved for a d held over the horizon
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A preview of d on an explicit MPC (controllers/detail/mpc_core.hpp, MPCCore::disturbance_now).
#include "plants.hpp"

constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

inline double tick(const damp::array<ColVec<1, double>, 8>& d_ahead, const ColVec<2, double>& x) {
    static MPC law{design::explicit_mpc<4, 8>(
        design::mpc<8, 1>(kCart, kTs, design::MPCCost{}, kLoad, design::DisturbancePreview{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}),
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}},
            .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
            .disturbance = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        }
    )};
#ifdef FIXED
    return law.step(d_ahead[0], x);
#else
    return law.step(d_ahead, x);
#endif
}

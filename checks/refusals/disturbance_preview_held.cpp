// expect-error: This law holds the measured disturbance d over the horizon
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A preview of d on an MPC designed without a DisturbancePreview (controllers/detail/mpc_core.hpp, MPCCore::disturbance_now).
#include "plants.hpp"

constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, kLoad, design::DisturbancePreview{});
#else
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, kLoad);
#endif

inline float tick(const damp::array<ColVec<1, float>, 8>& d_ahead, const ColVec<2, float>& x) {
    static constinit Law<kMpc, float> law;
    return law.step(d_ahead, x);
}

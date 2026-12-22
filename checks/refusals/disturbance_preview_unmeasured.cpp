// expect-error: DisturbancePreview lets a tick take the measured disturbance d over the horizon
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A DisturbancePreview on an MPC that measures no disturbance (controllers/detail/mpc_design.hpp, check_mpc_options).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}}, design::DisturbancePreview{});
#else
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::DisturbancePreview{});
#endif

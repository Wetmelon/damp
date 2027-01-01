// expect-error: design::mhe takes its window as a template argument
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MHE without its window (estimation/mhe.hpp, mhe_horizon).
#include "plants.hpp"

constexpr design::KalmanNoise kNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4};
#ifdef FIXED
constexpr auto kMhe = design::mhe<4>(kCart, kTs, kNoise);
#else
constexpr auto kMhe = design::mhe(kCart, kTs, kNoise);
#endif

// expect-error: InitialCovariance starts an MHE's arrival covariance
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MHE's InitialCovariance without the RecursiveArrival that propagates it (design/options.hpp, refuse_unmet).
#include "plants.hpp"

constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance{.P0 = diag(1.0, 1.0)}
#ifdef FIXED
                                        ,
                                        design::RecursiveArrival{}
#endif
);

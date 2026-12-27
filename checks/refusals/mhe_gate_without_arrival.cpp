// expect-error: InnovationGate leaves a reading out of an MHE's window
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MHE's InnovationGate without the RecursiveArrival whose covariance it weighs a reading with (design/options.hpp, refuse_unmet).
#include "plants.hpp"

constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InnovationGate{.max_nis = 6.63}
#ifdef FIXED
                                        ,
                                        design::RecursiveArrival{}
#endif
);

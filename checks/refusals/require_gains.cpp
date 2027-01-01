// expect-error: Gains you have are not tuned on a plant, so there is no loop for a Require to check
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on a PID from gains, which has no plant to check its loop on (design/detail/pid_tuning.hpp,
// asks_no_margins).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs
#ifndef FIXED
                                  , design::Require{.phase_margin = 45}
#endif
);

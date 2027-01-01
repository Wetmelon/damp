// expect-error: LoopShape at an Ultimate knows one point of the loop, which is no plant for a Require to check
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on LoopShape at a relay test's ultimate point, one point of the loop and no plant
// (design/detail/pid_tuning.hpp, ultimate_require_fits).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0}
#ifndef FIXED
                                  , design::Require{.phase_margin = 45}
#endif
);

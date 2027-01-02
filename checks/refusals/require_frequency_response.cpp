// expect-error: LoopShape on a measured frequency response knows the plant at the points alone
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on LoopShape at a measured frequency response, points of the plant and no model of it
// (design/detail/pid_tuning.hpp, check_measured_required).
#include "plants.hpp"

constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0}
#ifndef FIXED
                                  ,
                                  design::Require{.phase_margin = 45}
#endif
);

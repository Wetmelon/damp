// expect-error: A measured frequency response has the loop's delay in its phase already
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An InputDelay on a measured frequency response, which holds the loop's delay
// (design/detail/pid_tuning.hpp, pid_delay_fits).
#include "plants.hpp"

constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0}
#ifndef FIXED
                                  ,
                                  design::InputDelay<1>{0.01}
#endif
);

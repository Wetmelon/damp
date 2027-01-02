// expect-error: A frequency response is measured through the filter on the reading
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a measured frequency response, whose estimator read the filtered reading
// (design/detail/pid_tuning.hpp, tunes_through_filter).
#include "plants.hpp"

constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0}
#ifndef FIXED
                                  ,
                                  design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

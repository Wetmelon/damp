// expect-error: PolePlacement and Poles place the poles of the plant without a filter on its reading
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter beside a pole placement, whose plant has no states for it
// (design/detail/pid_tuning.hpp, tunes_through_filter).
#include "plants.hpp"

constexpr auto kPid = design::pid(kCart, kTs, design::PolePlacement{.omega_n = 5.0}
#ifndef FIXED
                                  ,
                                  design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

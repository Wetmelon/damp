// expect-error: A relay test's ultimate point is measured through the filter on the reading
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a relay test's ultimate point, measured with the filter in the loop
// (design/detail/pid_tuning.hpp, tunes_through_filter).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0}
#ifndef FIXED
                                  , design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

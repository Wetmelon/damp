// expect-error: Gains you have are not tuned on a plant, so there is no loop for a MeasurementFilter to lag
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a PID from gains, which has no loop to put it in (design/detail/pid_tuning.hpp,
// check_pid_options).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs
#ifndef FIXED
                                  , design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

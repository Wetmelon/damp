// expect-error: A MeasurementFilter is on one reading, which the law reads
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// loop_margins with a MeasurementFilter and a law that reads the state (design/detail/margins_design.hpp,
// filter_on_reading).
#include "plants.hpp"

constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
constexpr auto kMargins = design::loop_margins(kCart, kLqr
#ifndef FIXED
                                               , design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

// expect-error: A lead-lag design from its spec or its gains alone is not fitted to a plant, so there is no loop for a MeasurementFilter to lag
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A MeasurementFilter on a lead from its spec alone, which has no plant whose loop holds it
// (controllers/detail/lead_lag_design.hpp, reads_unfiltered).
#include "plants.hpp"

constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs
#ifndef FIXED
                                    ,
                                    design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}
#endif
);

// expect-error: A lead-lag design from its spec or its gains alone is not fitted to a plant
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on a lead from its spec alone, which has no plant to check its loop on
// (controllers/detail/lead_lag_design.hpp, asks_no_margins).
#include "plants.hpp"

constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs
#ifndef FIXED
                                    ,
                                    design::Require{.phase_margin = 45}
#endif
);

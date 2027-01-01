// expect-error: A PR law from its spec is not tuned on a plant, so there is no loop for a Require to check
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on a PR law, which has no plant to check its loop on (controllers/pr.hpp,
// asks_no_margins).
#include "plants.hpp"

constexpr auto kPr = design::pr(design::PRSpec{.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 5.0}, kTs
#ifndef FIXED
                                ,
                                design::Require{.phase_margin = 45}
#endif
);

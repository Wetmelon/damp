// expect-error: An ADRC designed without a plant has no loop for a Require to check
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on an ADRC from its gains alone, which has no plant to check its loop on
// (controllers/adrc.hpp, asks_no_margins).
#include "plants.hpp"

constexpr auto kAdrc = design::adrc<2>(design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs
#ifndef FIXED
                                       ,
                                       design::Require{.phase_margin = 45}
#endif
);

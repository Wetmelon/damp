// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An ADRC on a plant without its Ts (design/options.hpp, refuse_without_ts).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kAdrc = design::adrc(kCart, kTs, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 40.0});
#else
constexpr auto kAdrc = design::adrc(kCart, design::ADRCGains{.bandwidth = 10.0, .observer_bandwidth = 40.0});
#endif

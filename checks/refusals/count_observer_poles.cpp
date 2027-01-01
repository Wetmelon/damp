// expect-error: ObserverPoles lists one pole per plant state
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// ObserverPoles that do not list one pole per state (estimation/detail/placed_filter.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kObserver = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0});
#else
constexpr auto kObserver = design::observer(kCart, kTs, design::ObserverPoles{-20.0});
#endif

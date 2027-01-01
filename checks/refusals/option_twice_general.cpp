// expect-error: An option given twice
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A kind of option given twice that has no message of its own (design/options.hpp, at_most_one).
#include "plants.hpp"

constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::InputDelay<1>{0.01}
#ifndef FIXED
                                             , design::InputDelay<1>{0.01}
#endif
);

// expect-error: One derivative filter
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A kind of option given twice, with the kind's message (design/options.hpp, at_most_one).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs, design::DerivativeFilter{.Tf = 0.01}
#ifndef FIXED
                                  , design::DerivativeFilter{.Tf = 0.02}
#endif
);

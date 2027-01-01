// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Smith predictor without its Ts, the delay where Ts goes (controllers/smith_predictor.hpp).
#include "plants.hpp"

constexpr design::FOPDT kLag{.K = 2.5, .L = 0.0, .tau = 3.0};
#ifdef FIXED
constexpr auto kSmith = design::smith_predictor(kLag, kTs, design::InputDelay<2>{0.02});
#else
constexpr auto kSmith = design::smith_predictor(kLag, design::InputDelay<2>{0.02});
#endif

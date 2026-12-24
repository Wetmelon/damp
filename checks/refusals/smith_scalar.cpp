// expect-error: A SmithPredictor runs its primary law in the scalar of its model
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Smith predictor on a primary in float and a design in double (controllers/smith_predictor.hpp).
#include "plants.hpp"

constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.5}, kTs, design::InputDelay<20>{0.2});
constexpr auto kPrimary = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
static constinit SmithPredictor smith{Law<kPrimary, float>{}, kRes.as<float>()};
#else
static constinit SmithPredictor smith{Law<kPrimary, float>{}, kRes};
#endif

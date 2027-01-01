// expect-error: whose law takes another one while it runs, with set_gains(res)
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Smith predictor, whose law has no set_gains(res) (controllers/adaptive.hpp, adaptive).
#include "plants.hpp"

constexpr design::FOPDT kLag{.K = 1.0, .tau = 2.0};
#ifdef FIXED
constexpr auto kLoop = design::adaptive(kLag, [](const auto& lag) { return design::pid(lag, kTs, design::SIMC{.tau_c = 0.5}); });
#else
constexpr auto kLoop = design::adaptive(kLag, [](const auto& lag) { return design::smith_predictor(lag, kTs, design::InputDelay<8>{0.05}); });
#endif

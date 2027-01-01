// expect-error: BrysonWeights::du_max weighs the moves of the command
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A tolerance on the moves on an LQ gain, whose cost has none (controllers/detail/state_feedback_design.hpp, bryson_size) (#702).
#include "plants.hpp"

#ifdef FIXED
constexpr auto kGain = design::state_feedback(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
#else
constexpr auto kGain = design::state_feedback(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}, .du_max = {50.0}});
#endif

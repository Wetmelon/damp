// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The plants the refusal cases design on (tools/refusal_check.sh): each case is one misuse of a
// design that compiles with -DFIXED.
#pragma once

#include "damp/control.hpp"

using namespace damp;

inline constexpr double kTs = 0.01; // [s]

/** @brief A double integrator, continuous: one input, one output (the position). */
inline constexpr StateSpace kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

/** @brief The same, reading both states: one input, two outputs. */
inline constexpr StateSpace kCartBoth{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};

/** @brief The double integrator's LQ cost. */
inline constexpr design::LQRCost kCost{.Q = diag(10.0, 1.0), .R = 0.1};

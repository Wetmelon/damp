// expect-error: An MPC holds the state itself in its plan, and an MHE in its window: leave .outer out.
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The outer terms of an LQ law's StateLimits given to an MPC (#701).
#include "damp/control.hpp"

using namespace damp;

constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr double     kTs = 0.1;

#ifdef FIXED
constexpr design::StateLimits kSpeed{.states = {1}, .lower = {-0.5}, .upper = {0.5}};
#else
constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0, 2}, .lower = {-0.5}, .upper = {0.5}};
#endif
constexpr auto kPlan = design::mpc<10, 3>(kMass, kTs, design::MPCCost{}, kSpeed);

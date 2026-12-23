// expect-error: StateLimits on design::state_feedback needs .outer, the terms of the gain that ask for the state
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A StateLimits on an LQ design without its outer terms, as design::mpc takes it (#701).
#include "damp/control.hpp"

using namespace damp;

constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

#ifdef FIXED
constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0}, .lower = {-0.5}, .upper = {0.5}};
#else
constexpr design::StateLimits kSpeed{.states = {1}, .lower = {-0.5}, .upper = {0.5}};
#endif
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kSpeed);

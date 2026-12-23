// expect-error: StateLimits on design::state_feedback bounds the reference of one state
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A StateLimits on two states of an LQ design (#701): an MPC holds several.
#include "damp/control.hpp"

using namespace damp;

constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

#ifdef FIXED
constexpr design::StateLimits kLimit{.states = {1}, .outer = {0}, .lower = {-0.5}, .upper = {0.5}};
#else
constexpr design::StateLimits kLimit{.states = {0, 1}, .lower = {-1.0, -0.5}, .upper = {1.0, 0.5}};
#endif
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kLimit);

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Designs a user writes that must fit g++'s default -fconstexpr-ops-limit (2^25), which the tests
// raise: a PID on a step test's FOPDT whose Require measures the loop, with and without a filter on
// the reading (#577). checks/Tupfile.lua compiles this with no budget flag.

#include "damp/control.hpp"

using namespace damp;

constexpr double        kTs = 0.01; // [s]
constexpr design::FOPDT kModel{.K = 0.1, .L = 0.02, .tau = 0.5};
constexpr auto          kLpf = design::lowpass<1>({.cutoff = 5.0}, kTs);
constexpr auto          kSteep = design::lowpass<2>({.cutoff = 5.0}, kTs);

static_assert(design::pid(kModel, kTs, design::SIMC{.tau_c = 0.15}, design::Require{.phase_margin = 45}));                                    // 12 M operations
static_assert(design::pid(kModel, kTs, design::SIMC{.tau_c = 0.15}, design::MeasurementFilter{kLpf}, design::Require{.phase_margin = 45}));   // 17 M
static_assert(design::pid(kModel, kTs, design::SIMC{.tau_c = 0.15}, design::MeasurementFilter{kSteep}, design::Require{.phase_margin = 45})); // 23 M

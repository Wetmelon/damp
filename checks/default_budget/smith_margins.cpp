// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Designs a user writes that must fit g++'s default -fconstexpr-ops-limit (2^25), which the tests
// raise: a Smith predictor of 20 delay states whose Require measures the loop, with and without a
// filter on the reading (#646). checks/Tupfile.lua compiles this with no budget flag.

#include "damp/control.hpp"

using namespace damp;

constexpr double          kTs = 0.1; // [s]
constexpr design::FOPDT   kModel{.K = 1.0, .tau = 5.0};
constexpr design::SIMC    kRule{.tau_c = 2.0};
constexpr design::Require kMargins{.phase_margin = 45};
constexpr auto            kLpf = design::lowpass<1>({.cutoff = 1.0}, kTs);

static_assert(design::smith_predictor(kModel, kTs, design::InputDelay<20>{2.0}, kRule, kMargins));                                  // 17 M operations
static_assert(design::smith_predictor(kModel, kTs, design::InputDelay<20>{1.7}, kRule, design::MeasurementFilter{kLpf}, kMargins)); // 22 M

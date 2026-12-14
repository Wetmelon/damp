// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A design shared by two files (#244): law.cpp defines the law, isr.cpp ticks it. checks/Tupfile.lua
// links them with -flto under g++ and clang and runs the result. The design is `inline constexpr`:
// one kRes in every file, so every file's Law<kRes, float> is the same type. A plain `constexpr`
// gives each file its own kRes and its own type, and clang leaves `law` undefined at the link, with
// -flto or without; g++ links it. A design ticked from one file stays `static` in that file.

#pragma once

#include "damp/control.hpp"

namespace two_file_law {

inline constexpr double kTs = 0.001; // [s] a 1 kHz ISR

/// A speed PI on a first-order motor, its voltage clamped to the supply
inline constexpr auto kRes = damp::design::pid(damp::design::FOPDT{.K = 20.0, .L = 0.002, .tau = 0.2}, kTs, damp::design::SIMC{.tau_c = 0.01}, damp::design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}});

extern constinit damp::Law<kRes, float> law; ///< law.cpp's

/// The ISR's tick, in isr.cpp: the command for the speed r and its reading y
float control_isr(float r, float y);

} // namespace two_file_law

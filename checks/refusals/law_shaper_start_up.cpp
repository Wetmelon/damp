// expect-error: sizes an input shaper's delay line from a constexpr design
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law of an input shaper designed at start-up, which has no delay to size it (trajectory/input_shaper.hpp).
#include "damp/control.hpp"
#include "damp/motion_pack.hpp"

using namespace damp;

#ifdef FIXED
constexpr auto kShaper = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, 0.01, design::ZVD{});
#else
const auto kShaper = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, 0.01, design::ZVD{});
#endif
Law<kShaper, float> shaper;

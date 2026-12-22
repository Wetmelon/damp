// expect-error: periods_not_in_ratio_of_InnerTicks_N
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Cascade of laws at different periods without their ratio (controllers/composition.hpp,
// refuse_if_unpaced).
#include "plants.hpp"

constexpr auto kOuter = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, 10.0 * kTs);
constexpr auto kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, kTs);
#ifdef FIXED
static constinit Cascade<Law<kOuter, float>, Law<kInner, float>> cascade{design::InnerTicks{10}};
#else
static constinit Cascade<Law<kOuter, float>, Law<kInner, float>> cascade;
#endif

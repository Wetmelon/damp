// expect-error: give it the DrivenReferences and the InnerTicks
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The ticks again, on a closed loop that has them (design::detail::cascade_options_apply).
#include "plants.hpp"

constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), design::InnerTicks{2});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, 2.0 * kTs);
#ifdef FIXED
constexpr auto kDrive = design::cascade(kOuter, kLoop);
#else
constexpr auto kDrive = design::cascade(kOuter, kLoop, design::InnerTicks{2});
#endif

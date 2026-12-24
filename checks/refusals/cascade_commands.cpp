// expect-error: DrivenReferences{i, ...} lists the references driven
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An outer law with one command around an inner one with two references, and no word on which it drives
// (design::detail::cascade_commands_fit).
#include "plants.hpp"

constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kInner = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kDrive = design::cascade(kOuter, kInner, design::DrivenReferences{1});
#else
constexpr auto kDrive = design::cascade(kOuter, kInner);
#endif

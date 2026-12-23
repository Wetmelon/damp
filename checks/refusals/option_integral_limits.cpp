// expect-error: IntegralLimits is an option of the set_limits of a PID, a SmithPredictor, a PR, an LQI, and an LQGI
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// IntegralLimits given to a design call, which takes that range in its AntiWindup until stage 4 of #701.
#include "damp/control.hpp"

using namespace damp;

constexpr double kTs = 0.01;
#ifdef FIXED
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::AntiWindup{.limits = {.lower = -1.0, .upper = 1.0}});
#else
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::IntegralLimits{.lower = -1.0, .upper = 1.0});
#endif
static_assert(kSpeed.success);

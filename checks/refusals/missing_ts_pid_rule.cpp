// expect-error: The sample time is missing
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A PID tuned on an FOPDT without its Ts (design/detail/pid_tuning.hpp, pid_needs_ts).
#include "plants.hpp"

constexpr design::FOPDT kModel{.K = 2.5, .L = 0.4, .tau = 3.0};
#ifdef FIXED
constexpr auto kPid = design::pid(kModel, kTs, design::SIMC{.tau_c = 0.4});
#else
constexpr auto kPid = design::pid(kModel, design::SIMC{.tau_c = 0.4});
#endif

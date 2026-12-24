// expect-error: A SwitchedController runs its three laws in one scalar
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A SwitchedController of laws in double and in float (controllers/composition.hpp, detail::laws_run_in).
#include "plants.hpp"

constexpr auto kNormal = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs);
constexpr auto kBackup = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, kTs);
#ifdef FIXED
static constinit SwitchedController law{Law<kNormal, float>{}, Law<kNormal, float>{}, Law<kBackup, float>{}};
#else
static constinit SwitchedController law{Law<kNormal, double>{}, Law<kNormal, double>{}, Law<kBackup, float>{}};
#endif

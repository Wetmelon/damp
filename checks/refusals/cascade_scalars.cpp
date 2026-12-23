// expect-error: A Cascade runs its two laws in one scalar
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Cascade of a law in double and one in float (controllers/composition.hpp, detail::laws_run_in), as a
// SwitchedController of such laws is refused.
#include "plants.hpp"

constexpr auto kOuter = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs);
constexpr auto kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, kTs);
#ifdef FIXED
static constinit Cascade cascade{Law<kOuter, float>{}, Law<kInner, float>{}};
#else
static constinit Cascade cascade{Law<kOuter, double>{}, Law<kInner, float>{}};
#endif

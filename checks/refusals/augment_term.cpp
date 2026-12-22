// expect-error: adds terms that run beside the law
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A second law with an integral as a term beside a law (design::detail::augment_takes_terms).
#include "plants.hpp"

constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
#ifdef FIXED
constexpr auto kTerm = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 2.0, .frequency = 5.0}, kTs);
#else
constexpr auto kTerm = design::pid(design::Parallel{.Kp = 0.0, .Ki = 2.0}, kTs);
#endif
constexpr auto kLoop = design::augment(kPid, kTerm);

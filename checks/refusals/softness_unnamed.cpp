// expect-error: a value without a name does not say which end it is for
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A softness given as a number, which would make the lower end hard and leave the upper one soft (design/detail/field.hpp, NamedEnds).
#include "plants.hpp"

#ifdef FIXED
constexpr design::StateLimits kLimits{.states = {0}, .lower = -0.4, .upper = 0.4, .softness = {.lower = {0.0}, .upper = {0.0}}};
#else
constexpr design::StateLimits kLimits{.states = {0}, .lower = -0.4, .upper = 0.4, .softness = 0.0};
#endif

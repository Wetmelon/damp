// expect-error: a value without a name does not say which end it is for
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A limit given as a number, which would set the lower end alone: a command of at least 12 (design/detail/field.hpp, NamedEnds).
#include "plants.hpp"

#ifdef FIXED
constexpr design::ActuatorLimits kLimits{.lower = -12.0, .upper = 12.0};
#else
constexpr design::ActuatorLimits kLimits{12.0};
#endif

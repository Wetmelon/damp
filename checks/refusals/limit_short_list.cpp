// expect-error: one entry for each input, state, or parameter
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A limit on two inputs with one entry, which would bound the second at 0 (design/detail/field.hpp, EndList).
#include "damp/control.hpp"

using namespace damp;

#ifdef FIXED
constexpr design::ActuatorLimits<2> kLimits{.upper = {5.0, 5.0}};
#else
constexpr design::ActuatorLimits<2> kLimits{.upper = {5.0}};
#endif

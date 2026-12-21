// expect-error: OutputLimits lists the outputs it bounds
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An OutputLimits that lists no output (controllers/mpc_types.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr design::OutputLimits<1> kLimits{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};
#else
constexpr design::OutputLimits<0> kLimits{};
#endif

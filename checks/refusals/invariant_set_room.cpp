// expect-error: names the room N the QP keeps for the terminal set's rows
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// InvariantSet<0>, no room for the terminal set's rows (controllers/mpc_types.hpp).
#include "plants.hpp"

#ifdef FIXED
constexpr design::InvariantSet<64> kSet{.target_margin = 0.1};
#else
constexpr design::InvariantSet<0> kSet{.target_margin = 0.1};
#endif

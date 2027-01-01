// expect-error: Handover is an LQ law's
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Handover on design::mpc, refused with its own message (controllers/detail/mpc_design.hpp,
// check_mpc_options).
#include "plants.hpp"

constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}
#ifndef FIXED
                                         , design::Handover{}
#endif
);

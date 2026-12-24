// expect-error: DesignStatus::not_schedulable
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law of a table of MPCs whose limit moves with the grid point: the limits are the law's, one set for the
// table (controllers/detail/schedule_tables.hpp, schedule_family::same_rest).
#include "plants.hpp"

#ifdef FIXED
constexpr double top(double) { return 1.0; }
#else
constexpr double top(double p) { return p; }
#endif

static constexpr auto               kTable = design::schedule({1.0, 2.0}, [](double p) {
    return design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {top(p)}});
});
static constinit Law<kTable, float> law;

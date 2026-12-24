// expect-error: invalid_parameter
// Copyright Paul GuÃ©nette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// The Law in float of a table whose grid points collide in float: 1 and 1 + 1e-9 are two points in
// double and one in float, so the segment between them has no span (controllers/detail/schedule_tables.hpp,
// schedule_table_in), refused with refuse_failed_design(invalid_parameter).
#include "plants.hpp"

constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

#ifdef FIXED
static constexpr auto kTable = design::schedule({0.0, 1.0, 1.0 + 1e-3}, pi_at);
#else
static constexpr auto kTable = design::schedule({0.0, 1.0, 1.0 + 1e-9}, pi_at);
#endif
static_assert(kTable.success); // in double, the table is fine
static constinit Law<kTable, float> law;

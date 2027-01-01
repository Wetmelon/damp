// expect-error: write each h in the filter's scalar
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A sensor's h in double on a LateReadings of a filter in float (estimation/late_readings.hpp, detail::readings_in).
#include "damp/control.hpp"

using namespace damp;

constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
#ifdef FIXED
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };
#else
constexpr auto camera = [](const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) { return ColVec{x[0]}; };
#endif
static constinit LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, camera};

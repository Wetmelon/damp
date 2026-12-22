// expect-error: name each sensor's h at construction
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A reading of a sensor that LateReadings holds no place for (estimation/late_readings.hpp, LateReadings::holds).
#include "damp/control.hpp"

using namespace damp;

constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto wheel = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[1]}; };
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };

void on_camera(float position) {
#ifdef FIXED
    static LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, wheel, camera};
#else
    static LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, wheel};
#endif
    filter.update_late(camera, ColVec{position}, 1e-4F, 6);
}

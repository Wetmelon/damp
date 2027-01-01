// expect-error: returns a StateSpace in the same scalar T
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A model in double, which a Law in float would run in double on each tick (identification/parameter_estimator.hpp, check_parameter_model).
#include "plants.hpp"

#ifdef FIXED
constexpr auto lag = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<1, 1, 1, T>{.A = {{-p[0]}}, .B = {{T{2}}}, .C = {{T{1}}}};
};
#else
constexpr auto lag = [](const auto& p) { return StateSpace<1, 1, 1, double>{.A = {{-double{p[0]}}}, .B = {{2.0}}, .C = {{1.0}}}; };
#endif
static constexpr auto             kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, design::KalmanNoise{.Q = 1e-3, .R = 1e-4});
static constinit Law<kFit, float> fit;

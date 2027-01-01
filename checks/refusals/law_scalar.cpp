// expect-error: Law<kRes, T>: kRes succeeded in its own scalar, and kRes.as<T>() refuses it, DesignStatus::singular
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A float Law of an MHE design that float does not hold: two states of one pole under one noise, which
// its arrival covariance holds equal past float's digits (detail/law.hpp, converted_design_runs; #559).
#include "plants.hpp"

constexpr StateSpace<2, 1, 1, double, 1, 1> kTwins{.A = {{0.9, 0.0}, {0.0, 0.9}}, .B = {{0.1}, {0.1}}, .C = {{1.0, 0.0}}, .G = {{1.0}, {1.0}}, .Ts = 0.1};
constexpr auto                              kRes = design::mhe<8>(kTwins, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
static_assert(kRes.success);
#ifdef FIXED
static constinit Law<kRes, double> law;
#else
static constinit Law<kRes, float> law;
#endif

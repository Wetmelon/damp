// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Design and tick with no C++ standard headers: tools/contract_check.sh nostd builds this with
// -nostdinc++ and runs it. In a subfolder so the checks/ asm glob does not pick it up. ETL_NO_STL
// comes from etl_profile.h beside this file, the setup README.md gives.
#define DAMP_BACKEND_ETL
#define DAMP_MATH_BACKEND_FREESTANDING

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/modulation.hpp"
#include "damp/motor/spm.hpp"

using namespace damp;

namespace {

// The optional this configuration provides: a non-POD value, empty and engaged, in constant evaluation.
struct NonPod {
    int v{7};
};
constexpr optional<NonPod> kEmpty{};
constexpr optional<NonPod> kNull{nullopt};
constexpr optional<NonPod> kFull{NonPod{3}};
constexpr optional<NonPod> kInPlace{in_place, NonPod{4}}; // how the solves build their result
static_assert(!kEmpty.has_value() && !kNull && kFull.has_value() && kFull->v == 3 && (*kFull).v == 3);
static_assert(kInPlace.has_value() && kInPlace->v == 4);
static_assert(kEmpty.value_or(NonPod{9}).v == 9 && kFull.value_or(NonPod{9}).v == 3);
static_assert([] {
    optional<NonPod> o{NonPod{1}};
    o.reset();
    const bool cleared = !o.has_value();
    o.emplace(NonPod{5});
    return cleared && o.value().v == 5;
}());

constexpr auto sys = StateSpace{.A = Matrix<2, 2>{{0.0, 1.0}, {9.81, -0.1}}, .B = Matrix<2, 1>{{0.0}, {1.0}}, .C = Matrix<1, 2>{{1.0, 0.0}}};

constexpr auto       kLqr = design::state_feedback(sys, 0.01, design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 1.0});
constexpr auto       kEso = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, 1e-3);
constexpr auto       kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01);
constexpr StateSpace noisy{.A = sys.A, .B = sys.B, .C = sys.C, .G = Matrix<2, 1>{{0.0}, {1.0}}, .H = Matrix<1, 1>{{1.0}}};
constexpr auto       kLqg = design::state_feedback(noisy, 0.01, design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 1.0}, design::KalmanNoise<1, 1>{.Q = 0.5, .R = 1e-4});
static_assert(kLqr.success && kEso.success && kLqg.success);

static constinit LQR                       lqr{kLqr.as<float>()};
static constinit ESO                       eso{kEso.as<float>()};
static constinit PIDController             pid{kPid.as<float>()};
static constinit LQG                       lqg{kLqg.as<float>()};
static constinit Law<kLqr, float>          lqr_on_constants; // the same law, its gains constants of the type
static constinit Law<kLqg, float>::Tunable lqg_on_nonzeros;  // the same law, its matrices' nonzeros members

bool friction_runs() {
    LuGre<float> friction{{.Fc = 0.5F, .Fs = 0.7F, .sigma0 = 1e5F}};
    const auto   fit = design::fit_friction(array<float, 6>{0.1F, -0.1F, 0.2F, -0.2F, 0.3F, -0.3F}, array<float, 6>{0.7F, -0.7F, 0.9F, -0.9F, 1.1F, -1.1F});
    return friction.step(0.1F, 0.01F) > 0.0F && fit.success;
}

} // namespace

int main() {
    const float u = lqr.step(ColVec<2, float>{0.1F, 0.0F});
    const float uc = lqr_on_constants.step(ColVec<2, float>{0.1F, 0.0F});
    (void)eso.step(0.1F, u);
    const float v = pid.step(1.0F, 0.0F);
    const float w = lqg.step(ColVec<1, float>{0.1F});
    const float wn = lqg_on_nonzeros.step(ColVec<1, float>{0.1F});
    const bool  ok = damp::isfinite(u) && (u < 0.0F) && damp::isfinite(eso.disturbance_estimate()) && damp::isfinite(v) && (v > 0.0F) && damp::isfinite(w) && (damp::abs(uc - u) <= 1e-5F * (1.0F + damp::abs(u)))
                  && (damp::abs(wn - w) <= 1e-5F * (1.0F + damp::abs(w)));
    return (ok && friction_runs()) ? 0 : 1;
}

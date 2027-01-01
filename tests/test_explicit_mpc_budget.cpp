// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// An explicit MPC with a control horizon of 3 constant-evaluated into a Law (#566): the current loop
// of examples/control/current_loop with one more move.
//
// Every constant evaluation here must fit clang's default constexpr budget, as a product sketch's
// do: on clang this file builds at that budget, and a g++ build checks it with clang
// (tests/Tupfile.lua, tools/clang_budget_check.sh).

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double     kTs = 50e-6;
constexpr StateSpace kCoil{.A = {{-500.0}}, .B = {{1000.0}}, .C = {{1.0}}}; // 0.5 Ω and 1 mH

constexpr auto kOnline = design::mpc<20, 3>(
    kCoil,
    kTs,
    design::MPCCost{.Qy = 1.0, .Rdu = 1e-8},
    design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}},
    design::KalmanNoise{.Q = 1e3, .R = 0.01},
    design::InputDisturbance{.walk = 1e4},
    design::TrackedOutputs{}
);
constexpr auto kExplicit = design::explicit_mpc<16, 16>(
    kOnline, design::ExplicitRange{
                 .state = Bounds{.lower = ColVec{-25.0}, .upper = ColVec{25.0}},
                 .input = Bounds{.lower = ColVec{-12.0}, .upper = ColVec{12.0}},
                 .disturbance = Bounds{.lower = ColVec{-7.5}, .upper = ColVec{7.5}},
                 .reference = Bounds{.lower = ColVec{-20.0}, .upper = ColVec{20.0}},
             }
);

} // namespace

TEST_CASE("explicit MPC: a control horizon of 3 on a range of 4 entries fits clang's default constexpr budget") {
    static_assert(kExplicit.success);
    static_assert(kExplicit.regions.regions == 13);
    static_assert([] { // its tick too
        Law<kExplicit, float> law{};
        return law.step(15.0F, 0.0F) > 0.0F && law.last_qp_status() == QPStatus::Success && damp::isfinite(law.step(15.0F, 1.0F));
    }());
    static constinit Law<kExplicit, float> law{};
    MPC                                    online{kOnline.as<float>()};

    float i = 0.0F; // the winding's current, under a back-EMF of 3 V
    float worst = 0.0F;
    bool  inside = true;
    for (size_t k = 0; k < 400; ++k) {
        const float r = (k < 200) ? 15.0F : -10.0F;
        const float u = law.step(r, i);
        worst = damp::max(worst, damp::abs(u - online.step(r, i)));
        inside = inside && law.last_qp_status() == QPStatus::Success;
        i += 50e-6F * ((1000.0F * (u - 3.0F)) - (500.0F * i));
    }
    CHECK(inside);
    CHECK(worst <= 1e-2F);
    CHECK(i == doctest::Approx(-10.0F).epsilon(1e-2));
}

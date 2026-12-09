// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file fo_plant_inertia_sil.cpp
 * @brief Online J and b — host SIL: an axis under the sketch's identification
 *
 * The axis J ω̇ + b ω = τ, discretized exactly at kTs (a torque held over each period), runs
 * under the sketch's tick: the PRBS's torque out, the speed in, the estimator updated, both in
 * float. After one period of the PRBS the SIL maps K and τ_m to J and b and checks them against
 * the axis's.
 * Host only. Flashable path: fo_plant_inertia_sketch.cpp + fo_plant_inertia_estimator.hpp.
 */

#include <cstddef>

#include "damp/control.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "fo_plant_inertia_estimator.hpp"

using namespace damp;
using namespace damp::examples_fo_plant_inertia;

// The axis
static constexpr double J = 0.01; // inertia [kg·m²]
static constexpr double b = 0.05; // viscous friction [N·m·s/rad]

// The same estimator and excitation as the sketch, in float
static constinit FirstOrderPlantEstimator est{kEst.as<float>()};
static constinit PRBS                     excitation{kPrbs.as<float>()};

int main() {
    fmt::print("===== Online J and b: FirstOrderPlantEstimator under a PRBS torque (host SIL) =====\n\n");

    // x = ω, u = τ, y = ω: J ω̇ = τ − b ω, discretized with the torque held over each period
    const auto axis = *discretize(StateSpace{.A = {{-b / J}}, .B = {{1.0 / J}}, .C = {{1.0}}}, kTs);

    // The flashable tick at each period: the torque for the next one, the speed it answers
    const auto tick = [](const ColVec<1, double>& y) {
        const float torque = excitation.step();
        est.update(static_cast<float>(y(0)), torque);
        return ColVec{static_cast<double>(torque)};
    };
    const std::size_t n = excitation.period_bits() * static_cast<std::size_t>((kChipTime / kTs) + 0.5);
    const auto        sim = sim::simulate_discrete(axis, tick, ColVec{0.0}, n);

    const MechanicalParams mech = map_mechanical(est);
    fmt::print("{} samples ({:.1f} s) of a ±{:.1f} N·m PRBS, {} levels of {:.1f} s\n", sim.t.size(), sim.t.back(), kTorque, excitation.period_bits(), kChipTime);
    fmt::print("First-order plant: K = {:.4f} rad/s per N·m (true {:.4f}), τ_m = {:.4f} s (true {:.4f}), confidence {:.3f}\n", est.steady_state_gain(), 1.0 / b, est.time_constant(), J / b, est.confidence());
    fmt::print("Mechanics: J = {:.5f} kg·m² (true {:.5f}), b = {:.5f} N·m·s/rad (true {:.5f})\n", mech.J, J, mech.b, b);

    // The band: the speed readings are exact and the axis is the estimator's model, discretized
    // the way the regression reads it, so the RLS converges on the axis's own a and b. 1% leaves
    // room for the float regression and what remains of the prior.
    bool ok = mech.valid;
    if (!mech.valid) {
        fmt::print("FAIL: the estimator gives no J and b after the excitation\n");
    }
    if (damp::abs(static_cast<double>(mech.J) - J) > 0.01 * J || damp::abs(static_cast<double>(mech.b) - b) > 0.01 * b) {
        fmt::print("FAIL: J or b more than 1% from the axis's\n");
        ok = false;
    }
    return ok ? 0 : 1;
}

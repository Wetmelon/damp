// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file corexy_controller.hpp
 * @brief CoreXY printer on springy belts: the least-time lap around a vase's wall, and an LQG for each axis, as the firmware deploys them
 *
 *   corexy_controller.hpp  — this file (the machine, its model, the lap, the laws, the machine's tick)
 *   corexy_sketch.cpp      — the firmware loop: two motor encoders in, two motor torques out
 *   corexy_sil.cpp         — host SIL: the same vase with the laws and on plain steppers, and the 3D animation of both
 *   corexy_derivation.md   — the model, the lap, and what the laws are given
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/machine_maps.hpp"
#include "damp/trajectory/topp.hpp"

namespace damp::examples_corexy {

inline constexpr double kTs = 1e-3; // [s]

// The machine: a large printer, whose head carries its extruder
inline constexpr double kHead = 1.0;         // [kg], moves along x and y
inline constexpr double kBeam = 1.5;         // [kg], carries the head's rail, and moves along y alone
inline constexpr double kRotor = 0.3;        // [kg], each motor's rotor and pulley as the belt feels them, J/r²
inline constexpr double kPulley = 0.0127;    // [m], the pulleys' radius
inline constexpr double kBelt = 2.4e4;       // [N/m], each belt's stiffness
inline constexpr double kBeltDamping = 20.0; // [N·s/m]
inline constexpr double kForceMax = 80.0;    // [N], each motor's, at the belt

/// A 14-bit encoder's count, at the belt [m]
inline constexpr double kCount = 2.0 * damp::numbers::pi_v<double> * kPulley / 16384.0;

// What the lap may ask of each motor
inline constexpr double kBeltSpeed = 0.8;  // [m/s]
inline constexpr double kBeltAccel = 14.0; // [m/s²]

/**
 * @brief One axis of the machine: both motors on one side of the belts' spring, and the mass that they move on the other
 *
 * Motors of one kind turning alike move the head along x, and turning against each other along y, so each axis has a law of
 * its own. x = [the motors' position along the axis, the head's, and the two speeds], u = the motors' force along the axis [N],
 * and y = the motors' position, from their encoders. Nothing measures the head.
 */
[[nodiscard]] constexpr auto axis(double mass) {
    constexpr double motors = 2.0 * kRotor;
    constexpr double k = 2.0 * kBelt;
    constexpr double c = 2.0 * kBeltDamping;
    return StateSpace{
        .A = Matrix{
            {0.0, 0.0, 1.0, 0.0},
            {0.0, 0.0, 0.0, 1.0},
            {-k / motors, k / motors, -c / motors, c / motors},
            {k / mass, -k / mass, c / mass, -c / mass},
        },
        .B = Matrix{{0.0}, {0.0}, {1.0 / motors}, {0.0}},
        .C = Matrix{{1.0, 0.0, 0.0, 0.0}},
    };
}

// ---- The vase ------------------------------------------------------------------------------

inline constexpr double kRadius = 0.11; // [m], the wall's mean radius at its widest
inline constexpr double kLobes = 6.0;   // around the wall
inline constexpr double kLobe = 0.1;    // each one's height, in radii
inline constexpr double kLayer = 0.004; // [m], from one lap to the next
inline constexpr int    kLaps = 30;

/** @brief The wall around the vase's axis, at a distance @p s round its mean circle [m]. */
[[nodiscard]] constexpr Vec2<double> wall(double s) {
    const double angle = s / kRadius;
    const double r = kRadius * (1.0 + (kLobe * damp::cos(kLobes * angle)));
    const auto [sine, cosine] = damp::sincos(angle);
    return {r * cosine, r * sine};
}

/** @brief One lap in the least time the two motors allow, from rest to rest. */
inline constexpr design::JointLimits kMotors{.velocity = {kBeltSpeed, kBeltSpeed}, .acceleration = {kBeltAccel, kBeltAccel}};
inline constexpr auto                kLap = design::topp<192>(wall, kinematics::CoreXY<double>::inverse, 2.0 * damp::numbers::pi_v<double> * kRadius, kMotors);

// ---- The laws ------------------------------------------------------------------------------

/**
 * @brief An axis's LQG: its cost is on the head, which its filter finds from the encoders, with the motors' friction beside it
 *
 * 18 µm of the head's weighs as much as 1 N. Either axis may ask for the force of one motor. A motor gives half of what the
 * two axes ask for together, so it is never asked for more than it has.
 */
[[nodiscard]] constexpr auto axis_law(double mass) {
    return design::state_feedback(
        axis(mass), kTs, design::LQRCost{.Q = diag(0.0, 3e9, 0.0, 1e5), .R = 1.0},
        design::KalmanNoise{.Q = diag(0.0, 0.0, 0.01, 0.01), .R = kCount * kCount / 24.0}, design::InputDisturbance{.walk = 1e4},
        design::ActuatorLimits{.lower = -kForceMax, .upper = kForceMax}
    );
}
inline constexpr auto kAlongX = axis_law(kHead);
inline constexpr auto kAlongY = axis_law(kHead + kBeam);

// ---- The machine's tick --------------------------------------------------------------------

/** @brief What the nozzle is asked to do at one instant. */
struct Nozzle {
    Vec2<float> position{};     ///< [m], from the vase's axis
    Vec2<float> velocity{};     ///< [m/s]
    Vec2<float> acceleration{}; ///< [m/s²]
    float       height{0};      ///< [m], above the bed: the height drive's setpoint
};

/** @brief The vase's width at a height of @p h laps, as a share of the lap planned, and its slope per lap. It is 1 at most, so no lap asks more of a motor than the plan. */
[[nodiscard]] constexpr ColVec<2, float> waist(float h) {
    constexpr float turn = 1.35F * damp::numbers::pi_v<float> / static_cast<float>(kLaps);
    const auto [sine, cosine] = damp::sincos((turn * h) - 0.6F);
    return {0.8F + (0.2F * sine), 0.2F * turn * cosine};
}

/** @brief The vase, lap after lap, and the two laws that keep the nozzle on it. */
struct Printer {
    Law<kLap, float>    lap; // the plan, in flash
    Law<kAlongX, float> x;
    Law<kAlongY, float> y;
    int                 laps{0}; // printed

    /** @brief Starts the filters where the machine stands, from the motors' travel [m]. */
    constexpr bool begin(const damp::array<float, 2>& motors) {
        const auto at = kinematics::CoreXY<float>::forward(motors);
        return x.estimator.reset(ColVec{at(0), at(0), 0.0F, 0.0F}) && y.estimator.reset(ColVec{at(1), at(1), 0.0F, 0.0F});
    }

    /** @brief Whether the vase is done. */
    [[nodiscard]] constexpr bool done() const { return laps == kLaps; }

    /** @brief Where the nozzle should be now. The same lap plays at every height, and the nozzle climbs along it. */
    [[nodiscard]] constexpr Nozzle now() const {
        const auto  motors = lap.eval(lap.time());
        const auto  along = lap.profile().path(lap.time());
        const float climb = 1.0F / lap.profile().joints.length; // [laps/m]
        const float h = static_cast<float>(laps) + (along.position * climb);
        const auto  w = waist(h);

        using State = TrajectoryState<float>;
        const auto head = [&motors](auto part) { return kinematics::CoreXY<float>::forward({motors[0].*part, motors[1].*part}); };
        return {
            .position = head(&State::position) * w(0),
            .velocity = (head(&State::velocity) * w(0)) + (head(&State::position) * (w(1) * climb * along.velocity)),
            .acceleration = head(&State::acceleration) * w(0),
            .height = static_cast<float>(kLayer) * h,
        };
    }

    /** @brief Moves the plan on by a tick, until the vase is done. A lap ends at rest, where the next one starts. */
    constexpr void advance() {
        if (done()) {
            return;
        }
        static_cast<void>(lap.step(static_cast<float>(kTs)));
        if (lap.done()) {
            ++laps;
            lap.reset();
        }
    }

    /** @brief One tick: the motors' forces at the belt [N] that keep the nozzle on @p to, from the motors' travel [m]. */
    constexpr ColVec<2, float> step(const Nozzle& to, const damp::array<float, 2>& motors) {
        const auto at = kinematics::CoreXY<float>::forward(motors);
        const auto along = [&to, &at](auto& law, size_t i, double mass) {
            // The belts stretch by the force that moves the head, so the motors lead it by that much
            const float pull = static_cast<float>(mass) * to.acceleration(i);
            const float lead = pull * static_cast<float>(0.5 / kBelt);
            const float push = pull + (static_cast<float>(2.0 * kRotor) * to.acceleration(i));
            return law.step(to.position(i), ColVec{lead, 0.0F, to.velocity(i), to.velocity(i)}, push, at(i));
        };
        const float fx = along(x, 0, kHead);
        const float fy = along(y, 1, kHead + kBeam);
        return ColVec{0.5F * (fx + fy), 0.5F * (fx - fy)};
    }
};

} // namespace damp::examples_corexy

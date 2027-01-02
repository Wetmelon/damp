// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file servo_drive_controller.hpp
 * @brief Servo drive: a planned move, a position law, field weakening, the current loops, and the PWM, in one tick of the firmware
 *
 *   servo_drive_controller.hpp  — this file: the motor, the two designs, and the drive's tick in float
 *   servo_drive_sketch.cpp      — the firmware: the PWM's interrupt, and a host that sends targets
 *   servo_drive_sil.cpp         — host SIL: the same tick on the motor's windings under switched legs, checked and plotted
 *   servo_drive_derivation.md   — the numbers, and where each comes from
 *
 * The motor's own numbers, the encoder's zero among them, come from a datasheet, or from the tests in
 * damp/motor/commissioning.hpp on the drive itself.
 */

#pragma once

#include <cstddef>
#include <cstdint>

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "damp/motor_pack.hpp"
#include "damp/power_pack.hpp"

namespace damp::examples_servo_drive {

// ---- The motor, and what it turns ----------------------------------------------------------

/// A 48 V servo with its magnets inside the rotor, so L_q is above L_d. The inertia is the rotor's and the load's.
inline constexpr motor::PMSMModel kMotor{.R = 0.12, .Ld = 0.14e-3, .Lq = 0.20e-3, .lambda = 0.0105, .pole_pairs = 4, .J = 2e-4};
inline constexpr double           kAmps = 25.0;     // [A] the largest current, peak of a phase
inline constexpr double           kVdc = 48.0;      // [V]
inline constexpr double           kCount = 0x1p-14; // [turns] the encoder's step, absolute on a turn

/// From the encoder's reading to the rotor's electrical angle, as motor::EncoderTest finds it on the drive
inline constexpr motor::EncoderTestResult<float> kEncoder{.pole_pairs = kMotor.pole_pairs, .offset = TurnPhase<float>{0.6f}, .status = motor::TestStatus::ok, .success = true};

// ---- The current loops, at the PWM's rate --------------------------------------------------

inline constexpr double kTs = 50e-6;                                                           // [s] 20 kHz, sampled and updated once a period
inline constexpr double kCurrentBandwidth = 2.0 * numbers::pi_v<double> / (13.0 * kTs);        // [rad/s] with a period from the sample to the PWM
inline constexpr auto   kCurrent = design::foc(kMotor, kTs, {.bandwidth = kCurrentBandwidth}); // both axes, and the voltages that the speed adds
static_assert(kCurrent.success);

inline constexpr power::ThreePhaseVSI<float> kInverter{.dead_time = {.duration = 300e-9f, .pwm_frequency = static_cast<float>(1.0 / kTs), .current_band = 1.0f}};

// ---- The position law, every 10th period ---------------------------------------------------

inline constexpr size_t kPositionTicks = 10;
inline constexpr double kTsPosition = kPositionTicks * kTs;                         // [s] 2 kHz
inline constexpr double kLag = kTs + (1.0 / kCurrentBandwidth);                     // [s] from the torque asked for to the torque: the PWM's period, and the current loop's rise
inline constexpr double kTorque = kMotor.peak_torque(0.0, {.i_max = kAmps}).torque; // [N·m] at standstill

/**
 * @brief The position law: a state feedback on the shaft's position and speed, whose filter also estimates the load's torque
 *
 * Its command is the torque. The torque estimated is taken off it, so the shaft comes back to its target under a steady load
 * without an integrator, and the friction that the model leaves out goes the same way. 0.005 turns (1.8°) off weigh as much as
 * all of the torque. The filter's noise is a torque on the shaft that nothing explains, and the encoder's step.
 */
inline constexpr auto kPosition = design::state_feedback(
    motor::RigidLoad{.J = kMotor.J}.to_state_space(), kTsPosition, design::BrysonWeights{.x_max = {0.005, 2.0}, .u_max = {kTorque}},
    design::KalmanNoise{.Q = diag(0.0, 100.0), .R = kCount * kCount / 12.0}, design::InputDisturbance{.walk = 5.0}, design::InputDelay{kLag},
    design::ActuatorLimits{.lower = -kTorque, .upper = kTorque}, design::Require{.phase_margin = 40.0, .gain_margin_db = 6.0}
);
static_assert(kPosition.success);

// ---- The move ------------------------------------------------------------------------------

// The plan asks for 2π·J·kAccel, 1 N·m, which leaves a third of the torque for the load. At its top speed the back-EMF
// alone, 29 V, is past the 27.7 V that the bus gives, so the drive weakens the magnets' flux there
inline constexpr design::VelocityLimit     kSpeed{110.0f};   // [turns/s], 6600 RPM
inline constexpr design::AccelerationLimit kAccel{800.0f};   // [turns/s²]
inline constexpr design::JerkLimit         kJerk{40'000.0f}; // [turns/s³]

/** @brief The drive's tick in float, as the firmware deploys it. */
class ServoDrive {
public:
    /** @brief The readings, sampled together at the start of a PWM period. */
    struct Readings {
        TurnPhase<float> encoder{}; ///< The shaft's angle on its turn
        ColVec<3, float> i{};       ///< [A] Into the motor's phases
        float            v_dc{};    ///< [V] The bus
    };

    /** @brief Starts with the shaft at rest. Its position is the encoder's reading, within half a turn of 0. */
    constexpr void begin(TurnPhase<float> encoder) {
        shaft_ = MultiTurn<float>{};
        shaft_ += TurnStep{encoder - TurnPhase<float>{}};
        origin_ = shaft_;
        plan_ = {};
        current_.reset();
        i_ref_ = {};
        tick_ = 0;
        position_.reset(); // at 0, and it counts from the shaft
    }

    /**
     * @brief Plans the move to @p target from where the last plan is now, at rest or on its way
     * @return Whether there is a plan: false, with the last one kept, for a target out of reach of the limits
     */
    constexpr bool move_to(MultiTurn<float> target) {
        const auto now = plan_.eval(plan_time_);
        const auto from = origin_ + TurnStep{now.position};
        const auto plan = design::trajectory(
            design::StartBoundary{0.0f, now.velocity, now.acceleration}, design::EndBoundary{target - from}, kSpeed, kAccel, kJerk
        );
        if (!plan.success) {
            return false;
        }
        origin_ = from;
        plan_ = plan;
        plan_time_ = 0.0f;
        return true;
    }

    /** @brief Runs a PWM period's tick: the duties of the three legs for the next period. */
    constexpr ColVec<3, float> step(const Readings& y) {
        if (tick_ == 0) {
            position_tick(y);
        }
        tick_ = (tick_ + 1) % kPositionTicks;

        const auto theta = kEncoder.electrical(y.encoder);
        const auto acts_at = theta + TurnStep{static_cast<float>(1.5 * kTs * kMotor.pole_pairs) * speed()}; // in the middle of the period that the duties run in
        const auto i = clarke_park_transform(y.i, theta);
        const auto v = current_.step(i_ref_, i, speed(), kInverter.vmax(y.v_dc));
        return kInverter.modulate(inverse_park_transform(v, acts_at), {.i_abc = y.i, .v_dc = y.v_dc}).duties;
    }

    /** @brief Returns the shaft's position, exact over any number of turns. */
    [[nodiscard]] constexpr MultiTurn<float> position() const { return shaft_; }
    /** @brief Returns where the plan is now. */
    [[nodiscard]] constexpr MultiTurn<float> planned() const { return origin_ + TurnStep{plan_.eval(plan_time_).position}; }
    /** @brief Returns whether the plan is at its end, for the host to send the next target. */
    [[nodiscard]] constexpr bool done() const { return plan_time_ >= plan_.duration; }
    /** @brief Returns the shaft's speed, as estimated [turns/s]. */
    [[nodiscard]] constexpr float speed() const { return position_.estimator.state()[1]; }
    /** @brief Returns the torque on the shaft that the model does not know: the load's, and the friction's [N·m]. */
    [[nodiscard]] constexpr float load_torque() const { return -position_.disturbance_estimate(); }
    /** @brief Returns the current that the loops are asked for [A]. */
    [[nodiscard]] constexpr DirectQuadrature<float> current_reference() const { return i_ref_; }

private:
    constexpr void position_tick(const Readings& y) {
        plan_time_ = damp::min(plan_time_ + static_cast<float>(kTsPosition), plan_.duration);
        const auto  now = plan_.eval(plan_time_);
        const auto  ahead = plan_.eval(plan_time_ + static_cast<float>(kLag)); // the torque asked for now is there by then
        const float push = static_cast<float>(2.0 * numbers::pi_v<double> * kMotor.J) * ahead.acceleration;

        // The law's position counts from the shaft's last one, so it stays near 0 on any turn
        const float target = (origin_ + TurnStep{now.position}) - shaft_;
        const float torque = position_.step(target, ColVec{0.0f, now.velocity}, push, y.encoder - shaft_.phase());

        // The current for that torque inside the bus's voltage and the drive's current, and the torque that it makes
        const auto ref = kFloatMotor.current_reference(torque, speed(), {.v_max = 0.93f * kInverter.vmax(y.v_dc), .i_max = static_cast<float>(kAmps)});
        position_.back_calculate(ref.torque);
        i_ref_ = ref.i;
        shaft_ += motor::take_position(position_.estimator);
    }

    static constexpr auto kFloatMotor = kMotor.as<float>();
    using Plan = decltype(design::trajectory(design::StartBoundary{0.0f, 0.0f, 0.0f}, design::EndBoundary{0.0f}, kSpeed, kAccel, kJerk));

    Law<kPosition, float>   position_{};
    Law<kCurrent, float>    current_{};
    DirectQuadrature<float> i_ref_{};
    size_t                  tick_{0};
    MultiTurn<float>        shaft_{};  // the position at the last position tick
    MultiTurn<float>        origin_{}; // where the plan starts
    Plan                    plan_{};
    float                   plan_time_{0.0f};
};

} // namespace damp::examples_servo_drive

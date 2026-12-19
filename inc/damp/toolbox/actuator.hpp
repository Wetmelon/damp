// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/actuator.hpp
 * @brief Converts a trajectory's joint-unit motion into the position, velocity, and torque setpoints of a servo drive.
 *
 * A motion planner emits motion in SI joint units: position in rad (or m for a linear
 * axis), velocity in rad/s, acceleration in rad/s². A field servo drive wants a
 * setpoint triple per axis in its own mechanical units: position in turns, velocity
 * feedforward in turns/s, and torque feedforward in Nm at the motor. This header
 * converts the one into the other. It holds no planner: the `TrajectoryState` of each
 * axis comes from a planner of your own.
 *
 * - `ServoCommand` holds the drive-native `{position, velocity, torque}` triple.
 * - `ServoAxis` holds one transmission: a signed ratio from the joint unit to motor
 *   turns, plus a homing offset. The torque reflection follows from the same ratio
 *   by power conservation (below), so one number describes an axis. Build one with
 *   `rotary_gearbox` or `linear_screw`.
 * - `ConstantInertiaFeedforward` is the per-axis torque feedforward of a decoupled
 *   drivetrain (single actuators, Cartesian, CoreXY, gantry, polar):
 *   `τ = J·a + b·v + τ_c·sign(v) + g`, an inertia term with viscous and Coulomb
 *   friction and a settable gravity term. The coupled torque of a serial arm
 *   (mass matrix `M(q)`, Coriolis, gravity) is not a per-axis constant and is not
 *   modelled.
 * - `ServoBank` maps a whole `array<TrajectoryState, NAxes>`, one sample of every
 *   axis's plan, to an `array<ServoCommand, NAxes>` to write to the drives.
 *
 * Each is `constexpr` and allocation-free.
 *
 * @par Power-consistent transmission
 * For an ideal (lossless, backlash-free) transmission, one signed ratio
 * @p turns_per_unit `r` describes the whole axis. Kinematics scale forward:
 * @f[
 *   p_\text{drive} = r\,q + p_0, \qquad v_\text{drive} = r\,\dot q .
 * @f]
 * Torque reflects backward, and the scale follows from power balance
 * @f$\tau_\text{motor}\,\omega_\text{motor} = \tau_\text{joint}\,\dot q@f$ with
 * @f$\omega_\text{motor} = 2\pi r\,\dot q@f$:
 * @f[
 *   \tau_\text{motor} = \frac{\tau_\text{joint}}{2\pi\,r}.
 * @f]
 * The sign of @p r (drive direction) therefore reflects into the torque sign
 * automatically — no separate direction flag is needed. For a rotary @f$n{:}1@f$
 * gearbox on a joint in radians, @f$r = n/2\pi@f$ turns per rad; for a leadscrew of
 * lead @f$L@f$ [m/rev] on a linear axis in metres, @f$r = 1/L@f$ turns per metre.
 *
 * @note Ideal transmission. Reflection assumes lossless, rigid, one-piece
 *       transmission (no efficiency, compliance, or backlash). Add motor rotor
 *       inertia by reflecting it to the joint side, @f$J_\text{joint} =
 *       J_\text{load} + (2\pi r)^2 J_\text{motor}@f$, when populating the
 *       feedforward inertia.
 *
 * @see TrajectoryState, AffineCal
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/trajectory_types.hpp"

namespace damp {

/**
 * @brief Holds the position, velocity, and torque setpoints of one servo drive axis.
 *
 * Units are the drive's own, typically turns, turns/s, and Nm. Write the three fields
 * to the position, velocity feedforward, and torque feedforward inputs of a
 * closed-loop position drive.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ServoCommand {
    T position{T{0}}; ///< Commanded position [drive units, e.g. turns]
    T velocity{T{0}}; ///< Velocity feedforward [drive units/s, e.g. turns/s]
    T torque{T{0}};   ///< Torque feedforward at the motor [Nm]

    /** @brief Converts the command to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr ServoCommand<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Converts between one axis's joint units and its drive (motor) units.
 *
 * Holds a single signed kinematic ratio `turns_per_unit` and a homing offset.
 * Position and velocity scale forward to motor turns; torque reflects backward
 * through the same ratio by power conservation (see the file header). Build one
 * with @ref rotary_gearbox or @ref linear_screw instead of setting the fields.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ServoAxis {
    T turns_per_unit{T{1}};  ///< Signed ratio r: motor turns per joint unit (rad or m)
    T position_offset{T{0}}; ///< Added to the position command [turns] (home/zero offset)

    /** @brief Converts a joint position [rad or m] to a drive position command [turns]. */
    [[nodiscard]] constexpr T position_command(T q) const { return (turns_per_unit * q) + position_offset; }

    /** @brief Converts a joint velocity [rad/s or m/s] to a velocity feedforward [turns/s]. */
    [[nodiscard]] constexpr T velocity_command(T v) const { return turns_per_unit * v; }

    /**
     * @brief Reflects a joint-side effort (torque [Nm] or force [N]) to a motor torque feedforward [Nm].
     *
     * The result is τ_joint / (2π·r), so the sign of r carries into the torque.
     */
    [[nodiscard]] constexpr T reflect_torque(T joint_effort) const {
        return joint_effort / (T{2} * damp::numbers::pi_v<T> * turns_per_unit);
    }

    /**
     * @brief Converts a joint TrajectoryState and a joint-side effort into a drive command.
     *
     * The torque comes from a feedforward policy, not the profile, so the caller
     * passes the effort in [Nm or N]; it defaults to 0.
     */
    [[nodiscard]] constexpr ServoCommand<T> to_command(const TrajectoryState<T>& s, T joint_effort = T{0}) const {
        return ServoCommand<T>{position_command(s.position), velocity_command(s.velocity), reflect_torque(joint_effort)};
    }

    /** @brief Converts the axis to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr ServoAxis<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Builds a ServoAxis for a rotary joint behind a gearbox.
 *
 * The joint coordinate is in radians. @p gear_ratio is the reduction
 * @f$n@f$ (motor revs per joint rev); the motor turns per joint radian is
 * @f$r = n/2\pi@f$. @p direction (±1) flips the motor's sense relative to the joint.
 *
 * @param gear_ratio     Reduction n:1 (motor revs per output rev), > 0
 * @param direction      +1 or −1 (motor rotation sense vs. joint)
 * @param offset_turns   Homing offset added to the position command [turns]
 */
template<typename T = double>
[[nodiscard]] constexpr ServoAxis<T> rotary_gearbox(T gear_ratio, T direction = T{1}, T offset_turns = T{0}) {
    return ServoAxis<T>{direction * gear_ratio / (T{2} * damp::numbers::pi_v<T>), offset_turns};
}

/**
 * @brief Builds a ServoAxis for a linear axis driven by a leadscrew or belt.
 *
 * The joint coordinate is in metres. @p lead is the linear travel per motor
 * revolution [m/rev], so the motor turns per metre is @f$r = 1/L@f$. With this ratio
 * the torque reflection @f$\tau_\text{motor} = F\,L/2\pi@f$ falls out of
 * ServoAxis::reflect_torque automatically (F is the joint-side force [N]).
 *
 * @param lead           Linear travel per motor revolution [m/rev], ≠ 0
 * @param direction      +1 or −1 (motor rotation sense vs. travel)
 * @param offset_turns   Homing offset added to the position command [turns]
 */
template<typename T = double>
[[nodiscard]] constexpr ServoAxis<T> linear_screw(T lead, T direction = T{1}, T offset_turns = T{0}) {
    return ServoAxis<T>{direction / lead, offset_turns};
}

/**
 * @brief Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state.
 *
 * It models a single actuator, or an orthogonal machine (Cartesian, CoreXY, gantry,
 * polar) where each axis sees a roughly constant effective inertia. Per axis:
 * @f[
 *   \tau_i = J_i\,\ddot q_i + b_i\,\dot q_i + \tau_{c,i}\,\operatorname{sign}(\dot q_i) + g_i .
 * @f]
 * @ref inertia (@f$J_i@f$, the joint-side inertia including the reflected rotor
 * inertia) gives the inertia term; @ref viscous and @ref coulomb add friction;
 * @ref gravity is a per-axis hold torque you update each tick (default 0). The
 * effort is in joint-side units (Nm for a rotary joint, N for a linear one), and the
 * owning ServoAxis reflects it to motor Nm.
 *
 * @note A serial arm is not decoupled: its effective joint inertia is the
 *       configuration-dependent mass matrix `M(q)` with Coriolis/centrifugal
 *       coupling, which this policy does not model. For an arm, leave the torque at
 *       zero (position and velocity feedforward only) or drive @ref gravity from an
 *       external gravity-compensation term.
 *
 * @tparam NAxes Number of axes
 * @tparam T     Scalar type
 */
template<size_t NAxes, typename T = double>
struct ConstantInertiaFeedforward {
    damp::array<T, NAxes> inertia{}; ///< Joint-side effective inertia Jᵢ [kg·m² or kg]
    damp::array<T, NAxes> viscous{}; ///< Viscous friction bᵢ [Nm·s/rad or N·s/m]
    damp::array<T, NAxes> coulomb{}; ///< Coulomb friction τ_c,ᵢ [Nm or N]
    damp::array<T, NAxes> gravity{}; ///< Gravity / hold torque gᵢ [Nm or N], settable per tick

    /** @brief Returns the joint-side feedforward effort [Nm or N] of axis @p i for its motion state @p s. */
    [[nodiscard]] constexpr T operator()(size_t i, const TrajectoryState<T>& s) const {
        return (inertia[i] * s.acceleration) + (viscous[i] * s.velocity) + (coulomb[i] * damp::sgn(s.velocity)) + gravity[i];
    }
};

/**
 * @brief Maps a synchronized multi-axis TrajectoryState array to drive commands in one call.
 *
 * It holds one ServoAxis per axis and takes one sample of every axis's plan, an
 * `array<TrajectoryState, NAxes>` from a planner of your own, in SI joint units.
 *
 * @code
 * // Two axes: a rotary joint behind a 10:1 gearbox, and a 5 mm leadscrew
 * constexpr ServoBank<2> servos{{rotary_gearbox(10.0), linear_screw(0.005)}};
 * ConstantInertiaFeedforward<2> ff{.inertia = {0.02, 1.5}}; // kg·m², kg
 *
 * // Each tick: the plan's sample in rad and m, to turns, turns/s, and Nm at each motor
 * damp::array<ServoCommand<double>, 2> to_drives(const damp::array<TrajectoryState<double>, 2>& plan) {
 *     return servos.command(plan, ff);
 * }
 * @endcode
 *
 * @tparam NAxes Number of axes
 * @tparam T     Scalar type
 */
template<size_t NAxes, typename T = double>
class ServoBank {
public:
    using State = TrajectoryState<T>;
    using StateArray = damp::array<State, NAxes>;
    using CommandArray = damp::array<ServoCommand<T>, NAxes>;

    /** @brief Constructs a bank of default axes (ratio 1, no offset). */
    constexpr ServoBank() = default;
    /** @brief Constructs a bank from one ServoAxis per axis. */
    constexpr explicit ServoBank(const damp::array<ServoAxis<T>, NAxes>& axes) : axes_(axes) {}

    /** @brief Returns the transmission of axis @p i. */
    [[nodiscard]] constexpr const ServoAxis<T>& axis(size_t i) const { return axes_[i]; }
    /** @brief Replaces the transmission of axis @p i. */
    constexpr void set_axis(size_t i, const ServoAxis<T>& a) { axes_[i] = a; }

    /** @brief Maps all axes, taking each joint-side effort from a torque policy `T effort = policy(i, state)`. */
    template<typename TorquePolicy>
    [[nodiscard]] constexpr CommandArray command(const StateArray& states, const TorquePolicy& policy) const {
        CommandArray out{};
        for (size_t i = 0; i < NAxes; ++i) {
            out[i] = axes_[i].to_command(states[i], policy(i, states[i]));
        }
        return out;
    }

    /** @brief Maps all axes with no torque feedforward (position and velocity only). */
    [[nodiscard]] constexpr CommandArray command(const StateArray& states) const {
        CommandArray out{};
        for (size_t i = 0; i < NAxes; ++i) {
            out[i] = axes_[i].to_command(states[i]);
        }
        return out;
    }

    /** @brief Converts the bank to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr ServoBank<NAxes, U> as() const {
        damp::array<ServoAxis<U>, NAxes> a{};
        for (size_t i = 0; i < NAxes; ++i) {
            a[i] = axes_[i].template as<U>();
        }
        return ServoBank<NAxes, U>{a};
    }

private:
    damp::array<ServoAxis<T>, NAxes> axes_{};
};

} // namespace damp

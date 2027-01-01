// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file current_limits.hpp
 * @brief Gives the limits that a motor's current is chosen inside: the drive's own, and the DC bus's.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/motor/detail/weakening.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::motor {

/**
 * @brief Gives the voltage and the current that a drive has for its motor.
 *
 * For an AC machine both are lengths of a dq vector, so peak phase values: `v_max` is at most
 * `power::ThreePhaseVSI`'s `vmax(v_dc)`, and `i_max` is the peak of the phase current. For a DC machine they are
 * the armature's. One left out is unbounded.
 *
 * Leave the current loop some voltage of its own to move the current with: plan with 90 to 95 % of `vmax(v_dc)`.
 */
template<typename T = double>
struct DriveLimit {
    T v_max{damp::numeric_limits<T>::max()}; ///< Largest voltage [V]
    T i_max{damp::numeric_limits<T>::max()}; ///< Largest current [A]
};

/**
 * @brief Gives the dq current that makes a torque inside a `DriveLimit`, and the torque it makes.
 *
 * An outer loop takes `torque` as the command that was applied, in its `back_calculate`.
 */
template<typename T = double>
struct CurrentReference {
    DirectQuadrature<T> i{};            ///< Current for the current loops [A]
    T                   torque{};       ///< Torque that the current makes [N·m], the one asked for unless `limited`
    bool                limited{false}; ///< Whether a limit took torque away
};

/**
 * @brief Returns the longest current that keeps the DC bus's current inside its limits, at the speed and the current angle of this moment [A].
 *
 * A battery limits the current it gives and the current it takes back. At one speed the power into a motor is
 * its copper loss, which grows as the current squared, and the rest, which grows as the current. One reading gives
 * both, so the current at the limit is the root of a quadratic, and the ceiling settles in one step, at standstill
 * too, where the copper loss is all there is. Give the smaller of it and the drive's own limit as the next
 * tick's `DriveLimit::i_max`:
 *
 * @code
 * const float ceiling = motor::bus_current_ceiling(i.abs(), kMotor.power(v, i), kMotor.copper_loss(i), v_dc, kBattery);
 * const auto  ref = kMotor.current_reference(torque, speed, {.v_max = v_max, .i_max = min(kIMax, ceiling)});
 * @endcode
 *
 * It counts the motor alone: the inverter's losses come on top. A machine whose reluctance makes much of its torque
 * has a part of its shaft power that grows as the square, which is counted as linear, so there the ceiling settles
 * over a few ticks. For a limit on the power, P, give P/v_dc.
 *
 * @param i           Length of the measured current [A]
 * @param power       Electrical power into the motor at it [W], > 0 as a motor
 * @param copper_loss Copper loss at it [W], ≥ 0
 * @param v_dc        Bus voltage [V], > 0
 * @param bus_current Limits of the bus's current [A]: `.lower` ≤ 0 for what the bus takes back, `.upper` ≥ 0 for what it gives
 * @return The ceiling, `numeric_limits::max()` where no current reaches a limit, and for a current of 0, which there is nothing to scale from
 */
template<typename T>
[[nodiscard]] constexpr T
bus_current_ceiling(T i, damp::type_identity_t<T> power, damp::type_identity_t<T> copper_loss, damp::type_identity_t<T> v_dc, const Bounds<1, T>& bus_current) {
    constexpr T kUnbounded = damp::numeric_limits<T>::max();
    const T     rest = power - copper_loss;
    T           scale = kUnbounded; // of the current: copper_loss·s² + rest·s is the power at s·i
    if (bus_current.upper[0] < kUnbounded) {
        const T most = damp::max(bus_current.upper[0] * v_dc, T{0});
        const T q = damp::abs(rest) + damp::sqrt((rest * rest) + (T{4} * copper_loss * most));
        if (rest < T{0}) {
            scale = (copper_loss > T{0}) ? q / (T{2} * copper_loss) : scale; // braking: only the copper loss draws from the bus
        } else {
            scale = (q > T{0}) ? T{2} * most / q : scale;
        }
    }
    if (bus_current.lower[0] > -kUnbounded && rest < T{0}) {
        const T most = damp::max(-bus_current.lower[0] * v_dc, T{0});
        const T disc = (rest * rest) - (T{4} * copper_loss * most);
        scale = (disc > T{0}) ? damp::min(scale, T{2} * most / (damp::sqrt(disc) - rest)) : scale;
    }
    return (i > T{0} && scale < kUnbounded / damp::max(i, T{1})) ? i * scale : kUnbounded;
}

} // namespace damp::motor

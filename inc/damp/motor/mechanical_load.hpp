// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file mechanical_load.hpp
 * @brief Models what a motor's shaft turns, a rigid inertia or two inertias on a springy shaft, from the torque to the angle.
 *
 * These are the plants of a speed or a position loop around a current loop, and of a Kalman filter that estimates the
 * speed, the load torque, or the twist of a shaft from an encoder. The input is the motor's torque, so one model serves every
 * motor: `PMSMModel::torque` and its siblings give it from the current.
 *
 * Positions are in turns and speeds in turns/s. The parameters stay in SI, per rad and per rad/s, as datasheets give them.
 *
 * @see "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), §2.1, for the two-mass system
 */

#include "damp/backend.hpp"
#include "damp/math/turns.hpp" // IWYU pragma: export
#include "damp/motor/detail/weakening.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::motor {

/**
 * @brief Models a rigid load on a motor's shaft: x = [position, speed] in turns and turns/s, u = the motor's torque, and y = position.
 *
 * @f$ 2\pi J\,\dot n = T - B\cdot 2\pi n @f$. A load torque is a disturbance at the input, in N·m, so an estimator of it is an option of the
 * design:
 *
 * @code
 * // The speed and the load torque from an encoder: density .Q on the states, and the reading's variance .R in turns²
 * constexpr motor::RigidLoad kLoad{.J = 2e-4, .B = 1e-4};
 * constexpr auto kFilter = design::kalman(
 *     kLoad.to_state_space(), kTs, design::KalmanNoise{.Q = diag(0.0, 1e-2), .R = 1e-9}, design::InputDisturbance{.walk = 0.1}
 * );
 * @endcode
 */
template<typename T = double>
struct RigidLoad {
    T J{}; ///< Inertia of the motor, the shaft, and what it turns, seen at the motor [kg·m²], > 0
    T B{}; ///< Viscous friction [N·m per rad/s, as datasheets give it]

    /** @brief Returns the continuous model, torque in and position out. */
    [[nodiscard]] constexpr StateSpace<2, 1, 1, T> to_state_space() const {
        return {
            .A = {{T{0}, T{1}}, {T{0}, -B / J}},
            .B = {{T{0}}, {T{1} / (detail::two_pi<T> * J)}},
            .C = {{T{1}, T{0}}},
        };
    }

    /** @brief The same load in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr RigidLoad<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Models a motor that turns its load through a springy shaft, a belt, or a gearbox: x = [motor position, motor speed, load position, load speed], u = the motor's torque, and y = [motor position, load position].
 *
 * @f[
 *   2\pi J_m\,\dot n_m = T - T_s - B_m\cdot 2\pi n_m, \qquad 2\pi J_l\,\dot n_l = T_s - B_l\cdot 2\pi n_l, \qquad
 *   T_s = 2\pi\big(k\,(\theta_m - \theta_l) + B_s\,(n_m - n_l)\big)
 * @f]
 * With the load side seen at the motor: behind a gear of ratio N, its inertia, stiffness, and damping divide by N², and its
 * angle is times N.
 *
 * The motor's speed has an antiresonance at @f$ \sqrt{k/J_l}/2\pi @f$ Hz and a resonance above it, at
 * @f$ \sqrt{k\,(1/J_m + 1/J_l)}/2\pi @f$. A speed loop on the motor's encoder crosses over below the first, or has a
 * notch on the second.
 *
 * y has both encoders. With the motor's alone, take the model's first row of C: the load's states are still observable through the twist,
 * but weakly with a stiff shaft.
 */
template<typename T = double>
struct TwoMassLoad {
    T J_motor{};   ///< Inertia on the motor's side [kg·m²], > 0
    T J_load{};    ///< Inertia on the load's side, seen at the motor [kg·m²], > 0
    T stiffness{}; ///< Stiffness of the shaft [N·m/rad], > 0
    T B_shaft{};   ///< Damping of the shaft's twist [N·m per rad/s]
    T B_motor{};   ///< Viscous friction of the motor [N·m per rad/s]
    T B_load{};    ///< Viscous friction of the load [N·m per rad/s]

    /** @brief Returns the continuous model, torque in and both positions out. */
    [[nodiscard]] constexpr StateSpace<4, 1, 2, T> to_state_space() const {
        const T km = stiffness / J_motor;
        const T kl = stiffness / J_load;
        const T dm = B_shaft / J_motor;
        const T dl = B_shaft / J_load;
        return {
            .A = {
                {T{0}, T{1}, T{0}, T{0}},
                {-km, -dm - (B_motor / J_motor), km, dm},
                {T{0}, T{0}, T{0}, T{1}},
                {kl, dl, -kl, -dl - (B_load / J_load)},
            },
            .B = {{T{0}}, {T{1} / (detail::two_pi<T> * J_motor)}, {T{0}}, {T{0}}},
            .C = {{T{1}, T{0}, T{0}, T{0}}, {T{0}, T{0}, T{1}, T{0}}},
        };
    }

    /** @brief The same load in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr TwoMassLoad<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Takes the position out of a filter's state and returns it as a step, so that a `MultiTurn` holds the shaft's position exactly over any number of turns.
 *
 * In `float` a position of 10⁶ turns moves in steps of 1/16 turn. Nothing in the model of a shaft depends on where it stands, so the
 * filter can measure its position from the last tick's, and stay near 0:
 *
 * @code
 * static constinit Law<kFilter, float>::Recursive filter; // on RigidLoad, x = [position, speed]
 * static constinit MultiTurn<float> shaft;
 * // each tick, with encoder the reading of one turn, a TurnPhase
 * filter.predict(ColVec{torque});
 * filter.update(ColVec{encoder - shaft.phase()}); // the short way round, from the last position
 * shaft += motor::take_position(filter);
 * @endcode
 *
 * The shaft may turn up to half a turn between two readings. A counter of whole turns beside the encoder gives a `MultiTurn`, and its
 * reading is `encoder - shaft`. An electrical angle, a flux observer's, fixes the shaft within one of p pole pairs, and its reading is
 * `(theta - shaft.phase().electrical(p)) / p`.
 *
 * @param filter    Filter with `state()` and `set_state(x)`, such as a `KalmanFilter`, a `FixedGainObserver`, or a law's `.estimator`
 * @param positions The states that are positions, which all move alike: {0, 2} on `TwoMassLoad`, whose two sides share one origin
 * @return The first position, for the shaft's `MultiTurn`. 0, with nothing changed, when the filter refuses its own state
 */
template<typename Filter, size_t N = 1>
constexpr TurnStep take_position(Filter& filter, const size_t (&positions)[N] = {0}) {
    auto           x = filter.state();
    const TurnStep step{x[positions[0]]};
    const auto     taken = decltype(MultiTurn{x[0]})::from_count(step.count).turns();
    for (const size_t i : positions) {
        x[i] -= taken;
    }
    return filter.set_state(x) ? step : TurnStep{};
}

} // namespace damp::motor

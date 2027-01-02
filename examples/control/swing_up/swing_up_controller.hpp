// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file swing_up_controller.hpp
 * @brief A cart swings its pendulum up and balances it, on a track too short to do it in one go: one nonlinear MPC for both
 *
 *   swing_up_controller.hpp  — this file: the equations of motion, the nonlinear MPC, and the tick in float, with its filter
 *   swing_up_sketch.cpp      — the firmware: two encoders in, a force out
 *   swing_up_sil.cpp         — host SIL: the same tick on a heavier pendulum with friction, checked, plotted, and animated
 *   swing_up_derivation.md   — the numbers, and where each comes from
 */

#pragma once

#include <cstddef>

#include "damp/control.hpp"

namespace damp::examples_swing_up {

/**
 * @brief The equations of motion, x = [position, speed, angle from upright, its rate] and u = the force on the cart
 *
 * The design reads them in double, and the law plans on them and the filter predicts on them in the scalar of the tick: as<U>() gives
 * them in another.
 */
template<typename T = double>
struct CartPole {
    template<typename U>
    [[nodiscard]] constexpr CartPole<U> as() const {
        return {};
    }
    constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& u) const {
        constexpr T cart = static_cast<T>(0.5);   // [kg]
        constexpr T bob = static_cast<T>(0.2);    // [kg]
        constexpr T length = static_cast<T>(0.3); // [m]
        constexpr T g = static_cast<T>(9.81);     // [m/s²]
        constexpr T drag = static_cast<T>(0.3);   // [N·s/m] on the cart
        constexpr T pivot = static_cast<T>(0.03); // [1/s]
        const auto [s, c] = damp::sincos(x[2]);
        const T a = (u[0] - (drag * x[1]) + (bob * s * ((length * x[3] * x[3]) - (g * c)))) / (cart + (bob * s * s));
        return {x[1], a, x[3], (((g * s) - (a * c)) / length) - (pivot * x[3])};
    }
};

/** @brief What the encoders read, y = [position, angle] */
struct Encoders {
    template<typename T>
    constexpr ColVec<2, T> operator()(const ColVec<4, T>& x, const ColVec<1, T>& /*u*/) const {
        return {x[0], x[2]};
    }
};

inline constexpr double kTs = 0.025;                                       // [s] 40 Hz
inline constexpr double kForce = 10.0;                                     // [N] the motor's
inline constexpr double kTrack = 0.35;                                     // [m] to each side
inline constexpr double kCartCount = 1e-4;                                 // [m]
inline constexpr double kPoleCount = 2.0 * numbers::pi_v<double> / 4096.0; // [rad]

/// The pendulum upright at the middle of the track, planned 1 s ahead
inline constexpr auto kLaw = design::nmpc<40>(
    CartPole<>{}, kTs, design::LQRCost{.Q = diag(5.0, 0.1, 10.0, 0.1), .R = 0.05}, design::OperatingPoint{.x = {0.0, 0.0, 0.0, 0.0}, .u = 0.0},
    design::ActuatorLimits{.lower = -kForce, .upper = kForce}, design::StateLimits{.states = {0}, .lower = -kTrack, .upper = kTrack}
);
static_assert(kLaw.success);

/** @brief The firmware's tick in float: an extended Kalman filter on the two encoders, and the law on its estimate */
class SwingUp {
public:
    /** @brief Starts at rest, where the encoders read @p y: [position, angle from upright] */
    constexpr void begin(const ColVec<2, float>& y) {
        static_cast<void>(filter_.reset({y[0], 0.0f, y[1], 0.0f}, diag(1e-6f, 1e-4f, 1e-4f, 1e-2f)));
        law_.reset();
        upright_ = 0.0f;
    }

    /** @brief The force [N] that swings the pendulum up, and balances it at @p position on the track [m], from the encoders' @p y */
    constexpr float step(float position, const ColVec<2, float>& y) {
        const auto& x = filter_.step(Encoders{}, y, kReading, law_.last_command());
        // The angle counts whole turns. Past three quarters of one, the next upright is the nearer one, and leaves room to come back
        constexpr float turn = 2.0f * numbers::pi_v<float>;
        const float     away = x[2] - upright_;
        if (damp::abs(away) > 0.75f * turn) {
            upright_ += away > 0.0f ? turn : -turn;
        }
        return law_.step({position, 0.0f, upright_, 0.0f}, 0.0f, x);
    }

    /** @brief The law, for its plan */
    [[nodiscard]] constexpr const auto& law() const { return law_; }
    /** @brief The angle that counts as upright now [rad]: a whole number of turns */
    [[nodiscard]] constexpr float upright() const { return upright_; }

private:
    // The accelerations that the model does not know, a density, and the encoders' counts
    static constexpr auto kProcess = diag(0.0f, 0.02f, 0.0f, 0.5f);
    static constexpr auto kReading = damp::as<float>(diag(kCartCount * kCartCount / 12.0, kPoleCount* kPoleCount / 12.0));

    ExtendedKalmanFilter<CartPole<float>> filter_{CartPole<float>{}, static_cast<float>(kTs), {.Q = kProcess}};
    Law<kLaw, float>                      law_{};
    float                                 upright_{0.0f};
};

} // namespace damp::examples_swing_up

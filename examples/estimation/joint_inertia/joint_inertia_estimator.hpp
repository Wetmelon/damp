// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file joint_inertia_estimator.hpp
 * @brief A joint's inertia and load, online — the nameplate, the model and the filter the firmware deploys (single source of truth)
 *
 * An ExtendedKalmanFilter reads the encoder's angle and estimates (θ, ω, a_d, γ): the angle, the
 * speed, a disturbance acceleration that takes the load and the friction, and γ = K_t/J, from
 * which the firmware reads the joint's inertia J = K_t/γ. The drive's current i_q and the
 * torque constant's scale at the winding's temperature go in as the input.
 *
 * Folder layout (Arduino-style example):
 *
 *   joint_inertia_estimator.hpp  — this file (nameplate, the model, the noise, the bound on γ, the re-base by whole turns, the forecast)
 *   joint_inertia_sketch.cpp     — the firmware loop: the encoder and the temperature in, J and the load out (float deploy)
 *   joint_inertia_sil.cpp        — host SIL: a joint with friction, a load step, and a payload, under the sketch's filter, checked
 *   joint_inertia_derivation.md  — the model, the noise densities, the excitation, and the two-time-scale alternative
 *
 * Copy this header + sketch onto target; replace the encoder, temperature, and current reads.
 */

#pragma once

#include <cstddef>
#include <cstdint>

#include "damp/control.hpp"

namespace damp::examples_joint_inertia {

// Nameplate
inline constexpr double kTs = 1e-3;                // 1 kHz [s]
inline constexpr double kKt = 0.1;                 // the torque constant at kTRef [N·m/A]
inline constexpr double kTRef = 25.0;              // where kKt holds [°C]
inline constexpr double kKtTempco = -0.0012;       // K_t's change per kelvin, NdFeB magnets [1/K]
inline constexpr double kJNameplate = 1.5e-4;      // the rotor's inertia, the datasheet's: the start [kg·m²]
inline constexpr double kJMin = 1e-4;              // the least inertia the joint can have [kg·m²]
inline constexpr double kJMax = 2e-3;              // the most, with any payload [kg·m²]
inline constexpr double kCountsPerTurn = 16384.0;  // 14-bit encoder
inline constexpr double kCurrentNoise = 5e-3;      // i_q about its command, 1σ [A]
inline constexpr double kLoadWalk = 1e4;           // a_d's random walk, density [(rad/s³)²/Hz]
inline constexpr double kGammaWalk = 1e2;          // γ's random walk, density [(rad/s²/A)²/Hz]
inline constexpr double kInitialLoadStd = 100.0;   // a_d at power-up, 1σ [rad/s²]
inline constexpr double kInitialGammaRelStd = 0.5; // γ at power-up, 1σ as a fraction of the nameplate's

inline constexpr double kPi = numbers::pi_v<double>;
inline constexpr double kEncoderLsb = 2.0 * kPi / kCountsPerTurn; // one count [rad]
inline constexpr double kGammaNameplate = kKt / kJNameplate;      // [rad/s²/A]

// The state's indices
inline constexpr std::size_t kTheta = 0; // angle [rad]
inline constexpr std::size_t kOmega = 1; // speed [rad/s]
inline constexpr std::size_t kLoad = 2;  // a_d, the load and the friction as an acceleration [rad/s²]
inline constexpr std::size_t kGamma = 3; // γ = K_t/J at kTRef [rad/s²/A]

/**
 * @brief The joint, ẋ = f(x, u) on x = (θ, ω, a_d, γ) and u = (i_q, s): ω̇ = γ·s·i_q + a_d, and a_d
 *        and γ are random walks (their rows of f are 0)
 *
 * s = K_t(T)/K_t(kTRef) is the torque constant's scale at the winding's temperature. It is known,
 * and it varies, so it goes in through u: the filter's model() is const.
 */
template<typename T>
struct JointModel {
    [[nodiscard]] constexpr ColVec<4, T> operator()(const ColVec<4, T>& x, const ColVec<2, T>& u) const {
        return ColVec{x[kOmega], (x[kGamma] * (u[1] * u[0])) + x[kLoad], T{0}, T{0}};
    }
    /** @brief ∂f/∂x and ∂f/∂u: linear in x, with i_q in the entry that couples γ into ω̇ */
    [[nodiscard]] constexpr DynamicsJacobian<4, 2, T> jacobian(const ColVec<4, T>& x, const ColVec<2, T>& u) const {
        DynamicsJacobian<4, 2, T> J{};
        J.A(kTheta, kOmega) = T{1};
        J.A(kOmega, kLoad) = T{1};
        J.A(kOmega, kGamma) = u[1] * u[0];
        J.B(kOmega, 0) = x[kGamma] * u[1];
        J.B(kOmega, 1) = x[kGamma] * u[0];
        return J;
    }
};

/** @brief The encoder's reading: C = [1 0 0 0], whose zeros cost nothing */
inline constexpr auto kAngleRow = SparsityPattern<1, 4>{}.unit_diagonal(0, kTheta, 1);

/** @brief The encoder reads θ */
template<typename T>
struct Encoder {
    [[nodiscard]] constexpr ColVec<1, T>                operator()(const ColVec<4, T>& x, const ColVec<2, T>& /*u*/) const { return ColVec{x[kTheta]}; }
    [[nodiscard]] constexpr PatternMatrix<kAngleRow, T> jacobian(const ColVec<4, T>& /*x*/, const ColVec<2, T>& /*u*/) const { return {}; }
};

/** @brief One reading's variance: the encoder's quantization, a count's square over 12 [rad²] */
inline constexpr double kAngleVariance = kEncoderLsb * kEncoderLsb / 12.0;

/**
 * @brief The process noise, a density on ẋ: none on θ̇, the current's noise through γ on ω̇, and the
 *        random walks of a_d and γ
 */
inline constexpr Matrix<4, 4> kQc = Matrix<4, 4>::diagonal({
    0.0,
    kGammaNameplate * kGammaNameplate * kCurrentNoise * kCurrentNoise * kTs, // white i_q noise of 1σ at kTs, as a density
    kLoadWalk,
    kGammaWalk,
});

/** @brief The estimate at power-up: at rest at the angle read, no load, the rotor's own inertia */
inline constexpr ColVec kX0{0.0, 0.0, 0.0, kGammaNameplate};

/** @brief Its covariance: a count on θ, at rest to 1 rad/s, a_d and γ wide */
inline constexpr Matrix<4, 4> kP0 = Matrix<4, 4>::diagonal({
    kAngleVariance,
    1.0,
    kInitialLoadStd * kInitialLoadStd,
    (kInitialGammaRelStd * kGammaNameplate) * (kInitialGammaRelStd * kGammaNameplate),
});

/** @brief K_t's scale at the winding's temperature, s = K_t(T)/K_t(kTRef) */
template<typename T>
[[nodiscard]] constexpr T kt_scale(T winding_celsius) {
    return T{1} + (static_cast<T>(kKtTempco) * (winding_celsius - static_cast<T>(kTRef)));
}

/**
 * @brief Clamps γ̂ into [K_t/J_max, K_t/J_min], between updates: a γ̂ at or below 0 would read as
 *        an inertia that is infinite or negative
 */
template<typename Filter>
constexpr void hold_gamma_bounds(Filter& ekf) {
    using T = damp::remove_cvref_t<decltype(ekf.state()[0])>;
    auto x = ekf.state();
    x[kGamma] = damp::clamp(x[kGamma], static_cast<T>(kKt / kJMax), static_cast<T>(kKt / kJMin));
    static_cast<void>(ekf.set_state(x)); // refused only where an entry is not finite, and the filter's own estimate is
}

/** @brief The joint's inertia from γ̂, J = K_t/γ̂ [kg·m²] (γ̂ is held positive by hold_gamma_bounds) */
template<typename Filter>
[[nodiscard]] constexpr auto inertia(const Filter& ekf) {
    using T = damp::remove_cvref_t<decltype(ekf.state()[0])>;
    return static_cast<T>(kKt) / ekf.state()[kGamma];
}

/** @brief The load torque at the motor's shaft, from a_d and γ̂: τ = −J·a_d [N·m] (friction included) */
template<typename Filter>
[[nodiscard]] constexpr auto load_torque(const Filter& ekf) {
    return -inertia(ekf) * ekf.state()[kLoad];
}

/** @brief θ̂ past which rebase_turns takes whole turns off it: 64 turns, about 400 rad, where float's ulp is a twelfth of a count */
inline constexpr double kRebaseAngle = 64.0 * 2.0 * kPi;

/**
 * @brief The encoder's angle from its count and the origin rebase_turns moves [rad]: the
 *        difference is taken in counts, modular, so neither the counter's wrap nor the origin
 *        costs float any resolution
 */
template<typename T>
[[nodiscard]] constexpr T encoder_angle(std::uint32_t count, std::uint32_t origin) {
    return static_cast<T>(static_cast<std::int32_t>(count - origin)) * static_cast<T>(kEncoderLsb);
}

/**
 * @brief Takes whole turns off θ̂ and the encoder's origin together once |θ̂| passes
 *        kRebaseAngle, so float keeps its resolution on a joint that spins for hours
 *
 * θ̂ goes back to within half a turn of 0, its covariance unchanged, and @p origin moves by as many
 * turns of counts, so the next reading (encoder_angle) is in the same frame. Between updates, as
 * hold_gamma_bounds. A θ̂ that is not finite is left alone.
 */
template<typename Filter>
constexpr void rebase_turns(Filter& ekf, std::uint32_t& origin) {
    using T = damp::remove_cvref_t<decltype(ekf.state()[0])>;
    auto x = ekf.state();
    if (!damp::isfinite(x[kTheta]) || damp::abs(x[kTheta]) < static_cast<T>(kRebaseAngle)) {
        return;
    }
    constexpr T kTurn = static_cast<T>(2.0 * kPi);
    constexpr T kMostTurns = static_cast<T>(1048576L); // 2²⁰ turns, which keeps the cast in range: 6.6e6 rad, past float's use
    const T     turns = damp::clamp(damp::floor((x[kTheta] / kTurn) + T{0.5}), -kMostTurns, kMostTurns);
    x[kTheta] -= turns * kTurn;
    if (!ekf.set_state(x)) {
        return; // the frame stays where the estimate does
    }
    origin += static_cast<std::uint32_t>(static_cast<std::int32_t>(turns)) * static_cast<std::uint32_t>(kCountsPerTurn);
}

/** @brief The state and its covariance K ticks ahead */
template<typename T>
struct Forecast {
    ColVec<4, T>    x{}; ///< The state
    Matrix<4, 4, T> P{}; ///< Its covariance
};

/**
 * @brief The state and its covariance @p K ticks ahead, with the input held: a copy of the filter,
 *        predicted, which leaves the running filter as it was
 */
template<std::size_t K, typename Filter, typename T>
[[nodiscard]] constexpr Forecast<T> forecast(Filter copy, const ColVec<2, T>& u) {
    for (std::size_t k = 0; k < K; ++k) {
        copy.predict(u);
    }
    return {.x = copy.state(), .P = copy.covariance()};
}

} // namespace damp::examples_joint_inertia

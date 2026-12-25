// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adaptive_cart_controller.hpp
 * @brief Cart that picks up a payload — an LQGI that designs itself again on the mass and the friction that an estimator finds beside it
 *
 * Canonical path for a plant whose parameters change while it runs and are not measured: write the model once, as a
 * function of its parameters, and give it both to design::adaptive, whose law takes new ones with set_plant, and to
 * design::parameter_estimator, which finds them from the force and the position. An AdaptationGate between the
 * two decides when. The sketch and the SIL tick the same AdaptiveCart.
 *
 *   adaptive_cart_controller.hpp  — this file (nameplate, the model, the law, the estimator, and when to design again)
 *   adaptive_cart_sketch.cpp      — thin setup/loop: the position in, the force out (float deploy)
 *   adaptive_cart_sil.cpp         — host SIL: this law against the same one that never adapts, checked
 *   adaptive_cart_derivation.md
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_adaptive_cart {

// The nameplate: a small belt-driven axis
inline constexpr double kTs = 2e-3;         // [s] 500 Hz control
inline constexpr double kForceMax = 60.0;   // [N] the drive's
inline constexpr double kEncoderStd = 2e-5; // [m] the position's noise per reading, 1σ

// When the law is designed again: on an estimate that the motion supports, that has settled, and that is worth it
inline constexpr double   kConfidence = 0.4;   // the least confidence(): the parameters known to about 12 % of the empty cart's, together
inline constexpr ColVec   kLargest{8.0, 40.0}; // the largest change that is taken: more is no payload
inline constexpr double   kSettled = 0.05;     // the mass stays within 5 % of itself
inline constexpr unsigned kSettledTicks = 100; // for 0.2 s
inline constexpr double   kWorthwhile = 0.1;   // and is 10 % off the one in force

/** @brief The parameters that are not known: p = [mass kg, friction N·s/m], here of the empty cart. */
inline constexpr ColVec kEmpty{2.0, 5.0};

/** @brief The cart's model of its parameters p, in the scalar of p: x = [position m, speed m/s], u = the force [N], y = position */
inline constexpr auto cart = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<2, 1, 1, T>{
        .A = {{T{0}, T{1}}, {T{0}, -p[1] / p[0]}},
        .B = {{T{0}}, {T{1} / p[0]}},
        .C = {{T{1}, T{0}}},
    };
};

/**
 * @brief The same cart with a load, a force d that adds to u and drifts, as a third state: what the estimator runs on
 *
 * A slope or a dry friction that the model left out would read as mass. The law needs no such state: its integrator
 * takes the load up.
 */
inline constexpr auto loaded_cart = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    const auto             plant = cart(p);
    StateSpace<3, 1, 1, T> out{};
    mat::block<2, 2>(out.A, 0, 0) = plant.A;
    mat::block<2, 1>(out.A, 0, 2) = plant.B;
    mat::block<2, 1>(out.B, 0, 0) = plant.B;
    mat::block<1, 2>(out.C, 0, 0) = plant.C;
    return out;
};

// Declared outside the design function, a template to clang, which deduces nothing from a .Q set to a number there
inline constexpr design::BrysonWeights  kWeights{.y_max = {5e-3}, .u_max = {10.0}};
inline constexpr design::KalmanNoise    kNoise{.Q = diag(0.0, 1.0), .R = kEncoderStd * kEncoderStd};
inline constexpr design::IntegralAction kIntegral{.integral_max = 2.5e-4};
inline constexpr design::ActuatorLimits kForce{.lower = -kForceMax, .upper = kForceMax};

/** @brief The LQGI as a function of the parameters, designed on the empty cart to start with: Law<kLoop, T>::set_plant(p) designs it again */
inline constexpr auto kLoop = design::adaptive(kEmpty, [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return design::state_feedback(cart(p), static_cast<T>(kTs), kWeights, kNoise, kIntegral, kForce);
});

/**
 * @brief The estimator of p and of the load, from the force and the position
 *
 * The noise is a force that the model misses, on the speed, and the load's drift. The walk lets the mass drift by
 * about 0.14 kg in 1 s and the friction by 0.22 N·s/m. A payload is a far larger step, and the readings carry it.
 */
inline constexpr auto kFit = design::parameter_estimator(
    loaded_cart,
    kEmpty,
    kTs,
    design::KalmanNoise{.Q = diag(0.0, 1e-3, 5.0), .R = kEncoderStd * kEncoderStd},
    design::ParameterWalk{.walk = {0.02, 0.05}},
    design::ParameterLimits{.lower = {1.0, 0.0}, .upper = {12.0, 50.0}}
);

/** @brief What the firmware runs: the law, the estimator beside it, and the rule between the two. */
template<typename T>
struct AdaptiveCart {
    Law<kLoop, T>        law{};                                                    ///< The LQGI
    Law<kFit, T>         fit{};                                                    ///< The mass, the friction, and the load
    AdaptationGate<2, T> gate{static_cast<T>(kConfidence), damp::as<T>(kLargest)}; ///< What an estimate needs to reach the law
    T                    in_force{static_cast<T>(kEmpty[0])};                      ///< [kg] The mass that the law is designed on
    T                    settling{static_cast<T>(kEmpty[0])};                      ///< [kg] The mass that the estimate has been near
    unsigned             ticks{0};                                                 ///< for so many ticks

    /** @brief One tick: the position @p y read [m], and the force for the position @p r [N] */
    constexpr T step(T r, T y) {
        fit.update(y);
        const T u = law.step(r, y);
        fit.predict(u); // the force held to the next reading, inside the drive's limit
        return u;
    }

    /**
     * @brief Designs the law again once the estimate has settled on a mass worth it, and the gate allows it: whether it did
     *
     * Call it each period after the force is written. The design takes many ticks' work, so where it does not fit in what is
     * left of a period, make it in a background task, `next = kLoop.design_at(p)`, and install it between ticks,
     * `law.set_gains(next)`.
     */
    constexpr bool adapt() {
        const ColVec<2, T> p = fit.parameters();
        const auto         off = [&p](T mass, double share) { return damp::abs(p[0] - mass) > static_cast<T>(share) * mass; };
        if (off(settling, kSettled)) {
            settling = p[0];
            ticks = 0;
        }
        ticks = damp::min(ticks + 1U, kSettledTicks);
        if (ticks < kSettledTicks || !off(in_force, kWorthwhile) || !gate.evaluate(fit.valid(), fit.confidence(), p).allow_update || !law.set_plant(p)) {
            return false; // the last design runs on
        }
        in_force = p[0];
        return true;
    }
};

} // namespace damp::examples_adaptive_cart

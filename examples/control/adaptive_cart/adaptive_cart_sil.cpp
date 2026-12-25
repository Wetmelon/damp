// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file adaptive_cart_sil.cpp
 * @brief Cart that picks up a payload — host SIL: the sketch's adaptive law against the same law left on the empty cart's design
 *
 * The cart is integrated with RK4 at 10 kHz, with a slope that pushes it back with 3 N and a dry friction of 0.5 N,
 * neither of them in the model. It moves 0.1 m back and forth, and at 4 s its mass triples. The sketch's AdaptiveCart
 * finds the new mass from the force and the position, and designs its LQGI again. From 12 s the cart
 * rests, where nothing shows its mass, and at 24 s it moves again. Host only. Flashable path:
 * adaptive_cart_sketch.cpp + adaptive_cart_controller.hpp.
 */

#include "adaptive_cart_controller.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_adaptive_cart;
using namespace damp::sim;

// The same law, estimator, and gate as the sketch, and the counterexample, whose adapt() is never called
static constinit AdaptiveCart<float> axis;
static constinit AdaptiveCart<float> fixed;

namespace {

constexpr double kPayload = 4.0;   // [kg] on a cart of 2 kg
constexpr double kPickup = 4.0;    // [s] when it comes on
constexpr double kRest = 12.0;     // [s] when the moves stop
constexpr double kAgain = 24.0;    // [s] when they start again
constexpr double kEnd = 25.0;      // [s]
constexpr double kMove = 0.1;      // [m] a move, each second to it or back
constexpr double kArrived = 1e-3;  // [m] close enough
constexpr double kLastMove = 10.0; // [s] the start of the move that the two laws are compared on, on the full mass

/** @brief Where the cart should be at @p t [m] */
constexpr double target(double t) {
    const bool out = static_cast<int>(t) % 2 == 0;
    return (out && (t < kRest || t >= kAgain)) ? kMove : 0.0;
}

struct Run {
    analysis::ErrorInfo<> loaded{};           ///< the error on a move with the payload
    double                overshoot{0};       ///< [m] past the target there
    double                overshoot_empty{0}; ///< [m] on the empty cart's first move
    double                overshoot_again{0}; ///< [m] on the move after the rest
    double                mass_after{0};      ///< [kg] the estimate one second after the pickup
    double                mass_least{1e9};    ///< [kg] the least estimate while the cart rests
    double                rest_confidence{0}; ///< the largest confidence from one second into the rest to its end
    int                   designs{0};         ///< times the law was designed again before the rest
    int                   designs_resting{0}; ///< and while it rested
    double                designed_on{0};     ///< [kg] the mass of the law's design at the end
    bool                  success{false};     ///< the simulation reached kEnd
};

/** @brief The cart from rest under @p cart_law, which adapts where @p adapts */
[[nodiscard]] Run run(AdaptiveCart<float>& cart_law, bool adapts) {
    Run        out;
    const auto moving = [](const ColVec<3>& x, const ColVec<1>& force) -> ColVec<3> { // x = [position, speed, time]
        const double mass = kEmpty[0] + ((x(2) < kPickup) ? 0.0 : kPayload);
        const double missed = 3.0 + (0.5 * x(1) / (damp::abs(x(1)) + 1e-3)); // [N] the slope and the dry friction
        return {x(1), (force(0) - (kEmpty[1] * x(1)) - missed) / mass, 1.0};
    };
    const auto position = [](const ColVec<3>& x) -> ColVec<1> {
        return ColVec{x(0)};
    };
    const auto control = [&](double t, const ColVec<1, float>& y) {
        const float u = cart_law.step(static_cast<float>(target(t)), y(0));
        if (adapts && cart_law.adapt()) {
            ++((t < kRest || t >= kAgain) ? out.designs : out.designs_resting);
        }
        const auto mass = static_cast<double>(cart_law.fit.parameters()[0]);
        if (t < kPickup + 1.0) {
            out.mass_after = mass;
        }
        if (t >= kRest + 1.0 && t < kAgain) {
            out.mass_least = damp::min(out.mass_least, mass);
            out.rest_confidence = damp::max(out.rest_confidence, static_cast<double>(cart_law.fit.confidence()));
        }
        return u;
    };
    const FixedStepSolver solver(RK4<3>{}, 1e-4);
    const auto            sim = simulate_sampled(moving, noisy(position, kEncoderStd, 2026), control, solver, kTs, ColVec{0.0, 0.0, 0.0}, {0.0, kEnd});
    const auto            past = [&](double from) { return analysis::response_info(sim, 0, {from, from + 1.0}, kMove).max - kMove; };
    out.loaded = analysis::error_info(sim, 0, {kLastMove, kLastMove + 1.0}, kMove, {.error = kArrived});
    out.overshoot = past(kLastMove);
    out.overshoot_empty = past(0.0);
    out.overshoot_again = past(kAgain);
    out.designed_on = static_cast<double>(cart_law.gate.accepted_parameters()[0]);
    out.success = sim.success;
    return out;
}

} // namespace

int main() {
    fmt::print("===== Cart that picks up a payload (host SIL, the sketch's law) =====\n\n");
    const ColVec full{kEmpty[0] + kPayload, kEmpty[1]};
    const auto   margins = [](const char* name, const auto& loop, const ColVec<2>& p) {
        const auto m = design::loop_margins(cart(p), loop);
        fmt::print("{} gain margin {:.0f} dB, phase margin {:.0f} deg\n", name, m.gain_margin_db, m.phase_margin);
    };
    margins("The empty cart's design on it:    ", kLoop.law, kEmpty);
    margins("The empty cart's design on 6 kg:  ", kLoop.law, full);
    margins("The design made for 6 kg, on 6 kg:", kLoop.design_at(full), full);

    const Run adapted = run(axis, true);
    const Run left = run(fixed, false);

    const auto report = [](const char* name, const Run& r) {
        fmt::print("\n{}\n", name);
        fmt::print("  first move, empty:      overshoot {:.1f} mm\n", 1e3 * r.overshoot_empty);
        fmt::print("  a move with 6 kg:       overshoot {:.1f} mm, integral of |e| {:.1f} mm s, ", 1e3 * r.overshoot, 1e3 * r.loaded.integral);
        if (r.loaded.recovered) {
            fmt::print("within {:.0f} mm after {:.2f} s\n", 1e3 * kArrived, r.loaded.recovery_time);
        } else {
            fmt::print("not within {:.0f} mm in its second\n", 1e3 * kArrived);
        }
        fmt::print("  the move after a rest:  overshoot {:.1f} mm\n", 1e3 * r.overshoot_again);
    };
    report("Adaptive, set_plant on the estimate:", adapted);
    report("Left on the empty cart's design:", left);
    fmt::print("\nThe estimate: {:.2f} kg 1 s after the pickup. At rest it drifts down to {:.2f} kg, its confidence at most {:.2f}\n", adapted.mass_after, adapted.mass_least, adapted.rest_confidence);
    fmt::print("Designed again {}x while it moved, {}x at rest. The law ends on {:.2f} kg\n", adapted.designs, adapted.designs_resting, adapted.designed_on);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(adapted.success && left.success, "both simulations reach the end");
    // The model holds the load, so the slope and the dry friction do not read as mass.
    check(damp::abs(adapted.mass_after - full[0]) < 0.06 * full[0], "one second after the pickup the estimate is within 6 % of the 6 kg");
    check(adapted.designs >= 1 && adapted.designs <= 4, "the law is designed again a few times, not on every tick");
    check(damp::abs(adapted.designed_on - full[0]) < 0.1 * full[0], "and it ends on a design for within 10 % of the 6 kg");
    check(adapted.overshoot < 1.25 * adapted.overshoot_empty, "the adapted law moves 6 kg with at most 1.25 times the empty cart's overshoot");
    check(left.overshoot > 1.8 * adapted.overshoot && !left.loaded.recovered && adapted.loaded.recovered, "left on the empty cart's design it overshoots more than 1.8 times as far, and does not settle before the next move");
    // At rest the force is only the reading's noise fed back. The estimate drifts on it, down to its lower limit.
    check(adapted.mass_least < 0.5 * full[0], "at rest the estimate drifts to less than half of the mass");
    check(adapted.rest_confidence < kWhen.min_confidence && adapted.designs_resting == 0, "its confidence falls under the gate's, so the law does not follow it");
    check(adapted.overshoot_again < 1.25 * adapted.overshoot_empty, "and the first move after the rest is as good as the one before it");
    return ok ? 0 : 1;
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file proportional_valve_sil.cpp
 * @brief Hydraulic cylinder on a proportional valve — host SIL: the sketch's law against the same LQGI without the valve's map
 *
 * The cylinder is integrated with RK4 at 10 kHz behind a valve that is a bit off the design's table: 4 % more
 * overlap, 5 % less flow, and a smooth curve. Every 1 ms a law reads the position, with the transducer's
 * noise, and its current is held until the next tick. A move of 0.2 mm asks for less flow than the overlap
 * hides, and the move to 100 mm holds the coil at its limit. The sketch's law, Law<kValve, float>, steps over
 * the overlap and holds its integrator on the coil's limit. The same LQGI with one gain from flow to
 * current, clamped after it, does neither. Host only. Flashable path: proportional_valve_sketch.cpp +
 * proportional_valve_controller.hpp.
 */

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "proportional_valve_controller.hpp"

using namespace damp;
using namespace damp::examples_proportional_valve;
using namespace damp::sim;

// The same law as the sketch
static constinit Law<kValve, float> law;

// The counterexample: the same LQGI, its flow turned into a current by one gain, the table's at the coil's
// limit, and clamped there. It never hears of the overlap or of the clamp.
static constexpr auto              kOneGain = static_cast<float>(kCoilMax / kValve.map.output_at(kCoilMax)); // [A per L/min]
static constinit Law<kFlow, float> bare;

namespace {

constexpr double kSmall = 0.2;    // [mm] the first move, from rest at 0
constexpr double kLarge = 100.0;  // [mm] the second
constexpr double kLargeAt = 2.0;  // [s]
constexpr double kEnd = 5.0;      // [s]
constexpr double kArrived = 0.05; // [mm] close enough: ten times the transducer's noise

/** @brief The valve as built, its flow [L/min] at the current @p amps: the design's has its edge at 0.25 A and passes 13 a + 17 a² past it */
double valve_flow(double amps) {
    const double open = damp::max(damp::abs(amps) - 0.26, 0.0);
    return damp::copysign(0.95 * ((13.0 * open) + (17.0 * open * open)), amps);
}

struct Response {
    analysis::ErrorInfo<>   small{};        ///< the error on the small move, recovered within kArrived
    analysis::ErrorInfo<>   large{};        ///< the same on the large one
    double                  overshoot{0};   ///< [mm] past kLarge
    analysis::CommandInfo<> coil{};         ///< the current on the large move
    double                  wound{0};       ///< [L/min] how far the integrator's share of the flow moves while the coil is at its upper limit
    bool                    success{false}; ///< the simulation reached kEnd
};

/** @brief The cylinder from rest under @p tick, the current for y_ref and a reading, whose LQGI is @p lqgi */
template<typename Tick, typename Lqgi>
[[nodiscard]] Response run(Tick tick, const Lqgi& lqgi) {
    Response   out;
    bool       landed = false;
    double     at_landing = 0.0; // [L/min] the integrator's share when the coil comes onto its limit
    const auto cylinder = [](const ColVec<3>& x, const ColVec<1>& amps) -> ColVec<3> {
        return (kCylinder.A * x) + (kCylinder.B * ColVec{valve_flow(amps(0))});
    };
    const auto position = [](const ColVec<3>& x) -> ColVec<1> {
        return ColVec{x(0)};
    };
    const auto control = [&](double t, const ColVec<1, float>& y) {
        const float  amps = tick(static_cast<float>((t < kLargeAt) ? kSmall : kLarge), y(0));
        const double share = -kFlow.K(0, 3) * static_cast<double>(lqgi.integral.xi(0));
        if (amps >= static_cast<float>(kCoilMax)) {
            at_landing = landed ? at_landing : share;
            out.wound = damp::max(out.wound, damp::abs(share - at_landing));
            landed = true;
        }
        return amps;
    };
    const FixedStepSolver solver(RK4<3>{}, 1e-4);
    const auto            sim = simulate_sampled(cylinder, noisy(position, kSensorStd, 2026), control, solver, kTs, ColVec{0.0, 0.0, 0.0}, {0.0, kEnd});
    out.small = analysis::error_info(sim, 0, {0.0, kLargeAt}, kSmall, {.error = kArrived});
    out.large = analysis::error_info(sim, 0, {kLargeAt, kEnd}, kLarge, {.error = kArrived});
    out.overshoot = damp::max(analysis::response_info(sim, 0, {kLargeAt, kEnd}, kLarge).max - kLarge, 0.0);
    out.coil = analysis::command_info(sim, 0, {kLargeAt, kEnd}, {.lower = -kCoilMax, .upper = kCoilMax});
    out.success = sim.success;
    return out;
}

} // namespace

int main() {
    fmt::print("===== Hydraulic cylinder on a proportional valve (host SIL, the sketch's law) =====\n\n");
    // Measured here: a Require in the design measures them at compile time, past clang's default constexpr budget
    const auto margins = design::loop_margins(kCylinder, kFlow);
    fmt::print("{:.0f} kg, {:.0f} Hz, coil |i| <= {:.1f} A; the LQGI's gain margin {:.1f} dB, phase margin {:.0f} deg\n\n", kMass, 1.0 / kTs, kCoilMax, margins.gain_margin_db, margins.phase_margin);

    const auto one_gain = [](float y_ref, float y) {
        constexpr auto end = static_cast<float>(kCoilMax);
        return damp::clamp(kOneGain * bare.step(y_ref, y), -end, end);
    };
    const auto mapped = run([](float y_ref, float y) { return law.step(y_ref, y); }, law.law());
    const auto naive = run(one_gain, bare);

    const auto report = [](const char* name, const Response& r) {
        fmt::print("{}\n", name);
        fmt::print("  {:.1f} mm move: within {:.2f} mm after {:.3f} s\n", kSmall, kArrived, r.small.recovery_time);
        fmt::print("  {:.0f} mm move: coil at its limit {:.3f} s, onto it {}x; the integrator moves by {:.3f} L/min there\n", kLarge, r.coil.time_at_upper, r.coil.landings, r.wound);
        fmt::print("               overshoot {:.2f} mm, within {:.2f} mm after {:.2f} s, |e| at the end {:.3f} mm\n", r.overshoot, kArrived, r.large.recovery_time, damp::abs(r.large.last));
    };
    report("actuator_map, the coil's limit in it:", mapped);
    report("One gain, clamped outside the law:", naive);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };
    check(mapped.success && naive.success, "both simulations reach the end");
    // The real valve's slope is up to 1.2 times the table's, under 2 dB, and so is the loop's gain.
    check(margins.gain_margin_db > 6.0 && margins.phase_margin > 45.0, "the LQGI's margins, over 6 dB and 45 degrees, cover what the table is off by");
    // 0.2 mm asks for less than 1 L/min. The map puts the spool past its overlap for it, and the integrator
    // makes up the 0.01 A that the design's edge is short of the real one. Behind one gain the same flow is
    // 0.04 A, inside the overlap: nothing moves until the integrator has crossed it.
    check(mapped.small.recovered && mapped.small.recovery_time < 0.4, "with the map, the 0.2 mm move is not lost in the overlap: it arrives in under 0.4 s");
    check(naive.small.recovery_time > 3.0 * mapped.small.recovery_time, "behind one gain it takes more than three times as long");
    // 100 mm asks for far more flow than the valve passes at the coil's limit. The law is told what the table
    // gives there, 19.9 L/min, so the integrator takes no step while the clamp holds.
    check(mapped.coil.peak <= kCoilMax + 1e-6 && mapped.coil.landings == 1, "on the 100 mm move the current comes onto the coil's limit once, and never passes it");
    check(mapped.coil.time_at_upper > 0.3, "and it rests there for most of the way");
    check(mapped.wound < 0.01, "the integrator holds there: its share of the flow moves by less than 0.01 L/min");
    check(mapped.overshoot < 1.0, "so the cylinder passes 100 mm by less than 1 mm");
    // Clamped outside the law, the integrator charges on the whole error, and the filter runs on a flow the
    // valve never passed.
    check(naive.wound > 100.0 && naive.overshoot > 30.0, "clamped outside the law, the integrator winds up, and the cylinder passes 100 mm by more than 30 mm");
    check(mapped.large.recovered && damp::abs(mapped.large.last) < kArrived, "with the map, the cylinder ends within 0.05 mm of 100 mm");
    return ok ? 0 : 1;
}

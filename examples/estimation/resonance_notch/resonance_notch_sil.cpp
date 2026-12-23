// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file resonance_notch_sil.cpp
 * @brief A notch from a measured resonance — host SIL: the axis under the sketch's sweep, then the sweep through its notch
 *
 * The axis, a mechanical lag and a structural mode at 120 Hz, discretized exactly at kTs (the
 * torque held over each period), runs under the sketch's sweep: the torque out, the speed in, the
 * estimator fed both, in float. The sketch's notch_for designs the notch on the table it measured.
 * The SIL then runs the same sweep through the notch, as the sketch's commands go, and measures that
 * path's response with the same estimator: the resonance is gone from it.
 *
 * Host only. Flashable path: resonance_notch_sketch.cpp + resonance_notch_filter.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "resonance_notch_filter.hpp"

using namespace damp;
using namespace damp::examples_resonance_notch;

namespace {

// The axis: speed per torque through the motor's mechanical lag, then the structural mode
constexpr double K = 2.0;          // [rad/s per N·m]
constexpr double tau_m = 0.005;    // the mechanical lag [s]
constexpr double f_mode = 120.0;   // the mode [Hz]
constexpr double zeta_mode = 0.03; // its damping

// The sketch's sweep, estimator, and notch, in float
constinit SteppedSine                excitation{kSweep.as<float>()};
constinit FrequencyResponseEstimator response{kResponse.as<float>()};
constinit Biquad<float>              notch{};

bool ok = true;

void check(bool cond, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {}\n", what);
        ok = false;
    }
}

/** @brief The largest |G| of a table, and where */
[[nodiscard]] FrfPoint<float> highest(const damp::array<FrfPoint<float>, kPoints>& table) {
    FrfPoint<float> top{};
    for (const auto& p : table) {
        top = (p.valid && p.magnitude > top.magnitude) ? p : top;
    }
    return top;
}

} // namespace

int main() {
    fmt::print("===== A notch from a measured resonance: SteppedSine, FrequencyResponseEstimator, Biquad (host SIL) =====\n\n");

    // x = [the lag's speed, the mode's displacement, its rate], y = the mode's speed
    const double wn = 2.0 * damp::numbers::pi_v<double> * f_mode;
    const auto   axis = *discretize(
        StateSpace{
            .A = {{-1.0 / tau_m, 0.0, 0.0}, {0.0, 0.0, 1.0}, {wn * wn, -wn * wn, -2.0 * zeta_mode * wn}},
            .B = {{K / tau_m}, {0.0}, {0.0}},
            .C = {{0.0, 1.0, 0.0}},
        },
        kTs
    );
    std::size_t samples = 0;
    for (const std::size_t n : kSweep.samples) {
        samples += n;
    }

    // 1. The sketch's sweep, open loop: the torque applied each tick, the speed read with it
    const auto sweep = [](const ColVec<1, double>& y) {
        const float torque = excitation.step();
        (void)response.push(torque, static_cast<float>(y(0)));
        return ColVec{static_cast<double>(torque)};
    };
    const auto first = sim::simulate_discrete(axis, sweep, ColVec<3, double>{}, samples);
    const auto before = response.table();
    const auto peak = highest(before);
    const auto modes = design::extract_modes<1>(before, {.min_coherence = 0.9f});
    const bool installed = response.done() && notch.set_gains(notch_for(before));
    const auto mode = modes.modes[0];
    fmt::print("{} points from {:.0f} to {:.0f} Hz in {:.1f} s; {} measured, coherence {:.4f} at the peak\n", kPoints, kFirstHz, kFirstHz + (static_cast<double>(kPoints - 1) * kStepHz), first.t.back(), response.valid_count(), static_cast<double>(peak.coherence));
    fmt::print("Resonance: {:.1f} Hz (the axis's {:.1f}), zeta {:.4f} (the axis's {:.4f}), |G| {:.3f}\n", static_cast<double>(mode.frequency), f_mode, static_cast<double>(mode.damping_ratio), zeta_mode, static_cast<double>(mode.gain));

    // 2. The same sweep again through the notch, as the sketch's commands go; the same estimator measures that path
    excitation.reset();
    response.reset();
    const auto through = [](const ColVec<1, double>& y) {
        const float command = excitation.step();
        (void)response.push(command, static_cast<float>(y(0)));
        return ColVec{static_cast<double>(notch.step(command))};
    };
    const auto  second = sim::simulate_discrete(axis, through, ColVec<3, double>{}, samples);
    const auto  after = highest(response.table());
    std::size_t at_mode = 0;
    for (std::size_t i = 0; i < kPoints; ++i) {
        at_mode = (damp::abs(kTable.frequencies[i] - f_mode) < 0.5) ? i : at_mode;
    }
    const double cut_db = 20.0 * damp::log10(static_cast<double>(before[at_mode].magnitude / response.point(at_mode).magnitude));
    fmt::print("Through the notch: the highest |G| {:.3f} at {:.0f} Hz, where it was {:.3f}; {:.1f} dB less at {:.0f} Hz\n", static_cast<double>(after.magnitude), static_cast<double>(after.frequency), static_cast<double>(peak.magnitude), cut_db, f_mode);

    check(first.success && second.success, "both sweeps reach the end");
    check(response.done() && response.valid_count() == kPoints, "every point of the second sweep is measured");
    check(peak.coherence > 0.99f, "the first sweep's peak is measured with a coherence above 0.99");
    // The table is a hertz apart: the resonance is the point nearest the mode. Its damping comes from
    // the half-power width, read between points 1 Hz apart on a width of 2ζf = 7.2 Hz.
    check(modes.success && damp::abs(static_cast<double>(mode.frequency) - f_mode) <= kStepHz, "the resonance is found within a point of the axis's mode");
    check(damp::abs(static_cast<double>(mode.damping_ratio) / zeta_mode - 1.0) < 0.25, "its damping within 25 % of the axis's");
    check(installed, "the notch on it is designed and installed");
    // The notch is as deep as its center is near the mode, and four times as wide: the peak is gone,
    // and what is left on its shoulders is the mode attenuated by the notch's skirt
    check(cut_db > 20.0, "the notch takes more than 20 dB off the mode");
    check(after.magnitude < 0.25f * peak.magnitude, "the highest |G| through the notch is under a quarter of the resonance's");
    return ok ? 0 : 1;
}

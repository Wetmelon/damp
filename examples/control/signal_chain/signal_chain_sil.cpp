// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file signal_chain_sil.cpp
 * @brief Pressure loop from ADC counts to a valve command — host SIL: the valve's dead zone, the ADC, and the pressure around the sketch's tick
 *
 * The plant is the header's bump test behind a real valve: τ ṗ = K·q(t − L) − p, with q the valve's
 * command past its overlap, integrated with RK4 at 1 kHz. Every 10 ms the ADC reads the pressure in
 * whole counts, with 3 counts of noise, and the sketch's PressureLoop makes the valve's command.
 * Pressure steps to 5 bar, down to 1 bar, and back up, and the transmitter's wire is open for
 * half a second. The same run with the overlap's compensation taken off shows what the tick's
 * last block is for.
 *
 * Host only. Flashable path: signal_chain_sketch.cpp + signal_chain_controller.hpp.
 */

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "signal_chain_controller.hpp"

using namespace damp;
using namespace damp::examples_signal_chain;

namespace {

constexpr double kDown = 3.0;     // [s] the reference drops from 5 to 1 bar
constexpr double kUp = 6.0;       // [s] and returns to 5 bar
constexpr double kBreak = 9.0;    // [s] the wire opens
constexpr double kRepaired = 9.5; // [s] and closes
constexpr double kEnd = 13.0;     // [s]
constexpr double kNoise = 3.0;    // [counts] standard deviation

/// The reference [bar] at @p t
constexpr double reference(double t) {
    return (t >= kDown && t < kUp) ? 1.0 : 5.0;
}

/// What a run shows: tick by tick, in the plant's own pressure
struct Run {
    double error_up{0.0};    ///< [bar] the largest error in the last half second before the step down
    double error_down{0.0};  ///< [bar] and before the step up
    double iae{0.0};         ///< [bar·s] ∫|e| to the wire break
    double slew{0.0};        ///< [%/s] the fastest move of the command past the overlap, on a healthy wire
    double fault_valve{0.0}; ///< [%] the largest valve command while the wire is open
    int    fault_ticks{0};   ///< Ticks that reported the fault
    double peak_after{0.0};  ///< [bar] the highest pressure after the repair
    double error_end{0.0};   ///< [bar] the largest error in the last half second
    bool   success{false};   ///< The simulation reached the end
};

/// The chain on the plant, the overlap compensated by the tick or, with @p compensated false, taken off its command
[[nodiscard]] Run run(bool compensated) {
    PressureLoop      loop;
    sim::RandomSource noise{2026};
    Run               out;
    double            u_last = 0.0;
    const auto        valve_and_volume = [](const ColVec<1, double>& x, const ColVec<1, double>& u) -> ColVec<1, double> {
        return ColVec{((kPressure.K * deadband(u(0), kOverlap)) - x(0)) / kPressure.tau};
    };
    const auto read = [](const ColVec<1, double>& x) { return x; };
    const auto tick = [&](double t, const ColVec<1, float>& y) {
        const double bar = static_cast<double>(y(0));
        const double r = reference(t);
        const bool   open = t >= kBreak && t < kRepaired;
        const double volts = 0.5 + (4.0 * bar / kFullScale);
        const double counts = open ? 0.0 : damp::clamp(damp::floor((volts * kCountsPerVolt) + noise.normal(kNoise) + 0.5), 0.0, 4095.0);
        const double valve = static_cast<double>(loop.step(static_cast<float>(r), static_cast<float>(counts)));
        const double u = deadband(valve, kOverlap); // the law's own command
        const double e = damp::abs(r - bar);
        if (t >= kDown - 0.5 && t < kDown) {
            out.error_up = damp::max(out.error_up, e);
        }
        if (t >= kUp - 0.5 && t < kUp) {
            out.error_down = damp::max(out.error_down, e);
        }
        if (t < kBreak) {
            out.iae += e * kTs;
        }
        if (open) {
            out.fault_valve = damp::max(out.fault_valve, damp::abs(valve));
        } else {
            out.slew = damp::max(out.slew, damp::abs(u - u_last) / kTs);
        }
        out.fault_ticks += loop.faulted() ? 1 : 0;
        if (t >= kRepaired) {
            out.peak_after = damp::max(out.peak_after, bar);
        }
        if (t >= kEnd - 0.5) {
            out.error_end = damp::max(out.error_end, e);
        }
        u_last = open ? 0.0 : u;
        return static_cast<float>(compensated ? valve : u);
    };
    const auto sim = sim::simulate_sampled(
        valve_and_volume, read, tick, sim::FixedStepSolver(sim::RK4<1>{}, 0.001), kTs, ColVec{0.0}, {0.0, kEnd}, design::InputDelay<2>{kPressure.L}
    );
    out.success = sim.success;
    return out;
}

} // namespace

int main() {
    fmt::print("===== Pressure loop: ADC counts to valve command (host SIL, the sketch's tick) =====\n\n");
    fmt::print("fc={:.0f} Hz, overlap={:.0f} %, Kp={:.2f} %/bar, Ki={:.2f} %/(bar s)\n\n", kCutoff, kOverlap, kPressurePi.gains.Kp, kPressurePi.gains.Ki);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };

    const Run chain = run(true);
    const Run bare = run(false);
    fmt::print("Holding 5 bar: |e| < {:.3f} bar; holding 1 bar: |e| < {:.3f} bar\n", chain.error_up, chain.error_down);
    fmt::print("Integral of |e| to the break: {:.3f} bar s, without the overlap's compensation {:.3f} bar s\n", chain.iae, bare.iae);
    fmt::print("Fastest move of the command: {:.0f} %/s\n", chain.slew);
    fmt::print("Wire open for {} ticks: valve at most {:.1f} %, then a peak of {:.3f} bar and |e| < {:.3f} bar\n", chain.fault_ticks, chain.fault_valve, chain.peak_after, chain.error_end);

    check(chain.success && bare.success, "the simulations reach the end");
    // 3 counts of noise are 9 mbar on the reading, and the low-pass and the loop leave less in the pressure
    check(chain.error_up < 0.05 && chain.error_down < 0.05, "the pressure holds within 50 mbar of the reference");
    check(chain.iae < 0.95 * bare.iae, "compensating the overlap takes at least 5 % off the integral of |e|");
    check(chain.slew <= 400.0 * 1.001, "the command moves no faster than its ActuatorRateLimits");
    check(chain.fault_ticks == 50, "every tick with the wire open reports the fault, and no other");
    check(chain.fault_valve == 0.0, "the valve is centered while the wire is open");
    check(chain.peak_after < 5.0 * 1.1, "the integral does not wind up over the fault: under 10 % overshoot after it");
    check(chain.error_end < 0.05, "the pressure is back within 50 mbar of the reference");
    return ok ? 0 : 1;
}

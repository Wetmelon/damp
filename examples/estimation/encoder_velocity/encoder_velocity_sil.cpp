// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file encoder_velocity_sil.cpp
 * @brief Encoder velocity — host SIL: the sketch's tracker against differencing, a low-pass and
 *        Levant's differentiator, on a fine encoder and on hall sensors
 *
 * A shaft swings sinusoidally; its encoder reads whole counts every kTs. The sketch's tracker,
 * EncoderTracker in float, estimates the speed beside a finite difference of the counts, that
 * difference low-passed, and a Levant differentiator, all in float on the same counts. The SIL
 * checks the tracker's speed error against what its design promises and ranks the estimators,
 * and plots each scenario.
 * Host only. Flashable path: encoder_velocity_sketch.cpp + encoder_velocity_estimator.hpp.
 */

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "damp/control.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/simulation/sweep.hpp"
#include "encoder_velocity_estimator.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "fmt/format.h"

using namespace damp;
using namespace damp::examples_encoder_velocity;

namespace {

constexpr double two_pi = 2.0 * numbers::pi_v<double>;
constexpr float  Ts = static_cast<float>(kTs);

struct Scenario {
    const char*                          label;
    design::EncoderTrackerResult<double> tracker; // the tracker's design
    double                               counts_per_turn;
    double                               amplitude;     // motion amplitude [turns]
    double                               freq;          // motion frequency [Hz]
    double                               lpf_tau;       // the low-pass's time constant [s]
    double                               band_over_lag; // the band on the tracker's rms speed error, over its lag
    double                               zoom_half_s;   // half-width of the figure about a reversal [s]
    const char*                          plot_name;     // the figures' names, <name>.html and <name>_reversal.html
};

struct Errors {
    double sum = 0.0;      // squared speed errors after the settle [turns²/s²]
    double reversal = 0.0; // the same near the reversals
};

// An estimator's trace for the figures: x its position [turns], y its speed [turns/s], and its speed error recorded
struct Trace {
    sim::SimulationResult<1, 1, 1> run{};
    sim::Recorder                  record{};

    void sample(double t, double position, double speed) {
        run.t.push_back(t);
        run.x.push_back(ColVec{position});
        run.y.push_back(ColVec{speed});
    }
    void sample(double t, double position, double speed, double true_speed) {
        sample(t, position, speed);
        record.at(t);
        record("speed error [turns/s]", speed - true_speed);
    }
    [[nodiscard]] sim::Case<sim::SimulationResult<1, 1, 1>> named(const char* name) {
        run.signals = record.take();
        return {name, damp::move(run)};
    }
};

bool run_scenario(const Scenario& s) {
    const double w = two_pi * s.freq;
    const double cpr = s.counts_per_turn;

    // The shaft's angle [turns] and speed [turns/s], and what the encoder reads [counts]
    const auto true_pos = [&](double t) { return s.amplitude * damp::sin(w * t); };
    const auto true_vel = [&](double t) { return s.amplitude * w * damp::cos(w * t); };
    const auto counts = [&](double t) { return static_cast<int64_t>(damp::nearbyint(true_pos(t) * cpr)); };

    const auto steps = static_cast<std::size_t>(4.0 / s.freq / kTs);
    const auto settle = steps / 8;

    // The estimators, all in float on the counts: the sketch's tracker, a finite difference of
    // the counts and that difference low-passed (the library's first-order low-pass), and
    // Levant's differentiator with the motion's acceleration bound
    EncoderTracker      tracker{s.tracker.as<float>()};
    LowPass             lpf{design::lowpass<1>({.cutoff = static_cast<float>(1.0 / (two_pi * s.lpf_tau))}, Ts)};
    ExactDifferentiator levant{design::exact_differentiator({.second_derivative = static_cast<float>(2.0 * s.amplitude * w * w * cpr)}, Ts)};
    int64_t             count_prev = counts(0.0);

    // The figures: the whole run, about 2500 samples of it, and every tick about the first reversal
    const double           t_rev = 1.0 / (4.0 * s.freq);
    const plot::TimeWindow reversal_window{.start = t_rev - s.zoom_half_s, .end = t_rev + s.zoom_half_s};
    const auto             stride = 1 + (steps / 2500);
    Trace                  shaft, lpf_trace, trk_trace, lev_trace;

    Errors      fd_err, lpf_err, trk_err, lev_err;
    std::size_t n = 0;
    std::size_t n_rev = 0;

    const auto add = [](Errors& e, double err, bool reversal) {
        e.sum += err * err;
        if (reversal) {
            e.reversal += err * err;
        }
    };

    for (std::size_t k = 0; k < steps; ++k) {
        const double  t = static_cast<double>(k) * kTs;
        const int64_t count = counts(t);
        const double  vt = true_vel(t);

        // The flashable tick, then the comparisons; speeds from counts/s to turns/s
        tracker.predict(Ts);
        tracker.update(SplitReal<float>{count, 0.0f}, Ts);
        const float  fd_counts = static_cast<float>(count - count_prev) / Ts;
        const double fd = static_cast<double>(fd_counts) / cpr;
        const double lp = static_cast<double>(lpf.step(fd_counts)) / cpr;
        const double lv = static_cast<double>(levant.step(static_cast<float>(count))) / cpr;
        const double tv = static_cast<double>(tracker.velocity()) / cpr;
        count_prev = count;

        if (k % stride == 0 || (t >= reversal_window.start && t <= reversal_window.end)) {
            shaft.sample(t, true_pos(t), vt);
            lpf_trace.sample(t, static_cast<double>(count) / cpr, lp, vt);
            trk_trace.sample(t, static_cast<double>(tracker.position().value()) / cpr, tv, vt);
            lev_trace.sample(t, static_cast<double>(levant.value()) / cpr, lv, vt);
        }

        if (k >= settle) {
            const bool reversal = damp::abs(vt) < 0.15 * s.amplitude * w;
            add(fd_err, fd - vt, reversal);
            add(lpf_err, lp - vt, reversal);
            add(trk_err, tv - vt, reversal);
            add(lev_err, lv - vt, reversal);
            ++n;
            n_rev += reversal ? 1U : 0U;
        }
    }

    const auto rms = [](double sum, std::size_t count) { return damp::sqrt(sum / static_cast<double>(count)); };
    fmt::print("--- {} ---\n", s.label);
    fmt::print("  {:.0f} counts/turn ({:.2f}°/count), tracker at {:.0f} rad/s, motion {:.2f} turns at {:.2f} Hz, ~{:.2f} counts/sample peak\n", cpr, 360.0 / cpr, s.tracker.gains.bandwidth, s.amplitude, s.freq, s.amplitude * w * kTs * cpr);
    fmt::print("  {:<26} {:>16} {:>18}\n", "estimator", "rms err [turns/s]", "near-reversal");
    fmt::print("  {:<26} {:>16.4f} {:>18.4f}\n", "raw finite difference", rms(fd_err.sum, n), rms(fd_err.reversal, n_rev));
    fmt::print("  {:<26} {:>16.4f} {:>18.4f}\n", "low-passed difference", rms(lpf_err.sum, n), rms(lpf_err.reversal, n_rev));
    fmt::print("  {:<26} {:>16.4f} {:>18.4f}\n", "EncoderTracker", rms(trk_err.sum, n), rms(trk_err.reversal, n_rev));
    fmt::print("  {:<26} {:>16.4f} {:>18.4f}\n", "Levant differentiator", rms(lev_err.sum, n), rms(lev_err.reversal, n_rev));

    // What the design promises: the speed estimate is the shaft's through H(s) = ω_n²/(s + ω_n)².
    // On a sinusoid at ω that leaves an error of |1 − H(jω)| of the speed, rms over the swing.
    const double bw = s.tracker.gains.bandwidth;
    const double den = (bw * bw + w * w) * (bw * bw + w * w);
    const double h_re = (bw * bw * (bw * bw - w * w)) / den;
    const double h_im = (-2.0 * bw * bw * bw * w) / den;
    const double lag_rms = damp::hypot(1.0 - h_re, h_im) * s.amplitude * w / damp::sqrt(2.0);
    fmt::print("  The tracker's lag alone (its design's ω_n²/(s + ω_n)² at {:.2f} Hz): {:.4f} turns/s rms\n", s.freq, lag_rms);

    const std::vector        runs{shaft.named("shaft"), lpf_trace.named("counts, low-passed difference"), trk_trace.named("EncoderTracker"), lev_trace.named("Levant")};
    plot::SimulationPlotOpts opts{.names = {.x = {"position [turns]"}, .y = {"speed [turns/s]"}}, .events = {{.t = t_rev, .label = "reversal"}}};
    const std::string        title = fmt::format("Encoder Velocity Estimation — {}", s.label);
    plot::write_html(plot::plot_simulation(runs, title, opts), fmt::format("{}.html", s.plot_name));
    opts.window = reversal_window;
    opts.time_unit = plot::TimeUnit::Milliseconds;
    plot::write_html(plot::plot_simulation(runs, title + ", about a reversal", opts), fmt::format("{}_reversal.html", s.plot_name));
    fmt::print("  Plot written to {}.html\n", s.plot_name);

    // The bands (encoder_velocity_derivation.md, "What the SIL checks"): the tracker keeps the
    // speed error its design promises, the lag, within the share the counts' quantization adds
    // (the scenario's band_over_lag); it is ahead of differencing and the low-pass; and it stays
    // within 25% of Levant's model-free differentiator, the two neck and neck, which one ahead
    // flipping with the regime.
    const double trk = rms(trk_err.sum, n);
    const double lev = rms(lev_err.sum, n);
    bool         ok = true;
    if (trk > s.band_over_lag * lag_rms) {
        fmt::print("FAIL: the tracker's speed error exceeds {:.2f} times its design's lag\n", s.band_over_lag);
        ok = false;
    }
    if ((trk >= rms(lpf_err.sum, n)) || (trk >= rms(fd_err.sum, n))) {
        fmt::print("FAIL: the tracker is not ahead of the low-passed and the raw difference\n");
        ok = false;
    }
    if (damp::max(trk, lev) > 1.25 * damp::min(trk, lev)) {
        fmt::print("FAIL: the tracker and Levant's differentiator are not within 25% of each other\n");
        ok = false;
    }
    fmt::print("\n");
    return ok;
}

} // namespace

int main() {
    fmt::print("===== Encoder velocity: EncoderTracker against differencing, a low-pass and Levant (host SIL) =====\n");
    fmt::print("{:.0f} Hz loop, a reading every tick.\n\n", 1.0 / kTs);

    // The absolute encoder's counts are 0.02° apart, so its tracker's error is its lag; the hall
    // sensors' are 8.6° apart, and their quantization adds to it
    const bool fine = run_scenario({"14-bit absolute, tracker at 1000 rad/s", kTracker, kCountsPerTurn, 0.25, 1.0, 3.0e-3, 1.25, 0.02, "plots/estimation/encoder_velocity_absolute"});
    const bool hall = run_scenario({"6-state hall, 7 pole pairs (42 counts/turn), tracker at 100 rad/s", kHallTracker, kHallCountsPerTurn, 1.0, 0.5, 8.0e-3, 2.0, 0.15, "plots/estimation/encoder_velocity_hall"});
    return (fine && hall) ? 0 : 1;
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file joint_inertia_sil.cpp
 * @brief A joint's inertia and load, online — host SIL: a joint with friction, a load step, and a payload, under the sketch's filter
 *
 * The joint has a known inertia, viscous and Coulomb friction, and a torque constant that falls
 * as its winding warms. The drive's current is a square wave, then a load comes on, then the
 * current holds still for 4 s, then the joint picks up a payload. The sketch's filter, in float,
 * ticks at kTs on the encoder's counts. The SIL checks that Ĵ finds the inertia, holds through the
 * load step and the stretch at constant torque, and follows the payload, and that a forecast of
 * the state holds within its own covariance. A second filter, told K_t does not change with
 * temperature, shows what the input s buys. Then the joint spins past 1e4 rad, and the SIL checks
 * that θ̂, re-based by whole turns, keeps its resolution. It plots Ĵ against J and the load estimate.
 * Host only. Flashable path: joint_inertia_sketch.cpp + joint_inertia_estimator.hpp.
 */

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "joint_inertia_estimator.hpp"
#include "plotlypp/figure.hpp"
#include "plotlypp/layout/layout.hpp"
#include "plotlypp/traces/scatter.hpp"

using namespace damp;
using namespace damp::examples_joint_inertia;

namespace {

// The joint as built (the SIL's truth; the filter knows only the nameplate)
constexpr double kJLoaded = 2e-4;    // rotor and arm [kg·m²]
constexpr double kJPayload = 3e-4;   // with the payload, from kPayloadTime on [kg·m²]
constexpr double kViscous = 1e-3;    // [N·m·s/rad]
constexpr double kCoulomb = 2e-3;    // [N·m]
constexpr double kStribeck = 0.05;   // the speed over which Coulomb friction changes sign, smoothed as ω/√(ω² + ω_s²) [rad/s]
constexpr double kLoadTorque = 1e-2; // from kLoadTime on [N·m]

// The scenario [s]
constexpr double kLoadTime = 5.0;
constexpr double kHoldLoadTime = 5.5; // the drive's current centres on the one that holds the load
constexpr double kSteadyStart = 8.0;  // constant current from here...
constexpr double kSteadyEnd = 12.0;   // ...to here
constexpr double kPayloadTime = 12.0;
constexpr double kEnd = 20.0;         // the end of the checks above, and of the warming
constexpr double kSpinEnd = 100.0;    // the joint spins from kEnd to here, past 1e4 rad
constexpr double kForecastTime = 4.0; // a square wave's edge: the current holds for the next 100 ms
constexpr int    kForecastTicks = 25;

// The square wave's amplitude and frequency, the current that holds the load, and the constant one
constexpr double kSquareAmplitude = 0.4; // [A]
constexpr double kSquareHz = 5.0;
constexpr double kHoldCurrent = 0.1;   // [A]
constexpr double kSteadyCurrent = 0.2; // [A]
constexpr double kSpinCurrent = 2.0;   // the square wave's centre from kEnd on, about 170 rad/s [A]

[[nodiscard]] double current_command(double t) {
    if (t >= kSteadyStart && t < kSteadyEnd) {
        return kSteadyCurrent;
    }
    const double centre = t >= kEnd ? kSpinCurrent : (t >= kHoldLoadTime ? kHoldCurrent : 0.0);
    const bool   high = damp::fmod(t * 2.0 * kSquareHz, 2.0) < 1.0;
    return centre + (high ? kSquareAmplitude : -kSquareAmplitude);
}

[[nodiscard]] double winding_temperature(double t) {
    return 25.0 + (60.0 * damp::min(t, kEnd) / kEnd); // [°C], a hard duty cycle, then held
}

[[nodiscard]] double true_inertia(double t) { return t >= kPayloadTime ? kJPayload : kJLoaded; }

// The friction torque at speed ω: b ω + τ_c ω/√(ω² + ω_s²) [N·m]
[[nodiscard]] double friction(double w) {
    return (kViscous * w) + (kCoulomb * w / damp::sqrt((w * w) + (kStribeck * kStribeck)));
}

// The joint, x = (θ, ω): J ω̇ = K_t(T) i_q − friction(ω) − τ_L
struct Joint {
    double                  J{};
    double                  torque{}; // K_t(T) i_q − τ_L, held over the period [N·m]
    [[nodiscard]] ColVec<2> operator()(double /*t*/, const ColVec<2>& x) const { return ColVec{x[1], (torque - friction(x[1])) / J}; }
};

// The same tick as the sketch's loop(): the reading from the encoder's count, the bound on γ, θ̂
// kept near 0, and the prediction
template<typename Filter>
void tick(Filter& filter, std::uint32_t& origin, std::uint32_t count, float i_q, float s) {
    filter.update(Encoder<float>{}, ColVec{encoder_angle<float>(count, origin)}, static_cast<float>(kAngleVariance));
    hold_gamma_bounds(filter);
    rebase_turns(filter, origin);
    filter.predict(ColVec{i_q, s});
}

// The plot's samples, every kPlotEvery ticks
constexpr int kPlotEvery = 20;
struct Trace {
    std::vector<double> t, J, J_hat, J_cold, load, load_hat, theta_hat;
};

void write_plot(const Trace& tr) {
    using namespace plotlypp;
    Figure     fig;
    const auto line = [&](const std::vector<double>& y, const char* name, int row, std::size_t color, bool dashed) {
        const std::string n = std::to_string(row);
        fig.addTrace(Scatter().x(tr.t).y(y).mode({Scatter::Mode::Lines}).name(name).xaxis(row == 1 ? "x" : "x" + n).yaxis(row == 1 ? "y" : "y" + n).legend(plot::panel_legend_id(row)).line([&](auto& ln) {
            ln.color(plot::panel_color(color));
            if (dashed) {
                ln.dash("dash");
            }
        }));
    };
    line(tr.J, "J", 1, 0, true);
    line(tr.J_hat, "Ĵ", 1, 1, false);
    line(tr.J_cold, "Ĵ, told s = 1", 1, 2, false);
    line(tr.load, "τ_L + friction", 2, 0, true);
    line(tr.load_hat, "τ̂ = −Ĵ â_d", 2, 1, false);
    line(tr.theta_hat, "θ̂, re-based", 3, 0, false);

    const auto xd = plot::panel_x_domain();
    auto       layout = Layout()
                            .title([](auto& t) { t.text("A joint's inertia and load, online"); })
                            .xaxis(Layout::Xaxis().domain(xd).showticklabels(false).anchor("y"))
                            .yaxis(Layout::Yaxis().title([](auto& t) { t.text("Inertia (kg·m²)"); }).domain({0.70, 1.0}))
                            .xaxis(2, Layout::Xaxis().domain(xd).matches("x").showticklabels(false).anchor("y2"))
                            .yaxis(2, Layout::Yaxis().title([](auto& t) { t.text("Load (N·m)"); }).domain({0.37, 0.63}))
                            .xaxis(3, Layout::Xaxis().domain(xd).matches("x").title([](auto& t) { t.text("Time (s)"); }).anchor("y3"))
                            .yaxis(3, Layout::Yaxis().title([](auto& t) { t.text("Angle (rad)"); }).domain({0.0, 0.30}))
                            .legend(plot::panel_legend(1.0))
                            .legend(2, plot::panel_legend(0.63))
                            .legend(3, plot::panel_legend(0.30))
                            .height(900);
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/estimation/joint_inertia.html");
    fmt::print("Plot written to plots/estimation/joint_inertia.html\n\n");
}

} // namespace

// The same filter as the sketch's
static constinit ExtendedKalmanFilter ekf{JointModel<float>{}, static_cast<float>(kTs), {.Q = kQc.as<float>()}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = kP0}};
// The same filter, told K_t holds at its nameplate (s = 1 always)
static constinit ExtendedKalmanFilter ekf_cold{JointModel<float>{}, static_cast<float>(kTs), {.Q = kQc.as<float>()}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = kP0}};

int main() {
    constexpr int    n = static_cast<int>((kSpinEnd / kTs) + 0.5);
    constexpr int    n_end = static_cast<int>((kEnd / kTs) + 0.5);
    constexpr int    substeps = 4;
    constexpr double h = kTs / substeps;

    fmt::print("===== A joint's inertia and load, online (host SIL) =====\n\n");
    fmt::print("{:.0f} Hz, {:.0f} counts a turn, K_t {:.2f} N·m/A at {:.0f} °C, J from the nameplate {:.2e} kg·m²\n", 1.0 / kTs, kCountsPerTurn, kKt, kTRef, kJNameplate);
    fmt::print("The joint: J {:.1e}, then {:.1e} kg·m² from {:.0f} s; b {:.0e} N·m·s/rad, Coulomb {:.0e} N·m, load {:.0e} N·m from {:.0f} s\n\n", kJLoaded, kJPayload, kPayloadTime, kViscous, kCoulomb, kLoadTorque, kLoadTime);

    sim::RandomSource rng{533}; // the same stream on every toolchain
    const sim::RK4<2> rk4{};
    ColVec<2>         x{0.0, 0.0};

    double          j_err_before_load = 0.0;    // the largest |Ĵ/J − 1| from 3 s to the load step
    double          j_err_after_load = 0.0;     // from 1 s after the load step to the constant current
    double          j_err_payload = 0.0;        // from 1 s after the payload to the end
    double          payload_settle = 0.0;       // the time after the payload when Ĵ last left 5 % of J
    double          gamma_steady_start = 0.0;   // γ̂ when the current stops varying
    double          gamma_drift = 0.0;          // the largest |γ̂/γ̂(kSteadyStart) − 1| at constant current
    double          load_before = 0.0;          // τ̂_L averaged over the second before the load step
    double          load_after = 0.0;           // and over the second before the constant current
    double          forecast_worst_sigma = 0.0; // the forecast's error at its end, in its own σ, the worse of θ and ω
    bool            filters_ran = true;
    bool            filter_untouched = false; // the running filter as it was after the forecast
    Forecast<float> fc{};
    constexpr int   forecast_tick = static_cast<int>((kForecastTime / kTs) + 0.5);

    // The spin, past 1e4 rad: θ̂ re-based by whole turns, against the truth in the same frame
    std::uint32_t origin = 0;           // the encoder's origin, which rebase_turns moves
    std::uint32_t origin_cold = 0;      // the second filter's
    int           rebases = 0;          // how often rebase_turns moved the origin
    double        theta_hat_most = 0.0; // the largest |θ̂| after a tick
    double        theta_err_spin = 0.0; // the largest |θ̂ − θ| before a tick, from 1 s into the spin [counts]
    double        j_err_spin = 0.0;     // the largest |Ĵ/J − 1| from 1 s into the spin
    double        J_end = 0.0;          // Ĵ at kEnd
    double        J_cold = 0.0;         // the second filter's Ĵ there
    Trace         trace{};

    for (int k = 0; k < n; ++k) {
        const double t = static_cast<double>(k) * kTs;
        const double J = true_inertia(t);
        const double i_cmd = current_command(t);
        const double s = kt_scale(winding_temperature(t));

        // θ̂, predicted to this sample, against the truth in its frame: the counts off the origin
        const auto count = static_cast<std::uint32_t>(static_cast<std::int64_t>(damp::floor((x[0] / kEncoderLsb) + 0.5)));
        if (t >= kEnd + 1.0) {
            const double theta_counts = (x[0] / kEncoderLsb) - static_cast<double>(static_cast<std::int32_t>(origin));
            theta_err_spin = damp::max(theta_err_spin, damp::abs((static_cast<double>(ekf.state()[kTheta]) / kEncoderLsb) - theta_counts));
        }

        // The encoder's count; the tick of both filters
        const std::uint32_t origin_before = origin;
        tick(ekf, origin, count, static_cast<float>(i_cmd), static_cast<float>(s));
        tick(ekf_cold, origin_cold, count, static_cast<float>(i_cmd), 1.0f);
        rebases += origin != origin_before ? 1 : 0;
        theta_hat_most = damp::max(theta_hat_most, damp::abs(static_cast<double>(ekf.state()[kTheta])));
        if (k == n_end - 1) {
            J_end = static_cast<double>(inertia(ekf));
            J_cold = static_cast<double>(inertia(ekf_cold));
        }
        filters_ran = filters_ran && ekf.valid() && ekf_cold.valid() && ekf.last_status() == UpdateStatus::ok;

        // The forecast: the state kForecastTicks ahead under the current applied now, from the
        // estimate this tick predicted, and checked against the truth when it gets there
        if (k == forecast_tick) {
            const auto before = ekf.state();
            // the filter has already predicted to the next sample: the forecast takes one tick less
            fc = forecast<kForecastTicks - 1>(ekf, ColVec{static_cast<float>(i_cmd), static_cast<float>(s)});
            filter_untouched = ekf.state()[kGamma] == before[kGamma] && ekf.state()[kTheta] == before[kTheta];
        }
        if (k == forecast_tick + kForecastTicks) {
            const double sigma_theta = damp::sqrt(static_cast<double>(fc.P(kTheta, kTheta)));
            const double sigma_omega = damp::sqrt(static_cast<double>(fc.P(kOmega, kOmega)));
            const double e_theta = static_cast<double>(fc.x[kTheta]) - x[0];
            const double e_omega = static_cast<double>(fc.x[kOmega]) - x[1];
            forecast_worst_sigma = damp::max(damp::abs(e_theta) / sigma_theta, damp::abs(e_omega) / sigma_omega);
            fmt::print("Forecast from {:.1f} s, {} ms ahead: θ off by {:+.1e} rad (1σ {:.1e}), ω by {:+.1e} rad/s (1σ {:.1e}); the running filter {}\n\n", kForecastTime, kForecastTicks, e_theta, sigma_theta, e_omega, sigma_omega, filter_untouched ? "untouched" : "CHANGED");
        }

        // The claims, on the estimate after this tick
        const double J_hat = static_cast<double>(inertia(ekf));
        const double j_err = damp::abs((J_hat / J) - 1.0);
        const double gamma_hat = static_cast<double>(ekf.state()[kGamma]);
        if (t >= 3.0 && t < kLoadTime) {
            j_err_before_load = damp::max(j_err_before_load, j_err);
        }
        if (t >= kLoadTime + 1.0 && t < kSteadyStart) {
            j_err_after_load = damp::max(j_err_after_load, j_err);
        }
        if (t >= kPayloadTime && t < kEnd && j_err > 0.05) {
            payload_settle = t + kTs - kPayloadTime;
        }
        if (t >= kPayloadTime + 1.0 && t < kEnd) {
            j_err_payload = damp::max(j_err_payload, j_err);
        }
        if (t >= kEnd + 1.0) {
            j_err_spin = damp::max(j_err_spin, j_err);
        }
        if (k == static_cast<int>((kSteadyStart / kTs) + 0.5)) {
            gamma_steady_start = gamma_hat;
        }
        if (t > kSteadyStart && t < kSteadyEnd) {
            gamma_drift = damp::max(gamma_drift, damp::abs((gamma_hat / gamma_steady_start) - 1.0));
        }
        if (t >= kLoadTime - 1.0 && t < kLoadTime) {
            load_before += static_cast<double>(load_torque(ekf)) * kTs;
        }
        if (t >= kSteadyStart - 1.0 && t < kSteadyStart) {
            load_after += static_cast<double>(load_torque(ekf)) * kTs;
        }

        if (k % kPlotEvery == 0) {
            trace.t.push_back(t);
            trace.J.push_back(J);
            trace.J_hat.push_back(J_hat);
            trace.J_cold.push_back(static_cast<double>(inertia(ekf_cold)));
            trace.load.push_back((t >= kLoadTime ? kLoadTorque : 0.0) + friction(x[1]));
            trace.load_hat.push_back(static_cast<double>(load_torque(ekf)));
            trace.theta_hat.push_back(static_cast<double>(ekf.state()[kTheta]));
        }

        // The joint over the period, with the current the loop applies: the command and its noise
        const double i_q = i_cmd + rng.normal(kCurrentNoise);
        const Joint  joint{.J = J, .torque = (kKt * s * i_q) - (t >= kLoadTime ? kLoadTorque : 0.0)};
        for (int m = 0; m < substeps; ++m) {
            x = rk4.evolve(joint, x, t, h).x;
        }
    }

    const double cold_err = damp::abs((J_cold / kJPayload) - 1.0);
    const double load_step = load_after - load_before;

    fmt::print("Ĵ off by at most {:.1f} % from 3 s to the load step, {:.1f} % from 1 s after it to the constant current\n", 100.0 * j_err_before_load, 100.0 * j_err_after_load);
    fmt::print("The load step: τ̂_L {:+.4f} N·m before, {:+.4f} after, a step of {:.4f} (truth {:.4f})\n", load_before, load_after, load_step, kLoadTorque);
    fmt::print("At constant current, from {:.0f} s to {:.0f} s: γ̂ moves by at most {:.2f} %\n", kSteadyStart, kSteadyEnd, 100.0 * gamma_drift);
    fmt::print("With the payload: Ĵ within 5 % of J {:.2f} s after it, off by at most {:.1f} % from {:.0f} s on; at the end {:.3e} kg·m² (truth {:.1e})\n", payload_settle, 100.0 * j_err_payload, kPayloadTime + 1.0, J_end, kJPayload);
    fmt::print("Told K_t holds at its nameplate, the same filter ends at {:.3e} kg·m², {:.1f} % off (the winding at {:.0f} °C: s = {:.3f})\n", J_cold, 100.0 * cold_err, winding_temperature(kEnd), kt_scale(winding_temperature(kEnd)));
    fmt::print("The spin, from {:.0f} s to {:.0f} s: {:.3g} rad in all, θ̂ re-based {} times and never past {:.0f} rad; θ̂ off by at most {:.2f} counts, Ĵ by at most {:.1f} %\n", kEnd, kSpinEnd, x[0], rebases, theta_hat_most, theta_err_spin, 100.0 * j_err_spin);

    fmt::print("\n");
    write_plot(trace);

    // The bands (joint_inertia_derivation.md, "What the SIL checks"):
    // - Ĵ within 5 % of J once the square wave has run 3 s, and through the load step: about 2 % on
    //   this seed. It follows the payload's 50 % more inertia in under half a second, and is within
    //   5 % from 1 s after it on.
    // - At constant current γ is not observable, and γ̂ must hold: within 2 % over the 4 s.
    // - The load step's τ̂_L within 10 % of the step.
    // - The forecast's error within 3σ of its own covariance, and the running filter untouched.
    // - The scenario has to test the input s: the filter without it ends more than 4 % off.
    // - The spin passes 1e4 rad, θ̂ stays within half a turn past kRebaseAngle, the prediction
    //   within 2 counts of the angle, and Ĵ within 5 % of J.
    bool ok = true;
    if (!filters_ran) {
        fmt::print("FAIL: a filter stopped running or refused a reading\n");
        ok = false;
    }
    if (j_err_before_load > 0.05 || j_err_after_load > 0.05) {
        fmt::print("FAIL: Ĵ leaves 5 % of J before the constant current\n");
        ok = false;
    }
    if (gamma_drift > 0.02) {
        fmt::print("FAIL: γ̂ drifts more than 2 % at constant current\n");
        ok = false;
    }
    if (j_err_payload > 0.05) {
        fmt::print("FAIL: Ĵ is not within 5 % of J from 1 s after the payload on\n");
        ok = false;
    }
    if (damp::abs(load_step - kLoadTorque) > 0.1 * kLoadTorque) {
        fmt::print("FAIL: the load step's estimate is not within 10 % of the step\n");
        ok = false;
    }
    if (forecast_worst_sigma > 3.0 || !filter_untouched) {
        fmt::print("FAIL: the forecast's error exceeds 3σ of its covariance, or the running filter changed\n");
        ok = false;
    }
    if (x[0] < 1e4 || rebases == 0 || theta_hat_most > kRebaseAngle + kPi) {
        fmt::print("FAIL: the spin does not pass 1e4 rad, or θ̂ is not re-based\n");
        ok = false;
    }
    if (theta_err_spin > 2.0 || j_err_spin > 0.05) {
        fmt::print("FAIL: through the spin, θ̂ leaves 2 counts of the angle or Ĵ leaves 5 % of J\n");
        ok = false;
    }
    if (cold_err < 0.04) {
        fmt::print("FAIL: the filter without K_t's temperature ends within 4 %, so the scenario does not test the input\n");
        ok = false;
    }
    return ok ? 0 : 1;
}

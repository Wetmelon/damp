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
 * temperature, shows what the input s buys.
 * Host only. Flashable path: joint_inertia_sketch.cpp + joint_inertia_estimator.hpp.
 */

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "joint_inertia_estimator.hpp"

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
constexpr double kEnd = 20.0;
constexpr double kForecastTime = 4.0; // a square wave's edge: the current holds for the next 100 ms
constexpr int    kForecastTicks = 25;

// The square wave's amplitude and frequency, the current that holds the load, and the constant one
constexpr double kSquareAmplitude = 0.4; // [A]
constexpr double kSquareHz = 5.0;
constexpr double kHoldCurrent = 0.1;   // [A]
constexpr double kSteadyCurrent = 0.2; // [A]

[[nodiscard]] double current_command(double t) {
    if (t >= kSteadyStart && t < kSteadyEnd) {
        return kSteadyCurrent;
    }
    const double centre = t >= kHoldLoadTime ? kHoldCurrent : 0.0;
    const bool   high = damp::fmod(t * 2.0 * kSquareHz, 2.0) < 1.0;
    return centre + (high ? kSquareAmplitude : -kSquareAmplitude);
}

[[nodiscard]] double winding_temperature(double t) {
    return 25.0 + (60.0 * t / kEnd); // [°C], a hard duty cycle
}

[[nodiscard]] double true_inertia(double t) { return t >= kPayloadTime ? kJPayload : kJLoaded; }

// The joint, x = (θ, ω): J ω̇ = K_t(T) i_q − b ω − τ_c ω/√(ω² + ω_s²) − τ_L
struct Joint {
    double                  J{};
    double                  torque{}; // K_t(T) i_q − τ_L, held over the period [N·m]
    [[nodiscard]] ColVec<2> operator()(double /*t*/, const ColVec<2>& x) const {
        const double friction = (kViscous * x[1]) + (kCoulomb * x[1] / damp::sqrt((x[1] * x[1]) + (kStribeck * kStribeck)));
        return ColVec{x[1], (torque - friction) / J};
    }
};

// The same tick as the sketch's loop(): the reading, the bound on γ, and the prediction
template<typename Filter>
void tick(Filter& filter, float angle, float i_q, float s) {
    filter.update(Encoder<float>{}, ColVec{angle}, static_cast<float>(kAngleVariance));
    hold_gamma_bounds(filter);
    filter.predict(ColVec{i_q, s});
}

} // namespace

// The same filter as the sketch's
static constinit ExtendedKalmanFilter ekf{JointModel<float>{}, static_cast<float>(kTs), {.Q = kQc.as<float>()}, kX0.as<float>(), kP0.as<float>()};
// The same filter, told K_t holds at its nameplate (s = 1 always)
static constinit ExtendedKalmanFilter ekf_cold{JointModel<float>{}, static_cast<float>(kTs), {.Q = kQc.as<float>()}, kX0.as<float>(), kP0.as<float>()};

int main() {
    constexpr int    n = static_cast<int>((kEnd / kTs) + 0.5);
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

    for (int k = 0; k < n; ++k) {
        const double t = static_cast<double>(k) * kTs;
        const double J = true_inertia(t);
        const double i_cmd = current_command(t);
        const double s = kt_scale(winding_temperature(t));

        // The encoder's counts, as the angle; the tick of both filters
        const auto angle = static_cast<float>(sim::quantize(x[0], kEncoderLsb, -1e6, 1e6));
        tick(ekf, angle, static_cast<float>(i_cmd), static_cast<float>(s));
        tick(ekf_cold, angle, static_cast<float>(i_cmd), 1.0f);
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
        if (t >= kPayloadTime && j_err > 0.05) {
            payload_settle = t + kTs - kPayloadTime;
        }
        if (t >= kPayloadTime + 1.0) {
            j_err_payload = damp::max(j_err_payload, j_err);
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

        // The joint over the period, with the current the loop applies: the command and its noise
        const double i_q = i_cmd + rng.normal(kCurrentNoise);
        const Joint  joint{.J = J, .torque = (kKt * s * i_q) - (t >= kLoadTime ? kLoadTorque : 0.0)};
        for (int m = 0; m < substeps; ++m) {
            x = rk4.evolve(joint, x, t, h).x;
        }
    }

    const double J_end = static_cast<double>(inertia(ekf));
    const double J_cold = static_cast<double>(inertia(ekf_cold));
    const double cold_err = damp::abs((J_cold / kJPayload) - 1.0);
    const double load_step = load_after - load_before;

    fmt::print("Ĵ off by at most {:.1f} % from 3 s to the load step, {:.1f} % from 1 s after it to the constant current\n", 100.0 * j_err_before_load, 100.0 * j_err_after_load);
    fmt::print("The load step: τ̂_L {:+.4f} N·m before, {:+.4f} after, a step of {:.4f} (truth {:.4f})\n", load_before, load_after, load_step, kLoadTorque);
    fmt::print("At constant current, from {:.0f} s to {:.0f} s: γ̂ moves by at most {:.2f} %\n", kSteadyStart, kSteadyEnd, 100.0 * gamma_drift);
    fmt::print("With the payload: Ĵ within 5 % of J {:.2f} s after it, off by at most {:.1f} % from {:.0f} s on; at the end {:.3e} kg·m² (truth {:.1e})\n", payload_settle, 100.0 * j_err_payload, kPayloadTime + 1.0, J_end, kJPayload);
    fmt::print("Told K_t holds at its nameplate, the same filter ends at {:.3e} kg·m², {:.1f} % off (the winding at {:.0f} °C: s = {:.3f})\n", J_cold, 100.0 * cold_err, winding_temperature(kEnd), kt_scale(winding_temperature(kEnd)));

    // The bands (joint_inertia_derivation.md, "What the SIL checks"):
    // - Ĵ within 5 % of J once the square wave has run 3 s, and through the load step: about 2 % on
    //   this seed. It follows the payload's 50 % more inertia in under half a second, and is within
    //   5 % from 1 s after it on.
    // - At constant current γ is not observable, and γ̂ must hold: within 2 % over the 4 s.
    // - The load step's τ̂_L within 10 % of the step.
    // - The forecast's error within 3σ of its own covariance, and the running filter untouched.
    // - The scenario has to test the input s: the filter without it ends more than 4 % off.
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
    if (cold_err < 0.04) {
        fmt::print("FAIL: the filter without K_t's temperature ends within 4 %, so the scenario does not test the input\n");
        ok = false;
    }
    return ok ? 0 : 1;
}

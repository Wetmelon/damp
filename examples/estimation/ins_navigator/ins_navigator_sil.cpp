// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file ins_navigator_sil.cpp
 * @brief 15-state INS navigator — host SIL: a vehicle with a biased IMU, under the sketch's navigator
 *
 * The vehicle accelerates east, turns left and drives on for a minute. Its IMU reads the motion
 * with a bias on each sensor and white noise at the design's densities; GPS and a dual-antenna
 * heading fix it at 2 Hz, with noise at their 1σ. The sketch's navigator, InsNavigator in float,
 * runs the same calls at kTs; beside it the same IMU is mechanized open loop, with no fixes.
 * The SIL checks the navigator's position and heading against the truth, and animates the paths.
 * Host only. Flashable path: ins_navigator_sketch.cpp + ins_navigator_estimator.hpp.
 *
 * Open plots/estimation/ins_navigator_3d.html → Play.
 */

#include <array>
#include <cstddef>
#include <random>
#include <vector>

#include "animate_3d.hpp"
#include "damp/control.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "ins_navigator_estimator.hpp"

using namespace damp;
using namespace damp::examples_ins_navigator;
using namespace damp::examples_plot3d;

namespace {

// The vehicle's acceleration in ENU [m/s²]: 1.2 east for 3 s, then it drives on at 3.6 m/s
[[nodiscard]] Vec3<double> nav_acceleration(double t) {
    return (t < 3.0) ? Vec3{1.2, 0.0, 0.0} : Vec3{0.0, 0.0, 0.0};
}

// The vehicle's body rate [rad/s]: a left turn about up from 4 s to 7 s, 1.05 rad
[[nodiscard]] Vec3<double> body_rate(double t) {
    return (t >= 4.0 && t < 7.0) ? Vec3{0.0, 0.0, 0.35} : Vec3{0.0, 0.0, 0.0};
}

void append(Polyline3& path, const Vec3<double>& p) {
    path.x.push_back(p[0]);
    path.y.push_back(p[1]);
    path.z.push_back(p[2]);
}

} // namespace

// The same navigator as the sketch: the design's INS in float
static constinit InsNavigator nav{kIns.as<float>(), kFrame};

int main() {
    constexpr double t_end = 60.0;
    constexpr double t_settled = 30.0; // the checks read the last 30 s, the navigator settled
    constexpr int    n = static_cast<int>((t_end / kTs) + 0.5);
    constexpr int    fix_every = 50;   // GPS and heading at 2 Hz
    constexpr int    frame_every = 10; // animate at 10 frames a second

    fmt::print("===== InsNavigator: GPS and heading at 2 Hz on a biased IMU (host SIL) =====\n\n");
    fmt::print("{:.0f} Hz IMU, gyro {:.4f} rad/s/√Hz, accelerometer {:.3f} m/s²/√Hz; GPS {:.1f} m, heading {:.2f} rad (1σ)\n", 1.0 / kTs, kGyroDensity, kAccelDensity, kPositionStd, kHeadingStd);

    // The sensors' biases, within the design's priors (0.01 rad/s, 0.1 m/s²). The navigator starts
    // where the vehicle does, at rest at the origin facing east, and knows no bias.
    const Vec3<double> gyro_bias{0.003, -0.002, 0.005};
    const Vec3<double> accel_bias{0.05, 0.0, 0.0};

    // White noise at the design's numbers: the IMU's one-sided densities over the band a sample at kTs
    // holds, 1/(2 kTs), and each fix's 1σ
    std::mt19937                     rng{2026};
    std::normal_distribution<double> unit{0.0, 1.0};
    const auto                       white = [&](double sigma) { return Vec3{sigma * unit(rng), sigma * unit(rng), sigma * unit(rng)}; };
    const double                     gyro_std = damp::sqrt(damp::reading_variance(kGyroDensity, 0.5 / kTs));
    const double                     accel_std = damp::sqrt(damp::reading_variance(kAccelDensity, 0.5 / kTs));
    const Vec3<double>               g_n = gravity_nav(kFrame);
    const float                      heading_variance = static_cast<float>(kHeadingStd * kHeadingStd);

    InsState<double> truth{};    // the vehicle
    InsState<double> free_run{}; // the same IMU mechanized open loop, with no fixes

    double error_sq = 0.0; // the navigator's squared position errors, every tick of the last 30 s
    int    error_count = 0;
    double error_max = 0.0; // its largest position error over the last 30 s [m]
    double fix_sq = 0.0;    // the GPS fixes' squared errors over the last 30 s
    int    fix_count = 0;
    double heading_max = 0.0; // the navigator's largest heading error over the last 30 s [rad]
    double free_max = 0.0;    // the open-loop mechanization's largest position error [m]

    Polyline3                             path_truth;
    Polyline3                             path_free;
    Polyline3                             path_nav;
    std::vector<std::array<Polyline3, 3>> moving; // per frame: the vehicle's body axes
    std::vector<double>                   times;

    for (int k = 0; k <= n; ++k) {
        const double t = static_cast<double>(k) * kTs;
        if (k > 0) {
            // The vehicle over the last period, exactly: a constant acceleration and a constant rate
            const Vec3<double>       a_n = nav_acceleration(t - kTs);
            const Vec3<double>       w = body_rate(t - kTs);
            const Quaternion<double> q_start = truth.q;
            truth.p = truth.p + (truth.v * kTs) + (a_n * (0.5 * kTs * kTs));
            truth.v = truth.v + (a_n * kTs);
            truth.q = truth.q * Quaternion<double>::from_axis_angle(w, w.norm() * kTs).value_or(Quaternion<double>::identity());

            // What the IMU reads over that period, in the body frame: the rate, and the specific
            // force a_n - g_n (the vehicle stays level and turns about up, so the attitude at the
            // start of the period holds the specific force over it)
            const ImuSample<double> imu{
                .gyro = w + gyro_bias + white(gyro_std),
                .accel = q_start.conjugate().rotate(a_n - g_n) + accel_bias + white(accel_std),
            };

            // The flashable tick: the IMU every period, the fixes when they arrive
            nav.predict(ImuSample<float>{.gyro = imu.gyro.as<float>(), .accel = imu.accel.as<float>()}, static_cast<float>(kTs));
            if (k % fix_every == 0) {
                const Vec3<double> gps = truth.p + white(kPositionStd);
                const double       heading = ins_heading(truth, kFrame) + (kHeadingStd * unit(rng));
                (void)nav.update_position(gps.as<float>());
                (void)nav.update_heading(static_cast<float>(heading), heading_variance);
                if (t >= t_settled) {
                    const double fix_error = (gps - truth.p).norm();
                    fix_sq += fix_error * fix_error;
                    ++fix_count;
                }
            }
            free_run = mechanize_step(free_run, imu, kTs, kFrame);
        }

        const Vec3<double> p_nav = nav.state().p.as<double>();
        const double       error = (p_nav - truth.p).norm();
        if (t >= t_settled) {
            error_sq += error * error;
            ++error_count;
            error_max = damp::max(error_max, error);
            heading_max = damp::max(heading_max, damp::abs(damp::wrap_pi(static_cast<double>(nav.heading()) - ins_heading(truth, kFrame))));
        }
        free_max = damp::max(free_max, (free_run.p - truth.p).norm());

        if (k % frame_every == 0) {
            append(path_truth, truth.p);
            append(path_free, free_run.p);
            append(path_nav, p_nav);
            const auto axes = body_axes_at(truth.q, truth.p, 10.0);
            moving.push_back({axes[0], axes[1], axes[2]});
            times.push_back(t);
        }
    }

    const double error_rms = damp::sqrt(error_sq / static_cast<double>(error_count));
    const double fix_rms = damp::sqrt(fix_sq / static_cast<double>(fix_count));
    fmt::print("Over the last 30 s: position error {:.2f} m rms, {:.2f} m at most (the GPS fixes': {:.2f} m rms); heading error {:.4f} rad at most\n", error_rms, error_max, fix_rms, heading_max);
    const Vec3<double> b_g = nav.state().b_g.as<double>();
    const double       bias_error = (b_g - gyro_bias).norm();
    const auto&        P = nav.filter().covariance();
    const double       bias_sigma = damp::sqrt(static_cast<double>(P(ins_err::dbg, ins_err::dbg) + P(ins_err::dbg + 1, ins_err::dbg + 1) + P(ins_err::dbg + 2, ins_err::dbg + 2)));
    fmt::print("Gyro bias: true ({:.4f}, {:.4f}, {:.4f}), estimated ({:.4f}, {:.4f}, {:.4f}) rad/s, error {:.4f} (the navigator's 1σ: {:.4f})\n", gyro_bias[0], gyro_bias[1], gyro_bias[2], b_g[0], b_g[1], b_g[2], bias_error, bias_sigma);
    fmt::print("The IMU alone, mechanized open loop: {:.0f} m from the truth at most\n", free_max);

    // The animation: the three paths drawn whole, the vehicle's axes and the two markers moving
    double xmin = 0.0;
    double xmax = 0.0;
    double ymin = 0.0;
    double ymax = 0.0;
    for (const Polyline3* path : {&path_truth, &path_nav}) {
        for (std::size_t i = 0; i < path->x.size(); ++i) {
            xmin = damp::min(xmin, path->x[i]);
            xmax = damp::max(xmax, path->x[i]);
            ymin = damp::min(ymin, path->y[i]);
            ymax = damp::max(ymax, path->y[i]);
        }
    }
    const Polyline3                     ground = ground_rect(xmin, xmax, ymin, ymax);
    const SceneBox                      box = fit_scene_box(xmin, xmax, ymin, ymax, -5.0, 5.0);
    std::vector<std::vector<Polyline3>> frames;
    for (std::size_t f = 0; f < times.size(); ++f) {
        frames.push_back({
            ground,
            path_truth,
            path_free,
            path_nav,
            moving[f][0],
            moving[f][1],
            moving[f][2],
            Polyline3{{path_truth.x[f]}, {path_truth.y[f]}, {path_truth.z[f]}},
            Polyline3{{path_nav.x[f]}, {path_nav.y[f]}, {path_nav.z[f]}},
        });
    }
    const std::vector<TraceStyle> styles = {
        {.name = "ground", .color = "#555555", .mode = "lines", .line_width = 2, .dash = "solid", .static_geometry = true},
        {.name = "path (truth)", .color = "#2ca02c", .mode = "lines", .line_width = 5, .dash = "solid", .static_geometry = true},
        {.name = "path (the IMU alone)", .color = "#ff7f0e", .mode = "lines", .line_width = 5, .dash = "dot", .static_geometry = true},
        {.name = "path (InsNavigator, GPS + heading)", .color = "#17becf", .mode = "lines", .line_width = 5, .dash = "solid", .static_geometry = true},
        {.name = "body x", .color = "#d62728", .mode = "lines", .line_width = 6, .dash = "solid"},
        {.name = "body y", .color = "#2ca02c", .mode = "lines", .line_width = 6, .dash = "solid"},
        {.name = "body z", .color = "#1f77b4", .mode = "lines", .line_width = 6, .dash = "solid"},
        {.name = "vehicle (truth)", .color = "#ffffff", .mode = "markers", .line_width = 2, .marker_size = 7, .dash = "solid"},
        {.name = "vehicle (navigator)", .color = "#17becf", .mode = "markers", .line_width = 2, .marker_size = 6, .dash = "solid"},
    };
    write_animated_scatter3d(
        "plots/estimation/ins_navigator_3d.html",
        styles,
        frames,
        times,
        frame_every * kTs,
        "InsNavigator — truth (green), the IMU alone (orange), GPS + heading at 2 Hz (cyan)",
        box
    );
    fmt::print("\nAnimation written to plots/estimation/ins_navigator_3d.html\n");

    // The bands, from what the design promises (ins_navigator_derivation.md, "What the SIL checks"):
    // - Fusion beats the fix: between fixes the IMU carries the position, so the navigator
    //   averages many fixes, and its rms error over the last 30 s is below the fixes' own
    //   (√3 · 1 m over three axes).
    // - No divergence between fixes: the error stays under 5 m, about 3 fixes' rms.
    // - The heading fixes' 1σ is 0.02 rad, and the gyro carries the heading between them: within
    //   0.06 rad (3σ of one fix).
    // - The heading fixes, and the position through the tilt, show the gyro's bias: its error
    //   ends under 0.003 rad/s, about 3σ of the navigator's own, half the bias.
    // - The scenario has to test the navigator: the IMU alone drifts by more than half of
    //   ½|b_a|t², 90 m from the accelerometer's bias alone over the minute.
    bool ok = true;
    if (bias_error > 0.003) {
        fmt::print("FAIL: the navigator's gyro bias ends more than 0.003 rad/s from the bias\n");
        ok = false;
    }
    if (error_rms >= fix_rms) {
        fmt::print("FAIL: the navigator's position error over the last 30 s is no better than the GPS fixes'\n");
        ok = false;
    }
    if (error_max > 5.0) {
        fmt::print("FAIL: the navigator's position error exceeds 5 m over the last 30 s\n");
        ok = false;
    }
    if (heading_max > 0.06) {
        fmt::print("FAIL: the navigator's heading error exceeds 0.06 rad over the last 30 s\n");
        ok = false;
    }
    if (free_max < 0.25 * accel_bias.norm() * t_end * t_end) {
        fmt::print("FAIL: the IMU alone drifts less than half of ½|b_a|t², so its biases do not test the navigator\n");
        ok = false;
    }
    return ok ? 0 : 1;
}

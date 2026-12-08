// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file eskf_sil.cpp
 * @brief MARG attitude ESKF — host SIL: a rotating body with a gyro bias, under the sketch's filter
 *
 * The body turns about each of its axes in turn and then rests; its gyro reads the rate plus a
 * constant bias, and the three sensors carry white noise at the design's 1σ. The sketch's filter,
 * ESKFOrientationFilter in float, starts level at the identity while the body starts 0.64 rad away,
 * and ticks at kTs. The SIL checks that the attitude converges and that the filter finds the bias,
 * and animates the truth, the filter and the gyro integrated alone.
 * Host only. Flashable path: eskf_sketch.cpp + eskf_estimator.hpp.
 *
 * Open plots/estimation/eskf_3d.html → Play.
 */

#include <random>
#include <vector>

#include "animate_3d.hpp"
#include "damp/control.hpp"
#include "eskf_estimator.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_eskf;
using namespace damp::examples_plot3d;

namespace {

// The body's rate [rad/s]: a turn about body z, then y, then x, then at rest
[[nodiscard]] Vec3<double> body_rate(double t) {
    if (t < 3.0) {
        return Vec3{0.0, 0.0, 0.6};
    }
    if (t < 6.0) {
        return Vec3{0.0, 0.5, 0.0};
    }
    if (t < 9.0) {
        return Vec3{0.4, 0.0, 0.0};
    }
    return Vec3{0.0, 0.0, 0.0};
}

// The angle of the rotation that takes a to b [rad]
[[nodiscard]] double angle_between(const Quaternion<double>& a, const Quaternion<double>& b) {
    return 2.0 * damp::acos(damp::min(damp::abs((a.conjugate() * b).w()), 1.0));
}

} // namespace

// The same filter as the sketch: the design's ESKF in float
static constinit ESKFOrientationFilter filt{kDesign.as<float>()};

int main() {
    constexpr double t_end = 30.0;
    constexpr int    n = static_cast<int>((t_end / kTs) + 0.5);
    constexpr int    frame_every = 4; // animate at 25 frames a second

    fmt::print("===== MARG attitude ESKF (host SIL) =====\n\n");
    fmt::print("{:.0f} Hz, gyro {:.4f} rad/s/√Hz, accelerometer {:.2f} m/s², magnetometer {:.1f} µT (1σ)\n", 1.0 / kTs, kGyroDensity, kAccelStd, kMagStd);

    // The body at power-up: yawed 0.5 rad, pitched -0.2 rad, rolled 0.3 rad; the filter starts at
    // the identity. The gyro's turn-on bias, within the design's 1σ of 0.05 rad/s on each axis.
    const Vec3<double> gyro_bias{0.02, -0.03, 0.05};
    Quaternion<double> q = Quaternion<double>::from_euler(EulerZYX<double>{0.5, -0.2, 0.3});
    Quaternion<double> q_gyro = q; // the gyro integrated alone, from the true attitude

    // White noise at the design's 1σ: the gyro's one-sided density over the band a sample at kTs holds,
    // 1/(2 kTs), and each reading's σ
    std::mt19937                     rng{2026};
    std::normal_distribution<double> unit{0.0, 1.0};
    const auto                       white = [&](double sigma) { return Vec3{sigma * unit(rng), sigma * unit(rng), sigma * unit(rng)}; };
    const double                     gyro_std = damp::sqrt(damp::reading_variance(kGyroDensity, 0.5 / kTs));

    const Vec3<float> gravity = gravity_nav<float>(NavFrame::ENU);
    const Vec3<float> field = kField.as<float>();

    const double                        initial_error = angle_between(q, Quaternion<double>{filt.orientation()});
    double                              error_after_1s = 0.0; // the largest attitude error from 1 s on
    double                              error_at_rest = 0.0;  // the largest attitude error over the last 10 s, at rest
    std::vector<double>                 times;
    std::vector<std::vector<Polyline3>> frames;
    const auto                          world = world_axes(0.55);

    for (int k = 0; k <= n; ++k) {
        const double t = static_cast<double>(k) * kTs;
        if (k > 0) {
            // The truth over the last period, exactly: a constant rate turns the body by ω·kTs
            const Vec3<double> w = body_rate(t - kTs);
            q = q * Quaternion<double>::from_axis_angle(w, w.norm() * kTs).value_or(Quaternion<double>::identity());

            // What the sensors read, in the body frame
            const Vec3<double> gyro = w + gyro_bias + white(gyro_std);
            const Vec3<double> accel = specific_force_at_rest(q, NavFrame::ENU) + white(kAccelStd);
            const Vec3<double> mag = q.conjugate().rotate(kField) + white(kMagStd);

            // The flashable tick
            filt.step(accel.as<float>(), gyro.as<float>(), mag.as<float>(), static_cast<float>(kTs), gravity, field);
            q_gyro = q_gyro.integrate_body_rates(gyro, kTs);
        }

        const Quaternion<double> q_est{filt.orientation()};
        const double             error = angle_between(q, q_est);
        if (t >= 1.0) {
            error_after_1s = damp::max(error_after_1s, error);
        }
        if (t >= t_end - 10.0) {
            error_at_rest = damp::max(error_at_rest, error);
        }

        if (k % frame_every == 0) {
            const auto truth_axes = body_axes_at(q, Vec3<double>{}, 0.45);
            const auto est_axes = body_axes_at(q_est, Vec3<double>{}, 0.42);
            const auto gyro_axes = body_axes_at(q_gyro, Vec3<double>{}, 0.39);
            times.push_back(t);
            frames.push_back({
                world[0],
                world[1],
                world[2],
                truth_axes[0],
                truth_axes[1],
                truth_axes[2],
                est_axes[0],
                est_axes[1],
                est_axes[2],
                gyro_axes[0],
                gyro_axes[1],
                gyro_axes[2],
            });
        }
    }

    const Vec3<double> bias_est = filt.gyro_bias().as<double>();
    const double       bias_error = (bias_est - gyro_bias).norm();
    const double       gyro_drift = angle_between(q, q_gyro);
    const auto&        P = filt.covariance();
    const double       att_sigma = damp::sqrt(static_cast<double>(P(0, 0) + P(1, 1) + P(2, 2)));
    const double       bias_sigma = damp::sqrt(static_cast<double>(P(3, 3) + P(4, 4) + P(5, 5)));

    fmt::print("Attitude error: {:.3f} rad at the start, {:.4f} at most from 1 s on, {:.4f} at most over the last 10 s at rest (the filter's 1σ: {:.4f})\n", initial_error, error_after_1s, error_at_rest, att_sigma);
    fmt::print("Gyro bias: true ({:.4f}, {:.4f}, {:.4f}), estimated ({:.4f}, {:.4f}, {:.4f}) rad/s, error {:.4f} (filter's 1σ {:.4f})\n", gyro_bias[0], gyro_bias[1], gyro_bias[2], bias_est[0], bias_est[1], bias_est[2], bias_error, bias_sigma);
    fmt::print("The gyro integrated alone drifts {:.3f} rad in {:.0f} s (|b_g|·t = {:.3f} rad)\n", gyro_drift, t_end, gyro_bias.norm() * t_end);

    const std::vector<TraceStyle> styles = {
        {.name = "world x (east)", .color = "#aa4444", .mode = "lines", .line_width = 3, .dash = "longdash", .static_geometry = true},
        {.name = "world y (north)", .color = "#44aa44", .mode = "lines", .line_width = 3, .dash = "longdash", .static_geometry = true},
        {.name = "world z (up)", .color = "#4444aa", .mode = "lines", .line_width = 3, .dash = "longdash", .static_geometry = true},
        {.name = "true body x", .color = "#ff2222", .mode = "lines", .line_width = 8, .dash = "solid"},
        {.name = "true body y", .color = "#22cc22", .mode = "lines", .line_width = 8, .dash = "solid"},
        {.name = "true body z", .color = "#4488ff", .mode = "lines", .line_width = 8, .dash = "solid"},
        {.name = "ESKF body x", .color = "#ff2222", .mode = "lines", .line_width = 5, .dash = "dash"},
        {.name = "ESKF body y", .color = "#22cc22", .mode = "lines", .line_width = 5, .dash = "dash"},
        {.name = "ESKF body z", .color = "#4488ff", .mode = "lines", .line_width = 5, .dash = "dash"},
        {.name = "gyro alone body x", .color = "#ff2222", .mode = "lines", .line_width = 3, .dash = "dot"},
        {.name = "gyro alone body y", .color = "#22cc22", .mode = "lines", .line_width = 3, .dash = "dot"},
        {.name = "gyro alone body z", .color = "#4488ff", .mode = "lines", .line_width = 3, .dash = "dot"},
    };
    SceneBox box;
    box.x = {-0.7, 0.7};
    box.y = {-0.7, 0.7};
    box.z = {-0.7, 0.7};
    box.eye_x = 1.6;
    box.eye_y = 1.4;
    box.eye_z = 1.2;
    write_animated_scatter3d(
        "plots/estimation/eskf_3d.html",
        styles,
        frames,
        times,
        frame_every * kTs,
        "MARG ESKF — true body (solid), the filter from a wrong start (dashed), the biased gyro alone (dotted)",
        box
    );
    fmt::print("\nAnimation written to plots/estimation/eskf_3d.html\n");

    // The bands, from what the design promises (eskf_derivation.md, "What the SIL checks"):
    // - The prior's 1σ (0.5 rad) is far above one reading's (0.03 rad of tilt from the
    //   accelerometer, 0.15 rad of yaw from the field's 20 µT north), so the first readings take
    //   out the 0.64 rad start within 0.2 s. The yaw then carries the bias the filter has not yet
    //   learned, which the magnetometer corrects with a time constant of seconds: under 0.15 rad
    //   from 1 s on, through the turns.
    // - At rest the design's noise holds the attitude to the filter's 1σ, about 0.008 rad, the three
    //   axes together: the largest error over the last 1000 ticks stays under 0.04 rad (5σ).
    // - The bias's 1σ settles near 0.0010 rad/s: its error stays under 0.005 rad/s (5σ), a tenth
    //   of the bias.
    // - The scenario has to test the filter: the gyro alone, from the true start, drifts by at
    //   least half of |b_g|·t (all of it, less what the turns cancel).
    bool ok = true;
    if (error_after_1s > 0.15) {
        fmt::print("FAIL: the attitude error exceeds 0.15 rad after the first second\n");
        ok = false;
    }
    if (error_at_rest > 0.04) {
        fmt::print("FAIL: the attitude error exceeds 0.04 rad at rest, over the last 10 s\n");
        ok = false;
    }
    if (bias_error > 0.005) {
        fmt::print("FAIL: the gyro bias estimate ends more than 0.005 rad/s from the bias\n");
        ok = false;
    }
    if (gyro_drift < 0.5 * gyro_bias.norm() * t_end) {
        fmt::print("FAIL: the gyro integrated alone drifts less than half of |b_g|·t, so the bias does not test the filter\n");
        ok = false;
    }
    return ok ? 0 : 1;
}

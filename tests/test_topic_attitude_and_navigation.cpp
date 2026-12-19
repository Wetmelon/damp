// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Attitude and navigation": tools/gen_site.py shows the
// lines between the markers, and the checks after them hold what its comments say.

#include <algorithm>
#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A 9-axis IMU (a gyroscope, an accelerometer, and a magnetometer) with its axes forward, right, and
// down, so the filter runs in NED, the default: q is body to (north, east, down). An IMU with its axes
// forward, left, and up takes design::ReferenceFrame{NavFrame::ENU} among the options instead.

// A Mahony filter: below Kp = 1 rad/s the accelerometer sets the tilt, above it the gyroscope does,
// and Ki = Kp²/4 learns the gyroscope's bias, critically damped. Each step takes its own dt.
constexpr auto kRes = design::mahony({.Kp = 1.0, .Ki = 0.25});

// On the target, in float: the gains are constants of the type, and a failed design does not compile
constinit Law<kRes, float> attitude;

// At start-up, at rest: the orientation of one reading, so the filter starts at the right heading
// instead of turning there from the identity. Nothing comes back for a reading of 0 or at a magnetic pole.
bool start(const Vec3<float>& accel, const Vec3<float>& mag) {
    const auto q0 = align_orientation(accel, mag); // in NED, as the filter
    if (q0) {
        attitude.set_orientation(*q0);
    }
    return q0.has_value();
}

struct Attitude {
    float roll{};    // [rad]
    float pitch{};   // [rad]
    float heading{}; // [rad], from magnetic north toward east: add the declination for true north
};

// Each IMU sample: accel [m/s²], gyro [rad/s], mag [µT], and dt [s] since the last one
Attitude attitude_tick(const Vec3<float>& accel, const Vec3<float>& gyro, const Vec3<float>& mag, float dt) {
    const Quaternion<float>& q = attitude.step(accel, gyro, mag, dt);
    const auto               e = q.to_euler(); // ZYX: yaw, pitch, and roll
    return {e.roll(), e.pitch(), heading(q)};  // in NED, the heading of the body's x is the ZYX yaw
}
// [end]

} // namespace

TEST_CASE("Topic example: attitude and navigation") {
    static_assert(kRes.success);

    // A vehicle at heading 2 rad, rolled 0.3 rad and pitched −0.2 rad, at rest, then turning in place about
    // the vertical at 0.2 rad/s, read at 100 Hz. Its gyroscope has a bias, and the field dips 66°.
    constexpr double   kDt = 0.01;                 // [s]
    constexpr double   kRate = 0.2;                // [rad/s]
    const Vec3<double> m_nav{20.0, 0.0, 45.0};     // [µT] north and down
    const Vec3<double> bias{0.004, -0.006, 0.005}; // [rad/s]
    const auto         truth = [](double t) { return Quaternion<double>::from_euler(EulerZYX<double>{2.0 + (kRate * t), -0.2, 0.3}); };
    const auto         accel_at = [](const Quaternion<double>& q) { return specific_force_at_rest(q, NavFrame::NED).as<float>(); };
    const auto         mag_at = [&m_nav](const Quaternion<double>& q) { return q.conjugate().rotate(m_nav).as<float>(); };
    // Turning about the vertical of NED, the body's rate is constant: Rᵀ(0, 0, rate)
    const Vec3<float> gyro = (truth(0.0).conjugate().rotate(Vec3<double>{0.0, 0.0, kRate}) + bias).as<float>();

    // At rest: the orientation of one reading, its heading the vehicle's to float precision
    REQUIRE(start(accel_at(truth(0.0)), mag_at(truth(0.0))));
    CHECK(std::abs(wrap_pi(static_cast<double>(heading(attitude.orientation())) - 2.0)) < 1e-4);

    // The same filter started at the identity, for comparison
    Law<kRes, float> cold;

    double   worst = 0.0;      // the heading's error over the run, started from the reading
    double   cold_at_1s = 0.0; // the heading's error a second in, started from the identity
    Attitude a{};
    for (int k = 1; k <= 12000; ++k) { // 120 s
        const auto q = truth(k * kDt);
        a = attitude_tick(accel_at(q), gyro, mag_at(q), static_cast<float>(kDt));
        cold.step(accel_at(q), gyro, mag_at(q), static_cast<float>(kDt));
        const double psi = 2.0 + (kRate * k * kDt);
        worst = std::max(worst, std::abs(wrap_pi(static_cast<double>(a.heading) - psi)));
        if (k == 100) {
            cold_at_1s = std::abs(wrap_pi(static_cast<double>(heading(cold.orientation())) - psi));
        }
    }
    // Started from the reading, the heading stays within 2° while the filter learns the bias.
    // Started from the identity, it is still off by most of its 2 rad a second in.
    CHECK(worst < 0.03);
    CHECK(cold_at_1s > 1.5);

    // Roll and pitch are the vehicle's, the heading lags the turn by one sample at most, and the bias is
    // learned
    CHECK(std::abs(a.roll - 0.3F) < 1e-3F);
    CHECK(std::abs(a.pitch + 0.2F) < 1e-3F);
    CHECK(std::abs(wrap_pi(static_cast<double>(a.heading) - (2.0 + (kRate * 120.0)))) < 1.5 * kRate * kDt);
    for (size_t i = 0; i < 3; ++i) {
        CHECK(std::abs(static_cast<double>(attitude.gyro_bias()[i]) - bias[i]) < 1e-4);
    }

    // In NED, heading(q) of the body's x is the ZYX yaw
    const Quaternion<float>& q = attitude.orientation();
    CHECK(std::abs(wrap_pi(heading(q) - q.to_euler().yaw())) < 1e-5F);
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/cam.hpp"
#include "damp/trajectory/polynomial.hpp"
#include "damp/trajectory/spline.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "moves.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

// One-sided derivative jump at the periodic wrap (last segment end vs first at 0).
template<typename Profile>
double wrap_discontinuity(const Profile& sp, size_t d) {
    const size_t last = Profile::kSegments - 1;
    const double h = static_cast<double>(sp.knots[last + 1] - sp.knots[last]);
    auto         seg_d = [](const auto& c, double tau, size_t der) {
        double sum = 0.0;
        for (size_t j = der; j < c.size(); ++j) {
            double ff = 1.0;
            for (size_t m = 0; m < der; ++m) {
                ff *= static_cast<double>(j - m);
            }
            double tp = 1.0; // τ^(j−der) as a product: GCC 15 -ffast-math folds std::pow(0.0, y) to 0, y = 0 included
            for (size_t m = der; m < j; ++m) {
                tp *= tau;
            }
            sum += static_cast<double>(c[j]) * ff * tp;
        }
        return sum;
    };
    const double left = seg_d(sp.coeffs[last], h, d);
    const double right = seg_d(sp.coeffs[0], 0.0, d);
    return std::abs(left - right);
}

} // namespace

TEST_SUITE("cam") {

    TEST_CASE("periodic cubic: closed and C² across the wrap") {
        // Equal spacing on [0, 1]; first == last position for a closed cam.
        const damp::array<double, 5> m{0.0, 0.25, 0.5, 0.75, 1.0};
        const damp::array<double, 5> s{0.0, 0.4, 0.2, 0.6, 0.0};
        const auto                   sp = design::periodic_spline<3>(m, s);
        REQUIRE(sp.success);

        for (size_t i = 0; i < 5; ++i) {
            CHECK(sp.eval(m[i]).position == doctest::Approx(s[i]).epsilon(1e-9));
        }
        CHECK(wrap_discontinuity(sp, 1) < 1e-8);
        CHECK(wrap_discontinuity(sp, 2) < 1e-7);
    }

    TEST_CASE("periodic rejects open position (first != last)") {
        const damp::array<double, 3> m{0.0, 0.5, 1.0};
        const damp::array<double, 3> s{0.0, 1.0, 0.5}; // not closed
        CHECK_FALSE(design::periodic_spline<3>(m, s).success);
    }

    TEST_CASE("two-point linear cam reproduces gearing") {
        // f(m) = 2 m on [0, 1], closed: s(0)=0, s(1)=0 is NOT linear through cycle.
        // Linear gearing is an open map; use ElectronicGear. For a 2-knot open-style
        // cam on [0,1] with s={0,2}, use clamped cubic (not periodic).
        const damp::array<double, 2> m{0.0, 1.0};
        const damp::array<double, 2> s{0.0, 2.0};
        const auto                   sp = test::cubic_spline(m, s, {.velocity = 2.0}, {.velocity = 2.0}); // v=2 at ends
        REQUIRE(sp.success);
        const auto cam = design::cam_profile(sp);
        REQUIRE(cam.success);

        CamFollower<2, 3, double> f(cam);
        for (double theta = 0.0; theta <= 1.0; theta += 0.1) {
            const auto out = f.follow(theta, 1.0, 0.0);
            CHECK(out.position == doctest::Approx(2.0 * theta).epsilon(1e-9));
            CHECK(out.velocity == doctest::Approx(2.0).epsilon(1e-8)); // q̇ = f' θ̇
        }

        ElectronicGear<double> gear{.ratio = 2.0};
        CHECK(gear.follow(0.3, 1.5, 0.0).position == doctest::Approx(0.6));
        CHECK(gear.follow(0.3, 1.5, 0.0).velocity == doctest::Approx(3.0)); // 2 * 1.5
        CHECK(gear.follow(0.3, 1.5, 0.25).acceleration == doctest::Approx(0.5));
    }

    TEST_CASE("CamFollower chain rule matches finite differences") {
        const damp::array<double, 5> m{0.0, 0.25, 0.5, 0.75, 1.0};
        const damp::array<double, 5> s{0.0, 0.5, 1.0, 0.5, 0.0};
        const auto                   cam = design::cam_profile(design::periodic_spline<3>(m, s));
        REQUIRE(cam.success);
        CamFollower<5, 3, double> f(cam);

        const double theta = 0.37;
        const double md = 1.2;
        const double mdd = -0.4;
        const auto   out = f.follow(theta, md, mdd);

        const double dt = 1e-5;
        const double m_a = theta;
        const double m_b = theta + md * dt + 0.5 * mdd * dt * dt;
        const auto   sa = f.follow(m_a, md, mdd);
        const auto   sb = f.follow(m_b, md + mdd * dt, mdd);
        CHECK(out.position == doctest::Approx(sa.position).epsilon(1e-12));
        CHECK((sb.position - sa.position) / dt == doctest::Approx(out.velocity).epsilon(1e-3));
        CHECK((sb.velocity - sa.velocity) / dt == doctest::Approx(out.acceleration).epsilon(1e-3));
    }

    TEST_CASE("the leader wraps in reverse and multi-cycle") {
        CHECK(damp::wrap(1.25, 0.0, 1.0) == doctest::Approx(0.25));
        CHECK(damp::wrap(-0.25, 0.0, 1.0) == doctest::Approx(0.75));
        CHECK(damp::wrap(3.0, 0.0, 1.0) == doctest::Approx(0.0));

        const damp::array<double, 5> m{0.0, 0.25, 0.5, 0.75, 1.0};
        const damp::array<double, 5> s{0.0, 0.4, 0.2, 0.6, 0.0};
        const auto                   cam = design::cam_profile(design::periodic_spline<3>(m, s));
        REQUIRE(cam.success);
        CHECK(cam.eval(0.25).position() == doctest::Approx(cam.eval(1.25).position()).epsilon(1e-9));
        CHECK(cam.eval(0.75).position() == doctest::Approx(cam.eval(-0.25).position()).epsilon(1e-9));
    }

    TEST_CASE_TEMPLATE("a cam on leader knots from 90 to 450 degrees is read in the leader's own angle", T, float, double) {
        const damp::array<T, 5> m{T(90), T(180), T(270), T(360), T(450)};
        const damp::array<T, 5> s{T(0), T(0.5), T(1), T(0.5), T(0)};
        const auto              cam = design::cam_profile(design::periodic_spline<3>(m, s));
        REQUIRE(cam.success);
        CHECK(cam.cycle == T(360));
        const T tol = T{256} * eps<T>();
        for (size_t i = 0; i < 5; ++i) {
            for (const T turns : {T(0), T(1), T(-3)}) {
                CHECK(damp::abs(cam.eval(m[i] + (T(360) * turns)).position() - s[i]) <= tol);
            }
        }
        // Just below the wrap the curvature is the cycle's, not the hold past a spline's end.
        const T below = std::nextafter(T(450), T(0));
        CHECK(damp::abs(cam.eval(below).acceleration() - cam.eval(T(90)).acceleration()) <= T(1e-3) * damp::abs(cam.eval(T(90)).acceleration()));
        CHECK(damp::abs(cam.eval(T(90)).acceleration()) > T{0});
    }

    TEST_CASE("cycloidal and quintic rise match closed forms") {
        const double h = 2.0;
        const double u = 0.3;
        const auto   cyc = cycloidal_rise(u, h);
        const double two_pi = 2.0 * damp::numbers::pi_v<double>;
        CHECK(cyc.position() == doctest::Approx(h * (u - std::sin(two_pi * u) / two_pi)).epsilon(1e-12));
        CHECK(cyc.velocity() == doctest::Approx(h * (1.0 - std::cos(two_pi * u))).epsilon(1e-12));

        const auto q = quintic_rise(u, h);
        CHECK(q.position() == doctest::Approx(h * (10 * u * u * u - 15 * u * u * u * u + 6 * u * u * u * u * u)).epsilon(1e-12));
        CHECK(quintic_rise(0.0, h).position() == doctest::Approx(0.0));
        CHECK(quintic_rise(1.0, h).position() == doctest::Approx(h));
        CHECK(quintic_rise(0.0, h).velocity() == doctest::Approx(0.0));
        CHECK(quintic_rise(1.0, h).velocity() == doctest::Approx(0.0));

        const auto cub = cubic_rise(u, h);
        CHECK(cub.position() == doctest::Approx(h * u * u * (3.0 - 2.0 * u)).epsilon(1e-12));
        CHECK(cub.velocity() == doctest::Approx(h * 6.0 * u * (1.0 - u)).epsilon(1e-12));
    }

    TEST_CASE("septic rise endpoints rest") {
        const auto a = septic_rise(0.0, 1.5);
        const auto b = septic_rise(1.0, 1.5);
        CHECK(a.position() == doctest::Approx(0.0));
        CHECK(b.position() == doctest::Approx(1.5));
        CHECK(a.velocity() == doctest::Approx(0.0));
        CHECK(b.velocity() == doctest::Approx(0.0));
        CHECK(a.acceleration() == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(b.acceleration() == doctest::Approx(0.0).epsilon(1e-12));
    }

    TEST_CASE("design::poly_rise coeffs match cam closed-form rises") {
        // Unit-parameter BVP (T = 1) == cubic / quintic / septic rise laws.
        constexpr double h = 2.5;
        constexpr auto   c3 = design::poly_rise<3>(h);
        constexpr auto   c5 = design::poly_rise<5>(h);
        constexpr auto   c7 = design::poly_rise<7>(h);
        static_assert(c3.success && c5.success && c7.success);
        static_assert(c3.duration == 1.0 && c5.duration == 1.0 && c7.duration == 1.0);

        for (int k = 0; k <= 20; ++k) {
            const double u = static_cast<double>(k) / 20.0;
            const auto   r3 = cubic_rise(u, h);
            const auto   r5 = quintic_rise(u, h);
            const auto   r7 = septic_rise(u, h);
            const auto   p3 = c3.eval(u);
            const auto   p5 = c5.eval(u);
            const auto   p7 = c7.eval(u);
            CHECK(p3.position == doctest::Approx(r3.position()).epsilon(1e-10));
            CHECK(p3.velocity == doctest::Approx(r3.velocity()).epsilon(1e-10));
            CHECK(p5.position == doctest::Approx(r5.position()).epsilon(1e-10));
            CHECK(p5.velocity == doctest::Approx(r5.velocity()).epsilon(1e-10));
            CHECK(p5.acceleration == doctest::Approx(r5.acceleration()).epsilon(1e-10));
            CHECK(p7.position == doctest::Approx(r7.position()).epsilon(1e-10));
            CHECK(p7.velocity == doctest::Approx(r7.velocity()).epsilon(1e-10));
            CHECK(p7.acceleration == doctest::Approx(r7.acceleration()).epsilon(1e-10));
            // Cubic is only C¹: poly a(0)=6h, a(1)=-6h (jump into dwell). cubic_rise
            // clamps end derivatives to 0; match a only on the open interval.
            if (u > 0.0 && u < 1.0) {
                CHECK(p3.acceleration == doctest::Approx(r3.acceleration()).epsilon(1e-10));
            }
        }
        // Coeff dump shape: ascending powers, leading rest-rest zeros.
        CHECK(c5.coeffs[0] == doctest::Approx(0.0));
        CHECK(c5.coeffs[1] == doctest::Approx(0.0));
        CHECK(c5.coeffs[2] == doctest::Approx(0.0));
        CHECK(c5.coeffs[3] == doctest::Approx(10.0 * h));
        CHECK(c5.coeffs[4] == doctest::Approx(-15.0 * h));
        CHECK(c5.coeffs[5] == doctest::Approx(6.0 * h));
    }

    TEST_CASE("design::poly_rise nonic carries snap via Jet (not TrajectoryState)") {
        constexpr double h = 1.0;
        constexpr auto   c9 = design::poly_rise<9>(h);
        static_assert(c9.success);
        // Rest–rest through snap at both ends (5 conditions/side).
        const auto j0 = c9.eval_jet<5>(0.0);
        const auto j1 = c9.eval_jet<5>(1.0);
        for (size_t k = 1; k < 5; ++k) {
            CHECK(j0.d[k] == doctest::Approx(0.0).epsilon(1e-9));
            CHECK(j1.d[k] == doctest::Approx(0.0).epsilon(1e-9));
        }
        CHECK(j0.position() == doctest::Approx(0.0));
        CHECK(j1.position() == doctest::Approx(h));
        CHECK(j0.snap() == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(j1.snap() == doctest::Approx(0.0).epsilon(1e-9));

        // Industry 5-6-7-8-9 closed form on the open interval.
        for (int k = 0; k <= 20; ++k) {
            const double u = static_cast<double>(k) / 20.0;
            const double u2 = u * u;
            const double u4 = u2 * u2;
            const double u5 = u4 * u;
            const double ref = h * (((((70.0 * u) - 315.0) * u + 540.0) * u - 420.0) * u + 126.0) * u5;
            CHECK(c9.eval_jet<1>(u).position() == doctest::Approx(ref).epsilon(1e-9));
        }

        // TrajectoryState truncation cannot see snap — jet is required.
        // s(u) − ½ is odd about mid-rise, so the snap is 0 there and nowhere near it.
        CHECK(c9.eval_jet<5>(0.5).snap() == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(std::abs(c9.eval_jet<5>(0.25).snap()) > 1.0);
        (void)c9.eval(0.5); // still available for p…j only
    }

    TEST_CASE("sample cycloidal rise into a periodic-friendly table") {
        // Rise 0→1 on [0, 0.5], dwell at 1 until 0.75, fall 1→0 on [0.75, 1], close.
        // Simpler: sample rise only and check endpoints.
        constexpr auto law = [](double u, double h) { return cycloidal_rise(u, h); };
        constexpr auto samples = design::sample_rise_law<9>(law, 1.0, 1.0);
        static_assert(damp::abs(samples.follower[4] - 0.5) < 1e-12);                  // odd about mid-rise
        constexpr auto cycle = design::sample_rise_law<9>(law, {1.0, 1.0, 1.0, 1.0}); // up, a dwell, back, and a dwell
        static_assert(damp::abs(cycle.follower[1] - 0.5) < 1e-12 && cycle.follower[3] == 1.0 && damp::abs(cycle.follower[5] - 0.5) < 1e-12 && cycle.follower[7] == 0.0);
        CHECK(samples.leader[0] == doctest::Approx(0.0));
        CHECK(samples.leader[8] == doctest::Approx(1.0));
        CHECK(samples.follower[0] == doctest::Approx(0.0));
        CHECK(samples.follower[8] == doctest::Approx(1.0));
    }

    TEST_CASE_TEMPLATE("a whole cam cycle in one call: up, a dwell, back, and a dwell", T, float, double) {
        const auto law = [](T u, T h) { return cycloidal_rise(u, h); };
        const T    h = T(20);

        const auto lift = design::sample_rise_law<73>(law, {T(150), T(30), T(120), T(60)}, h); // degrees, a waypoint every 5
        const auto follower = [&](size_t i) { return lift.follower[i]; };
        for (size_t i = 0; i < 73; ++i) {
            CAPTURE(i);
            CHECK(damp::abs(lift.leader[i] - static_cast<T>(5 * i)) <= T(360) * T(4) * eps<T>());
            const T back = static_cast<T>(5 * i) - T(180);
            const T want = (i <= 36) ? law(static_cast<T>(5 * i) / T(150), h).position() : h - law(back / T(120), h).position();
            CHECK(damp::abs(follower(i) - want) <= T(64) * eps<T>() * h);
        }
        CHECK(follower(0) == T(0));
        CHECK(follower(33) == h); // on the dwell
        CHECK(follower(66) == T(0));
        CHECK(follower(72) == T(0));

        const auto cam = design::cam_profile(design::periodic_spline<5>(lift.leader, lift.follower));
        REQUIRE(cam.success);
        CHECK(damp::abs(cam.eval(T(75)).position() - (T(0.5) * h)) < T(1e-3) * h);
        CHECK(damp::abs(cam.eval(T(165)).position() - h) < T(1e-3) * h);

        // Without dwells, and what is no cycle
        const auto swing = design::sample_rise_law<9>(law, {T(1), T(0), T(1), T(0)});
        CHECK(swing.follower[4] == T(1));
        CHECK(swing.follower[8] == T(0));
        for (const T bad : {T(0), T(-1), damp::test::runtime_nan<T>()}) {
            CHECK_FALSE(design::periodic_spline<3>(design::sample_rise_law<9>(law, {bad, T(1), T(1), T(1)}).leader, swing.follower).success);
            CHECK_FALSE(design::periodic_spline<3>(design::sample_rise_law<9>(law, {T(1), T(1), bad, T(1)}).leader, swing.follower).success);
        }
        CHECK_FALSE(design::periodic_spline<3>(design::sample_rise_law<9>(law, {T(1), T(-1), T(1), T(1)}).leader, swing.follower).success);
    }

    TEST_CASE("the follower's jerk is its acceleration's rate, short of the leader's own jerk") {
        const damp::array<double, 5> m{0.0, 0.25, 0.5, 0.75, 1.0};
        const damp::array<double, 5> s{0.0, 0.5, 1.0, 0.5, 0.0};
        CamFollower<5, 5, double>    f(design::cam_profile(design::periodic_spline<5>(m, s)));
        REQUIRE(f.valid());
        REQUIRE(f.set_leader_map(-0.7, 0.2));
        REQUIRE(f.set_follower_map(3.0, 0.5));

        // A leader of constant jerk: position, velocity, and acceleration at time t
        const auto check = [&f](double speed, double acceleration, double jerk) {
            const auto at = [&](double t) {
                return f.follow(0.37 + (speed * t) + (acceleration * t * t / 2.0) + (jerk * t * t * t / 6.0), speed + (acceleration * t) + (jerk * t * t / 2.0), acceleration + (jerk * t));
            };
            const double dt = 1e-5;
            const double rate = (at(dt).acceleration - at(-dt).acceleration) / (2.0 * dt);
            const double left_out = 3.0 * f.profile().eval((-0.7 * 0.37) + 0.2).velocity() * -0.7 * jerk; // k·f'·α·(the leader's jerk)
            CHECK(std::abs(at(0.0).jerk) > 1.0);
            CHECK(at(0.0).jerk + left_out == doctest::Approx(rate).epsilon(1e-6));
        };
        check(1.2, 0.0, 0.0);
        check(-1.2, 0.0, 0.0);
        check(1.2, -0.4, 0.0);
        check(1.2, -0.4, 2.0);
    }

    TEST_CASE("constexpr periodic cam + follower") {
        constexpr damp::array<double, 4> m{0.0, 0.3, 0.7, 1.0};
        constexpr damp::array<double, 4> s{0.0, 1.0, 0.5, 0.0};
        constexpr auto                   cam = design::cam_profile(design::periodic_spline<3>(m, s));
        static_assert(cam.success);
        constexpr CamFollower<4, 3, double> f(cam);
        static_assert(f.valid());
        constexpr auto out = f.follow(0.1, 1.0, 0.0);
        CHECK(out.position == doctest::Approx(cam.eval(0.1).position()).epsilon(1e-12));
        CHECK(out.velocity == doctest::Approx(cam.eval(0.1).velocity()).epsilon(1e-12)); // θ̇ = 1
    }

    TEST_CASE("leader and follower maps on CamFollower") {
        const damp::array<double, 2> m{0.0, 1.0};
        const damp::array<double, 2> s{0.0, 1.0};
        auto                         cam = design::cam_profile(test::cubic_spline(m, s, {.velocity = 1.0}, {.velocity = 1.0}));
        CamFollower<2, 3, double>    f(cam);
        REQUIRE(f.set_leader_map(2.0, 0.0));   // α=2 → uses f at 2θ
        REQUIRE(f.set_follower_map(3.0, 0.5)); // 3 f + 0.5
        // Without wrap, θ=0.1 → θ_eff=0.2 → f≈0.2 → q=3*0.2+0.5=1.1
        const auto out = f.follow(0.1, 0.0, 0.0);
        CHECK(out.position == doctest::Approx(3.0 * cam.eval(0.2).position() + 0.5).epsilon(1e-9));
    }

    TEST_CASE("modified trapezoid rise: Norton's law, continuous at every zone edge") {
        const double h = 1.5;
        const double C = 8.0 * damp::numbers::pi_v<double> / (damp::numbers::pi_v<double> + 2.0) * h;
        for (const double u : {0.125, 0.375, 0.625, 0.875}) {
            const auto lo = modified_trapezoid_rise(u - 1e-9, h);
            const auto hi = modified_trapezoid_rise(u + 1e-9, h);
            CHECK(hi.position() == doctest::Approx(lo.position()).epsilon(1e-7));
            CHECK(hi.velocity() == doctest::Approx(lo.velocity()).epsilon(1e-7));
            CHECK(std::abs(hi.acceleration() - lo.acceleration()) < 1e-6 * C);
        }
        CHECK(modified_trapezoid_rise(1.0 - 1e-12, h).position() == doctest::Approx(h).epsilon(1e-9));
        CHECK(modified_trapezoid_rise(0.5, h).position() == doctest::Approx(0.5 * h).epsilon(1e-12));
        CHECK(modified_trapezoid_rise(0.5, h).velocity() == doctest::Approx(2.0 * h).epsilon(1e-12)); // Norton: peak 2h
        double       peak = 0.0;
        double       worst_v = 0.0;
        const double du = 1e-6;
        for (int k = 1; k < 1000; ++k) {
            const double u = k / 1000.0;
            const auto   st = modified_trapezoid_rise(u, h);
            peak = std::max(peak, std::abs(st.acceleration()));
            const double fd = (modified_trapezoid_rise(u + du, h).position() - modified_trapezoid_rise(u - du, h).position()) / (2.0 * du);
            worst_v = std::max(worst_v, std::abs(fd - st.velocity()));
        }
        CHECK(peak == doctest::Approx(C).epsilon(1e-6)); // 4.888 h
        CHECK(worst_v < 1e-6);
    }

    TEST_CASE("cam cycle is the spline span; a failed spline passes its status") {
        const damp::array<double, 5> m{0.0, 0.2, 0.4, 0.6, 0.8};
        const damp::array<double, 5> s{0.0, 0.5, 1.0, 0.5, 0.0};
        const auto                   cam = design::cam_profile(design::periodic_spline<3>(m, s));
        REQUIRE(cam.success);
        CHECK(cam.cycle == doctest::Approx(0.8));
        // C² across the wrap: no position step where the table restarts.
        CHECK(cam.eval(0.8 - 1e-9).position() == doctest::Approx(cam.eval(0.0).position()).epsilon(1e-6));

        const damp::array<double, 3> open_m{0.0, 0.5, 1.0};
        const damp::array<double, 3> open_s{0.0, 1.0, 0.5};
        const auto                   bad = design::cam_profile(design::periodic_spline<3>(open_m, open_s));
        CHECK_FALSE(bad.success);
        CamFollower<3, 3, double> held(bad);
        CHECK_FALSE(held.valid());
        CHECK(held.follow(0.5, 1.0).velocity == 0.0);
        CHECK(bad.status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("a failed cam holds its first knot") {
        const damp::array<double, 3> m{0.0, 0.5, 1.0};
        const damp::array<double, 3> s{3.0, 1.0, 0.5}; // not closed
        CamFollower<3, 3, double>    f(design::cam_profile(design::periodic_spline<3>(m, s)));
        CHECK_FALSE(f.valid());
        CHECK(f.follow(0.7, 2.0, 1.0).position == 3.0);
        CHECK(f.follow(0.7, 2.0, 1.0).velocity == 0.0);
        CHECK(f.follow(0.7, 2.0, 1.0).acceleration == 0.0);
    }

    TEST_CASE("a map that is not finite is refused, with the old one kept") {
        const damp::array<double, 5> m{0.0, 0.25, 0.5, 0.75, 1.0};
        const damp::array<double, 5> s{0.0, 0.5, 1.0, 0.5, 0.0};
        CamFollower                  f{design::cam_profile(design::periodic_spline<3>(m, s))};
        const double                 before = f.follow(0.3, 1.0).position;
        CHECK_FALSE(f.set_leader_map(damp::test::runtime_nan<double>(), 0.0));
        CHECK_FALSE(f.set_follower_map(1.0, damp::test::runtime_inf<double>()));
        CHECK(f.follow(0.3, 1.0).position == before);
    }

    TEST_CASE("each rise law's velocity, acceleration and jerk are the derivatives of the one before") {
        const double h = 1.5;
        const double du = 1e-6;
        const auto   check = [&](auto law) {
            for (const double u : {0.03, 0.1, 0.2, 0.3, 0.45, 0.55, 0.7, 0.8, 0.9, 0.97}) {
                CAPTURE(u);
                const auto s = law(u, h);
                const auto lo = law(u - du, h);
                const auto hi = law(u + du, h);
                CHECK(std::abs(s.velocity() - ((hi.position() - lo.position()) / (2.0 * du))) < 1e-6);
                CHECK(std::abs(s.acceleration() - ((hi.velocity() - lo.velocity()) / (2.0 * du))) < 1e-6);
                CHECK(std::abs(s.jerk() - ((hi.acceleration() - lo.acceleration()) / (2.0 * du))) < 1e-5);
            }
        };
        check([](double u, double s) { return cubic_rise(u, s); });
        check([](double u, double s) { return quintic_rise(u, s); });
        check([](double u, double s) { return septic_rise(u, s); });
        check([](double u, double s) { return cycloidal_rise(u, s); });
        check([](double u, double s) { return modified_sine_rise(u, s); });
        check([](double u, double s) { return modified_trapezoid_rise(u, s); });
    }
}

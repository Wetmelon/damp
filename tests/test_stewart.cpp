// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/stewart.hpp"
#include "damp/math/geometry.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;

namespace {

// A reachable symmetric 6-6 rig used across the cases. Its half-angles do not add up to 60°,
// where the two hexagons are similar and the home pose is singular: the cases below exercise that.
template<typename T = double>
constexpr design::StewartResult<T> make_rig(T unit = T(1)) {
    return design::stewart_symmetric(SymmetricStewartGeometry<T>{
        .base_radius = T(1.0) * unit,
        .platform_radius = T(0.6) * unit,
        .base_half_angle = T(0.25),
        .platform_half_angle = T(0.55),
        .home_height = T(1.2) * unit,
        .limits = {.lower = T(0.5) * unit, .upper = T(2.5) * unit},
    });
}

/// A smaller rig with the half-angles given.
template<typename T>
constexpr design::StewartResult<T> rig_with(T base_half_angle, T platform_half_angle, T unit = T(1)) {
    return design::stewart_symmetric(SymmetricStewartGeometry<T>{
        .base_radius = T(1) * unit,
        .platform_radius = T(0.5) * unit,
        .base_half_angle = base_half_angle,
        .platform_half_angle = platform_half_angle,
        .home_height = T(1.2) * unit,
        .limits = {.lower = T(0.8) * unit, .upper = T(1.8) * unit},
    });
}

Pose<double> make_pose(double x, double y, double z, double roll, double pitch, double yaw) {
    Pose<double> p;
    p.translation = Translation3<double>(x, y, z);
    const EulerZYX<double> e{yaw, pitch, roll}; // URDF / ROS rpy
    p.orientation = Quaternion<double>::from_euler(e);
    return p;
}

// Reproducible LCG.
struct Rng {
    uint64_t s{0x243F6A8885A308D3ull};
    double   operator()(double lo, double hi) {
        s = (s * 6364136223846793005ull) + 1442695040888963407ull;
        const double u = static_cast<double>(s >> 11) / static_cast<double>(1ull << 53);
        return lo + ((hi - lo) * u);
    }
};

} // namespace

TEST_SUITE("stewart") {

    TEST_CASE("synthesize: valid symmetric rig reports success, home is reachable") {
        constexpr auto cfg = make_rig();
        static_assert(cfg.success, "symmetric home pose must be reachable at compile time");
        static_assert(design::stewart_symmetric(SymmetricStewartGeometry<double>{.base_radius = 1.0, .platform_radius = 0.5, .base_half_angle = 0.2, .platform_half_angle = 0.6, .home_height = 1.2, .limits = {.lower = 0.8, .upper = 1.8}}).success);
        static_assert(design::stewart(cfg.geometry).success && !design::stewart(StewartGeometry<double>{}).success); // the same six legs, given as a geometry
        CHECK(cfg.success);

        const StewartPlatform<double> rig(cfg);

        Pose<double> home;
        home.translation = Translation3<double>(0.0, 0.0, cfg.geometry.home_height);
        const auto inv = rig.inverse(home);
        REQUIRE(inv);

        // 3-fold symmetry and a mirror: all six legs share one length.
        for (size_t i = 1; i < kStewartLegs; ++i) {
            CHECK(inv.values[i] == doctest::Approx(inv.values[0]).epsilon(1e-12));
        }
    }

    TEST_CASE("synthesize: rejects degenerate / mis-ordered geometry") {
        StewartGeometry<double> g{};
        CHECK_FALSE(design::stewart(g).success); // nothing given
        auto inverted = make_rig().geometry;
        inverted.limits = {.lower = 2.0, .upper = 1.0};
        CHECK_FALSE(design::stewart(inverted).success);
        auto unbounded = make_rig().geometry;
        unbounded.limits = {}; // the legs' limits left out
        CHECK_FALSE(design::stewart(unbounded).success);

        // Coincident base anchors.
        auto good = make_rig().geometry;
        good.base[3] = good.base[2];
        CHECK_FALSE(design::stewart(good).success);

        // Valid geometry but home unreachable (stroke window too tight).
        auto tight = make_rig().geometry;
        tight.limits = {.lower = 1.19, .upper = 1.21};
        CHECK_FALSE(design::stewart(tight).success);
    }

    TEST_CASE("inverse: reproduces leg lengths by direct formula Lᵢ = ‖t + R·pᵢ − bᵢ‖") {
        const auto                    cfg = make_rig();
        const StewartPlatform<double> rig(cfg);
        const Pose<double>            pose = make_pose(0.05, -0.03, 1.25, 0.04, -0.02, 0.06);
        const auto                    inv = rig.inverse(pose);

        for (size_t i = 0; i < kStewartLegs; ++i) {
            const Vec3<double> lvec = static_cast<const Vec3<double>&>(pose.translation) + pose.orientation.rotate(cfg.geometry.platform[i]) - cfg.geometry.base[i];
            CHECK(inv.values[i] == doctest::Approx(lvec.norm()).epsilon(1e-12));
        }
        CHECK(inv);
    }

    TEST_CASE("inverse: flags an out-of-stroke pose") {
        const StewartPlatform<double> rig(make_rig());
        const Pose<double>            high = make_pose(0.0, 0.0, 3.0, 0.0, 0.0, 0.0);
        const auto                    legs = rig.inverse(high);
        CHECK(legs.status == SolutionStatus::outside_limits);
        CHECK(legs.values[0] > rig.limits().upper[0]); // the length it would take is there to read
    }

    TEST_CASE("forward: Newton round-trips inverse across the workspace") {
        const auto                    cfg = make_rig();
        const StewartPlatform<double> rig(cfg);

        Pose<double> home;
        home.translation = Translation3<double>(0.0, 0.0, cfg.geometry.home_height);

        Rng rng;
        int converged = 0;
        for (int trial = 0; trial < 200; ++trial) {
            const Pose<double> pose = make_pose(rng(-0.1, 0.1), rng(-0.1, 0.1), rng(1.1, 1.35), rng(-0.08, 0.08), rng(-0.08, 0.08), rng(-0.1, 0.1));
            const auto         inv = rig.inverse(pose);
            if (!inv) {
                continue;
            }
            const auto fwd = rig.forward(inv.values, home, 50, 1e-9);
            REQUIRE(fwd);
            ++converged;

            // Pose recovered to numerical tolerance.
            CHECK(fwd.values.translation.distance(pose.translation) < 1e-7);
            // Inverse of the recovered pose reproduces the measured lengths.
            const auto check = rig.inverse(fwd.values);
            for (size_t i = 0; i < kStewartLegs; ++i) {
                CHECK(check.values[i] == doctest::Approx(inv.values[i]).epsilon(1e-9));
            }
        }
        CHECK(converged > 150); // the vast majority of sampled poses are reachable
    }

    TEST_CASE("forward: warm-started from the previous solution converges fast") {
        const StewartPlatform<double> rig(make_rig());
        const Pose<double>            pose = make_pose(0.02, 0.01, 1.22, 0.01, 0.01, 0.02);
        const auto                    inv = rig.inverse(pose);
        // Seed at the true pose: it is already converged on the first residual check.
        const auto fwd = rig.forward(inv.values, pose, 3, 1e-9);
        CHECK(fwd);
        CHECK(fwd.residual < 1e-9);
    }

    TEST_CASE("jacobian: matches a finite-difference of leg lengths") {
        const StewartPlatform<double> rig(make_rig());
        const Pose<double>            pose = make_pose(0.03, -0.02, 1.23, 0.03, -0.02, 0.04);
        const auto                    J = rig.jacobian(pose);
        const auto                    base_len = rig.inverse(pose).values;

        const double h = 1e-6;
        // Translation columns (0..2): perturb t along each axis.
        for (size_t axis = 0; axis < 3; ++axis) {
            Pose<double> pp = pose;
            Vec3<double> dt{};
            dt[axis] = h;
            pp.translation = Translation3<double>(static_cast<const Vec3<double>&>(pose.translation) + dt);
            const auto len = rig.inverse(pp).values;
            for (size_t i = 0; i < kStewartLegs; ++i) {
                const double fd = (len[i] - base_len[i]) / h;
                CHECK(J(i, axis) == doctest::Approx(fd).epsilon(1e-4));
            }
        }
        // Rotation columns (3..5): central difference about a small world-frame
        // rotation (a single-sided 1e-6 step underflows from_axis_angle's eps).
        const double hr = 1e-4;
        for (size_t axis = 0; axis < 3; ++axis) {
            Vec3<double> w{};
            w[axis] = hr;
            const auto dq_p = Quaternion<double>::from_axis_angle(w, hr).value();
            w[axis] = -hr;
            const auto   dq_m = Quaternion<double>::from_axis_angle(w, hr).value();
            Pose<double> pp = pose;
            Pose<double> pm = pose;
            pp.orientation = (dq_p * pose.orientation).normalized();
            pm.orientation = (dq_m * pose.orientation).normalized();
            const auto lp = rig.inverse(pp).values;
            const auto lm = rig.inverse(pm).values;
            for (size_t i = 0; i < kStewartLegs; ++i) {
                const double fd = (lp[i] - lm[i]) / (2.0 * hr);
                CHECK(J(i, 3 + axis) == doctest::Approx(fd).epsilon(1e-4));
            }
        }
    }

    TEST_CASE("inverse of a motion: each leg's speed and acceleration match the differences of its length along the motion") {
        const StewartPlatform<double> rig(make_rig());
        // A motion written out: the pose as a function of time, and its derivatives by hand
        const Vec3<double> axis = Vec3<double>{0.3, -0.5, 0.8} / Vec3<double>{0.3, -0.5, 0.8}.norm();
        const auto         motion = [&](double t) {
            const double           angle = 0.25 * damp::sin(2.0 * t);
            PlatformMotion<double> m{};
            m.pose.translation = Translation3<double>(0.1 * damp::sin(t), 0.08 * damp::cos(1.5 * t), 1.2 + (0.05 * damp::sin(3.0 * t)));
            m.velocity = {0.1 * damp::cos(t), -0.12 * damp::sin(1.5 * t), 0.15 * damp::cos(3.0 * t)};
            m.acceleration = {-0.1 * damp::sin(t), -0.18 * damp::cos(1.5 * t), -0.45 * damp::sin(3.0 * t)};
            m.pose.orientation = Quaternion<double>{damp::cos(0.5 * angle), axis[0] * damp::sin(0.5 * angle), axis[1] * damp::sin(0.5 * angle), axis[2] * damp::sin(0.5 * angle)};
            m.angular_velocity = axis * (0.5 * damp::cos(2.0 * t));
            m.angular_acceleration = axis * (-1.0 * damp::sin(2.0 * t));
            return m;
        };
        constexpr double h = 1e-4;
        for (const double t : {0.0, 0.3, 0.9, 1.7, 2.6}) {
            const auto legs = rig.inverse(motion(t));
            const auto before = rig.inverse(motion(t - h).pose);
            const auto now = rig.inverse(motion(t).pose);
            const auto after = rig.inverse(motion(t + h).pose);
            REQUIRE(legs);
            for (size_t i = 0; i < kStewartLegs; ++i) {
                CHECK(legs.values[i].position == doctest::Approx(now.values[i]).epsilon(1e-14));
                CHECK(damp::abs(legs.values[i].velocity - ((after.values[i] - before.values[i]) / (2.0 * h))) < 1e-7);
                CHECK(damp::abs(legs.values[i].acceleration - ((after.values[i] - (2.0 * now.values[i]) + before.values[i]) / (h * h))) < 1e-6);
            }
        }

        constexpr StewartPlatform<double> kFixed(make_rig());
        static_assert(kFixed.inverse(PlatformMotion<double>{.pose = {.translation = {0.0, 0.0, 1.2}}, .velocity = {0.0, 0.0, 0.1}}).values[0].velocity > 0.05);
        PlatformMotion<double> wrong = motion(0.3);
        wrong.acceleration[1] = test::runtime_nan<double>();
        CHECK(rig.inverse(wrong).status == SolutionStatus::invalid);
        wrong = motion(0.3);
        wrong.pose.translation[2] = 4.0;
        CHECK(rig.inverse(wrong).status == SolutionStatus::outside_limits);
        CHECK(StewartPlatform<double>{}.inverse(motion(0.3)).status == SolutionStatus::invalid);
    }

    TEST_CASE("jacobian: its transpose gives the force and the moment of the legs, by the work that they do") {
        const StewartPlatform<double> rig(make_rig());
        const Pose<double>            pose = make_pose(0.05, -0.08, 1.25, 0.1, -0.15, 0.2);
        const ColVec<6, double>       wrench{300.0, -120.0, 3500.0, 40.0, -60.0, 25.0};
        const auto                    legs = mat::solve(rig.jacobian(pose).transpose(), wrench);
        REQUIRE(legs);
        const ColVec<6, double> twist{0.1, 0.2, -0.3, 0.05, -0.1, 0.2};
        const ColVec<6, double> rates = rig.jacobian(pose) * twist;
        CHECK(ColVec<6, double>(legs.value()).dot(rates) == doctest::Approx(wrench.dot(twist)).epsilon(1e-10));
    }

    TEST_CASE("forward: reports failure on a singular Jacobian") {
        // Similar base/platform hexagons (half-angles adding up to 60°) make the neutral pose
        // a Stewart singularity: the actuator Jacobian is rank-deficient there, so
        // a Newton solve seeded exactly at home must report that it did not converge.
        const auto cfg = rig_with(0.3, (damp::numbers::pi_v<double> / 3.0) - 0.3);
        CHECK_FALSE(cfg.success); // home is reachable, but the rig is singular there
        CHECK(cfg.status == design::DesignStatus::singular);
        // The kinematics on it all the same, from a result marked ok by hand.
        const StewartPlatform<double> rig(design::StewartResult<double>{.geometry = cfg.geometry, .success = true, .status = design::DesignStatus::ok});

        Pose<double> home;
        home.translation = Translation3<double>(0.0, 0.0, 1.2);
        auto target = rig.inverse(home).values;
        // Nudge the targets so the residual at the seed is nonzero: the very first
        // Newton step must factor the singular home Jacobian and bail out.
        for (auto& L : target) {
            L += 0.01;
        }
        const auto fwd = rig.forward(target, home, 10, 1e-12);
        CHECK(fwd.status == SolutionStatus::not_converged);
    }

    TEST_CASE("as<float>: rebinds the configuration") {
        const auto cfg = make_rig();
        const auto cfgf = cfg.as<float>();
        CHECK(cfgf.success == cfg.success);
        CHECK(cfgf.geometry.home_height == doctest::Approx(static_cast<float>(cfg.geometry.home_height)));

        const StewartPlatform<float> rigf(cfgf);
        Pose<float>                  home;
        home.translation = Translation3<float>(0.0F, 0.0F, cfgf.geometry.home_height);
        CHECK(rigf.inverse(home));
    }

    TEST_CASE("synthesize: an architecturally singular rig is refused") {
        // Half-angles adding up to 60°: the platform is a scaled copy of the base, singular everywhere.
        const double other = (damp::numbers::pi_v<double> / 3.0) - 0.2;
        const auto   similar = rig_with(0.2, other);
        CHECK_FALSE(similar.success);
        CHECK(similar.status == design::DesignStatus::singular);
        const auto good = rig_with(0.25, 0.55);
        CHECK(good.success);
        CHECK(good.as<float>().status == design::DesignStatus::ok);
        // Same verdict in millimetres: the test is unitless.
        CHECK_FALSE(rig_with(0.2, other, 1000.0).success);
        CHECK(rig_with(0.25, 0.55, 1000.0).success);
    }

    TEST_CASE("forward: float solves converge with the default tolerance, in metres and millimetres") {
        for (const float unit : {1.0F, 1000.0F}) {
            const auto cfg = make_rig(unit);
            REQUIRE(cfg.success);
            const StewartPlatform<float> rig(cfg);
            Pose<float>                  target;
            target.translation = Translation3<float>(0.05F * unit, -0.03F * unit, 1.25F * unit);
            Pose<float> home;
            home.translation = Translation3<float>(0.0F, 0.0F, 1.2F * unit);
            const auto fwd = rig.forward(rig.inverse(target).values, home);
            CHECK(fwd);
            CHECK(fwd.values.translation[0] == doctest::Approx(0.05F * unit).epsilon(1e-3));
        }
    }

    TEST_CASE("non-finite guards: NaN and Inf refused under -ffast-math") {
        const double nan = test::runtime_nan<double>();
        const double inf = test::runtime_inf<double>();

        CHECK_FALSE(rig_with(nan, 0.55).success);
        CHECK_FALSE(rig_with(0.25, 0.55, inf).success);

        const auto                    cfg = make_rig();
        const StewartPlatform<double> rig(cfg);
        Pose<double>                  home;
        home.translation = Translation3<double>(0.0, 0.0, cfg.geometry.home_height);

        Pose<double> bad_pose = home;
        bad_pose.translation[2] = nan;
        CHECK(rig.inverse(bad_pose).status == SolutionStatus::invalid);

        auto lengths = rig.inverse(home).values;
        lengths[1] = inf;
        CHECK(rig.forward(lengths, home).status == SolutionStatus::invalid);
        CHECK(rig.forward(rig.inverse(home).values, bad_pose).status == SolutionStatus::invalid);
    }

    TEST_CASE("a platform from a failed design is not valid and solves nothing") {
        // A platform that is a scaled copy of the base, vertex for vertex: singular at every pose.
        auto g = make_rig().geometry;
        for (size_t i = 0; i < kStewartLegs; ++i) {
            g.platform[i] = g.base[i] * 0.5;
        }
        const auto design = design::stewart(g);
        REQUIRE(design.status == design::DesignStatus::singular);
        const StewartPlatform<double> rig(design);
        CHECK_FALSE(rig.valid());
        Pose<double> home;
        home.translation = Translation3<double>(0.0, 0.0, g.home_height);
        CHECK(rig.inverse(home).status == SolutionStatus::invalid);
        CHECK_FALSE(StewartPlatform<double>{}.valid());
    }

    TEST_CASE_TEMPLATE("stewart_symmetric: equal half-angles give six equal legs, and only a sum of 60 degrees is singular", T, float, double) {
        const T third = damp::numbers::pi_v<T> / T(3);
        for (const T b : {T(0.1), T(0.25), T(0.45)}) {
            CAPTURE(b);
            const auto equal = rig_with(b, b);
            REQUIRE(equal.success);
            Pose<T> home;
            home.translation = Translation3<T>(T(0), T(0), T(1.2));
            const auto legs = StewartPlatform<T>(equal).inverse(home).values;
            for (const T L : legs) {
                CHECK(test::within_ulps(L, legs[0], T(4), T(1.2)));
            }
            CHECK(rig_with(b, third - b).status == design::DesignStatus::singular);
            CHECK(rig_with(b, third - b + T(0.2)).success);
        }
    }

    TEST_CASE_TEMPLATE("forward: a solve that does not converge returns the best pose it found", T, float, double) {
        const StewartPlatform<T> rig(make_rig().as<T>());
        Pose<T>                  home;
        home.translation = Translation3<T>(T(0), T(0), T(1.2));
        const auto at_home = rig.inverse(home).values;
        const auto misfit = [&rig](const Pose<T>& pose, const damp::array<T, kStewartLegs>& target) {
            const auto got = rig.inverse(pose).values;
            T          sum{};
            for (size_t i = 0; i < kStewartLegs; ++i) {
                sum += (got[i] - target[i]) * (got[i] - target[i]);
            }
            return damp::sqrt(sum);
        };
        Rng rng;
        int missed = 0;
        for (int k = 0; k < 50; ++k) {
            auto target = at_home; // lengths no pose has, for most draws
            for (auto& L : target) {
                L += static_cast<T>(rng(-0.8, 0.8));
            }
            const auto fwd = rig.forward(target, home, 12);
            missed += fwd ? 0 : 1;
            CHECK(fwd.residual <= misfit(home, target) * T(1.001));
            CHECK(fwd.residual == doctest::Approx(misfit(fwd.values, target)).epsilon(1e-3));
        }
        CHECK(missed > 10);
    }
}

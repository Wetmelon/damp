// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/kinematics/five_bar.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/scara.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/math/geometry.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;

namespace {

constexpr double pi = 3.14159265358979323846;

struct Rng {
    uint64_t s{0xC3A5C85C97CB3127ull};
    double   operator()(double lo, double hi) {
        s = (s * 6364136223846793005ull) + 1442695040888963407ull;
        const double u = static_cast<double>(s >> 11) / static_cast<double>(1ull << 53);
        return lo + ((hi - lo) * u);
    }
};

/// The five-bar of these cases.
template<typename T>
constexpr FiveBarGeometry<T> bar() {
    return {.base_separation = T(0.2), .proximal = T(0.15), .distal = T(0.2)};
}

} // namespace

TEST_SUITE("scara") {

    // ---- Prismatic joint support in SerialArm --------------------------------

    TEST_CASE("prismatic joint: forward kinematics translates along its axis") {
        // A single prismatic joint along z: q maps directly to a z-translation.
        DhChain<1, double> c{};
        c.joints[0] = {0.0, 0.0, 0.2, 0.0, 0.0, 1.0, JointType::prismatic};
        const SerialArm<1, double> arm(design::serial_arm(c));

        const Pose<double> p0 = arm.forward(damp::array<double, 1>{0.0});
        const Pose<double> p1 = arm.forward(damp::array<double, 1>{0.5});
        CHECK(p0.translation[2] == doctest::Approx(0.2)); // base d only
        CHECK(p1.translation[2] == doctest::Approx(0.7)); // d + q
        // A prismatic joint adds no rotation.
        CHECK(std::abs(p1.orientation.w()) == doctest::Approx(1.0));
    }

    TEST_CASE("prismatic joint: Jacobian column is pure translation [z; 0]") {
        DhChain<2, double> c{};
        c.joints[0] = {0.3, 0.0, 0.0, 0.0, -pi, pi, JointType::revolute};
        c.joints[1] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0, JointType::prismatic};
        const SerialArm<2, double>   arm(design::serial_arm(c));
        const damp::array<double, 2> q{0.4, 0.25};
        const auto                   J = arm.jacobian(q);

        // Column 1 (prismatic, axis z aligned with base z): [0,0,1, 0,0,0].
        CHECK(J(0, 1) == doctest::Approx(0.0));
        CHECK(J(1, 1) == doctest::Approx(0.0));
        CHECK(J(2, 1) == doctest::Approx(1.0));
        CHECK(J(3, 1) == doctest::Approx(0.0));
        CHECK(J(4, 1) == doctest::Approx(0.0));
        CHECK(J(5, 1) == doctest::Approx(0.0));

        // Cross-check the whole Jacobian against a finite difference.
        const double h = 1e-6;
        for (size_t j = 0; j < 2; ++j) {
            damp::array<double, 2> qp = q;
            damp::array<double, 2> qm = q;
            qp[j] += h;
            qm[j] -= h;
            const auto pp = arm.forward(qp);
            const auto pm = arm.forward(qm);
            CHECK(J(0, j) == doctest::Approx((pp.translation[0] - pm.translation[0]) / (2 * h)).epsilon(1e-4));
            CHECK(J(1, j) == doctest::Approx((pp.translation[1] - pm.translation[1]) / (2 * h)).epsilon(1e-4));
            CHECK(J(2, j) == doctest::Approx((pp.translation[2] - pm.translation[2]) / (2 * h)).epsilon(1e-4));
        }
    }

    TEST_CASE("regression: DhJoint defaults to revolute (6-field aggregate init)") {
        // Adding the `type` field must not change existing all-revolute chains:
        // a 6-field aggregate init (no type) stays JointType::revolute.
        constexpr DhJoint<double> def{};
        static_assert(def.type == JointType::revolute, "default joint must be revolute");
        constexpr DhJoint<double> legacy{0.3, 0.0, 0.1, 0.0, -3.0, 3.0}; // pre-`type` form
        static_assert(legacy.type == JointType::revolute, "6-field init must be revolute");

        // A revolute joint drives θ (rotation), not d (translation).
        DhChain<1, double> c{};
        c.joints[0] = {0.0, 0.0, 0.0, 0.0, -3.0, 3.0}; // legacy 6-field
        const SerialArm<1, double> arm(design::serial_arm(c));
        const Pose<double>         p = arm.forward(damp::array<double, 1>{0.7});
        CHECK(p.translation[2] == doctest::Approx(0.0)); // d unchanged by q
        const auto e = p.orientation.template to_euler<EulerOrder::ZYX>();
        CHECK(e.angle1 == doctest::Approx(0.7)); // q drove yaw
        // .as<U>() carries the joint type across a rebind.
        CHECK(c.as<float>().joints[0].type == JointType::revolute);
    }

    // ---- Series SCARA (RRPR) -------------------------------------------------

    TEST_CASE("scara_arm builder: forward kinematics matches the closed form") {
        constexpr auto cfg = design::scara_arm(ScaraGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.5, .z_stroke = 0.2, .tool = 0.05});
        static_assert(cfg.success, "SCARA chain must validate at compile time");
        CHECK(cfg.success);
        CHECK_FALSE(kinematics::is_spherical_wrist(cfg.chain)); // N = 4, not a 6-axis spherical wrist

        const SerialArm<4, double>   arm(cfg);
        const damp::array<double, 4> q{0.3, -0.5, 0.1, 0.2}; // shoulder, elbow, Z, wrist
        const Pose<double>           p = arm.forward(q);

        CHECK(p.translation[0] == doctest::Approx((0.4 * std::cos(0.3)) + (0.3 * std::cos(0.3 - 0.5))));
        CHECK(p.translation[1] == doctest::Approx((0.4 * std::sin(0.3)) + (0.3 * std::sin(0.3 - 0.5))));
        CHECK(p.translation[2] == doctest::Approx(0.5 + 0.1 + 0.05)); // base + stroke + tool
        // End-effector yaw is the sum of the three revolute angles.
        const auto e = p.orientation.template to_euler<EulerOrder::ZYX>();
        CHECK(e.angle1 == doctest::Approx(0.3 - 0.5 + 0.2));
    }

    TEST_CASE("scara_arm: position+yaw IK round-trips forward") {
        const SerialArm<4, double> arm(design::scara_arm(ScaraGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.5, .z_stroke = 0.3}));
        Rng                        rng;
        int                        ok = 0;
        for (int trial = 0; trial < 80; ++trial) {
            const damp::array<double, 4> q{rng(-1.2, 1.2), rng(-1.5, 1.5), rng(0.05, 0.25), rng(-1.0, 1.0)};
            const Pose<double>           target = arm.forward(q);
            damp::array<double, 4>       seed = q;
            for (auto& v : seed) {
                v += rng(-0.2, 0.2);
            }
            const auto sol = arm.inverse(target, seed, TaskAxes::position_yaw(), {.iterations = 200, .damping = 0.03, .tolerance = 1e-10});
            if (!sol) {
                continue;
            }
            ++ok;
            const Pose<double> got = arm.forward(sol.values);
            CHECK(got.translation.distance(target.translation) < 1e-6);
        }
        CHECK(ok > 60);
    }

    // ---- Parallel SCARA (five-bar) ------------------------------------------

    TEST_CASE_TEMPLATE("five_bar: forward round-trips inverse across the workspace", T, float, double) {
        const FiveBar<T> fb(design::five_bar(bar<T>()));
        REQUIRE(fb.valid());

        int n = 0;
        T   worst{};
        for (int i = -4; i <= 4; ++i) {
            for (int j = 0; j <= 5; ++j) {
                const Vec2<T> p{T(0.02) * T(i), T(0.16) + (T(0.02) * T(j))};
                const auto    inv = fb.inverse(p);
                if (!inv) {
                    continue;
                }
                const auto fwd = fb.forward(inv.values);
                REQUIRE(fwd);
                worst = damp::max(worst, (fwd.values - p).norm());
                ++n;
            }
        }
        CHECK(n > 20);
        CHECK(worst < T(16) * damp::eps<T>());
    }

    TEST_CASE("five_bar: a target past the arms is out of reach, and a linkage that cannot close too") {
        const FiveBar<double> fb(design::five_bar(bar<double>()));
        CHECK(fb.inverse({0.0, 2.0}).status == SolutionStatus::out_of_reach); // proximal + distal is 0.35
        CHECK(fb.forward({pi, 0.0}).status == SolutionStatus::out_of_reach);  // elbows 0.5 apart
    }

    TEST_CASE("five_bar: velocity Jacobian matches a finite difference") {
        const FiveBar<double> fb(design::five_bar(bar<double>()));
        const auto            inv = fb.inverse({0.02, 0.22});
        REQUIRE(inv);
        for (const Assembly side : {Assembly::up, Assembly::down}) {
            const auto   J = fb.jacobian(inv.values, side);
            const double h = 1e-6;
            for (size_t j = 0; j < 2; ++j) {
                auto up = inv.values;
                auto down = inv.values;
                up[j] += h;
                down[j] -= h;
                const auto p_up = fb.forward(up, side).values;
                const auto p_down = fb.forward(down, side).values;
                CHECK(J(0, j) == doctest::Approx((p_up[0] - p_down[0]) / (2 * h)).epsilon(1e-4));
                CHECK(J(1, j) == doctest::Approx((p_up[1] - p_down[1]) / (2 * h)).epsilon(1e-4));
            }
        }
    }

    TEST_CASE_TEMPLATE("design::five_bar: a length left out, arms that cannot meet and limits that are no box are refused", T, float, double) {
        CHECK(design::five_bar(bar<double>()).template as<T>().success);
        const auto refused = [](const FiveBarGeometry<T>& g) {
            const auto design = design::five_bar(g);
            return design.status == design::DesignStatus::invalid_parameter && !FiveBar<T>(design).valid();
        };
        CHECK(refused({.proximal = T(0.15), .distal = T(0.2)}));
        CHECK(refused({.base_separation = T(0.8), .proximal = T(0.15), .distal = T(0.2)}));
        CHECK(refused({.base_separation = T(0.2), .proximal = T(0.15), .distal = T(0.2), .limits = {.lower = {T(1), T(0)}, .upper = {T(0), T(1)}}}));
        CHECK_FALSE(FiveBar<T>{}.valid());
        CHECK(FiveBar<T>{}.inverse({T(0), T(0.2)}).status == SolutionStatus::invalid);
        CHECK(FiveBar<T>{}.near_singular({T(1.2), T(1.9)}));
    }

    TEST_CASE_TEMPLATE("five_bar: a motor's angle is read inside its limits, through ±π", T, float, double) {
        const T pi_t = damp::numbers::pi_v<T>;
        auto    g = bar<T>();
        g.limits = {.lower = {pi_t / T(2), T(0)}, .upper = {T(1.5) * pi_t, pi_t}};
        const FiveBar<T> fb(design::five_bar(g));
        REQUIRE(fb.valid());
        // The left arm's proximal link points a little below −x, at 3.3 rad.
        const auto tool = fb.forward({T(3.3), T(2)});
        REQUIRE(tool);
        const auto back = fb.inverse(tool.values);
        REQUIRE(back);
        CHECK(back.values[0] == doctest::Approx(3.3).epsilon(1e-4));
        CHECK(back.values[1] == doctest::Approx(2.0).epsilon(1e-4));
        CHECK(fb.limits().upper[0] == T(1.5) * pi_t);

        // The same point with the left motor stopped at 3.2 rad.
        g.limits.upper[0] = T(3.2);
        const auto past = FiveBar<T>(design::five_bar(g)).inverse(tool.values);
        CHECK(past.status == SolutionStatus::outside_limits);
        CHECK(past.values[0] == doctest::Approx(3.3).epsilon(1e-4));
    }

    TEST_CASE("five_bar: near_singular takes the assembly as forward does, and a unitless threshold") {
        const FiveBarGeometry<double> g{.base_separation = 0.1, .proximal = 0.15, .distal = 0.2};
        const FiveBar<double>         fb(design::five_bar(g));
        const damp::array<double, 2>  angles{1.2, 1.9};
        REQUIRE(fb.forward(angles));
        CHECK_FALSE(fb.near_singular(angles));

        // Sine of the angle between the distal links, by hand.
        const auto sine_at = [&angles](const FiveBar<double>& f) {
            const auto   p = f.forward(angles).values;
            const double r = f.geometry().proximal;
            const double l = f.geometry().distal;
            const double e1x = f.base_left()[0] + (r * std::cos(angles[0]));
            const double e1y = f.base_left()[1] + (r * std::sin(angles[0]));
            const double e2x = f.base_right()[0] + (r * std::cos(angles[1]));
            const double e2y = f.base_right()[1] + (r * std::sin(angles[1]));
            return std::abs(((p[0] - e1x) * (p[1] - e2y)) - ((p[1] - e1y) * (p[0] - e2x))) / (l * l);
        };
        const double          s = sine_at(fb);
        const FiveBar<double> fb_mm(design::five_bar(FiveBarGeometry<double>{.base_separation = 100.0, .proximal = 150.0, .distal = 200.0}));
        CHECK(sine_at(fb_mm) == doctest::Approx(s).epsilon(1e-9));
        for (const FiveBar<double>* f : {&fb, &fb_mm}) {
            CHECK(f->near_singular(angles, Assembly::up, s * 1.01));
            CHECK_FALSE(f->near_singular(angles, Assembly::up, s * 0.99));
        }
    }

    TEST_CASE("non-finite guards: NaN and Inf refused under -ffast-math") {
        const double nan = test::runtime_nan<double>();
        const double inf = test::runtime_inf<double>();

        CHECK_FALSE(FiveBarGeometry<double>{nan, 0.15, 0.2}.valid());
        CHECK_FALSE(FiveBarGeometry<double>{0.2, inf, 0.2}.valid());
        const FiveBar<double> fb(design::five_bar(bar<double>()));
        CHECK(fb.inverse({nan, 0.22}).status == SolutionStatus::invalid);
        CHECK(fb.inverse({0.0, inf}).status == SolutionStatus::invalid);
        CHECK(fb.forward({nan, 1.5}).status == SolutionStatus::invalid);
        CHECK(fb.forward({1.2, inf}).status == SolutionStatus::invalid);
        CHECK(fb.near_singular({nan, 1.5}));
        CHECK(fb.near_singular({1.2, 1.9}, Assembly::up, nan));
    }

    TEST_CASE("five_bar: the Jacobian is zero, not a quotient of rounding, where the distal links align") {
        // Elbows 2·distal apart: the distal links lie on one line.
        const FiveBar<float> fb(design::five_bar(FiveBarGeometry<float>{.base_separation = 0.2F, .proximal = 0.15F, .distal = 0.1F}));
        const float          up = damp::numbers::pi_v<float> / 2.0F;
        CHECK(fb.near_singular({up, up}));
        const auto J = fb.jacobian({up, up});
        for (size_t i = 0; i < 2; ++i) {
            for (size_t j = 0; j < 2; ++j) {
                CHECK(J(i, j) == 0.0F);
            }
        }
    }

    TEST_CASE("five_bar: each elbow branch reaches the point, and the assembly picks its mirror") {
        const FiveBar<double> fb(design::five_bar(FiveBarGeometry<double>{.base_separation = 0.1, .proximal = 0.2, .distal = 0.3}));
        const Vec2<double>    p{0.03, 0.35};
        const auto            out = fb.inverse(p);
        const auto            in = fb.inverse(p, {.left = Elbow::in, .right = Elbow::in});
        REQUIRE(out);
        REQUIRE(in);
        CHECK(out.values[0] > in.values[0]); // the left elbow further left
        CHECK(out.values[1] < in.values[1]); // the right one further right
        for (const auto& angles : {out.values, in.values}) {
            const auto up = fb.forward(angles);
            const auto down = fb.forward(angles, Assembly::down);
            REQUIRE((up && down));
            CHECK(damp::min((up.values - p).norm(), (down.values - p).norm()) < 1e-12);
        }
        CHECK(fb.forward(out.values).values[1] > fb.forward(out.values, Assembly::down).values[1]);
    }
}

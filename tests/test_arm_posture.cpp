// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// SerialArm::inverse with a Posture: where an arm with spare joints keeps them.

#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/kinematics/scara.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/math/geometry.hpp"
#include "damp/trajectory/topp.hpp"
#include "nonfinite.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;

namespace {

constexpr double pi = damp::numbers::pi_v<double>;

// Reproducible LCG.
struct Rng {
    uint64_t s{0xD1B54A32D192ED03ull};
    double   operator()(double lo, double hi) {
        s = (s * 6364136223846793005ull) + 1442695040888963407ull;
        return lo + ((hi - lo) * (static_cast<double>(s >> 11) / static_cast<double>(1ull << 53)));
    }
};

/// A six-axis arm on a rail, its lengths in @p unit of a meter: the base frame's z axis is along the rail, and y is up.
template<typename T>
constexpr DHChain<7, T> railed(double lower, double upper, double unit = 1.0) {
    const auto six = design::arm_spherical_wrist(
        SphericalWristGeometry{.base_height = 0.4 * unit, .upper_arm = 0.5 * unit, .forearm = 0.4 * unit, .tool = 0.1 * unit, .joint_limit = 2.9}
    );
    const DHJoint rail{.alpha = -pi / 2, .lower = lower * unit, .upper = upper * unit, .type = JointType::prismatic};
    return damp::as<T>(mount(rail, six.chain));
}

template<typename T>
constexpr damp::array<T, 7> kWork{T(0), T(0.1), T(0.6), T(-0.9), T(0.2), T(0.8), T(0.1)}; // the elbow bent, the wrist off its singularity

/// What the joints @p q cost: the sum that the inverse makes least.
template<size_t N, typename T>
double cost(const Posture<N, T>& posture, const damp::array<T, N>& q) {
    double sum = 0.0;
    for (size_t j = 0; j < N; ++j) {
        const double away = static_cast<double>(q[j]) - static_cast<double>(posture.joints[j]);
        sum += static_cast<double>(posture.weights[j]) * away * away;
    }
    return sum;
}

/// How far the tool at @p q is from @p target: the distance, and the sine of half the angle.
template<size_t N, typename T>
double off_target(const SerialArm<N, T>& arm, const Pose<T>& target, const damp::array<T, N>& q) {
    const Pose<T> tool = arm.forward(q);
    const auto    turn = target.orientation * tool.orientation.conjugate();
    const T       sine = damp::sqrt((turn.x() * turn.x()) + (turn.y() * turn.y()) + (turn.z() * turn.z()));
    return static_cast<double>(damp::max(tool.translation.distance(target.translation), sine));
}

} // namespace

TEST_SUITE("Arm posture") {
    TEST_CASE("mount: an arm on a rail is the arm moved along it, and two arms are one") {
        constexpr auto         six = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1, .joint_limit = 2.9});
        constexpr SerialArm    alone{six};
        constexpr SerialArm    on_rail{design::serial_arm(railed<double>(-2.0, 2.0))};
        constexpr Pose<double> stands{.orientation = {damp::sqrt(0.5), -damp::sqrt(0.5), 0.0, 0.0}, .translation = {0.0, 0.0, 0.7}}; // 0.7 m along, its z axis up the rail frame's y
        damp::array<double, 7> q = kWork<double>;
        q[0] = 0.7;
        const Pose<double> expected = stands * alone.forward({q[1], q[2], q[3], q[4], q[5], q[6]});
        CHECK(off_target(on_rail, expected, q) < 1e-14);

        constexpr SerialArm          both{design::serial_arm(mount(six.chain, six.chain))};
        const damp::array<double, 6> a{0.1, 0.6, -0.9, 0.2, 0.8, 0.1};
        const damp::array<double, 6> b{-0.4, 0.3, 0.5, -0.6, 0.7, 1.1};
        damp::array<double, 12>      ab{};
        for (size_t j = 0; j < 6; ++j) {
            ab[j] = a[j];
            ab[6 + j] = b[j];
        }
        CHECK(off_target(both, alone.forward(a) * alone.forward(b), ab) < 1e-14);
    }

    TEST_CASE("a turntable under the part is the arm's first joint, turned the other way") {
        // The part's frame is on the table's axis, and the arm stands 0.9 m from it
        const auto         six = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1});
        const SerialArm    alone{six};
        const SerialArm    from_part{design::serial_arm(mount(DHJoint{.a = 0.9}, six.chain))};
        const double       table = 0.7; // [rad], the table's angle
        const Pose<double> part{.orientation = {damp::cos(0.5 * table), 0.0, 0.0, damp::sin(0.5 * table)}, .translation = {0.0, 0.0, 0.0}};
        const Pose<double> base{.orientation = {1.0, 0.0, 0.0, 0.0}, .translation = {0.9, 0.0, 0.0}};
        const Pose<double> on_part = part.inverse() * base * alone.forward({0.1, 0.6, -0.9, 0.2, 0.8, 0.1});
        CHECK(off_target(from_part, on_part, {-table, 0.1, 0.6, -0.9, 0.2, 0.8, 0.1}) < 1e-14);
    }

    TEST_CASE("a robot on a robot: the large one stays near its posture, and the small one does the work") {
        const auto      large = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.8, .upper_arm = 1.2, .forearm = 1.0, .tool = 0.3, .joint_limit = 2.9});
        const auto      small = design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.2, .upper_arm = 0.3, .forearm = 0.25, .tool = 0.1, .joint_limit = 2.9});
        const SerialArm both{design::serial_arm(mount(large.chain, small.chain))};
        Posture<12>     posture{.joints = {0.1, 0.5, 0.8, 0.1, 0.7, 0.2, 0.1, 0.6, -0.9, 0.2, 0.8, 0.1}};
        for (size_t j = 0; j < 6; ++j) {
            posture.weights[j] = 100.0;
        }
        Pose<double> target = both.forward(posture.joints);
        target.translation[0] += 0.05;
        target.translation[2] -= 0.08;
        const auto q = both.inverse(target, posture.joints, posture);
        REQUIRE(q);
        CHECK(off_target(both, target, q.values) < 1e-11);
        double of_large = 0.0;
        double of_small = 0.0;
        for (size_t j = 0; j < 6; ++j) {
            of_large = damp::max(of_large, damp::abs(q.values[j] - posture.joints[j]));
            of_small = damp::max(of_small, damp::abs(q.values[6 + j] - posture.joints[6 + j]));
        }
        CHECK(of_small > 10.0 * of_large);
    }

    TEST_CASE_TEMPLATE("the answer meets the target, and with the rail anywhere near it the six axes cost more", T, float, double) {
        const SerialArm<7, T> arm{design::serial_arm(railed<T>(-1.0, 1.0))};
        Rng                   rng;
        int                   solved = 0;
        int                   beaten = 0;
        for (int trial = 0; trial < 100; ++trial) {
            Posture<7, T>     posture{.joints = kWork<T>};
            damp::array<T, 7> there = kWork<T>;
            for (size_t j = 0; j < 7; ++j) {
                posture.weights[j] = T(damp::exp(rng(-1.0, 1.0)));
                there[j] += T(rng(-0.35, 0.35));
            }
            const Pose<T> target = arm.forward(there);
            const auto    q = arm.inverse(target, kWork<T>, posture);
            solved += q ? 1 : 0;
            if (!q) {
                continue;
            }
            CHECK(off_target(arm, target, q.values) < 2e3 * static_cast<double>(eps<T>()));
            for (const double step : {-0.02, 0.02}) { // another method: hold the rail beside the answer, and solve the six for the target
                const double          rail = static_cast<double>(q.values[0]) + step;
                const SerialArm<7, T> beside{design::serial_arm(railed<T>(rail, rail))};
                const auto            other = beside.inverse(target, q.values);
                beaten += (other && cost(posture, other.values) < cost(posture, q.values)) ? 1 : 0;
            }
        }
        CHECK(solved >= 98);
        CHECK(beaten == 0);
    }

    TEST_CASE_TEMPLATE("a posture far from any answer does not keep the tool from its target", T, float, double) {
        // Anywhere in the joints' range, with a posture anywhere in its inner half: a whole step toward it goes too far, and a quarter of the tools miss
        const SerialArm<7, T> arm{design::serial_arm(railed<T>(-1.0, 1.0))};
        const auto            limits = damp::as<double>(arm.limits());
        Rng                   rng;
        int                   arrived = 0;
        for (int trial = 0; trial < 200; ++trial) {
            Posture<7, T>     posture{};
            damp::array<T, 7> there{};
            damp::array<T, 7> seed{};
            for (size_t j = 0; j < 7; ++j) {
                const double range = limits.upper[j] - limits.lower[j];
                there[j] = T(rng(limits.lower[j], limits.upper[j]));
                seed[j] = there[j] + T(rng(-0.05, 0.05) * range);
                posture.joints[j] = T(rng(0.5 * limits.lower[j], 0.5 * limits.upper[j]));
            }
            arrived += (arm.inverse(arm.forward(there), seed, posture).residual < T(1e-4)) ? 1 : 0;
        }
        CHECK(arrived >= 185);
    }

    TEST_CASE_TEMPLATE("a heavier rail moves less, and only the ratios of the weights matter", T, float, double) {
        const SerialArm<7, T> arm{design::serial_arm(railed<T>(-2.0, 2.0))};
        Pose<T>               target = arm.forward(kWork<T>);
        target.translation[2] += T(0.3); // along the rail
        T last = T(0.3);
        for (const double weight : {0.1, 1.0, 10.0, 100.0}) {
            const T    w = T(weight);
            const auto q = arm.inverse(target, kWork<T>, {.joints = kWork<T>, .weights = {w, T(1), T(1), T(1), T(1), T(1), T(1)}});
            REQUIRE(q);
            CHECK(q.values[0] > T(0));
            CHECK(q.values[0] < last);
            last = q.values[0];
            const auto scaled = arm.inverse(target, kWork<T>, {.joints = kWork<T>, .weights = {T(8) * w, T(8), T(8), T(8), T(8), T(8), T(8)}});
            REQUIRE(scaled);
            CHECK(static_cast<double>(scaled.values[0]) == doctest::Approx(static_cast<double>(last)).epsilon(1e-4));
        }
        CHECK(last < T(0.05)); // at a weight of 100 the arm does nearly all of it
    }

    TEST_CASE_TEMPLATE("where the rail ends the arm takes over, and every joint is inside its limits", T, float, double) {
        const SerialArm<7, T> arm{design::serial_arm(railed<T>(-0.2, 0.2))};
        const Pose<T>         target = [&] {
            Pose<T> out = arm.forward(kWork<T>);
            out.translation[2] += T(0.5); // the arm has to reach 0.3 m past the rail's end
            return out;
        }();
        const auto q = arm.inverse(target, kWork<T>, {.joints = kWork<T>});
        REQUIRE(q);
        CHECK(static_cast<double>(q.values[0]) == doctest::Approx(0.2).epsilon(1e-6));
        CHECK(off_target(arm, target, q.values) < 2e3 * static_cast<double>(eps<T>()));
        const auto limits = arm.limits();
        for (size_t j = 0; j < 7; ++j) {
            CHECK(q.values[j] >= limits.lower[j]);
            CHECK(q.values[j] <= limits.upper[j]);
        }
    }

    TEST_CASE_TEMPLATE("an arm in mm and the same arm in m give the same joints", T, float, double) {
        const SerialArm<7, T> in_m{design::serial_arm(railed<T>(-1.0, 1.0))};
        const SerialArm<7, T> in_mm{design::serial_arm(railed<T>(-1.0, 1.0, 1000.0))};
        damp::array<T, 7>     there = kWork<T>;
        there[0] = T(0.3);
        there[2] += T(0.2);
        Pose<T>    m = in_m.forward(there);
        const auto q = in_m.inverse(m, kWork<T>, {.joints = kWork<T>, .weights = {T(4), T(1), T(1), T(1), T(1), T(1), T(1)}});
        for (size_t i = 0; i < 3; ++i) {
            m.translation[i] *= T(1000);
        }
        const auto r = in_mm.inverse(m, kWork<T>, {.joints = kWork<T>, .weights = {T(4e-6), T(1), T(1), T(1), T(1), T(1), T(1)}});
        REQUIRE(q);
        REQUIRE(r);
        CHECK(static_cast<double>(r.values[0]) * 1e-3 == doctest::Approx(static_cast<double>(q.values[0])).epsilon(1e-4));
        for (size_t j = 1; j < 7; ++j) {
            CHECK(static_cast<double>(r.values[j]) == doctest::Approx(static_cast<double>(q.values[j])).epsilon(1e-4));
        }
    }

    TEST_CASE("the answer does not depend on the seed, and a path back gives the joints of the path out") {
        const SerialArm arm{design::serial_arm(railed<double>(-2.0, 2.0))};
        const Posture   posture{.joints = kWork<double>, .weights = {3.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
        const auto      home = arm.forward(kWork<double>);
        const auto      at = [&](int k) {
            Pose<double> p = home;
            p.translation[2] += 0.01 * k;
            p.translation[0] += 0.08 * damp::sin(0.2 * k);
            return p;
        };
        const auto                              near = arm.follow(kWork<double>, posture);
        const auto                              drifts = arm.follow(kWork<double>); // no posture: each answer is the nearest to the last
        damp::array<damp::array<double, 7>, 61> out{};
        damp::array<damp::array<double, 7>, 61> out_drifts{};
        for (int k = 0; k <= 60; ++k) {
            const auto q = near(at(k));
            const auto d = drifts(at(k));
            REQUIRE(q);
            REQUIRE(d);
            out[static_cast<size_t>(k)] = q.values;
            out_drifts[static_cast<size_t>(k)] = d.values;
        }
        double apart = 0.0;
        double apart_drifts = 0.0;
        for (int k = 60; k >= 0; --k) {
            const auto q = near(at(k));
            const auto d = drifts(at(k));
            REQUIRE(q);
            REQUIRE(d);
            for (size_t j = 0; j < 7; ++j) {
                apart = damp::max(apart, damp::abs(q.values[j] - out[static_cast<size_t>(k)][j]));
                apart_drifts = damp::max(apart_drifts, damp::abs(d.values[j] - out_drifts[static_cast<size_t>(k)][j]));
            }
        }
        CHECK(apart < 1e-10);
        CHECK(apart_drifts > 1e-5); // what a posture is for
    }

    TEST_CASE("a posture that moves along the path moves the rail evenly, and a planner takes it") {
        const SerialArm  arm{design::serial_arm(railed<double>(-2.0, 2.0))};
        const auto       home = arm.forward(kWork<double>);
        constexpr double kLength = 2.0;
        struct Station {
            Pose<double> tool{};
            double       rail{};
        };
        const auto stations = [&](double s) { // a wave along the rail, and the rail even along it
            Station out{.tool = home, .rail = s - (0.5 * kLength)};
            out.tool.translation[0] += 0.06 * damp::sin(2.0 * pi * s / 0.4);
            out.tool.translation[2] += out.rail;
            return out;
        };
        const auto follow = arm.follow(kWork<double>);
        const auto joints_at = [&](const Station& at) {
            auto joints = kWork<double>;
            joints[0] = at.rail;
            return follow(at.tool, {.joints = joints, .weights = {1e3, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}});
        };
        const design::JointLimits limits{.velocity = {1.0, 2.0, 2.0, 2.0, 4.0, 4.0, 4.0}, .acceleration = {2.0, 10.0, 10.0, 10.0, 40.0, 40.0, 40.0}};
        const auto                move = design::topp<128>(stations, joints_at, kLength, limits);
        REQUIRE(move);
        for (size_t i = 0; i < 128; ++i) {
            CHECK(move.joints.position[i][0] == doctest::Approx(kLength * ((static_cast<double>(i) / 127.0) - 0.5)).epsilon(0.01));
        }
        CHECK(design::topp<128>([&](double s) { return stations(s).tool; }, arm.follow(kWork<double>, {.joints = kWork<double>}), kLength, limits));
    }

    TEST_CASE_TEMPLATE("a six-axis arm keeps its flange where the posture has it, as its tool may turn about itself", T, float, double) {
        const auto            six = damp::as<T>(design::arm_spherical_wrist(SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1}));
        const SerialArm<6, T> arm{six};
        damp::array<T, 6>     work{T(0.1), T(0.6), T(-0.9), T(0.2), T(0.8), T(0.1)};
        const Pose<T>         tool = arm.forward({T(0.3), T(0.7), T(-0.8), T(0.1), T(0.9), T(-1.2)});
        const ToolAim<T>      target{.point = tool.translation, .direction = tool.orientation.rotate(Vec3<T>{T{0}, T{0}, T{2}})};
        const auto            q = arm.inverse(target, work, {.joints = work});
        REQUIRE(q);
        CHECK(static_cast<double>(q.values[5]) == doctest::Approx(0.1).epsilon(1e-5)); // the last axis is the tool's: it need not move at all
        const Pose<T> got = arm.forward(q.values);
        CHECK(got.translation.distance(tool.translation) < T(2e3) * eps<T>());
        CHECK(got.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}}).dot(tool.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}})) > T{1} - (T(64) * eps<T>()));
    }

    TEST_CASE_TEMPLATE("an arm with no spare joint gives its one answer, whatever the posture", T, float, double) {
        const SerialArm<4, T>   arm{damp::as<T>(design::scara_arm(SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15}))};
        const damp::array<T, 4> there{T(0.3), T(1.2), T(0.07), T(-1.0)};
        const auto              q = arm.inverse(arm.forward(there), {T(0.1), T(0.9), T(0), T(-0.7)}, {.joints = {T(1), T(1), T(0), T(1)}}, TaskAxes::position_yaw());
        REQUIRE(q);
        for (size_t j = 0; j < 4; ++j) {
            CHECK(static_cast<double>(q.values[j]) == doctest::Approx(static_cast<double>(there[j])).epsilon(1e-4));
        }
    }

    TEST_CASE_TEMPLATE("a joint that turns all the way round takes the short way to the posture", T, float, double) {
        DHChain<3, T> planar{}; // the position alone in a plane: one spare joint, each of them free to turn
        for (auto& joint : planar.joints) {
            joint.a = T(0.3);
        }
        const SerialArm<3, T>   arm{design::serial_arm(planar)};
        const damp::array<T, 3> there{T(3.1), T(0.5), T(0.4)};
        const auto              q = arm.inverse(arm.forward(there), there, {.joints = {T(-3.1), T(0.5), T(0.4)}}, TaskAxes::position());
        REQUIRE(q);
        CHECK(damp::abs(damp::wrap_pi(q.values[0] - T(3.1))) < T(0.1)); // 0.08 rad through ±π, and not 6.2 rad back
        CHECK(damp::abs(q.values[1] - T(0.5)) < T(0.2));
    }

    TEST_CASE_TEMPLATE("a target out of reach, a budget that runs out, and what cannot be read are refused", T, float, double) {
        const SerialArm<7, T> arm{design::serial_arm(railed<T>(-1.0, 1.0))};
        const Posture<7, T>   posture{.joints = kWork<T>};
        Pose<T>               target = arm.forward(kWork<T>);
        target.translation[2] += T(0.4);

        Pose<T> far = target;
        far.translation[0] = T(3);
        const auto lost = arm.inverse(far, kWork<T>, posture);
        CHECK(lost.status == SolutionStatus::not_converged);
        CHECK(lost.residual > T(1));

        // Short of the posture, the tool is at the target already, and the residual says so
        const auto whole = arm.inverse(target, kWork<T>, posture);
        REQUIRE(whole);
        bool early = false;
        for (size_t steps = 1; steps < 40; ++steps) {
            const auto part = arm.inverse(target, kWork<T>, posture, {}, {.iterations = steps, .tolerance = T(1e-4)});
            early = early || (part.status == SolutionStatus::not_converged && part.residual <= T(1e-4));
        }
        CHECK(early);
        CHECK(arm.inverse(target, kWork<T>, posture, {}, {.damping = T{0}})); // takes the least damping that T can use

        const T nan = test::runtime_nan<T>();
        for (const T bad : {nan, T{0}, T{-1}, test::runtime_inf<T>()}) {
            Posture<7, T> wrong = posture;
            wrong.weights[2] = bad;
            CHECK_FALSE(wrong.valid());
            CHECK(arm.inverse(target, kWork<T>, wrong).status == SolutionStatus::invalid);
        }
        Posture<7, T> wrong = posture;
        wrong.joints[1] = nan;
        CHECK(arm.inverse(target, kWork<T>, wrong).status == SolutionStatus::invalid);
        auto seed = kWork<T>;
        seed[3] = nan;
        CHECK(arm.inverse(target, seed, posture).status == SolutionStatus::invalid);
        CHECK(arm.inverse(target, kWork<T>, posture, {}, {.damping = nan}).status == SolutionStatus::invalid);
        CHECK(arm.inverse(ToolAim<T>{.point = target.translation}, kWork<T>, posture).status == SolutionStatus::invalid);
        CHECK(SerialArm<7, T>{}.inverse(target, kWork<T>, posture).status == SolutionStatus::invalid);
    }

    TEST_CASE("a posture deduces its size and its scalar, and the inverse runs at compile time") {
        constexpr Posture one{.joints = {0.1, 0.2, 0.3}};
        static_assert(damp::is_same_v<decltype(one), const Posture<3, double>> && one.weights[2] == 1.0);
        constexpr Posture two{.joints = {0.1F, 0.2F, 0.3F}, .weights = {1, 2, 3}};
        static_assert(damp::is_same_v<decltype(two), const Posture<3, float>> && two.weights[2] == 3.0F);
        constexpr Posture three{.joints = kWork<double>, .weights = {3.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
        static_assert(damp::is_same_v<decltype(three), const Posture<7, double>>);
        static_assert(damp::is_same_v<decltype(three.as<float>()), Posture<7, float>> && three.as<float>().weights[0] == 3.0F);

        // Three equal links in a plane that hold a point, near a posture that holds it already
        constexpr DHChain<3>   kPlanar{.joints = {{{.a = 0.3, .lower = -2.0, .upper = 2.0}, {.a = 0.3, .lower = -2.0, .upper = 2.0}, {.a = 0.3, .lower = -2.0, .upper = 2.0}}}};
        constexpr SerialArm    kArm{design::serial_arm(kPlanar)};
        constexpr Pose<double> kThere = kArm.forward({0.2, 0.5, 0.4});
        constexpr auto         kBack = kArm.inverse(kThere, {0.25, 0.45, 0.4}, Posture{.joints = {0.2, 0.5, 0.4}}, TaskAxes::position(), {.tolerance = 1e-6});
        static_assert(kBack && damp::abs(kBack.values[0] - 0.2) < 1e-5 && damp::abs(kBack.values[1] - 0.5) < 1e-5 && damp::abs(kBack.values[2] - 0.4) < 1e-5);
    }
}

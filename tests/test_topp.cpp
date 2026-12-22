// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "joint_limits.hpp"
#include "nonfinite.hpp"
#include "segment_probe.hpp"
#include "ulps.hpp"

using namespace damp;
using namespace damp::trajectory;
using damp::test::joint_limits;

namespace {

constexpr auto kReached = kinematics::SolutionStatus::ok;

// ToppResult::path as it was before the binary search: advance k from 0 while the next grid
// point's arrival time is at or before t. The oracle the lookup must reproduce, to rounding.
template<size_t NJoints, size_t NGrid, typename T>
TrajectoryState<T> at_by_linear_scan(const design::ToppResult<NJoints, NGrid, T>& p, T t) {
    TrajectoryState<T> out{};
    if (!p.success) {
        return out;
    }
    if (t <= T{0}) {
        out.velocity = p.speed[0];
        return out;
    }
    if (t >= p.duration) {
        out.position = p.joints.length;
        out.velocity = p.speed[NGrid - 1];
        return out;
    }
    size_t k = 0;
    while (k + 1 < NGrid && p.time[k + 1] <= t) {
        ++k;
    }
    const T dt = p.time[k + 1] - p.time[k];
    const T tau = t - p.time[k];
    const T sddot = (dt > T{0}) ? (p.speed[k + 1] - p.speed[k]) / dt : T{0};
    out.position = (static_cast<T>(k) * p.joints.cell) + (p.speed[k] * tau) + (static_cast<T>(0.5) * sddot * tau * tau);
    out.velocity = p.speed[k] + (sddot * tau);
    out.acceleration = sddot;
    return out;
}

template<size_t NJoints, size_t NGrid, typename T>
void check_at_matches_linear_scan(const design::ToppResult<NJoints, NGrid, T>& p) {
    REQUIRE(p.success);
    const std::vector<T> starts(p.time.begin(), p.time.end() - 1);
    const T              fastest = *std::max_element(p.speed.begin(), p.speed.end());
    for (const T t : damp::test::segment_probe_times(starts, p.duration)) {
        CAPTURE(t);
        const TrajectoryState<T> got = p.path(t);
        const TrajectoryState<T> want = at_by_linear_scan(p, t);
        // the same segment, to the rounding of two copies of its formula
        CHECK(damp::test::within_ulps(got.position, want.position, T{8}, p.joints.length));
        CHECK(damp::test::within_ulps(got.velocity, want.velocity, T{8}, fastest));
        CHECK(damp::test::within_ulps(got.acceleration, want.acceleration));
    }
}

// Task point is just a 3-vector; IK is the identity onto the first NJoints axes,
// so a "task path" is also the joint path and the geometry is transparent.

// Straight 1-joint path q(s) = s + 0.3 along x, in float.
struct Path1f {
    [[nodiscard]] Vec3<float> operator()(float s) const { return Vec3<float>{s + 0.3F, 0.0F, 0.0F}; }
};
struct Ik1f {
    [[nodiscard]] kinematics::JointSolution<1, float> operator()(const Vec3<float>& p) const {
        return {damp::array<float, 1>{p[0]}, kReached};
    }
};

// Straight 1-joint path q(s) = s along x.
struct Path1 {
    [[nodiscard]] Vec3<double> operator()(double s) const { return Vec3<double>{s, 0.0, 0.0}; }
};
struct Ik1 {
    [[nodiscard]] kinematics::JointSolution<1, double> operator()(const Vec3<double>& p) const {
        return {damp::array<double, 1>{p[0]}, kReached};
    }
};

// Straight 2-joint diagonal path.
struct Path2 {
    [[nodiscard]] Vec3<double> operator()(double s) const { return Vec3<double>{s, 0.5 * s, 0.0}; }
};
struct Ik2 {
    [[nodiscard]] kinematics::JointSolution<2, double> operator()(const Vec3<double>& p) const {
        return {damp::array<double, 2>{p[0], p[1]}, kReached};
    }
};

// Curved 2-joint path: a circular arc, q = (r cos θ, r sin θ), θ = s/r. Exercises
// the curvature (acceleration-MVC) handling — q'' ≠ 0.
struct ArcPath {
    double                     r{1.0};
    [[nodiscard]] Vec3<double> operator()(double s) const {
        const double th = s / r;
        return Vec3<double>{r * std::cos(th), r * std::sin(th), 0.0};
    }
};
using IkArc = Ik2;

// The joints' use of their limits at 601 times over the move: 1, to rounding, between the grid points too.
template<typename Move, size_t NJoints>
void check_within_limits(const Move& m, const damp::array<TrajectoryLimits<double>, NJoints>& lim) {
    const auto use = damp::test::limit_use(m, lim, 600);
    CHECK(use.velocity <= 1.0 + 1e-9);
    CHECK(use.acceleration <= 1.0 + 1e-9);
}

} // namespace

TEST_SUITE("topp") {

    TEST_CASE("single-joint straight path matches the analytic trapezoid time") {
        const auto lim = joint_limits<double>({1.0}, {2.0});

        // L = 2, vmax = 1, amax = 2 ⇒ trapezoidal (cruise reached): t = L/v + v/a.
        const double L = 2.0;
        const auto   m = Trajectory{design::topp<256>(Path1{}, Ik1{}, L, lim)};
        REQUIRE(m.valid());
        const double t_expected = (L / 1.0) + (1.0 / 2.0); // 2.5
        CHECK(m.duration() == doctest::Approx(t_expected).epsilon(0.01));
        check_within_limits(m, lim);
    }

    TEST_CASE("single-joint short path matches the analytic triangular time") {
        const auto lim = joint_limits<double>({1.0}, {2.0});

        // L = 0.2 < vmax²/amax = 0.5 ⇒ triangular: t = 2·sqrt(L/amax).
        const double L = 0.2;
        const auto   m = Trajectory{design::topp<256>(Path1{}, Ik1{}, L, lim)};
        REQUIRE(m.valid());
        const double t_expected = 2.0 * std::sqrt(L / 2.0);
        CHECK(m.duration() == doctest::Approx(t_expected).epsilon(0.02));
        // The cruise speed is never reached.
        CHECK(m.profile().speed[128] < 1.0);
    }

    TEST_CASE("profile is a valid schedule: monotone s and strictly increasing time") {
        const auto lim = joint_limits<double>({1.0, 1.0}, {3.0, 3.0});
        const auto m = Trajectory{design::topp<128>(Path2{}, Ik2{}, 1.5, lim)};
        REQUIRE(m.valid());
        const auto& pr = m.profile();
        for (size_t i = 0; i + 1 < 128; ++i) {
            CHECK(pr.path(pr.time[i + 1]).position > pr.path(pr.time[i]).position);
            CHECK(pr.time[i + 1] > pr.time[i]);
        }
        CHECK(pr.time[127] == doctest::Approx(pr.duration));
        // y-axis joint moves at half the rate ⇒ x-joint velocity is binding.
        check_within_limits(m, lim);
    }

    TEST_CASE("curved path: acceleration-MVC keeps joints within limits through the arc") {
        const auto   lim = joint_limits<double>({2.0, 2.0}, {1.5, 1.5});
        ArcPath      arc{0.8};
        const double arc_len = 0.8 * (3.14159265358979 / 2.0); // quarter circle
        const auto   m = Trajectory{design::topp<400>(arc, IkArc{}, arc_len, lim)};
        REQUIRE(m.valid());
        // Centripetal term q'' ≠ 0 makes acceleration the binding constraint.
        check_within_limits(m, lim);
    }

    TEST_CASE("TOPP is faster than the design::cartesian_move on the same path") {
        const auto   lim = joint_limits<double>({1.0, 1.0}, {2.0, 2.0});
        const double L = 1.5;

        TrajectoryLimits<double> path_limits{};
        path_limits.max_velocity = 1.0;
        path_limits.max_acceleration = 2.0;
        path_limits.max_deceleration = 2.0;
        path_limits.max_jerk = 20.0;

        const auto topp = Trajectory{design::topp<256>(Path2{}, Ik2{}, L, lim)};
        const auto cart = Trajectory{design::cartesian_move<128>(Path2{}, Ik2{}, L, path_limits, lim)};
        REQUIRE(topp.valid());
        REQUIRE(cart.valid());

        // Pointwise-optimal bang-bang beats the single-global-scale jerk-limited move.
        CHECK(topp.duration() < cart.duration());
        // Both must respect the joint limits.
        check_within_limits(topp, lim);
    }

    TEST_CASE("boundary path speeds are honoured") {
        const auto lim = joint_limits<double>({2.0}, {3.0});

        // Start already moving; end at rest. The start speed shortens the move
        // versus rest-to-rest.
        const auto moving = Trajectory{design::topp<256>(Path1{}, Ik1{}, 2.0, lim, {.start = 1.0})};
        const auto rest = Trajectory{design::topp<256>(Path1{}, Ik1{}, 2.0, lim)};
        REQUIRE(moving.valid());
        REQUIRE(rest.valid());

        CHECK(moving.profile().speed[0] == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(moving.eval(0.0)[0].velocity == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(moving.duration() < rest.duration());
        check_within_limits(moving, lim);
    }

    TEST_CASE("invalid configuration is reported, not silently accepted") {
        const auto bad = joint_limits<double>({0.0}, {1.0});
        const auto m = Trajectory{design::topp<64>(Path1{}, Ik1{}, 1.0, bad)};
        CHECK_FALSE(m.valid());

        const auto ok = joint_limits<double>({1.0}, {1.0});
        const auto zero_len = Trajectory{design::topp<64>(Path1{}, Ik1{}, 0.0, ok)};
        CHECK_FALSE(zero_len.valid());
    }

    TEST_CASE("profile lookup by binary search reproduces the linear scan") {
        // 1, 2, 63 and 100 grid cells; the arc's curvature makes the cell durations uneven.
        // Probes at, beside and between the arrival times, before the start and past the end.
        const auto    lim = joint_limits<double>({1.0, 1.5}, {2.0, 3.0});
        const ArcPath arc{0.6};

        const auto two = Trajectory{design::topp<2>(Path2{}, Ik2{}, 1.0, lim, {.start = 0.5, .end = 0.2})};
        const auto three = Trajectory{design::topp<3>(Path2{}, Ik2{}, 1.0, lim)};
        const auto sixty_four = Trajectory{design::topp<64>(arc, IkArc{}, 1.5, lim)};
        const auto hundred_one = Trajectory{design::topp<101>(arc, IkArc{}, 1.5, lim, {.start = 0.3})};
        check_at_matches_linear_scan(two.profile());
        check_at_matches_linear_scan(three.profile());
        check_at_matches_linear_scan(sixty_four.profile());
        check_at_matches_linear_scan(hundred_one.profile());

        // The joints are read at the path coordinate; on the straight path q = (s, s/2).
        const auto&               p = three.profile();
        const std::vector<double> starts(p.time.begin(), p.time.end() - 1);
        for (const double t : damp::test::segment_probe_times(starts, p.duration)) {
            CAPTURE(t);
            const double s = std::clamp(at_by_linear_scan(p, t).position, 0.0, p.joints.length);
            const auto   q = three.eval(t);
            CHECK(q[0].position == doctest::Approx(s).epsilon(1e-15).scale(1.0));
            CHECK(q[1].position == doctest::Approx(0.5 * s).epsilon(1e-15).scale(1.0));
        }
    }

    TEST_CASE("an unreachable boundary speed is refused, not lowered") {
        const auto lim = joint_limits<double>({2.0}, {1.0});
        const auto too_short = Trajectory{design::topp<128>(Path1{}, Ik1{}, 0.5, lim, {.start = 1.8})}; // 1.62 needed to stop
        CHECK_FALSE(too_short.valid());
        CHECK(too_short.profile().status == design::DesignStatus::invalid_parameter);
        const auto too_fast = Trajectory{design::topp<128>(Path1{}, Ik1{}, 5.0, lim, {.start = 3.0})}; // above vmax
        CHECK_FALSE(too_fast.valid());
        const auto end_fast = Trajectory{design::topp<128>(Path1{}, Ik1{}, 0.5, lim, {.end = 1.8})};
        CHECK_FALSE(end_fast.valid());
        // A failed move holds the path start.
        CHECK(too_short.eval(0.3)[0].position == doctest::Approx(0.0));
        CHECK(too_short.eval(0.3)[0].velocity == 0.0);
    }

    TEST_CASE("coarse grid: joint accelerations stay within the limits at both cell ends") {
        const auto   lim = joint_limits<double>({2.0, 2.0}, {1.5, 1.5});
        ArcPath      arc{0.8};
        const double arc_len = 0.8 * (3.14159265358979 / 2.0);
        const auto   m = Trajectory{design::topp<16>(arc, IkArc{}, arc_len, lim)};
        REQUIRE(m.valid());
        check_within_limits(m, lim);
    }

    TEST_CASE("float move matches the double timing; the clock stops at the end") {
        const auto limf = joint_limits<float>({1.0F}, {2.0F});
        auto       m = Trajectory{design::topp<256>(Path1f{}, Ik1f{}, 2.0F, limf)};
        REQUIRE(m.valid());
        CHECK(m.duration() == doctest::Approx(2.5).epsilon(0.01)); // L/v + v/a
        for (int k = 0; k < 4000; ++k) {
            (void)m.step(1e-3F);
        }
        CHECK(m.time() == m.duration());
        (void)m.step(-100.0F);
        CHECK(m.time() == m.duration());
    }

    TEST_CASE("what is not finite is refused, and a path the IK does not reach") {
        const double nan = damp::test::runtime_nan<double>();
        const double inf = damp::test::runtime_inf<double>();
        const auto   lim = joint_limits<double>({1.0}, {2.0});
        for (const double bad : {nan, inf, -inf}) {
            CHECK_FALSE(Trajectory{design::topp<32>(Path1{}, Ik1{}, bad, lim)}.valid());
            CHECK_FALSE(Trajectory{design::topp<32>(Path1{}, Ik1{}, 1.0, lim, {.start = bad})}.valid());
            CHECK_FALSE(Trajectory{design::topp<32>(Path1{}, Ik1{}, 1.0, lim, {.end = bad})}.valid());
            CHECK_FALSE(Trajectory{design::topp<32>(Path1{}, Ik1{}, 1.0, joint_limits<double>({1.0}, {bad}))}.valid());
        }
        const auto reach = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{damp::array<double, 1>{p[0]}, (p[0] < 0.7) ? kReached : kinematics::SolutionStatus::out_of_reach}; };
        const auto m = Trajectory{design::topp<32>(Path1{}, reach, 1.0, lim)};
        CHECK_FALSE(m.valid());
        CHECK_FALSE(m.profile().joints.reachable);
        CHECK(m.profile().status == design::DesignStatus::invalid_parameter);
        CHECK(m.eval(0.5)[0].position == 0.0);

        auto moving = Trajectory{design::topp<32>(Path1{}, Ik1{}, 1.0, lim)};
        (void)moving.step(nan);
        (void)moving.step(inf);
        CHECK(moving.time() == 0.0);
    }

    TEST_CASE("the inverse kinematics runs at design only, and a design in double keeps its limits in float") {
        int        calls = 0;
        const auto arc = ArcPath{0.8};
        const auto counted = [&calls](const Vec3<double>& p) {
            ++calls;
            return Ik2{}(p);
        };
        const auto lim = joint_limits<double>({2.0, 2.0}, {1.5, 1.5});
        const auto res = design::topp<64>(arc, counted, 1.2, lim);
        REQUIRE(res.success);
        CHECK(calls == 127); // the grid, and midway between its points
        CHECK(res.joints.position_error[0] < 1e-8);
        Trajectory move{res.as<float>()};
        for (int k = 0; k < 100; ++k) {
            (void)move.step(0.01F);
        }
        CHECK(calls == 127);
        const auto use = damp::test::limit_use(move, joint_limits<float>({2.0F, 2.0F}, {1.5F, 1.5F}), 1777);
        CHECK(use.velocity <= 1.0 + 1e-4);
        CHECK(use.acceleration <= 1.0 + 1e-4);
        CHECK(use.acceleration > 0.99);
    }

    TEST_CASE("a joint's lower acceleration limit holds both ways") {
        damp::array<TrajectoryLimits<double>, 1> lim{{{.max_velocity = 1.0, .max_acceleration = 2.0, .max_deceleration = 4.0}}};
        const double                             slow = design::topp<64>(Path1{}, Ik1{}, 2.0, lim).duration;
        lim[0] = {.max_velocity = 1.0, .max_acceleration = 4.0, .max_deceleration = 2.0};
        CHECK(design::topp<64>(Path1{}, Ik1{}, 2.0, lim).duration == slow);
        lim[0].max_deceleration = 0.0; // left out
        CHECK(design::topp<64>(Path1{}, Ik1{}, 2.0, lim).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("the same move in any length unit takes the same time, in float") {
        for (const float unit : {1e-6f, 1e-3f, 1.0f, 1e3f}) {
            CAPTURE(unit);
            const auto lim = joint_limits<float>({unit}, {2.0f * unit});
            const auto path = [](float s) { return Vec3<float>{s, 0.0f, 0.0f}; };
            const auto m = Trajectory{design::topp<256>(path, Ik1f{}, 2.0f * unit, lim)};
            REQUIRE(m.valid());
            CHECK(m.duration() == doctest::Approx(2.5).epsilon(0.01));
        }
    }

    TEST_CASE_TEMPLATE("a turnaround, where no joint moves along the path, is passed at its acceleration ceiling", T, float, double) {
        // q(s) = sin s through s = π/2, where q' = 0 and |q''| = 1: the path speed there is at most √a_max,
        // whatever the size of a_max.
        for (const double a_max : {1e-2, 1.0, 50.0, 5e3}) {
            CAPTURE(a_max);
            const auto path = [](T s) { return Vec3<T>{damp::sin(s), T{0}, T{0}}; };
            const auto ik = [](const Vec3<T>& p) { return kinematics::JointSolution<1, T>{damp::array<T, 1>{p[0]}, kReached}; };

            const auto lim = joint_limits<T>({static_cast<T>(10.0 * std::sqrt(a_max))}, {static_cast<T>(a_max)});
            const auto m = Trajectory{design::topp<129>(path, ik, damp::numbers::pi_v<T>, lim)};
            REQUIRE(m.valid());
            // There q̈ = q''·ṡ², so ṡ² = a_max: the joint brakes into the turnaround and leaves it at −a_max.
            const double x_mid = static_cast<double>(m.profile().speed[64] * m.profile().speed[64]);
            CHECK(x_mid <= a_max * 1.01);
            CHECK(x_mid >= a_max * 0.9);
        }
    }

    TEST_CASE_TEMPLATE("random curved paths are all timed, each joint within its limits at every time", T, float, double) {
        uint32_t   rng = 2024u;
        const auto uniform = [&rng](double lo, double hi) {
            rng = (rng * 1664525u) + 1013904223u;
            return lo + ((hi - lo) * static_cast<double>(rng >> 8) / static_cast<double>(1u << 24));
        };
        int    refused = 0;
        double used = 0.0;
        int    stopped = 0;
        for (int trial = 0; trial < 300; ++trial) {
            damp::array<T, 3>                   amp{};
            damp::array<T, 3>                   freq{};
            damp::array<T, 3>                   phase{};
            damp::array<T, 3>                   slope{};
            damp::array<TrajectoryLimits<T>, 3> lim{};
            for (size_t j = 0; j < 3; ++j) {
                amp[j] = static_cast<T>(uniform(0.1, 1.0));
                freq[j] = static_cast<T>(uniform(0.5, 8.0));
                phase[j] = static_cast<T>(uniform(0.0, 6.28));
                slope[j] = static_cast<T>(uniform(-1.0, 1.0));
                lim[j].max_velocity = static_cast<T>(uniform(0.5, 5.0));
                lim[j].max_acceleration = static_cast<T>(uniform(0.5, 10.0));
                lim[j].max_deceleration = lim[j].max_acceleration;
            }
            const auto path = [&](T s) {
                Vec3<T> q{};
                for (size_t j = 0; j < 3; ++j) {
                    q[j] = (amp[j] * damp::sin((freq[j] * s) + phase[j])) + (slope[j] * s);
                }
                return q;
            };
            const auto ik = [](const Vec3<T>& p) { return kinematics::JointSolution<3, T>{damp::array<T, 3>{p[0], p[1], p[2]}, kReached}; };
            const auto m = Trajectory{design::topp<40>(path, ik, T{2}, lim)};
            refused += m.valid() ? 0 : 1;
            for (size_t i = 1; m.valid() && i < 39; ++i) {
                stopped += (m.profile().speed[i] < static_cast<T>(1e-3)) ? 1 : 0;
            }
            const auto use = damp::test::limit_use(m, lim, 977); // 25 times a cell, none a grid point
            used = std::max({used, use.velocity, use.acceleration});
        }
        CHECK(refused == 0);
        CHECK(used <= 1.0 + (64.0 * 40.0 * static_cast<double>(damp::numeric_limits<T>::epsilon()))); // a slope's rounding is NGrid ulps of a position
        CHECK(used > 0.99);
        CHECK(stopped == 0); // rest to rest, and nowhere else
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <utility>

#include "damp/backend.hpp"
#include "damp/kinematics/machine_maps.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "joint_limits.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;
using damp::detail::AxisLimits;
using damp::test::joint_limits;

namespace {

// Two machines' maps, and their inverse kinematics: a CoreXY gantry's belts
// (a = x + y, b = x - y) and a polar table (r, theta).
constexpr auto kReached = kinematics::SolutionStatus::ok;

auto corexy_ik = [](const Vec3<double>& p) {
    return kinematics::JointSolution<2, double>{damp::array<double, 2>{p[0] + p[1], p[0] - p[1]}, kReached};
};
auto corexy_fk = [](const auto& st) {
    return std::pair<double, double>{0.5 * (st[0].position + st[1].position), 0.5 * (st[0].position - st[1].position)};
};
auto polar_ik = [](const Vec3<double>& p) {
    return kinematics::JointSolution<2, double>{damp::array<double, 2>{std::hypot(p[0], p[1]), std::atan2(p[1], p[0])}, kReached};
};
auto polar_fk = [](const auto& st) {
    return std::pair<double, double>{st[0].position * std::cos(st[1].position), st[0].position * std::sin(st[1].position)};
};
// Polar IK that declares points outside a radius unreachable (a circular
// workspace), to exercise the move's reachability propagation.
auto polar_ik_bounded = [](const Vec3<double>& p) {
    const auto a = polar_ik(p);
    return kinematics::JointSolution<2, double>{a.values, (a.values[0] <= 100.0) ? kReached : kinematics::SolutionStatus::out_of_reach};
};

// Largest deviation of a reconstructed tool point from the straight line A->B
// (i.e. is the path preserved?). fwd maps joints back to the (x, y) tool point.
template<typename Move, typename Fwd>
double max_path_deviation(const Move& mv, const Vec3<double>& A, const Vec3<double>& B, Fwd fwd) {
    Vec3<double>       d = B - A;
    const double       L = d.norm();
    const Vec3<double> u = d / L;
    double             worst = 0.0;
    const int          N = 400;
    for (int k = 0; k <= N; ++k) {
        const auto   st = mv.eval(mv.duration() * k / N);
        const auto   xy = fwd(st); // {x, y}
        const double ex = xy.first - A[0], ey = xy.second - A[1];
        // perpendicular distance to the line = |cross((ex,ey), u)|
        worst = std::max(worst, std::abs((ex * u[1]) - (ey * u[0])));
    }
    return worst;
}

} // namespace

TEST_SUITE("cartesian_move") {

    TEST_CASE("CoreXY straight line: path preserved, motors derated to their limit") {
        const Vec3<double>       A{-50.0, 30.0, 0.0};
        const Vec3<double>       B{50.0, -30.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({120.0, 120.0}, {2000.0, 2000.0});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{200.0, 800.0, 800.0, 8000.0}, jl)};
        REQUIRE(mv.valid());
        REQUIRE(mv.profile().joints.reachable);

        // Endpoints are exactly IK(A) and IK(B).
        const auto s0 = mv.eval(0.0);
        CHECK(s0[0].position == doctest::Approx(-20.0)); // a = x+y = -50+30
        CHECK(s0[1].position == doctest::Approx(-80.0)); // b = x-y = -50-30
        const auto sf = mv.eval(mv.duration());
        CHECK(sf[0].position == doctest::Approx(20.0));
        CHECK(sf[1].position == doctest::Approx(80.0));

        // Path preserved: tool stays exactly on the line.
        const double dev = max_path_deviation(mv, A, B, corexy_fk);
        CHECK(dev < 1e-9);

        // Motor velocities respect the cap, and the binding motor (b) hits it.
        double max_va = 0.0, max_vb = 0.0;
        for (int k = 0; k <= 1000; ++k) {
            const auto st = mv.eval(mv.duration() * k / 1000.0);
            max_va = std::max(max_va, std::abs(st[0].velocity));
            max_vb = std::max(max_vb, std::abs(st[1].velocity));
        }
        CHECK(max_va <= 120.0 + 1e-9);
        CHECK(max_vb <= 120.0 + 1e-9);
        CHECK(max_vb == doctest::Approx(120.0).epsilon(2e-3)); // b is the constraint
        CHECK(max_va < 120.0);                                 // a has headroom
        CHECK(mv.profile().scale > 1.0);                       // genuinely derated
    }

    TEST_CASE("CoreXY: generous joint limits => no derate (K = 1, feed-limited)") {
        const Vec3<double>       A{0.0, 0.0, 0.0};
        const Vec3<double>       B{40.0, 30.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({1e4, 1e4}, {1e6, 1e6});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{50.0, 400.0, 400.0, 4000.0}, jl)};
        REQUIRE(mv.valid());
        CHECK(mv.profile().scale == doctest::Approx(1.0)); // joints never bind -> path feed governs
    }

    TEST_CASE("Polar straight line near the origin: huge derate, path still exact") {
        // Skims the origin (closest approach ~2.5 mm) — θ swings fast but stays
        // continuous (a line *through* the origin is a genuine atan2 branch cut).
        const Vec3<double>       A{-50.0, 20.0, 0.0};
        const Vec3<double>       B{50.0, -15.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({500.0, 4.0}, {5000.0, 80.0});
        // θ turns over about 5 mm of a 106 mm line, so the grid is fine: a point every 0.05 mm.
        const auto mv = Trajectory{test::cartesian_move<2049>(path, polar_ik, path.length(), AxisLimits<double>{300.0, 2000.0, 2000.0, 20000.0}, jl)};
        REQUIRE(mv.valid());

        // Path preserved despite the polar nonlinearity.
        const double dev = max_path_deviation(mv, A, B, polar_fk);
        CHECK(dev < 1e-6);

        // theta-rate honored everywhere; the near-origin pass forces a big slow-down.
        double max_w = 0.0;
        for (int k = 0; k <= 4000; ++k) {
            const auto st = mv.eval(mv.duration() * k / 4000.0);
            max_w = std::max(max_w, std::abs(st[1].velocity));
        }
        CHECK(max_w <= 4.0 + 1e-9);
        CHECK(mv.profile().scale > 2.0); // strongly derated by the singularity skim
    }

    TEST_CASE("analytic joint velocity matches finite-difference of position") {
        const Vec3<double>       A{-40.0, 25.0, 0.0};
        const Vec3<double>       B{40.0, -20.0, 0.0}; // skims, doesn't cross, the origin
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({80.0, 3.0}, {1500.0, 60.0});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, polar_ik, path.length(), AxisLimits<double>{250.0, 1500.0, 1500.0, 15000.0}, jl)};
        REQUIRE(mv.valid());
        const double h = 1e-6;
        for (int k = 1; k < 40; ++k) {
            const double t = mv.duration() * k / 40.0;
            const auto   sp = mv.eval(t + h);
            const auto   sm = mv.eval(t - h);
            const auto   s = mv.eval(t);
            for (size_t i = 0; i < 2; ++i) {
                const double fd = (sp[i].position - sm[i].position) / (2 * h);
                CHECK(s[i].velocity == doctest::Approx(fd).epsilon(1e-4));
            }
        }
    }

    TEST_CASE("invalid inputs report failure") {
        const LinearPath<double>     path({0.0, 0.0, 0.0}, {10.0, 0.0, 0.0});
        const design::JointLimits<2> bad{}; // no limits
        const auto                   mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{100.0, 400.0, 400.0, 4000.0}, bad)};
        CHECK_FALSE(mv.valid());
    }

    TEST_CASE("acceleration is the binding constraint: motors derate to a_max") {
        // Same geometry as the velocity test, but velocity limits are made huge so
        // the acceleration cap binds instead. The slow-down then comes from the
        // sqrt(r_a) branch of K, and accel (∝ 1/K²) is what hits the limit.
        const Vec3<double>       A{-50.0, 30.0, 0.0};
        const Vec3<double>       B{50.0, -30.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({1e5, 1e5}, {500.0, 500.0});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{200.0, 800.0, 800.0, 8000.0}, jl)};
        REQUIRE(mv.valid());
        REQUIRE(mv.profile().joints.reachable);
        CHECK(mv.profile().scale > 1.0); // genuinely derated, by acceleration

        double max_aa = 0.0, max_ab = 0.0, max_va = 0.0, max_vb = 0.0;
        for (int k = 0; k <= 2000; ++k) {
            const auto st = mv.eval(mv.duration() * k / 2000.0);
            max_aa = std::max(max_aa, std::abs(st[0].acceleration));
            max_ab = std::max(max_ab, std::abs(st[1].acceleration));
            max_va = std::max(max_va, std::abs(st[0].velocity));
            max_vb = std::max(max_vb, std::abs(st[1].velocity));
        }
        // Acceleration cap honored; the binding motor (b) hits it, a has headroom.
        CHECK(max_aa <= 500.0 + 1e-8);
        CHECK(max_ab <= 500.0 + 1e-8);
        CHECK(max_ab == doctest::Approx(500.0).epsilon(5e-3)); // b is the constraint
        CHECK(max_aa < 500.0);                                 // a has headroom
        // Velocity is nowhere near its (huge) cap -> it really is accel-bound.
        CHECK(max_va < 1.0e3);
        CHECK(max_vb < 1.0e3);
    }

    TEST_CASE("reachability propagates from the IK over the swept path") {
        const auto               jl = joint_limits<double>({500.0, 8.0}, {5000.0, 160.0});
        const AxisLimits<double> pl{300.0, 2000.0, 2000.0, 20000.0};

        // A path that leaves the r <= 100 workspace is refused, and holds its start.
        const LinearPath<double> outside({10.0, 0.0, 0.0}, {200.0, 0.0, 0.0});
        const auto               mv_out = Trajectory{test::cartesian_move<128>(outside, polar_ik_bounded, outside.length(), pl, jl)};
        CHECK_FALSE(mv_out.valid());
        CHECK_FALSE(mv_out.profile().joints.reachable);
        CHECK(mv_out.eval(1.0)[0].position == 10.0);
        CHECK(mv_out.duration() == 0.0);

        // A path that stays inside the workspace is reachable.
        const LinearPath<double> inside({10.0, 0.0, 0.0}, {80.0, 0.0, 0.0});
        const auto               mv_in = Trajectory{test::cartesian_move<128>(inside, polar_ik_bounded, inside.length(), pl, jl)};
        CHECK(mv_in.valid());
        CHECK(mv_in.profile().joints.reachable);
    }

    TEST_CASE("a line's size and scalar come from its ends, in space or in the plane") {
        static_assert(damp::is_same_v<decltype(LinearPath{{0.5, -0.2, 0.25}, {0.3, 0.35, 0.3}}), LinearPath<double>>);
        static_assert(damp::is_same_v<decltype(LinearPath{{0.5f, -0.2f}, {0.3f, 0.35f}}), LinearPath<float, 2>>);
        static_assert(damp::is_same_v<decltype(LinearPath{{0, 0}, {3, 4}}), LinearPath<double, 2>>);
        static_assert(damp::is_same_v<decltype(LinearPath{Vec3<float>{}, Vec3<float>{}}), LinearPath<float>>);
        static_assert(damp::is_same_v<decltype(LinearPath{Vec2<double>{}, Vec2<double>{}}), LinearPath<double, 2>>);
        static_assert(LinearPath{{0, 0}, {3, 4}}.length() == 5.0);

        // A planar machine's inverse takes the plane's points as they are, and the move is the one in space at z = 0
        const auto   planar_ik = [](const Vec2<double>& p) { return corexy_ik({p[0], p[1], 0.0}); };
        const auto   limits = damp::test::joint_limits({60.0, 60.0}, {500.0, 500.0});
        const auto   plane = LinearPath{{10.0, 20.0}, {90.0, 60.0}};
        const auto   space = LinearPath{{10.0, 20.0, 0.0}, {90.0, 60.0, 0.0}};
        const auto   planar = design::topp<32>(plane, planar_ik, plane.length(), limits);
        const auto   spatial = design::topp<32>(space, corexy_ik, space.length(), limits);
        const double T = spatial.duration;
        REQUIRE(planar.success);
        REQUIRE(spatial.success);
        CHECK(planar.duration == doctest::Approx(T).epsilon(1e-12));
        CHECK(planar.eval(0.3 * T)[0].position == doctest::Approx(spatial.eval(0.3 * T)[0].position).epsilon(1e-12));
    }

    TEST_CASE("rest-to-rest: joints start and end at zero velocity and acceleration") {
        const Vec3<double>       A{-50.0, 30.0, 0.0};
        const Vec3<double>       B{50.0, -30.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({120.0, 120.0}, {2000.0, 2000.0});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{200.0, 800.0, 800.0, 8000.0}, jl)};
        REQUIRE(mv.valid());

        const auto s0 = mv.eval(0.0);
        const auto sf = mv.eval(mv.duration());
        for (size_t i = 0; i < 2; ++i) {
            CHECK(s0[i].velocity == doctest::Approx(0.0));
            CHECK(s0[i].acceleration == doctest::Approx(0.0));
            CHECK(sf[i].velocity == doctest::Approx(0.0));
            CHECK(sf[i].acceleration == doctest::Approx(0.0));
        }
    }

    TEST_CASE("analytic joint acceleration matches finite-difference of velocity") {
        // A vertical line well away from the origin: the polar IK is curved here
        // (q''(s) != 0), so this exercises *both* terms of q̈ = q''·ṡ² + q'·s̈.
        const Vec3<double>       A{60.0, -25.0, 0.0};
        const Vec3<double>       B{60.0, 35.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({120.0, 5.0}, {2000.0, 80.0});
        const auto               mv = Trajectory{test::cartesian_move<128>(path, polar_ik, path.length(), AxisLimits<double>{200.0, 1200.0, 1200.0, 15000.0}, jl)};
        REQUIRE(mv.valid());
        const double h = 1e-6;
        for (int k = 1; k < 40; ++k) {
            const double t = mv.duration() * k / 40.0;
            const auto   sp = mv.eval(t + h);
            const auto   sm = mv.eval(t - h);
            const auto   s = mv.eval(t);
            for (size_t i = 0; i < 2; ++i) {
                const double fd = (sp[i].velocity - sm[i].velocity) / (2 * h);
                // Absolute slack covers the jerk corners (acceleration is only C⁰);
                // relative term covers the larger-magnitude ramp samples.
                CHECK(std::abs(s[i].acceleration - fd) <= 5e-2 + (2e-3 * std::abs(s[i].acceleration)));
            }
        }
    }

    TEST_CASE("clock interface: step accumulates, done() latches, reset() rewinds") {
        const Vec3<double>       A{0.0, 0.0, 0.0};
        const Vec3<double>       B{40.0, 30.0, 0.0};
        const LinearPath<double> path(A, B);
        const auto               jl = joint_limits<double>({120.0, 120.0}, {2000.0, 2000.0});
        auto                     mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{200.0, 800.0, 800.0, 8000.0}, jl)};
        REQUIRE(mv.valid());
        const double D = mv.duration();

        CHECK(mv.time() == doctest::Approx(0.0));
        CHECK_FALSE(mv.done());

        mv.step(0.5 * D);
        CHECK(mv.time() == doctest::Approx(0.5 * D));
        CHECK_FALSE(mv.done());

        const auto last = mv.step(0.6 * D); // now past the end: the clock stops at duration
        CHECK(mv.time() == D);
        CHECK(mv.done());
        // step() is just eval() at the accumulated clock.
        const auto at_now = mv.eval(mv.time());
        for (size_t i = 0; i < 2; ++i) {
            CHECK(last[i].position == doctest::Approx(at_now[i].position));
        }

        mv.reset();
        CHECK(mv.time() == doctest::Approx(0.0));
        CHECK_FALSE(mv.done());
        // A fresh step matches a direct eval at the same time.
        const double dt = 0.25 * D;
        const auto   stepped = mv.step(dt);
        const auto   evaled = mv.eval(dt);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(stepped[i].position == doctest::Approx(evaled[i].position));
            CHECK(stepped[i].velocity == doctest::Approx(evaled[i].velocity));
        }
    }

    TEST_CASE("float move: no false derate from the finite-difference step") {
        struct PathF {
            [[nodiscard]] Vec3<float> operator()(float s) const { return Vec3<float>{s + 0.3F, 0.0F, 0.0F}; }
        };
        struct IkF {
            [[nodiscard]] kinematics::JointSolution<1, float> operator()(const Vec3<float>& p) const {
                return {damp::array<float, 1>{p[0]}, kReached};
            }
        };
        const auto jl = joint_limits<float>({1.0F}, {2.0F});
        const auto mv = Trajectory{test::cartesian_move<128>(PathF{}, IkF{}, 2.0F, AxisLimits<float>{1.0F, 2.0F, 2.0F, 20.0F}, jl)};
        REQUIRE(mv.valid());
        CHECK(mv.profile().scale == doctest::Approx(1.0F).epsilon(1e-3)); // the joint is the path
        float worst_a = 0.0F;
        for (int k = 0; k <= 200; ++k) {
            const auto st = mv.eval(mv.duration() * static_cast<float>(k) / 200.0F);
            worst_a = std::max(worst_a, std::abs(st[0].acceleration));
        }
        CHECK(worst_a <= 2.0F * 1.01F);
    }

    TEST_CASE_TEMPLATE("random curved paths keep each joint within its limits at every time, close to them", T, float, double) {
        uint32_t   rng = 77u;
        const auto uniform = [&rng](double lo, double hi) {
            rng = (rng * 1664525u) + 1013904223u;
            return static_cast<T>(lo + ((hi - lo) * static_cast<double>(rng >> 8) / static_cast<double>(1u << 24)));
        };
        double used = 0.0;
        double least = 1.0;
        for (int trial = 0; trial < 200; ++trial) {
            damp::array<T, 2> amp{uniform(0.1, 1.0), uniform(0.1, 1.0)};
            damp::array<T, 2> freq{uniform(0.5, 6.0), uniform(0.5, 6.0)};
            const auto        path = [&](T s) { return Vec3<T>{amp[0] * damp::sin(freq[0] * s), amp[1] * damp::cos(freq[1] * s), T{0}}; };
            const auto        ik = [](const Vec3<T>& p) { return kinematics::JointSolution<2, T>{damp::array<T, 2>{p[0], p[1]}, kReached}; };
            const auto        lim = joint_limits<T>({uniform(0.2, 1.0), uniform(0.2, 1.0)}, {uniform(0.2, 4.0), uniform(0.2, 4.0)});
            const Trajectory  mv{test::cartesian_move<64>(path, ik, T{2}, AxisLimits<T>{T{4}, T{20}, T{20}, T{200}}, lim)};
            REQUIRE(mv.valid());
            const auto use = damp::test::limit_use(mv, lim, 1789);
            used = std::max({used, use.velocity, use.acceleration});
            least = std::min(least, std::max(use.velocity, std::sqrt(use.acceleration)));
        }
        CHECK(used <= 1.0 + (64.0 * 64.0 * static_cast<double>(damp::numeric_limits<T>::epsilon()))); // a slope's rounding is NGrid ulps of a position
        CHECK(least > 0.9);                                                                           // how far above the greatest use its bound is, at worst
    }

    TEST_CASE("a failed move holds the path start") {
        const Vec3<double>           A{10.0, 5.0, 0.0};
        const Vec3<double>           B{40.0, 30.0, 0.0};
        const LinearPath<double>     path(A, B);
        const design::JointLimits<2> jl{}; // no limits
        const auto                   mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), AxisLimits<double>{200.0, 800.0, 800.0, 8000.0}, jl)};
        CHECK_FALSE(mv.valid());
        const auto q0 = corexy_ik(A);
        const auto st = mv.eval(0.5);
        CHECK(st[0].position == doctest::Approx(q0.values[0]));
        CHECK(st[1].position == doctest::Approx(q0.values[1]));
    }

    TEST_CASE("what is not finite is refused, and an IK that returns it reaches nothing") {
        const double             nan = damp::test::runtime_nan<double>();
        const double             inf = damp::test::runtime_inf<double>();
        const LinearPath<double> path({0.0, 0.0, 0.0}, {40.0, 30.0, 0.0});
        const AxisLimits<double> pl{200.0, 800.0, 800.0, 8000.0};
        const auto               jl = joint_limits<double>({120.0, 120.0}, {2000.0, 2000.0});
        for (const double bad : {nan, inf, -inf}) {
            auto l = jl;
            l.velocity[1] = bad;
            CHECK_FALSE(Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), pl, l)}.valid());
            CHECK_FALSE(Trajectory{test::cartesian_move<128>(path, corexy_ik, bad, pl, jl)}.valid());
            const auto broken = [bad](const Vec3<double>& p) {
                return kinematics::JointSolution<2, double>{damp::array<double, 2>{p[0], (p[0] > 20.0) ? bad : p[1]}, kReached};
            };
            const auto mv = Trajectory{test::cartesian_move<128>(path, broken, path.length(), pl, jl)};
            CHECK_FALSE(mv.valid());
            CHECK_FALSE(mv.profile().joints.reachable);
        }
        auto mv = Trajectory{test::cartesian_move<128>(path, corexy_ik, path.length(), pl, jl)};
        (void)mv.step(nan);
        (void)mv.step(inf);
        CHECK(mv.time() == 0.0);
    }

    TEST_CASE_TEMPLATE("a straight path ends at the end it was given, bit for bit, and so does a move along it", T, float, double) {
        const auto ik = [](const Vec3<T>& p) { return kinematics::JointSolution<3, T>{damp::array<T, 3>{p[0], p[1], p[2]}, kReached}; };
        const auto jl = joint_limits<T>({T{1}, T{1}, T{1}}, {T{100}, T{100}, T{100}});

        const AxisLimits<T> pl{T{1}, T{4}, T{4}, T{40}};
        std::mt19937        gen{618};

        std::uniform_real_distribution<double> coordinate{-2.0, 2.0};
        for (int i = 0; i < 200; ++i) {
            CAPTURE(i);
            Vec3<T> from{};
            Vec3<T> to{};
            for (size_t j = 0; j < 3; ++j) {
                from[j] = static_cast<T>(coordinate(gen));
                to[j] = static_cast<T>(coordinate(gen));
            }
            const LinearPath<T> path(from, to);
            const Vec3<T>       tip = path(path.length());
            const auto          mv = Trajectory{test::cartesian_move<8>(path, ik, path.length(), pl, jl)};
            REQUIRE(mv.valid());
            const auto last = mv.eval(mv.duration());
            const auto first = mv.eval(T{0});
            for (size_t j = 0; j < 3; ++j) {
                CHECK(tip[j] == to[j]);
                CHECK(last[j].position == to[j]);
                CHECK(first[j].position == from[j]);
            }
        }
    }

    TEST_CASE("a derated move ends at rest, whatever its slow-down rounds to") {
        // t/K at the end may round below the nominal duration, where the profile still decelerates.
        const auto ik = [](const Vec3<float>& p) { return kinematics::JointSolution<1, float>{damp::array<float, 1>{p[0]}, kReached}; };
        for (int i = 1; i < 200; ++i) {
            const LinearPath<float> path({0.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f});
            const AxisLimits<float> pl{1.0f, 4.0f, 4.0f, 40.0f};
            const auto              jl = joint_limits<float>({0.9f / (1.0f + (0.01f * static_cast<float>(i)))}, {100.0f});
            const auto              mv = Trajectory{test::cartesian_move<32>(path, ik, path.length(), pl, jl)};
            REQUIRE(mv.valid());
            CAPTURE(i);
            CHECK(mv.eval(mv.duration())[0].velocity == 0.0f);
            CHECK(mv.eval(mv.duration())[0].position == 1.0f);
        }
    }

    TEST_CASE_TEMPLATE("a path on which a joint jumps is refused, and one that goes on through a half turn is planned (#867)", T, float, double) {
        // A line behind a polar table's axis, where its angle passes ±π
        const LinearPath<T, 2> behind({T(-0.5), T(0.2)}, {T(-0.5), T(-0.2)});
        const auto             wraps = [](const Vec2<T>& p) { return kinematics::PolarMap<T>::inverse(p); };
        const auto             goes_on = [](const Vec2<T>& p) {
            auto q = kinematics::PolarMap<T>::inverse(p);
            q.values[1] += (q.values[1] < T{0}) ? T{2} * damp::numbers::pi_v<T> : T{0};
            return q;
        };
        // An elbow that changes side halfway
        const auto flips = [&](const Vec2<T>& p) {
            auto q = goes_on(p);
            q.values[0] = (p[1] > T(0.01)) ? q.values[0] : -q.values[0];
            return q;
        };
        // The same arm with a joint that hardly moves beside it, by no more than an inverse's own error
        const auto jitters = [&](const Vec2<T>& p) {
            const auto q = goes_on(p);
            const T    error = (static_cast<int>(p[1] * T{1000}) % 2 == 0) ? T(1e-5) : T(-1e-5);
            return kinematics::JointSolution<3, T>{{q.values[0], q.values[1], error}, q.status};
        };

        const auto          two = joint_limits<T>({T{2}, T{2}}, {T{10}, T{10}});
        const auto          three = joint_limits<T>({T{2}, T{2}, T{2}}, {T{10}, T{10}, T{10}});
        const AxisLimits<T> tool{T{1}, T{4}, T{4}, T{40}};
        const T             length = behind.length();

        const auto check = [&](const auto& refused) {
            CHECK(refused.status == design::DesignStatus::invalid_parameter);
            CHECK(refused.joints.reachable);
            CHECK(refused.joints.position_error[0] + refused.joints.position_error[1] > T(0.3));
            CHECK(refused.eval(T{1})[1].position == refused.joints.position[0][1]); // held at the start
        };
        check(design::topp<64>(behind, wraps, length, two));
        check(design::topp<8>(behind, wraps, length, two));
        check(design::topp<4>(behind, wraps, length, two));
        check(design::topp<64>(behind, flips, length, two));
        check(test::cartesian_move<64>(behind, wraps, length, tool, two));
        check(test::cartesian_move<64>(behind, flips, length, tool, two));

        CHECK(design::topp<64>(behind, goes_on, length, two).success);
        CHECK(design::topp<8>(behind, goes_on, length, two).success);
        CHECK(design::topp<4>(behind, goes_on, length, two).success);
        CHECK(test::cartesian_move<64>(behind, goes_on, length, tool, two).success);
        CHECK(design::topp<64>(behind, jitters, length, three).success);
    }

    TEST_CASE("a serial arm's joint that passes a half turn is refused, and planned with its angle kept near the last (#867)") {
        constexpr kinematics::SerialArm arm{design::arm_spherical_wrist(
            kinematics::SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1}
        )};
        const LinearPath                behind{{-0.5, 0.2, 0.5}, {-0.5, -0.2, 0.5}};
        const auto                      plan = [&](bool keep) {
            damp::array<double, 6> last{2.7, 2.4, 0.4, 0.0, -1.2, 0.0};
            const auto             ik = [&](const Vec3<double>& p) {
                auto q = arm.inverse({.translation = Translation3<double>(p)}, last, kinematics::TaskAxes::position());
                if (q && keep) {
                    for (size_t j = 0; j < 6; ++j) {
                        q.values[j] = last[j] + damp::wrap_pi(q.values[j] - last[j]);
                    }
                }
                last = q.values;
                return q;
            };
            constexpr design::JointLimits joints{.velocity = {2.0, 2.0, 2.0, 4.0, 4.0, 4.0}, .acceleration = {10.0, 10.0, 10.0, 20.0, 20.0, 20.0}};
            return design::topp<64>(behind, ik, behind.length(), joints);
        };
        CHECK(plan(false).status == design::DesignStatus::invalid_parameter);

        const auto move = plan(true);
        REQUIRE(move.success);
        double off = 0.0; // the tool's distance from the line
        for (int k = 0; k <= 200; ++k) {
            const auto             state = move.eval(move.duration * k / 200.0);
            damp::array<double, 6> q{};
            for (size_t j = 0; j < 6; ++j) {
                q[j] = state[j].position;
            }
            const auto tool = arm.forward(q).translation;
            off = std::max(off, std::hypot(tool[0] + 0.5, tool[2] - 0.5));
        }
        CHECK(off < 1e-4);
    }

    TEST_CASE_TEMPLATE("a ToolPath goes along its curve by length, with the tool perpendicular to it", T, float, double) {
        // A helix, whose number runs unevenly along it, and a side that leans along the curve as well
        const T    pi = damp::numbers::pi_v<T>;
        const auto helix = [pi](T u) {
            const auto [s, c] = damp::sincos(T{2} * pi * u * u);
            return Vec3<T>{T(0.3) * c, T(0.3) * s, T(0.2) * u * u};
        };
        const auto     side = [](const Vec3<T>& p) { return Vec3<T>{p[0], p[1], T(0.25)}; };
        const ToolPath path{helix, side};
        const T        length = damp::hypot(T{2} * pi * T(0.3), T(0.2));
        CHECK(path.length() == doctest::Approx(static_cast<double>(length)).epsilon(2e-4));

        const T tolerance = damp::max(T(1e-4), T{20} * damp::sqrt(eps<T>())); // the most is at the start, where u² stands still
        for (int i = 0; i <= 200; ++i) {
            CAPTURE(i);
            const T    s = path.length() * static_cast<T>(i) / T{200};
            const auto aim = path(s);
            CHECK(damp::abs(aim.point[2] - (T(0.2) * s / path.length())) < T(2e-5)); // a helix climbs evenly

            const T share = aim.point[2] / T(0.2);
            const auto [sine, cosine] = damp::sincos(T{2} * pi * share);
            const Vec3<T> along = Vec3<T>{T(-0.3) * sine * T{2} * pi, T(0.3) * cosine * T{2} * pi, T(0.2)} / length;
            CHECK(damp::abs(aim.direction.norm() - T{1}) < T{16} * eps<T>());
            CHECK(damp::abs(aim.direction.dot(along)) < tolerance);
            CHECK(aim.direction.dot(side(aim.point)) < T{0}); // from the side to the curve
        }
        // Held at its ends
        CHECK((path(T(-1)).point - helix(T{0})).norm() < eps<T>());
        CHECK((path(path.length() * T{2}).point - helix(T{1})).norm() < eps<T>());

        // One side for all of a straight line, at compile time
        constexpr auto     line = [](double u) { return Vec3<double>{0.5, 0.4 * u, 0.1}; };
        constexpr ToolPath down{line, Vec3<double>{0.0, 3.0, 2.0}};
        static_assert(damp::abs(down.length() - 0.4) < 1e-12);
        static_assert((down(0.1).point - Vec3<double>{0.5, 0.1, 0.1}).norm() < 1e-9 && (down(0.1).direction - Vec3<double>{0.0, 0.0, -1.0}).norm() < 1e-9);
    }

    TEST_CASE_TEMPLATE("an arm welds along a ToolPath from where it stands, and a corner or a side along the seam is refused", T, float, double) {
        const auto                  geometry = kinematics::SphericalWristGeometry<T>{.base_height = T(0.4), .upper_arm = T(0.6), .forearm = T(0.55), .tool = T(0.2)};
        const kinematics::SerialArm arm{design::arm_spherical_wrist(geometry)};
        const damp::array<T, 6>     home{T(-0.9), T(3.1), T(-0.9), T{0}, T{1}, T{0}};
        const auto                  joints = joint_limits<T>({T(2.5), T(2.5), T{3}, T{5}, T{5}, T{6}}, {T{12}, T{12}, T{15}, T{40}, T{40}, T{60}});
        const AxisLimits<T>         tool{T(0.04), T(0.2), T(0.2), T{4}};
        const auto                  flange = [](T u) {
            const auto [s, c] = damp::sincos(T{2} * damp::numbers::pi_v<T> * u);
            return Vec3<T>{T(0.65) + (T(0.1) * c), T(0.1) * s, T(0.35)};
        };
        const ToolPath weld{flange, [](const Vec3<T>& p) { return Vec3<T>{p[0] - T(0.65), p[1], T(0.3)}; }};

        const auto check = [&](const auto& move) {
            REQUIRE(move.success);
            for (int i = 0; i <= 400; ++i) {
                const T           t = move.duration * static_cast<T>(i) / T{400};
                const auto        state = move.eval(t);
                damp::array<T, 6> q{};
                for (size_t j = 0; j < 6; ++j) {
                    q[j] = state[j].position;
                }
                const auto at = arm.forward(q);
                const auto want = weld(move.path(t).position);
                CHECK((at.translation - want.point).norm() < T(5e-5));
                CHECK(at.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}}).cross(want.direction).norm() < T(2e-3));
            }
        };
        check(test::cartesian_move<64>(weld, arm.follow(home), weld.length(), tool, joints));
        check(design::topp<64>(weld, arm.follow(home), weld.length(), joints));

        const ToolPath along{[](T u) { return Vec3<T>{T(0.6), T(0.4) * u, T(0.4)}; }, Vec3<T>{T{0}, T{2}, T{0}}};
        const auto     no_side = design::topp<32>(along, arm.follow(home), along.length(), joints);
        CHECK(no_side.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(no_side.joints.reachable);

        const ToolPath corner{[](T u) { return (u < T(0.5)) ? Vec3<T>{T(0.6), T(0.4) * u, T(0.4)} : Vec3<T>{T(0.6) + (T(0.4) * (u - T(0.5))), T(0.2), T(0.4)}; }, Vec3<T>{T(-1), T(-0.7), T(1)}};
        CHECK(design::topp<64>(corner, arm.follow(home), corner.length(), joints).status == design::DesignStatus::invalid_parameter);
    }
}

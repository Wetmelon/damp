// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_move_ends.cpp
 * @brief Every planned move of the pack holds the ends it was asked for, bit for bit, before its start and from its end on (#618)
 */

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>

#include "damp/motion_pack.hpp"
#include "joint_limits.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::trajectory;

namespace {

/// A time the compiler does not know, as a clock's is.
template<typename T>
[[nodiscard]] T at_run_time(T x) {
    volatile T v = x;
    return v;
}

/// Whether a state is an end held: its position and velocity as given, and nothing above them.
template<typename T>
[[nodiscard]] bool held(const TrajectoryState<T>& s, const TrajectoryBoundary<T>& end) {
    return s.position == end.position && s.velocity == end.velocity && s.acceleration == T{0} && s.jerk == T{0};
}

/// Whether it has the end's position and velocity, where the acceleration may still be the move's.
template<typename T>
[[nodiscard]] bool arrived(const TrajectoryState<T>& s, const TrajectoryBoundary<T>& end) {
    return s.position == end.position && s.velocity == end.velocity;
}

/// The changes of position and velocity that rounding may make over one move, whose terms reach `terms` times its own size.
template<typename T>
struct Rounding {
    T position{};
    T velocity{};

    Rounding(const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, T duration, T terms) {
        const T speed = (damp::abs(end.position - start.position) / duration) + damp::abs(start.velocity) + damp::abs(end.velocity);
        velocity = terms * eps<T>() * speed;
        position = (velocity * duration) + (T{8} * eps<T>() * (damp::abs(start.position) + damp::abs(end.position)));
    }
};

/// A move of one axis: held at both ends, bit for bit, by eval and by the player, and with no step beyond rounding onto its end.
template<typename Profile, typename T>
void check_ends(const std::string& planner, const Profile& p, const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, T terms) {
    CAPTURE(planner);
    REQUIRE(p.success);
    Trajectory move{p};
    const T    T_end = move.duration();
    CAPTURE(T_end);

    bool after = arrived(move.eval(at_run_time(T_end)), end);
    for (const T late : {std::nextafter(T_end, T{2} * T_end), T(1.5) * T_end, T_end + T{100}}) {
        after = after && held(move.eval(at_run_time(late)), end);
    }
    CHECK(after);
    bool before = arrived(move.eval(at_run_time(T{0})), start);
    for (const T early : {T(-0.001) * T_end, -T_end, T{-100}}) {
        before = before && held(move.eval(at_run_time(early)), start);
    }
    CHECK(before);

    // Onto the end from the time before it
    const Rounding<T> most{start, end, T_end, terms};
    const auto        last = move.eval(at_run_time(std::nextafter(T_end, T{0})));
    CHECK(damp::abs(end.position - last.position) <= most.position);
    CHECK(damp::abs(end.velocity - last.velocity) <= most.velocity);

    // The player, tick by tick and long after
    const T dt = at_run_time(T_end / T(7.3));
    bool    early = false;
    for (int n = 0; n < 7; ++n) {
        (void)move.step(dt);
        early = early || move.done();
    }
    CHECK_FALSE(early);
    bool stopped = true;
    for (const T step : {dt, dt, T{100}}) {
        stopped = stopped && arrived(move.step(step), end) && move.done() && move.time() == T_end;
    }
    CHECK(stopped);
}

/// One move of every planner of one axis, between two states, over a time or the least time under limits that suit it.
template<typename T>
void check_planners(const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, T duration) {
    CAPTURE(start.position);
    CAPTURE(end.position);
    CAPTURE(start.velocity);
    CAPTURE(end.velocity);
    CAPTURE(duration);

    check_ends("polynomial of order 3", design::poly_trajectory<3, T>(start, end, duration), start, end, T{64});
    check_ends("polynomial of order 5", design::poly_trajectory<5, T>(start, end, duration), start, end, T{256});
    check_ends("polynomial of order 7", design::poly_trajectory<7, T>(start, end, duration), start, end, T{1024});
    check_ends("polynomial of order 9", design::poly_trajectory<9, T>(as_jet<5>(start), as_jet<5>(end), duration), start, end, T{16384});
    check_ends("polynomial of order 11", design::poly_trajectory<11, T>(as_jet<6>(start), as_jet<6>(end), duration), start, end, T{65536});

    // Through a waypoint, on a clock that does not start at 0, at even knots and at uneven ones
    const TrajectoryBoundary<T> from{.velocity = start.velocity};
    const TrajectoryBoundary<T> to{.velocity = end.velocity};
    const T                     mid = start.position + (T(0.4) * (end.position - start.position));
    for (const T u : {T(0.5), T(0.3)}) {
        const damp::array times{T(0.1) * duration, (T(0.1) + u) * duration, T(1.1) * duration};
        const damp::array points{start.position, mid, end.position};
        check_ends("cubic_spline", design::cubic_spline(times, points, from, to), start, end, T{256});
        check_ends("quintic_spline", design::quintic_spline(times, points, from, to), start, end, T{1024});
    }

    const T                   speed = (T{2} * damp::abs(end.position - start.position) / duration) + (T{2} * (damp::abs(start.velocity) + damp::abs(end.velocity)));
    const TrajectoryLimits<T> limits{
        .max_velocity = speed,
        .max_acceleration = T{8} * speed / duration,
        .max_deceleration = T{6} * speed / duration,
        .max_jerk = T{80} * speed / (duration * duration)
    };
    check_ends("trapezoidal", design::trapezoidal(start, end, limits), start, end, T{1024});
    check_ends("scurve", design::scurve(start, end, limits), start, end, T{1024});
    check_ends("scurve with a SnapLimit", design::scurve(start, end, limits, design::SnapLimit{.max_snap = limits.max_jerk * T{20} / duration}), start, end, T{4096});
}

/// Whether a move, of one axis or a group's, reports its target at its duration and at any time after it, by eval and by the player.
template<typename Profile>
[[nodiscard]] bool ends_at(const Profile& p, const auto& at_target) {
    using T = decltype(Profile{}.duration);
    Trajectory move{p};
    bool       ok = p.success;
    for (const T late : {p.duration, std::nextafter(p.duration, damp::numeric_limits<T>::max()), (T{2} * p.duration) + T{1}, damp::numeric_limits<T>::max()}) {
        ok = ok && at_target(p.eval(at_run_time(late))) && at_target(move.eval(at_run_time(late)));
    }
    (void)move.step(at_run_time(p.duration));
    ok = ok && move.done() && at_target(move.step(at_run_time(T(1e-3)))) && at_target(move.step(T{1e6}));
    return ok;
}

/// The moves of the test: large and small, short and long, about 0 and far from it, at rest at the end or not.
template<typename T, typename F>
void for_each_move(F&& f) {
    constexpr T kEnds[][2]{{T(0), T(500)}, {T(0), T(1e-3)}, {T(0.1), T(-0.7)}, {T(1000), T(1000.5)}};
    for (const auto& x : kEnds) {
        for (const T duration : {T(2e-3), T(0.9), T(600)}) {
            const T mean = (x[1] - x[0]) / duration;
            f(TrajectoryBoundary<T>{x[0]}, TrajectoryBoundary<T>{x[1]}, duration);
            f(TrajectoryBoundary<T>{x[0]}, TrajectoryBoundary<T>{x[1], T(0.7) * mean}, duration);
            f(TrajectoryBoundary<T>{x[0], T(1.3) * mean}, TrajectoryBoundary<T>{x[1], T(-0.3) * mean}, duration);
        }
    }
}

/// A line of 0.6 m for two joints, through 32 points.
template<typename T>
struct TwoJoints {
    static constexpr T kLength = T(0.6);

    static constexpr Vec3<T> path(T s) { return {T(0.2) + (T(0.8) * s), T(0.5) - (T(0.6) * s), T(0)}; }
    static constexpr auto    ik(const Vec3<T>& p) {
        return kinematics::JointSolution<2, T>{.values = {damp::atan2(p[1], p[0]), T(3) * p[0] * p[1]}, .status = kinematics::SolutionStatus::ok};
    }
    static constexpr auto limits() { return test::joint_limits<T>({T(2), T(3)}, {T(20), T(30)}); }
};

/// A path move: the tool held at the path's ends at the speeds given, each joint where the inverse kinematics put it, and still at rest.
template<typename Move, typename T>
void check_path_ends(const Move& p, T start_speed, T end_speed) {
    REQUIRE(p.success);
    Trajectory  move{p};
    const T     T_end = p.duration;
    const auto& q = p.joints.position;
    const auto  check = [&](const auto& joints, const auto& at, bool rest) {
        for (size_t j = 0; j < 2; ++j) {
            CHECK(joints[j].position == at[j]);
            CHECK((!rest || (joints[j].velocity == T{0})));
        }
    };
    for (const T late : {T_end, std::nextafter(T_end, T{2} * T_end), T_end + T{100}}) {
        CHECK(p.path(at_run_time(late)).position == p.joints.length);
        CHECK(p.path(at_run_time(late)).velocity == end_speed);
        check(p.eval(at_run_time(late)), q.back(), !(end_speed > T{0}));
    }
    for (const T early : {T{0}, T(-0.001) * T_end, T{-100}}) {
        CHECK(p.path(at_run_time(early)).position == T{0});
        CHECK(p.path(at_run_time(early)).velocity == start_speed);
        check(p.eval(at_run_time(early)), q.front(), !(start_speed > T{0}));
    }

    const auto before = p.eval(at_run_time(std::nextafter(T_end, T{0})));
    const auto after = p.eval(at_run_time(T_end));
    for (size_t j = 0; j < 2; ++j) {
        CHECK(damp::abs(after[j].position - before[j].position) <= T(1e3) * eps<T>());
        CHECK(damp::abs(after[j].velocity - before[j].velocity) <= T(1e4) * eps<T>());
    }

    const T dt = at_run_time(T_end / T(7.3));
    for (int n = 0; n < 7; ++n) {
        (void)move.step(dt);
        CHECK_FALSE(move.done());
    }
    for (const T step : {dt, dt, T{100}}) {
        check(move.step(step), q.back(), !(end_speed > T{0}));
        CHECK(move.done());
    }
}

} // namespace

TEST_SUITE("Move ends") {

    TEST_CASE_TEMPLATE("every planner's move holds the ends it was asked for, bit for bit", T, float, double) {
        for_each_move<T>([](const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, T duration) { check_planners(start, end, duration); });
    }

    TEST_CASE("a move planned in double holds the ends' own float values") {
        for_each_move<double>([](const TrajectoryBoundary<double>& start, const TrajectoryBoundary<double>& end, double duration) {
            const TrajectoryBoundary<float> from{static_cast<float>(start.position), static_cast<float>(start.velocity)};
            const TrajectoryBoundary<float> to{static_cast<float>(end.position), static_cast<float>(end.velocity)};
            check_ends("polynomial of order 5", design::poly_trajectory<5>(start, end, duration).as<float>(), from, to, 256.0f);
            check_ends("polynomial of order 7", design::poly_trajectory<7>(start, end, duration).as<float>(), from, to, 1024.0f);
        });
    }

    TEST_CASE("the move of #618: a drive that follows the velocity stops") {
        Trajectory t{design::min_jerk(0.0f, 500.0f, at_run_time(0.9f))};
        CHECK(held(t.step(2.0f), {500.0f}));
        CHECK(held(t.step(100.0f), {500.0f}));
        Trajectory snap{design::min_snap(0.0f, 500.0f, at_run_time(0.9f))};
        CHECK(held(snap.step(2.0f), {500.0f}));
    }

    TEST_CASE_TEMPLATE("a periodic spline ends at its last waypoint, at the velocity its cycle starts with", T, float, double) {
        const damp::array<T, 4> times{T(0), T(0.3), T(0.7), T(1)};
        const damp::array<T, 4> points{T(500), T(501), T(499.5), T(500)};
        const auto              check = [](const auto& p) {
            REQUIRE(p.success);
            const T v = p.eval(at_run_time(T(0))).velocity;
            CHECK(damp::abs(v) > T(1));
            CHECK(held(p.eval(at_run_time(T(1.5))), {T(500), v}));
            CHECK(held(p.eval(at_run_time(T(-0.5))), {T(500), v}));
        };
        check(design::periodic_cubic_spline(times, points));
        check(design::periodic_quintic_spline(times, points));
    }

    TEST_CASE_TEMPLATE("a path's move holds the path's ends, at the speeds asked for", T, float, double) {
        using Two = TwoJoints<T>;
        const TrajectoryLimits<T> feed{.max_velocity = T(1), .max_acceleration = T(10), .max_deceleration = T(10), .max_jerk = T(300)};
        check_path_ends(design::cartesian_move<32>(&Two::path, &Two::ik, Two::kLength, feed, Two::limits()), T(0), T(0));
        check_path_ends(design::topp<32>(&Two::path, &Two::ik, Two::kLength, Two::limits()), T(0), T(0));
        for (const T v : {T(0.1), T(0.23), T(0.37), T(1e-25)}) { // the last one's square is below what float holds
            CAPTURE(v);
            check_path_ends(design::topp<32>(&Two::path, &Two::ik, Two::kLength, Two::limits(), {.start = v, .end = T(0.7) * v}), v, T(0.7) * v);
        }
    }

    // Down to moves of a few units in the last place, whose time may round to 0 (#691).
    TEST_CASE_TEMPLATE("from its duration on, a least-time move reports its target, however short it is", T, float, double) {
        uint64_t   seed = 0x618ull;
        const auto rnd = [&seed](double lo, double hi) {
            seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
            return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
        };
        int instant = 0;
        for (int i = 0; i < 20000; ++i) {
            CAPTURE(i);
            const double                v = std::pow(10.0, rnd(-3.0, 3.0));
            const double                a = v * std::pow(10.0, rnd(-1.0, 2.0));
            const double                x = rnd(-1.0, 1.0) * std::pow(10.0, rnd(-2.0, 3.0));
            const TrajectoryLimits<T>   lim{T(v), T(a), T(a * rnd(0.4, 1.6)), T(a * std::pow(10.0, rnd(-1.0, 2.0)))};
            const T                     v0 = (i % 4 == 0) ? T(0) : ((i % 4 == 1) ? lim.max_velocity : T(v * rnd(-1.0, 1.0)));
            const T                     v1 = (i % 3 == 0) ? v0 : ((i % 3 == 1) ? T(0) : T(v * rnd(-1.0, 1.0)));
            const TrajectoryBoundary<T> start{T(x), v0};
            const T                     h = (i % 2 == 0) ? (T(rnd(-8.0, 8.0)) * eps<T>() * damp::abs(start.position)) : T(rnd(-1.0, 1.0) * v * v / a);
            const TrajectoryBoundary<T> end{start.position + h, v1};
            const auto                  at = [&end](const TrajectoryState<T>& s) { return arrived(s, end); };

            const auto trap = design::trapezoidal(start, end, lim);
            const auto curve = design::scurve(start, end, lim);
            CHECK(ends_at(trap, at));
            CHECK(ends_at(curve, at));
            CHECK(ends_at(design::scurve(start, end, lim, design::SnapLimit{.max_snap = lim.max_jerk * T(std::pow(10.0, rnd(0.0, 3.0)))}), at));
            instant += (!(curve.duration > T{0}) && damp::abs(h) > T{0}) ? 1 : 0;

            // Beside a longer move, which it waits for
            const damp::array<TrajectoryBoundary<T>, 2> starts{start, {}};
            const damp::array<TrajectoryBoundary<T>, 2> ends{end, {T(v * v / a)}};
            const damp::array<TrajectoryLimits<T>, 2>   limits{lim, lim};
            const auto                                  both = [&](const auto& s) { return arrived(s[0], ends[0]) && arrived(s[1], ends[1]); };
            CHECK(ends_at(design::trapezoidal(starts, ends, limits), both));
            CHECK(ends_at(design::scurve(starts, ends, limits), both));
        }
        CHECK(instant > 100);
    }

    TEST_CASE("a trapezoid of no length in time ends at its target") {
        const design::TrapezoidalResult<float> p{.start_position = 1.0f, .end_position = 2.0f, .success = true, .status = design::DesignStatus::ok};
        CHECK(p.eval(0.0f).position == 2.0f);
        CHECK(p.eval(1.0f).position == 2.0f);
        CHECK(p.eval(-1.0f).position == 1.0f);
    }

    TEST_CASE_TEMPLATE("a bank ends each axis on its own target, the slowest at the velocity asked for", T, float, double) {
        using Axis = Trajectory<design::PolyTrajectoryResult<5, T>>;
        for (const T longest : {T(0.9), T(1.1), T(1.3), T(1.7)}) {
            CAPTURE(longest);
            const TrajectoryBoundary<T> moving{T(2), T(0.3)};
            const damp::array<Axis, 5>  axes{
                Axis{design::min_jerk(T(0), T(500), at_run_time(T(0.7)))},
                Axis{design::min_jerk(T(3), T(-0.1), at_run_time(T(0.31)))},
                Axis{design::poly_trajectory<5, T>({T(1)}, moving, at_run_time(longest))},
                Axis{design::min_jerk(T(7), T(7.1), at_run_time(T(0.57)))},
                Axis{design::min_jerk(T(7), T(7), at_run_time(T(0.11)))},
            };
            TrajectoryBank<5, Axis> bank{axes};
            CHECK(bank.scale(2) == T(1));
            (void)bank.step(T(0.5) * longest);
            CHECK_FALSE(bank.done());
            for (const T dt : {longest, T(100)}) {
                const auto s = bank.step(dt);
                CHECK(bank.done());
                CHECK(held(s[0], {T(500)}));
                CHECK(held(s[1], {T(-0.1)}));
                CHECK(held(s[2], moving));
                CHECK(held(s[3], {T(7.1)}));
                CHECK(held(s[4], {T(7)}));
            }
        }
    }

    TEST_CASE_TEMPLATE("the standard cam rises end on their height, at rest", T, float, double) {
        const T    h = at_run_time(T(0.7));
        const auto check = [h](const auto& law) {
            for (const T u : {T(1), T(1.5)}) {
                CHECK(held(law(at_run_time(u), h).as_trajectory_state(), {h}));
            }
            CHECK(held(law(at_run_time(T(-0.5)), h).as_trajectory_state(), {}));
        };
        check([](T u, T height) { return cubic_rise(u, height); });
        check([](T u, T height) { return quintic_rise(u, height); });
        check([](T u, T height) { return septic_rise(u, height); });
        check([](T u, T height) { return cycloidal_rise(u, height); });
        check([](T u, T height) { return modified_sine_rise(u, height); });
        check([](T u, T height) { return modified_trapezoid_rise(u, height); });
        check([](T u, T height) { return eval_jet<4>(design::poly_rise<9>(height), u); });
    }
}

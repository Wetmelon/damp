// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_snap_limit.cpp
 * @brief design::scurve with a SnapLimit: the ends asked for, every limit up to the snap, and how long the move takes (#686)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "damp/law.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

struct Random {
    uint64_t seed{0x686ull};

    double operator()(double lo, double hi) {
        seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
        return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
    }
    double decades(double lo, double hi) { return std::pow(10.0, (*this)(lo, hi)); }
};

/// The ends, the joins, and the limits of a move, its phases evaluated in double. A start past max_velocity may stay past it until it is first inside.
template<typename T>
void check_move(const design::SnapLimitedResult<T>& p, const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, const TrajectoryLimits<T>& limits, double max_snap) {
    const double tol = damp::is_same_v<T, float> ? 3e-3 : 1e-10;
    const auto   lim = limits.template as<double>();
    REQUIRE(p.success);
    const double speed = std::max(lim.max_velocity, std::abs(static_cast<double>(start.velocity)));
    const double accel = std::max(lim.max_acceleration, lim.max_deceleration);
    const double length = std::abs(static_cast<double>(start.position)) + std::abs(static_cast<double>(end.position)) + (speed * static_cast<double>(p.duration));
    const auto   near = [&](const TrajectoryState<double>& s, const TrajectoryState<double>& want) {
        CHECK(std::abs(s.position - want.position) <= tol * length);
        CHECK(std::abs(s.velocity - want.velocity) <= tol * speed);
        CHECK(std::abs(s.acceleration - want.acceleration) <= tol * accel);
        CHECK(std::abs(s.jerk - want.jerk) <= tol * lim.max_jerk);
    };
    TrajectoryState<double> at{.position = start.position, .velocity = start.velocity};
    bool                    inside = false;
    for (size_t i = 0; i < p.count; ++i) {
        const auto phase = p.segments[i].template as<double>();
        near(phase.state(0.0), at);
        CHECK(std::abs(phase.snap) <= max_snap * (1.0 + tol));
        for (int k = 0; k <= 6; ++k) {
            const auto s = phase.state(phase.duration * k / 6.0);
            inside = inside || std::abs(s.velocity) <= lim.max_velocity;
            CHECK(std::abs(s.velocity) <= (inside ? lim.max_velocity : speed) * (1.0 + tol));
            const bool stops = std::abs(s.velocity) <= tol * speed;
            CHECK(std::abs(s.acceleration) <= ((stops ? accel : ((s.velocity * s.acceleration > 0.0) ? lim.max_acceleration : lim.max_deceleration)) * (1.0 + tol)));
            CHECK(std::abs(s.jerk) <= lim.max_jerk * (1.0 + tol));
        }
        at = phase.state(phase.duration);
    }
    near(at, {.position = end.position, .velocity = end.velocity});
    CHECK(p.eval(T(0)).position == start.position);
    CHECK(p.eval(T(0)).velocity == start.velocity);
    CHECK(p.eval(p.duration).position == end.position);
    CHECK(p.eval(p.duration).velocity == end.velocity);
}

/// The usual snap-limited move from rest to rest, 15 phases with each of its holds as long as the limits let it: its time.
double fifteen_phases(double h, double V, double A, double J, double S) {
    const auto greatest = [](auto over, double most) { // in [0, most] with over(x) ≤ 0
        double low = 0.0;
        double high = most;
        for (int i = 0; i < 100 && over(most) > 0.0; ++i) {
            const double middle = 0.5 * (low + high);
            (over(middle) <= 0.0 ? low : high) = middle;
        }
        return (over(most) > 0.0) ? low : most;
    };
    const auto   accel = [&](double s, double j) { return S * s * (s + j); };
    const auto   speed = [&](double s, double j, double a) { return accel(s, j) * ((2.0 * s) + j + a); };
    const auto   length = [&](double s, double j, double a, double v) { return speed(s, j, a) * ((4.0 * s) + (2.0 * j) + a + v); };
    const double s = greatest([&](double x) { return std::max({(S * x) - J, accel(x, 0.0) - A, speed(x, 0.0, 0.0) - V, length(x, 0.0, 0.0, 0.0) - h}); }, 10.0);
    const double j = greatest([&](double x) { return std::max({accel(s, x) - A, speed(s, x, 0.0) - V, length(s, x, 0.0, 0.0) - h}); }, 10.0);
    const double a = greatest([&](double x) { return std::max(speed(s, j, x) - V, length(s, j, x, 0.0) - h); }, 10.0);
    const double v = greatest([&](double x) { return length(s, j, a, x) - h; }, 1e4);
    return (8.0 * s) + (4.0 * j) + (2.0 * a) + v;
}

} // namespace

TEST_SUITE("snap limit") {

    TEST_CASE_TEMPLATE("moves between any two speeds meet their ends and keep every limit", T, float, double) {
        Random rnd{};
        int    reversed = 0;
        for (int i = 0; i < 6000; ++i) {
            CAPTURE(i);
            const double                   v = rnd.decades(-2.0, 2.0);
            const double                   pace = rnd.decades(-2.0, 1.0);
            const double                   a = v / pace * rnd.decades(-0.5, 1.0);
            const TrajectoryLimits<double> lim{v, a, (i % 2 == 0) ? a : (a * rnd(0.4, 1.6)), a / pace * rnd.decades(0.0, 2.0)};
            const double                   snap = lim.max_jerk / pace * rnd.decades(0.0, 2.5);
            const bool                     rest = i % 3 == 0;
            const double                   x = rnd(-1.0, 1.0) * v * pace;
            const double                   h = rnd(-1.0, 1.0) * v * pace * rnd.decades(-4.0, 1.0);
            const TrajectoryBoundary<T>    start{T(x), rest ? T(0) : T(v * rnd(-1.0, 1.0) * ((i % 7 == 0) ? 1.8 : 1.0))};
            const TrajectoryBoundary<T>    end{T(x + h), (rest || i % 2 == 0) ? T(0) : T(v * rnd(-1.0, 1.0))};
            const auto                     limits = lim.as<T>();
            const auto                     p = design::scurve(start, end, limits, design::SnapLimit{.max_snap = snap});
            check_move(p, start, end, limits, snap);
            reversed += (static_cast<double>(start.velocity) * h < 0.0) ? 1 : 0;
            CHECK(p.duration >= design::scurve(start, end, limits).duration * T(0.999)); // no sooner than without the limit
        }
        CHECK(reversed > 1000);
    }

    // 4.3 % over the 15 phases on short moves, whatever their scale, and none on long ones.
    TEST_CASE_TEMPLATE("from rest to rest it takes about as long as the 15-phase profile", T, float, double) {
        const TrajectoryLimits<double> lim{0.5, 5.0, 5.0, 100.0};
        for (const double h : {1e-6, 1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 6e-2, 0.085, 0.1, 0.3, 1.0}) {
            CAPTURE(h);
            const auto p = design::scurve(T(0), T(h), lim.as<T>(), design::SnapLimit{.max_snap = 5000.0});
            check_move<T>(p, {}, {T(h)}, lim.as<T>(), 5000.0);
            const double ratio = static_cast<double>(p.duration) / fifteen_phases(h, 0.5, 5.0, 100.0, 5000.0);
            CHECK(ratio <= ((h >= 0.085) ? 1.0001 : 1.05));
            CHECK(ratio >= 0.97); // the 15 phases are not the least time
        }
        // With limits of any proportion: a hold of the acceleration or of the speed that is hardly there costs the most
        Random rnd{};
        double worst = 0.0;
        for (int i = 0; i < 1500; ++i) {
            CAPTURE(i);
            const double                   a = rnd.decades(-1.0, 1.5);
            const double                   j = a * rnd.decades(-0.5, 3.0);
            const double                   s = j * rnd.decades(-1.0, 3.0);
            const double                   h = rnd.decades(-5.0, 1.0);
            const TrajectoryLimits<double> any{1.0, a, a, j};
            const auto                     p = design::scurve(T(0), T(h), any.as<T>(), design::SnapLimit{.max_snap = s});
            REQUIRE(p.success);
            worst = std::max(worst, static_cast<double>(p.duration) / fifteen_phases(h, 1.0, a, j, s));
        }
        CAPTURE(worst);
        CHECK(worst < 1.2);
    }

    TEST_CASE_TEMPLATE("the jerk ramps where a plain S-curve's steps, whose design stays as it was", T, float, double) {
        const TrajectoryLimits<T> lim{T(0.5), T(5), T(5), T(100)};
        const auto                plain = design::scurve(T(0), T(0.2), lim);
        const auto                p = design::scurve(T(0), T(0.2), lim, design::SnapLimit{.max_snap = 5000.0});
        static_assert(std::is_same_v<decltype(plain), const design::ScurveResult<T>>);
        static_assert(std::is_same_v<decltype(p), const design::SnapLimitedResult<T>>);
        CHECK(plain.eval(T(0)).jerk == T(0));
        CHECK(plain.eval(T(1e-6)).jerk == T(100)); // a step
        const T dt = T(1e-4);
        T       last{0};
        for (int k = 0; T(k) * dt <= p.duration + dt; ++k) {
            const T jerk = p.eval(T(k) * dt).jerk;
            CHECK(damp::abs(jerk - last) <= T(5000) * dt * T(1.01));
            last = jerk;
        }
        CHECK(damp::abs(p.duration - (plain.duration + T(0.02))) <= T(1e-3) * p.duration); // max_jerk / max_snap later
    }

    TEST_CASE_TEMPLATE("already there, or going on at one speed", T, float, double) {
        const TrajectoryLimits<T> lim{T(1), T(5), T(4), T(60)};
        const design::SnapLimit   snap{.max_snap = 2000.0};
        const auto                there = design::scurve<T>({T(2), T(0.5)}, {T(2), T(0.5)}, lim, snap);
        CHECK(there.success);
        CHECK(there.duration == T(0));
        CHECK(there.eval(T(0)).velocity == T(0.5));
        const auto on = design::scurve<T>({T(0), T(0.5)}, {T(1), T(0.5)}, lim, snap); // it speeds up on the way
        check_move<T>(on, {T(0), T(0.5)}, {T(1), T(0.5)}, lim, 2000.0);
        CHECK(on.duration < T(2));
        const auto steady = design::scurve<T>({T(0), T(1)}, {T(3), T(1)}, lim, snap); // at max_velocity all the way
        check_move<T>(steady, {T(0), T(1)}, {T(3), T(1)}, lim, 2000.0);
        CHECK(steady.duration == doctest::Approx(3.0).epsilon(1e-5));
    }

    TEST_CASE_TEMPLATE("the average of an empty S-curve is the window at one speed", T, float, double) {
        // The inner S-curve is empty where the distance is the speed times the window. It once never ended.
        using Averaged = design::detail::AveragedMove<design::ScurveResult<T>, T>;
        const TrajectoryLimits<T> lim{T(1), T(1), T(1), T(1)};
        const Averaged            averaged{.move = design::scurve<T>({T(1), T(0.5)}, {T(1), T(0.5)}, lim), .window = T(0.125), .time = T(0.125)};
        REQUIRE(averaged.move.success);
        REQUIRE(averaged.move.count == 0);
        design::SnapLimitedResult<T> p{.start_velocity = T(0.5)};
        const auto                   at_end = design::detail::lay_out_average(p, averaged);
        REQUIRE(at_end);
        CHECK(p.count == 1);
        CHECK(at_end->position == T(0.0625));
        CHECK(at_end->velocity == T(0.5));
        check_move<T>(design::scurve<T>({T(0), T(0.5)}, {T(0.0078125), T(0.5)}, {T(0.5), T(4), T(4), T(1)}, design::SnapLimit{.max_snap = 64.0}), {T(0), T(0.5)}, {T(0.0078125), T(0.5)}, {T(0.5), T(4), T(4), T(1)}, 64.0);
    }

    TEST_CASE_TEMPLATE("a move it has no plan for is refused, and holds its start", T, float, double) {
        using enum design::DesignStatus;
        const TrajectoryLimits<T> lim{T(1), T(5), T(4), T(60)};
        const auto                plan = [](const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, const TrajectoryLimits<T>& limits, T snap) {
            return design::scurve(start, end, limits, design::SnapLimit{.max_snap = snap});
        };
        REQUIRE(plan({T(1)}, {T(2)}, lim, T(2000)).success);
        const auto refused = [](const auto& p) {
            CHECK_FALSE(p.success);
            CHECK(p.status == invalid_parameter);
            CHECK(p.eval(T(1)).position == T(1));
        };
        refused(plan({T(1), T(0), T(1)}, {T(2)}, lim, T(2000))); // an acceleration at the start
        refused(plan({T(1)}, {T(2), T(0), T(1)}, lim, T(2000))); // or at the end
        refused(plan({T(1)}, {T(2), T(1.5)}, lim, T(2000)));
        refused(plan({T(1)}, {T(2)}, {T(1), T(5), T(4)}, T(2000))); // no jerk limit
        for (const T bad : {T(0), T(-1), test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            refused(plan({T(1)}, {T(2)}, lim, bad));
        }
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            refused(plan({T(1)}, {bad}, lim, T(2000)));
            refused(plan({T(1), bad}, {T(2)}, lim, T(2000)));
        }
    }

    TEST_CASE("a constexpr move deploys as its Law, its plan in flash, and plays in a bank") {
        static constexpr TrajectoryLimits<double> kLimits{0.5, 5.0, 5.0, 100.0};
        static constexpr auto                     kMove = design::scurve(0.0, 0.2, kLimits, design::SnapLimit{.max_snap = 5000.0});
        static_assert(kMove.success);
        Law<kMove, float> move;
        static_assert(sizeof(move) <= 4 * sizeof(float));
        while (!move.done()) {
            (void)move.step(1e-3f);
        }
        CHECK(move.step(1e-3f).position == 0.2f);
        CHECK(move.step(1e-3f).velocity == 0.0f);

        const Trajectory                                                      axis{kMove.as<float>()};
        const TrajectoryBank<2, Trajectory<design::SnapLimitedResult<float>>> bank{damp::array{axis, axis}};
        CHECK(bank.duration() == static_cast<float>(kMove.duration));
    }
}

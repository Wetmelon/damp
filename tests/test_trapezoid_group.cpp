// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_trapezoid_group.cpp
 * @brief design::trapezoidal for several axes: they finish together, each from its own velocity to its target's, inside its limits (#684)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/law.hpp"
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp"
#include "damp/trajectory/trapezoidal.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

/// Of a duration, relative: a move's is the sum of its phases, and a group's their time.
template<typename T>
inline constexpr T rounding = T{64} * damp::numeric_limits<T>::epsilon();

struct Random {
    uint64_t seed{0x684ull};

    double operator()(double lo, double hi) {
        seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
        return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
    }
    double decades(double lo, double hi) { return std::pow(10.0, (*this)(lo, hi)); }
};

template<size_t N, typename T>
struct Axes {
    damp::array<TrajectoryBoundary<T>, N> start{};
    damp::array<TrajectoryBoundary<T>, N> end{};
    damp::array<TrajectoryLimits<T>, N>   limits{};

    auto plan() const { return design::trapezoidal(start, end, limits); }

    /// The longest of the axes' own least times.
    T longest() const {
        T time{0};
        for (size_t i = 0; i < N; ++i) {
            const auto p = design::trapezoidal(start[i], end[i], limits[i]);
            REQUIRE(p.success);
            time = damp::max(time, p.duration);
        }
        return time;
    }
};

/// Every axis's ends, joins, and limits, integrated phase by phase, and one duration for all.
template<size_t N, typename T>
void check_group(const design::MoveGroupResult<N, design::TrapezoidalResult<T>>& p, const Axes<N, T>& axes) {
    const double tol = damp::is_same_v<T, float> ? 2e-4 : 1e-10;
    REQUIRE(p.success);
    for (size_t i = 0; i < N; ++i) {
        CAPTURE(i);
        const auto& axis = p.axes[i];
        const auto  lim = axes.limits[i].template as<double>();
        const auto& end = axes.end[i];
        REQUIRE(axis.success);
        CHECK(axis.duration == p.duration);
        double       x = axes.start[i].position;
        double       v = axes.start[i].velocity;
        const double speed = std::max(lim.max_velocity, std::abs(v));
        const double length = std::abs(x) + std::abs(static_cast<double>(end.position)) + (speed * static_cast<double>(p.duration));
        bool         inside = std::abs(v) <= lim.max_velocity;
        for (size_t k = 0; k < axis.count; ++k) {
            const auto   phase = axis.segments[k].template as<double>();
            const double a = phase.acceleration;
            CHECK(std::abs(phase.position - x) <= tol * length);
            CHECK(std::abs(phase.velocity - v) <= tol * speed);
            CHECK(std::abs(v) <= (inside ? lim.max_velocity : speed) * (1.0 + tol));
            const double middle = phase.velocity + (0.5 * a * phase.duration); // no phase passes a stop
            CHECK(std::abs(a) <= ((a * middle > 0.0) ? lim.max_acceleration : lim.max_deceleration) * (1.0 + tol));
            x += (v * phase.duration) + (0.5 * a * phase.duration * phase.duration);
            v += a * phase.duration;
            inside = inside || std::abs(v) <= lim.max_velocity * (1.0 + tol);
        }
        CHECK(std::abs(static_cast<double>(end.position) - x) <= tol * length);
        CHECK(std::abs(static_cast<double>(end.velocity) - v) <= tol * speed);
        CHECK(axis.eval(T(0)).velocity == axes.start[i].velocity);
        CHECK(axis.eval(p.duration).position == end.position);
        CHECK(axis.eval(p.duration).velocity == end.velocity);
    }
    CHECK(p.duration >= axes.longest() * (T{1} - rounding<T>));
}

template<size_t N, typename T>
Axes<N, T> any_axes(Random& rnd, bool to_rest) {
    Axes<N, T>   axes{};
    const double pace = rnd.decades(-2.0, 1.0);
    for (size_t i = 0; i < N; ++i) {
        const double                   v = rnd.decades(-2.0, 2.0);
        const double                   a = v / pace * rnd.decades(-0.5, 1.0);
        const TrajectoryLimits<double> lim{v, a, a * rnd(0.4, 1.6)};
        const double                   v0 = (rnd(0.0, 1.0) < 0.2) ? 0.0 : (v * rnd(-1.0, 1.0) * ((rnd(0.0, 1.0) < 0.2) ? 1.8 : 1.0));
        const double                   v1 = (to_rest || rnd(0.0, 1.0) < 0.3) ? 0.0 : (v * rnd(-1.0, 1.0));
        const double                   x = rnd(-1.0, 1.0) * v * pace;
        const double                   ramp = 0.5 * (v0 + v1) * std::abs(v1 - v0) / std::min(a, lim.max_deceleration);
        const double                   h = (rnd(0.0, 1.0) < 0.5) ? (ramp * rnd(0.6, 1.4)) : (rnd(-1.0, 1.0) * v * pace * rnd.decades(-3.0, 0.7)); // half of them about a direct ramp's
        axes.start[i] = {T(x), T(v0)};
        axes.end[i] = {T(x + h), T(v1)};
        axes.limits[i] = lim.as<T>();
    }
    return axes;
}

/// The greatest distance along `dir` that an axis covers in a time, by summing the greatest speed it can have at each instant.
double farthest(double v0, double v1, const TrajectoryLimits<double>& lim, double time, double dir) {
    constexpr int kSteps = 3000;
    const auto    ramp = [&](double v, double brake, double grow, double t) { // from v towards +max_velocity
        if (v > lim.max_velocity) {
            return std::max(v - (brake * t), lim.max_velocity);
        }
        const double stop = (v < 0.0) ? (-v / brake) : 0.0;
        return std::min(lim.max_velocity, (t < stop) ? (v + (brake * t)) : (std::max(v, 0.0) + (grow * (t - stop))));
    };
    double x = 0.0;
    for (int k = 0; k < kSteps; ++k) {
        const double t = time * (k + 0.5) / kSteps;
        // backward in time, an axis that slows down speeds up
        x += std::min(ramp(dir * v0, lim.max_deceleration, lim.max_acceleration, t), ramp(dir * v1, lim.max_acceleration, lim.max_deceleration, time - t)) * time / kSteps;
    }
    return x;
}

} // namespace

TEST_SUITE("trapezoid group") {

    TEST_CASE_TEMPLATE("axes at any speed finish together in the state asked for, inside their limits", T, float, double) {
        Random     rnd{};
        int        waited = 0;
        const auto check = [&]<size_t N>(const Axes<N, T>& axes, bool to_rest) {
            const auto p = axes.plan();
            check_group(p, axes);
            const T longest = axes.longest();
            waited += (p.duration > longest * (T{1} + rounding<T>)) ? 1 : 0;
            CHECK((!to_rest || p.duration <= longest * (T{1} + rounding<T>))); // an axis that stops can take any longer time
        };
        for (int i = 0; i < 1000; ++i) {
            CAPTURE(i);
            const bool to_rest = i % 3 == 0;
            check(any_axes<2, T>(rnd, to_rest), to_rest);
            check(any_axes<3, T>(rnd, to_rest), to_rest);
            check(any_axes<6, T>(rnd, to_rest), to_rest);
        }
        CHECK(waited > 100);
    }

    TEST_CASE_TEMPLATE("no earlier time has a move for every axis, by a search over the times", T, float, double) {
        Random rnd{};
        int    waited = 0;
        for (int k = 0; k < 600; ++k) {
            CAPTURE(k);
            const auto axes = any_axes<3, T>(rnd, false);
            const auto p = axes.plan();
            REQUIRE(p.success);
            const double longest = axes.longest();
            const double shared = p.duration;
            if (shared <= longest * 1.01) {
                continue;
            }
            ++waited;
            for (int j = 1; j < 40; ++j) {
                const double time = longest + ((shared - longest) * j / 40.0);
                bool         all = true;
                for (size_t i = 0; i < 3 && all; ++i) {
                    const auto   lim = axes.limits[i].template as<double>();
                    const double h = static_cast<double>(axes.end[i].position) - static_cast<double>(axes.start[i].position);
                    const double v0 = axes.start[i].velocity;
                    const double v1 = axes.end[i].velocity;
                    const double slack = 1e-3 * std::max(lim.max_velocity, std::abs(v0)) * time;
                    all = farthest(v0, v1, lim, time, 1.0) >= h + slack && farthest(v0, v1, lim, time, -1.0) >= slack - h;
                }
                CHECK_FALSE(all);
            }
        }
        CHECK(waited > 20);
    }

    TEST_CASE_TEMPLATE("an axis that is to pass its target at a speed blocks the times that it cannot take", T, float, double) {
        // From a speed of 1 to a speed of 1 over 0.2: in a time T an axis that brakes and speeds up again at 4 covers T − T²
        // at least, which is past 0.2 between the roots of T² − T + 0.2. Later, it stops, goes back, and comes again.
        const TrajectoryLimits<T> lim{T(2), T(4), T(4)};
        const TrajectoryLimits<T> quick{T(1), T(1e3), T(1e3)};
        const T                   last = T(0.5) - damp::sqrt(T(0.05)); // 0.276 s
        const T                   next = T(0.5) + damp::sqrt(T(0.05)); // 0.724 s
        for (int k = 21; k < 120; ++k) {                               // the other axis takes any time from its least on
            CAPTURE(k);
            const T          time = T(k) * T(0.01);
            const Axes<2, T> axes{{{{T(0), T(1)}, {}}}, {{{T(0.2), T(1)}, {.position = time - T(1e-3)}}}, {{lim, quick}}};
            const auto       p = axes.plan();
            check_group(p, axes);
            CHECK(p.duration == doctest::Approx((time > last && time < next) ? next : time).epsilon(1e-5));
        }
    }

    TEST_CASE_TEMPLATE("targets that change on any tick move no axis with a step", T, float, double) {
        Random                                    rnd{};
        const T                                   dt = T(1e-3);
        const T                                   slack = T(1) + (damp::is_same_v<T, float> ? T(1e-3) : T(1e-9));
        const damp::array<TrajectoryLimits<T>, 3> limits{{{T(1), T(6), T(4)}, {T(0.5), T(2), T(2)}, {T(2), T(9), T(12)}}};
        damp::array<TrajectoryBoundary<T>, 3>     now{};
        Trajectory                                move{design::trapezoidal(now, damp::array<TrajectoryBoundary<T>, 3>{{{T(0.1)}, {T(-0.1)}, {T(0)}}}, limits)};
        auto                                      ref = move.eval(T(0));
        for (int k = 0; k < 6000; ++k) {
            CAPTURE(k);
            if (k < 2000 || k % 40 == 0) { // every tick, and then while each move is under way
                damp::array<TrajectoryBoundary<T>, 3> to{};
                for (size_t i = 0; i < 3; ++i) {
                    now[i] = {.position = ref[i].position, .velocity = ref[i].velocity};
                    to[i] = {.position = T(rnd(-0.3, 0.3)), .velocity = (k % 3 > 0) ? T(rnd(-0.4, 0.4)) : T(0)};
                }
                REQUIRE(move.set_profile(design::trapezoidal(now, to, limits)));
            }
            const auto next = move.step(dt);
            for (size_t i = 0; i < 3; ++i) {
                CAPTURE(i);
                const TrajectoryLimits<T>& lim = limits[i];
                CHECK(damp::abs(next[i].velocity - ref[i].velocity) <= (damp::max(lim.max_acceleration, lim.max_deceleration) * dt * slack) + (T(4) * damp::numeric_limits<T>::epsilon()));
                CHECK(damp::abs(next[i].position - ref[i].position) <= (lim.max_velocity * dt * slack) + (T(4) * damp::numeric_limits<T>::epsilon()));
            }
            ref = next;
        }
    }

    TEST_CASE_TEMPLATE("a bank plays the group's moves at their own pace, and axes that are there wait", T, float, double) {
        const TrajectoryLimits<T> lim{T(0.5), T(2), T(2)};
        const Axes<3, T>          axes{{{{T(0), T(0.3)}, {T(0), T(0.3)}, {T(7)}}}, {{{T(1)}, {T(0.2)}, {T(7)}}}, {{lim, lim, lim}}};
        const auto                p = axes.plan();
        check_group(p, axes);
        using Axis = Trajectory<design::TrapezoidalResult<T>>;
        const TrajectoryBank<3, Axis> bank{damp::array{Axis{p.axes[0]}, Axis{p.axes[1]}, Axis{p.axes[2]}}};
        CHECK(bank.scale(1) == T(1));
        CHECK(bank.eval(T(0))[1].velocity == T(0.3));
        CHECK(p.eval(p.duration * T(0.5))[2].position == T(7));

        // One that is at its target but moving has to come round to it again, beside one that takes a while
        const Axes<2, T> round{{{{T(7), T(0.4)}, {T(0)}}}, {{{T(7), T(0.4)}, {T(1)}}}, {{lim, lim}}};
        check_group(round.plan(), round);
        // Every axis there: an empty move
        const Axes<2, T> there{{{{T(1), T(0.5)}, {T(2)}}}, {{{T(1), T(0.5)}, {T(2)}}}, {{lim, lim}}};
        CHECK(there.plan().success);
        CHECK(there.plan().duration == T(0));
    }

    TEST_CASE_TEMPLATE("a group with an axis that cannot be planned is refused, and holds its start", T, float, double) {
        using enum design::DesignStatus;
        const TrajectoryLimits<T> lim{T(1), T(5), T(4)};
        const Axes<2, T>          good{{{{T(1), T(0.3)}, {T(2)}}}, {{{T(3)}, {T(4)}}}, {{lim, lim}}};
        REQUIRE(good.plan().success);
        const auto refused = [&](auto&& change) {
            Axes<2, T> axes = good;
            change(axes);
            const auto p = axes.plan();
            CHECK_FALSE(p.success);
            CHECK(p.status == invalid_parameter);
            CHECK(p.axes[1].status == invalid_parameter);
            CHECK_FALSE(p.axes[0].success);
            CHECK(p.eval(T(1))[0].position == T(1));
            Trajectory move{good.plan()};
            CHECK_FALSE(move.set_profile(p));
            CHECK(move.valid());
        };
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            refused([&](auto& axes) { axes.end[1].position = bad; });
            refused([&](auto& axes) { axes.end[1].velocity = bad; });
            refused([&](auto& axes) { axes.start[1].velocity = bad; });
            refused([&](auto& axes) { axes.limits[1].max_velocity = bad; });
        }
        refused([&](auto& axes) { axes.end[1].velocity = T(1.5); });
        refused([&](auto& axes) { axes.end[1].acceleration = T(1); }); // which this move has no condition for
        refused([&](auto& axes) { axes.limits[1].max_acceleration = T(0); });
    }

    TEST_CASE("a constexpr group deploys as its Law, its plan in flash") {
        static constexpr TrajectoryLimits<double> kLimits{0.5, 2.0, 2.0};
        static constexpr auto                     kMoves = design::trapezoidal(
            damp::array<TrajectoryBoundary<double>, 2>{{{0.0, 0.3}, {0.0, 0.3}}}, damp::array<TrajectoryBoundary<double>, 2>{{{1.0}, {0.2}}}, damp::array{kLimits, kLimits}
        );
        static_assert(kMoves.success);
        Law<kMoves, float> move;
        static_assert(sizeof(move) <= 4 * sizeof(float));
        CHECK(move.eval(0.0f)[1].velocity == 0.3f);
        while (!move.done()) {
            (void)move.step(1e-3f);
        }
        CHECK(move.step(1e-3f)[0].position == 1.0f);
        CHECK(move.step(1e-3f)[1].position == 0.2f);
    }
}

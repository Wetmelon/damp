// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_scurve_group.cpp
 * @brief design::scurve for several axes: they finish together, each from its own state to its own target, inside its limits (#682)
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "damp/law.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "move_checks.hpp"
#include "move_oracle_cases.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

/// Of a duration, relative: a move's is the sum of its phases, and a group's their time.
template<typename T>
inline constexpr T rounding = T{64} * damp::numeric_limits<T>::epsilon();

struct Random {
    uint64_t seed{0x682ull};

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

    auto plan() const { return design::scurve(start, end, limits); }

    /// The longest of the axes' own least times.
    T longest() const {
        T time{0};
        for (size_t i = 0; i < N; ++i) {
            const auto p = design::scurve(start[i], end[i], limits[i]);
            REQUIRE(p.success);
            time = damp::max(time, p.duration);
        }
        return time;
    }
};

/// Every axis's ends, joins, and limits, and one duration for all.
template<size_t N, typename T>
void check_group(const design::MoveGroupResult<N, design::ScurveResult<T>>& p, const Axes<N, T>& axes) {
    REQUIRE(p.success);
    for (size_t i = 0; i < N; ++i) {
        CAPTURE(i);
        const auto& axis = p.axes[i];
        REQUIRE(axis.success);
        CHECK(axis.duration == p.duration);
        test::check_state_to_state(axis, axes.start[i], axes.end[i], axes.limits[i]);
    }
    const T slowest = axes.longest();
    CHECK(p.duration >= slowest * (T{1} - rounding<T>));
}

/// Axes whose limits and distances are of every scale, and a third of whose targets are at rest.
template<size_t N, typename T>
Axes<N, T> any_axes(Random& rnd, bool to_rest) {
    Axes<N, T>   axes{};
    const double pace = rnd.decades(-2.0, 1.0);
    for (size_t i = 0; i < N; ++i) {
        const double                   v = rnd.decades(-2.0, 2.0);
        const double                   a = v / pace * rnd.decades(-0.5, 1.0);
        const TrajectoryLimits<double> lim{v, a, a * rnd(0.4, 1.6), a / pace * rnd.decades(0.0, 2.0)};
        const double                   least = std::min(lim.max_acceleration, lim.max_deceleration);
        const auto                     state = [&](double past) {
            const double speed = past * v * rnd(-1.0, 1.0);
            const double most = 0.98 * std::min(least, std::sqrt(2.0 * lim.max_jerk * std::max(0.0, v - std::abs(speed))));
            return TrajectoryBoundary<double>{.velocity = speed, .acceleration = (rnd(0.0, 1.0) < 0.3) ? 0.0 : (past * most * rnd(-1.0, 1.0))};
        };
        const auto   start = (rnd(0.0, 1.0) < 0.2) ? TrajectoryBoundary<double>{} : state((rnd(0.0, 1.0) < 0.2) ? 1.8 : 1.0);
        auto         end = (to_rest || rnd(0.0, 1.0) < 0.3) ? TrajectoryBoundary<double>{} : state(1.0);
        const double x = rnd(-1.0, 1.0) * v * pace;
        const double ramp = 0.5 * (start.velocity + end.velocity) * ((std::abs(end.velocity - start.velocity) / least) + (least / lim.max_jerk));
        end.position = x + ((rnd(0.0, 1.0) < 0.5) ? (ramp * rnd(0.6, 1.4)) : (rnd(-1.0, 1.0) * v * pace * rnd.decades(-3.0, 0.7))); // half of them about a direct ramp's
        axes.start[i] = {T(x), T(start.velocity), T(start.acceleration)};
        axes.end[i] = {T(end.position), T(end.velocity), T(end.acceleration)};
        axes.limits[i] = lim.as<T>();
    }
    return axes;
}

} // namespace

TEST_SUITE("S-curve group") {

    TEST_CASE_TEMPLATE("axes in any state finish together in the state asked for, inside their limits", T, float, double) {
        Random     rnd{};
        int        waited = 0;
        const auto check = [&]<size_t N>(const Axes<N, T>& axes, bool to_rest) {
            const auto p = axes.plan();
            check_group(p, axes);
            const T longest = axes.longest();
            waited += (p.duration > longest * (T{1} + rounding<T>)) ? 1 : 0;
            CHECK((!to_rest || p.duration <= longest * (T{1} + rounding<T>))); // an axis that stops can take any longer time
        };
        for (int i = 0; i < 500; ++i) {
            CAPTURE(i);
            const bool to_rest = i % 3 == 0;
            check(any_axes<2, T>(rnd, to_rest), to_rest);
            check(any_axes<3, T>(rnd, to_rest), to_rest);
            check(any_axes<6, T>(rnd, to_rest), to_rest);
        }
        CHECK(waited > 20);
    }

    TEST_CASE_TEMPLATE("the axes' time is the one Ruckig brings them in at", T, float, double) {
        for (const GroupOracleCase& c : kGroupOracleCases) {
            CAPTURE(c.duration);
            const auto check = [&]<size_t N>(Axes<N, T> axes) {
                for (size_t i = 0; i < N; ++i) {
                    const auto& x = c.axes[i];
                    axes.start[i] = {T(0), T(x.v0), T(x.a0)};
                    axes.end[i] = {T(x.h), T(x.v1), T(x.a1)};
                    axes.limits[i] = {T(x.v_max), T(x.a_max), T(x.a_max), T(x.j_max)};
                }
                const auto p = axes.plan();
                check_group(p, axes);
                CHECK(static_cast<double>(p.duration) == doctest::Approx(c.duration).epsilon(damp::is_same_v<T, float> ? 1e-5 : 1e-10));
            };
            (c.count == 2) ? check(Axes<2, T>{}) : ((c.count == 3) ? check(Axes<3, T>{}) : check(Axes<4, T>{}));
        }
    }

    // On the lattice's grid of times, one that every axis takes is no earlier than the shared time. The moves planned for
    // it are themselves the proof that it is no later than the first.
    TEST_CASE_TEMPLATE("no earlier time of a grid has a move for every axis, by a search over every move", T, float, double) {
        Random        rnd{};
        constexpr int kSteps = 250;
        int           compared = 0;
        int           waited = 0;
        for (int k = 0; k < 400; ++k) {
            CAPTURE(k);
            constexpr size_t N = 2;
            const double     dt = rnd.decades(-3.0, 1.0);
            Axes<N, T>       axes{};
            std::vector<int> takes(kSteps + 1, 0);
            const auto       whole = [&](int lo, int hi) { return static_cast<int>(std::floor(rnd(lo, hi + 1.0))); };
            for (size_t i = 0; i < N; ++i) {
                const test::JerkLattice axis{.up = whole(1, 4), .down = whole(1, 4), .vmax = whole(4, 12)};
                const auto              any = [&] {
                    test::LatticeState s{};
                    do {
                        s.n = whole(-4, 4);
                        s.m = whole(-2 * axis.vmax, 2 * axis.vmax);
                        s.m += (s.m + s.n) % 2;
                    } while (!axis.holds(s.m, s.n));
                    return s;
                };
                const test::LatticeState start = any();
                const test::LatticeState end = any();
                const double             h = 0.25 * (start.m + end.m) * whole(1, 25) * rnd(0.6, 1.2); // near what a direct move covers
                const double             dv = rnd.decades(-2.0, 2.0);
                axes.start[i] = {T(0), T(0.5 * start.m * dv), T(start.n * dv / dt)};
                axes.end[i] = {T(h * dv * dt), T(0.5 * end.m * dv), T(end.n * dv / dt)};
                axes.limits[i] = {T(axis.vmax * dv), T(axis.up * dv / dt), T(axis.down * dv / dt), T(dv / (dt * dt))};
                test::for_each_time(
                    h, start, end, (2 * axis.vmax) + 10, 5, kSteps, [&](int m, int n, auto visit) { axis.moves(m, n, visit); },
                    [&](int step) {
                    ++takes[static_cast<size_t>(step)];
                    return false;
                }
                );
            }
            const auto p = axes.plan();
            check_group(p, axes);
            const auto first = std::find(takes.begin(), takes.end(), static_cast<int>(N));
            if (first != takes.end()) {
                ++compared;
                waited += (p.duration > axes.longest() * T(1.001)) ? 1 : 0;
                CHECK(static_cast<double>(p.duration) <= dt * static_cast<double>(first - takes.begin()) * (1.0 + (damp::is_same_v<T, float> ? 1e-4 : 1e-9)));
            }
        }
        CHECK(compared > 350);
        CHECK(waited > 20);
    }

    TEST_CASE_TEMPLATE("an axis blocks the times between a ramp that bends and one that comes round again", T, float, double) {
        // From 1 to 1.09 with an acceleration of 1 at both ends, over the distance of a direct ramp of about 0.1 s. A
        // longer one bends at most until 0.137 s, and after that the axis has to stop, go back, and come again.
        const TrajectoryLimits<T>   lim{T(2), T(3), T(3), T(10)};
        const TrajectoryLimits<T>   quick{T(1), T(1e3), T(1e3), T(1e6)};
        const TrajectoryBoundary<T> from{.velocity = T(1), .acceleration = T(1)};
        const TrajectoryBoundary<T> to{.position = T(0.1045), .velocity = T(1.09), .acceleration = T(1)};
        const T                     own = design::scurve(from, to, lim).duration;
        CHECK(own > T(0.075));
        CHECK(own < T(0.137));
        T   last = own;
        int jumps = 0;
        for (int k = 1; k < 300; ++k) { // the other axis takes any time from its least on
            CAPTURE(k);
            const T          time = own + (T(k) * T(0.01));
            const Axes<2, T> axes{{{from, {}}}, {{to, {.position = time - T(2e-3)}}}, {{lim, quick}}};
            const auto       p = axes.plan();
            check_group(p, axes);
            jumps += (p.duration > last + T(0.5)) ? 1 : 0;
            CHECK(p.duration >= last * (T(1) - rounding<T>));
            CHECK((jumps == 0 || p.duration <= damp::max(last, axes.longest()) * (T(1) + rounding<T>) || p.duration > last + T(0.5)));
            last = p.duration;
        }
        CHECK(jumps == 1);
    }

    TEST_CASE_TEMPLATE("targets that change on any tick move no axis with a step", T, float, double) {
        Random                                    rnd{};
        const T                                   dt = T(1e-3);
        const T                                   slack = T(1) + (damp::is_same_v<T, float> ? T(1e-4) : T(1e-9));
        const damp::array<TrajectoryLimits<T>, 3> limits{{{T(1), T(6), T(4), T(80)}, {T(0.5), T(2), T(2), T(40)}, {T(2), T(9), T(12), T(300)}}};
        damp::array<TrajectoryBoundary<T>, 3>     now{};
        Trajectory                                move{design::scurve(now, damp::array<TrajectoryBoundary<T>, 3>{{{T(0.1)}, {T(-0.1)}, {T(0)}}}, limits)};
        auto                                      ref = move.eval(T(0));
        for (int k = 0; k < 6000; ++k) {
            CAPTURE(k);
            if (k < 2000 || k % 40 == 0) { // every tick, and then while each move is under way
                damp::array<TrajectoryBoundary<T>, 3> to{};
                for (size_t i = 0; i < 3; ++i) {
                    now[i] = {.position = ref[i].position, .velocity = ref[i].velocity, .acceleration = ref[i].acceleration};
                    to[i] = {.position = T(rnd(-0.3, 0.3))};
                    if (k % 3 > 0) {
                        to[i].velocity = T(rnd(-0.4, 0.4));
                        to[i].acceleration = T(rnd(-1.5, 1.5));
                    }
                }
                REQUIRE(move.set_profile(design::scurve(now, to, limits)));
            }
            const auto next = move.step(dt);
            for (size_t i = 0; i < 3; ++i) {
                CAPTURE(i);
                const TrajectoryLimits<T>& lim = limits[i];
                CHECK(damp::abs(next[i].acceleration - ref[i].acceleration) <= lim.max_jerk * dt * slack);
                CHECK(damp::abs(next[i].velocity - ref[i].velocity) <= damp::max(lim.max_acceleration, lim.max_deceleration) * dt * slack);
                CHECK(damp::abs(next[i].position - ref[i].position) <= (lim.max_velocity * dt * slack) + (T(4) * damp::numeric_limits<T>::epsilon()));
                CHECK(damp::abs(next[i].velocity) <= lim.max_velocity * slack);
            }
            ref = next;
        }
    }

    TEST_CASE_TEMPLATE("a bank plays the group's moves at their own pace", T, float, double) {
        const TrajectoryLimits<T> lim{T(0.5), T(2), T(2), T(40)};
        const Axes<2, T>          axes{{{{T(0), T(0.3)}, {T(0), T(0.3)}}}, {{{T(1)}, {T(0.2)}}}, {{lim, lim}}};
        const auto                p = axes.plan();
        check_group(p, axes);

        const TrajectoryBank<2, Trajectory<design::ScurveResult<T>>> bank{damp::array{Trajectory{p.axes[0]}, Trajectory{p.axes[1]}}};
        CHECK(bank.scale(0) == T(1));
        CHECK(bank.scale(1) == T(1));
        CHECK(bank.duration() == p.duration);
        CHECK(bank.eval(T(0))[0].velocity == T(0.3));
        CHECK(bank.eval(T(0))[1].velocity == T(0.3));

        // Planned one by one, the bank slows the shorter move, and its start velocity with it
        const TrajectoryBank<2, Trajectory<design::ScurveResult<T>>> scaled{
            damp::array{Trajectory{design::scurve(axes.start[0], axes.end[0], lim)}, Trajectory{design::scurve(axes.start[1], axes.end[1], lim)}}
        };
        CHECK(scaled.eval(T(0))[1].velocity == doctest::Approx(0.08).epsilon(0.01));
    }

    TEST_CASE_TEMPLATE("axes that do not move, or are there already", T, float, double) {
        const TrajectoryLimits<T> lim{T(1), T(5), T(4), T(60)};
        const auto                three = [&](const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end) {
            return Axes<3, T>{{{{T(2)}, start, {T(-1), T(0.2)}}}, {{{T(2)}, end, {T(0.5)}}}, {{lim, lim, lim}}};
        };
        // A resting axis beside a moving one stays where it is
        const auto rest = three({T(7)}, {T(7)});
        const auto p = rest.plan();
        check_group(p, rest);
        for (int k = 0; k <= 10; ++k) {
            const auto s = p.eval(p.duration * T(k) / T(10));
            CHECK(s[0].position == T(2));
            CHECK(s[1].position == T(7));
            CHECK(s[0].velocity == T(0));
        }
        // One already at its target, but moving, has to come round to it again, and one a hair away has to go there
        for (const auto& [end, start] : {
                 std::pair{TrajectoryBoundary<T>{T(7), T(0.4), T(0.5)}, TrajectoryBoundary<T>{T(7), T(0.4), T(0.5)}},
                 std::pair{TrajectoryBoundary<T>{T(7), T(0.4)}, TrajectoryBoundary<T>{T(7), T(0.4)}},
                 std::pair{TrajectoryBoundary<T>{T(7), T(-0.4)}, TrajectoryBoundary<T>{T(7), T(0.4)}},
                 std::pair{TrajectoryBoundary<T>{T(7) * (T(1) + damp::numeric_limits<T>::epsilon())}, TrajectoryBoundary<T>{T(7)}},
                 std::pair{TrajectoryBoundary<T>{T(7)}, TrajectoryBoundary<T>{T(7), T(1.7), T(-3)}}, // past max_velocity
                 std::pair{TrajectoryBoundary<T>{T(7), T(1)}, TrajectoryBoundary<T>{T(7), T(-1)}},   // at it, both ways
             }) {
            const auto axes = three(start, end);
            check_group(axes.plan(), axes);
        }
        // Every axis there: an empty move
        const Axes<2, T> there{{{{T(1), T(0.5)}, {T(2)}}}, {{{T(1), T(0.5)}, {T(2)}}}, {{lim, lim}}};
        const auto       none = there.plan();
        CHECK(none.success);
        CHECK(none.duration == T(0));
        CHECK(none.eval(T(0))[0].velocity == T(0.5));
        // One axis alone has its least time
        const Axes<1, T> one{{{{T(0), T(0.3), T(1)}}}, {{{T(1), T(0.2)}}}, {{lim}}};
        CHECK(damp::abs(one.plan().duration - one.longest()) <= rounding<T> * one.longest());
    }

    TEST_CASE_TEMPLATE("a group with an axis that cannot be planned is refused, and holds its start", T, float, double) {
        using enum design::DesignStatus;
        const TrajectoryLimits<T> lim{T(1), T(5), T(4), T(60)};
        const Axes<2, T>          good{{{{T(1), T(0.3)}, {T(2)}}}, {{{T(3)}, {T(4)}}}, {{lim, lim}}};
        REQUIRE(good.plan().success);
        const auto refused = [&](auto&& change) {
            Axes<2, T> axes = good;
            change(axes);
            const auto p = axes.plan();
            CHECK_FALSE(p.success);
            CHECK(p.status == invalid_parameter);
            CHECK(p.duration == T(0));
            CHECK(p.axes[1].status == invalid_parameter);
            CHECK_FALSE(p.axes[0].success);
            CHECK(p.eval(T(1))[0].position == T(1));
            CHECK(p.eval(T(1))[1].position == axes.start[1].position);
            Trajectory move{good.plan()};
            CHECK_FALSE(move.set_profile(p));
            CHECK(move.valid());
        };
        for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            refused([&](auto& axes) { axes.end[1].position = bad; });
            refused([&](auto& axes) { axes.end[1].velocity = bad; });
            refused([&](auto& axes) { axes.start[1].velocity = bad; });
            refused([&](auto& axes) { axes.start[1].acceleration = bad; });
            refused([&](auto& axes) { axes.limits[1].max_jerk = bad; });
            refused([&](auto& axes) { axes.limits[1].max_velocity = bad; });
        }
        refused([&](auto& axes) { axes.end[1].velocity = T(1.5); });
        refused([&](auto& axes) { axes.limits[1].max_acceleration = T(0); });
    }

    TEST_CASE("a constexpr group deploys as its Law, its plan in flash") {
        static constexpr TrajectoryLimits<double> kLimits{0.5, 2.0, 2.0, 40.0};
        static constexpr auto                     kMoves = design::scurve(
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

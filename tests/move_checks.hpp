// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file move_checks.hpp
 * @brief Test helpers of design::scurve: a search over every move on a lattice, and the checks of a move between two states.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <vector>

#include "damp/backend.hpp"
#include "damp/trajectory/scurve.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

namespace damp::test {

using trajectory::TrajectoryBoundary;
using trajectory::TrajectoryLimits;

/// The least time, in steps, of a search over every move on a lattice: the speed is in steps of m, and the acceleration of
/// n, and `moves(m, n, visit)` gives each state that one step may go to, with the distance it covers. Every path is a move
/// inside the limits, so no least-time move takes longer.
struct LatticeState {
    int m{0};
    int n{0};
};

/// The steps, from 0 up to `most`, in which some move covers the distance: `found(step)` is called with each, until it returns true.
inline void for_each_time(double h, LatticeState start, LatticeState end, int speeds, int accels, int most_steps, auto moves, auto found) {
    constexpr double    none = 1e300;
    const int           width = (2 * accels) + 1;
    const auto          at = [&](int m, int n) { return static_cast<size_t>(((m + speeds) * width) + n + accels); };
    const size_t        states = static_cast<size_t>(((2 * speeds) + 1) * width);
    std::vector<double> most(states, -none); // the greatest and the least distance to each state
    std::vector<double> least(states, none);
    most[at(start.m, start.n)] = 0.0;
    least[at(start.m, start.n)] = 0.0;
    for (int step = 0; step <= most_steps; ++step) {
        if (least[at(end.m, end.n)] <= h && h <= most[at(end.m, end.n)] && found(step)) {
            return;
        }
        std::vector<double> next_most(states, -none);
        std::vector<double> next_least(states, none);
        for (int m = -speeds; m <= speeds; ++m) {
            for (int n = -accels; n <= accels; ++n) {
                const size_t from = at(m, n);
                if (most[from] <= -none) {
                    continue;
                }
                moves(m, n, [&](int to_m, int to_n, double dx) {
                    const size_t to = at(to_m, to_n);
                    next_most[to] = std::max(next_most[to], most[from] + dx);
                    next_least[to] = std::min(next_least[to], least[from] + dx);
                });
            }
        }
        most.swap(next_most);
        least.swap(next_least);
    }
}

/// The first of them.
double fewest_steps(double h, LatticeState start, LatticeState end, int speeds, int accels, auto moves) {
    double fewest = 1e300;
    for_each_time(h, start, end, speeds, accels, 3000, moves, [&](int step) {
        fewest = step;
        return true;
    });
    return fewest;
}

/// The S-curve lattice's axis, whose step of time and jerk are 1: the speed is m/2, and the acceleration n.
struct JerkLattice {
    int up{1};
    int down{1};
    int vmax{1};

    /// Twice the speed at which the jerk brings the acceleration to 0.
    static int settled(int m, int n) { return m + (n * std::abs(n)); }

    bool over_acceleration(int m, int n) const {
        const int both = std::min(up, down);
        const int limit = (m == 0) ? both : (((m > 0) == (n > 0)) ? up : down);
        return n != 0 && (std::abs(n) > limit || (m * n < 0 && n * n > (both * both) + std::abs(m)));
    }

    /// Whether an axis can come to the state and leave it inside the limits.
    bool holds(int m, int n) const {
        const int both = std::min(up, down);
        return std::abs(m) + (n * n) <= 2 * vmax && n * n <= (both * both) + std::abs(m) && !over_acceleration(m, n);
    }

    /// One step. From a state outside the limits the axis has one choice: the acceleration back under its limit, or the
    /// hardest braking, until the jerk can end it at max_velocity.
    void moves(int m, int n, auto visit) const {
        int forced = 2;
        if (over_acceleration(m, n) && std::abs(n) > ((m == 0) ? up : 0)) {
            forced = (n > 0) ? -1 : 1;
        } else if (const int s = settled(m, n); std::abs(s) > 2 * vmax) {
            const int brake = (s > 0) ? -1 : 1;
            for (const int j : {-brake, 0, brake}) {
                const int to_m = m + (2 * n) + j;
                const int to_n = n + j;
                if ((to_n * brake <= 0 || !over_acceleration(to_m, to_n)) && brake * settled(to_m, to_n) <= 2 * vmax) {
                    forced = j;
                }
            }
        }
        for (int j = -1; j <= 1; ++j) {
            const int  to_n = n + j;
            const int  to_m = m + (2 * n) + j;
            const bool turns = m * to_m < 0;
            const bool free = !over_acceleration(to_m, to_n) && std::abs(settled(to_m, to_n)) <= 2 * vmax
                           && (!turns || std::max(std::abs(n), std::abs(to_n)) <= std::min(up, down));
            if ((forced == 2) ? free : (j == forced)) {
                visit(to_m, to_n, (0.5 * (m + n)) + (j / 6.0));
            }
        }
    }
};

/// The ends, the joins, and the limits of a move between accelerating ends. A start outside a limit has until it is first
/// inside to come under it, at the jerk limit.
template<typename T>
void check_state_to_state(const design::ScurveResult<T>& p, const TrajectoryBoundary<T>& start, const TrajectoryBoundary<T>& end, const TrajectoryLimits<T>& limits) {
    const auto   lim = limits.template as<double>();
    const double tol = damp::is_same_v<T, float> ? 2e-3 : 1e-7;
    const double J = lim.max_jerk;
    const double least = std::min(lim.max_acceleration, lim.max_deceleration);
    const double most = std::max(lim.max_acceleration, lim.max_deceleration);
    const auto   settled = [&](double v, double a) { return v + (a * std::abs(a) / (2.0 * J)); };
    const double v0 = start.velocity;
    const double a0 = start.acceleration;
    const double speed = std::max({lim.max_velocity, std::abs(v0), std::abs(settled(v0, a0))});
    const double length = std::abs(static_cast<double>(end.position - start.position)) + (speed * static_cast<double>(p.duration));

    const auto near = [&](const TrajectoryState<T>& s, const auto& want) {
        CHECK(std::abs(static_cast<double>(s.position - want.position)) <= tol * length);
        CHECK(std::abs(static_cast<double>(s.velocity - want.velocity)) <= tol * speed);
        CHECK(std::abs(static_cast<double>(s.acceleration - want.acceleration)) <= tol * (most + std::abs(a0)));
    };
    TrajectoryState<T> at{.position = start.position, .velocity = start.velocity, .acceleration = start.acceleration};
    for (size_t i = 0; i < p.count; ++i) {
        near(p.segments[i].state(T(0)), at);
        at = p.segments[i].state(p.segments[i].duration);
    }
    near(at, end);
    for (const T t : {T(0), p.duration}) {
        const TrajectoryState<T>     s = p.eval(t);
        const TrajectoryBoundary<T>& want = (t > T(0)) ? end : start;
        CHECK(s.position == want.position);
        CHECK(s.velocity == want.velocity);
        CHECK(s.acceleration == want.acceleration);
    }

    bool accel_inside = false;
    bool speed_inside = false;
    for (int k = 0; k <= 400; ++k) {
        const auto   s = p.eval(p.duration * T(k) / T(400));
        const double v = s.velocity;
        const double a = s.acceleration;
        const bool   stops = std::abs(v) <= tol * speed; // where only rounding says which limit holds
        const double limit = stops ? least + std::sqrt(2.0 * J * tol * speed) : ((v * a > 0.0) ? lim.max_acceleration : lim.max_deceleration);
        const bool   under = std::abs(a) <= limit * (1.0 + tol);
        const bool   can_stop = v * a >= 0.0 || a * a <= ((least * least) + (2.0 * J * std::abs(v))) * (1.0 + tol);
        CHECK(std::abs(static_cast<double>(s.jerk)) <= J * (1.0 + tol));
        CHECK(std::abs(v) <= speed * (1.0 + tol));
        CHECK((under || !accel_inside));
        CHECK((under || stops || k == 0 || a * static_cast<double>(s.jerk) < 0.0)); // on its way back
        CHECK((std::abs(v) <= lim.max_velocity * (1.0 + tol) || !speed_inside));
        accel_inside = accel_inside || (under && can_stop && !stops);
        speed_inside = speed_inside || (std::abs(v) <= lim.max_velocity && std::abs(settled(v, a)) <= lim.max_velocity * (1.0 + tol));
    }
}

} // namespace damp::test

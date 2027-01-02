// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>

#include "damp/motion_pack.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;
using design::AccelerationLimit;
using design::CornerRadius;
using design::DecelerationLimit;
using design::DesignStatus;
using design::EndBoundary;
using design::JerkLimit;
using design::StartBoundary;
using design::VelocityLimit;
using design::Waypoints;

namespace {

using Point = ColVec<2>;

// A right angle: 0.3 m along x, and 0.2 m along y
constexpr Point         kFrom{0.0, 0.0};
constexpr Point         kCorner{0.3, 0.0};
constexpr Point         kTo{0.3, 0.2};
constexpr VelocityLimit kSpeed{0.5};

double size_of(const auto& states, auto member) {
    double squares = 0.0;
    for (const auto& s : states) {
        squares += static_cast<double>(s.*member) * static_cast<double>(s.*member);
    }
    return std::sqrt(squares);
}

/// What a walk along a move found, each as a share of its limit but for the distances
struct Walk {
    double velocity{0.0};
    double acceleration{0.0};
    double jerk{0.0};
    double passes{0.0};   ///< The farthest that a waypoint is passed at [LU]
    double off_line{0.0}; ///< The farthest from the nearest line [LU]
    double back{0.0};     ///< The fastest along a line in the wrong direction
};

template<size_t NAxes, size_t NPoints, typename T, typename Move>
Walk walk(const Move& move, const damp::array<ColVec<NAxes, T>, NPoints>& points, double v, double a, double j) {
    constexpr int                kSteps = 4000;
    const double                 dt = static_cast<double>(move.duration) / kSteps;
    Walk                         out{};
    damp::array<double, NPoints> nearest{};
    nearest.fill(1e9);
    for (int s = 0; s <= kSteps; ++s) {
        const auto at = move.eval(static_cast<T>(s * dt));
        using State = damp::remove_cvref_t<decltype(at[0])>;
        out.velocity = std::max(out.velocity, size_of(at, &State::velocity) / v);
        out.acceleration = std::max(out.acceleration, size_of(at, &State::acceleration) / a);
        out.jerk = std::max(out.jerk, size_of(at, &State::jerk) / j);
        double off = 1e9;
        double forward = -1e9; // along the line that it goes with best
        for (size_t k = 0; k < NPoints; ++k) {
            double to_point = 0.0;
            double length = 0.0;
            double along = 0.0;
            double speed = 0.0;
            for (size_t i = 0; i < NAxes; ++i) {
                const double x = static_cast<double>(at[i].position) - static_cast<double>(points[k](i));
                to_point += x * x;
                if (k + 1 < NPoints) {
                    const double d = static_cast<double>(points[k + 1](i)) - static_cast<double>(points[k](i));
                    length += d * d;
                    along += x * d;
                    speed += static_cast<double>(at[i].velocity) * d;
                }
            }
            nearest[k] = std::min(nearest[k], std::sqrt(to_point));
            if (k + 1 < NPoints) {
                const double share = std::clamp(along / length, 0.0, 1.0);
                const double distance = std::sqrt(std::max(to_point - (2.0 * share * along) + (share * share * length), 0.0));
                off = std::min(off, distance);
                forward = std::max(forward, speed / std::sqrt(length));
            }
        }
        out.off_line = std::max(out.off_line, off);
        out.back = std::max(out.back, -forward);
    }
    for (size_t k = 1; k + 1 < NPoints; ++k) {
        out.passes = std::max(out.passes, nearest[k] - (v * dt));
    }
    return out;
}

} // namespace

TEST_SUITE("Moves through waypoints under limits") {
    TEST_CASE("a right angle's corner is taken at the speed that its radius allows, in closed form, and in a constant expression") {
        // The velocity turns by v·√2 in the time v·√2/a, and covers half of that along each line: v² = √2·a·r
        constexpr auto kMove = design::trajectory(StartBoundary{kFrom}, EndBoundary{kTo}, Waypoints{kCorner}, CornerRadius{0.02}, kSpeed, AccelerationLimit{2.0});
        static_assert(kMove.success);
        constexpr double kThrough = damp::sqrt(damp::numbers::sqrt2_v<double> * 2.0 * 0.02);
        bool             turned = false;
        for (size_t k = 0; k < kMove.count; ++k) {
            const auto& phase = kMove.phases[k];
            if (std::abs(phase.acceleration[0]) > 1e-9 && std::abs(phase.acceleration[1]) > 1e-9) { // the turn
                turned = true;
                CHECK(phase.velocity[0] == doctest::Approx(kThrough));
                CHECK(phase.position[0] == doctest::Approx(0.28));
                CHECK(std::hypot(phase.acceleration[0], phase.acceleration[1]) == doctest::Approx(2.0));
            }
        }
        CHECK(turned);
        const auto end = kMove.eval(kMove.duration);
        CHECK(end[0].position == 0.3); // bit for bit
        CHECK(end[1].position == 0.2);
        CHECK(end[1].velocity == 0.0);
        CHECK(kMove.eval(-1.0)[0].position == 0.0);
    }

    TEST_CASE_TEMPLATE("random paths keep every limit, round each corner within its radius, and go back along no line", T, float, double) {
        std::mt19937                           rng(11);
        std::uniform_real_distribution<double> uniform(0.0, 1.0);
        const double                           tol = damp::is_same_v<T, float> ? 1e-3 : 1e-9;
        for (int path = 0; path < 60; ++path) {
            CAPTURE(path);
            damp::array<ColVec<3, T>, 9> points{};
            for (auto& p : points) {
                for (size_t i = 0; i < 3; ++i) {
                    p(i) = static_cast<T>(uniform(rng) * std::pow(10.0, -1.5 * uniform(rng))); // from a few millimeters apart to a meter
                }
            }
            damp::array<ColVec<3, T>, 7> via{};
            for (size_t k = 0; k < 7; ++k) {
                via[k] = points[k + 1];
            }
            const double v = std::pow(10.0, -1.0 + uniform(rng));
            const double a = std::pow(10.0, -0.5 + (2.0 * uniform(rng)));
            const double j = a * std::pow(10.0, 1.0 + uniform(rng));
            const double radius = 0.05 * uniform(rng);

            const auto check = [&](const auto& move, bool jerk) {
                REQUIRE(move.status == DesignStatus::ok);
                const auto found = walk(move, points, v, a, j);
                CHECK(found.velocity < 1.0 + tol);
                CHECK(found.acceleration < 1.0 + tol);
                if (jerk) {
                    CHECK(found.jerk < 1.0 + tol);
                }
                CHECK(found.passes <= (radius / 2.0) + tol);
                CHECK(found.off_line <= (radius / 2.0) + tol);
                CHECK(found.back <= tol * v);
                for (size_t i = 0; i < 3; ++i) {
                    CHECK(move.eval(T{0})[i].position == points[0](i));
                    CHECK(move.eval(move.duration)[i].position == points[8](i));
                }
            };
            check(design::trajectory(StartBoundary{points[0]}, EndBoundary{points[8]}, Waypoints{via}, CornerRadius{radius}, VelocityLimit{v}, AccelerationLimit{a}, JerkLimit{j}), true);
            check(design::trajectory(StartBoundary{points[0]}, EndBoundary{points[8]}, Waypoints{via}, CornerRadius{radius}, VelocityLimit{v}, AccelerationLimit{a}), false);
        }
    }

    TEST_CASE("without a radius the move takes the time of a move to each point, and stops there") {
        constexpr AccelerationLimit kAccel{2.0};
        constexpr DecelerationLimit kBrake{3.0};
        constexpr JerkLimit         kJerk{40.0};
        const auto                  move = design::trajectory(StartBoundary{kFrom}, EndBoundary{kTo}, Waypoints{kCorner}, kSpeed, kAccel, kBrake, kJerk);
        REQUIRE(move.success);
        const auto one = design::trajectory(StartBoundary{kFrom}, EndBoundary{kCorner}, kSpeed, kAccel, kBrake, kJerk);
        const auto two = design::trajectory(StartBoundary{kCorner}, EndBoundary{kTo}, kSpeed, kAccel, kBrake, kJerk);
        CHECK(move.duration == doctest::Approx(one.duration + two.duration).epsilon(1e-12));
        const auto there = move.eval(one.duration);
        CHECK(there[0].position == doctest::Approx(0.3));
        CHECK(std::abs(there[0].velocity) + std::abs(there[1].velocity) < 1e-9);

        // and a radius makes it faster
        double last = move.duration;
        for (const double radius : {0.005, 0.02, 0.08}) {
            const auto rounded = design::trajectory(StartBoundary{kFrom}, EndBoundary{kTo}, Waypoints{kCorner}, CornerRadius{radius}, kSpeed, kAccel, kBrake, kJerk);
            REQUIRE(rounded.success);
            CHECK(rounded.duration <= last); // at 5 mm a stop is still faster
            last = rounded.duration;
        }
        CHECK(last < 0.93 * move.duration);
    }

    TEST_CASE("points on one line are no corners: the move through them is the move past them") {
        damp::array<Point, 19> via{};
        for (size_t k = 0; k < 19; ++k) {
            const double share = static_cast<double>(k + 1) / 20.0;
            via[k] = Point{0.3 * share, 0.4 * share};
        }
        const auto through = design::trajectory(StartBoundary{Point{0.0, 0.0}}, EndBoundary{Point{0.3, 0.4}}, Waypoints{via}, kSpeed, AccelerationLimit{2.0}, JerkLimit{40.0});
        const auto straight = design::trajectory(StartBoundary{Point{0.0, 0.0}}, EndBoundary{Point{0.3, 0.4}}, kSpeed, AccelerationLimit{2.0}, JerkLimit{40.0});
        REQUIRE(through.success);
        REQUIRE(straight.success);
        // The acceleration comes back to 0 at each point, which costs some of it
        CHECK(through.duration >= straight.duration * (1.0 - 1e-12));
        CHECK(through.duration < 1.5 * straight.duration);
        const auto trapezoid = design::trajectory(StartBoundary{Point{0.0, 0.0}}, EndBoundary{Point{0.3, 0.4}}, Waypoints{via}, kSpeed, AccelerationLimit{2.0});
        const auto plain = design::trajectory(StartBoundary{Point{0.0, 0.0}}, EndBoundary{Point{0.3, 0.4}}, kSpeed, AccelerationLimit{2.0});
        CHECK(trapezoid.duration == doctest::Approx(plain.duration).epsilon(1e-9)); // with nothing to ramp, none
    }

    TEST_CASE("it slows down in time for a corner that comes after several short lines, and a turn back is a stop in all but name") {
        // 50 points of 2 mm each at a slight angle, and then a hairpin
        damp::array<Point, 50> via{};
        double                 heading = 0.0;
        Point                  at{0.0, 0.0};
        for (size_t k = 0; k < 50; ++k) {
            at = Point{at(0) + (0.002 * std::cos(heading)), at(1) + (0.002 * std::sin(heading))};
            via[k] = at;
            heading += 0.02;
        }
        const Point end{at(0) - 0.05, at(1)};
        const auto  move = design::trajectory(StartBoundary{Point{0.0, 0.0}}, EndBoundary{end}, Waypoints{via}, CornerRadius{0.001}, VelocityLimit{1.0}, AccelerationLimit{5.0});
        REQUIRE(move.success);
        damp::array<Point, 52> points{};
        for (size_t k = 0; k < 50; ++k) {
            points[k + 1] = via[k];
        }
        points[51] = end;
        const auto found = walk(move, points, 1.0, 5.0, 1.0);
        CHECK(found.velocity > 0.4); // fast through the short lines
        CHECK(found.velocity < 1.0 + 1e-9);
        CHECK(found.acceleration < 1.0 + 1e-9);
        CHECK(found.passes < 1e-3);
    }

    TEST_CASE("it plays as any move does: in float, from flash, and planned again") {
        static constexpr auto kMove = design::trajectory(StartBoundary{kFrom}, EndBoundary{kTo}, Waypoints{kCorner}, CornerRadius{0.02}, kSpeed, AccelerationLimit{2.0}, JerkLimit{40.0});
        static_assert(kMove.success);
        Law<kMove, float> player{};
        auto              ref = player.step(1e-3F);
        while (!player.done()) {
            ref = player.step(1e-3F);
        }
        CHECK(ref[0].position == 0.3F);
        CHECK(ref[1].position == 0.2F);
        static_assert(sizeof(player) <= 2 * sizeof(float));

        trajectory::Trajectory held{kMove.as<float>()};
        CHECK(held.valid());
        const auto back = design::trajectory(
            StartBoundary{ColVec{0.3F, 0.2F}}, EndBoundary{ColVec{0.0F, 0.0F}}, Waypoints{ColVec{0.0F, 0.2F}}, CornerRadius{0.02F}, kSpeed, AccelerationLimit{2.0}, JerkLimit{40.0}
        );
        CHECK(held.set_profile(back));
    }

    TEST_CASE("what it refuses") {
        const auto plan = [](const Point& from, const Point& via, double radius, double v) {
            return design::trajectory(StartBoundary{from}, EndBoundary{kTo}, Waypoints{via}, CornerRadius{radius}, VelocityLimit{v}, AccelerationLimit{2.0}, JerkLimit{40.0});
        };
        CHECK(plan(kFrom, kCorner, 0.01, 0.5).success);
        CHECK(plan(kFrom, kFrom, 0.01, 0.5).status == DesignStatus::invalid_parameter); // two points at one place
        CHECK(plan(kFrom, kTo, 0.01, 0.5).status == DesignStatus::invalid_parameter);
        CHECK(plan(kFrom, kCorner, -0.01, 0.5).status == DesignStatus::invalid_parameter);
        CHECK(plan(kFrom, kCorner, runtime_nan<double>(), 0.5).status == DesignStatus::invalid_parameter);
        CHECK(plan(kFrom, kCorner, 0.01, 0.0).status == DesignStatus::invalid_parameter);
        CHECK(plan(Point{runtime_nan<double>(), 0.0}, kCorner, 0.01, 0.5).status == DesignStatus::invalid_parameter);
        const auto held = plan(Point{1.0, 2.0}, kCorner, -0.01, 0.5); // a failed one holds its start
        CHECK(held.eval(0.5)[1].position == 2.0);

        // A start that moves, in the state that a player commanded last
        damp::array<TrajectoryState<double>, 2> moving{};
        moving[0].velocity = 0.1;
        CHECK(design::trajectory(StartBoundary{moving}, EndBoundary{kTo}, Waypoints{kCorner}, kSpeed, AccelerationLimit{2.0}).status == DesignStatus::invalid_parameter);
        moving[0].velocity = 0.0;
        CHECK(design::trajectory(StartBoundary{moving}, EndBoundary{kTo}, Waypoints{kCorner}, kSpeed, AccelerationLimit{2.0}).success);

        // What no call can be made of (checks/refusals/move_waypoints_limits.cpp)
        using design::detail::MoveCall;
        using design::detail::MoveFault;
        using P = StartBoundary<Point>;
        using E = EndBoundary<Point>;
        using One = Waypoints<1, Point>;
        static_assert(MoveCall<P, E, One, VelocityLimit<>, AccelerationLimit<>>::fault == MoveFault::none);
        static_assert(MoveCall<P, E, One, CornerRadius<>, VelocityLimit<>, AccelerationLimit<>, JerkLimit<>>::fault == MoveFault::none);
        static_assert(MoveCall<P, E, One, VelocityLimit<Point>, AccelerationLimit<Point>>::fault == MoveFault::via_limits);
        static_assert(MoveCall<StartBoundary<Point, Point>, E, One, VelocityLimit<>, AccelerationLimit<>>::fault == MoveFault::via_limits);
        static_assert(MoveCall<P, E, One, VelocityLimit<>, AccelerationLimit<>, JerkLimit<>, design::SnapLimit<>>::fault == MoveFault::via_limits);
        static_assert(MoveCall<StartBoundary<double>, EndBoundary<double>, Waypoints<1, double>, VelocityLimit<>, AccelerationLimit<>>::fault == MoveFault::via_limits);
        static_assert(MoveCall<P, E, One>::fault == MoveFault::no_timing);
    }
}

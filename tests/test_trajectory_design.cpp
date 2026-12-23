// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_trajectory_design.cpp
 * @brief design::trajectory: which move each set of options gives, the moves of several axes, and what is refused at run time
 *
 * The solvers under it have suites of their own (test_trajectory.cpp, test_spline.cpp, and on), and what does not compile is
 * test_refusals.cpp's.
 */

#include <cmath>
#include <cstdint>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/law.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "doctest.h"
#include "moves.hpp"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::design;
using damp::design::detail::MoveEnd;

namespace {

/// The same state at every time, to a tolerance of the move's size.
template<typename A, typename B>
void check_same(const A& a, const B& b, double tol) {
    REQUIRE(a.success == b.success);
    CHECK(static_cast<double>(a.duration) == doctest::Approx(static_cast<double>(b.duration)).epsilon(tol));
    for (int k = 0; k <= 50; ++k) {
        const auto   t = a.duration * static_cast<decltype(a.duration)>(k) / 50;
        const auto   p = a.eval(t);
        const auto   q = b.eval(t);
        const double size = 1.0 + std::abs(static_cast<double>(q.position));
        CHECK(std::abs(static_cast<double>(p.position - q.position)) <= tol * size);
        CHECK(std::abs(static_cast<double>(p.velocity - q.velocity)) <= tol * 10.0);
    }
}

struct Random {
    uint64_t seed;
    double   operator()(double lo, double hi) {
        seed = (seed * 6364136223846793005ull) + 1442695040888963407ull;
        return lo + ((hi - lo) * (static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53)));
    }
};

constexpr VelocityLimit     kSpeed{0.5};
constexpr AccelerationLimit kAccel{2.0};
constexpr DecelerationLimit kBrake{1.0};
constexpr JerkLimit         kJerk{40.0};

} // namespace

TEST_SUITE("Trajectory design") {
    TEST_CASE_TEMPLATE("the limits given pick the profile, and the options may come in any order", T, float, double) {
        const damp::trajectory::TrajectoryLimits<T> lim{T(0.5), T(2), T(1), T(40)};
        const auto                                  trapezoid = design::trajectory(StartBoundary{T(0.1), T(0.2)}, EndBoundary{T(0.6)}, kSpeed, kAccel, kBrake);
        const auto                                  curve = design::trajectory(StartBoundary{T(0.1), T(0.2), T(0.5)}, EndBoundary{T(0.6)}, kJerk, kBrake, kAccel, kSpeed);
        const auto                                  smooth = design::trajectory(StartBoundary{T(0.1), T(0.2)}, EndBoundary{T(0.6)}, kSpeed, kAccel, kBrake, kJerk, SnapLimit{5000.0});
        static_assert(std::is_same_v<decltype(trapezoid), const TrapezoidalResult<T>>);
        static_assert(std::is_same_v<decltype(curve), const ScurveResult<T>>);
        static_assert(std::is_same_v<decltype(smooth), const SnapLimitedResult<T>>);
        check_same(trapezoid, test::trapezoidal<T>({T(0.1), T(0.2)}, {T(0.6)}, lim), 1e-12);
        check_same(curve, test::scurve<T>({T(0.1), T(0.2), T(0.5)}, {T(0.6)}, lim), 1e-12);
        check_same(smooth, test::snap_limited<T>({T(0.1), T(0.2)}, {T(0.6)}, lim, T(5000)), 1e-12);

        // without a DecelerationLimit it brakes as hard as it speeds up
        check_same(design::trajectory(StartBoundary{T(0)}, EndBoundary{T(1)}, kSpeed, kAccel), test::trapezoidal<T>({}, {T(1)}, {T(0.5), T(2), T(2)}), 1e-12);
    }

    TEST_CASE("the start's position sets the scalar, a double for an integer") {
        static_assert(std::is_same_v<decltype(design::trajectory(StartBoundary{0.0f}, EndBoundary{0.2}, kSpeed, kAccel)), TrapezoidalResult<float>>);
        static_assert(std::is_same_v<decltype(design::trajectory(StartBoundary{0}, EndBoundary{1}, VelocityLimit{1}, AccelerationLimit{2})), TrapezoidalResult<double>>);
        CHECK(design::trajectory(StartBoundary{0}, EndBoundary{1}, VelocityLimit{1}, AccelerationLimit{2}).duration == doctest::Approx(1.5));
    }

    TEST_CASE_TEMPLATE("a commanded state is a start: as much of it as the move holds, and never its jerk", T, float, double) {
        const TrajectoryState<T> ref{.position = T(0.1), .velocity = T(0.2), .acceleration = T(1), .jerk = T(-40)};
        check_same(
            design::trajectory(StartBoundary{ref}, EndBoundary{T(0.6)}, kSpeed, kAccel, kJerk),
            design::trajectory(StartBoundary{T(0.1), T(0.2), T(1)}, EndBoundary{T(0.6)}, kSpeed, kAccel, kJerk), 1e-15
        );
        check_same(
            design::trajectory(StartBoundary{ref}, EndBoundary{T(0.6)}, kSpeed, kAccel), design::trajectory(StartBoundary{T(0.1), T(0.2)}, EndBoundary{T(0.6)}, kSpeed, kAccel), 1e-15
        );
        // in a time given, the other end says how much of it
        const auto quintic = design::trajectory(StartBoundary{ref}, EndBoundary{T(0.6), kZero, kZero}, Times{0.8});
        static_assert(std::is_same_v<decltype(quintic), const PolyTrajectoryResult<5, T>>);
        CHECK(quintic.eval_jet(T(0))[2] == doctest::Approx(1.0));
        static_assert(std::is_same_v<decltype(design::trajectory(StartBoundary{ref}, EndBoundary{ref}, Times{0.8})), PolyTrajectoryResult<5, T>>);

        // a snap limit has no plan for a start that speeds up, and says so
        CHECK(design::trajectory(StartBoundary{ref}, EndBoundary{T(0.6)}, kSpeed, kAccel, kJerk, SnapLimit{5000.0}).status == DesignStatus::invalid_parameter);
        const TrajectoryState<T> steady{.position = T(0.1), .velocity = T(0.2)};
        CHECK(design::trajectory(StartBoundary{steady}, EndBoundary{T(0.6)}, kSpeed, kAccel, kJerk, SnapLimit{5000.0}).success);
    }

    TEST_CASE_TEMPLATE("in a given time, what the ends give is the order of the curve", T, float, double) {
        const auto line = design::trajectory(StartBoundary{T(0)}, EndBoundary{T(0.2)}, Times{0.8});
        static_assert(std::is_same_v<decltype(line), const PolyTrajectoryResult<1, T>>);
        CHECK(line.eval(T(0.4)).position == doctest::Approx(0.1));
        CHECK(line.eval(T(0.4)).velocity == doctest::Approx(0.25));
        for (const T t : {T(0.8), T(2)}) { // it stops where it ends: nothing asked for a velocity there
            CHECK(line.eval(t).position == T(0.2));
            CHECK(line.eval(t).velocity == T(0));
        }
        static_assert(std::is_same_v<decltype(design::trajectory(StartBoundary{T(0), kZero}, EndBoundary{T(1), kZero}, Times{1.0})), PolyTrajectoryResult<3, T>>);
        static_assert(std::is_same_v<decltype(design::trajectory(StartBoundary{T(0), 0, 0, 0}, EndBoundary{T(1), 0, 0, 0}, Times{1.0})), PolyTrajectoryResult<7, T>>);

        // through the snap at both ends: a load that a trolley's acceleration carries by its fourth derivative
        const auto nonic = design::trajectory(StartBoundary{T(0), 0, 0, 0, 0}, EndBoundary{T(1), T(1.5), T(-2), T(3), T(20)}, Times{1.0});
        static_assert(std::is_same_v<decltype(nonic), const PolyTrajectoryResult<9, T>>);
        REQUIRE(nonic.success);
        const auto near_end = nonic.template eval_jet<5>(T(1) - T(1e-6));
        CHECK(near_end[1] == doctest::Approx(1.5).epsilon(1e-3));
        CHECK(near_end[3] == doctest::Approx(3.0).epsilon(1e-2));
        CHECK(near_end[4] == doctest::Approx(20.0).epsilon(1e-2));
        CHECK(design::trajectory(StartBoundary{T(0)}, EndBoundary{T(1)}, Times{0.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::trajectory(StartBoundary{T(0)}, EndBoundary{T(1)}, Times{damp::test::runtime_nan<T>()}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("waypoints are passed at their times, on one axis and on two", T, float, double) {
        const auto one = design::trajectory(StartBoundary{T(0), kZero}, EndBoundary{T(0.5), T(0.2)}, Waypoints{0.3, 0.1}, Times{0.5, 0.9, 1.5});
        static_assert(std::is_same_v<decltype(one), const SplineResult<4, 3, T>>);
        REQUIRE(one.success);
        CHECK(one.eval(T(0.5)).position == doctest::Approx(0.3));
        CHECK(one.eval(T(0.9)).position == doctest::Approx(0.1));

        const auto two = design::trajectory(
            StartBoundary{ColVec{T(0), T(1)}, kZero, kZero}, EndBoundary{ColVec{0.5, 1.0}, kZero, kZero}, Waypoints{ColVec{0.3, 1.2}, ColVec{0.1, 1.5}}, Times{0.5, 0.9, 1.5}
        );
        static_assert(std::is_same_v<decltype(two), const MoveGroupResult<2, SplineResult<4, 5, T>>>);
        REQUIRE(two.success);
        damp::trajectory::Trajectory player{two};
        CHECK(player.eval(T(0))[1].position == T(1));
        CHECK(player.eval(T(0.5))[0].position == doctest::Approx(0.3));
        CHECK(player.eval(T(0.9))[1].position == doctest::Approx(1.5));
        CHECK(player.eval(T(1.5))[0].position == T(0.5));

        const damp::array<double, 2> points{0.3, 0.1};
        const damp::array<double, 3> times{0.5, 0.9, 1.5};
        check_same(one, design::trajectory(StartBoundary{T(0), kZero}, EndBoundary{T(0.5), T(0.2)}, Waypoints{points}, Times{times}), 1e-15);

        const auto back = design::trajectory(StartBoundary{T(0), kZero}, EndBoundary{T(0.5), kZero}, Waypoints{0.3, 0.1}, Times{0.5, 0.5, 1.5});
        CHECK(back.status == DesignStatus::invalid_parameter);
        CHECK(back.eval(T(1)).position == T(0));
        CHECK(design::trajectory(StartBoundary{T(0), kZero}, EndBoundary{T(0.5), kZero}, Waypoints{0.3}, Times{0.0, 1.0}).status == DesignStatus::invalid_parameter); // at the start's time
    }

    TEST_CASE_TEMPLATE("axes that move stop where they are under a limit along the line, and take no target off it", T, float, double) {
        const auto check_stop = [](const auto& start, const ColVec<2, T>& here, const ColVec<2, T>& v, const auto&... limits) {
            const auto stop = design::trajectory(start, EndBoundary{here}, limits...);
            REQUIRE(stop.success);
            damp::trajectory::Trajectory player{stop};
            const double                 speed = std::hypot(static_cast<double>(v[0]), static_cast<double>(v[1]));
            const double                 tol = std::is_same_v<T, float> ? 1e-5 : 1e-12;
            double                       last = speed;
            double                       farthest = 0.0;
            for (int k = 0; k <= 200; ++k) {
                const auto   at = player.eval(stop.duration * static_cast<T>(k) / T(200));
                const double dx = static_cast<double>(at[0].position - here[0]);
                const double dy = static_cast<double>(at[1].position - here[1]);
                const double now = ((static_cast<double>(at[0].velocity) * static_cast<double>(v[0])) + (static_cast<double>(at[1].velocity) * static_cast<double>(v[1]))) / speed;
                REQUIRE(std::abs((dx * static_cast<double>(v[1])) - (dy * static_cast<double>(v[0]))) <= tol * speed);      // on the line it moved along
                REQUIRE(std::hypot(static_cast<double>(at[0].velocity), static_cast<double>(at[1].velocity)) <= 1.0 + tol); // under the number
                REQUIRE(std::abs(now - last) <= (5.0 * static_cast<double>(stop.duration) / 200.0) + tol);                  // and its acceleration
                last = now;
                farthest = std::max(farthest, std::hypot(dx, dy));
            }
            CHECK(farthest > 0.5 * speed * speed / 5.0 * 0.99); // no shorter than its brakes allow
            const auto end = player.eval(stop.duration);
            CHECK(end[0].position == here[0]);
            CHECK(end[1].position == here[1]);
            CHECK(end[0].velocity == T(0));
        };
        const ColVec<2, T> here{T(0.3), T(-0.2)};
        const ColVec<2, T> v{T(0.1), T(0.05)};
        check_stop(StartBoundary{here, v}, here, v, VelocityLimit{1.0}, AccelerationLimit{5.0});
        check_stop(StartBoundary{here, v}, here, v, VelocityLimit{1.0}, AccelerationLimit{5.0}, JerkLimit{50.0});
        check_stop(StartBoundary{here, v, ColVec<2, T>{T(-1), T(-0.5)}}, here, v, VelocityLimit{1.0}, AccelerationLimit{5.0}, JerkLimit{50.0}); // on its brakes already

        // At rest there is nothing to do, and a target off the line the axes move along needs a limit for each.
        const auto stay = design::trajectory(StartBoundary{here}, EndBoundary{here}, VelocityLimit{1.0}, AccelerationLimit{5.0}, JerkLimit{50.0});
        CHECK(stay.success);
        CHECK(stay.duration == T(0));
        const ColVec<2, T> there{T(0.3), T(0.4)};
        CHECK(design::trajectory(StartBoundary{here, v}, EndBoundary{there}, VelocityLimit{1.0}, AccelerationLimit{5.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::trajectory(StartBoundary{here, v}, EndBoundary{there}, VelocityLimit{ColVec{1.0, 1.0}}, AccelerationLimit{ColVec{5.0, 5.0}}).success);
        const ColVec<2, T> bad{T(0.1), damp::test::runtime_nan<T>()};
        CHECK(design::trajectory(StartBoundary{here, bad}, EndBoundary{here}, VelocityLimit{1.0}, AccelerationLimit{5.0}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("from rest to rest, several axes go in a straight line, under a limit along it or one for each", T, float, double) {
        Random       rnd{0x51ull};
        const double tol = std::is_same_v<T, float> ? 2e-5 : 1e-12;
        for (int trial = 0; trial < 200; ++trial) {
            ColVec<6, T> a{};
            ColVec<6, T> b{};
            ColVec<6, T> v{};
            ColVec<6, T> acc{};
            ColVec<6, T> jerk{};
            double       length = 0.0;
            for (size_t i = 0; i < 6; ++i) {
                a[i] = T(rnd(-1.0, 1.0));
                b[i] = (trial % 5 == 0 && i % 2 == 1) ? a[i] : T(a[i] + T(rnd(-1.0, 1.0))); // some axes stay
                v[i] = T(rnd(0.2, 2.0));
                acc[i] = T(rnd(1.0, 10.0));
                jerk[i] = T(rnd(10.0, 200.0));
                length += std::pow(static_cast<double>(b[i] - a[i]), 2);
            }
            length = std::sqrt(length);
            const bool each = trial % 2 == 0;
            const auto check = [&](const auto& p) {
                REQUIRE(p.success);
                double most = 0.0; // of its limits that any axis uses
                for (int k = 0; k <= 60; ++k) {
                    const auto s = p.eval(p.duration * T(k) / T(60));
                    double     speed = 0.0;
                    double     along = 0.0;
                    for (size_t i = 0; i < 6; ++i) {
                        speed += std::pow(static_cast<double>(s[i].velocity), 2);
                        along += static_cast<double>(s[i].position - a[i]) * static_cast<double>(b[i] - a[i]) / (length * length);
                    }
                    for (size_t i = 0; i < 6; ++i) {
                        CHECK(std::abs(static_cast<double>(s[i].position - a[i]) - (along * static_cast<double>(b[i] - a[i]))) <= tol * 4.0);
                        if (each) {
                            most = std::max({most, std::abs(double(s[i].velocity / v[i])), std::abs(double(s[i].acceleration / acc[i])), std::abs(double(s[i].jerk / jerk[i]))});
                        }
                    }
                    if (!each) {
                        most = std::max(most, std::sqrt(speed) / 0.5);
                    }
                }
                CHECK(most <= 1.0 + 1e-3);
                CHECK(most > 0.3);
                for (size_t i = 0; i < 6; ++i) {
                    CHECK(p.eval(T(0))[i].position == a[i]);
                    CHECK(p.eval(p.duration)[i].position == b[i]);
                    CHECK(p.eval(p.duration)[i].velocity == T(0));
                }
            };
            if (each) {
                const auto p = design::trajectory(StartBoundary{a}, EndBoundary{b}, VelocityLimit{v}, AccelerationLimit{acc}, JerkLimit{jerk});
                static_assert(std::is_same_v<decltype(p), const MoveGroupResult<6, ScurveResult<T>>>);
                check(p);
                check(design::trajectory(StartBoundary{a}, EndBoundary{b}, VelocityLimit{v}, AccelerationLimit{acc}, JerkLimit{jerk}, SnapLimit{ColVec<6, T>{jerk * T(100)}}));
            } else {
                const auto p = design::trajectory(StartBoundary{a}, EndBoundary{b}, kSpeed, kAccel, kJerk);
                check(p);
                CHECK(static_cast<double>(p.duration) == doctest::Approx(design::trajectory(StartBoundary{0.0}, EndBoundary{length}, kSpeed, kAccel, kJerk).duration).epsilon(1e-5));
                check(design::trajectory(StartBoundary{a}, EndBoundary{b}, kSpeed, kAccel));
            }
        }
    }

    TEST_CASE_TEMPLATE("a move along a line goes on from any point of it, and a start that points off it is refused", T, float, double) {
        const ColVec                 from{T(0), T(0), T(0)};
        const ColVec                 to{T(0.3), T(0.4), T(-0.2)};
        damp::trajectory::Trajectory move{design::trajectory(StartBoundary{from}, EndBoundary{to}, kSpeed, kAccel, kJerk)};
        const T                      whole = move.duration();
        auto                         ref = move.eval(T(0));
        while (move.time() < T(0.3)) {
            ref = move.step(T(1e-3));
        }
        const T    spent = move.time();
        const auto on = design::trajectory(StartBoundary{ref}, EndBoundary{to}, kSpeed, kAccel, kJerk); // the same type, though it starts moving
        REQUIRE(move.set_profile(on));
        CHECK(static_cast<double>(spent + on.duration) == doctest::Approx(static_cast<double>(whole)).epsilon(2e-3));
        CHECK(move.eval(T(0))[1].velocity == ref[1].velocity);
        CHECK(move.eval(T(0))[1].acceleration == ref[1].acceleration);

        const auto off = design::trajectory(StartBoundary{ref}, EndBoundary{ColVec{T(0), T(0.4), T(0)}}, kSpeed, kAccel, kJerk);
        CHECK(off.status == DesignStatus::invalid_parameter);
        CHECK(off.eval(T(1))[0].position == ref[0].position);
        CHECK_FALSE(move.set_profile(off));
    }

    TEST_CASE_TEMPLATE("axes that move, with a limit each, take over without a step and arrive together", T, float, double) {
        const VelocityLimit     speed{ColVec{0.5, 1.0}};
        const AccelerationLimit accel{ColVec{2.0, 4.0}};
        const JerkLimit         jerk{ColVec{40.0, 80.0}};

        damp::trajectory::Trajectory move{design::trajectory(StartBoundary{ColVec{T(0), T(0)}}, EndBoundary{ColVec{0.5, 0.5}}, speed, accel, jerk)};
        auto                         ref = move.eval(T(0));
        for (int k = 0; k < 300; ++k) {
            ref = move.step(T(1e-3));
        }
        const auto next = design::trajectory(StartBoundary{ref}, EndBoundary{ColVec{0.1, 0.9}, ColVec{0.0, 0.3}}, speed, accel, jerk);
        REQUIRE(next.success);
        const damp::array<MoveEnd<T>, 2> starts{MoveEnd<T>{ref[0].position, ref[0].velocity, ref[0].acceleration}, MoveEnd<T>{ref[1].position, ref[1].velocity, ref[1].acceleration}};
        const damp::array<MoveEnd<T>, 2> ends{MoveEnd<T>{T(0.1)}, MoveEnd<T>{T(0.9), T(0.3)}};
        const damp::array                limits{damp::trajectory::TrajectoryLimits<T>{T(0.5), T(2), T(2), T(40)}, damp::trajectory::TrajectoryLimits<T>{T(1), T(4), T(4), T(80)}};
        CHECK(next.duration == test::scurve(starts, ends, limits).duration);
        REQUIRE(move.set_profile(next));
        const auto after = move.step(T(1e-3));
        for (size_t i = 0; i < 2; ++i) {
            CHECK(std::abs(static_cast<double>(after[i].acceleration - ref[i].acceleration)) <= 80.0 * 1e-3 * 1.01);
        }
        CHECK(move.eval(move.duration())[0].position == T(0.1));
        CHECK(move.eval(move.duration())[1].velocity == T(0.3));

        // the trapezoid's own, and a snap limit's, which has no plan that brings moving axes in together
        CHECK(design::trajectory(StartBoundary{ref}, EndBoundary{ColVec{0.1, 0.9}}, speed, accel).success);
        const damp::array<TrajectoryState<T>, 2> steady{TrajectoryState<T>{.velocity = T(0.1)}, TrajectoryState<T>{}};
        CHECK(design::trajectory(StartBoundary{steady}, EndBoundary{ColVec{0.1, 0.9}}, speed, accel, jerk, SnapLimit{ColVec{4e3, 8e3}}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("what is not finite or not positive is refused, and the move holds its start", T, float, double) {
        const T    nan = damp::test::runtime_nan<T>();
        const T    inf = damp::test::runtime_inf<T>();
        const auto refused = [](const auto& p, T at) {
            CHECK(p.status == DesignStatus::invalid_parameter);
            CHECK(p.eval(T(1))[1].position == at);
        };
        const ColVec a{T(0), T(1)};
        const ColVec b{T(2), T(3)};
        for (const T bad : {nan, inf, T(0), T(-1)}) {
            refused(design::trajectory(StartBoundary{a}, EndBoundary{b}, VelocityLimit{bad}, kAccel, kJerk), T(1));
            refused(design::trajectory(StartBoundary{a}, EndBoundary{b}, VelocityLimit{ColVec{T(1), T(1)}}, AccelerationLimit{ColVec{T(1), bad}}), T(1));
            refused(design::trajectory(StartBoundary{a}, EndBoundary{ColVec{T(2), T(1)}}, VelocityLimit{ColVec{T(1), bad}}, AccelerationLimit{ColVec{T(1), T(1)}}), T(1)); // of an axis that stays
            refused(design::trajectory(StartBoundary{a}, EndBoundary{b}, Times{bad}), T(1));
        }
        for (const T bad : {nan, inf}) {
            refused(design::trajectory(StartBoundary{a}, EndBoundary{ColVec{bad, T(3)}}, kSpeed, kAccel, kJerk), T(1));
            refused(design::trajectory(StartBoundary{a}, EndBoundary{ColVec{bad, T(3)}}, VelocityLimit{b}, AccelerationLimit{b}), T(1));
            refused(design::trajectory(StartBoundary{a}, EndBoundary{ColVec{bad, T(3)}}, Times{1.0}), T(1));
            refused(design::trajectory(StartBoundary{a, ColVec{bad, T(0)}}, EndBoundary{b}, kSpeed, kAccel, kJerk), T(1));
            refused(design::trajectory(StartBoundary{a, ColVec{bad, T(0)}}, EndBoundary{b}, VelocityLimit{b}, AccelerationLimit{b}, JerkLimit{b}), T(1));
        }
    }

    TEST_CASE("already there, a move is empty and succeeds") {
        const ColVec here{0.2, 0.3};
        for (const auto& p : {design::trajectory(StartBoundary{here}, EndBoundary{here}, kSpeed, kAccel, kJerk)}) {
            CHECK(p.success);
            CHECK(p.duration == 0.0);
            CHECK(p.eval(0.0)[1].position == 0.3);
        }
        CHECK(design::trajectory(StartBoundary{here}, EndBoundary{here}, VelocityLimit{ColVec{1.0, 1.0}}, AccelerationLimit{ColVec{1.0, 1.0}}).success);
    }

    TEST_CASE("a constexpr move of several axes deploys as its Law, its plan in flash") {
        static constexpr auto kMove = design::trajectory(
            StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.3, 0.1}}, VelocityLimit{ColVec{0.5, 0.2}}, AccelerationLimit{ColVec{2.0, 1.0}}, JerkLimit{ColVec{40.0, 20.0}}
        );
        static constinit Law<kMove, float> move;
        static_assert(sizeof(move) <= 4 * sizeof(float));
        while (!move.done()) {
            (void)move.step(1e-3f);
        }
        CHECK(move.step(1e-3f)[0].position == 0.3f);
        CHECK(move.step(1e-3f)[1].position == 0.1f);
    }
}

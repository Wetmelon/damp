// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_move_law.cpp
 * @brief The Law of a planned move and of a cam: the plan a constant of the type, and the states of the player that holds it (#619)
 */

#include <cstddef>

#include "damp/motion_pack.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {

/// A time or an angle the compiler does not know, as a clock's is.
template<typename T>
[[nodiscard]] T at_run_time(T x) {
    volatile T v = x;
    return v;
}

constexpr TrajectoryLimits kAxis{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 3.0, .max_jerk = 40.0};

// One plan of every planner
constexpr auto kTrapezoid = design::trapezoidal(0.1, 0.4, kAxis);
constexpr auto kScurve = design::scurve({.position = 0.1, .velocity = 0.2}, {.position = -0.3}, kAxis);
constexpr auto kJerk = design::min_jerk(0.1, 0.6, 0.9);
constexpr auto kSnap = design::min_snap(0.1, 0.6, 0.9);

constexpr damp::array kTimes{0.2, 0.5, 0.9, 1.2}; // a clock that does not start at 0
constexpr damp::array kPoints{0.0, 0.4, 0.1, 0.3};
constexpr auto        kCubic = design::cubic_spline(kTimes, kPoints);
constexpr auto        kQuintic = design::quintic_spline(kTimes, kPoints);

constexpr kinematics::FiveBar kBar{design::five_bar(kinematics::FiveBarGeometry{.base_separation = 0.1, .proximal = 0.2, .distal = 0.3})};
constexpr LinearPath          kLine{Vec2<double>{-0.1, 0.30}, Vec2<double>{0.1, 0.35}};

constexpr TrajectoryLimits kMotor{.max_velocity = 4.0, .max_acceleration = 40.0, .max_deceleration = 40.0};

[[nodiscard]] constexpr auto motors_at(const Vec2<double>& p) { return kBar.inverse(p); }

constexpr auto kFastest = design::topp<16>(kLine, motors_at, kLine.length(), damp::array{kMotor, kMotor});
constexpr auto kSmooth = design::cartesian_move<16>(kLine, motors_at, kLine.length(), kAxis, damp::array{kMotor, kMotor});

constexpr auto kCam = design::cam_profile(design::periodic_cubic_spline(damp::array{0.0, 0.25, 0.5, 0.75, 1.0}, damp::array{0.0, 0.5, 1.0, 0.5, 0.0}));

/// A state as its four numbers, or a joint's.
template<typename T>
[[nodiscard]] damp::array<T, 4> numbers(const TrajectoryState<T>& s, size_t /*joint*/) { return {s.position, s.velocity, s.acceleration, s.jerk}; }
template<typename T, size_t N>
[[nodiscard]] damp::array<T, 4> numbers(const damp::array<TrajectoryState<T>, N>& s, size_t joint) { return numbers(s[joint], 0); }

template<typename T>
constexpr size_t joints_of = 1;
template<typename T, size_t N>
constexpr size_t joints_of<damp::array<TrajectoryState<T>, N>> = N;

/// Whether two states agree to @p ulps, each number on the scale of the most the move has of it.
template<typename State, typename T>
[[nodiscard]] bool same(const State& a, const State& b, const damp::array<T, 4>& most, damp::type_identity_t<T> ulps) {
    bool agree = true;
    for (size_t j = 0; j < joints_of<State>; ++j) {
        const auto x = numbers(a, j);
        const auto y = numbers(b, j);
        for (size_t k = 0; k < 4; ++k) {
            agree = agree && test::within_ulps(x[k], y[k], ulps, most[k]);
        }
    }
    return agree;
}

/// The Law of a plan, its ::Dense, its ::Tunable, and the player made by hand give the same states on every tick, and past the end.
/// A polynomial's terms are far larger than their sum near its end, and each inlined copy may round them its own way: @p ulps is their size.
template<const auto& Plan, typename T>
void check_move(T ulps = T{32}) {
    using Dense = Law<Plan, T>::Dense;
    using State = Dense::State;
    static_assert(damp::is_same_v<Dense, decltype(Trajectory{damp::as<T>(Plan)})>);
    static_assert(damp::is_same_v<Dense, runtime_t<decltype(Plan), T>>);
    static_assert(damp::is_same_v<State, typename Law<Plan, T>::State>);
    static_assert(sizeof(Law<Plan, T>) == sizeof(trajectory::detail::MoveClock<T>)); // the clock alone
    static_assert(sizeof(Law<Plan, T>) + sizeof(typename Dense::profile_type) <= sizeof(Dense));

    static constinit Law<Plan, T>                   law;
    static constinit typename Law<Plan, T>::Tunable tunable;
    static constinit Dense                          dense{damp::as<T>(Plan)};
    Trajectory                                      by_hand{damp::as<T>(Plan)};
    CHECK(law.valid());
    CHECK(law.duration() == by_hand.duration());
    CHECK(law.profile().duration == by_hand.duration());

    damp::array<T, 4> most{};
    for (int n = 0; n <= 200; ++n) {
        const State s = by_hand.eval(by_hand.duration() * static_cast<T>(n) / T{200});
        for (size_t j = 0; j < joints_of<State>; ++j) {
            const auto x = numbers(s, j);
            for (size_t k = 0; k < 4; ++k) {
                most[k] = damp::max(most[k], damp::abs(x[k]));
            }
        }
    }
    CHECK(most[1] > T{0});

    const T dt = at_run_time(by_hand.duration() / T(150.3));
    bool    agree = same(law.eval(at_run_time(T{0})), by_hand.eval(at_run_time(T{0})), most, ulps);
    for (int n = 0; n < 155; ++n) {
        const State s = by_hand.step(dt);
        for (const State& other : {law.step(dt), dense.step(dt), tunable.step(dt)}) {
            agree = agree && same(other, s, most, ulps);
        }
        agree = agree && law.time() == by_hand.time() && law.done() == by_hand.done();
    }
    CHECK(agree);
    CHECK(law.done());
    law.reset();
    CHECK(law.time() == T{0});

    REQUIRE(tunable.set_profile(damp::as<T>(Plan))); // another plan goes in the player that holds it
    CHECK(tunable.time() == T{0});
}

constexpr auto kPastLimit = design::scurve({.position = 0.0}, {.position = 1.0, .velocity = 2.0}, kAxis);
static_assert(!kPastLimit.success);

} // namespace

TEST_SUITE("Move Law") {

    TEST_CASE_TEMPLATE("the Law of every planner's move plays the plan it holds in its type", T, float, double) {
        check_move<kTrapezoid, T>();
        check_move<kScurve, T>();
        check_move<kJerk, T>(T{256});
        check_move<kSnap, T>(T{1024});
        check_move<kCubic, T>();
        check_move<kQuintic, T>();
        check_move<kFastest, T>();
        check_move<kSmooth, T>();
    }

    TEST_CASE("a plan that failed has no Law, and a Law takes no other plan") {
        static_assert(damp::detail::law_admissible<kScurve> && !damp::detail::law_admissible<kPastLimit>);
        const auto takes_plan = [](const auto& law) { return requires { law.set_profile(law.profile()); } || requires(damp::remove_cvref_t<decltype(law)> l) { l.set_profile(l.profile()); }; };
        CHECK_FALSE(takes_plan(Law<kScurve, float>{}));
        CHECK(takes_plan(Law<kScurve, float>::Dense{}));
    }

    TEST_CASE("the Law of a plan is a member of a struct, and plays at compile time") {
        struct Axis {
            Law<kFastest, float>                draw;
            runtime_t<decltype(kScurve), float> approach{};
        };
        constexpr auto end = [] {
            Axis axis{};
            return axis.draw.step(10.0f);
        }();
        static_assert(end[0].position == static_cast<float>(kFastest.joints.position[15][0]));
        CHECK_FALSE(Axis{}.approach.valid()); // planned later
    }

    TEST_CASE_TEMPLATE("a bank plays one plan's Law on two axes", T, float, double) {
        using Axis = Law<kJerk, T>;
        static constinit TrajectoryBank<2, Axis> bank{damp::array<Axis, 2>{}};
        static_assert(sizeof(bank) < sizeof(TrajectoryBank<2, typename Axis::Dense>));
        const Trajectory alone{damp::as<T>(kJerk)};
        REQUIRE(bank.valid());
        CHECK(bank.duration() == alone.duration());
        const T    dt = at_run_time(T(0.4));
        const auto s = bank.step(dt);
        const T    size = T{4};
        CHECK(test::within_ulps(s[0].position, alone.eval(dt).position, T{32}, size));
        CHECK(test::within_ulps(s[1].velocity, alone.eval(dt).velocity, T{32}, size));
        CHECK(bank.set_axis(1, Axis{}));
        CHECK(bank.time() == T{0});
    }

    TEST_CASE_TEMPLATE("the Law of a cam follows as the follower that holds its table", T, float, double) {
        using Dense = Law<kCam, T>::Dense;
        static_assert(damp::is_same_v<Dense, decltype(CamFollower{damp::as<T>(kCam)})>);
        static_assert(sizeof(Law<kCam, T>) + sizeof(damp::as<T>(kCam)) <= sizeof(Dense)); // the maps alone

        static constinit Law<kCam, T> law;
        CamFollower                   by_hand{damp::as<T>(kCam)};
        CHECK(law.valid());
        CHECK(law.cycle() == by_hand.cycle());
        REQUIRE(law.set_leader_map(T(0.7), T(0.1)));
        REQUIRE(by_hand.set_leader_map(T(0.7), T(0.1)));
        REQUIRE(law.set_follower_map(T(1.5), T(-0.2)));
        REQUIRE(by_hand.set_follower_map(T(1.5), T(-0.2)));

        const damp::array<T, 4> most{T{2}, T{20}, T{400}, T{4000}};
        bool                    agree = true;
        for (int n = -50; n < 150; ++n) {
            const T turns = at_run_time(static_cast<T>(n) * T(0.0173));
            agree = agree && same(law.follow(turns, T{2}, T(0.5)), by_hand.follow(turns, T{2}, T(0.5)), most, T{32});
        }
        CHECK(agree);
    }
}

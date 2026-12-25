// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_jerk_limited_axis.cpp
 * @brief JerkLimitedAxis: an axis that follows a moving target under velocity, acceleration and jerk limits
 */

#include <algorithm>
#include <cmath>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/jerk_limited_axis.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;
using damp::detail::AxisLimits;

namespace {

struct Rng {
    std::uint64_t        state{1};
    [[nodiscard]] double uniform() { // in [0, 1)
        state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
        return static_cast<double>(state >> 11U) / 9007199254740992.0;
    }
    [[nodiscard]] double between(double lo, double hi) { return lo + ((hi - lo) * uniform()); }
    [[nodiscard]] double log_between(double lo, double hi) { return lo * std::pow(hi / lo, uniform()); }
};

// What the steps used of the limits, 1 at the limit. The state goes through a volatile, so
// fast-math cannot cancel the step against the arithmetic that made it.
template<typename T>
struct StepAudit {
    double jerk{0.0};     // |Δacceleration| against one step of max_jerk
    double accel{0.0};    // the acceleration against the limit of its direction, or where it was when that was lowered
    double strict{0.0};   // the acceleration against the limit of its direction, whatever it was
    double drift{0.0};    // |Δvelocity − acceleration·Ts| in ulps of the velocity
    double velocity{0.0}; // |velocity| against max_velocity

    void step(const AxisState<T>& before, const AxisState<T>& after, const AxisLimits<T>& lim, T Ts_) {
        volatile T   reads[4] = {before.velocity, before.acceleration, after.velocity, after.acceleration};
        const double v0 = static_cast<double>(reads[0]);
        const double a0 = static_cast<double>(reads[1]);
        const double v1 = static_cast<double>(reads[2]);
        const double a1 = static_cast<double>(reads[3]);
        const double Ts = static_cast<double>(Ts_);
        const double eps = static_cast<double>(damp::numeric_limits<T>::epsilon());
        const double limit = static_cast<double>((v0 * a1 >= 0.0) ? lim.max_acceleration : lim.max_deceleration); // speeding up, or slowing down
        jerk = std::max(jerk, (std::abs(a1 - a0) - (4.0 * eps * (std::abs(a0) + std::abs(a1)))) / (static_cast<double>(lim.max_jerk) * Ts));
        accel = std::max(accel, std::abs(a1) / std::max(limit, (a0 * a1 > 0.0) ? std::abs(a0) : 0.0));
        strict = std::max(strict, std::abs(a1) / limit);
        drift = std::max(drift, std::abs((v1 - v0) - (a1 * Ts)) / (eps * (std::abs(v0) + std::abs(v1) + (std::abs(a1) * Ts))));
        velocity = std::max(velocity, std::abs(v1) / static_cast<double>(lim.max_velocity));
    }
};

// Limits that are the same speeding up and slowing down.
template<typename T>
constexpr AxisLimits<T> symmetric(T velocity, T acceleration, T jerk) {
    return {.max_velocity = velocity, .max_acceleration = acceleration, .max_deceleration = acceleration, .max_jerk = jerk};
}

// An axis under four limits, and those limits put on one that runs.
template<typename T>
[[nodiscard]] constexpr JerkLimitedAxis<T> axis_with(const AxisLimits<T>& lim, T dt, const AxisGains<damp::type_identity_t<T>>& gains) {
    return {dt, gains, design::VelocityLimit{lim.max_velocity}, design::AccelerationLimit{lim.max_acceleration}, design::DecelerationLimit{lim.max_deceleration}, design::JerkLimit{lim.max_jerk}};
}
template<typename T>
[[nodiscard]] constexpr bool set_limits(JerkLimitedAxis<T>& axis, const AxisLimits<T>& lim) {
    return axis.set_limits(design::VelocityLimit{lim.max_velocity}, design::AccelerationLimit{lim.max_acceleration}, design::DecelerationLimit{lim.max_deceleration}, design::JerkLimit{lim.max_jerk});
}

} // namespace

TEST_SUITE("Online OTG") {

    TEST_CASE_TEMPLATE("every step stays within the jerk and the acceleration limits, whatever the retarget", T, float, double) {
        // The velocity moves by the acceleration times Ts and that by at most max_jerk·Ts on every tick, and it keeps
        // the limit of its direction, through every reversal: random limits, periods and
        // gains, targets anywhere in the range or a hair away, changed at random, mid-flight included.
        Rng    rng{};
        double worst_jerk = 0.0;
        double worst_accel = 0.0;
        double worst_drift = 0.0;
        double worst_value = 0.0;
        int    not_landed = 0;
        for (int axis_k = 0; axis_k < 600; ++axis_k) {
            const double dt = rng.log_between(1e-5, 1e-1);
            const double vmax = rng.log_between(1e-3, 1e3);
            const double n_speed = rng.log_between(2.0, (axis_k % 2 == 0) ? 1e6 : 200.0); // ticks from rest to max_velocity at max_acceleration
            const double n_jerk = rng.log_between(0.3, 100.0);                            // ticks from 0 to max_acceleration at max_jerk
            const double n_gain = rng.log_between(2.0, 200.0);                            // ticks in a time constant of the approach
            const double accel = vmax / (dt * n_speed);

            const AxisLimits<T> lim{
                .max_velocity = static_cast<T>(vmax),
                .max_acceleration = static_cast<T>(accel),
                .max_deceleration = static_cast<T>(accel * rng.log_between(0.3, 3.0)),
                .max_jerk = static_cast<T>(accel / (dt * n_jerk)),
            };
            const AxisGains<T> gains{.bandwidth = static_cast<T>(1.0 / (dt * n_gain)), .min_deceleration = static_cast<T>((axis_k % 3 == 0) ? 0.2 * accel : 0.0)};
            JerkLimitedAxis    axis{axis_with(lim, static_cast<T>(dt), gains)};
            REQUIRE(axis.valid());
            REQUIRE(axis.reset({.velocity = static_cast<T>(rng.between(-0.9, 0.9) * vmax)}));
            StepAudit<T> audit{};
            T            target{0};
            for (int k = 0; k < 400; ++k) {
                if (rng.uniform() < 0.05) {
                    const double here = static_cast<double>(axis.state().velocity);
                    const double near = here + (rng.between(-1.0, 1.0) * vmax * rng.log_between(1e-7, 1e-1));
                    target = static_cast<T>((rng.uniform() < 0.5) ? rng.between(-1.2, 1.2) * vmax : near);
                }
                const AxisState<T> before = axis.state();
                (void)axis.step(target);
                audit.step(before, axis.state(), lim, static_cast<T>(dt));
            }
            if (axis_k % 2 == 1) { // a target held is reached, exactly and at rest
                target = static_cast<T>(rng.between(-1.0, 1.0) * vmax);
                for (int k = 0; k < 10000; ++k) {
                    const AxisState<T> before = axis.state();
                    (void)axis.step(target);
                    audit.step(before, axis.state(), lim, static_cast<T>(dt));
                }
                not_landed += (axis.state().velocity != target || axis.state().acceleration != T{0}) ? 1 : 0;
            }
            worst_jerk = std::max(worst_jerk, audit.jerk);
            worst_accel = std::max(worst_accel, audit.strict);
            worst_drift = std::max(worst_drift, audit.drift);
            worst_value = std::max(worst_value, audit.velocity);
        }
        const double ulps = 8.0 * static_cast<double>(damp::numeric_limits<T>::epsilon());
        CHECK(worst_jerk <= 1.0 + ulps);
        CHECK(worst_accel <= 1.0 + ulps);
        CHECK(worst_drift <= 4.0);
        CHECK(worst_value <= 1.0 + ulps);
        CHECK(not_landed == 0);
    }

    TEST_CASE_TEMPLATE("raw jerks and overrides meet the velocity limit under the jerk cap", T, float, double) {
        Rng          rng{};
        const T      dt = static_cast<T>(1e-3);
        StepAudit<T> audit{};
        double       worst_value = 0.0;
        for (int axis_k = 0; axis_k < 100; ++axis_k) {
            const AxisLimits<T> lim{
                .max_velocity = T{1},
                .max_acceleration = static_cast<T>(rng.log_between(2.0, 50.0)),
                .max_deceleration = static_cast<T>(rng.log_between(2.0, 50.0)),
                .max_jerk = static_cast<T>(rng.log_between(50.0, 5000.0)),
            };
            JerkLimitedAxis axis{axis_with(lim, dt, {.bandwidth = T{10}})};
            REQUIRE(axis.valid());
            T jerk{0};
            for (int k = 0; k < 3000; ++k) {
                if (k % 100 == 0) {
                    jerk = static_cast<T>(rng.between(-1.5, 1.5)) * lim.max_jerk;
                }
                const AxisState<T> before = axis.state();
                if ((k / 500) % 2 == 0) {
                    (void)axis.step_jerk(jerk);
                } else {
                    (void)axis.step(T{1}, damp::array<T, 2>{jerk, -jerk});
                }
                audit.step(before, axis.state(), lim, dt);
            }
            worst_value = std::max(worst_value, audit.velocity);
        }
        CHECK(audit.jerk <= 1.0 + (8.0 * static_cast<double>(damp::numeric_limits<T>::epsilon())));
        CHECK(audit.strict <= 1.0 + (8.0 * static_cast<double>(damp::numeric_limits<T>::epsilon())));
        CHECK(audit.drift <= 4.0);
        CHECK(worst_value <= 1.0 + (64.0 * static_cast<double>(damp::numeric_limits<T>::epsilon()))); // each braking tick rounds the value
    }

    TEST_CASE_TEMPLATE("a velocity limit lowered while the axis speeds up is met under the jerk cap", T, float, double) {
        AxisLimits<T>   lim = symmetric(T{2}, T{4}, T{40});
        const T         dt = static_cast<T>(1e-3);
        JerkLimitedAxis axis{axis_with(lim, dt, {.bandwidth = T{5}})};
        REQUIRE(axis.reset({.velocity = T{1}, .acceleration = T{3}})); // unloading the acceleration takes 3²/(2·40) = 0.11 more
        lim.max_velocity = static_cast<T>(0.5);
        REQUIRE(set_limits(axis, lim));
        StepAudit<T> audit{};
        double       peak = 0.0;
        for (int k = 0; k < 4000; ++k) {
            const AxisState<T> before = axis.state();
            (void)axis.step(T{2});
            audit.step(before, axis.state(), lim, dt);
            peak = std::max(peak, static_cast<double>(axis.state().velocity));
        }
        CHECK(audit.jerk <= 1.0 + (8.0 * static_cast<double>(damp::numeric_limits<T>::epsilon())));
        CHECK(audit.drift <= 4.0);
        CHECK(peak <= 1.0 + (9.0 / 80.0)); // no further out than the jerk cap needs
        CHECK(axis.state().velocity == static_cast<T>(0.5));
        CHECK(axis.state().acceleration == T{0});
    }

    TEST_CASE_TEMPLATE("a small step on a large value lands, where a tick moves it by less than an ulp", T, float, double) {
        const AxisLimits<T> lim = symmetric(T{1000}, T{2}, T{20});
        for (const double period : {1e-3, 1e-4, 1e-5}) {
            CAPTURE(period);
            const T         dt = static_cast<T>(period);
            JerkLimitedAxis axis{axis_with(lim, dt, {.bandwidth = T{3}})};
            REQUIRE(axis.reset({.velocity = T{1000}}));
            const T      target = static_cast<T>(999.95);
            StepAudit<T> audit{};
            for (int k = 0; k < static_cast<int>(2.0 / period); ++k) {
                const AxisState<T> before = axis.state();
                (void)axis.step(target);
                audit.step(before, axis.state(), lim, dt);
            }
            CHECK(audit.jerk <= 1.0 + (8.0 * static_cast<double>(damp::numeric_limits<T>::epsilon())));
            CHECK(audit.drift <= 4.0);
            CHECK(axis.state().velocity == target);
            CHECK(axis.state().acceleration == T{0});
        }
    }

    TEST_CASE("the same move in three unit scales takes the same steps") {
        // Limits and target scaled by s; the per-step change must scale with s too.
        double       first_step[3]{};
        const double scales[3] = {1e-3, 1.0, 1e3};
        for (int i = 0; i < 3; ++i) {
            const double    sc = scales[i];
            JerkLimitedAxis axis{axis_with(symmetric(1.0 * sc, 2.0 * sc, 20.0 * sc), 1e-3, {.bandwidth = 5.0})};
            double          worst = 0.0;
            double          prev = 0.0;
            for (int k = 0; k < 2000; ++k) {
                const double v = axis.step(0.5 * sc);
                worst = std::max(worst, std::abs(v - prev));
                prev = v;
            }
            first_step[i] = worst / sc;
            CHECK(worst <= 2.0 * sc * 1e-3 * (1.0 + 1e-9)); // never more than max_acceleration · Ts
        }
        CHECK(first_step[0] == doctest::Approx(first_step[1]).epsilon(1e-6));
        CHECK(first_step[2] == doctest::Approx(first_step[1]).epsilon(1e-6));
    }

    TEST_CASE("a lowered cap is ramped down to under the jerk limit, not stepped onto") {
        AxisLimits<float> lim = symmetric(2.0f, 4.0f, 40.0f);
        JerkLimitedAxis   axis{axis_with(lim, 1e-3f, {.bandwidth = 5.0f})};
        for (int k = 0; k < 4000; ++k) {
            (void)axis.step(5.0f); // beyond the cap: lands on it
        }
        CHECK(axis.state().velocity == 2.0f);
        CHECK(axis.state().acceleration == 0.0f);

        lim.max_velocity = 0.5f;
        REQUIRE(set_limits(axis, lim));
        float prev = axis.state().velocity;
        for (int k = 0; k < 4000; ++k) {
            const float v = axis.step(2.0f);
            REQUIRE(std::abs(v - prev) <= 4.0f * 1e-3f * 1.01f);
            REQUIRE(std::abs(axis.last_jerk()) <= 40.0f * 1.01f);
            prev = v;
        }
        CHECK(prev == 0.5f);
    }

    TEST_CASE("braking and reversing keep their own limits, in either direction") {
        // Brakes at 4 and speeds up at 1: the reversal unloads the braking before zero.
        const AxisLimits<double> lim{.max_velocity = 1.0, .max_acceleration = 1.0, .max_deceleration = 4.0, .max_jerk = 50.0};
        for (const double way : {1.0, -1.0}) {
            CAPTURE(way);
            JerkLimitedAxis axis{axis_with(lim, 1e-3, {.bandwidth = 20.0})};
            REQUIRE(axis.reset({.velocity = way}));
            double braking = 0.0;
            double reversing = 0.0;
            for (int k = 0; k < 3000; ++k) {
                const double v0 = axis.state().velocity;
                (void)axis.step(-way);
                (v0 * way > 0.0 ? braking : reversing) = std::max(v0 * way > 0.0 ? braking : reversing, std::abs(axis.state().acceleration));
            }
            CHECK(braking == doctest::Approx(4.0));
            CHECK(reversing == doctest::Approx(1.0));
            CHECK(reversing <= 1.0 + 1e-12);
            CHECK(axis.state().velocity == -way);
        }
        // A raw jerk keeps them too.
        JerkLimitedAxis axis{axis_with(lim, 1e-3, {.bandwidth = 20.0})};
        REQUIRE(axis.reset({.velocity = 1.0}));
        double reversing = 0.0;
        for (int k = 0; k < 3000; ++k) {
            const double v0 = axis.state().velocity;
            (void)axis.step_jerk(-50.0);
            reversing = std::max(reversing, (v0 < 0.0) ? std::abs(axis.state().acceleration) : 0.0);
        }
        CHECK(reversing <= 1.0 + 1e-12);
        CHECK(axis.state().velocity == doctest::Approx(-1.0));
    }

    TEST_CASE("the axis follows its target as a lag of its bandwidth, where no limit holds it") {
        JerkLimitedAxis axis{axis_with(symmetric(1.0, 10.0, 1e6), 1e-3, {.bandwidth = 3.0})};
        (void)axis.step(1.0);
        CHECK(axis.state().acceleration == doctest::Approx(3.0).epsilon(1e-6));
        for (int k = 1; k < 1000; ++k) {
            (void)axis.step(1.0);
        }
        CHECK(axis.state().velocity == doctest::Approx(1.0 - std::exp(-3.0)).epsilon(2e-3));
    }

    TEST_CASE("the least deceleration holds toward a stop only, and where it still stops on it") {
        JerkLimitedAxis axis{axis_with(symmetric(1.0, 3.0, 1e6), 1e-2, {.bandwidth = 3.0, .min_deceleration = 0.8})};
        REQUIRE(axis.reset({.velocity = 0.2}));
        (void)axis.step(0.0); // the lag alone asks for 0.6
        CHECK(axis.state().acceleration == doctest::Approx(-0.8).epsilon(1e-9));
        REQUIRE(axis.reset({.velocity = -0.2}));
        (void)axis.step(0.0);
        CHECK(axis.state().acceleration == doctest::Approx(0.8).epsilon(1e-9));
        REQUIRE(axis.reset({.velocity = 0.005})); // less than a tick of it away
        (void)axis.step(0.0);
        CHECK(axis.state().velocity == 0.0);
        REQUIRE(axis.reset({.velocity = 0.2}));
        (void)axis.step(0.1);
        CHECK(axis.state().acceleration == doctest::Approx(-0.3).epsilon(1e-9));
    }

    TEST_CASE("a stop unloads once, with no overshoot and no jerk the other way") {
        for (const double from : {1.0, -1.0}) {
            CAPTURE(from);
            JerkLimitedAxis axis{axis_with(symmetric(1.0, 3.0, 25.0), 1e-2, {.bandwidth = 3.0, .min_deceleration = 0.8})};
            REQUIRE(axis.reset({.velocity = from}));
            bool   unloading = false;
            double jerk_back = 0.0;
            double overshoot = 0.0;
            for (int k = 0; k < 800; ++k) {
                (void)axis.step(0.0);
                unloading = unloading || (axis.last_jerk() * from > 1e-6);
                jerk_back = std::max(jerk_back, unloading ? -axis.last_jerk() * from : 0.0);
                overshoot = std::max({overshoot, -axis.state().velocity * from, unloading ? axis.state().acceleration * from : 0.0});
            }
            CHECK(unloading);
            CHECK(jerk_back < 1.0);
            CHECK(overshoot <= 1e-9);
            CHECK(axis.state().velocity == 0.0);
            CHECK(axis.state().acceleration == 0.0);
        }
    }

    TEST_CASE("an acceleration of your own lands on the target, and turns back from it under the limits") {
        const AxisLimits<double> lim = symmetric(1.0, 3.0, 25.0);
        JerkLimitedAxis          lag{axis_with(lim, 1e-2, {.bandwidth = 2.0})};
        JerkLimitedAxis          own{axis_with(lim, 1e-2, {.bandwidth = 50.0})};
        REQUIRE(lag.reset({.velocity = 0.5}));
        REQUIRE(own.reset({.velocity = 0.5}));
        (void)lag.step(0.0);
        (void)own.step_acceleration(-1.0, 0.0); // what a bandwidth of 2 asks for 0.5 away
        CHECK(own.state().velocity == doctest::Approx(lag.state().velocity).epsilon(1e-12));
        CHECK(own.last_jerk() == doctest::Approx(lag.last_jerk()).epsilon(1e-12));
        for (int k = 0; k < 500; ++k) {
            (void)own.step_acceleration(-1.0, 0.0);
        }
        CHECK(own.state().velocity == 0.0);
        StepAudit<double> audit{};
        for (int k = 0; k < 500; ++k) {
            const AxisState<double> before = own.state();
            (void)own.step_acceleration(10.0, -0.5); // away from the target
            audit.step(before, own.state(), lim, 1e-2);
        }
        CHECK(own.state().velocity == doctest::Approx(1.0));
        CHECK(audit.velocity <= 1.0 + 1e-12);
        CHECK(audit.strict <= 1.0 + 1e-12);
        CHECK(audit.jerk <= 1.0 + 1e-12);
    }

    TEST_CASE("the override that leaves the axis slowest wins over the target, and no other does") {
        JerkLimitedAxis axis{axis_with(symmetric(1.0, 5.0, 100.0), 1e-3, {.bandwidth = 10.0})};
        for (int k = 0; k < 2000; ++k) {
            (void)axis.step(1.0);
        }
        CHECK(axis.state().velocity == doctest::Approx(1.0).epsilon(1e-3));
        (void)axis.step(1.0, damp::array<double, 2>{100.0, 50.0}); // both faster
        CHECK_FALSE(axis.override_active());
        (void)axis.step(1.0, damp::array<double, 3>{-40.0, 10.0, -1000.0}, 2); // the third is not in use
        CHECK(axis.override_active());
        CHECK(axis.last_jerk() == doctest::Approx(-40.0));
        for (int k = 0; k < 500; ++k) {
            (void)axis.step(1.0, damp::array<double, 1>{-100.0});
        }
        CHECK(axis.state().velocity < 0.1);
        const auto held = axis.state();
        (void)axis.step_jerk(0.0);
        CHECK(axis.state().acceleration == held.acceleration);
        CHECK_FALSE(axis.override_active());
    }

    TEST_CASE_TEMPLATE("what is not finite moves nothing, and what is out of range is refused", T, float, double) {
        const T             nan = damp::test::runtime_nan<T>();
        const T             inf = damp::test::runtime_inf<T>();
        const T             dt = static_cast<T>(1e-3);
        const AxisLimits<T> lim = symmetric(T{1}, T{2}, T{20});
        JerkLimitedAxis     axis{axis_with(lim, dt, {.bandwidth = T{5}})};
        REQUIRE(axis.reset({.velocity = static_cast<T>(0.25), .acceleration = static_cast<T>(0.125)}));
        for (const T bad : {nan, inf, -inf}) {
            (void)axis.step(bad);
            (void)axis.step_acceleration(bad, T{1});
            (void)axis.step_acceleration(T{1}, bad);
            (void)axis.step_jerk(bad);
            CHECK(axis.state().velocity == static_cast<T>(0.25));
            CHECK(axis.state().acceleration == static_cast<T>(0.125));
            CHECK_FALSE(axis.set_gains({.bandwidth = bad}));
            CHECK_FALSE(axis.set_gains({.bandwidth = T{1}, .min_deceleration = bad}));
            AxisLimits<T> l = lim;
            l.max_jerk = bad;
            CHECK_FALSE(set_limits(axis, l));
            CHECK_FALSE(axis_with(lim, bad, {.bandwidth = T{5}}).valid());
            JerkLimitedAxis<T> other = axis;
            CHECK_FALSE(other.reset({.velocity = bad}));
            CHECK(other.state().velocity == static_cast<T>(0.25));
            CHECK(other.state().acceleration == static_cast<T>(0.125));
        }
        CHECK_FALSE(axis.set_gains({}));
        CHECK_FALSE(axis.set_gains({.bandwidth = T{-1}}));
        CHECK(axis.gains().bandwidth == T{5});
        CHECK(axis.jerk_limit().max == lim.max_jerk);

        (void)axis.step(T{1}, damp::array<T, 2>{nan, T{-20}}); // the candidate that is finite wins
        CHECK(axis.override_active());
        CHECK(damp::isfinite(axis.state().velocity));

        // A limit of 0 is refused, and the axis holds until each is above it.
        JerkLimitedAxis unlimited{axis_with(symmetric(T{1}, T{2}, T{0}), dt, {.bandwidth = T{5}})};
        CHECK_FALSE(unlimited.valid());
        CHECK(unlimited.step(T{1}) == T{0});
        CHECK(unlimited.set_limits(design::JerkLimit{T{20}}));
        CHECK(unlimited.valid());
        CHECK(unlimited.step(T{1}) > T{0});
        JerkLimitedAxis no_gain{axis_with(lim, dt, AxisGains<T>{})};
        CHECK_FALSE(no_gain.valid());
        CHECK(no_gain.set_gains({.bandwidth = T{5}}));
        CHECK(no_gain.valid());
    }

    TEST_CASE("set_limits keeps the limits left out, and an axis without a DecelerationLimit brakes at its AccelerationLimit") {
        JerkLimitedAxis axis{1e-3f, {.bandwidth = 5.0f}, design::JerkLimit{20.0}, design::VelocityLimit{1.0}, design::AccelerationLimit{2}}; // in any order, of any number type
        REQUIRE(axis.valid());
        CHECK(axis.deceleration_limit().max == 2.0f);
        REQUIRE(axis.set_limits(design::AccelerationLimit{1.0f}));
        CHECK(axis.deceleration_limit().max == 1.0f);
        CHECK(axis.velocity_limit().max == 1.0f);
        CHECK(axis.jerk_limit().max == 20.0f);

        // With one of its own, the two are apart from then on.
        REQUIRE(axis.set_limits(axis.velocity_limit(), design::DecelerationLimit{4.0f}));
        REQUIRE(axis.set_limits(design::AccelerationLimit{3.0f}));
        CHECK(axis.acceleration_limit().max == 3.0f);
        CHECK(axis.deceleration_limit().max == 4.0f);

        // One that is refused changes none of them.
        CHECK_FALSE(axis.set_limits(design::VelocityLimit{0.5f}, design::JerkLimit{-1.0f}));
        CHECK(axis.velocity_limit().max == 1.0f);
        CHECK(axis.jerk_limit().max == 20.0f);
        CHECK(axis.valid());
    }

    TEST_CASE("an axis is built at compile time") {
        constexpr JerkLimitedAxis axis{axis_with(symmetric(1.0f, 2.0f, 20.0f), 1e-3f, {.bandwidth = 5.0f})};
        static_assert(axis.valid() && axis.state().velocity == 0.0f && axis.sample_time() == 1e-3f);
    }

    TEST_CASE("JerkLimitedAxis ticks in a constant expression, toward a velocity, on an acceleration, and on a jerk") {
        static_assert([] {
            const AxisLimits<double> lim = symmetric(1.0, 2.0, 20.0);
            JerkLimitedAxis          axis{axis_with(lim, 0.01, {.bandwidth = 5.0})};
            for (int k = 0; k < 300; ++k) {
                static_cast<void>(axis.step(0.5));
            }
            const bool   lands = damp::abs(axis.state().velocity - 0.5) < 1e-6;
            const double before = axis.state().velocity;
            static_cast<void>(axis.step_acceleration(-1.0, 0.5));
            static_cast<void>(axis.step_jerk(-1.0));
            return axis.valid() && lands && axis.state().velocity < before;
        }());
    }
}

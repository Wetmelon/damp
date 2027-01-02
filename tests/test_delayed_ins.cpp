// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Late fixes on the inertial navigator (#636): DelayedINSNavigator against an INSNavigator given every fix on
// time, on a vehicle turning at 30 m/s. Its filter takes a step of many IMU samples where INSNavigator takes one,
// so the two differ by the covariance's first-order transition over a step, 0.2 % at 20 ms, and so by that much of
// a correction, not by rounding alone.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/estimation/delayed_ins.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/late_readings.hpp"
#include "damp/estimation/navigation.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

constexpr double kDt = 1e-3; // the IMU's period

constexpr auto kDesign = design::ins_eskf({
    .gyro_density = 1e-3,
    .accel_density = 1e-2,
    .gyro_bias_walk = 1e-4,
    .accel_bias_walk = 1e-3,
    .position_std = 0.3,
    .initial_attitude_std = 0.05,
    .initial_velocity_std = 0.3,
    .initial_position_std = 0.5,
    .initial_gyro_bias_std = 0.02,
    .initial_accel_bias_std = 0.1,
});

const Vec3<double> kLever{0.5, -0.2, -1.0}; // the antenna, from the IMU

template<typename T>
Matrix<3, 3, T> isotropic(double std_dev) {
    return static_cast<T>(std_dev * std_dev) * Matrix<3, 3, T>::identity();
}

/// A repeatable noise, uniform and white enough, of unit variance.
struct Noise {
    unsigned     state{12345};
    double       next() { return 3.4641016 * ((static_cast<double>((state = (state * 1664525U) + 1013904223U) >> 8U) / 16777216.0) - 0.5); }
    Vec3<double> next3() {
        const double a = next();
        const double b = next();
        return {a, b, next()};
    }
};

/// A vehicle at 30 m/s, weaving and rolling: its true state, and an IMU with biases and noise on it.
struct Vehicle {
    INSState<double> x{.v = {30.0, 0.0, 0.0}, .b_g = {0.01, -0.008, 0.012}, .b_a = {0.05, -0.04, 0.06}};
    Noise            noise{};
    bool             noisy{true};
    int              k{0};

    IMUSample<double> tick() {
        const double       t = kDt * k++;
        const double       turn = 0.5 * damp::sin(0.7 * t);
        const Vec3<double> rate{0.3 * damp::sin(2.1 * t), 0.2 * damp::cos(1.3 * t), turn};
        const Vec3<double> a_nav{(-turn * x.v[1]) + (2.0 * damp::sin(3.0 * t)), turn * x.v[0], 0.0};
        const Vec3<double> force = x.q.conjugate().rotate(a_nav - gravity_nav<double>(NavFrame::NED));
        x = mechanize_step_from_corrected(x, rate, force, kDt, NavFrame::NED);
        IMUSample<double> imu{.gyro = rate + x.b_g, .accel = force + x.b_a};
        if (noisy) {
            const double per_sample = damp::sqrt(0.5 / kDt); // a one-sided density to a sample's deviation
            imu.gyro = imu.gyro + (noise.next3() * (1e-3 * per_sample));
            imu.accel = imu.accel + (noise.next3() * (1e-2 * per_sample));
        }
        return imu;
    }
};

template<typename T>
IMUSample<T> as_read(const IMUSample<double>& imu) {
    return {.gyro = damp::as<T>(imu.gyro), .accel = damp::as<T>(imu.accel)};
}

/// What a dual-antenna receiver reports of one epoch.
template<typename T>
struct Fix {
    int     k{0};
    Vec3<T> p{};
    Vec3<T> v{};
    T       psi{0};
};

template<typename T>
Fix<T> fix_of(Vehicle& vehicle) {
    const INSState<double>& x = vehicle.x;
    return {
        .k = vehicle.k,
        .p = damp::as<T>(Vec3<double>{ins_aid_position(x, kLever) + (vehicle.noise.next3() * 0.3)}),
        .v = damp::as<T>(Vec3<double>{x.v + (vehicle.noise.next3() * 0.05)}),
        .psi = static_cast<T>(damp::wrap_pi(heading(x.q, NavFrame::NED) + (0.01 * vehicle.noise.next()))),
    };
}

template<typename T>
void aid(INSNavigator<T>& nav, const Fix<T>& fix) {
    nav.update_position(fix.p, damp::as<T>(kLever));
    nav.update_velocity(fix.v, isotropic<T>(0.05));
    nav.update_heading(fix.psi, static_cast<T>(1e-4));
}

template<typename Nav, typename T>
void aid_late(Nav& nav, const Fix<T>& fix, T age) {
    nav.update_position(fix.p, age, damp::as<T>(kLever));
    CHECK(nav.last_status() == UpdateStatus::ok);
    nav.update_velocity(fix.v, isotropic<T>(0.05), age);
    CHECK(nav.last_status() == UpdateStatus::ok);
    nav.update_heading(fix.psi, static_cast<T>(1e-4), age);
    CHECK(nav.last_status() == UpdateStatus::ok);
}

template<typename T>
INSNavigator<T> navigator_at(const INSState<double>& x) {
    INSNavigator<double> nav{kDesign};
    REQUIRE(nav.set_state({.q = x.q, .v = x.v, .p = x.p, .b_g = {}, .b_a = {}}));
    return nav.as<T>();
}

/// The distance between two states' orientations [rad], velocities, and positions.
struct Gap {
    double q{0.0};
    double v{0.0};
    double p{0.0};
};

template<typename A, typename B>
Gap gap(const INSState<A>& a, const INSState<B>& b) {
    return {
        .q = (Quaternion<double>{a.q}.conjugate() * Quaternion<double>{b.q}).normalized().log().norm(),
        .v = Vec3<double>{damp::as<double>(a.v) - damp::as<double>(b.v)}.norm(),
        .p = Vec3<double>{damp::as<double>(a.p) - damp::as<double>(b.p)}.norm(),
    };
}

template<typename T>
constexpr bool kDouble = damp::is_same_v<T, double>;

} // namespace

TEST_SUITE("Delayed INS (#636)") {

    TEST_CASE_TEMPLATE("with no reading, the state is INSNavigator's to rounding", T, float, double) {
        Vehicle             vehicle{};
        INSNavigator<T>     nav = navigator_at<T>(vehicle.x);
        DelayedINSNavigator delayed{nav, Lookback<10>{}, static_cast<T>(0.02)};
        static_assert(damp::is_same_v<decltype(delayed.reach()), T>); // the navigator's scalar, whatever the step's
        static_assert(damp::is_same_v<decltype(DelayedINSNavigator{nav, Lookback<10>{}, 0.02F}), decltype(delayed)>);

        Gap worst{};
        for (int k = 0; k < 2000; ++k) {
            const IMUSample<T> imu = as_read<T>(vehicle.tick());
            nav.predict(imu, static_cast<T>(kDt));
            delayed.predict(imu, static_cast<T>(kDt));
            const Gap now = gap(delayed.state(), nav.state());
            worst = {.q = damp::max(worst.q, now.q), .v = damp::max(worst.v, now.v), .p = damp::max(worst.p, now.p)};
        }
        // rounding of 2000 samples' sums, over 60 m
        CHECK(worst.q < (kDouble<T> ? 1e-13 : 5e-5));
        CHECK(worst.v < (kDouble<T> ? 1e-11 : 2e-3));
        CHECK(worst.p < (kDouble<T> ? 1e-11 : 5e-3));
        CHECK(delayed.reach() == doctest::Approx(0.2));
    }

    TEST_CASE_TEMPLATE("late fixes at 30 m/s give the state that fixes on time give, where applying them as new is meters off", T, float, double) {
        constexpr int kLate = 113; // samples: an epoch inside a step
        constexpr int kEnd = 20000;

        Vehicle             vehicle{};
        INSNavigator<T>     on_time = navigator_at<T>(vehicle.x);
        INSNavigator<T>     as_new = on_time;
        DelayedINSNavigator delayed{on_time, Lookback<10>{}, static_cast<T>(0.02)};

        Fix<T> sent{};
        double on_time_sum = 0.0;
        double delayed_sum = 0.0;
        double as_new_sum = 0.0;
        for (int k = 1; k <= kEnd; ++k) {
            const IMUSample<T> imu = as_read<T>(vehicle.tick());
            on_time.predict(imu, static_cast<T>(kDt));
            as_new.predict(imu, static_cast<T>(kDt));
            delayed.predict(imu, static_cast<T>(kDt));
            if (k % 200 == 37 && k + 300 < kEnd) {
                sent = fix_of<T>(vehicle);
                aid(on_time, sent);
            }
            if (sent.k > 0 && k == sent.k + kLate) {
                aid(as_new, sent);
                aid_late(delayed, sent, static_cast<T>(kLate * kDt));
            }
            if (k > kEnd / 2) {
                const double e_on = gap(on_time.state(), vehicle.x).p;
                const double e_delayed = gap(delayed.state(), vehicle.x).p;
                const double e_new = gap(as_new.state(), vehicle.x).p;
                on_time_sum += e_on * e_on;
                delayed_sum += e_delayed * e_delayed;
                as_new_sum += e_new * e_new;
            }
        }
        const double on_time_rms = damp::sqrt(on_time_sum / (kEnd / 2));
        const double delayed_rms = damp::sqrt(delayed_sum / (kEnd / 2));
        const double as_new_rms = damp::sqrt(as_new_sum / (kEnd / 2));
        const Gap    end = gap(delayed.state(), on_time.state());
        INFO("rms position error [m]: on time ", on_time_rms, ", delayed ", delayed_rms, ", as new ", as_new_rms);
        INFO("past the last fix, delayed less on time: ", end.q, " rad, ", end.v, " m/s, ", end.p, " m");
        CHECK(delayed_rms < 1.15 * on_time_rms);
        CHECK(as_new_rms > 2.5); // about 113 ms at 30 m/s
        CHECK(delayed.readings_held() == 0);
        CHECK(delayed.readings_rejected() == 0);
        CHECK(end.q < 2e-4);
        CHECK(end.v < 3e-3);
        CHECK(end.p < (kDouble<T> ? 3e-3 : 3e-2)); // in float each sample's 3 cm rounds on 500 m, and INSNavigator sums them all
    }

    TEST_CASE("the covariance over 20 ms steps is that of 1 ms steps at the same time, within 0.5 %") {
        Vehicle             vehicle{};
        INSNavigator        on_time = navigator_at<double>(vehicle.x);
        DelayedINSNavigator delayed{on_time, Lookback<10>{}, 0.02};
        for (int k = 1; k <= 5000; ++k) {
            const IMUSample<double> imu = vehicle.tick();
            delayed.predict(imu, kDt);
            if (k <= 4800) { // where the delayed navigator is at 5000
                on_time.predict(imu, kDt);
                if (k % 200 == 37) {
                    const Fix<double> fix = fix_of<double>(vehicle);
                    aid(on_time, fix);
                    aid_late(delayed, fix, 0.0);
                }
            }
        }
        const Gap end = gap(delayed.navigator().state(), on_time.state());
        CHECK(end.p < 1e-3);
        for (size_t i = 0; i < kInsErrorDim; ++i) {
            CAPTURE(i);
            CHECK(delayed.navigator().filter().covariance()(i, i) == doctest::Approx(on_time.filter().covariance()(i, i)).epsilon(0.005));
        }
    }

    TEST_CASE_TEMPLATE("a fix is compared with the state at its own epoch, between two samples and inside a step", T, float, double) {
        // steady flight, from the true state: a true fix has no innovation at its epoch
        INSNavigator<double> start{kDesign};
        REQUIRE(start.set_state({.q = {}, .v = {30.0, 0.0, 0.0}, .p = {}, .b_g = {}, .b_a = {}}));
        DelayedINSNavigator   delayed{start.as<T>(), Lookback<5>{}, static_cast<T>(0.02)};
        const IMUSample<T>    still{.gyro = {}, .accel = specific_force_at_rest(Quaternion<T>{}, NavFrame::NED)};
        const Matrix<3, 3, T> R = isotropic<T>(0.3);
        for (int k = 1; k <= 400; ++k) {
            delayed.predict(still, static_cast<T>(kDt));
            if (k == 200) {
                const double age = 0.0634;
                delayed.update_position({static_cast<T>(30.0 * (0.2 - age)), T{0}, T{0}}, R, static_cast<T>(age));
                CHECK(delayed.readings_held() == 1);
            }
        }
        CHECK(delayed.readings_held() == 0);
        CHECK(delayed.navigator().nis() >= T{0});
        CHECK(delayed.navigator().innovation().norm() < (kDouble<T> ? T(1e-12) : T(2e-4))); // a sample is 30 mm
        CHECK(static_cast<double>(delayed.state().p[0]) == doctest::Approx(12.0).epsilon(1e-5));
    }

    TEST_CASE("fixes that arrive out of order give what they give in order") {
        Vehicle             vehicle{};
        DelayedINSNavigator in_order{navigator_at<double>(vehicle.x), Lookback<10>{}, 0.02};
        DelayedINSNavigator swapped = in_order;
        Fix<double>         first{};
        Fix<double>         second{};
        for (int k = 1; k <= 800; ++k) {
            const IMUSample<double> imu = vehicle.tick();
            in_order.predict(imu, kDt);
            swapped.predict(imu, kDt);
            if (k == 330) {
                first = fix_of<double>(vehicle);
                aid_late(in_order, first, 0.0);
            }
            if (k == 334) { // in the same step
                second = fix_of<double>(vehicle);
                aid_late(in_order, second, 0.0);
                aid_late(swapped, second, 0.0);
            }
            if (k == 500) {
                CHECK(swapped.readings_held() == 3);
                aid_late(swapped, first, 0.17);
            }
        }
        const Gap end = gap(swapped.state(), in_order.state());
        CHECK(end.q < 1e-12);
        CHECK(end.v < 1e-11);
        CHECK(end.p < 1e-11);
    }

    TEST_CASE("an orientation reading reaches the navigator, as on INSNavigator") {
        Vehicle vehicle{};
        vehicle.noisy = false;
        INSState<double> tilted = vehicle.x;
        tilted.q = Quaternion<double>::from_axis_angle(Vec3<double>{1.0, 0.0, 0.0}, 0.1).value();
        DelayedINSNavigator delayed{navigator_at<double>(tilted), Lookback<4>{}, 0.01};
        for (int k = 1; k <= 600; ++k) {
            delayed.predict(vehicle.tick(), kDt);
            if (k == 100) {
                delayed.update_orientation(vehicle.x.q, isotropic<double>(1e-3), 0.0);
                delayed.update_position(vehicle.x.p, isotropic<double>(0.1), 0.0, {.max_nis = 1e3});
            }
        }
        CHECK(delayed.readings_rejected() == 0);
        CHECK(gap(delayed.state(), vehicle.x).q < 0.02);
    }

    TEST_CASE_TEMPLATE("a reading that is unusable or out of reach is refused at once, and changes nothing", T, float, double) {
        Vehicle             vehicle{};
        DelayedINSNavigator delayed{navigator_at<T>(vehicle.x), Lookback<5>{}, static_cast<T>(0.02), HeldReadings<2>{}};
        DelayedINSNavigator untouched = delayed;

        const auto tick = [&](int n) {
            for (int k = 0; k < n; ++k) {
                const IMUSample<T> imu = as_read<T>(vehicle.tick());
                delayed.predict(imu, static_cast<T>(kDt));
                untouched.predict(imu, static_cast<T>(kDt));
            }
        };
        const auto refused = [&] { return delayed.last_status() == UpdateStatus::refused && delayed.readings_held() == 0; };

        const Vec3<T>         p{T{1}, T{2}, T{3}};
        const Matrix<3, 3, T> R = isotropic<T>(0.1);
        const T               nan = runtime_nan<T>();

        delayed.update_position(p, static_cast<T>(0.01)); // nothing held yet
        CHECK(refused());
        tick(1010);
        CHECK(delayed.reach() == doctest::Approx(0.11));

        delayed.update_position(p, static_cast<T>(0.1112));
        CHECK(refused());
        delayed.update_position(p, static_cast<T>(-0.001));
        CHECK(refused());
        delayed.update_position(p, nan);
        CHECK(refused());
        delayed.update_position(p, runtime_inf<T>());
        CHECK(refused());
        delayed.update_position({T{0}, nan, T{0}}, T{0});
        CHECK(refused());
        delayed.update_position(p, T{0}, Vec3<T>{nan, T{0}, T{0}});
        CHECK(refused());
        delayed.update_position(p, T{0}, design::InnovationGate<T>{nan});
        CHECK(refused());
        delayed.update_position(p, R * T{-1}, T{0});
        CHECK(refused());
        delayed.update_velocity({nan, T{0}, T{0}}, R, T{0});
        CHECK(refused());
        delayed.update_heading(nan, static_cast<T>(1e-4), T{0});
        CHECK(refused());
        delayed.update_heading(T{0}, nan, T{0});
        CHECK(refused());
        delayed.update_orientation(Quaternion<T>{T{0}, T{0}, T{0}, T{0}}, R, T{0});
        CHECK(refused());
        delayed.update_orientation(Quaternion<T>{nan, T{0}, T{0}, T{0}}, R, T{0});
        CHECK(refused());

        tick(500);
        CHECK(test::within_ulps(delayed.state().p[0], untouched.state().p[0], T{64}));
        CHECK(test::within_ulps(delayed.state().q.w(), untouched.state().q.w(), T{64}));

        // the places
        delayed.update_velocity(untouched.state().v, R, T{0});
        delayed.update_velocity(untouched.state().v, R, T{0});
        CHECK(delayed.last_status() == UpdateStatus::ok);
        delayed.update_velocity(untouched.state().v, R, T{0});
        CHECK(delayed.last_status() == UpdateStatus::refused);
        CHECK(delayed.readings_held() == 2);

        // a sample that is not finite holds the state, and its time counts in no age
        const T reach = delayed.reach();
        const T x = delayed.state().p[0];
        delayed.predict({.gyro = {nan, T{0}, T{0}}, .accel = {}}, static_cast<T>(kDt));
        CHECK(delayed.last_status() == UpdateStatus::refused);
        CHECK(delayed.reach() == reach);
        CHECK(delayed.state().p[0] == x);
    }

    TEST_CASE_TEMPLATE("a gate rejects an outlier when the navigator reaches it, and the good reading of its epoch stands", T, float, double) {
        Vehicle             vehicle{};
        DelayedINSNavigator delayed{navigator_at<T>(vehicle.x), Lookback<5>{}, static_cast<T>(0.02)};
        DelayedINSNavigator clean = delayed;
        for (int k = 1; k <= 1000; ++k) {
            const IMUSample<T> imu = as_read<T>(vehicle.tick());
            delayed.predict(imu, static_cast<T>(kDt));
            clean.predict(imu, static_cast<T>(kDt));
            if (k == 410) {
                const Vec3<T>                   jump = damp::as<T>(Vec3<double>{vehicle.x.p + Vec3<double>{50.0, 0.0, 0.0}});
                const Vec3<T>                   v = damp::as<T>(vehicle.x.v);
                const design::InnovationGate<T> gate{static_cast<T>(11.34)};
                delayed.update_position(jump, T{0}, gate);
                delayed.update_velocity(v, isotropic<T>(0.05), T{0}, gate);
                clean.update_velocity(v, isotropic<T>(0.05), T{0}, gate);
                CHECK(delayed.last_status() == UpdateStatus::ok); // held: not judged yet
                CHECK(delayed.readings_rejected() == 0);
            }
        }
        CHECK(delayed.readings_rejected() == 1);
        CHECK(clean.readings_rejected() == 0);
        CHECK(delayed.navigator().last_status() == UpdateStatus::ok); // the velocity's
        const Gap end = gap(delayed.state(), clean.state());
        CHECK(end.v < (kDouble<T> ? 1e-12 : 1e-4));
        CHECK(end.p < (kDouble<T> ? 1e-12 : 1e-4));
    }

    TEST_CASE("a step's samples take a later bias to first order") {
        Vehicle vehicle{};
        vehicle.noisy = false;
        INSState<double>          made{};
        INSState<double>          later{.b_g = {0.01, -0.02, 0.015}, .b_a = {0.1, 0.05, -0.1}};
        detail::ImuMotion<double> motion{.x = made};
        detail::ImuMotion<double> again{.x = later};
        for (int k = 0; k < 20; ++k) {
            const IMUSample<double> imu = vehicle.tick();
            motion.x = mechanize_step(motion.x, imu, kDt, NavFrame::NED, 0.0);
            again.x = mechanize_step(again.x, imu, kDt, NavFrame::NED, 0.0);
            motion.dt += kDt;
        }
        const Gap apart = gap(motion.x, again.x);
        const Gap left = gap(detail::with_biases_of(later, motion).x, again.x);
        CHECK(left.q < 0.02 * apart.q);
        CHECK(left.v < 0.02 * apart.v);
        CHECK(left.p < 0.08 * apart.p); // the sums of 20 samples, not integrals
    }

    TEST_CASE("a motion's two parts in turn are the motion") {
        Vehicle                   vehicle{};
        detail::ImuMotion<double> motion{};
        for (int k = 0; k < 20; ++k) {
            motion.x = mechanize_step(motion.x, vehicle.tick(), kDt, NavFrame::NED, 0.0);
            motion.dt += kDt;
        }
        const detail::ImuMotion<double> first = detail::first_part(motion, 0.0073);
        const detail::ImuMotion<double> rest = detail::motion_after(motion, first);
        CHECK(first.dt + rest.dt == doctest::Approx(motion.dt));
        const double g = kStandardGravity<double>;
        const Gap    end = gap(
            detail::moved(detail::moved(vehicle.x, first, NavFrame::NED, g), rest, NavFrame::NED, g), detail::moved(vehicle.x, motion, NavFrame::NED, g)
        );
        CHECK(end.q < 1e-14);
        CHECK(end.v < 1e-13);
        CHECK(end.p < 1e-13);
    }

    TEST_CASE("a reset forgets the samples and the readings, and a step that is no length is not valid") {
        Vehicle             vehicle{};
        DelayedINSNavigator delayed{navigator_at<double>(vehicle.x), Lookback<3>{}, 0.01};
        for (int k = 0; k < 95; ++k) {
            delayed.predict(vehicle.tick(), kDt);
        }
        delayed.update_position({1e3, 0.0, 0.0}, 0.02);
        CHECK(delayed.readings_held() == 1);

        Matrix<kInsErrorDim, kInsErrorDim> bad = Matrix<kInsErrorDim, kInsErrorDim>::identity();
        bad(3, 3) = runtime_nan<double>();
        CHECK_FALSE(delayed.reset(vehicle.x, bad));
        CHECK(delayed.readings_held() == 1);
        CHECK(delayed.reset(vehicle.x, kDesign.P0));
        CHECK(delayed.readings_held() == 0);
        CHECK(delayed.reach() == 0.0);
        CHECK(gap(delayed.state(), vehicle.x).p == 0.0);

        vehicle.noisy = false; // from the true state and biases, on the sensors' true readings
        for (int k = 0; k < 95; ++k) {
            delayed.predict(vehicle.tick(), kDt);
        }
        CHECK(gap(delayed.state(), vehicle.x).p < 1e-11);

        for (const double step : {0.0, -0.01, runtime_nan<double>(), runtime_inf<double>()}) {
            DelayedINSNavigator none{navigator_at<double>(vehicle.x), Lookback<3>{}, step};
            CHECK_FALSE(none.valid());
            none.predict(vehicle.tick(), kDt);
            CHECK(none.last_status() == UpdateStatus::refused);
            none.update_position({}, 0.0);
            CHECK(none.last_status() == UpdateStatus::refused);
        }
    }

    TEST_CASE("set_process_noise replaces the noise of every step held, and refuses one that is not a covariance") {
        const IMUSample<double> level{.gyro = {}, .accel = {0.0, 0.0, -kStandardGravity<double>}};
        const auto              run = [&](auto& nav) {
            for (int k = 0; k < 100; ++k) {
                nav.predict(level, 0.01);
            }
        };
        auto louder = kDesign;
        louder.Q = kDesign.Q * 9.0;
        DelayedINSNavigator moved{INSNavigator<double>{kDesign}, Lookback<5>{}, 0.02};
        DelayedINSNavigator built{INSNavigator<double>{louder}, Lookback<5>{}, 0.02};
        CHECK_FALSE(moved.set_process_noise(louder.Q * -1.0));
        CHECK_FALSE(moved.set_process_noise(louder.Q * runtime_nan<double>()));
        CHECK(moved.navigator().filter().process_noise() == kDesign.Q);
        CHECK(moved.set_process_noise(louder.Q));
        CHECK(moved.navigator().filter().process_noise() == louder.Q);
        run(moved);
        run(built);
        CHECK(moved.navigator().filter().covariance() == built.navigator().filter().covariance());
        CHECK(moved.navigator().filter().covariance() != kDesign.P0);
    }

    TEST_CASE("it ticks under constant evaluation, a late reading among the samples") {
        static_assert([] {
            DelayedINSNavigator nav{INSNavigator{kDesign}, Lookback<4>{}, 0.002};
            for (int k = 0; k < 14; ++k) { // past the lookback, 8 ms, where the reading is taken
                nav.predict({.gyro = {}, .accel = {0.0, 0.0, -kStandardGravity<double>}}, kDt);
                if (k == 3) {
                    nav.update_position(Vec3<double>{0.5, 0.0, 0.0}, 2.0 * kDt);
                }
            }
            return nav.last_status() == UpdateStatus::ok && nav.state().p[0] > 0.1 && nav.state().p[0] < 0.5;
        }());
    }

    TEST_CASE("the header's example, constant-initialized, costs less RAM than a second navigator") {
        static constinit DelayedINSNavigator nav{INSNavigator{kDesign.as<float>()}, Lookback<10>{}, 0.02F};
        static_assert(sizeof(nav) < 2 * sizeof(INSNavigator<float>));
        CHECK(nav.valid());
        for (int k = 0; k < 500; ++k) {
            nav.predict({.gyro = {}, .accel = {0.0F, 0.0F, -kStandardGravity<float>}}, 0.001F);
        }
        nav.update_position(Vec3<float>{0.5F, 0.0F, 0.0F}, 0.15F);
        nav.update_velocity(Vec3<float>{}, 0.01F * Matrix<3, 3, float>::identity(), 0.15F);
        CHECK(nav.last_status() == UpdateStatus::ok);
        for (int k = 0; k < 100; ++k) {
            nav.predict({.gyro = {}, .accel = {0.0F, 0.0F, -kStandardGravity<float>}}, 0.001F);
        }
        CHECK(nav.readings_held() == 0);
        CHECK(nav.state().p[0] > 0.1F);
        CHECK(nav.heading() == doctest::Approx(0.0).epsilon(1e-3));
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_flux_observer.cpp
 * @brief The flux observer on a synchronous motor in the coordinates of its windings (phase_motor.hpp), whose equations it does not share
 */

#include <array>
#include <cmath>

#include "damp/design/status.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/motor/flux_observer.hpp"
#include "damp/motor/pmsm.hpp"
#include "nonfinite.hpp"
#include "phase_motor.hpp"

// clang-format off
#include "doctest.h"
// clang-format on

using namespace damp;
using test::kPi;

namespace {

constexpr double kTs = 1e-4;

// A motor of 4 pole pairs by its windings, and what a dq model calls it
constexpr test::SynchronousCoils<3> kSurface{.R = 0.1, .leakage = 2e-5, .even = 1.2e-4, .second = 0.0, .flux = 0.01};
constexpr test::SynchronousCoils<3> kInterior{.R = 0.1, .leakage = 2e-5, .even = 2.2e-4, .second = -1.0e-4, .flux = 0.01};

constexpr motor::PMSMModel<double> model_of(const test::SynchronousCoils<3>& c) {
    return {.R = c.R, .Ld = c.Ld(), .Lq = c.Lq(), .lambda = c.flux, .pole_pairs = 4};
}

constexpr auto kSurfaceObserver = design::flux_observer(model_of(kSurface), kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
constexpr auto kInteriorObserver = design::flux_observer(model_of(kInterior), kTs, {.flux_bandwidth = 300.0, .omega_n = 400.0});
static_assert(kSurfaceObserver.success && kInteriorObserver.success);

// The largest error of the angle [degrees] over the last 0.1 s of 0.2 s, from an electrical angle the observer does not know. The
// speed [turns/s] is held, and the voltage is the one that keeps the current i, with its step over a period taken at the middle
template<typename Observer>
double locked_error(Observer observer, const test::SynchronousCoils<3>& coils, double speed, double start, DirectQuadrature<double> i) {
    test::PhaseMotor<3, test::SynchronousCoils<3>> motor{.coils = coils, .pole_pairs = 4, .J = 1e9};
    const auto                                     model = model_of(coils);
    const auto                                     v = model.voltage(i, speed);
    const auto                                     abc = inverse_clarke_transform(inverse_park_transform(i, 2 * kPi * start));
    auto                                           x = motor.with_currents({abc[0], abc[1], abc[2]}, 2 * kPi * start / 4, 2 * kPi * speed);
    double                                         worst = 0;
    for (int k = 0; k < 2000; ++k) {
        const auto v_ab = inverse_park_transform(v, (4 * x[3]) + (model.omega_e(speed) * kTs / 2));
        const auto v_abc = inverse_clarke_transform(v_ab);
        for (int j = 0; j < 10; ++j) {
            x = test::rk4([&](double /*t*/, const auto& z) { return motor.derivative(z, {v_abc[0], v_abc[1], v_abc[2]}); }, 0.0, x, kTs / 10);
        }
        const auto i_abc = motor.currents(x);
        const auto i_ab = clarke_transform(ColVec{i_abc[0], i_abc[1], i_abc[2]});
        const auto theta = observer.step(
            {static_cast<float>(v_ab.alpha), static_cast<float>(v_ab.beta)}, {static_cast<float>(i_ab.alpha), static_cast<float>(i_ab.beta)}
        );
        const double error = theta.template as<double>() - TurnPhase<double>{4 * x[3] / (2 * kPi)};
        worst = std::max(worst, (k > 1000) ? std::abs(360 * error) : 0.0);
    }
    CHECK(static_cast<double>(observer.speed()) == doctest::Approx(speed).epsilon(2e-3));
    return worst;
}

} // namespace

TEST_SUITE("Motor: flux observer") {
    TEST_CASE("it finds the angle and the speed from any start, either way, with and without saliency") {
        for (const double speed : {20.0, 50.0, -50.0}) {
            for (const double start : {0.0, 0.2, 0.45, 0.7}) {
                CHECK(locked_error(Law<kSurfaceObserver, float>{}, kSurface, speed, start, {.d = 0.0, .q = 10.0}) < 0.1);
                CHECK(locked_error(Law<kInteriorObserver, float>{}, kInterior, speed, start, {.d = -8.0, .q = 10.0}) < 0.1);
            }
        }
    }

    TEST_CASE("its three stores tick alike, and at compile time") {
        constexpr auto ticked = [](auto observer) {
            for (int k = 0; k < 5; ++k) {
                observer.step({.alpha = 1.0, .beta = 2.0}, {.alpha = 3.0, .beta = -1.0});
            }
            return observer.phase().turns();
        };
        constexpr double theta = ticked(Law<kSurfaceObserver, double>{});
        static_assert(theta != 0.0);
        static_assert(damp::abs(ticked(Law<kSurfaceObserver, double>::Tunable{}) - theta) < 1e-9);
        static_assert(damp::abs(ticked(motor::FluxObserver{kSurfaceObserver}) - theta) < 1e-9);
        static_assert(sizeof(Law<kSurfaceObserver, float>) < sizeof(Law<kSurfaceObserver, float>::Tunable));
    }

    TEST_CASE_TEMPLATE("a design it cannot run is refused, and a reading that is not finite lets the angle go on", T, float, double) {
        using design::DesignStatus;
        const auto motor = damp::as<T>(model_of(kSurface));
        const auto spec = design::FluxObserverSpec<T>{.flux_bandwidth = T{300}, .omega_n = T{400}};
        const T    Ts = static_cast<T>(kTs);
        CHECK(design::flux_observer(motor, T{0}, spec).status == DesignStatus::invalid_sample_time);
        for (const T bad : {T{0}, T{-1}, test::runtime_nan<T>(), test::runtime_inf<T>()}) {
            CHECK(design::flux_observer(motor, Ts, {.flux_bandwidth = bad, .omega_n = T{400}}).status == DesignStatus::invalid_parameter);
            CHECK(design::flux_observer(motor, Ts, {.flux_bandwidth = T{300}, .omega_n = bad}).status == DesignStatus::invalid_parameter);
            auto wrong = motor;
            wrong.lambda = bad;
            CHECK(design::flux_observer(wrong, Ts, spec).status == DesignStatus::invalid_parameter);
        }
        motor::FluxObserver<T> observer{design::flux_observer(motor, Ts, spec)};
        REQUIRE(observer.valid());
        REQUIRE(observer.reset(TurnPhase<T>{static_cast<T>(0.1)}, T{50}));
        const auto next = observer.phase_after(Ts);
        observer.step({.alpha = test::runtime_nan<T>(), .beta = T{0}}, {});
        CHECK(observer.last_status() == UpdateStatus::refused);
        CHECK(observer.phase() == next);
        CHECK(static_cast<double>(observer.speed()) == doctest::Approx(50.0).epsilon(1e-4));
        CHECK_FALSE(observer.reset(TurnPhase<T>{}, test::runtime_nan<T>()));
        CHECK_FALSE(motor::FluxObserver<T>{}.valid());
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cstddef>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/identification/relay_autotune.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/zpk.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

/// Simulate a discrete LTI plant under closed-loop relay autotuning.
template<size_t NX, typename T>
RelayAutotuneOutput<T> run_autotune(
    const StateSpace<NX, 1, 1, T, NX, 1>& plant_d,
    RelayAutotuner<T>&                    tuner,
    int                                   max_steps
) {
    ColVec<NX, T>          x{};
    RelayAutotuneOutput<T> out{};
    for (int i = 0; i < max_steps; ++i) {
        const T y = (plant_d.C * x)[0];
        out = tuner.step(y);
        const ColVec<1, T> u{out.u};
        x = plant_d.A * x + plant_d.B * u;
        if (out.status == RelayAutotuneStatus::Done) {
            break;
        }
        if (out.status == RelayAutotuneStatus::Failed) {
            break;
        }
    }
    return out;
}

} // namespace

TEST_SUITE("Relay Autotune Design") {
    TEST_CASE("design::relay_test accepts a relay and the defaults of its options") {
        constexpr auto res = design::relay_test({.amplitude = 1.0}, 0.01);
        static_assert(res.success);
        static_assert(res.cycle.warmup == 2 && res.cycle.measure == 6 && res.timeout == 30.0);
        static_assert(res.operating_point.y(0) == 0.0 && res.operating_point.u(0) == 0.0);
    }

    TEST_CASE("design::relay_test refuses a relay, a cycle or a timeout out of its domain") {
        static_assert(design::relay_test({.amplitude = 0.0}, 0.01).status == design::DesignStatus::invalid_parameter);
        static_assert(design::relay_test({.amplitude = 1.0, .hysteresis = -0.1}, 0.01).status == design::DesignStatus::invalid_parameter);
        static_assert(design::relay_test({.amplitude = 1.0}, 0.01, design::LimitCycle<double>{.measure = 1}).status == design::DesignStatus::invalid_parameter);
        static_assert(design::relay_test({.amplitude = 1.0}, 0.01, design::LimitCycle<double>{.period_tolerance = 0.0}).status == design::DesignStatus::invalid_parameter);
        static_assert(design::relay_test({.amplitude = 1.0}, 0.01, design::Timeout<double>{.seconds = 0.0}).status == design::DesignStatus::invalid_parameter);
        static_assert(design::relay_test({.amplitude = 1.0}, 0.0).status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("hysteresis (output units) is not compared with amplitude (input units)") {
        // y in encoder counts, u in amps: ε = 5 counts with d = 1 A is the same experiment as ε = 0.005 kcounts.
        static_assert(design::relay_test({.amplitude = 1.0, .hysteresis = 5.0}, 0.01).success);
        static_assert(design::relay_test({.amplitude = 1.0, .hysteresis = 0.005}, 0.01).success);
    }

    TEST_CASE("an ActuatorLimits that would clip a relay level is refused") {
        // A clipped level makes the applied amplitude smaller than d, and Kᵤ = 4d/(πa) reads high.
        static_assert(!design::relay_test({.amplitude = 1.0}, 0.01, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}}).success);
        static_assert(!design::relay_test({.amplitude = 0.6}, 0.01, design::OperatingPoint{.x = {}, .u = {0.5}}, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}}).success);
        static_assert(design::relay_test({.amplitude = 0.5}, 0.01, design::OperatingPoint{.x = {}, .u = {0.5}}, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}}).success);
        static_assert(!design::relay_test({.amplitude = 0.4}, 0.01, design::OperatingPoint{.x = {}, .u = {0.5}}, design::ActuatorLimits{.lower = {0.2}, .upper = {1.0}}).success);
        static_assert(!design::relay_test({.amplitude = 0.3, .amplitude_neg = 0.6}, 0.01, design::OperatingPoint{.x = {}, .u = {0.5}}, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}}).success);
    }

    TEST_CASE(".as<float>() round-trips the design") {
        constexpr auto res = design::relay_test(
            {.amplitude = 2.5, .hysteresis = 0.05},
            0.01,
            design::OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}},
            design::LimitCycle<double>{.warmup = 3, .measure = 8, .period_tolerance = 0.1},
            design::Timeout<double>{.seconds = 20.0}
        );
        constexpr auto res_f = damp::as<float>(res);
        static_assert(res_f.success);
        static_assert(res_f.relay.amplitude == 2.5f);
        static_assert(res_f.relay.hysteresis == 0.05f);
        static_assert(res_f.cycle.warmup == 3);
        static_assert(res_f.cycle.measure == 8);
        static_assert(res_f.operating_point.u(0) == 0.25f && res_f.operating_point.y(0) == 1.0f);
        static_assert(res_f.timeout == 20.0f);
    }

    TEST_CASE("actuator_limits() and set_limits() move the command's box, refusing one that clips a level") {
        RelayAutotuner<double> tuner{design::relay_test({.amplitude = 1.0}, 0.01, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}})};
        CHECK(tuner.actuator_limits().upper[0] == 2.0);
        auto lim = tuner.actuator_limits();
        lim.upper = 1.5;
        REQUIRE(tuner.set_limits(lim));
        CHECK(tuner.actuator_limits().upper[0] == 1.5);
        lim.upper = 0.5; // clips +d
        CHECK_FALSE(tuner.set_limits(lim));
        CHECK(tuner.actuator_limits().upper[0] == 1.5);
    }
} // TEST_SUITE

TEST_SUITE("Relay Autotune Runtime") {
    TEST_CASE("invalid design starts in Failed state and stays there") {
        constexpr auto res = design::relay_test({.amplitude = 0.0f}, 0.01f);

        RelayAutotuner<float> tuner(res);
        CHECK(tuner.status() == RelayAutotuneStatus::Failed);

        const auto out = tuner.step(0.0f);
        CHECK(out.status == RelayAutotuneStatus::Failed);
    }

    TEST_CASE("non-positive Ts marks the design Failed") {
        constexpr auto res = design::relay_test({.amplitude = 1.0f}, 0.0f);

        RelayAutotuner<float> tuner(res);
        CHECK(tuner.status() == RelayAutotuneStatus::Failed);
    }

    TEST_CASE("idle transitions to warmup on first step") {
        constexpr auto        res = design::relay_test({.amplitude = 1.0f}, 0.01f, design::LimitCycle<float>{.warmup = 2});
        RelayAutotuner<float> tuner(res);

        REQUIRE(tuner.status() == RelayAutotuneStatus::Idle);
        const auto out = tuner.step(0.0f);
        CHECK(out.status == RelayAutotuneStatus::Warmup);
    }

    TEST_CASE("warmup_cycles = 0 skips straight to measuring") {
        constexpr auto        res = design::relay_test({.amplitude = 1.0f}, 0.01f, design::LimitCycle<float>{.warmup = 0});
        RelayAutotuner<float> tuner(res);

        const auto out = tuner.step(0.0f);
        CHECK(out.status == RelayAutotuneStatus::Measuring);
    }

    TEST_CASE("timeout marks the experiment Failed") {
        // Plant that never crosses the hysteresis band: constant y = 0,
        // setpoint = 0 with sizable hysteresis → no zero crossings.
        constexpr auto        res = design::relay_test({.amplitude = 1.0f, .hysteresis = 10.0f}, 0.01f, design::Timeout<float>{.seconds = 0.05f}); // a huge band never triggers; 5 ticks
        RelayAutotuner<float> tuner(res);

        RelayAutotuneOutput<float> out{};
        for (int i = 0; i < 100; ++i) {
            out = tuner.step(0.0f);
            if (out.status == RelayAutotuneStatus::Failed) {
                break;
            }
        }
        CHECK(out.status == RelayAutotuneStatus::Failed);
    }

    TEST_CASE("recovers Ku and Tu for a three-pole plant 1/(s+1)^3") {
        // Continuous plant: 1/(s+1)^3 in controllable-canonical form.
        //   x_dot = A x + B u,  y = C x
        // Phase crosses -180° at omega_u = tan(60°) = sqrt(3), so:
        //   Tu = 2*pi/sqrt(3) ≈ 3.628 s
        //   |G(j*omega_u)| = 1/8  →  Ku = 8
        constexpr double Ts = 0.05;

        const StateSpace<3, 1, 1, double, 3, 1> plant{
            .A = {{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {-1.0, -3.0, -3.0}},
            .B = {{0.0}, {0.0}, {1.0}},
            .C = {{1.0, 0.0, 0.0}},
            .Ts = 0.0,
        };
        const auto plant_d = *discretize(plant, Ts, DiscretizationMethod::ZOH);

        constexpr auto         res = design::relay_test({.amplitude = 1.0, .hysteresis = 0.02}, Ts, design::LimitCycle<double>{.warmup = 2, .measure = 6, .period_tolerance = 0.05}, design::Timeout<double>{.seconds = 60.0});
        RelayAutotuner<double> tuner(res);

        const auto out = run_autotune(plant_d, tuner, static_cast<int>(res.timeout / Ts) + 100);

        REQUIRE(out.status == RelayAutotuneStatus::Done);

        const double     Tu_expected = 2.0 * std::numbers::pi / std::numbers::sqrt3;
        constexpr double Ku_expected = 8.0;

        // Tu is a zero-crossing measurement and lands within a few percent.
        // Ku rests on the relay's first-harmonic describing function
        // Kᵤ ≈ 4d/(πa), which under-predicts the true ultimate gain by
        // 15–25% on low-order plants because the higher harmonics of the
        // square-wave relay output aren't fully filtered by 1/(s+1)³ — the
        // measured peak `a` exceeds the pure-fundamental amplitude that the
        // describing function assumes. This is inherent to symmetric-relay
        // autotuning; the asymmetric / biased-relay variant
        // recovers Ku more tightly and gives the static gain for AMIGO.
        CHECK(out.Tu == doctest::Approx(Tu_expected).epsilon(0.10));
        CHECK(out.Ku == doctest::Approx(Ku_expected).epsilon(0.25));

        // Feed (Ku, Tu) into the phase-margin design at the measured point and check the loop it
        // closes on the true plant, which the design itself cannot certify from one point.
        const auto pid = design::pid(design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, Ts, design::LoopShape{.phase_margin = 45.0});
        REQUIRE(pid.success);
        CHECK(pid.gains.Kp > 0.0);
        CHECK(pid.gains.Ki > 0.0);
        CHECK(pid.gains.Kd > 0.0);
        CHECK(design::detail::closed_loop_stable(to_transfer_function(plant), pid.gains));
    }

    TEST_CASE("reset returns a finished tuner to Idle") {
        constexpr auto        res = design::relay_test({.amplitude = 1.0f}, 0.01f);
        RelayAutotuner<float> tuner(res);

        (void)tuner.step(0.0f);
        REQUIRE(tuner.status() != RelayAutotuneStatus::Idle);

        tuner.reset();
        CHECK(tuner.status() == RelayAutotuneStatus::Idle);
        CHECK(tuner.Ku() == 0.0f);
        CHECK(tuner.Tu() == 0.0f);
    }

    TEST_CASE("Asymmetric relay estimates the process static gain y/u") {
        // FOPDT plant, K = 2: the biased relay's mean output over whole limit
        // cycles is K times its mean command, so Ks must come out near 2 (not 1/2).
        constexpr double       Ts = 0.01;
        constexpr double       K = 2.0;
        constexpr double       tau = 1.0;
        constexpr size_t       delay = 30;
        RelayAutotuner<double> tuner(design::relay_test({.amplitude = 1.0, .hysteresis = 0.02, .amplitude_neg = 0.5}, Ts, design::LimitCycle<double>{.warmup = 4, .measure = 8}, design::Timeout<double>{.seconds = 200.0}));

        damp::array<double, delay>  buf{};
        size_t                      head = 0;
        double                      y = 0.0;
        RelayAutotuneOutput<double> out{};
        for (int k = 0; k < 20000 && out.status != RelayAutotuneStatus::Done; ++k) {
            out = tuner.step(y);
            const double u_delayed = buf[head];
            buf[head] = out.u;
            head = (head + 1) % delay;
            y += (Ts / tau) * (-y + K * u_delayed);
        }
        REQUIRE(out.status == RelayAutotuneStatus::Done);
        CHECK(out.Ks == doctest::Approx(K).epsilon(0.15));
    }

    TEST_CASE("RelayAutotuner ticks in a constant expression") {
        static_assert([] {
            constexpr double Ts = 0.05;
            RelayAutotuner   tuner{design::relay_test({.amplitude = 1.0, .hysteresis = 0.02}, Ts, design::LimitCycle<double>{.warmup = 1, .measure = 2, .period_tolerance = 0.2})};
            double           lag = 0.0; // an integrator behind a lag of 0.5 s
            double           y = 0.0;
            for (int k = 0; k < 600; ++k) {
                const auto out = tuner.step(y);
                if (out.status == RelayAutotuneStatus::Done || out.status == RelayAutotuneStatus::Failed) {
                    return out.status == RelayAutotuneStatus::Done;
                }
                y += Ts * lag;
                lag += (Ts / 0.5) * (out.u - lag);
            }
            return false;
        }());
    }
} // TEST_SUITE

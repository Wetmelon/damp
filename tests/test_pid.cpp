// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/encoder/unwrap.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

// A mode stores only its own terms: the integral's and the derivative's members take no space where the tick does not compute them.
static_assert(sizeof(PController<float>) < sizeof(PIController<float>) && sizeof(PController<float>) < sizeof(PDController<float>));
static_assert(sizeof(PIController<float>) < sizeof(PIDController<float>) && sizeof(PDController<float>) < sizeof(PIDController<float>));

/**
 * @file test_pid.cpp
 * @brief Runtime tests for PIDController: the tick at T_s and at a measured dt, track(u, r, y)
 *        handover, gains and limits at run time, back-calculation, Law<kRes, T>.
 */

namespace {

/// The runtime's gains @p g at @p Ts with the limits @p lim: design::pid of gains you have, every option it takes.
template<typename T>
constexpr design::PIDResult<T> deployed(const design::PIDGains<T>& g, damp::type_identity_t<T> Ts, const detail::PIDLimits<T>& lim = {}) {
    return design::pid(
        design::Parallel<T>{.Kp = g.Kp, .Ki = g.Ki, .Kd = g.Kd},
        Ts,
        design::DerivativeFilter<T>{.Tf = g.Tf},
        design::SetpointWeights<T>{.b = g.b, .c = g.c},
        design::IntegralLimits<1, T>{.lower = {lim.integral.lower(0)}, .upper = {lim.integral.upper(0)}},
        design::AntiWindup<T>{.tracking_time = g.tracking_time},
        design::ActuatorLimits<1, T>{.lower = {lim.actuator.lower(0)}, .upper = {lim.actuator.upper(0)}}
    );
}

} // namespace

TEST_SUITE("PID handover") {
    TEST_CASE("PI: track then step returns u, clamped into the actuator limits") {
        constexpr float     Ts = 0.01f;
        PIController<float> pi{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 1.0f, .Kd = 0.0f}, Ts, {.actuator = {.lower = -5.0f, .upper = 5.0f}})};

        pi.track(2.5f, 1.0f, 0.0f);
        CHECK(pi.last_command() == 2.5f); // recorded as the command applied
        CHECK(pi.step(1.0f, 0.0f) == doctest::Approx(2.5f));

        pi.track(100.0f, 1.0f, 0.0f);
        CHECK(pi.step(1.0f, 0.0f) == doctest::Approx(5.0f));

        pi.track(-100.0f, 1.0f, 0.0f);
        CHECK(pi.step(1.0f, 0.0f) == doctest::Approx(-5.0f));
        //! The preload is toward u clamped: the integral did not wind up to −100.
        CHECK(pi.i_term() == doctest::Approx(-5.0f - 1.0f));
    }

    TEST_CASE("PI: tracking for a while, then stepping, is bumpless") {
        constexpr float     Ts = 0.01f;
        PIController<float> pi{deployed(design::PIDGains{.Kp = 2.0f, .Ki = 5.0f, .Kd = 0.0f}, Ts)};

        for (int i = 0; i < 20; ++i) {
            (void)pi.step(1.0f, 0.5f);
        }
        REQUIRE(pi.i_term() != doctest::Approx(0.0f));

        const float u_track = 3.7f;
        for (int i = 0; i < 10; ++i) {
            pi.track(u_track, 1.0f, 0.5f);
        }
        CHECK(pi.step(1.0f, 0.5f) == doctest::Approx(u_track).epsilon(1e-5f));
    }

    TEST_CASE("PID: bumpless transfer with active derivative term") {
        constexpr float      Ts = 0.01f;
        PIDController<float> pid{deployed(design::PIDGains{.Kp = 1.5f, .Ki = 3.0f, .Kd = 0.05f}, Ts)};

        for (int i = 0; i < 20; ++i) {
            const float y = 0.5f + (0.01f * static_cast<float>(i));
            (void)pid.step(1.0f, y);
        }

        const float u_track = -1.2f;
        for (int i = 0; i < 20; ++i) {
            pid.track(u_track, 1.0f, 0.7f);
        }
        CHECK(pid.step(1.0f, 0.7f) == doctest::Approx(u_track).epsilon(1e-5f));
    }

    TEST_CASE("PID: bumpless with a filtered derivative still decaying at hand-off, at T_s and at a measured dt") {
        constexpr double Ts = 0.01;
        auto             gains = design::PIDGains{.Kp = 1.5, .Ki = 3.0, .Kd = 0.05};
        gains.Tf = 0.05; // d_a = Tf/(Ts+Tf) ≈ 0.83: D carries over into the first step
        PIDController<double> pid{deployed(gains, Ts)};
        PIDController<double> measured{deployed(gains, Ts)};

        double y = 0.0;
        for (int i = 0; i < 20; ++i) {
            y = 0.5 + (0.02 * static_cast<double>(i)); // moving y keeps D nonzero
            pid.track(-1.2, 1.0, y);
            measured.track(-1.2, 1.0, y, Ts);
        }
        REQUIRE(pid.d_term() != doctest::Approx(0.0));

        // Same (r, y) as the last track: the first step emits u_track.
        CHECK(pid.step(1.0, y) == doctest::Approx(-1.2).epsilon(1e-12));
        CHECK(measured.step(1.0, y, Ts) == doctest::Approx(-1.2).epsilon(1e-12));
    }

    TEST_CASE_TEMPLATE("track(u, r, y) then step(r, y) returns u with b ≠ 1 and r ≠ y", T, float, double) {
        //! The old track(u, y) preloaded as if r = y: the first step added Kp·(b·r − y) − Kp·(b − 1)·y
        //! to u, 1.15 here, so the handover was exact only where b·r = y.
        const T                    Ts = static_cast<T>(0.01);
        const design::PIDGains<T>  g{.Kp = T{2}, .Ki = T{8}, .Kd = static_cast<T>(0.05), .b = static_cast<T>(0.3), .c = T{0}, .Tf = static_cast<T>(0.02)};
        const design::PIDResult<T> res = deployed(g, Ts, {.actuator = {.lower = T{-10}, .upper = T{10}}});
        PIDController<T>           pid{res};
        PIController<T>            pi{deployed(design::PIDGains<T>{.Kp = T{2}, .Ki = T{8}, .b = static_cast<T>(0.3)}, Ts)};
        const T                    r = T{2};
        const T                    u = static_cast<T>(1.75);
        T                          y = T{0};
        for (int k = 0; k < 30; ++k) {
            y = static_cast<T>(0.5) + (static_cast<T>(0.01) * static_cast<T>(k));
            (void)pid.step(r, y);
            (void)pi.step(r, y);
        }
        pid.track(u, r, y);
        pi.track(u, r, y);
        const T scale = damp::abs(g.Kp * ((g.b * r) - y)) + damp::abs(pid.i_term()) + damp::abs(pid.d_term());
        CHECK(within_ulps(pid.step(r, y), u, T{8}, scale));
        CHECK(within_ulps(pi.step(r, y), u, T{8}, scale));

        //! At a measured dt the same: exact for a next tick of the same dt.
        PIDController<T> measured{res};
        const T          dt = static_cast<T>(0.013);
        (void)measured.step(r, T{0}, dt);
        measured.track(u, r, y, dt);
        CHECK(within_ulps(measured.step(r, y, dt), u, T{8}, scale));
    }

    TEST_CASE("PD: P + filtered D; track has nothing to preload and keeps the derivative current") {
        constexpr double Ts = 0.01;
        auto             gains = design::PIDGains{.Kp = 2.0, .Ki = 0.0, .Kd = 0.1};
        gains.Tf = 0.02;
        PDController<double> pd{deployed(gains, Ts)};
        const double         d_a = 0.02 / (Ts + 0.02);
        const double         d_b = 0.1 / (Ts + 0.02);

        CHECK(pd.step(1.0, 0.0) == doctest::Approx(2.0)); // first tick: no derivative kick
        const double u = pd.step(1.0, 0.1);               // y moved 0.1: D = d_b·(−0.1)
        CHECK(u == doctest::Approx((2.0 * 0.9) - (d_b * 0.1)));

        //! The old Tracking mode held u_track until enable(); now the step after a track is the
        //! law's own command, its derivative decayed through the track at the same y.
        pd.track(-3.0, 1.0, 0.1);
        CHECK(pd.last_command() == -3.0);
        CHECK(pd.step(1.0, 0.1) == doctest::Approx((2.0 * 0.9) - (d_a * d_a * d_b * 0.1)));

        //! A first track seeds the derivative memory: no kick on the step after it.
        PDController<double> fresh{deployed(gains, Ts)};
        fresh.track(0.0, 1.0, 0.4);
        CHECK(fresh.step(1.0, 0.4) == doctest::Approx(2.0 * 0.6));
    }

    TEST_CASE("PD: a handover leaves nothing behind on any store, ::Dense with its unused I included") {
        static constexpr auto   kPD = design::pid(design::Parallel{.Kp = 1.0, .Kd = 0.05}, 0.01, design::DerivativeFilter{.Tf = 0.03});
        Law<kPD, double>        law;
        Law<kPD, double>::Dense dense{kPD};
        law.track(5.0, 0.0, 0.0);
        dense.track(5.0, 0.0, 0.0);
        CHECK(dense.step(0.0, 0.0) == law.step(0.0, 0.0)); // 5 for good, with no Kᵢ to unwind it
        CHECK(dense.step(0.0, 0.0) == 0.0);
    }

    TEST_CASE("PID: the track preload respects the integral limits") {
        constexpr float      Ts = 0.01f;
        PIDController<float> pid{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 1.0f, .Kd = 0.0f}, Ts, {.integral = {.lower = -2.0f, .upper = 2.0f}})};

        pid.track(100.0f, 0.0f, 0.0f);
        CHECK(pid.i_term() == doctest::Approx(2.0f));

        pid.track(-100.0f, 0.0f, 0.0f);
        CHECK(pid.i_term() == doctest::Approx(-2.0f));
    }

    TEST_CASE("P: track has nothing to preload and records u; the next step is the plain law") {
        PController<float> p{deployed(design::PIDGains{.Kp = 2.0f}, 0.01f, {.actuator = {.lower = -10.0f, .upper = 10.0f}})};

        p.track(4.2f, 0.0f, 0.0f);
        CHECK(p.last_command() == 4.2f);
        CHECK(p.step(1.0f, 0.0f) == doctest::Approx(2.0f));
        CHECK(p.step(100.0f, 0.0f) == doctest::Approx(10.0f));
    }

    TEST_CASE("reset clears the integral, the derivative and the last command, and keeps gains and limits") {
        constexpr float      Ts = 0.01f;
        PIDController<float> pid{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 1.0f, .Kd = 0.1f}, Ts, {.actuator = {.lower = -1.0f, .upper = 1.0f}})};
        for (int k = 0; k < 5; ++k) {
            (void)pid.step(1.0f, 0.1f * static_cast<float>(k));
        }
        pid.reset();
        CHECK(pid.i_term() == 0.0f);
        CHECK(pid.d_term() == 0.0f);
        CHECK(pid.last_command() == 0.0f);
        CHECK(pid.gains().Kd == 0.1f);
        CHECK(pid.actuator_limits().upper[0] == 1.0f);
        CHECK(pid.step(0.5f, 0.0f) == doctest::Approx(0.5f + (Ts * 0.5f))); // no derivative kick after reset
    }

    TEST_CASE("back_calculate and track compose: track, then step, then saturate") {
        constexpr float     Ts = 0.01f;
        PIController<float> pi{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 1.0f, .tracking_time = 0.5f}, Ts, {.actuator = {.lower = -1.0f, .upper = 1.0f}})};

        pi.track(0.5f, 2.0f, 0.0f);
        CHECK(pi.step(2.0f, 0.0f) == doctest::Approx(0.5f).epsilon(1e-5f));

        for (int i = 0; i < 50; ++i) {
            (void)pi.step(5.0f, 0.0f);
        }
        CHECK(pi.step(5.0f, 0.0f) == doctest::Approx(1.0f));
    }
} // TEST_SUITE

TEST_SUITE("PID tick") {
    TEST_CASE("step(r, y, dt): a dt that is not positive holds the state and returns the last command") {
        PIDController<double> pid{deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01)};
        const double          u1 = pid.step(1.0, 0.0, 0.01);
        const double          integ = pid.i_term();

        const double u0 = pid.step(1.0, 0.0, 0.0);
        CHECK(pid.i_term() == doctest::Approx(integ));
        CHECK(u0 == u1);
        // Integral state is the term (already includes Ki history)
        CHECK(u0 == doctest::Approx((2.0 * 1.0) + integ));

        (void)pid.step(1.0, 0.0, -0.5);
        CHECK(pid.i_term() == doctest::Approx(integ));

        PIController<float> pi{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 1.0f, .Kd = 0.0f}, 0.01f)};
        (void)pi.step(1.0f, 0.0f, 0.01f);
        const float pinteg = pi.i_term();
        (void)pi.step(1.0f, 0.0f, 0.0f);
        CHECK(pi.i_term() == doctest::Approx(pinteg));
    }

    TEST_CASE("step(r, y, dt): back_calculate after a held tick is a no-op; a NaN dt holds") {
        // Kp = 1, Ki = 10, |u| ≤ 1, T_t = 0.1: a negative measured period used to charge
        // back_calculate with Ki·Ts < 0, winding the integral further into the limit.
        PIController<double> pid{deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 10.0, .tracking_time = 0.1}, 0.01, {.actuator = {.lower = -1.0, .upper = 1.0}})};
        for (int k = 0; k < 5; ++k) {
            (void)pid.step(0.5, 0.0, 0.01);
        }
        const double integ = pid.i_term();
        (void)pid.step(0.5, 0.0, -0.01);
        pid.back_calculate(pid.last_command() - 0.5);
        CHECK(pid.i_term() == integ);

        const double nan = runtime_nan();
        const double u = pid.step(0.5, 0.0, nan);
        CHECK(damp::isfinite(u)); // by the bits: std::isfinite may fold to true under -ffinite-math-only
        CHECK(damp::isfinite(pid.i_term()));
        CHECK(damp::isfinite(pid.d_term()));
        CHECK(damp::isfinite(pid.step(0.5, 0.0, 0.01)));
    }

    TEST_CASE_TEMPLATE("step(r, y, dt) at dt = T_s matches step(r, y) to a few ulps over a run", T, float, double) {
        //! The fixed tick reads coefficients computed at set_gains; the measured one computes them
        //! from 1/(dt + T_f): the same numbers up to the rounding of that reciprocal.
        const T                   Ts = static_cast<T>(0.01);
        const design::PIDGains<T> g{.Kp = T{2}, .Ki = T{5}, .Kd = static_cast<T>(0.1), .tracking_time = static_cast<T>(0.4), .c = T{0}, .Tf = static_cast<T>(0.05)};
        const auto                res = deployed(g, Ts, {.actuator = {.lower = T{-10}, .upper = T{10}}, .integral = {.lower = T{-100}, .upper = T{100}}});
        PIDController<T>          fixed{res};
        PIDController<T>          measured{res};
        int                       clamped = 0;
        for (int k = 0; k < 200; ++k) {
            const T r = (k < 100) ? T{8} : T{-8};
            const T y = static_cast<T>(0.01) * static_cast<T>(k % 37);
            const T ud = fixed.step(r, y);
            const T uc = measured.step(r, y, Ts);
            clamped += (damp::abs(ud) >= T{10}) ? 1 : 0;
            CHECK(within_ulps(ud, uc, T{64}, damp::abs(fixed.i_term()) + damp::abs(fixed.d_term()) + T{1}));
        }
        CHECK(clamped > 0);
    }

    TEST_CASE("PID first tick has no derivative kick; Tf attenuates the derivative") {
        constexpr double Ts = 0.01;

        PIDController<double> d{deployed(design::PIDGains{.Kp = 0.0, .Ki = 0.0, .Kd = 1.0}, Ts)};
        CHECK(d.step(0.0, 1.0) == doctest::Approx(0.0));    // seeded: no kick
        CHECK(d.step(0.0, 2.0) == doctest::Approx(-100.0)); // Kd*(-1)/Ts

        auto step = [&](double Tf) {
            PIDController<double> c{
                deployed(design::PIDGains{.Kd = 1.0, .Tf = Tf}, Ts)
            };
            (void)c.step(0.0, 0.0);
            return c.step(0.0, 1.0);
        };
        CHECK(std::abs(step(0.1)) < std::abs(step(0.0)));
    }

    TEST_CASE("a design carries the gains, the limits and T_s; the runtime scales Ki by T_s") {
        constexpr double Ts = 0.01;
        const auto       disc = deployed(design::PIDGains{.Kp = 1.0, .Ki = 20.0}, Ts, {.actuator = {.lower = -1.0, .upper = 1.0}, .integral = {.lower = -0.5, .upper = 0.5}});

        CHECK(disc.success);
        CHECK(disc.gains.Kp == 1.0);
        CHECK(disc.gains.Ki == 20.0); // continuous: the runtime takes Ki·Ts
        CHECK(disc.limits.integral.lower(0) == doctest::Approx(-0.5));
        CHECK(disc.limits.integral.upper(0) == doctest::Approx(0.5));
        CHECK(disc.Ts == doctest::Approx(Ts));
        PIController<double> pi{disc};
        (void)pi.step(1.0, 0.9);
        CHECK(pi.i_term() == doctest::Approx(20.0 * Ts * 0.1));
        CHECK(pi.sample_time() == Ts);
    }

    TEST_CASE("a design keeps default unbounded limits for constinit") {
        constexpr double Ts = 0.01;
        constexpr auto   disc = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts);
        constexpr double lim = std::numeric_limits<double>::max();
        static_assert(disc.limits.integral.lower(0) == -lim);
        static_assert(disc.limits.actuator.upper(0) == lim);
        // Full design→deploy path is a constant expression.
        constexpr auto ctrl = PIController<float>{design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts).as<float>()};
        static_assert(ctrl.gains().Kp == 4.0f);
        static_assert(ctrl.gains().Ki == 8.0f); // was the discrete Ki·Ts: gains() returns the continuous gains
        static_assert(ctrl.sample_time() == 0.01f);
    }

    TEST_CASE("PIDGains designated initializers deduce T, and a design deploys as static constinit") {
        constexpr double                     Ts = 0.01;
        static constinit PIController<float> pi = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}).as<float>();
        static_assert(std::is_same_v<decltype(design::PIDGains{.Kp = 4.0}), design::PIDGains<double>>);
        constexpr design::PIDGains gains{.Kp = 4.0, .Ki = 8.0};
        static_assert(gains.Kd == 0.0 && gains.b == 1.0 && gains.c == 1.0 && gains.Tf == 0.0 && gains.tracking_time == 0.0);
        static_assert(detail::PIDLimits<double>{}.integral.upper(0) == std::numeric_limits<double>::max());
        CHECK(pi.actuator_limits().lower[0] == -12.0f);
        CHECK(pi.actuator_limits().upper[0] == 12.0f);
        CHECK(pi.step(100.0f, 0.0f) == doctest::Approx(12.0f));
    }

    TEST_CASE("PID aliases deduce the scalar and take their mode from the alias") {
        constexpr double              Ts = 0.01;
        constexpr auto                gains = deployed(design::PIDGains{.Kp = 4.0, .Ki = 8.0, .Kd = 0.0}, Ts);
        static constinit PIController pi = gains.as<float>(); // scalar deduced, mode from the alias
        static_assert(std::is_same_v<decltype(pi), PIDController<float, PIDMode::PI>>);
        static_assert(std::is_same_v<decltype(PIDController{gains}), PIDController<double, PIDMode::PID>>);
        static_assert(std::is_same_v<decltype(PController{gains}), PIDController<double, PIDMode::P>>);
        static_assert(std::is_same_v<decltype(PDController{gains.as<float>()}), PIDController<float, PIDMode::PD>>);
        //! One runtime written once: the aliases name its modes.
        static_assert(std::is_same_v<PIController<float>, PIDController<float, PIDMode::PI>>);
        CHECK(pi.gains().Kp == 4.0f);
    }

    TEST_CASE("cross-precision converting ctor copies gains, limits and live state") {
        constexpr double      Ts = 0.01;
        PIDController<double> d{deployed(design::PIDGains{.Kp = 1.5, .Ki = 2.0, .Kd = 0.3}, Ts, {.actuator = {.lower = -2.0, .upper = 2.0}})};
        d.track(0.4, 1.0, 0.2);
        (void)d.step(1.0, 0.25);

        PIDController<float> f(d);
        CHECK(f.valid());
        CHECK(f.gains().Kp == doctest::Approx(static_cast<float>(d.gains().Kp)));
        CHECK(f.gains().Ki == doctest::Approx(static_cast<float>(d.gains().Ki)));
        CHECK(f.gains().Kd == doctest::Approx(static_cast<float>(d.gains().Kd)));
        CHECK(f.actuator_limits().upper[0] == 2.0f);
        CHECK(f.sample_time() == doctest::Approx(0.01f));
        CHECK(f.i_term() == doctest::Approx(static_cast<float>(d.i_term())));
        CHECK(f.d_term() == doctest::Approx(static_cast<float>(d.d_term())));
        CHECK(f.last_command() == doctest::Approx(static_cast<float>(d.last_command())));
        CHECK(f.step(1.0f, 0.25f) == doctest::Approx(static_cast<float>(d.step(1.0, 0.25))).epsilon(1e-5));
    }

    TEST_CASE("angle input: r′ = y + wrap_pi(r − y) on an unwrapped y takes the short way across ±π") {
        constexpr double       Ts = 0.01;
        constexpr double       turn = 2.0 * damp::numbers::pi_v<double>;
        constexpr double       rate = 0.01; // [rad/tick] sensor slope (1 rad/s)
        constexpr double       lead = 0.05; // [rad] reference ahead of the sensor
        const auto             res = deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1, .c = 0.0, .Tf = 0.02}, Ts);
        const double           d_b = res.gains.Kd / (Ts + res.gains.Tf);
        PIDController<double>  pid{res};
        PIDController<double>  wrapped_y{res}; // fed the sensor angle itself
        PhaseUnwrapper<double> unwrap;

        double d_max = 0.0;
        double wrapped_d_max = 0.0;
        for (int k = 0; k < 40; ++k) {
            const double theta = wrap_pi(3.0 + (rate * static_cast<double>(k))); // sensor wraps +π → −π at k = 15
            const double r = wrap_pi(theta + lead);                              // reference wraps first, at k = 10
            const double y = turn * unwrap.update(theta / turn).value();
            const double u = pid.step(y + wrap_pi(r - y), y);
            CHECK(u - pid.i_term() - pid.d_term() == doctest::Approx(res.gains.Kp * lead)); // P on the short-way error
            d_max = damp::max(d_max, damp::abs(pid.d_term()));

            (void)wrapped_y.step(theta + wrap_pi(r - theta), theta);
            wrapped_d_max = damp::max(wrapped_d_max, damp::abs(wrapped_y.d_term()));
        }
        CHECK(pid.i_term() == doctest::Approx(40.0 * res.gains.Ki * Ts * lead)); // I took +lead every tick
        CHECK(d_max <= doctest::Approx(res.gains.Kd * rate / Ts));               // D ≤ Kd·ẏ: no 2π step
        CHECK(wrapped_d_max == doctest::Approx(d_b * turn).epsilon(0.01));       // a wrapped y steps D by d_b·2π
    }
} // TEST_SUITE

TEST_SUITE("PID gains and limits at run time") {
    TEST_CASE("get-modify-set: a new Kp, Ki or Kd takes effect at the next tick") {
        constexpr double      Ts = 0.01;
        const auto            res = deployed(design::PIDGains{.Kp = 1.0, .Ki = 4.0, .Kd = 0.05, .Tf = 0.02}, Ts);
        PIDController<double> law{res};
        double                y = 0.0;
        for (int k = 0; k < 50; ++k) {
            y = 0.01 * static_cast<double>(k);
            (void)law.step(1.0, y);
        }

        //! Kp: the next command moves by ΔKp·(b·r − y), nothing else.
        PIDController<double> kp = law;
        auto                  g = kp.gains();
        g.Kp = 2.5;
        REQUIRE(kp.set_gains(g));
        CHECK(kp.gains().Kp == 2.5);
        const double          u_kp = kp.step(1.0, y);
        PIDController<double> same = law;
        const double          u_same = same.step(1.0, y);
        CHECK(u_kp - u_same == doctest::Approx(1.5 * (1.0 - y)).epsilon(1e-12));

        //! Kd: the next derivative takes the new gain on Δ(c·r − y).
        PIDController<double> kd = law;
        g = kd.gains();
        g.Kd = 0.1;
        REQUIRE(kd.set_gains(g));
        PIDController<double> kd_ref = law;
        (void)kd.step(1.0, y + 0.01);
        (void)kd_ref.step(1.0, y + 0.01);
        CHECK(kd.d_term() - kd_ref.d_term() == doctest::Approx((0.05 / (Ts + 0.02)) * -0.01).epsilon(1e-9));
    }

    TEST_CASE("a new Ki does not bump the command: the integral is held as the I term") {
        constexpr double     Ts = 0.01;
        PIController<double> pi{deployed(design::PIDGains{.Kp = 0.0, .Ki = 10.0, .Kd = 0.0}, Ts)};
        for (int k = 0; k < 50; ++k) {
            (void)pi.step(1.0, 0.0); // e = 1 each tick
        }
        const double I_before = pi.i_term();
        REQUIRE(I_before != doctest::Approx(0.0));
        const double u_before = pi.step(0.0, 0.0); // e = 0: u = I (Kp = 0)
        auto         g = pi.gains();
        g.Ki *= 2.0;
        REQUIRE(pi.set_gains(g));
        const double u_after = pi.step(0.0, 0.0);
        CHECK(pi.i_term() == I_before);
        CHECK(u_after == u_before);
        CHECK(u_after == I_before);
        //! It changes the rate: the next error integrates at the new Ki.
        (void)pi.step(1.0, 0.0);
        CHECK(pi.i_term() - I_before == doctest::Approx(20.0 * Ts).epsilon(1e-9));
    }

    TEST_CASE("set_limits moves the rails at the next tick and pulls the integral into its new limits") {
        PIController<float> pi{deployed(design::PIDGains{.Kp = 1.0f, .Ki = 10.0f, .Kd = 0.0f}, 0.01f)};
        for (int k = 0; k < 100; ++k) {
            (void)pi.step(1.0f, 0.5f);
        }
        REQUIRE(pi.i_term() > 2.0f);
        REQUIRE(pi.set_limits(design::ActuatorLimits{.lower = -1.0f, .upper = 1.0f}, design::IntegralLimits{.lower = -0.75f, .upper = 0.75f}));
        CHECK(pi.i_term() == 0.75f); // at once
        CHECK(pi.step(1.0f, 0.5f) == 1.0f);
        CHECK(pi.actuator_limits().lower[0] == -1.0f);
    }

    TEST_CASE("set_gains refuses a negative Tf, a negative tracking time and a gain the mode does not compute, and changes nothing") {
        constexpr double     Ts = 0.01;
        PIController<double> pi{deployed(design::PIDGains{.Kp = 1.0, .Ki = 2.0, .tracking_time = 0.5}, Ts)};
        (void)pi.step(1.0, 0.0);
        const auto   before = pi.gains();
        const double I = pi.i_term();

        auto neg_tf = before;
        neg_tf.Tf = -0.001;
        CHECK_FALSE(pi.set_gains(neg_tf));
        auto neg_tt = before;
        neg_tt.tracking_time = -0.1;
        CHECK_FALSE(pi.set_gains(neg_tt));
        auto with_d = before;
        with_d.Kd = 0.1; // a PI cannot realize the D term
        CHECK_FALSE(pi.set_gains(with_d));
        CHECK(pi.gains().Kp == before.Kp);
        CHECK(pi.gains().Ki == before.Ki);
        CHECK(pi.gains().Tf == before.Tf);
        CHECK(pi.gains().tracking_time == before.tracking_time);
        CHECK(pi.i_term() == I);

        PDController<double> pd{deployed(design::PIDGains{.Kp = 1.0, .Ki = 0.0, .Kd = 0.1}, Ts)};
        CHECK_FALSE(pd.set_gains(design::PIDGains{.Kp = 1.0, .Ki = 0.5, .Kd = 0.1})); // a PD cannot realize the I term
        CHECK(pd.gains().Ki == 0.0);

        auto inverted = pi.actuator_limits();
        inverted = {.lower = 1.0, .upper = -1.0};
        CHECK_FALSE(pi.set_limits(inverted));
        CHECK(pi.actuator_limits().lower[0] == -std::numeric_limits<double>::max());
    }

    TEST_CASE_TEMPLATE("set_gains(res) installs a redesign, such as a relay test's, and keeps the integral and the limits", T, float, double) {
        const T    Ts = static_cast<T>(0.02);
        const auto relay = [&](T Ku, T Tu, T period) { return design::pid(design::Ultimate{.Ku = Ku, .Tu = Tu}, period, design::LoopShape{.phase_margin = T{45}}); };
        const auto first = design::pid(design::Ultimate{.Ku = T{4}, .Tu = T{2}}, Ts, design::LoopShape{.phase_margin = T{45}}, design::ActuatorLimits<1, T>{.lower = {T{-5}}, .upper = {T{5}}});
        REQUIRE(first.success);
        PIDController<T> pid{first};
        (void)pid.step(T{1}, T{0});
        const T I = pid.i_term();

        const auto second = relay(T{8}, T{1}, Ts);
        REQUIRE(second.success);
        REQUIRE(pid.set_gains(second));
        CHECK(pid.gains().Kp == second.gains.Kp);
        CHECK(pid.gains().Kd == second.gains.Kd);
        CHECK(pid.i_term() == I);                      // the command does not jump
        CHECK(pid.actuator_limits().upper[0] == T{5}); // the law's limits stay

        const auto other_scalar = design::pid(design::Ultimate{.Ku = 6.0, .Tu = 1.5}, 0.02, design::LoopShape{.phase_margin = 45.0});
        REQUIRE(pid.set_gains(other_scalar));
        CHECK(pid.gains().Kp == static_cast<T>(other_scalar.gains.Kp));

        const auto before = pid.gains();
        CHECK_FALSE(pid.set_gains(relay(T{8}, T{1}, T{2} * Ts))); // another period
        CHECK_FALSE(pid.set_gains(relay(T{-8}, T{1}, Ts)));       // a failed design
        CHECK(pid.gains().Kp == before.Kp);
        CHECK(pid.gains().Ki == before.Ki);

        PIDController<T> fresh; // starts from the design, with its period and its limits
        REQUIRE(fresh.set_gains(first));
        CHECK(fresh.valid());
        CHECK(fresh.sample_time() == Ts);
        CHECK(fresh.actuator_limits().upper[0] == T{5});

        // About a point, the redesign's point goes in with its gains.
        const auto   at = [&](T u_op, T y_op) { return design::pid(design::FOPDT{.K = T{2}, .L = T{1}, .tau = T{5}}, Ts, design::SIMC{}, design::OperatingPoint<0, 1, 1, T>{.x = {}, .u = {u_op}, .y = {y_op}}); };
        PIController about{at(T{1}, T{5})};
        REQUIRE(about.set_gains(at(T{2}, T{7})));
        CHECK(about.operating_point().u(0) == T{2});
        CHECK(about.operating_point().y(0) == T{7});
    }

    TEST_CASE("a default-constructed law ticks at a measured dt with gains and limits set at run time") {
        //! A hand-written C PID's shape: no design, no T_s.
        PIController<float> pi;
        REQUIRE(pi.set_gains({.Kp = 2.0f, .Ki = 10.0f}));
        REQUIRE(pi.set_limits(design::ActuatorLimits{.lower = -1.0f, .upper = 1.0f}));
        CHECK(pi.sample_time() == 0.0f);
        CHECK(pi.step(0.25f, 0.0f, 0.01f) == doctest::Approx(0.5f + 0.025f));
        CHECK(pi.step(5.0f, 0.0f, 0.01f) == 1.0f);
        //! Its step(r, y) has no period: the integral holds.
        const float I = pi.i_term();
        (void)pi.step(0.1f, 0.0f);
        CHECK(pi.i_term() == I);
    }
} // TEST_SUITE

/// What happens to the integral at a limit, with no anti-windup parameter set: it holds.
TEST_SUITE("PID limits") {
    constexpr double kTs = 0.01;

    TEST_CASE_TEMPLATE("an output limit alone keeps the integral from winding up", T, float, double) {
        //! With Kbc = 0 the integral ran on behind the clamp: Kp 1, Ki 10, ±1, ten seconds on the
        //! rail left I = 500 and the output stayed on the rail for 99.6 s after the error reversed.
        PIController<T> pi{damp::as<T>(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 10.0}, kTs, {.actuator = {.lower = -1.0, .upper = 1.0}}))};
        for (int k = 0; k < 1000; ++k) {
            CHECK(pi.step(T{5}, T{0}) == T{1});
        }
        CHECK(pi.i_term() == T{0});           // P alone is past the limit: nothing of I is needed
        CHECK(pi.step(T{0.5}, T{0}) < T{1});  // off the rail on the first tick the error allows it
        CHECK(pi.step(T{-5}, T{0}) == T{-1}); // and onto the other
        CHECK(pi.i_term() >= T{0});           // without the integral having gone the wrong way
    }

    TEST_CASE_TEMPLATE("the integral stops where the output meets the limit", T, float, double) {
        PIController<T> pi{damp::as<T>(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 10.0}, kTs, {.actuator = {.lower = -1.0, .upper = 1.0}}))};
        T               u{0};
        for (int k = 0; k < 200; ++k) {
            u = pi.step(T{0.5}, T{0}); // P = 0.5, I ramps 0.05 a tick towards 0.5
        }
        CHECK(u == T{1});
        CHECK(damp::abs(pi.i_term() - T{0.5}) <= T{8} * eps<T>());
        //! A step of the P term through the limit does not reset what the integral holds.
        (void)pi.step(T{3}, T{0});
        CHECK(damp::abs(pi.i_term() - T{0.5}) <= T{8} * eps<T>());
        //! Nor does the integral limit stop applying.
        auto lim = pi.integral_limits();
        lim = {.lower = T{-0.25}, .upper = T{0.25}};
        REQUIRE(pi.set_limits(lim));
        (void)pi.step(static_cast<T>(0.1), T{0});
        CHECK(pi.i_term() == T{0.25});
    }

    TEST_CASE_TEMPLATE("an actuator limit alone is the law clamped outside and told with back_calculate", T, float, double) {
        //! The oracle of the LQ limits: one tick, whichever stage clamps.
        const auto       gains = design::PIDGains<double>{.Kp = 2.0, .Ki = 8.0, .Kd = 0.02, .c = 0.0, .Tf = 0.005};
        const auto       bounded_res = damp::as<T>(deployed(gains, kTs, {.actuator = {.lower = -1.0, .upper = 1.0}}));
        PIDController<T> bounded{bounded_res};
        PIDController<T> outside{damp::as<T>(deployed(gains, kTs))};
        PIDController<T> measured{bounded_res};
        T                ya{0};
        T                yb{0};
        T                yc{0};
        int              saturated = 0;
        for (int k = 0; k < 600; ++k) {
            const T r = (k < 300) ? T{1} : T{-0.5};
            const T ua = bounded.step(r, ya);
            const T ub = damp::clamp(outside.step(r, yb), T{-1}, T{1});
            outside.back_calculate(ub);
            const T uc = measured.step(r, yc, static_cast<T>(kTs));
            saturated += (damp::abs(ua) >= T{1}) ? 1 : 0;
            CHECK(damp::abs(ua - ub) <= T{64} * eps<T>());
            CHECK(damp::abs(ua - uc) <= T{64} * eps<T>());
            ya += static_cast<T>(kTs) * (ua - (T{0.5} * ya)); // a lag with a gain of 2: r = 1 needs u = 0.5
            yb += static_cast<T>(kTs) * (ub - (T{0.5} * yb));
            yc += static_cast<T>(kTs) * (uc - (T{0.5} * yc));
        }
        CHECK(saturated > 10);
        CHECK(static_cast<double>(ya) == doctest::Approx(-0.5).epsilon(0.02));
    }

    TEST_CASE("back-calculation takes at most the whole excess: a tracking time under T_s does not diverge") {
        //! ΔI = Ki·Ts·(u − u_unsat)/Kbc with Kbc = Ki·Ts/10 (T_t = Ts/10) overshot the unsaturated
        //! value tenfold: the integral changed sign and grew ninefold each tick, to ±3.4e38.
        PIController<float> pi{deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 10.0, .tracking_time = 0.001}, kTs, {.actuator = {.lower = -1.0, .upper = 1.0}}).as<float>()};
        for (int k = 0; k < 200; ++k) {
            CHECK(pi.step(5.0F, 0.0F) == 1.0F);
            CHECK(damp::abs(pi.i_term()) <= 5.0F); // I tracks the limit less P: −4, each tick
        }
    }

    TEST_CASE("back_calculate takes back the last increment with T_t = 0, bleeds with T_t > 0") {
        PIDController<double> pid{deployed(design::PIDGains{.Kp = 1.0, .Ki = 1.0, .Kd = 0.0}, kTs)};
        (void)pid.step(1.0, 0.0);
        CHECK(pid.i_term() == doctest::Approx(0.01));
        pid.back_calculate(0.5); // T_t = 0: the clamp cut 0.51 off, more than the tick added
        CHECK(pid.i_term() == 0.0);
        pid.back_calculate(0.5); // nothing left of that tick to give back
        CHECK(pid.i_term() == 0.0);

        PIDController<double> pid2{deployed(design::PIDGains{.Kp = 1.0, .Ki = 1.0, .tracking_time = 0.5}, kTs)};
        (void)pid2.step(1.0, 0.0);
        const double before = pid2.i_term();
        pid2.back_calculate(0.5); // u_sat below the last command → integral down
        CHECK(pid2.i_term() < before);
    }

    TEST_CASE_TEMPLATE("back_calculate(u_sat, u_ff) is ΔI = min(h/T_t, 1)·(u_sat − (u + u_ff)), h the tick's period", T, float, double) {
        // A PI plus feedforward, clamped downstream, at T_s and at a measured dt.
        const T                    Ts = static_cast<T>(0.01);
        const design::PIDResult<T> res = deployed(design::PIDGains<T>{.Kp = T{2}, .Ki = T{20}, .tracking_time = static_cast<T>(0.1)}, Ts);
        PIController<T>            law{res};
        PIController<T>            measured{res};
        const T                    u_ff = static_cast<T>(0.3);
        const T                    u_lim = T{1};
        const T                    dt = static_cast<T>(0.004);
        T                          y = T{0};
        int                        clamped = 0;
        for (int k = 0; k < 200; ++k) {
            const T r = (k < 100) ? T{2} : T{-2};
            const T u = law.step(r, y);
            const T u_sat = damp::clamp(u + u_ff, -u_lim, u_lim);
            const T um = measured.step(r, y, dt);
            const T um_sat = damp::clamp(um + u_ff, -u_lim, u_lim);
            if (u_sat != u + u_ff) {
                ++clamped;
                const T I = law.i_term();
                law.back_calculate(u_sat, u_ff);
                CHECK(within_ulps(law.i_term() - I, (Ts / static_cast<T>(0.1)) * (u_sat - (u + u_ff)), T{8}, u_lim));
            }
            if (um_sat != um + u_ff) {
                const T I = measured.i_term();
                measured.back_calculate(um_sat, u_ff);
                CHECK(within_ulps(measured.i_term() - I, (dt / static_cast<T>(0.1)) * (um_sat - (um + u_ff)), T{8}, u_lim));
            }
            y += Ts * (u_sat - y); // first-order plant
        }
        CHECK(clamped > 0);
    }

    TEST_CASE_TEMPLATE("tracking_time reproduces the old Kbc on a saturating run: T_t = Kbc/Ki", T, float, double) {
        //! The old PI integrated I += Ki·Ts·e and unwound min(Ki·Ts/Kbc, 1)·(u − u_unsat): the same
        //! numbers, to rounding, as min(Ts/T_t, 1) with T_t = Kbc/Ki.
        const T Ts = static_cast<T>(0.01);
        const T Kp = T{2};
        const T Ki = T{25};
        const T Kbc = static_cast<T>(1.5);
        struct {
            T Ki_d, Kp, Kbc, I{0};
            T tick(T r, T y) {
                I += Ki_d * (r - y);
                const T u_unsat = (Kp * (r - y)) + I;
                const T u = damp::clamp(u_unsat, T{-1}, T{1});
                if (u != u_unsat) {
                    I += damp::min(Ki_d / Kbc, T{1}) * (u - u_unsat);
                }
                return u;
            }
        } old{Ki * Ts, Kp, Kbc};
        PIController<T> pi{deployed(design::PIDGains<T>{.Kp = Kp, .Ki = Ki, .tracking_time = Kbc / Ki}, Ts, {.actuator = {.lower = T{-1}, .upper = T{1}}})};
        T               y = T{0};
        int             clamped = 0;
        for (int k = 0; k < 400; ++k) {
            const T r = (k % 200 < 100) ? T{3} : T{-3};
            const T u_old = old.tick(r, y);
            const T u = pi.step(r, y);
            clamped += (damp::abs(u) >= T{1}) ? 1 : 0;
            CHECK(within_ulps(u, u_old, T{64}, damp::abs(old.I) + T{1}));
            CHECK(within_ulps(pi.i_term(), old.I, T{64}, T{1}));
            y += Ts * (u - y);
        }
        CHECK(clamped > 50);
    }

    TEST_CASE("a runtime built at run time from a result it refuses is invalid and sends 0, in every mode") {
        // They trapped (__builtin_trap, a fault on the target) where every other law is invalid.
        const Bounds<1>           inverted{.lower = 1.0, .upper = -1.0};
        design::PIDResult<double> g{.gains = {.Kp = 1.0}, .limits = {.actuator = inverted}, .Ts = 0.01};
        design::detail::set_status(g, design::DesignStatus::ok); // hand-built: design::pid would refuse it
        PIDController<double> pid{g};
        PIController<double>  pi{g};
        PDController<double>  pd{g};
        PController<double>   p{g};
        auto                  with_i = deployed(design::PIDGains{.Kp = 1.0, .Ki = 0.1, .Kd = 0.0}, 0.01);
        PDController<double>  pd_of_pi{with_i};                                            // a PD cannot realize I
        PController<double>   failed{deployed(design::PIDGains<double>{.Kp = 1.0}, -1.0)}; // a failed design
        auto                  no_ts = deployed(design::PIDGains{.Kp = 1.0, .Ki = 0.0, .Kd = 0.0}, 0.01);
        no_ts.Ts = 0.0;
        PController<double> zero_ts{no_ts}; // no period to tick at
        CHECK_FALSE(pid.valid());
        CHECK_FALSE(pi.valid());
        CHECK_FALSE(pd.valid());
        CHECK_FALSE(p.valid());
        CHECK_FALSE(pd_of_pi.valid());
        CHECK_FALSE(failed.valid());
        CHECK_FALSE(zero_ts.valid());
        CHECK(pid.step(1.0, 0.0) == 0.0);
        CHECK(pi.step(1.0, 0.0) == 0.0);
        CHECK(pd.step(1.0, 0.0) == 0.0);
        CHECK(p.step(1.0, 0.0) == 0.0);
        CHECK(pid.step(1.0, 0.0, 0.01) == 0.0);
        CHECK(failed.step(1.0, 0.0) == 0.0);
        CHECK(PController<double>{deployed(design::PIDGains{.Kp = 1.0, .Ki = 0.0, .Kd = 0.0}, 0.01)}.valid());
        PIDController<double> hand_built; // no design and no gains: not valid until set_gains takes some (#256)
        CHECK_FALSE(hand_built.valid());
        REQUIRE(hand_built.set_gains({.Kp = 1.0}));
        CHECK(hand_built.valid());
    }

    TEST_CASE("a limit that is not a box is refused, as the LQ and MPC designs refuse it") {
        const double nan = runtime_nan();
        const auto   g = design::PIDGains<double>{.Kp = 1.0, .Ki = 1.0};
        CHECK(deployed(g, kTs, {.actuator = {.lower = 1.0, .upper = -1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(deployed(g, kTs, {.actuator = {.lower = nan, .upper = 1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(deployed(g, kTs, {.integral = {.lower = 0.5, .upper = -0.5}}).status == design::DesignStatus::invalid_parameter);
        CHECK(deployed(g, kTs, {.actuator = {.lower = 0.0, .upper = 0.0}}).success); // pinned, not refused
    }

    TEST_CASE("design::pid refuses a negative Tf, a negative tracking time and non-finite gains") {
        // Tf = −0.75·Ts gave a derivative pole of −3; Tf = −Ts divided by zero.
        constexpr double Ts = 0.01;
        const auto       neg_tf = deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 2.0, .Kd = 0.1, .Tf = -0.75 * Ts}, Ts);
        CHECK_FALSE(neg_tf.success);
        CHECK(neg_tf.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 2.0, .Kd = 0.1, .Tf = -Ts}, Ts).success);
        const double nan = runtime_nan();
        const double inf = runtime_inf();
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = nan, .Ki = 2.0}, Ts).success);
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = inf}, Ts).success);
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 2.0, .Kd = 0.1, .Tf = nan}, Ts).success);
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 2.0, .b = inf}, Ts).success);
        static_assert(!damp::detail::pid_gains_in_domain(1.0, 2.0, 0.1, -0.001, 0.0, 1.0, 1.0));
        static_assert(damp::detail::pid_gains_in_domain(1.0, 2.0, 0.1, 0.0, 0.0, 1.0, 1.0));

        // T_t < 0 would push the integral further into the limit; it replaces the old Kbc against Ki's sign.
        constexpr auto bad = deployed(design::PIDGains{.Kp = 1.0, .Ki = 2.0, .tracking_time = -1.0}, 0.01);
        static_assert(!bad.success);
        CHECK(bad.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(deployed(design::PIDGains<double>{.Kp = 1.0, .Ki = 2.0, .tracking_time = inf}, Ts).success);
        // A Kp < 0 law, a Ki < 0 one and Ki = 0 all take a positive tracking time.
        static_assert(deployed(design::PIDGains{.Kp = -1.0, .Ki = 2.0, .tracking_time = 0.5}, 0.01).success);
        static_assert(deployed(design::PIDGains{.Kp = 1.0, .Ki = -2.0, .tracking_time = 0.5}, 0.01).success);
        static_assert(deployed(design::PIDGains{.Kp = 1.0, .Ki = 0.0, .tracking_time = 0.5}, 0.01).success);
        static constinit PIController<double> ok{deployed(design::PIDGains{.Kp = -1.0, .Ki = 2.0, .tracking_time = 0.5}, 0.01)};
        CHECK(ok.gains().tracking_time == 0.5);
    }
}

namespace {
inline constexpr auto kPI = deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.0}, 0.01, {.actuator = {.lower = -1.0, .upper = 1.0}});
inline constexpr auto kPID = deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1, .Tf = 0.02}, 0.01);
inline constexpr auto kPD = deployed(design::PIDGains{.Kp = 2.0, .Ki = 0.0, .Kd = 0.1}, 0.01);
inline constexpr auto kP = deployed(design::PIDGains{.Kp = 2.0, .Ki = 0.0, .Kd = 0.0}, 0.01);
inline constexpr auto kFailed = deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.0}, -1.0);
// A PID with an unfiltered derivative, b = c = 1 and T_t = 0, its output limited: the asm prototype's.
inline constexpr auto kUnfiltered = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
// An I-PD (b = c = 0) with a filter and a tracking time.
inline constexpr auto kIpd = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01, design::DerivativeFilter{.Tf = 0.02}, design::SetpointWeights{.b = 0.0, .c = 0.0}, design::IntegralLimits{.lower = -2.0, .upper = 2.0}, design::AntiWindup{.tracking_time = 0.4}, design::ActuatorLimits{.lower = {-1.5}, .upper = {1.5}});
// An I law: K_p = 0.
inline constexpr auto kIonly = design::pid(design::Parallel{.Kp = 0.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
const auto            kAtStart = deployed(design::PIDGains{.Kp = 2.0, .Ki = 5.0, .Kd = 0.0}, 0.01); // initialized at start-up

/** @brief A law whose gains set_gains changes at run time. */
template<typename L>
concept Retunable = requires(L& l, const design::PIDGains<float>& g) { l.set_gains(g); };

/** @brief The mode of the PIDController a law runs as, whatever its gains' storage. */
template<typename T, PIDMode M, typename G>
constexpr PIDMode mode_of(const PIDController<T, M, G>*) {
    return M;
}

struct Axis {
    Law<kPI, float>::Tunable law; // a struct member's type, named by its design
    float                    offset{0.0f};
};
} // namespace

TEST_SUITE("PID Law") {
    TEST_CASE("Law<kRes, float>::Tunable deploys a constexpr design in the narrowest mode its gains need, its gains members") {
        //! The structure is the design's: K_d = 0 is a PI, Kᵢ = 0 a PD, both a P, and the Law is
        //! the runtime of that mode with its gains members. ::Dense is the full PID, which any PID
        //! design fits; a design made at start-up has no structure, so its Law is the full PID too.
        static_assert(mode_of(static_cast<Law<kPI, float>::Tunable*>(nullptr)) == PIDMode::PI);
        static_assert(mode_of(static_cast<Law<kPID, float>::Tunable*>(nullptr)) == PIDMode::PID);
        static_assert(mode_of(static_cast<Law<kPD, float>::Tunable*>(nullptr)) == PIDMode::PD);
        static_assert(mode_of(static_cast<Law<kP, float>::Tunable*>(nullptr)) == PIDMode::P);
        static_assert(std::is_same_v<Law<kPI, float>::Dense, PIDController<float>>);
        static_assert(std::is_same_v<Law<kP, float>::Dense, PIDController<float>>);
        static_assert(std::is_same_v<Law<kAtStart, float>::Dense, PIDController<float>>); // not constexpr: the full law
        //! Within its mode the structure is the design's too: kPI's b = 1 and T_t = 0 are no member,
        //! and of its limits only the ActuatorLimits it gives is held. What it holds past its Law
        //! is its four gains, K_p, Kᵢ, Kᵢ·T_s and T_s, and that box: Law's are the type's.
        static_assert(sizeof(Law<kPI, float>::Tunable) < sizeof(PIController<float>));
        static_assert(sizeof(Law<kPI, float>::Tunable) == sizeof(Law<kPI, float>) + (6 * sizeof(float)));
        static_assert(sizeof(Law<kPI, float>::Tunable) < sizeof(Law<kPI, float>::Dense)); // no derivative memory or gains
        static_assert(Retunable<Law<kPI, float>::Tunable> && Retunable<Law<kP, float>::Tunable>);
        //! A failed design does not compile wherever its Law is declared: the static_assert in the
        //! Law is constant_design_runs, which refuses it.
        static_assert(!detail::constant_design<kAtStart>);
        static_assert(!kFailed.success && kFailed.status == design::DesignStatus::invalid_sample_time);
        // static constinit Law<kFailed, float> refused; // ill-formed: design_refused::invalid_sample_time()
        // axis.law = kPI.as<float>(); // ill-formed: nothing is assigned to it, a retune is a set_gains (Law::operator=)

        static constinit Axis axis;
        PIController<float>   ref{kPI.as<float>()};
        for (int k = 0; k < 20; ++k) {
            const float u = axis.law.step(1.0f, 0.1f);
            const float v = ref.step(1.0f, 0.1f);
            CHECK(u == doctest::Approx(v).epsilon(1e-6)); // two inlined copies of the tick: a few ulps
        }
        CHECK(axis.law.gains().Ki == 5.0f);
        CHECK(axis.law.sample_time() == 0.01f);
        //! set_gains retunes it within its mode, and keeps the integral.
        const float held = axis.law.i_term();
        auto        g = axis.law.gains();
        g.Kp = 3.0f;
        g.Ki = 4.0f;
        REQUIRE(axis.law.set_gains(g));
        CHECK(axis.law.gains().Kp == 3.0f);
        CHECK(axis.law.i_term() == held);
        CHECK(axis.law.step(0.1f, 0.0f) == doctest::Approx((3.0f * 0.1f) + held + (4.0f * 0.01f * 0.1f)).epsilon(1e-6)); // inside the limits: the new gains at the next tick
        //! A gain outside the structure is refused, nothing changed: a PI's Law has no derivative.
        auto with_d = axis.law.gains();
        with_d.Kd = 0.1f;
        CHECK_FALSE(axis.law.set_gains(with_d));
        CHECK(axis.law.gains().Kd == 0.0f);
        CHECK(axis.law.gains().Kp == 3.0f);
        //! Its limits stay settable at run time.
        CHECK(axis.law.actuator_limits().upper[0] == 1.0f);
        auto lim = axis.law.actuator_limits();
        lim.upper = 0.5f;
        CHECK(axis.law.set_limits(lim));
        CHECK(axis.law.step(10.0f, 0.0f) == 0.5f);
        //! A retune that adds a term is the ::Dense, the full PID: built from the Law, its state carried over.
        Law<kPI, float>::Dense full{axis.law};
        CHECK(full.valid());
        CHECK(full.i_term() == axis.law.i_term());
        CHECK(full.actuator_limits().upper[0] == 0.5f);
        CHECK(full.set_gains(with_d));
        CHECK(full.gains().Kd == 0.1f);
        Law<kAtStart, float>::Dense start_up{kAtStart};
        CHECK(start_up.valid());
        CHECK(start_up.step(1.0f, 0.0f) == doctest::Approx(2.0f + 0.05f));
        CHECK(start_up.set_gains(with_d)); // the full PID: any structure
    }

    TEST_CASE("Law<kRes, float>: the same mode, its gains constants of the type, in flash") {
        static_assert(std::is_base_of_v<PIDController<float, PIDMode::PI, detail::ConstantGainSet<detail::law_named<kPI, float>(), float>>, Law<kPI, float>>);
        //! The gains are constants of the type: the Law stores none of them, so it is smaller than the
        //! runtime of its mode, and it has no set_gains.
        static_assert(sizeof(Law<kPI, float>) < sizeof(PIController<float>));
        static_assert(sizeof(Law<kPID, float>) < sizeof(PIDController<float>));
        static_assert(sizeof(Law<kP, float>) < sizeof(PController<float>));
        static_assert(!Retunable<Law<kPI, float>>);
        static_assert(Retunable<PIController<float>>);

        static constinit Law<kPI, float> law;
        PIController<float>              ref{kPI.as<float>()};
        for (int k = 0; k < 20; ++k) {
            const float u = law.step(1.0f, 0.1f);
            const float v = ref.step(1.0f, 0.1f);
            CHECK(u == doctest::Approx(v).epsilon(1e-6)); // folded constants may round differently from loaded gains: a few ulps
        }
        CHECK(law.gains().Kp == 2.0f);
        CHECK(law.gains().Ki == 5.0f);
        CHECK(law.sample_time() == 0.01f);
        //! Its limits are constants of the type, as its gains are: read, and not set.
        static_assert(ReadsLimits<Law<kPI, float>> && !HoldsLimits<Law<kPI, float>>);
        static_assert(HoldsLimits<Law<kPI, float>::Tunable> && HoldsLimits<Law<kPI, float>::Dense>);
        static_assert(SisoLaw<Law<kPI, float>, float>);
        CHECK(law.actuator_limits().upper[0] == 1.0f);
        CHECK(law.actuator_rate_limits().upper[0] == std::numeric_limits<float>::max()); // none given: unbounded
        CHECK(law.step(10.0f, 0.0f) == 1.0f);
        // law = kPI.as<float>(); // ill-formed: nothing replaces the type's gains (ConstantLaw::operator=)
        //! Its state carries over to ::Tunable's runtime and to the full one.
        const PIController<float> copied{law};
        CHECK(copied.i_term() == law.i_term());
        const Law<kPI, float>::Dense full{law};
        CHECK(full.i_term() == law.i_term());
        CHECK(full.gains().Kp == 2.0f);
    }

    TEST_CASE("Law<kRes, T>::Tunable holds only the terms its design gives: K_p = 0, T_f = 0, T_t = 0 and b, c at 1 or 0 are no member") {
        //! What the Law holds past its Law is the gains its structure keeps and its ActuatorLimits'
        //! box, in float: kUnfiltered's K_p, T_s, Kᵢ, Kᵢ·T_s, K_d and K_d/T_s; kIonly's T_s, Kᵢ and Kᵢ·T_s. kIpd holds
        //! every gain but b and c, so its Law is smaller than its ::Dense, and every one of them is
        //! smaller than the runtime of its mode: the limits and terms the design leaves out.
        static_assert(sizeof(Law<kUnfiltered, float>::Tunable) == sizeof(Law<kUnfiltered, float>) + (8 * sizeof(float)));
        static_assert(sizeof(Law<kIonly, float>::Tunable) == sizeof(Law<kIonly, float>) + (5 * sizeof(float)));
        static_assert(sizeof(Law<kUnfiltered, float>::Tunable) < sizeof(Law<kUnfiltered, float>::Dense));
        static_assert(sizeof(Law<kIpd, float>::Tunable) < sizeof(Law<kIpd, float>::Dense));
        static_assert(sizeof(Law<kIonly, float>::Tunable) < sizeof(PIController<float>));
        static_assert(Retunable<Law<kUnfiltered, float>::Tunable> && Retunable<Law<kIpd, float>::Tunable> && Retunable<Law<kIonly, float>::Tunable>);
    }

    TEST_CASE_TEMPLATE("Law<kRes, T>::Tunable's set_gains works within its structure and refuses a gain that leaves it, nothing changed; ::Dense takes any", T, float, double) {
        const auto refused = [](auto& law, const design::PIDGains<T>& g) {
            const auto held = law.gains();
            const bool taken = law.set_gains(g);
            const auto now = law.gains();
            const bool same = now.Kp == held.Kp && now.Ki == held.Ki && now.Kd == held.Kd && now.Tf == held.Tf && now.b == held.b && now.c == held.c
                           && now.tracking_time == held.tracking_time;
            return !taken && same;
        };
        //! An unfiltered PID at b = c = 1 and T_t = 0: K_p, Kᵢ and K_d retune; a filter, a weight or a tracking time is refused.
        typename Law<kUnfiltered, T>::Tunable raw;
        auto                                  g = raw.gains();
        CHECK(g.Tf == T{0});
        CHECK(g.b == T{1});
        CHECK(g.c == T{1});
        CHECK(g.tracking_time == T{0});
        g.Kp = T{3};
        g.Ki = T{20};
        g.Kd = static_cast<T>(0.02);
        REQUIRE(raw.set_gains(g));
        CHECK(raw.gains().Kp == T{3});
        CHECK(raw.gains().Kd == static_cast<T>(0.02));
        for (const auto& out : {design::PIDGains<T>{.Kp = T{3}, .Ki = T{20}, .Kd = static_cast<T>(0.02), .Tf = static_cast<T>(0.01)}, design::PIDGains<T>{.Kp = T{3}, .Ki = T{20}, .Kd = static_cast<T>(0.02), .b = static_cast<T>(0.5)}, design::PIDGains<T>{.Kp = T{3}, .Ki = T{20}, .Kd = static_cast<T>(0.02), .c = T{0}}, design::PIDGains<T>{.Kp = T{3}, .Ki = T{20}, .Kd = static_cast<T>(0.02), .tracking_time = static_cast<T>(0.1)}}) {
            CHECK(refused(raw, out));
        }
        //! The ::Dense, every term held, takes each of them; built from the Law, its state carried over.
        typename Law<kUnfiltered, T>::Dense full{raw};
        CHECK(full.set_gains(design::PIDGains<T>{.Kp = T{3}, .Ki = T{20}, .Kd = static_cast<T>(0.02), .tracking_time = T{1}, .b = static_cast<T>(0.5), .c = T{0}, .Tf = static_cast<T>(0.01)}));
        CHECK(full.gains().Tf == static_cast<T>(0.01));

        //! An I-PD with a filter and a tracking time: b and c stay 0, T_f and T_t retune, to 0 too.
        typename Law<kIpd, T>::Tunable ipd;
        auto                           h = ipd.gains();
        CHECK(h.b == T{0});
        CHECK(h.c == T{0});
        h.Tf = static_cast<T>(0.05);
        h.tracking_time = T{0};
        REQUIRE(ipd.set_gains(h));
        CHECK(ipd.gains().Tf == static_cast<T>(0.05));
        CHECK(ipd.gains().tracking_time == T{0});
        auto weighted = h;
        weighted.b = T{1};
        CHECK(refused(ipd, weighted));

        //! An I law: K_p stays 0.
        typename Law<kIonly, T>::Tunable integral_only;
        auto                             k = integral_only.gains();
        CHECK(k.Kp == T{0});
        k.Ki = T{7};
        REQUIRE(integral_only.set_gains(k));
        k.Kp = T{1};
        CHECK(refused(integral_only, k));
        CHECK(integral_only.gains().Ki == T{7});
    }

    TEST_CASE_TEMPLATE("Law<kRes, T>::Tunable on a structure, its Law and its ::Dense give the same commands through step, step(r, y, dt) and track", T, float, double) {
        //! The structure drops terms whose value is a 0 or a 1, so the three agree to a few ulps of the
        //! command, carried on by the integral; the reference steps so the derivative and the clamps act.
        const auto run = [](auto& law, int k) {
            const T r = (k % 50 < 25) ? T{1} : static_cast<T>(-0.5);
            const T y = static_cast<T>(0.3 * damp::sin(0.07 * k));
            if (k % 40 == 39) {
                law.track(static_cast<T>(0.2), r, y);
                return law.last_command();
            }
            return (k % 3 == 0) ? law.step(r, y, static_cast<T>(0.0013)) : law.step(r, y);
        };
        const auto worst_of = [&](auto& law, auto& constant, auto& dense) {
            double worst = 0.0;
            for (int k = 0; k < 400; ++k) {
                const T      a = run(law, k);
                const T      b = run(constant, k);
                const T      c = run(dense, k);
                const double scale = 1.0 + damp::abs(static_cast<double>(c));
                worst = damp::max(worst, damp::max(damp::abs(static_cast<double>(a) - static_cast<double>(c)) / scale, damp::abs(static_cast<double>(b) - static_cast<double>(c)) / scale));
            }
            return worst;
        };
        const double tol = 1024.0 * static_cast<double>(eps<T>());
        {
            typename Law<kUnfiltered, T>::Tunable law;
            Law<kUnfiltered, T>                   constant;
            typename Law<kUnfiltered, T>::Dense   dense{kUnfiltered};
            CHECK(worst_of(law, constant, dense) <= tol);
        }
        {
            typename Law<kIpd, T>::Tunable law;
            Law<kIpd, T>                   constant;
            typename Law<kIpd, T>::Dense   dense{kIpd};
            CHECK(worst_of(law, constant, dense) <= tol);
        }
        {
            typename Law<kIonly, T>::Tunable law;
            Law<kIonly, T>                   constant;
            typename Law<kIonly, T>::Dense   dense{kIonly};
            CHECK(worst_of(law, constant, dense) <= tol);
        }
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <type_traits>
#include <utility>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

/**
 * @brief Tests for Proportional-Resonant controller (pr.hpp)
 *
 * Validates PR design, discretization, and harmonic tracking.
 */

namespace {

/** @brief sin and cos of ω·k·Ts in double, one rotation per tick. */
struct SineSource {
    double s{0.0};
    double c{1.0};
    double sin_step{};
    double cos_step{};

    SineSource(double w, double Ts) : sin_step(damp::sin(w * Ts)), cos_step(damp::cos(w * Ts)) {}

    /** @brief Advance one tick, pulled back onto the unit circle so the amplitude does not drift over millions of ticks. */
    void step() {
        const double sn = (s * cos_step) + (c * sin_step);
        const double cn = (c * cos_step) - (s * sin_step);
        const double pull = 1.5 - (0.5 * ((sn * sn) + (cn * cn)));
        s = sn * pull;
        c = cn * pull;
    }
};

/** @brief A steady-state response u ≈ gain·amp·sin(ωt + phase), and what the run did on the way. */
struct SineResponse {
    double gain{};
    double phase{};
    double peak{};       ///< Largest |u| of the whole run, the settling included
    bool   finite{true}; ///< No output was NaN or ±Inf
};

/**
 * @brief Steady-state response of @p ctrl to amp·sin(ω·k·Ts)
 *
 * Runs settle + fit ticks and fits u ≈ a·sin + b·cos over the last fit by least squares, in
 * double, so the fit needs no whole number of periods.
 */
template<typename T>
SineResponse sine_response(PRController<T>& ctrl, double w, double Ts, double amp, size_t settle, size_t fit) {
    SineSource   src(w, Ts);
    SineResponse out{};
    double       ss = 0.0;
    double       sc = 0.0;
    double       cc = 0.0;
    double       us = 0.0;
    double       uc = 0.0;
    for (size_t k = 0; k < settle + fit; ++k) {
        const T u = ctrl.step(static_cast<T>(amp * src.s));
        out.finite = out.finite && damp::isfinite(u);
        out.peak = damp::max(out.peak, damp::abs(static_cast<double>(u)));
        if (k >= settle) {
            ss += src.s * src.s;
            sc += src.s * src.c;
            cc += src.c * src.c;
            us += static_cast<double>(u) * src.s;
            uc += static_cast<double>(u) * src.c;
        }
        src.step();
    }
    const double det = (ss * cc) - (sc * sc);
    const double a = ((us * cc) - (uc * sc)) / det;
    const double b = ((uc * ss) - (us * sc)) / det;
    out.gain = damp::hypot(a, b) / amp;
    out.phase = damp::atan2(b, a);
    return out;
}

/**
 * @brief R(jω) of the pre-warped Tustin design, in closed form
 *
 * With t = tan(ωTs/2), β = tan(ω₀Ts/2) and α = ω_c·Ts/2: R = 2·Kᵢ·α·jt / (β² − t² + 2α·jt),
 * which is Kᵢ at ω = ω₀.
 */
std::complex<double> pr_resonant_response(double Ki, double w0, double wc, double Ts, double w) {
    const double t = std::tan(w * Ts / 2.0);
    const double beta = std::tan(w0 * Ts / 2.0);
    const double alpha = wc * Ts / 2.0;
    return std::complex<double>{0.0, 2.0 * Ki * alpha * t} / std::complex<double>{(beta * beta) - (t * t), 2.0 * alpha * t};
}

/**
 * @brief What a resonator in T holds of its design, relative to the response (in rad for a phase)
 *
 * ω₀ is placed to a few ulps and the peak is ω_c wide, so an ulp of ω₀ moves the response at ω₀
 * by ε·Q, Q = ω₀/(2ω_c). The roundoff of one tick, ε of the state, adds up over the 2/c₂ ticks the
 * resonator remembers, c₂ = 2ω_c·Ts: ε/√c₂. @p rate is ω_c, or the decay rate of the loop the
 * resonator is closed in.
 */
template<typename T>
double resonator_tol(double w0, double rate, double Ts) {
    return static_cast<double>(eps<T>()) * ((8.0 * (1.0 + (w0 / (2.0 * rate)))) + (4.0 / damp::sqrt(2.0 * rate * Ts)));
}

/** @brief Ticks after which a transient decaying at @p rate [rad/s] is ε^1.25 of its start: 20 time constants in float, 45 in double. */
template<typename T>
size_t settle_ticks(double rate, double Ts) {
    return static_cast<size_t>(damp::ceil(-1.25 * damp::log(static_cast<double>(eps<T>())) / (rate * Ts)));
}

} // namespace

TEST_SUITE("PR Controller") {
    TEST_CASE("PR design result") {
        constexpr double wc = 10.0;
        constexpr double Ts = 1.0 / 10000.0; // 10 kHz

        constexpr auto result = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = wc}, Ts);
        static_assert(result.success);
        static_assert(result.gains.Kp == 1.0);
        static_assert(result.gains.Ki == 100.0);
        CHECK(result.gains.frequency == 50.0);
        CHECK(result.gains.bandwidth == doctest::Approx(wc));
    }

    TEST_CASE("PR rejects invalid parameters") {
        static_assert(!design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 0.0, .bandwidth = 10.0}, 1e-4).success);   // frequency <= 0
        static_assert(!design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = -1.0}, 1e-4).success);  // bandwidth < 0
        static_assert(!design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, -1e-4).success); // Ts < 0
        static_assert(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 0.0}, 1e-4).success);    // ideal PR
        // Ts = 0 was a continuous design for analysis; now the design is deployed at a Ts, and to_continuous_state_space()/to_continuous_transfer_function() are the continuous law.
        static_assert(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0).status == design::DesignStatus::invalid_sample_time);

        PRController<double> bad(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 0.0, .bandwidth = 10.0}, 1e-4));
        CHECK_FALSE(bad.valid());
        CHECK(bad.step(1.0) == 0.0);
    }

    TEST_CASE("Ideal PR (wc=0) has non-zero resonant term") {
        constexpr double w0 = 2.0 * std::numbers::pi * 50.0;
        constexpr double Ts = 1.0 / 10000.0;
        constexpr auto   r = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 0.0}, Ts);
        static_assert(r.success);

        // Continuous ideal law: num = {Kp, Ki, Kp*w0²}, den = {1, 0, w0²}
        auto tf = r.to_continuous_transfer_function();
        CHECK(tf.num[0] == doctest::Approx(1.0));
        CHECK(tf.num[1] == doctest::Approx(200.0));
        CHECK(tf.num[2] == doctest::Approx(1.0 * w0 * w0));
        CHECK(tf.den[1] == doctest::Approx(0.0));

        auto ss = r.to_continuous_state_space();
        CHECK(ss.C(0, 1) == doctest::Approx(200.0)); // Ki, not 2*Ki*wc=0
        CHECK(ss.A(1, 1) == doctest::Approx(0.0));   // no damping

        // Runtime: first sample of ideal resonator is non-zero (not pure-P).
        PRController<double> ctrl(r);
        CHECK(ctrl.valid());
        double u = ctrl.step(1.0);
        // Pure-P would give u = Kp * 1 = 1; ideal resonator adds a b0 contribution.
        CHECK(damp::abs(u - 1.0) > 1e-6);
        CHECK(damp::isfinite(u));
    }

    TEST_CASE("PR controller tracks sinusoidal reference") {
        // PR at 50 Hz should achieve zero steady-state error for 50 Hz sine
        double w0 = 2.0 * std::numbers::pi * 50.0;
        double wc = 10.0;
        double Ts = 1.0 / 10000.0;

        auto                 result = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = wc}, Ts);
        PRController<double> ctrl(result);

        // Simulate: reference = sin(w0*t), plant = unit gain (identity)
        double y = 0.0;
        double error_sum = 0.0;
        size_t n_steps = 20000; // 2 seconds at 10 kHz

        for (size_t k = 0; k < n_steps; ++k) {
            double t = static_cast<double>(k) * Ts;
            double ref = std::sin(w0 * t);
            double error = ref - y;
            double u = ctrl.step(error);
            y = u; // Unit gain plant

            // Track error in last 0.5 seconds (settled)
            if (k > 15000) {
                error_sum += std::abs(error);
            }
        }

        double avg_error = error_sum / 5000.0;
        // Should have very small tracking error at steady state
        CHECK(avg_error < 0.05);
        CHECK(ctrl.last_command() == y); // the last command, the plant's output
    }

    TEST_CASE("PR controller type conversion") {
        constexpr auto      result = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001);
        PRController<float> ctrl(result.as<float>());
        CHECK(ctrl.gains().Kp == doctest::Approx(1.0f));
        CHECK(ctrl.gains().frequency == doctest::Approx(50.0f));
    }

    TEST_CASE("PR controller reset") {
        auto                 result = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001);
        PRController<double> ctrl(result);

        // Run some steps
        (void)ctrl.step(1.0);
        (void)ctrl.step(0.5);
        (void)ctrl.step(0.3);

        ctrl.reset();
        // After reset, output should be just Kp * error (no resonant history)
        double u = ctrl.step(1.0);
        // First sample after reset: resonant contribution is b0_r * 1.0
        // The Kp contribution is 1.0
        CHECK(u != 0.0);
    }

    TEST_CASE("PR frequency update") {
        auto                 result = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001);
        PRController<double> ctrl(result);

        // Change to 60 Hz
        CHECK(ctrl.set_frequency(60.0));
        CHECK(ctrl.gains().frequency == 60.0);
    }

    TEST_CASE("PR control(r,y) matches control(error)") {
        auto                 result = design::pr({.Kp = 2.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001);
        PRController<double> a(result);
        PRController<double> b(result);
        for (int k = 0; k < 50; ++k) {
            double r = std::sin(0.1 * k);
            double y = 0.3 * r;
            CHECK(a.step(r, y) == doctest::Approx(b.step(r - y)));
        }
    }

    TEST_CASE("PR converting ctor preserves tracking_time and state") {
        PRController<double> d(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001, design::AntiWindup{.tracking_time = 5.0}));
        (void)d.step(0.7);
        (void)d.step(-0.2);

        PRController<float> f(d); // U -> T converting ctor
        CHECK(f.gains().tracking_time == doctest::Approx(5.0f));
        // Resonant delay line carried over.
        CHECK(f.resonant() == doctest::Approx(static_cast<float>(d.resonant())));
        // Coefficients carried over too: the next step matches within float precision.
        CHECK(static_cast<double>(f.step(0.1f)) == doctest::Approx(d.step(0.1)).epsilon(0.01));
    }

    TEST_CASE("PR back_calculate unwinds resonant state") {
        PRController<double> ctrl(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001, design::AntiWindup{.tracking_time = 2.0}));
        const double         u = ctrl.step(1.0);
        double               y_before = ctrl.resonant();

        // No clamp: the applied command is the law's own plus the feedforward -> unchanged.
        ctrl.back_calculate(u + 0.5, 0.5);
        CHECK(ctrl.resonant() == y_before);

        // Saturation: realizable command 2 below the requested one -> pull output down by Ts·2/tracking_time.
        ctrl.back_calculate(u - 2.0);
        CHECK(ctrl.resonant() == doctest::Approx(y_before - (0.0001 * 2.0 / 2.0)));

        // tracking_time == 0: the resonant section holds. It gives back what the tick added (from rest, its
        // whole output), up to the excess, and a second report of the clamp takes nothing more.
        PRController<double> nctrl(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001));
        const double         un = nctrl.step(1.0);
        REQUIRE(nctrl.resonant() > 0.0);
        nctrl.back_calculate(un - 2.0);
        CHECK(nctrl.resonant() == 0.0); // was unchanged: no back-calculation configured
        nctrl.back_calculate(un - 2.0);
        CHECK(nctrl.resonant() == 0.0);
    }

    TEST_CASE_TEMPLATE("ActuatorLimits: the resonant section holds against the clamp, as against one reported", T, float, double) {
        const double Ts = 1e-4;
        const double w0 = 2.0 * std::numbers::pi * 50.0;
        const auto   res = design::pr({.Kp = 0.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, Ts, design::ActuatorLimits{.lower = {-0.1}, .upper = {0.1}});
        REQUIRE(res.success);
        CHECK(res.limits.actuator.upper(0) == 0.1);
        PRController<T> inside{damp::as<T>(res)};
        const auto      open = design::pr({.Kp = 0.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, Ts);
        PRController<T> outside{damp::as<T>(open)};
        const T         lim = static_cast<T>(0.1);
        T               peak{0};
        for (int k = 0; k < 4000; ++k) { // 20 periods of an error at ω₀, whose gain there is Ki = 200
            const T e = static_cast<T>(std::sin(w0 * Ts * k));
            const T u = inside.step(e);
            const T sent = std::clamp(outside.step(e), -lim, lim);
            outside.back_calculate(sent);
            CHECK(damp::abs(u - sent) <= T{64} * eps<T>() * lim);
            peak = damp::max(peak, damp::abs(inside.resonant()));
        }
        CHECK(peak <= lim * static_cast<T>(1.001)); // was 200: the resonance wound up behind the clamp
    }

    TEST_CASE_TEMPLATE("a step that takes the proportional part past the limit holds the input there, at any tracking time", T, float, double) {
        // #736: the correction moved the resonator's increment too, so the resonator went on by as much again on the
        // next tick, and the input was at the other limit for 3 or 4 ticks.
        const double Ts = 1e-3;
        const auto   run = [&](auto pr, T sign) {
            const T a = static_cast<T>(std::exp(-10.0 * Ts)); // 10/(s + 10)
            T       y{0};
            T       lowest{1};
            T       peak{0};
            T       last{0};
            for (int k = 0; k < 4000; ++k) {
                const T r = sign * ((k >= 1000 && k < 3000) ? T{3} : static_cast<T>(0.3));
                const T u = pr.step(r - y);
                if (k >= 1000 && k < 3000) {
                    lowest = damp::min(lowest, sign * u);
                    peak = damp::max(peak, damp::abs(pr.resonant()));
                }
                last = u - (pr.gains().Kp * (r - y));
                y = (a * y) + ((T{1} - a) * u);
            }
            CHECK(lowest >= static_cast<T>(0.9));
            CHECK(peak <= pr.gains().Kp * T{3});          // no more than the proportional part asks past the limit
            CHECK(damp::abs(last) < static_cast<T>(0.3)); // what the clamp left in the resonators
        };
        const auto lim = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};
        for (const double tracking : {Ts, 2.0 * Ts, 10.0 * Ts, 50.0 * Ts}) {
            for (const double kp : {0.5, 2.0, 5.0}) {
                CAPTURE(tracking);
                CAPTURE(kp);
                const auto spec = design::PRSpec<double>{.Kp = kp, .Ki = 40.0, .frequency = 50.0, .bandwidth = 1.0};
                for (const T sign : {T{1}, T{-1}}) {
                    run(PRController{damp::as<T>(design::pr(spec, Ts, lim, design::AntiWindup{.tracking_time = tracking}))}, sign);
                    run(PRController{damp::as<T>(design::pr(spec, Ts, lim, design::AntiWindup{.tracking_time = tracking}, design::Harmonics{{1, 3, 5}}))}, sign);
                }
            }
        }
    }

    TEST_CASE_TEMPLATE("resonant limits set inside the sum bring it there and leave it there", T, float, double) {
        PRController<T> pr{damp::as<T>(design::pr({.Kp = 0.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4))};
        pr.track(T{1}, T{0});
        pr.track(T{1}, T{0}); // at rest at 1: no increment
        auto lim = pr.limits();
        lim.resonant = {.lower = static_cast<T>(-0.1), .upper = static_cast<T>(0.1)};
        CHECK(pr.set_limits(lim));
        for (int k = 0; k < 10; ++k) {
            CHECK(pr.step(T{0}) > static_cast<T>(0.09)); // cos ω₀t from 0.1: was at the lower limit on the first tick
        }
    }

    TEST_CASE("a tracking time under the sample period unwinds at most the whole excess") {
        // ΔR = (Ts/tracking_time)·excess overshot the realizable command past tracking_time < Ts and diverged past tracking_time < Ts/2.
        const double         Ts = 1e-4;
        const double         w0 = 2.0 * std::numbers::pi * 50.0;
        PRController<double> pr{design::pr({.Kp = 0.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, Ts, design::AntiWindup{.tracking_time = Ts / 4.0})};
        double               peak = 0.0;
        for (int k = 0; k < 4000; ++k) {
            const double u = pr.step(std::sin(w0 * Ts * k));
            pr.back_calculate(std::clamp(u, -0.1, 0.1));
            peak = std::max(peak, std::abs(pr.resonant()));
        }
        CHECK(damp::isfinite(peak));
        CHECK(peak < 1.0);
    }

    TEST_CASE_TEMPLATE("AntiWindup{.tracking_time} gives the commands the result's PRGains::tracking_time gives, and set_gains the same", T, float, double) {
        // The tracking time was a field of the positional gains, which the design copied into its
        // result. It is an option now, and the result and the runtime's gains carry it as before.
        const double Ts = 1e-4;
        const double w0 = 2.0 * std::numbers::pi * 50.0;
        const double tt = 2e-3;
        const auto   spec = design::PRSpec<double>{.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0};
        const auto   lim = design::ActuatorLimits{.lower = {-3.0}, .upper = {3.0}};
        const auto   one = design::pr(spec, Ts, lim, design::AntiWindup{.tracking_time = tt});
        const auto   bank = design::pr(spec, Ts, design::Harmonics{{1, 5, 7}}, design::AntiWindup{.tracking_time = tt}, lim);
        REQUIRE(one.success);
        REQUIRE(bank.success);
        CHECK(one.gains.tracking_time == tt);
        CHECK(bank.gains.tracking_time == tt);
        CHECK(design::pr(spec, Ts).gains.tracking_time == 0.0); // without one: the resonant terms hold

        auto edited = design::pr(spec, Ts, lim); // the old spelling's result: the tracking time in its gains
        edited.gains.tracking_time = tt;
        auto edited_bank = design::pr(spec, Ts, lim, design::Harmonics{{1, 5, 7}});
        edited_bank.gains.tracking_time = tt;

        PRController<T>    a{damp::as<T>(one)};
        PRController<T>    b{damp::as<T>(edited)};
        PRController<T>    c{damp::as<T>(design::pr(spec, Ts, lim))}; // retuned at run time
        PRController<T>    held{damp::as<T>(design::pr(spec, Ts, lim))};
        PRController<T, 3> bank_a{damp::as<T>(bank)};
        PRController<T, 3> bank_b{damp::as<T>(edited_bank)};
        auto               g = c.gains();
        g.tracking_time = static_cast<T>(tt);
        REQUIRE(c.set_gains(g));
        CHECK(c.gains().tracking_time == static_cast<T>(tt));

        const T scale{3}; // the limit: the commands are differences of resonant terms of that size
        bool    unwound = false;
        for (int k = 0; k < 600; ++k) {
            const T e = static_cast<T>((3.0 * std::sin(w0 * Ts * k)) + 0.5);
            const T ua = a.step(e);
            CHECK(within_ulps(ua, b.step(e), T{8}, scale));
            CHECK(within_ulps(ua, c.step(e), T{8}, scale));
            CHECK(within_ulps(bank_a.step(e), bank_b.step(e), T{64}, scale)); // three resonators carry their rounding over the run
            unwound = unwound || (damp::abs(ua - held.step(e)) > static_cast<T>(1e-3));
            if (k % 7 == 3) { // a clamp after the law too, the same report to each
                const T u_sat = static_cast<T>(0.8) * ua;
                const T u_ff = static_cast<T>(0.01);
                a.back_calculate(u_sat, u_ff);
                b.back_calculate(u_sat, u_ff);
                c.back_calculate(u_sat, u_ff);
                held.back_calculate(u_sat, u_ff);
                bank_a.back_calculate(u_sat, u_ff);
                bank_b.back_calculate(u_sat, u_ff);
            }
        }
        CHECK(unwound); // the clamps acted: back-calculation, not the hold, moved the resonators
    }

    TEST_CASE_TEMPLATE("AntiWindup{.limits} clamps the resonant terms' sum, as a PID's integral limits clamp its I term", T, float, double) {
        const double Ts = 1e-4;
        const double w0 = 2.0 * std::numbers::pi * 50.0;
        const auto   spec = design::PRSpec<double>{.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0};
        const auto   res = design::pr(spec, Ts, design::AntiWindup{.limits = {.lower = -0.5, .upper = 0.5}});
        REQUIRE(res.success);
        CHECK(res.limits.resonant.upper(0) == 0.5);
        CHECK(res.gains.tracking_time == 0.0);
        const T bound{static_cast<T>(0.5)};
        const T slack = T{64} * eps<T>() * bound;

        // An open loop: the error at ω₀ winds the resonators up toward Kᵢ = 200 of it, and the limits stop them.
        PRController<T>    pr{damp::as<T>(res)};
        PRController<T, 3> bank{damp::as<T>(design::pr(spec, Ts, design::Harmonics{{1, 5, 7}}, design::AntiWindup{.limits = {.lower = -0.5, .upper = 0.5}}))};
        REQUIRE(bank.valid());
        T peak{0};
        T bank_peak{0};
        for (int k = 0; k < 4000; ++k) {
            const double t = Ts * k;
            const T      e = static_cast<T>(std::sin(w0 * t));
            const T      u = pr.step(e);
            CHECK(damp::abs(u - ((static_cast<T>(0.5) * e) + pr.resonant())) <= slack * T{4}); // the command is Kp·e plus the clamped sum
            peak = damp::max(peak, damp::abs(pr.resonant()));
            static_cast<void>(bank.step(static_cast<T>(std::sin(w0 * t) + std::sin(5.0 * w0 * t))));
            bank_peak = damp::max(bank_peak, damp::abs(bank.resonant()));
        }
        CHECK(peak <= bound + slack);
        CHECK(peak >= bound - slack); // it reached the limit: Kᵢ·1 = 200 is far past it
        CHECK(bank_peak <= bound + slack);

        // set_limits clamps the sum at once; the limits read back, and a scalar conversion keeps them.
        auto lim = pr.limits();
        CHECK(lim.resonant.upper(0) == bound);
        lim.resonant = {.lower = static_cast<T>(-0.1), .upper = static_cast<T>(0.1)};
        REQUIRE(pr.set_limits(lim));
        CHECK(damp::abs(pr.resonant()) <= static_cast<T>(0.1) + slack);
        PRController<double> wide{pr};
        CHECK(wide.limits().resonant.upper(0) == static_cast<double>(static_cast<T>(0.1)));

        // A box without 0 is refused: a resonant term has no constant part.
        CHECK(design::pr(spec, Ts, design::AntiWindup{.limits = {.lower = 0.1, .upper = 1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pr(spec, Ts, design::AntiWindup{.limits = {.lower = 1.0, .upper = -1.0}}).status == design::DesignStatus::invalid_parameter);
        lim.resonant = {.lower = static_cast<T>(0.1), .upper = T{1}};
        CHECK_FALSE(pr.set_limits(lim));
        CHECK(pr.limits().resonant.upper(0) == static_cast<T>(0.1)); // nothing changed
        auto edited = res;
        edited.limits.resonant = {.lower = 0.1, .upper = 1.0};
        CHECK_FALSE(PRController<T>{damp::as<T>(edited)}.valid());

        // track: the resonant limits win over the input handed over, which leaves the command short of it.
        PRController<T> tracked{damp::as<T>(res)};
        tracked.track(static_cast<T>(1.5), static_cast<T>(0.2));
        CHECK(tracked.last_command() == static_cast<T>(1.5));
        CHECK(damp::abs(tracked.resonant() - bound) <= slack);

        // A back-calculation past the lower limit stops there too.
        PRController<T> unwinding{damp::as<T>(design::pr(spec, Ts, design::AntiWindup{.tracking_time = Ts, .limits = {.lower = -0.5, .upper = 0.5}}))};
        const T         u = unwinding.step(T{1});
        unwinding.back_calculate(u - T{10});
        CHECK(damp::abs(unwinding.resonant() + bound) <= slack);
    }

    TEST_CASE("a limit that is not a box is refused: by the design, and by a runtime built from an edited result") {
        const auto refused = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}});
        CHECK(refused.status == design::DesignStatus::invalid_parameter);
        auto res = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 0.0001);
        res.limits.actuator = {.lower = 1.0, .upper = -1.0};
        PRController<double> pr{res};
        CHECK_FALSE(pr.valid());
        CHECK(pr.step(1.0) == 0.0);
    }

    TEST_CASE("Ts is refused unless finite and positive, by the design and by a runtime built from an edited result") {
        // Ts = 0 was a continuous design, which the runtime refused: there is no Tustin map at Ts = 0.
        const double inf = runtime_inf();
        for (const double Ts : {0.0, -1e-4, inf, runtime_nan()}) {
            CAPTURE(Ts);
            const auto res = design::pr({.Kp = 2.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, Ts);
            CHECK(res.status == design::DesignStatus::invalid_sample_time);
            CHECK(res.gains.Kp == 0.0); // a refused design holds zero gains
            PRController<double> ctrl(res);
            CHECK_FALSE(ctrl.valid());
            CHECK(ctrl.step(1.0) == 0.0);
        }
        auto edited = design::pr({.Kp = 2.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, 1e-4);
        edited.Ts = 0.0;
        CHECK_FALSE(PRController<double>{edited}.valid());
    }

    TEST_CASE("PR refuses a resonance at or above Nyquist; set_frequency refuses one") {
        constexpr double Ts = 1e-4; // fs = 10 kHz, Nyquist 5 kHz
        const auto       above = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 6000.0, .bandwidth = 10.0}, Ts);
        CHECK_FALSE(above.success);
        CHECK(above.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 0.5 / Ts, .bandwidth = 10.0}, Ts).success);
        CHECK(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 4000.0, .bandwidth = 10.0}, Ts).success);

        PRController<double> ctrl(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, Ts));
        CHECK_FALSE(ctrl.set_frequency(6000.0));
        CHECK(ctrl.gains().frequency == 50.0);

        const double nan = runtime_nan();
        CHECK(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, nan).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, Ts, design::AntiWindup{.tracking_time = -1.0}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("PRResult to_continuous_transfer_function / to_continuous_state_space match the PR law at DC and resonance") {
        constexpr double w0 = 2.0 * std::numbers::pi * 50.0;
        constexpr double wc = 10.0;
        constexpr double Kp = 2.0;
        constexpr double Ki = 100.0;
        auto             tf = design::pr({.Kp = Kp, .Ki = Ki, .frequency = 50.0, .bandwidth = wc}, 1e-4).to_continuous_transfer_function(); // the continuous law, whatever Ts
        auto             ss = design::pr({.Kp = Kp, .Ki = Ki, .frequency = 50.0, .bandwidth = wc}, 1e-4).to_continuous_state_space();

        // DC gain (s=0): num[2]/den[2] = Kp*w0²/w0² = Kp
        CHECK(tf.num[2] / tf.den[2] == doctest::Approx(Kp));
        // Resonance (s = jw0), num(s) = num[0] s² + num[1] s + num[2]: |C(jw0)| = Kp + Ki
        const double nre = tf.num[2] - (tf.num[0] * w0 * w0);
        const double dre = tf.den[2] - (tf.den[0] * w0 * w0);
        const double nim = tf.num[1] * w0;
        const double dim = tf.den[1] * w0;
        CHECK(damp::sqrt(((nre * nre) + (nim * nim)) / ((dre * dre) + (dim * dim))) == doctest::Approx(Kp + Ki));
        // State-space D feedthrough is the proportional term.
        CHECK(ss.D(0, 0) == doctest::Approx(Kp));
        CHECK(ss.C(0, 1) == doctest::Approx(2.0 * Ki * wc));
    }

    TEST_CASE("PRResult to_state_space resonates on the 11th and 13th harmonics at 5 kHz") {
        // Frequency response C(zI − A)⁻¹B + D of a 2-state discrete model at f [Hz].
        const auto response = [](const StateSpace<2, 1, 1, double>& ss, double f) {
            const std::complex<double> z = std::polar(1.0, 2.0 * std::numbers::pi * f * ss.Ts);
            const std::complex<double> m00 = z - ss.A(0, 0);
            const std::complex<double> m01 = -ss.A(0, 1);
            const std::complex<double> m10 = -ss.A(1, 0);
            const std::complex<double> m11 = z - ss.A(1, 1);
            const std::complex<double> det = (m00 * m11) - (m01 * m10);
            const std::complex<double> x0 = ((m11 * ss.B(0, 0)) - (m01 * ss.B(1, 0))) / det;
            const std::complex<double> x1 = ((m00 * ss.B(1, 0)) - (m10 * ss.B(0, 0))) / det;
            return (ss.C(0, 0) * x0) + (ss.C(0, 1) * x1) + ss.D(0, 0);
        };

        constexpr double Ts = 1.0 / 5000.0;
        // One resonator at each harmonic, Kp = 0: the resonator alone, Ki/h at h·ω₀.
        constexpr auto eleventh = design::pr({.Kp = 0.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, Ts, design::Harmonics{{11}});
        constexpr auto thirteenth = design::pr({.Kp = 0.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 10.0}, Ts, design::Harmonics{{13}});
        static_assert(eleventh.success && thirteenth.success);

        for (const auto& [order, dss] : {std::pair{11.0, *select(eleventh.to_state_space(), 0, 0)}, std::pair{13.0, *select(thirteenth.to_state_space(), 0, 0)}}) {
            const double f0 = 50.0 * order; // 550 Hz, 650 Hz
            const double Ki = 100.0 / order;
            CAPTURE(f0);
            CHECK(dss.Ts == Ts);

            // Real and equal to the harmonic's Ki on its ω₀.
            const std::complex<double> h0 = response(dss, f0);
            CHECK(h0.real() == doctest::Approx(Ki).epsilon(1e-9));
            CHECK(std::abs(h0.imag()) < 1e-9 * Ki);

            // Peak of |H| over f0 ± 30 Hz on a 0.01 Hz grid sits on f0 (plain Tustin: 529.6 / 617 Hz).
            double f_peak = 0.0;
            double h_peak = 0.0;
            for (int k = -3000; k <= 3000; ++k) {
                const double f = f0 + (0.01 * static_cast<double>(k));
                const double h = std::abs(response(dss, f));
                if (h > h_peak) {
                    h_peak = h;
                    f_peak = f;
                }
            }
            CHECK(f_peak == doctest::Approx(f0).epsilon(1e-5));
        }
    }

    TEST_CASE("PRResult to_state_space matches PRController tick by tick") {
        constexpr double Ts = 1.0 / 5000.0;

        for (const double wc : {10.0, 0.0}) { // non-ideal and ideal PR
            CAPTURE(wc);
            const auto r = design::pr({.Kp = 1.5, .Ki = 80.0, .frequency = 550.0, .bandwidth = wc}, Ts);
            const auto dss = *select(r.to_state_space(), 0, 0);

            for (const bool impulse : {false, true}) {
                CAPTURE(impulse);
                PRController<double> ctrl(r);
                Matrix<2, 1, double> x = Matrix<2, 1, double>::zeros();
                for (int k = 0; k < 200; ++k) {
                    const double e = (impulse && k > 0) ? 0.0 : 1.0;
                    const double u_model = (dss.C * x)(0, 0) + (dss.D(0, 0) * e);
                    const double u_runtime = ctrl.step(e);
                    CHECK(u_model == doctest::Approx(u_runtime).epsilon(1e-9).scale(r.gains.Ki));
                    x = (dss.A * x) + (dss.B * Matrix<1, 1, double>{{e}});
                }
            }
        }
    }

    TEST_CASE("Multi-harmonic PR design") {
        constexpr double wc = 10.0;
        constexpr double Ts = 1.0 / 10000.0;
        constexpr auto   bank = design::pr({.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = wc}, Ts, design::Harmonics{{1, 3, 5, 7}});
        static_assert(bank.success && decltype(bank)::resonators == 4);
        CHECK(bank.harmonics[3] == 7);

        // First harmonic should have Kp and Ki_fund
        CHECK(bank.resonator(0).Kp == doctest::Approx(1.0));
        CHECK(bank.resonator(0).Ki == doctest::Approx(100.0));
        CHECK(bank.resonator(0).frequency == 50.0);

        // Third harmonic: Ki/3, at 150 Hz
        CHECK(bank.resonator(1).Kp == doctest::Approx(0.0));
        CHECK(bank.resonator(1).Ki == doctest::Approx(100.0 / 3.0));
        CHECK(bank.resonator(1).frequency == 150.0);

        // 7th harmonic
        CHECK(bank.resonator(3).frequency == 350.0);
    }

    TEST_CASE("PRController<float> holds the design's gain and phase from f0/fs = 5e-5 to 0.1") {
        // As Direct Form I sections in float, the first two ran to Inf and the third had 0.78 of the
        // design's gain at ω₀. Float only: the response is measured in double, which does not
        // resolve what a double resonator holds.
        struct Case {
            double f0;
            double fs;
            double wc;
        };
        for (const Case& c : {
                 Case{.f0 = 1.0, .fs = 20e3, .wc = 5.0},
                 Case{.f0 = 5.0, .fs = 100e3, .wc = 10.0},
                 Case{.f0 = 50.0, .fs = 100e3, .wc = 1.0},
                 Case{.f0 = 50.0, .fs = 10e3, .wc = 10.0},
                 Case{.f0 = 2000.0, .fs = 20e3, .wc = 5.0},
             }) {
            const auto res = design::pr<float>(
                {.Kp = 0.0f, .Ki = 100.0f, .frequency = static_cast<float>(c.f0), .bandwidth = static_cast<float>(c.wc)},
                static_cast<float>(1.0 / c.fs)
            );
            REQUIRE(res.success);
            // The design is the float numbers it holds: the oracle takes them as they are.
            const double w0 = 2.0 * std::numbers::pi * static_cast<double>(res.gains.frequency);
            const double wc = static_cast<double>(res.gains.bandwidth);
            const double Ts = static_cast<double>(res.Ts);
            const double tol = resonator_tol<float>(w0, wc, Ts);

            for (const double w : {w0, w0 - wc, w0 + wc, w0 / 10.0, w0 * 10.0}) {
                if (w * Ts > 0.9 * std::numbers::pi) {
                    continue; // a decade above 0.1·fs is past Nyquist
                }
                CAPTURE(c.f0);
                CAPTURE(c.fs);
                CAPTURE(w / w0);
                PRController<float>        ctrl(res);
                const size_t               two_periods = static_cast<size_t>(damp::ceil(4.0 * std::numbers::pi / (w * Ts)));
                const SineResponse         got = sine_response(ctrl, w, Ts, 1.0, settle_ticks<float>(wc, Ts), two_periods);
                const std::complex<double> want = pr_resonant_response(100.0, w0, wc, Ts, w);
                CHECK(got.finite);
                CHECK(damp::abs(got.gain - std::abs(want)) <= tol * std::abs(want));
                CHECK(damp::abs(got.phase - std::arg(want)) <= tol);
            }
        }
    }

    TEST_CASE("PRController<float> stays on the double result through the runs that used to diverge") {
        // A 0.01 sine at ω₀. As Direct Form I sections the float outputs reached Inf near tick 710000
        // (1 Hz at 20 kHz, ω_c = 5 rad/s) and near tick 430000 (5 Hz at 100 kHz, ω_c = 10 rad/s).
        struct Case {
            double f0;
            double fs;
            double wc;
            size_t ticks;
        };
        for (const Case& c : {
                 Case{.f0 = 1.0, .fs = 20e3, .wc = 5.0, .ticks = 1000000U},
                 Case{.f0 = 5.0, .fs = 100e3, .wc = 10.0, .ticks = 600000U},
             }) {
            CAPTURE(c.f0);
            const auto res = design::pr<float>(
                {.Kp = 1.0f, .Ki = 100.0f, .frequency = static_cast<float>(c.f0), .bandwidth = static_cast<float>(c.wc)},
                static_cast<float>(1.0 / c.fs)
            );
            REQUIRE(res.success);
            PRController<float>  ctrl(res);
            PRController<double> ref(res.as<double>()); // the same design: the float numbers, in double
            const double         w0 = 2.0 * std::numbers::pi * static_cast<double>(res.gains.frequency);
            const double         Ts = static_cast<double>(res.Ts);
            const double         tol = resonator_tol<float>(w0, static_cast<double>(res.gains.bandwidth), Ts);

            SineSource src(w0, Ts);
            bool       finite = true;
            double     peak = 0.0;  // largest |u_ref| so far: the scale of the difference
            double     worst = 0.0; // largest |u − u_ref| / peak
            for (size_t k = 0; k < c.ticks; ++k) {
                const float  e = static_cast<float>(0.01 * src.s);
                const float  u = ctrl.step(e);
                const double u_ref = ref.step(static_cast<double>(e));
                finite = finite && damp::isfinite(u);
                peak = damp::max(peak, damp::abs(u_ref));
                if (peak > 0.0) {
                    worst = damp::max(worst, damp::abs(static_cast<double>(u) - u_ref) / peak);
                }
                src.step();
            }
            CHECK(finite);
            CHECK(worst <= tol);
            CHECK(peak < 1.05 * 0.01 * 101.0); // the double run itself: Kp + Ki = 101 at ω₀, and a start-up overshoot
        }
    }

    TEST_CASE_TEMPLATE("set_frequency from 50 Hz to 1 Hz lands on the new resonance", T, float, double) {
        // 1 Hz at 20 kHz is f0/fs = 5e-5: in float the retuned Direct Form I section ran to Inf as
        // the design at 1 Hz did, near tick 710000.
        const T    Ts = static_cast<T>(1.0 / 20e3);
        const auto res = design::pr<T>({.Kp = T{1}, .Ki = T{100}, .frequency = T{50}, .bandwidth = T{5}}, Ts);
        REQUIRE(res.success);
        PRController<T> ctrl(res);
        const double    wc = 5.0;
        const double    Tsd = static_cast<double>(res.Ts);

        // Settled on 50 Hz first, so the retune finds a running resonator. Kp + Ki = 101 at ω₀, phase 0.
        const double       w50 = 2.0 * std::numbers::pi * 50.0;
        const SineResponse before = sine_response(ctrl, w50, Tsd, 1.0, settle_ticks<T>(wc, Tsd), 800U);
        CHECK(damp::abs(before.gain - 101.0) <= resonator_tol<T>(w50, wc, Tsd) * 101.0);

        REQUIRE(ctrl.set_frequency(T{1}));
        CHECK(ctrl.gains().frequency == T{1});

        // A million ticks at 1 Hz, the last two periods fitted: past the tick that reached Inf, and
        // long after the retune has died out (settle_ticks is 180000 in double).
        const double       w1 = 2.0 * std::numbers::pi * 1.0;
        const SineResponse after = sine_response(ctrl, w1, Tsd, 1.0, 960000U, 40000U);
        const double       tol = resonator_tol<T>(w1, wc, Tsd);
        CHECK(after.finite);
        // The state it kept is the increment of a 50 Hz output: that of a 1 Hz output 50 times larger.
        CHECK(after.peak <= (50.0 + 2.0) * 101.0);
        CHECK(damp::abs(after.gain - 101.0) <= tol * 101.0);
        CHECK(damp::abs(after.phase) <= tol);
    }

    TEST_CASE_TEMPLATE("PR controller tracks a sinusoidal reference in float and double", T, float, double) {
        // Mean |r − y| over the last ticks of a unit sine at ω₀, around a unit-gain plant y[k] = u[k].
        const auto mean_error = [](T Kp, T Ki, T f0, T wc, T Ts, size_t settle, size_t ticks) {
            const auto res = design::pr<T>({.Kp = Kp, .Ki = Ki, .frequency = f0, .bandwidth = wc}, Ts);
            REQUIRE(res.success);
            PRController<T> ctrl(res);
            SineSource      ref(2.0 * std::numbers::pi * static_cast<double>(f0), static_cast<double>(Ts));
            T               y = T{0};
            double          sum = 0.0;
            for (size_t k = 0; k < settle + ticks; ++k) {
                const T error = static_cast<T>(ref.s) - y;
                y = ctrl.step(error);
                if (k >= settle) {
                    sum += damp::abs(static_cast<double>(error));
                }
                ref.step();
            }
            return sum / static_cast<double>(ticks);
        };

        // The double test above, in T: 50 Hz at 10 kHz, a non-ideal resonator.
        CHECK(mean_error(T{1}, T{200}, T{50}, T{10}, static_cast<T>(1e-4), 15000U, 5000U) < 0.05);

        // 1 Hz at 20 kHz, f0/fs = 5e-5, with an ideal resonator: no error is left at ω₀ but what T
        // holds of it. The loop (1 + Kp)(s² + ω₀²) + Kᵢ·s decays at Kᵢ/(2(1 + Kp)) = 5 rad/s.
        const T      Ts = static_cast<T>(1.0 / 20e3);
        const double rate = 15.0 / (2.0 * 1.5);
        const double Tsd = static_cast<double>(Ts);
        const double left = mean_error(static_cast<T>(0.5), T{15}, T{1}, T{0}, Ts, settle_ticks<T>(rate, Tsd), 20000U);
        CHECK(left <= resonator_tol<T>(2.0 * std::numbers::pi, rate, Tsd));
    }
}

namespace {
constexpr auto kGrid = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, 1e-4, design::Harmonics{{1, 5, 7}});

//! #258: the orders take one pair of braces, as Poles{…} does, and {{…}} still deduces; a single
//! order is one resonator. Here, in a function template and in a generic lambda (clang's
//! llvm/llvm-project#114870 case: a guide deduces there).
constexpr design::Harmonics kBankFlat{1, 5, 7};
static_assert(damp::is_same_v<decltype(kBankFlat), const design::Harmonics<3>> && kBankFlat.orders[1] == 5);
static_assert(damp::is_same_v<decltype(design::Harmonics{11}), design::Harmonics<1>> && damp::is_same_v<decltype(design::Harmonics{{11}}), design::Harmonics<1>>);
static_assert(damp::is_same_v<decltype(design::Harmonics{.orders = {1, 3}}), design::Harmonics<2>>);
static_assert(design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, 1e-4, kBankFlat).harmonics == kGrid.harmonics);

template<typename T>
constexpr bool harmonics_deduce_in_a_template() {
    constexpr design::Harmonics flat{1, 5, 7};
    constexpr design::Harmonics braced{{1, 5, 7}};
    const auto                  bank = design::pr<T>({.Kp = T{1}, .Ki = T{200}, .frequency = T{48}, .bandwidth = T{10}}, T{1} / T{8192}, flat);
    return damp::is_same_v<decltype(flat), const design::Harmonics<3>> && damp::is_same_v<decltype(braced), const design::Harmonics<3>> && bank.success;
}
static_assert(harmonics_deduce_in_a_template<float>() && harmonics_deduce_in_a_template<double>());

constexpr auto kHarmonicsInALambda = [](auto /*scalar*/) {
    constexpr design::Harmonics flat{1, 5};
    return damp::is_same_v<decltype(flat), const design::Harmonics<2>>;
};
static_assert(kHarmonicsInALambda(0.0f) && kHarmonicsInALambda(0.0));

/** @brief A law whose gains set_gains changes at run time. */
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief A law whose resonance set_frequency moves at run time. */
template<typename L>
concept Retuned = requires(L& l, float w) { l.set_frequency(w); };
} // namespace

TEST_SUITE("PR Controller: the runtime contract") {
    TEST_CASE_TEMPLATE("set_limits and set_gains take effect at the next tick; a value out of its domain is refused and changes nothing", T, float, double) {
        const T         Ts = static_cast<T>(1e-4);
        PRController<T> pr{design::pr<T>({.Kp = T{1}, .Ki = T{100}, .frequency = T{50}, .bandwidth = T{10}}, Ts)};
        REQUIRE(pr.valid());

        auto lim = pr.limits();
        lim.actuator = {.lower = static_cast<T>(-0.5), .upper = static_cast<T>(0.5)};
        REQUIRE(pr.set_limits(lim));
        CHECK(pr.step(T{10}) == static_cast<T>(0.5));
        CHECK_FALSE(pr.set_limits({.actuator = {.lower = T{1}, .upper = T{-1}}}));
        CHECK(pr.limits().actuator.upper(0) == static_cast<T>(0.5));

        // A retune keeps each resonator's output, so the command does not jump.
        const T held = pr.resonant();
        auto    g = pr.gains();
        g.Kp = T{2};
        g.bandwidth = T{5};
        REQUIRE(pr.set_gains(g));
        CHECK(pr.gains().Kp == T{2});
        CHECK(pr.resonant() == held);
        for (const auto& bad : {
                 design::PRGains<T>{.Kp = T{2}, .Ki = T{100}, .frequency = T{50}, .bandwidth = T{-1}},
                 design::PRGains<T>{.Kp = T{2}, .Ki = T{100}, .frequency = T{50}, .bandwidth = T{5}, .tracking_time = T{-1}},
                 design::PRGains<T>{.Kp = T{2}, .Ki = T{100}, .frequency = T{0.5} / Ts, .bandwidth = T{5}}, // at Nyquist
                 design::PRGains<T>{.Kp = T{2}, .Ki = T{100}, .frequency = T{0}, .bandwidth = T{5}},
             }) {
            CHECK_FALSE(pr.set_gains(bad));
        }
        CHECK(pr.gains().bandwidth == T{5});
        CHECK(pr.gains().frequency == T{50});
        CHECK_FALSE(pr.set_frequency(T{-1}));
        CHECK(pr.gains().frequency == T{50});
    }

    TEST_CASE_TEMPLATE("track: the resonant memory holds the input applied, so a handover at the resonance continues it", T, float, double) {
        // An ideal resonator holds an oscillation at ω₀ without input: what it was preloaded with.
        const double Ts = 1e-4;
        const double w0 = 2.0 * std::numbers::pi * 50.0;
        const double Kp = 0.5;
        const auto   res = design::pr({.Kp = Kp, .Ki = 200.0, .frequency = 50.0, .bandwidth = 0.0}, Ts, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
        REQUIRE(res.success);
        const T tol = T{64} * eps<T>();

        // The tracked tick's command is u, clamped into the limits; u is recorded as the command.
        PRController<T> pr{damp::as<T>(res)};
        pr.track(static_cast<T>(1.5), static_cast<T>(0.2));
        CHECK(pr.last_command() == static_cast<T>(1.5));
        CHECK(damp::abs((static_cast<T>(Kp) * static_cast<T>(0.2)) + pr.resonant() - static_cast<T>(1.5)) <= tol * T{2});
        pr.track(T{5}, static_cast<T>(0.2));
        CHECK(pr.last_command() == T{5});
        CHECK(damp::abs((static_cast<T>(Kp) * static_cast<T>(0.2)) + pr.resonant() - T{2}) <= tol * T{2});
        const T before = pr.resonant();
        pr.back_calculate(T{5}); // the input track recorded: no clamp to report
        CHECK(pr.resonant() == before);

        // Another source drives a sine at ω₀ while the error is 0: the first step is its next sample.
        PRController<T> handed{damp::as<T>(res)};
        PRController<T> fresh{damp::as<T>(res)};
        int             k = 0;
        for (; k < 400; ++k) {
            handed.track(static_cast<T>(std::sin(w0 * Ts * k)), T{0});
        }
        for (; k < 600; ++k) {
            const T u = handed.step(T{0});
            CHECK(damp::abs(static_cast<double>(u) - std::sin(w0 * Ts * k)) <= 4.0 * static_cast<double>(tol));
        }
        CHECK(fresh.step(T{0}) == T{0}); // a law that did not track starts from rest

        // A constant u: the first step is u short by κ·u, κ = 4·sin²(ω₀Ts/2), as a resonator holds no constant.
        PRController<T> held{damp::as<T>(res)};
        for (int i = 0; i < 3; ++i) {
            held.track(T{1}, T{0});
        }
        const double kappa = 4.0 * std::sin(w0 * Ts / 2.0) * std::sin(w0 * Ts / 2.0);
        CHECK(damp::abs(static_cast<double>(held.step(T{0})) - (1.0 - kappa)) <= static_cast<double>(tol));
    }

    TEST_CASE("track: a bank's tracked command is u; a law with Ki = 0 has nothing to preload") {
        PRController<double, 3> bank{kGrid};
        bank.track(0.7, 0.1);
        CHECK(bank.last_command() == 0.7);
        CHECK((1.0 * 0.1) + bank.resonant() == doctest::Approx(0.7).epsilon(1e-14));

        PRController<double> p{design::pr({.Kp = 2.0, .Ki = 0.0, .frequency = 50.0, .bandwidth = 10.0}, 1e-4)};
        p.track(3.0, 0.5);
        CHECK(p.last_command() == 3.0);
        CHECK(p.resonant() == 0.0);
        CHECK(p.step(0.5) == 1.0); // the P law's own command
    }
}

TEST_SUITE("PR Law") {
    TEST_CASE("Law<kRes, T>::Tunable of a constexpr PR design: the design's bank, its gains members, retuned with set_gains and set_frequency") {
        //! The structure is the bank's size, which the runtime's type already carries, its tracking
        //! time and its limits: kGrid has none, so its Law holds no T_t, no unwind share and no
        //! limits. ::Dense is the runtime of that bank, every gain and limit held.
        static_assert(std::is_same_v<Law<kGrid, float>::Dense, PRController<float, 3>>);
        static_assert(sizeof(Law<kGrid, float>::Tunable) < sizeof(PRController<float, 3>));
        static_assert(Retunable<Law<kGrid, float>::Tunable> && Retuned<Law<kGrid, float>::Tunable>);
        // law = kGrid.as<float>(); // ill-formed: nothing is assigned to it, a retune is a set_gains (Law::operator=)

        static constinit Law<kGrid, float>::Tunable law;
        static constinit PRController<float, 3>     same{kGrid};
        for (int k = 0; k < 500; ++k) {
            const float e = static_cast<float>(std::sin(0.1 * k));
            const auto  a = law.step(e);
            const auto  b = same.step(e);
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the law's memory carries it on
        }
        //! set_frequency moves the bank whole; set_gains refuses a resonance at or above Nyquist, nothing changed.
        REQUIRE(law.set_frequency(60.0f));
        CHECK(law.gains().frequency == 60.0f);
        CHECK(law.harmonics()[2] == 7);
        auto g = law.gains();
        g.frequency = 1000.0f; // its 7th harmonic at 7 kHz, above Nyquist at 10 kHz / 2
        CHECK_FALSE(law.set_gains(g));
        CHECK(law.gains().frequency == 60.0f);
        g = law.gains();
        g.Kp = 0.5f;
        REQUIRE(law.set_gains(g));
        CHECK(law.gains().Kp == 0.5f);
        //! A tracking time leaves its structure: refused, nothing changed; the ::Dense takes it.
        auto unwound = g;
        unwound.tracking_time = 2e-3f;
        CHECK_FALSE(law.set_gains(unwound));
        CHECK(law.gains().tracking_time == 0.0f);
        Law<kGrid, float>::Dense full{kGrid.as<float>()};
        CHECK(full.set_gains(unwound));
        //! kGrid gives no limit: its Law holds none, reads them back unbounded and refuses to add one
        //! (#221), nothing changed; the ::Dense takes it.
        auto lim = law.limits();
        CHECK(lim.actuator.upper(0) == damp::numeric_limits<float>::max());
        REQUIRE(law.set_limits(lim)); // unbounded again: nothing added
        lim.actuator.upper(0) = 0.5f;
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.limits().actuator.upper(0) == damp::numeric_limits<float>::max());
        REQUIRE(full.set_limits(lim));
        CHECK(full.step(10.0f) == 0.5f);
    }

    TEST_CASE("Law<kRes, T> of a constexpr PR design: the bank's gains and every resonator's coefficients constants of the type") {
        static_assert(std::is_same_v<Law<kGrid, float>::Dense, PRController<float, 3>>);
        //! Kp, the tracking time's share, T_s, the harmonics and each resonator's b̄₀, c₂ and κ are the
        //! type's: the Law stores only the resonators' memory, the limits and the last command, and it
        //! has no set_gains or set_frequency.
        static_assert(sizeof(Law<kGrid, float>) < sizeof(PRController<float, 3>));
        static_assert(!Retunable<Law<kGrid, float>> && !Retuned<Law<kGrid, float>>);
        static_assert(Retunable<PRController<float, 3>> && Retuned<PRController<float, 3>>);

        static constinit Law<kGrid, float>      law;
        static constinit PRController<float, 3> same{kGrid}; // the coefficients computed at compile time, as the Law's are
        CHECK(law.valid());
        CHECK(law.harmonics()[2] == 7);
        CHECK(law.gains().Ki == 200.0f);
        CHECK(law.sample_time() == 1e-4f);
        for (int k = 0; k < 2000; ++k) {
            const float e = static_cast<float>(std::sin(0.1 * k));
            const auto  a = law.step(e);
            const auto  b = same.step(e);
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the law's memory carries it on
        }
        //! Its limits are constants of the type, as its gains are: read, and not set.
        static_assert(ReadsLimits<Law<kGrid, float>> && !HoldsLimits<Law<kGrid, float>>);
        CHECK(law.limits().actuator.upper(0) == damp::numeric_limits<float>::max()); // none given: unbounded, and no clamp
        // law = PRController<float, 3>{kGrid}; // ill-formed: nothing replaces the type's gains (ConstantLaw::operator=)
        //! Its state carries over to a ::Dense, which retunes.
        Law<kGrid, float>::Dense copied{law};
        CHECK(copied.valid());
        CHECK(copied.resonant() == doctest::Approx(law.resonant()).epsilon(1e-6));      // two inlined sums of the three resonators may associate differently under -ffast-math
        CHECK(copied.limits().actuator.upper(0) == damp::numeric_limits<float>::max()); // unbounded, as its Law
        for (int k = 0; k < 50; ++k) {
            const float e = static_cast<float>(std::sin(0.1 * k));
            const auto  a = copied.step(e);
            const auto  b = law.step(e);
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the law's memory carries it on
        }
        CHECK(copied.set_frequency(60.0f));
    }
}

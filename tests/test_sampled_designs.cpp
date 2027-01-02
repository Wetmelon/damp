// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_sampled_designs.cpp
 * @brief The one rule of `Ts`: a design given a period works on the plant held over it, so it delivers
 *        the poles or the margin it promises at that period, slow ones included
 *
 * A design that copied an s-plane formula would pass at a fast Ts and fail here. A new design that
 * promises a pole or a margin gets a row.
 */

#include <cmath>
#include <complex>

#include "damp/control.hpp"
#include "damp/motor/foc.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "loop_poles.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::loop_poles_miss;
using damp::test::poles_miss;

namespace {

constexpr double kTs = 1e-3;

constexpr StateSpace kLag{.A = Matrix{{-20.0}}, .B = Matrix{{20.0}}, .C = Matrix{{1.0}}};
constexpr StateSpace kAxis{.A = Matrix{{0.0, 1.0}, {0.0, -5.0}}, .B = Matrix{{0.0}, {50.0}}, .C = Matrix{{1.0, 0.0}}};

/** One tick of an encoder tracker's error in position and speed, read off its runtime: a predict, then a reading at 0. */
Matrix<2, 2> tracker_tick(const design::EncoderTrackerResult<double>& res) {
    Matrix<2, 2> A{};
    for (size_t j = 0; j < 2; ++j) {
        EncoderTracker<double> tracker{res};
        REQUIRE(tracker.reset(SplitReal<double>((j == 0) ? 1.0 : 0.0), (j == 0) ? 0.0 : 1.0));
        tracker.predict(kTs);
        tracker.update(SplitReal<double>(0.0), kTs);
        A(0, j) = tracker.position().value();
        A(1, j) = tracker.velocity();
    }
    return A;
}

} // namespace

TEST_SUITE("Every design works on the plant held over Ts") {
    TEST_CASE("a pole asked for is the loop's, from a period of 0.05/ω to one of 0.6/ω") {
        for (const double w : {50.0, 200.0, 600.0}) {
            CAPTURE(w);
            CHECK(loop_poles_miss(kLag, design::pid(kLag, kTs, design::Poles{-w, -1.5 * w}), {-w, -1.5 * w}) < 1e-9);
            const std::complex<double> pair = w * std::complex<double>{-0.8, 0.6};
            CHECK(loop_poles_miss(kLag, design::pid(kLag, kTs, design::PolePlacement{.omega_n = w, .damping_ratio = 0.8}), {pair, std::conj(pair)}) < 1e-9);
            CHECK(loop_poles_miss(kAxis, design::pid(kAxis, kTs, design::PolePlacement{.omega_n = w, .damping_ratio = 0.8}), {pair, std::conj(pair)}) < 1e-8);
            CHECK(loop_poles_miss(kAxis, design::pid(kAxis, kTs, design::PolePlacement{.omega_n = w, .damping_ratio = 0.8, .omega_i = w / 8.0}), {pair, std::conj(pair), -w / 8.0}) < 1e-8);

            const auto held = *discretize(kAxis, kTs);
            const auto fed = design::state_feedback(kAxis, kTs, design::Poles{damp::complex{pair.real(), pair.imag()}, damp::complex{pair.real(), -pair.imag()}});
            REQUIRE(fed.success);
            CHECK(poles_miss(held.A - (held.B * fed.K), {pair, std::conj(pair)}, kTs) < 1e-9);

            const auto adrc = design::adrc(kAxis, kTs, design::ADRCSpec{.bandwidth = w, .observer_bandwidth = 3.0 * w});
            REQUIRE(adrc.success);
            for (const auto& z : adrc.e) {
                CHECK(std::abs(z.real() - std::exp(-w * kTs)) < 1e-6);
            }

            CHECK(loop_poles_miss(kLag, motor::current_loop_pi(0.05, 1.0, w, kTs), {-w, -20.0}) < 1e-9); // 1/(0.05 s + 1) is kLag

            // A double pole's eigenvalues are known to about the square root of the roundoff.
            const auto tracker = design::encoder_tracker({.bandwidth = w}, kTs, design::InterpolatePosition{});
            REQUIRE(tracker.success);
            CHECK(poles_miss(tracker_tick(tracker), {-w, -w}, kTs) < 1e-5);

            // The PLL's phase error: z² − (2 − P − Q) z + (1 − P), P = 2π Kp Ts and Q = 2π Ki Ts²
            const auto pll = design::pll({.frequency = 60.0, .omega_n = w, .damping_ratio = 0.8}, kTs);
            REQUIRE(pll.success);
            const double P = 2.0 * 3.14159265358979 * pll.loop_filter.gains.Kp * kTs;
            const double Q = 2.0 * 3.14159265358979 * pll.loop_filter.gains.Ki * kTs * kTs;
            CHECK(poles_miss(Matrix{{2.0 - P - Q, P - 1.0}, {1.0, 0.0}}, {pair, std::conj(pair)}, kTs) < 1e-9);
        }
    }

    TEST_CASE("pid and state_feedback give one controller for one plant and the same poles") {
        for (const double w : {50.0, 200.0, 600.0}) {
            CAPTURE(w);
            const auto fed = design::state_feedback(kLag, kTs, design::Poles{-w, -w}, design::IntegralAction{.Q = 1.0});
            REQUIRE(fed.success);
            const double Ki = std::abs(fed.K(0, 1));
            for (const auto& pi : {design::pid(kLag, kTs, design::Poles{-w, -w}), design::pid(kLag, kTs, design::PolePlacement{.omega_n = w})}) {
                REQUIRE(pi.success);
                CHECK(pi.gains.Ki == doctest::Approx(Ki).epsilon(1e-6));
                CHECK(pi.gains.Kp == doctest::Approx(fed.K(0, 0) - (Ki * kTs)).epsilon(1e-6)); // a PI's integral has this tick's error
            }
        }
    }

    TEST_CASE("a margin asked for is the loop's, a PWM's wait of one Ts included") {
        const design::InputDelay wait{kTs};
        for (const double wc : {50.0, 200.0, 400.0}) {
            CAPTURE(wc);
            const design::LoopShape spec{.crossover = wc, .phase_margin = 45.0, .mode = PIDMode::PI};
            CHECK(design::loop_margins(kLag, design::pid(kLag, kTs, spec)).phase_margin == doctest::Approx(45.0).epsilon(1e-8));
            CHECK(design::loop_margins(kLag, design::pid(kLag, kTs, spec, wait), wait).phase_margin == doctest::Approx(45.0).epsilon(1e-8));
            // The same design on the plant sampled first
            CHECK(design::pid(kLag, kTs, spec).gains.Ki == doctest::Approx(design::pid(*discretize(kLag, kTs), spec).gains.Ki).epsilon(1e-9));
            // The papers' form of the same loop, P(s) behind 1.5 Ts in all
            const auto                 g = design::pid(kLag, kTs, spec, wait).gains;
            const std::complex<double> s{0.0, wc};
            const double               phase = std::arg((g.Kp + (g.Ki * kTs / (1.0 - std::exp(-s * kTs)))) * (20.0 / (s + 20.0)) * std::exp(-1.5 * kTs * s));
            CHECK(180.0 + (phase * 180.0 / 3.14159265358979) == doctest::Approx(45.0).epsilon(2e-3));
        }
    }

    TEST_CASE_TEMPLATE("a lead, a lag, and a lead-lag cross at ωc from ωc·Ts = 0.01 to 1, through a delay and a filter too", T, float, double) {
        const T      Ts = static_cast<T>(kTs);
        const double tol = std::is_same_v<T, float> ? 2e-4 : 1e-6;
        for (const double x : {0.01, 0.1, 0.5, 1.0}) {
            CAPTURE(x);
            const T                      wc = static_cast<T>(x / kTs);
            const StateSpace<1, 1, 1, T> plant{.A = {{static_cast<T>(-0.2) * wc}}, .B = {{wc}}, .C = {{T{1}}}}; // its gain falls through ωc, so the loop crosses once
            const auto                   sampled = *discretize(plant, Ts);
            const auto                   crosses = [&](const auto& res, const auto&... loop) {
                REQUIRE(res.success);
                const auto measured = design::loop_margins(plant, res, loop...);
                REQUIRE(measured.success);
                CHECK(static_cast<double>(measured.gain_crossover / wc) == doctest::Approx(1.0).epsilon(tol));
            };
            const auto each = [&](const auto& spec, const auto& design) {
                const T                         fc = static_cast<T>(2.9 * x / (2.0 * 3.14159265358979 * kTs)); // 2.9·ωc, below Nyquist at ωc·Ts = 1
                const design::InputDelay        wait{Ts};
                const design::MeasurementFilter lpf{design::lowpass<1>({.cutoff = fc}, Ts)};
                const design::MeasurementFilter rc{design::lowpass_1st({.cutoff = fc})};
                crosses(design(plant, Ts, spec));
                crosses(design(plant, Ts, spec, wait), wait);
                crosses(design(plant, Ts, spec, lpf), lpf);
                crosses(design(plant, Ts, spec, wait, lpf), wait, lpf);
                crosses(design(plant, Ts, spec, rc), rc);
                // The plant sampled first is the same plant: the same sections.
                const auto held = design(plant, Ts, spec, lpf);
                const auto given = design(sampled, spec, lpf);
                REQUIRE(given.success);
                for (size_t i = 0; i < held.gains.size(); ++i) {
                    CHECK(static_cast<double>(held.gains[i].K / given.gains[i].K) == doctest::Approx(1.0).epsilon(std::is_same_v<T, float> ? 1e-5 : 1e-12));
                    CHECK(test::within_ulps(held.gains[i].z, given.gains[i].z));
                    CHECK(test::within_ulps(held.gains[i].p, given.gains[i].p));
                }
            };
            each(design::LeadSpec<T>{.phase_boost = T{35}, .crossover = wc}, [](const auto&... a) { return design::lead(a...); });
            each(design::LagSpec<T>{.crossover = wc, .dc_gain_boost = T{4}}, [](const auto&... a) { return design::lag(a...); });
            each(design::LeadLagSpec<T>{.phase_boost = T{35}, .crossover = wc, .dc_gain_boost = T{4}}, [](const auto&... a) { return design::lead_lag(a...); });
        }
    }

    TEST_CASE_TEMPLATE("without a plant, a lead peaks and has unit gain at ωc in the law that runs, from ωc·Ts = 0.01 to 1", T, float, double) {
        const T      Ts = static_cast<T>(kTs);
        const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-9;
        const T      phase_boost = T{30};
        for (const double x : {0.01, 0.1, 0.5, 1.0}) {
            CAPTURE(x);
            const T    wc = static_cast<T>(x / kTs);
            const auto at = [&](const auto& res, double w) { // the law's response from r, in double: the test is of the gains
                const auto C = (*damp::eval_frf(damp::as<double>(res).to_state_space(), damp::complex<double>{std::cos(w * kTs), std::sin(w * kTs)}))(0, 0);
                return std::complex<double>{C.real(), C.imag()};
            };
            const auto lead = design::lead(design::LeadSpec<T>{.phase_boost = phase_boost, .crossover = wc}, Ts);
            const auto lag = design::lag(design::LagSpec<T>{.crossover = wc, .dc_gain_boost = T{4}}, Ts);
            const auto both = design::lead_lag(design::LeadLagSpec<T>{.phase_boost = phase_boost, .crossover = wc, .dc_gain_boost = T{4}}, Ts);
            REQUIRE((lead.success && lag.success && both.success));
            const double w = x / kTs;
            CHECK(std::abs(at(lead, w)) == doctest::Approx(1.0).epsilon(tol));
            CHECK(std::arg(at(lead, w)) == doctest::Approx(std::numbers::pi / 6.0).epsilon(tol));
            CHECK(std::arg(at(lead, 0.9 * w)) < std::arg(at(lead, w)));
            CHECK(std::arg(at(lead, 1.1 * w)) < std::arg(at(lead, w)));
            // The lag's zero is 10 times below ωc and its pole 40: (j10 + 1)/(j10 + 1/4) there.
            const std::complex<double> lagging = std::complex<double>{1.0, 10.0} / std::complex<double>{0.25, 10.0};
            CHECK(std::abs(at(lag, w) - lagging) < tol);
            CHECK(std::abs(at(both, w) - (lagging * std::polar(1.0, std::numbers::pi / 6.0))) < tol);

            // The same spec gives the same sections with a plant.
            const StateSpace<1, 1, 1, T> plant{.A = {{static_cast<T>(-0.2) * wc}}, .B = {{wc}}, .C = {{T{1}}}};
            const auto                   placed_alike = [](const auto& alone, const auto& fitted) {
                REQUIRE(fitted.success);
                for (size_t i = 0; i < alone.gains.size(); ++i) {
                    CHECK(test::within_ulps(alone.gains[i].z, fitted.gains[i].z, 8)); // two inlined copies of one formula
                    CHECK(test::within_ulps(alone.gains[i].p, fitted.gains[i].p, 8));
                }
            };
            placed_alike(lead, design::lead(plant, Ts, design::LeadSpec<T>{.phase_boost = phase_boost, .crossover = wc}));
            placed_alike(lag, design::lag(plant, Ts, design::LagSpec<T>{.crossover = wc, .dc_gain_boost = T{4}}));
            placed_alike(both, design::lead_lag(plant, Ts, design::LeadLagSpec<T>{.phase_boost = phase_boost, .crossover = wc, .dc_gain_boost = T{4}}));
        }

        // At Nyquist and above it there is no such section, as on a plant.
        for (const T wc : {static_cast<T>(3.1416 / kTs), static_cast<T>(4.0 / kTs), static_cast<T>(7.0 / kTs)}) {
            CHECK(design::lead(design::LeadSpec<T>{.phase_boost = phase_boost, .crossover = wc}, Ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::lag(design::LagSpec<T>{.crossover = wc, .dc_gain_boost = T{4}}, Ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::lead_lag(design::LeadLagSpec<T>{.phase_boost = phase_boost, .crossover = wc, .dc_gain_boost = T{4}}, Ts).status == design::DesignStatus::invalid_parameter);
        }
        // Gains given are the section's as they are.
        const auto given = design::lead_lag(design::LeadLagGains<T>{.K = T{2}, .z = T{100}, .p = T{500}}, Ts);
        CHECK((given.gains[0].K == T{2} && given.gains[0].z == T{100} && given.gains[0].p == T{500}));
    }

    TEST_CASE("SIMC's and AMIGO's dead time has the hold's half period, and a relay test's has it already") {
        const design::FOPDT plant{.K = 1.0, .L = 0.02, .tau = 0.2};
        const double        Ts = 0.01;
        CHECK(design::pid(plant, Ts, design::SIMC{.tau_c = 0.02}).gains.Kp == doctest::Approx(0.2 / (0.02 + 0.02 + (0.5 * Ts))));
        CHECK(design::pid(design::FOPDT{.K = 1.0, .L = 0.0, .tau = 0.2}, Ts, design::AMIGO{}).success); // the hold alone is a dead time
        CHECK(design::pid(design::FOPDT{.K = 1.0, .L = -0.001, .tau = 0.2}, Ts, design::AMIGO{}).status == design::DesignStatus::invalid_parameter);
        const design::Ultimate relay{.Ku = 4.0, .Tu = 2.0, .K = 1.0};
        CHECK(design::pid(relay, Ts, design::AMIGO{}).gains.Kp == doctest::Approx(design::pid(relay, 2.0 * Ts, design::AMIGO{}).gains.Kp).epsilon(1e-14));
    }
}

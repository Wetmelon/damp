// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::MeasurementFilter: the filter on the reading in the loop that design::pid tunes and
// design::loop_margins measures (#370), checked against the filter's own formulas and against its
// tick run beside the law's.

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <sstream>
#include <type_traits>

#include "damp/analysis/design_report.hpp"
#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;
using design::DesignStatus;
using design::MeasurementFilter;

namespace {

constexpr double kTs = 1e-3; // [s]
constexpr double kWc = 10.0; // [rad/s] the crossover of the loops below

/// A lag of 0.5 s, whose phase at kWc leaves a PI 41° to spend at a phase margin of 60°.
template<typename T>
constexpr StateSpace<1, 1, 1, T> kLag{.A = {{T{-2}}}, .B = {{T{2}}}, .C = {{T{1}}}};

/// The same behind a feedthrough: y = x + 0.3 u.
constexpr StateSpace kFed{.A = {{-2.0}}, .B = {{2.0}}, .C = {{1.0}}, .D = {{0.3}}};

/// One cutoff, written once: 1.5 times the crossover.
constexpr double kCutoff = 1.5 * kWc / (2.0 * std::numbers::pi);

/// The low-frequency delay of the first-order low-pass at @p fc as it runs: 1/ω' with ω' its prewarped corner.
double lowpass_delay(double fc, double Ts) {
    return Ts / (2.0 * std::tan(std::numbers::pi * fc * Ts));
}

/// SIMC's PI on K·e^(−Ls)/(τs + 1) at τc = 0.05 with @p opts.
template<typename... Opts>
auto simc(double K, double L, const Opts&... opts) {
    return design::pid(design::FOPDT{.K = K, .L = L, .tau = 0.5}, kTs, design::SIMC{.tau_c = 0.05}, opts...);
}

/// The last reading of 400 ticks of @p res's law behind @p filter on @p plant, r = 1: each tick reads the plant with the command before, as the firmware does.
template<typename Res, typename Filter, size_t NX>
double run(const Res& res, Filter filter, const StateSpace<NX, 1, 1, double>& plant, int ticks) {
    PIDController<double> law{res};
    ColVec<NX, double>    x{};
    double                u = 0.0;
    double                yf = 0.0;
    for (int k = 0; k < ticks; ++k) {
        yf = filter.step((plant.C * x)(0, 0) + (plant.D(0, 0) * u));
        u = law.step(1.0, yf);
        x = plant.A * x + plant.B * ColVec{u};
    }
    return yf;
}

/// The same loop as one model: the law's to_state_space() closed on the filtered plant.
template<typename Res, typename Model>
double closed(const Res& res, const Model& read, int ticks) {
    const auto law = res.to_state_space();
    auto       x = decltype(read.B)::zeros();
    auto       xk = Matrix<decltype(law.A)::rows(), 1, double>::zeros();
    double     yf = 0.0;
    for (int k = 0; k < ticks; ++k) {
        yf = (read.C * x)(0, 0);
        const Matrix<2, 1, double> in{{1.0}, {yf}};
        const Matrix<1, 1, double> u = (law.C * xk) + (law.D * in);
        xk = (law.A * xk) + (law.B * in);
        x = (read.A * x) + (read.B * u);
    }
    return yf;
}

} // namespace

TEST_SUITE("Measurement filter") {
    TEST_CASE_TEMPLATE("a PI designed with the filter keeps its phase margin as the cutoff comes down, and one designed without it does not", T, float, double) {
        constexpr T Ts = static_cast<T>(kTs);
        const auto  spec = design::LoopShape<T>{.wc = static_cast<T>(kWc), .phase_margin = T{60}, .mode = PIDMode::PI};
        const auto  blind = design::pid(kLag<T>, Ts, spec);
        REQUIRE(blind.success);
        T last_ki{0};
        for (const double ratio : {30.0, 10.0, 4.0, 2.0, 1.5}) { // the cutoff over the crossover
            CAPTURE(ratio);
            const auto lpf = design::lowpass<1>({.cutoff = static_cast<T>(ratio * kWc / (2.0 * std::numbers::pi))}, Ts);
            const auto res = design::pid(kLag<T>, Ts, spec, MeasurementFilter{lpf});
            REQUIRE(res.success);
            const auto aware = design::loop_margins(kLag<T>, res, MeasurementFilter{lpf});
            const auto unaware = design::loop_margins(kLag<T>, blind, MeasurementFilter{lpf});
            REQUIRE(aware.success);
            REQUIRE(unaware.success);
            CHECK(static_cast<double>(aware.gain_crossover) == doctest::Approx(kWc).epsilon(0.01));
            CHECK(static_cast<double>(aware.phase_margin) == doctest::Approx(60.0).epsilon(0.01));
            CHECK(static_cast<double>(unaware.phase_margin) < 60.0 - (0.8 * std::atan(1.0 / ratio) * 180.0 / std::numbers::pi));
            CHECK(res.gains.Ki != last_ki); // the cutoff changes the gains, and the filter's taps
            last_ki = res.gains.Ki;
        }
        // Below the crossover's phase budget, no PI has the margin: refused, not delivered short of it.
        const auto low = design::lowpass<1>({.cutoff = static_cast<T>(0.8 * kWc / (2.0 * std::numbers::pi))}, Ts);
        CHECK(design::pid(kLag<T>, Ts, spec, MeasurementFilter{low}).status == DesignStatus::not_placeable);
    }

    TEST_CASE("SIMC keeps the margin of its rule as the cutoff comes down") {
        // At τc = 0.05 s and no dead time, the filter is the loop's whole lag. SIMC with a dead time θ leaves
        // 90° − 57.3°·θ/(τc + θ) or more, and a first-order lag costs less phase than the delay in its place.
        // The plant's lag of 0.2 s is 4τc, the most that SIMC cancels.
        const design::FOPDT model{.K = 1.0, .L = 0.0, .tau = 0.2};
        const design::SIMC  rule{.tau_c = 0.05};
        const auto          blind = design::pid(model, kTs, rule);
        for (const double lag : {0.005, 0.02, 0.05, 0.1}) { // [s]
            CAPTURE(lag);
            const MeasurementFilter filter{design::lowpass<1>({.cutoff = 1.0 / (2.0 * std::numbers::pi * lag)}, kTs)};
            const auto              aware = design::loop_margins(model, design::pid(model, kTs, rule, filter), filter);
            const auto              unaware = design::loop_margins(model, blind, filter);
            const double            promised = 90.0 - ((180.0 / std::numbers::pi) * lag / (0.05 + lag));
            REQUIRE(aware.success);
            CHECK(aware.phase_margin > promised - 1.0); // the hold's half period
            CHECK(unaware.phase_margin < aware.phase_margin);
        }
    }

    TEST_CASE("SIMC and AMIGO take the filter's low-frequency delay as dead time and its gain at DC on K") {
        const auto same = [](const auto& a, const auto& b) {
            REQUIRE(a.success);
            REQUIRE(b.success);
            CHECK(a.gains.Kp == doctest::Approx(b.gains.Kp).epsilon(1e-9));
            CHECK(a.gains.Ki == doctest::Approx(b.gains.Ki).epsilon(1e-9));
        };
        same(simc(1.0, 0.02, MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)}), simc(1.0, 0.02 + lowpass_delay(5.0, kTs)));
        // The continuous filter, an RC with no runtime: 1/(2π·fc), from its design, its transfer function, or its model.
        const double   rc = 1.0 / (2.0 * std::numbers::pi * 5.0);
        constexpr auto kRc = design::lowpass_1st({.cutoff = 5.0});
        same(simc(1.0, 0.02, MeasurementFilter{kRc}), simc(1.0, 0.02 + rc));
        same(simc(1.0, 0.02, MeasurementFilter{TransferFunction{.num = {1.0}, .den = {rc, 1.0}}}), simc(1.0, 0.02 + rc));
        same(simc(1.0, 0.02, MeasurementFilter{*kRc.tf.to_state_space()}), simc(1.0, 0.02 + rc));
        // A second-order Butterworth's is √2/ω, a notch's 1/(Qω).
        same(simc(1.0, 0.02, MeasurementFilter{design::lowpass<2>({.cutoff = 5.0})}), simc(1.0, 0.02 + (std::sqrt(2.0) * rc)));
        same(simc(1.0, 0.02, MeasurementFilter{design::notch({.center = 50.0, .Q = 2.0})}), simc(1.0, 0.02 + (1.0 / (2.0 * 2.0 * std::numbers::pi * 50.0))));
        // A linear-phase FIR of 31 taps in room for 40 delays by 15 samples.
        same(simc(1.0, 0.02, MeasurementFilter{design::fir<40>({.taps = 31, .cutoff = 50.0}, kTs)}), simc(1.0, 0.02 + (15.0 * kTs)));
        // A gain of 2 on the reading is a gain of 2 on the plant.
        same(simc(1.0, 0.02, MeasurementFilter{TransferFunction{.num = {2.0}, .den = {rc, 1.0}}}), simc(2.0, 0.02 + rc));
        // Beside an InputDelay, both add; a filter designed in another scalar converts.
        same(simc(1.0, 0.02, MeasurementFilter{kRc}, design::InputDelay<2>{1.5 * kTs}), simc(1.0, 0.02 + rc + (1.5 * kTs)));
        CHECK(simc(1.0, 0.02, MeasurementFilter{design::lowpass<1>({.cutoff = 5.0f}, 1e-3f)}).gains.Kp == doctest::Approx(simc(1.0, 0.02 + lowpass_delay(5.0, kTs)).gains.Kp).epsilon(1e-4));
        // SIMC's τc left out is the whole dead time, the filter's in it.
        const design::FOPDT dead{.K = 1.0, .L = 0.02, .tau = 0.5};
        same(design::pid(dead, kTs, design::SIMC{}, MeasurementFilter{kRc}), design::pid(dead, kTs, design::SIMC{.tau_c = 0.02 + rc + (0.5 * kTs)}, MeasurementFilter{kRc}));
        // AMIGO takes it as one too.
        const design::FOPDT lag{.K = 1.0, .L = 0.0, .tau = 0.5};
        same(design::pid(lag, kTs, design::AMIGO{}, MeasurementFilter{kRc}), design::pid(design::FOPDT{.K = 1.0, .L = rc, .tau = 0.5}, kTs, design::AMIGO{}));
    }

    TEST_CASE("LoopShape's crossover and margin are the loop's through the filter, sampled or continuous") {
        const design::LoopShape spec{.wc = kWc, .phase_margin = 50.0, .mode = PIDMode::PI};
        const auto              check = [&](const auto& plant, const auto&... loop) {
            const auto res = design::pid(plant, kTs, spec, loop...);
            REQUIRE(res.success);
            const auto measured = design::loop_margins(kLag<double>, res, loop...);
            CHECK(measured.phase_margin == doctest::Approx(50.0).epsilon(1e-8));
            CHECK(measured.gain_crossover == doctest::Approx(kWc).epsilon(1e-8));
        };
        check(kLag<double>, MeasurementFilter{design::lowpass_2nd({.cutoff = 8.0}, kTs)});
        check(kLag<double>, MeasurementFilter{design::lowpass_1st({.cutoff = 8.0})});
        // The same on a transfer function, and behind an InputDelay.
        const TransferFunction tf{.num = {2.0}, .den = {1.0, 2.0}};
        check(tf, MeasurementFilter{design::lowpass_1st({.cutoff = 8.0})});
        check(tf, design::InputDelay<2>{1.5 * kTs}, MeasurementFilter{design::lowpass_1st({.cutoff = 8.0})});
    }

    TEST_CASE("on a discrete plant the crossover and the margin are the sampled loop's, through the filter") {
        const auto plant = *discretize(kLag<double>, kTs);
        const auto lpf = design::lowpass<1>({.cutoff = kCutoff}, kTs);
        const auto res = design::pid(plant, design::LoopShape{.wc = kWc, .phase_margin = 55.0, .mode = PIDMode::PI}, MeasurementFilter{lpf}, design::Require{.phase_margin = 54});
        REQUIRE(res.success);
        CHECK(res.margins.phase_margin == doctest::Approx(55.0).epsilon(1e-6));
        CHECK(res.margins.gain_crossover == doctest::Approx(kWc).epsilon(1e-6));
    }

    TEST_CASE("the certified loop is the one the ticks run, a feedthrough read with the command before") {
        const auto lpf = design::lowpass<3>({.cutoff = 20.0}, kTs);
        const auto res = design::pid(design::Parallel{.Kp = 0.8, .Ki = 6.0}, kTs);
        const auto model = [](const auto& plant, const auto& filter) {
            return design::detail::filtered_model(plant, kTs, design::detail::Domain::sampled, design::detail::NoDelay{}, MeasurementFilter{filter}).law;
        };
        for (const auto& plant : {kLag<double>, kFed}) {
            for (const int ticks : {2, 3, 10, 100, 400}) {
                CHECK(run(res, LowPass{lpf}, *discretize(plant, kTs), ticks) == doctest::Approx(closed(res, model(plant, lpf), ticks)).epsilon(1e-9));
            }
        }
        // A continuous filter is sampled with the plant: no filter to tick.
        struct Wire {
            double step(double y) { return y; }
        };
        constexpr auto kRc = design::lowpass_1st({.cutoff = 20.0});
        const auto     analog = *discretize(*series(kFed, *kRc.tf.to_state_space()), kTs);
        CHECK(run(res, Wire{}, analog, 100) == doctest::Approx(closed(res, model(kFed, kRc), 100)).epsilon(1e-9));
    }

    TEST_CASE("a Require and loop_margins measure the loop with the filter in it") {
        const MeasurementFilter filter{design::lowpass<1>({.cutoff = kCutoff}, kTs)};
        const design::LoopShape spec{.wc = kWc, .phase_margin = 60.0, .mode = PIDMode::PI};
        const auto              res = design::pid(kLag<double>, kTs, spec, filter, design::Require{.phase_margin = 58});
        REQUIRE(res.success);
        CHECK(res.margins.phase_margin == design::loop_margins(kLag<double>, res, filter).phase_margin);
        CHECK(design::pid(kLag<double>, kTs, spec, filter, design::Require{.phase_margin = 62}).status == DesignStatus::margins_not_met);
        const auto tf = design::pid(TransferFunction{.num = {2.0}, .den = {1.0, 2.0}}, kTs, spec, filter, design::Require{.phase_margin = 58});
        CHECK(tf.margins.phase_margin == doctest::Approx(res.margins.phase_margin).epsilon(1e-9));

        // On an FOPDT the dead time and the filter are both exact: the same loop with the dead time as delay states.
        const design::FOPDT model{.K = 1.0, .L = 0.0125, .tau = 0.5};
        for (const auto& pi : {design::pid(model, kTs, design::SIMC{.tau_c = 0.1}, filter), design::pid(model, kTs, design::SIMC{.tau_c = 0.1})}) {
            const auto exact = design::loop_margins(model, pi, filter);
            const auto states = design::loop_margins(kLag<double>, pi, design::InputDelay<13>{model.L}, filter);
            REQUIRE(exact.success);
            CHECK(exact.phase_margin == doctest::Approx(states.phase_margin).epsilon(1e-6));
            CHECK(exact.Ms == doctest::Approx(states.Ms).epsilon(1e-6));
        }
        const auto carried = design::pid(model, kTs, design::SIMC{.tau_c = 0.1}, filter, design::Require{.phase_margin = 45});
        CHECK(carried.success);
        CHECK(carried.margins.phase_margin == design::loop_margins(model, carried, filter).phase_margin);

        // The report recomputes the same margins from the plant and the filter.
        std::ostringstream os;
        CHECK(analysis::write_report<float>(os, "filtered", res, kLag<double>, filter, design::Require{.phase_margin = 58}));

        // Any law on the output: an LQG that knows nothing of the filter.
        const auto lqg = design::state_feedback(kLag<double>, kTs, design::LQRCost{.Q = 100.0, .R = 1.0}, design::KalmanNoise{.Q = 1.0, .R = 1e-3});
        REQUIRE(lqg.success);
        CHECK(design::loop_margins(kLag<double>, lqg, filter).phase_margin < design::loop_margins(kLag<double>, lqg).phase_margin);
    }

    TEST_CASE("a margin that the filter's lag leaves no room for is refused") {
        // A PI at 6000 rad/s on a 10 kHz loop, 45° asked for: it has them unfiltered, and the filter takes 50° more than a PI can give back.
        constexpr StateSpace    coil{.A = {{-100.0}}, .B = {{1000.0}}, .C = {{1.0}}};
        const design::LoopShape fast{.wc = 6000.0, .phase_margin = 45.0, .mode = PIDMode::PI};
        CHECK(design::pid(coil, 1e-4, fast).success);
        CHECK(design::pid(coil, 1e-4, fast, MeasurementFilter{design::lowpass_1st({.cutoff = 800.0}, 1e-4)}).status == DesignStatus::not_placeable);
    }

    TEST_CASE("what a design refuses in a filter") {
        const design::LoopShape spec{.wc = kWc, .phase_margin = 50.0, .mode = PIDMode::PI};
        const auto              both = [&](const auto& filter, DesignStatus want) {
            CHECK(simc(1.0, 0.02, MeasurementFilter{filter}).status == want);
            CHECK(design::pid(kLag<double>, kTs, spec, MeasurementFilter{filter}).status == want);
        };
        both(design::lowpass<1>({.cutoff = 5.0}, 2.0 * kTs), DesignStatus::invalid_sample_time); // it runs at another period
        both(design::lowpass<1>({.cutoff = 5.0}, runtime_nan()), design::lowpass<1>({.cutoff = 5.0}, runtime_nan()).status);
        both(design::lowpass<1>({.cutoff = 900.0}, kTs), DesignStatus::invalid_parameter); // above Nyquist: the filter's own refusal
        both(design::lowpass<1>({.cutoff = -5.0}), DesignStatus::invalid_parameter);
        both(StateSpace{.A = {{runtime_nan()}}, .B = {{1.0}}, .C = {{1.0}}}, DesignStatus::invalid_parameter);
        both(StateSpace{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}, .Ts = runtime_nan()}, DesignStatus::invalid_sample_time);
        both(TransferFunction{.num = {1.0}, .den = {0.0, 1.0}}, DesignStatus::invalid_parameter);

        // A continuous filter cannot be sampled with a plant that is discrete already.
        const auto plant = *discretize(kLag<double>, kTs);
        CHECK(design::pid(plant, spec, MeasurementFilter{design::lowpass<1>({.cutoff = 5.0})}).status == DesignStatus::invalid_sample_time);

        // No dead time stands for a high-pass, which blocks DC, a filter that leads, or an unstable one.
        CHECK(simc(1.0, 0.02, MeasurementFilter{design::highpass_1st({.cutoff = 5.0}, kTs)}).status == DesignStatus::invalid_parameter);
        CHECK(simc(1.0, 0.02, MeasurementFilter{design::highpass_1st({.cutoff = 5.0})}).status == DesignStatus::invalid_parameter);
        CHECK(simc(1.0, 0.02, MeasurementFilter{TransferFunction{.num = {0.1, 1.0}, .den = {0.01, 1.0}}}).status == DesignStatus::invalid_parameter);
        CHECK(simc(1.0, 0.02, MeasurementFilter{StateSpace{.A = {{1.0}}, .B = {{1.0}}, .C = {{-1.0}}}}).status == DesignStatus::invalid_parameter);
        // An equalizer of 0 dB passes the reading as it is: no lag, to rounding.
        CHECK(simc(1.0, 0.02, MeasurementFilter{design::peaking({.frequency = 50.0, .gain_db = 0.0, .Q = 1.0}, kTs)}).gains.Kp == doctest::Approx(simc(1.0, 0.02).gains.Kp).epsilon(1e-9));
    }

    TEST_CASE("an estimator gains nothing from the model of a filter at Ts: the raw reading's estimate at best, and no design for a low-pass") {
        // R is the raw reading's variance, and its noise v also drives the filter's states x_f. With v written as
        // (y_f − C_f x_f)/D_f − C x, those states run on y_f alone, with no noise: x_f' = (A_f − B_f C_f/D_f) x_f + (B_f/D_f) y_f,
        // the filter's inverse, whose poles are the filter's zeros.
        const StateSpace cart{.A = Matrix{{1.0, 0.01}, {0.0, 1.0}}, .B = Matrix{{5e-5}, {0.01}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.01};
        const Matrix     Q = diag(1e-7, 5e-3);
        constexpr double kR = 1e-4;
        const auto       raw = design::kalman(cart, design::KalmanNoise{.Q = Q, .R = kR});
        const auto       through = [&](const StateSpace<1, 1, 1>& f) {
            const double        d = f.D(0, 0);
            StateSpace<3, 1, 1> sys{.Ts = cart.Ts};
            mat::block<2, 2>(sys.A, 0, 0) = cart.A;
            mat::block<2, 1>(sys.B, 0, 0) = cart.B;
            mat::block<1, 2>(sys.C, 0, 0) = cart.C * d;
            sys.A(2, 2) = f.A(0, 0) - (f.B(0, 0) * f.C(0, 0) / d);
            sys.C(0, 2) = f.C(0, 0);
            return design::kalman(sys, design::KalmanNoise{.Q = diag(Q(0, 0), Q(1, 1), 0.0), .R = d * d * kR});
        };
        REQUIRE(raw.success);
        const StateSpace<1, 1, 1> lag{.A = {{0.8}}, .B = {{1.0}}, .C = {{0.1}}, .D = {{0.5}}, .Ts = 0.01}; // its zero at 0.6
        const auto                undone = through(lag);
        REQUIRE(undone.success);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(undone.M(i, 0) * lag.D(0, 0) == doctest::Approx(raw.M(i, 0)).epsilon(1e-6));
            CHECK(undone.P(i, i) == doctest::Approx(raw.P(i, i)).epsilon(1e-6));
        }
        // A low-pass from the bilinear transform has its zero at z = −1, which no gain can make decay.
        CHECK(through(design::lowpass<1>({.cutoff = 5.0}, 0.01).to_state_space()).status == DesignStatus::bad_weights);
    }

    TEST_CASE("an analog filter ahead of an estimator goes in its plant, and the law's gain on the plant stays as it was") {
        const StateSpace cart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        const auto       plant = series(cart, *design::lowpass_1st({.cutoff = 5.0}).tf.to_state_space());
        REQUIRE(plant);
        const auto plain = design::state_feedback(cart, 0.01, design::LQRCost{.Q = diag(400.0, 1.0), .R = 0.01}, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-4});
        const auto read = design::state_feedback(*plant, 0.01, design::LQRCost{.Q = diag(400.0, 1.0, 0.0), .R = 0.01}, design::KalmanNoise{.Q = diag(0.0, 0.5, 0.0), .R = 1e-4});
        REQUIRE(plain.success);
        REQUIRE(read.success);
        CHECK(read.K(0, 0) == doctest::Approx(plain.K(0, 0)).epsilon(1e-9));
        CHECK(read.K(0, 1) == doctest::Approx(plain.K(0, 1)).epsilon(1e-9));
        CHECK(std::abs(read.K(0, 2)) < 1e-9 * plain.K(0, 0));
    }

    TEST_CASE("an FOPDT's loop with the filter has the same margins at compile time as at run time") {
        // checks/default_budget/fopdt_margins.cpp holds this design to g++'s default budget (#577).
        static constexpr auto kModel = design::FOPDT{.K = 0.1, .L = 0.02, .tau = 0.5};
        static constexpr auto kPi = [](const auto& model) {
            return design::pid(model, 0.01, design::SIMC{.tau_c = 0.15}, MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, 0.01)}, design::Require{.phase_margin = 45});
        };
        static constexpr auto kRes = kPi(kModel);
        static_assert(kRes);
        volatile double gain = kModel.K;
        const auto      res = kPi(design::FOPDT{.K = gain, .L = kModel.L, .tau = kModel.tau});
        REQUIRE(res.success);
        CHECK(res.margins.phase_margin == doctest::Approx(kRes.margins.phase_margin).epsilon(1e-12));
        CHECK(res.margins.gain_margin_db == doctest::Approx(kRes.margins.gain_margin_db).epsilon(1e-12));
        CHECK(res.margins.delay_margin == doctest::Approx(kRes.margins.delay_margin).epsilon(1e-12));
        CHECK(res.margins.Ms == doctest::Approx(kRes.margins.Ms).epsilon(1e-12));
        CHECK(res.margins.bandwidth == doctest::Approx(kRes.margins.bandwidth).epsilon(1e-12));
    }

    TEST_CASE("one cutoff sets the filter's taps and the law's gains, in constants of their Laws") {
        static constexpr auto kSlow = design::lowpass<1>({.cutoff = 5.0}, kTs);
        static constexpr auto kFast = design::lowpass<1>({.cutoff = 50.0}, kTs);
        static constexpr auto kPi = [](const auto& lpf) {
            return design::pid(design::FOPDT{.K = 1.0, .L = 0.02, .tau = 0.5}, kTs, design::SIMC{.tau_c = 0.05}, MeasurementFilter{lpf});
        };
        static constexpr auto kSlowPi = kPi(kSlow);
        static constexpr auto kFastPi = kPi(kFast);
        static_assert(kSlowPi.success && kFastPi.success);
        static_assert(kSlow.sections[0].b0 < kFast.sections[0].b0 && kSlowPi.gains.Kp < kFastPi.gains.Kp);
        // The law is the one without the option: the filter costs it nothing.
        static_assert(std::is_same_v<std::remove_cv_t<decltype(kSlowPi)>, design::PIDResult<double>>);
        static constinit Law<kSlowPi, float> law;
        static constinit Law<kSlow, float>   lpf;
        CHECK(law.step(1.0f, lpf.step(0.0f)) > 0.0f);
    }
}

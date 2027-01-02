// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/matrix/matrix.hpp"
#include "damp/power/fet_loss.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/thermal/derating.hpp"
#include "damp/thermal/junction.hpp"
#include "damp/thermal/network.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;
using namespace damp::thermal;

namespace {

/// A loss model of a user's own: one resistance for the whole inverter.
template<typename T>
struct LumpedLoss {
    T                         resistance{};
    [[nodiscard]] constexpr T loss(T i_rms, T /*v_dc*/, T /*tj*/) const { return i_rms * i_rms * resistance; }
};

/// The network's transfer function at a real s, C(sI − A)⁻¹B.
template<size_t N>
double gain_at(const StateSpace<N, 1, 1, double>& sys, double s) {
    const auto x = mat::solve((Matrix<N, N>::identity() * s) - sys.A, sys.B);
    return (sys.C * x.value())(0, 0);
}

} // namespace

TEST_SUITE("Thermal Derate") {

    TEST_CASE("derate_window ramps linearly between start and cutoff") {
        const auto d = derate_window(100.0, 120.0); // LUT1D, clamp extrapolation
        CHECK(d(80.0) == doctest::Approx(1.0));     // below start
        CHECK(d(100.0) == doctest::Approx(1.0));    // at start
        CHECK(d(110.0) == doctest::Approx(0.5));    // midpoint
        CHECK(d(120.0) == doctest::Approx(0.0));    // at cutoff
        CHECK(d(130.0) == doctest::Approx(0.0));    // above cutoff
    }

    TEST_CASE("a multi-segment derating curve interpolates each segment") {
        // Hold full current to 80°C, half-derate by 100°C, off by 120°C.
        const LUT1D<3, double> curve{.xs = {80.0, 100.0, 120.0}, .ys = {1.0, 0.5, 0.0}};
        CHECK(curve(90.0) == doctest::Approx(0.75));  // first segment midpoint
        CHECK(curve(110.0) == doctest::Approx(0.25)); // second segment midpoint
    }
}

TEST_SUITE("Thermal State-Space Models") {

    // Step a discrete junction-rise model under constant power P.
    template<size_t N>
    static double rise_after(const StateSpace<N, 1, 1, double>& sys, double P, int steps) {
        ColVec<N, double> x{};
        for (int k = 0; k < steps; ++k) {
            x = sys.A * x + sys.B * P;
        }
        return (sys.C * x)(0, 0);
    }

    TEST_CASE("Cauer single stage: ZOH samples the exact first-order response") {
        constexpr double R = 0.5;  // K/W
        constexpr double C = 0.01; // J/K -> tau = R*C = 5 ms
        constexpr double P = 100.0;
        constexpr double Ts = 1e-4;

        const auto sys = *discretize(*cauer_network(damp::array{R}, damp::array{C}), Ts, DiscretizationMethod::ZOH);

        // ZOH is exact for constant input: at t = 1 tau (50 steps) the rise is
        // exactly P*R*(1 - e^-1), not an Euler approximation.
        CHECK(rise_after(sys, P, 50) == doctest::Approx(P * R * (1.0 - std::exp(-1.0))).epsilon(1e-6));
        CHECK(rise_after(sys, P, 5000) == doctest::Approx(P * R).epsilon(1e-9)); // steady state
    }

    TEST_CASE("Cauer multi-stage steady state is P times total resistance") {
        const auto sys = *discretize(
            *cauer_network(damp::array{0.2, 0.3, 0.1}, damp::array{0.005, 0.02, 0.05}), 1e-4, DiscretizationMethod::ZOH
        );
        CHECK(rise_after(sys, 50.0, 200000) == doctest::Approx(50.0 * (0.2 + 0.3 + 0.1)).epsilon(1e-6));
    }

    TEST_CASE("Foster network steady state is P times total resistance") {
        // Datasheet form: (R_i, tau_i) pairs.
        const auto sys = *discretize(
            *foster_network(damp::array{0.4, 0.2}, damp::array{0.01, 0.1}), 1e-4, DiscretizationMethod::ZOH
        );
        CHECK(rise_after(sys, 30.0, 500000) == doctest::Approx(30.0 * (0.4 + 0.2)).epsilon(1e-6));
    }

    TEST_CASE("each network has the thermal impedance of its circuit") {
        // By hand from the circuits: a ladder's branches in series and in parallel, and Foster's sections in series.
        constexpr double R1 = 0.2;
        constexpr double R2 = 0.3;
        constexpr double C1 = 0.005;
        constexpr double C2 = 0.02;
        const auto       ladder = *cauer_network(damp::array{R1, R2}, damp::array{C1, C2});
        const auto       foster = *foster_network(damp::array{R1, R2}, damp::array{0.01, 0.1});
        for (const double s : {0.0, 20.0, 500.0, 1e4}) {
            CHECK(gain_at(ladder, s) == doctest::Approx(1.0 / ((s * C1) + (1.0 / (R1 + (1.0 / ((s * C2) + (1.0 / R2))))))).epsilon(1e-12));
            CHECK(gain_at(foster, s) == doctest::Approx((R1 / (1.0 + (s * 0.01))) + (R2 / (1.0 + (s * 0.1)))).epsilon(1e-12));
        }
    }

    TEST_CASE("models are constexpr (constinit-able)") {
        constexpr auto sys = *cauer_network(damp::array{0.5}, damp::array{0.01});
        static_assert(sys.is_continuous());
        static_assert(sys.B(0, 0) == 100.0); // 1/C
    }

    TEST_CASE("Foster tau <= 0 is refused") {
        static_assert(!foster_network(damp::array{0.4, 0.2}, damp::array{0.01, 0.0}));
        static_assert(!foster_network(damp::array{0.4, 0.2}, damp::array{-0.01, 0.1}));
    }

    TEST_CASE_TEMPLATE("Foster R that is not finite is refused, and a transfer path's negative term is kept", T, float, double) {
        for (const T bad : {damp::test::runtime_nan<T>(), damp::test::runtime_inf<T>()}) {
            CHECK_FALSE(foster_network(damp::array{static_cast<T>(0.4), bad}, damp::array{static_cast<T>(0.01), static_cast<T>(0.1)}));
        }
        constexpr auto transfer = *foster_network(damp::array{T{0.5}, T{-0.25}}, damp::array{T{1}, T{0.5}});
        static_assert(transfer.B(1, 0) == T{-0.5});
    }

    TEST_CASE("Cauer R or C <= 0 is refused") {
        static_assert(!cauer_network(damp::array{0.5}, damp::array{0.0}));
        static_assert(!cauer_network(damp::array{0.0}, damp::array{0.01}));
        CHECK_FALSE(cauer_network(damp::array{damp::test::runtime_nan<double>()}, damp::array{0.01}));
    }
}

TEST_SUITE("FET Loss Model") {

    TEST_CASE("conduction loss scales with I^2 * Rds * leg_count") {
        FETLossModel<double> m{.rds_on = 0.005, .leg_count = 3.0};
        // 3 legs * 10^2 * 0.005 = 1.5 W; no switching term configured.
        CHECK(m.loss(10.0, 48.0, 25.0) == doctest::Approx(3.0 * 100.0 * 0.005));
    }

    TEST_CASE("the model converts to another scalar, every field of it") {
        constexpr FETLossModel<double> m{.rds_on = 0.005, .rds_on_tempco = 0.005, .t_ref = 30.0, .switching_energy = 1e-4, .v_ref = 48.0, .i_ref = 10.0, .pwm_frequency = 20000.0, .leg_count = 1.0};
        constexpr auto                 f = m.as<float>();
        static_assert(damp::abs(static_cast<double>(f.loss(10.0F, 48.0F, 125.0F)) - m.loss(10.0, 48.0, 125.0)) < 1e-5);
    }

    TEST_CASE("rds_on tempco raises conduction loss with junction temperature") {
        FETLossModel<double> m{.rds_on = 0.005, .rds_on_tempco = 0.005, .t_ref = 25.0, .leg_count = 1.0};
        // At 125 C: rds = 0.005 * (1 + 0.005*100) = 0.0075.
        CHECK(m.loss(10.0, 48.0, 125.0) == doctest::Approx(100.0 * 0.0075));
    }

    TEST_CASE("switching loss scales with f_sw, energy, and operating point") {
        FETLossModel<double> m{
            .switching_energy = 1e-4,
            .v_ref = 48.0,
            .i_ref = 10.0,
            .pwm_frequency = 20000.0,
            .leg_count = 1.0
        };
        // f_sw * Esw * (Vdc/vref) * (i/iref) = 20000 * 1e-4 * 1 * 1 = 2 W (rds_on = 0).
        CHECK(m.loss(10.0, 48.0, 25.0) == doctest::Approx(2.0));
    }

    TEST_CASE("three-leg inverter conduction loss is 3·I²·R_ds (one device per leg conducts)") {
        // Synchronous FET leg: at any instant exactly one device carries the phase
        // current, so the leg dissipates I_rms²·R_ds over a fundamental.
        const FETLossModel<double> m{.rds_on = 0.005};
        CHECK(m.loss(10.0, 48.0, 25.0) == doctest::Approx(3.0 * 100.0 * 0.005));
    }
}

TEST_SUITE("Junction Estimator") {

    TEST_CASE("Tj settles to case temperature plus loss times thermal resistance") {
        FETLossModel<double> loss{.rds_on = 0.01, .leg_count = 1.0}; // P = i^2 * 0.01
        const auto           sys = *discretize(*cauer_network(damp::array{0.8}, damp::array{0.02}), 1e-4, DiscretizationMethod::ZOH);
        JunctionEstimator    est{loss, sys};

        for (int k = 0; k < 100000; ++k) {
            est.step(20.0, 48.0, 40.0); // i_rms=20 -> P = 400 * 0.01 = 4 W, case = 40 °C
        }
        // Tj -> case + P * Rth = 40 + 4 * 0.8 = 43.2 °C.
        CHECK(est.junction_temperature() == doctest::Approx(43.2).epsilon(1e-6));
    }

    TEST_CASE("Tj exceeds the measured case under load") {
        FETLossModel<double> loss{.rds_on = 0.02, .leg_count = 3.0};
        const auto           sys = *discretize(
            *cauer_network(damp::array{0.3, 0.4}, damp::array{0.01, 0.05}), 1e-3, DiscretizationMethod::ZOH
        );
        JunctionEstimator est{loss, sys};
        for (int k = 0; k < 50; ++k) {
            est.step(15.0, 48.0, 60.0);
        }
        CHECK(est.junction_temperature() > 60.0); // hotter than the case NTC reads
    }

    TEST_CASE_TEMPLATE("the estimate and its derating run at compile time", T, float, double) {
        static constexpr auto sampled = *discretize(*foster_network(damp::array{0.4, 0.2}, damp::array{0.01, 0.1}), 1e-3, DiscretizationMethod::ZOH);
        constexpr T           tj = [] {
            JunctionEstimator est{FETLossModel<T>{.rds_on = static_cast<T>(0.01), .leg_count = T{1}}, sampled.template as<T>()};
            est.step(T{20}, T{48}, T{40}); // 4 W for 1 ms
            return est.step(T{20}, T{48}, T{40});
        }();
        // 4 W for 2 ms through each section: 4·(0.4·(1 − e^{−0.2}) + 0.2·(1 − e^{−0.02})) = 0.30588 K
        CHECK(tj == doctest::Approx(40.30588).epsilon(1e-6));
        static_assert(Derating<2, T>{derate_window(T{30}, T{50}), T{60}}.evaluate(tj).ok);
    }

    TEST_CASE("runs on a loss model of your own") {
        LumpedLoss<double> loss{.resistance = 0.01}; // P = i^2 * 0.01
        const auto         sys = *discretize(*cauer_network(damp::array{0.8}, damp::array{0.02}), 1e-4, DiscretizationMethod::ZOH);
        JunctionEstimator  est{loss, sys};
        for (int k = 0; k < 100000; ++k) {
            est.step(20.0, 48.0, 40.0); // P = 400 * 0.01 = 4 W
        }
        CHECK(est.junction_temperature() == doctest::Approx(43.2).epsilon(1e-6)); // 40 + 4*0.8
    }

    TEST_CASE_TEMPLATE("an estimator that cannot run derates fully: it never reads as a cool junction", T, float, double) {
        const Derating<2, T> lim{derate_window(T{100}, T{120}), T{125}};
        const Derating<2, T> no_limits{}; // no curve and no fault threshold of its own
        const auto           refused = [&](auto est) {
            CHECK_FALSE(est.valid());
            for (const T tj : {est.junction_temperature(), est.step(T{100}, T{48}, T{40}), est.step(T{100}, T{48}, T{40})}) {
                CHECK(lim.evaluate(tj).scale == T{0});
                CHECK_FALSE(lim.evaluate(tj).ok);
                CHECK(no_limits.evaluate(tj).scale == T{0});
                CHECK_FALSE(no_limits.evaluate(tj).ok);
            }
            est.reset(T{25});
            CHECK_FALSE(lim.evaluate(est.junction_temperature()).ok); // a reset does not make it a reading
        };
        using Estimator = JunctionEstimator<1, T, LumpedLoss<T>>;
        const LumpedLoss<T> loss{.resistance = static_cast<T>(0.03)}; // 300 W at 100 A
        refused(Estimator{});

        StateSpace<1, 1, 1, T> net{.A = Matrix{{static_cast<T>(0.9)}}, .B = Matrix{{static_cast<T>(0.05)}}, .C = Matrix{{T{1}}}, .Ts = static_cast<T>(0.01)};
        CHECK(Estimator{loss, net}.valid());
        volatile T period{0}; // at run time: a continuous network, as the builders return it
        net.Ts = period;
        refused(Estimator{loss, net});
        period = -T{1};
        net.Ts = period;
        refused(Estimator{loss, net});
        net.Ts = damp::test::runtime_nan<T>();
        refused(Estimator{loss, net});
        net.Ts = static_cast<T>(0.01);
        net.B(0, 0) = damp::test::runtime_nan<T>();
        refused(Estimator{loss, net});
    }

    TEST_CASE_TEMPLATE("a reading that is not finite does not stay in the estimate", T, float, double) {
        const auto sys = discretize(*cauer_network(damp::array{0.8}, damp::array{0.02}), 1e-4, DiscretizationMethod::ZOH)->as<T>();

        JunctionEstimator<1, T, LumpedLoss<T>> est{{.resistance = static_cast<T>(0.01)}, sys};
        for (int k = 0; k < 1000; ++k) {
            est.step(T{20}, T{48}, T{40});
        }
        const T before = est.junction_temperature();
        CHECK(est.step(damp::test::runtime_nan<T>(), T{48}, T{40}) == before); // the rise holds
        const Derating<2, T> lim{derate_window(T{100}, T{120}), T{125}};
        CHECK_FALSE(lim.evaluate(est.step(T{20}, T{48}, damp::test::runtime_nan<T>())).ok); // a lost NTC is a fault
        const T after = est.step(T{20}, T{48}, T{40});
        CHECK(damp::isfinite(after));
        CHECK(after >= before);
    }

    TEST_CASE_TEMPLATE("a lost case reading does not stop the rise: it heats as with every reading", T, float, double) {
        const auto sys = discretize(*cauer_network(damp::array{0.8}, damp::array{0.02}), 1e-4, DiscretizationMethod::ZOH)->as<T>();
        const auto run = [&](const FETLossModel<T>& loss, T lost) {
            JunctionEstimator est{loss, sys};
            for (int k = 0; k < 20; ++k) {
                const T tj = est.step(T{20}, T{48}, (k >= 5 && k < 8) ? lost : T{25});
                CHECK(damp::isfinite(tj) == damp::isfinite((k >= 5 && k < 8) ? lost : T{25}));
                CHECK(damp::isfinite(est.junction_temperature()) == damp::isfinite(tj)); // the accessor shows the fault too
            }
            return est.junction_temperature();
        };
        const FETLossModel<T> flat{.rds_on = static_cast<T>(0.01)};
        CHECK(run(flat, damp::test::runtime_nan<T>()) == run(flat, T{25}));
        FETLossModel<T> warm = flat;
        warm.rds_on_tempco = static_cast<T>(0.004); // the loss holds its temperature for three ticks
        CHECK(run(warm, damp::test::runtime_nan<T>()) == doctest::Approx(run(warm, T{25})).epsilon(1e-3));
    }
}

TEST_SUITE("Thermal Limits") {

    TEST_CASE("derates over the curve and faults past fault_temp") {
        // Window 100->120 °C, hard fault at 125 °C.
        Derating<2, double> lim{derate_window(100.0, 120.0), 125.0};

        CHECK(lim.evaluate(90.0).scale == doctest::Approx(1.0));
        CHECK(lim.evaluate(110.0).scale == doctest::Approx(0.5));
        CHECK(lim.evaluate(120.0).scale == doctest::Approx(0.0));

        CHECK(lim.evaluate(120.0).ok);       // below fault_temp
        CHECK(lim.evaluate(125.0).ok);       // exactly fault_temp
        CHECK_FALSE(lim.evaluate(126.0).ok); // past fault_temp
    }

    TEST_CASE("default-constructed limits never derate or fault") {
        Derating<2, double> lim{};
        CHECK(lim.evaluate(1000.0).scale == doctest::Approx(1.0));
        CHECK(lim.evaluate(1000.0).ok);
    }

    TEST_CASE_TEMPLATE("non-finite temperature disarms the limits", T, float, double) {
        Derating<2, T> lim{derate_window(T{100}, T{120}), T{125}};

        T nan{};
        T inf{};
        if constexpr (damp::is_same_v<T, float>) {
            volatile uint32_t nan_bits = 0x7fc00000U;
            volatile uint32_t inf_bits = 0x7f800000U;
            nan = damp::bit_cast<float>(static_cast<uint32_t>(nan_bits));
            inf = damp::bit_cast<float>(static_cast<uint32_t>(inf_bits));
        } else {
            volatile uint64_t nan_bits = 0x7ff8000000000000ULL;
            volatile uint64_t inf_bits = 0x7ff0000000000000ULL;
            nan = damp::bit_cast<double>(static_cast<uint64_t>(nan_bits));
            inf = damp::bit_cast<double>(static_cast<uint64_t>(inf_bits));
        }

        const auto from_nan = lim.evaluate(nan);
        CHECK(from_nan.scale == T{0});
        CHECK_FALSE(from_nan.ok);

        const auto from_inf = lim.evaluate(inf);
        CHECK(from_inf.scale == T{0});
        CHECK_FALSE(from_inf.ok);

        CHECK(lim.evaluate(T{90}).ok);        // finite, below fault
        CHECK_FALSE(lim.evaluate(T{126}).ok); // finite, above fault

        Derating<2, T> bad_fault{derate_window(T{100}, T{120}), nan};
        const auto     from_bad_fault = bad_fault.evaluate(T{90});
        CHECK(from_bad_fault.scale == T{0});
        CHECK_FALSE(from_bad_fault.ok);
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_dcdc_models.cpp
 * @brief The DC-DC converters' averaged models (#469), each against a switched simulation of its circuit
 *        (switched_converter.hpp), at rest at its operating point, and as the plant of the designs.
 */

#include <cstddef>
#include <string>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/trim.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/buck.hpp"
#include "damp/power/buck_boost.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/zeta.hpp"
#include "damp/systems/zeros.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "switched_converter.hpp"

using namespace damp;
using namespace damp::power;

namespace {

constexpr double kTs = 5e-6; // 200 kHz

constexpr BuckModel                kBuck{.L = 100e-6, .C = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr BoostModel               kBoost{.L = 100e-6, .C = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr BuckBoostModel           kBuckBoost{.L = 100e-6, .C = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr FourSwitchBuckBoostModel kFourSwitch{.L = 100e-6, .C = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr CukModel                 kCuk{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr SEPICModel               kSepic{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr ZetaModel                kZeta{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};

/// The inductors of a model, whose currents are its first states.
template<size_t NX>
constexpr size_t kInductors = NX / 2;

/// Runs @p check on each model, its circuit, and two output voltages it reaches, the second the lower.
template<typename Check>
void each_converter(const Check& check) {
    check("buck", kBuck, test::buck_circuit(kBuck), 16.0, 8.0);
    check("boost", kBoost, test::boost_circuit(kBoost), 48.0, 30.0);
    check("buck-boost", kBuckBoost, test::buck_boost_circuit(kBuckBoost), 36.0, 12.0);
    check("four-switch, boost to buck", kFourSwitch, test::four_switch_circuit(kFourSwitch), 36.0, 12.0);
    check("four-switch, both legs", kFourSwitch, test::four_switch_circuit(kFourSwitch), 25.0, 22.8);
    check("Ćuk", kCuk, test::cuk_circuit(kCuk), 36.0, 12.0);
    check("SEPIC", kSepic, test::sepic_circuit(kSepic), 36.0, 12.0);
    check("Zeta", kZeta, test::zeta_circuit(kZeta), 36.0, 12.0);
}

/// The worst difference of the period averages, switched from averaged, as a share of the state's own travel in the run.
template<typename Model, typename Circuit, size_t NX, size_t NU>
struct Gap {
    double worst{};   ///< Over the states and the periods
    double i_least{}; ///< The least total inductor current in the run

    Gap(const Model& model, const Circuit& circuit, const ColVec<NX>& x0, const ColVec<NU>& d, double Ts, double span) {
        constexpr size_t NL = kInductors<NX>;
        ColVec<NX>       x_switched = x0;
        ColVec<NX>       x_averaged = x0;
        ColVec<NX>       gap{};
        ColVec<NX>       travel{};
        i_least = 1e9;
        for (int k = 0; k < static_cast<int>(span / Ts); ++k) {
            const auto switched = test::switched_period<NL>(circuit, x_switched, d, Ts);
            const auto averaged = test::averaged_period<NL>(model, x_averaged, d, Ts);
            x_switched = switched.x;
            x_averaged = averaged.x;
            i_least = damp::min(i_least, switched.i_least);
            for (size_t i = 0; i < NX; ++i) {
                gap[i] = damp::max(gap[i], damp::abs(switched.average[i] - averaged.average[i]));
                travel[i] = damp::max(travel[i], damp::abs(averaged.average[i] - x0[i]));
            }
        }
        for (size_t i = 0; i < NX; ++i) {
            worst = damp::max(worst, gap[i] / travel[i]);
        }
    }
};

/// The output x[i] of a model.
template<size_t NX, size_t NU>
struct State {
    size_t              i{};
    constexpr ColVec<1> operator()(const ColVec<NX>& x, const ColVec<NU>& /*u*/) const { return ColVec{x[i]}; }
};

/// The finite zeros from the duty to the output voltage, at the output voltage @p v_out.
template<typename Model>
auto voltage_zeros(const Model& model, double v_out) {
    const auto       op = model.rest_point(v_out);
    constexpr size_t NX = decltype(op)::states;
    const auto       zeros = transmission_zeros(design::linearize(model, State<NX, 1>{NX - 1}, op).to_state_space());
    REQUIRE(zeros.success);
    return zeros;
}

/// Runs @p tick, from the state to the duties, on the switched circuit from 10 % below its rest point, for 20 ms; the last period's average.
template<typename Tick, typename Circuit, size_t NX>
ColVec<NX> regulated(Tick tick, const Circuit& circuit, const ColVec<NX>& x_op) {
    auto run = test::PeriodRun<NX>{.x = ColVec{x_op * 0.9}};
    for (int k = 0; k < 4000; ++k) {
        run = test::switched_period<kInductors<NX>>(circuit, run.x, tick(run.x.template as<float>()).template as<double>(), kTs);
    }
    return run.average;
}

/// Every duty in [0, 1].
template<size_t NU>
consteval auto duty_range() {
    if constexpr (NU == 1) {
        return design::ActuatorLimits{.lower = 0.0, .upper = 1.0};
    } else {
        return design::ActuatorLimits{.lower = {0.0, 0.0}, .upper = {1.0, 1.0}};
    }
}

/// The three design families on @p kModel at @p kVout, designed at compile time and deployed in float on its switched circuit.
template<auto kModel, double kVout, typename Circuit>
void regulates(const Circuit& circuit) {
    constexpr auto   op = kModel.rest_point(kVout);
    constexpr size_t NX = op.states;
    constexpr size_t NU = op.inputs;
    constexpr auto   plant = design::linearize(kModel, op); // y = x
    static_assert(plant.success && plant.at_rest());
    const auto holds = [&op](const std::string& law, const ColVec<NX>& x) {
        INFO("law: ", law);
        for (size_t i = 0; i < NX; ++i) {
            CHECK(x[i] == doctest::Approx(op.x[i]).epsilon(5e-3));
        }
    };

    constexpr auto lqr = design::state_feedback(plant, kTs, design::LQRCost{.Q = Matrix<NX, NX>::identity(), .R = Matrix<NU, NU>::identity() * 100.0}, duty_range<NU>());
    static_assert(lqr.success);
    LQR lqr_law{lqr.template as<float>()};
    holds("LQR", regulated([&](const ColVec<NX, float>& x) { return ColVec<NU, float>{lqr_law.step(x)}; }, circuit, op.x));

    // .Rdu weighs the duty's rate: 1/(1e4 per second)², the whole range in 100 µs
    constexpr auto mpc = design::mpc<10, 2>(
        plant, kTs, design::MPCCost{.Qy = Matrix<NX, NX>::identity(), .Rdu = Matrix<NU, NU>::identity() * 1e-8, .Ru = Matrix<NU, NU>::identity()}, duty_range<NU>()
    );
    static_assert(mpc.success);
    MPC mpc_law{mpc.template as<float>()};
    holds("MPC", regulated([&](const ColVec<NX, float>& x) { return ColVec<NU, float>{mpc_law.step(x)}; }, circuit, op.x));

    if constexpr (NU == 1) { // the current loop, by the classical route
        constexpr auto current = design::linearize(kModel, State<NX, 1>{0}, op);
        constexpr auto pid = design::pid(current, kTs, design::LoopShape{.crossover = 3e4, .mode = PIDMode::PI}, duty_range<1>());
        static_assert(pid.success);
        PIController pid_law{pid.template as<float>()};
        holds("PID", regulated([&](const ColVec<NX, float>& x) { return ColVec{pid_law.step(static_cast<float>(op.x[0]), x[0])}; }, circuit, op.x));
    }
}

} // namespace

TEST_SUITE("DC-DC converter models") {

    TEST_CASE("the model is its circuit with each switch's interval weighed by its share of the period") {
        // Exact at any state, at rest or not, with the output discharged, and with one that rang past 0
        each_converter([](const std::string& name, const auto& model, const auto& circuit, double high, double /*low*/) {
            INFO("converter: ", name);
            const auto       op = model.rest_point(high);
            constexpr size_t NX = decltype(op)::states;
            constexpr size_t NU = decltype(op)::inputs;
            for (const double scale : {1.0, 0.0, -0.3}) {
                ColVec<NX> x = op.x;
                x[0] += 2.0;
                x[NX - 1] *= scale;
                for (const double d1 : {0.0, 0.3, 1.0}) {
                    for (const double d3 : {0.0, 0.6, 1.0}) {
                        ColVec<NU> d{};
                        d[0] = d1;
                        d[NU - 1] = (NU == 1) ? d1 : d3;
                        ColVec<NX> weighed{};
                        for (const bool q1 : {false, true}) {
                            if constexpr (NU == 1) {
                                weighed += circuit(x, test::Switch{q1}) * (q1 ? d1 : 1.0 - d1);
                            } else {
                                for (const bool q3 : {false, true}) {
                                    weighed += circuit(x, test::TwoLegs{q1, q3}) * ((q1 ? d1 : 1.0 - d1) * (q3 ? d3 : 1.0 - d3));
                                }
                            }
                        }
                        const ColVec<NX> dx = model(x, d);
                        for (size_t i = 0; i < NX; ++i) {
                            CHECK(dx[i] == doctest::Approx(weighed[i]).epsilon(1e-12).scale(1e6)); // ẋ is of order 1e5
                        }
                    }
                }
            }
        });
    }

    TEST_CASE("steady state: the switched circuit's average stays at the rest point") {
        each_converter([](const std::string& name, const auto& model, const auto& circuit, double high, double low) {
            INFO("converter: ", name);
            for (const double v_out : {high, low}) {
                CAPTURE(v_out);
                const auto       op = model.rest_point(v_out);
                constexpr size_t NX = decltype(op)::states;
                auto             run = test::PeriodRun<NX>{.x = op.x};
                ColVec<NX>       mean{};
                for (int k = 0; k < 4000; ++k) { // 20 ms, 18 time constants of R·C
                    run = test::switched_period<kInductors<NX>>(circuit, run.x, op.u, kTs);
                    mean += (k < 2000) ? ColVec<NX>{} : ColVec<NX>{run.average / 2000.0};
                    REQUIRE(run.i_least > 0.0); // continuous conduction: a diode would do the same
                }
                CHECK(mean[NX - 1] == doctest::Approx(v_out).epsilon(1e-3));
                for (size_t i = 0; i < NX; ++i) {
                    CHECK(mean[i] == doctest::Approx(op.x[i]).epsilon(1e-3));
                }
            }
        });
    }

    TEST_CASE("a duty step: the switched averages follow the model, and the rest shrinks as the period squared") {
        each_converter([](const std::string& name, const auto& model, const auto& circuit, double high, double low) {
            INFO("converter: ", name);
            const auto from = model.rest_point(low);
            const auto d = ColVec{from.u + ((model.rest_point(high).u - from.u) * 0.1)};
            const Gap  gap{model, circuit, from.x, d, kTs, 3e-3};
            const Gap  half{model, circuit, from.x, d, 0.5 * kTs, 3e-3};
            CAPTURE(gap.worst);
            CHECK(gap.i_least > 0.0);
            CHECK(gap.worst < 0.01);
            CHECK(half.worst < gap.worst / 3.0); // a wrong term would stay
        });
    }

    TEST_CASE("power that flows back: the model holds while the current is negative, with every switch driven") {
        each_converter([](const std::string& name, const auto& model, const auto& circuit, double high, double low) {
            INFO("converter: ", name);
            // From the higher voltage to the lower one's duty: the output discharges into the input
            const ColVec d = model.rest_point(low).u;
            const Gap    gap{model, circuit, model.rest_point(high).x, d, kTs, 3e-3};
            const Gap    half{model, circuit, model.rest_point(high).x, d, 0.5 * kTs, 3e-3};
            CAPTURE(gap.worst);
            if (high > 1.2 * low) {
                CHECK(gap.i_least < 0.0);
            }
            CHECK(gap.worst < 0.01);
            CHECK(half.worst < gap.worst / 3.0);
        });
    }

    TEST_CASE("each rest point is at rest, in double and float") {
        const auto check = [](const auto& model, double v_out) {
            const auto lin = design::linearize(model, model.rest_point(v_out));
            CHECK(lin.success);
            CHECK(lin.at_rest());
            CHECK(lin.operating_point.x[decltype(lin)::Tolerance::states - 1] == v_out);
            const auto modelf = model.template as<float>();
            CHECK(design::linearize(modelf, modelf.rest_point(static_cast<float>(v_out))).at_rest());
        };
        each_converter([&](const std::string& name, const auto& model, const auto& /*circuit*/, double high, double low) {
            INFO("converter: ", name);
            check(model, high);
            check(model, low);
            if constexpr (!damp::is_same_v<damp::remove_cvref_t<decltype(model)>, BoostModel<double>>) { // whose output is never below its input
                check(model, 0.0);
            }
        });
    }

    TEST_CASE("a voltage past the map's duty limits gives no rest point, and a design on it is refused") {
        constexpr FourSwitchBuckBoostMap<double> map{.duty_limits = {.lower = 0.5, .upper = 0.95}};
        const auto                               lin = design::linearize(kFourSwitch, kFourSwitch.rest_point(60.0, map)); // d₃ = 0.4
        CHECK_FALSE(lin.at_rest());
        CHECK(design::state_feedback(lin, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}).status == design::DesignStatus::not_at_rest);
        CHECK(design::linearize(kFourSwitch, kFourSwitch.rest_point(40.0, map)).at_rest());
    }

    TEST_CASE("design::trim finds the same point") {
        const auto op = kBoost.rest_point(48.0);
        const auto held = design::trim(kBoost, design::OperatingPoint{.x = {15.0, 40.0}, .u = op.u}, design::FixedInputs{0});
        REQUIRE(held.success);
        CHECK(held.operating_point.x[0] == doctest::Approx(op.x[0]));
        CHECK(held.operating_point.x[1] == doctest::Approx(48.0));
    }

    TEST_CASE("the right-half-plane zero of a boost, a buck-boost, and a four-switch in boost is the textbook's") {
        // Erickson and Maksimović, §8.2, Table 8.2: D'²R/L and D'²R/(D·L), and none on a buck
        CHECK(voltage_zeros(kBuck, 12.0).n_zeros == 0);
        for (const double v_out : {30.0, 48.0, 90.0}) {
            const double off = 24.0 / v_out;
            const auto   boost = voltage_zeros(kBoost, v_out);
            REQUIRE(boost.n_zeros == 1);
            CHECK(boost.zeros[0].real() == doctest::Approx(off * off * 5.0 / 100e-6));

            const double d = v_out / (24.0 + v_out);
            const auto   buck_boost = voltage_zeros(kBuckBoost, v_out);
            REQUIRE(buck_boost.n_zeros == 1);
            CHECK(buck_boost.zeros[0].real() == doctest::Approx((1.0 - d) * (1.0 - d) * 5.0 / (d * 100e-6)));

            // The boost leg alone, past the transition
            const auto op = kFourSwitch.rest_point(v_out);
            const auto boost_leg = [&op](const ColVec<2>& x, const ColVec<1>& d3) {
                return kFourSwitch(x, ColVec{op.u[0], d3[0]});
            };
            const auto four_switch = transmission_zeros(
                design::linearize(boost_leg, State<2, 1>{1}, design::OperatingPoint{.x = op.x, .u = ColVec{op.u[1]}}).to_state_space()
            );
            REQUIRE(four_switch.n_zeros == 1);
            CHECK(op.u[0] == 1.0);
            CHECK(four_switch.zeros[0].real() == doctest::Approx(off * off * 5.0 / 100e-6));
        }
    }

    TEST_CASE("the zeros of the four-state models") {
        // A Ćuk's and a Zeta's, with the output held still by hand: L₁C₁s² − (D²L₁/(D'R))s + D' = 0
        for (const double v_out : {12.0, 48.0}) {
            const double d = v_out / (24.0 + v_out);
            const double sum = d * d / ((1.0 - d) * 5.0 * 10e-6);
            const double product = (1.0 - d) / (100e-6 * 10e-6);
            for (const auto& z : {voltage_zeros(kCuk, v_out), voltage_zeros(kZeta, v_out)}) {
                REQUIRE(z.n_zeros == 2);
                CHECK(z.zeros[0].real() > 0.0);
                CHECK(z.zeros[1].real() > 0.0);
                CHECK((z.zeros[0] + z.zeros[1]).real() == doctest::Approx(sum));
                CHECK((z.zeros[0] * z.zeros[1]).real() == doctest::Approx(product));
            }
            // A SEPIC's by the same hand, with V = vₒ/D the switch's voltage while it is open and I = vₒ/(R·D') the diode's
            // current, whose intervals give (I·s/D' − V(1/L₁ + 1/L₂))(C₁s² + D'²/L₁ + D²/L₂) + V·k² − k·I·s = 0 with k = D'/L₁ − D/L₂
            const double off = 1.0 - d;
            const double v = v_out / d;
            const double i = v_out / (5.0 * off);
            const double k = (off / 100e-6) - (d / 150e-6);
            const auto   sepic = voltage_zeros(kSepic, v_out);
            REQUIRE(sepic.n_zeros == 3);
            int right = 0;
            for (size_t n = 0; n < 3; ++n) {
                const auto s = sepic.zeros[n];
                const auto lc = (s * s * 10e-6) + ((off * off / 100e-6) + (d * d / 150e-6));
                const auto residual = (((s * (i / off)) - (v * ((1.0 / 100e-6) + (1.0 / 150e-6)))) * lc) + (v * k * k) - (s * (k * i));
                CHECK(damp::abs(residual) < 1e-6 * v * k * k);
                right += (s.imag() == 0.0 && s.real() > 0.0) ? 1 : 0;
            }
            CHECK(right == 1);
        }
    }

    TEST_CASE("a longer duty first lowers the output of the boost family, on the switched circuits") {
        each_converter([](const std::string& name, const auto& model, const auto& circuit, double high, double /*low*/) {
            INFO("converter: ", name);
            const auto       op = model.rest_point(high);
            constexpr size_t NX = decltype(op)::states;
            constexpr size_t NU = decltype(op)::inputs;
            ColVec           d = op.u;
            d[NU - 1] += (NU == 1) ? 0.02 : -0.02; // the boost leg's high side is the complement
            ColVec<NX> x = op.x;
            for (int k = 0; k < 4; ++k) {
                x = test::switched_period<kInductors<NX>>(circuit, x, d, kTs).x;
            }
            const bool boosts = damp::is_same_v<decltype(model), const BoostModel<double>&> || damp::is_same_v<decltype(model), const BuckBoostModel<double>&>
                             || damp::is_same_v<decltype(model), const SEPICModel<double>&> || damp::is_same_v<decltype(model), const FourSwitchBuckBoostModel<double>&>;
            CHECK((x[NX - 1] < op.x[NX - 1]) == boosts);
        });
    }

    TEST_CASE("state feedback, MPC, and PID take every model at compile time, and their float laws regulate the switched circuit") {
        regulates<kBuck, 12.0>(test::buck_circuit(kBuck));
        regulates<kBoost, 48.0>(test::boost_circuit(kBoost));
        regulates<kBuckBoost, 12.0>(test::buck_boost_circuit(kBuckBoost));
        regulates<kFourSwitch, 25.0>(test::four_switch_circuit(kFourSwitch));
        regulates<kCuk, 12.0>(test::cuk_circuit(kCuk));
        regulates<kSepic, 12.0>(test::sepic_circuit(kSepic));
        regulates<kZeta, 12.0>(test::zeta_circuit(kZeta));
    }
}

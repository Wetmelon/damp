// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_dcdc_maps.cpp
 * @brief The DC-DC converters' duty maps (#469): the voltage each says it applies against a switched
 *        period of every circuit it serves (switched_converter.hpp), its limits, and readings it cannot use.
 */

#include <string>

#include "damp/backend.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/buck.hpp"
#include "damp/power/buck_boost.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/zeta.hpp"
#include "damp/systems/transfer_function.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "switched_converter.hpp"

using namespace damp;
using namespace damp::power;

namespace {

constexpr double kTs = 5e-6;
constexpr double kVin = 24.0;

// Capacitors so large that their voltages stand still over a few periods, as a map's readings do over one
constexpr BuckModel                kBuck{.L = 100e-6, .C = 10.0, .R = 5.0, .v_in = kVin};
constexpr BoostModel               kBoost{.L = 100e-6, .C = 10.0, .R = 5.0, .v_in = kVin};
constexpr BuckBoostModel           kBuckBoost{.L = 100e-6, .C = 10.0, .R = 5.0, .v_in = kVin};
constexpr FourSwitchBuckBoostModel kFourSwitch{.L = 100e-6, .C = 10.0, .R = 5.0, .v_in = kVin};
constexpr CukModel                 kCuk{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10.0, .C2 = 10.0, .R = 5.0, .v_in = kVin};
constexpr SEPICModel               kSepic{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10.0, .C2 = 10.0, .R = 5.0, .v_in = kVin};
constexpr ZetaModel                kZeta{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10.0, .C2 = 10.0, .R = 5.0, .v_in = kVin};

/// The inductances of a model, in the order of its currents.
template<typename Model>
auto inductances(const Model& model) {
    if constexpr (requires { model.L1; }) {
        return ColVec{model.L1, model.L2};
    } else {
        return ColVec{model.L};
    }
}

/// Runs @p check on each map in @p T, with each converter it serves, its circuit, and an output voltage.
template<typename T, typename Check>
void each_map(const Check& check) {
    check("buck", BuckMap<T>{}, kBuck, test::buck_circuit(kBuck), 9.0);
    check("boost", BoostMap<T>{}, kBoost, test::boost_circuit(kBoost), 60.0);
    check("buck-boost", BuckBoostMap<T>{}, kBuckBoost, test::buck_boost_circuit(kBuckBoost), 15.0);
    check("four-switch, buck", FourSwitchBuckBoostMap<T>{}, kFourSwitch, test::four_switch_circuit(kFourSwitch), 12.0);
    check("four-switch, both legs", FourSwitchBuckBoostMap<T>{}, kFourSwitch, test::four_switch_circuit(kFourSwitch), 25.0);
    check("four-switch, boost", FourSwitchBuckBoostMap<T>{}, kFourSwitch, test::four_switch_circuit(kFourSwitch), 40.0);
    check("Ćuk", BuckBoostMap<T>{}, kCuk, test::cuk_circuit(kCuk), 15.0);
    check("SEPIC", BuckBoostMap<T>{}, kSepic, test::sepic_circuit(kSepic), 15.0);
    check("Zeta", BuckBoostMap<T>{}, kZeta, test::zeta_circuit(kZeta), 15.0);
}

} // namespace

TEST_SUITE("DC-DC duty maps") {

    TEST_CASE_TEMPLATE("over a switched period, every inductor gets the voltage the map says it applies", T, float, double) {
        each_map<T>([](const std::string& name, const auto& map, const auto& model, const auto& circuit, double v_out) {
            INFO("converter: ", name);
            const ColVec     x0 = model.rest_point(v_out).x;
            const auto       L = inductances(model);
            constexpr size_t NL = decltype(L)::rows();
            int              clipped = 0;
            int              unclipped = 0;
            for (const double v_cmd : {-100.0, -20.0, -3.0, 0.0, 3.0, 8.0, 100.0}) {
                CAPTURE(v_cmd);
                const auto out = map.modulate({.v = static_cast<T>(v_cmd)}, {.i = static_cast<T>(x0[0]), .v_in = static_cast<T>(kVin), .v_out = static_cast<T>(v_out)});
                const auto d = out.duties.template as<double>();
                const auto end = test::switched_period<NL>(circuit, x0, d, kTs).x;
                for (size_t j = 0; j < NL; ++j) {
                    const double v = L[j] * (end[j] - x0[j]) / kTs;
                    CHECK(v == doctest::Approx(static_cast<double>(out.v_sat)).epsilon(1e-5).scale(kVin));
                }
                if (out.clipped) {
                    ++clipped;
                    CHECK(damp::abs(static_cast<double>(out.v_sat)) < damp::abs(v_cmd)); // less than asked, on the same side
                    CHECK(static_cast<double>(out.v_sat) * v_cmd > 0.0);
                } else {
                    ++unclipped;
                    CHECK(out.v_sat == static_cast<T>(v_cmd)); // the command itself
                }
            }
            CHECK(clipped >= 2); // ±100 V
            CHECK(unclipped >= 3);
        });
    }

    TEST_CASE("the duty at rest is the model's, and the limits hold it") {
        constexpr DCDCFeedback<double> y{.i = 0.0, .v_in = 24.0, .v_out = 12.0};
        static_assert(BuckMap<double>{}.modulate({.v = 0.0}, y).duties[0] == 0.5); // vₒ/V_in
        static_assert(!BuckMap<double>{}.modulate({.v = 0.0}, y).clipped);
        CHECK(BoostMap<double>{}.modulate({.v = 0.0}, {.i = 0.0, .v_in = 24.0, .v_out = 48.0}).duties[0] == doctest::Approx(0.5)); // 1 − V_in/vₒ
        CHECK(BuckBoostMap<double>{}.modulate({.v = 0.0}, y).duties[0] == doctest::Approx(1.0 / 3.0));                             // vₒ/(V_in + vₒ)
        for (const double v_out : {5.0, 12.0, 20.0}) {
            CHECK(BuckMap<double>::duty_ff(24.0, v_out) == doctest::Approx(kBuck.rest_point(v_out).u[0]));
            CHECK(BoostMap<double>::duty_ff(24.0, 24.0 + v_out) == doctest::Approx(kBoost.rest_point(24.0 + v_out).u[0]));
            CHECK(BuckBoostMap<double>::duty_ff(24.0, v_out) == doctest::Approx(kBuckBoost.rest_point(v_out).u[0]));
            CHECK(BuckBoostMap<double>::duty_ff(24.0, -v_out) == BuckBoostMap<double>::duty_ff(24.0, v_out)); // an inverted reading
            CHECK(BuckBoostMap<double>::duty_ff(24.0, v_out) == doctest::Approx(kCuk.rest_point(v_out).u[0]));
            CHECK(BuckBoostMap<double>::duty_ff(24.0, v_out) == doctest::Approx(kSepic.rest_point(v_out).u[0]));
            CHECK(BuckBoostMap<double>::duty_ff(24.0, v_out) == doctest::Approx(kZeta.rest_point(v_out).u[0]));
        }

        constexpr Bounds<1, double> range{.lower = 0.1, .upper = 0.6};
        const auto                  held = [&](const auto& map, const auto& reading) {
            CHECK(map.modulate({.v = 30.0}, reading).duties[0] == 0.6);
            CHECK(map.modulate({.v = -30.0}, reading).duties[0] == 0.1);
            CHECK(map.modulate({.v = 30.0}, reading).clipped);
        };
        held(BuckMap<double>{.duty_limits = range}, y);
        held(BoostMap<double>{.duty_limits = range}, DCDCFeedback<double>{.i = 0.0, .v_in = 24.0, .v_out = 48.0});
        held(BuckBoostMap<double>{.duty_limits = range}, y);
    }

    TEST_CASE("duty limits are valid when finite, both given, and 0 ≤ lower < upper ≤ 1, and the switch is off otherwise") {
        const auto valid = [](double lower, double upper) {
            return BuckMap<double>{.duty_limits = {.lower = lower, .upper = upper}}.valid();
        };
        static_assert(valid(0.0, 0.98));
        static_assert(valid(0.0, 1.0));
        static_assert(!valid(0.5, 0.5)); // empty range
        static_assert(!valid(0.9, 0.1)); // swapped
        static_assert(!valid(-0.1, 0.9));
        static_assert(!valid(0.1, 1.2));
        CHECK_FALSE(valid(test::runtime_nan(), 0.9));
        CHECK_FALSE(valid(0.0, test::runtime_inf()));
        static_assert(!BuckMap<double>{.duty_limits = {.lower = 0.05}}.valid()); // no upper limit stands in for the one left out

        each_map<double>([](const std::string& name, const auto& map, const auto& /*model*/, const auto& /*circuit*/, double v_out) {
            INFO("converter: ", name);
            CHECK(map.valid());
            auto bad = map;
            bad.duty_limits = {.lower = 0.9, .upper = 0.1};
            CHECK_FALSE(bad.valid());
            const auto out = bad.modulate({.v = 3.0}, {.i = 1.0, .v_in = kVin, .v_out = v_out});
            CHECK(out.clipped);
            CHECK(out.duties == decltype(out.duties){});
        });
    }

    TEST_CASE_TEMPLATE("a reading or a command that cannot be used turns the switch off, and the voltage stays finite", T, float, double) {
        each_map<T>([](const std::string& name, const auto& map, const auto& /*model*/, const auto& /*circuit*/, double v_out) {
            INFO("converter: ", name);
            const DCDCFeedback<T> y{.i = T{1}, .v_in = static_cast<T>(kVin), .v_out = static_cast<T>(v_out)};
            const auto            off = [&](T v, const DCDCFeedback<T>& reading) {
                const auto out = map.modulate({.v = v}, reading);
                CHECK(out.clipped);
                CHECK(out.duties == decltype(out.duties){});
                CHECK(damp::isfinite(out.v_sat));
            };
            for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>(), -test::runtime_inf<T>()}) {
                off(bad, y);
                off(T{1}, {.i = T{1}, .v_in = bad, .v_out = y.v_out});
                off(T{1}, {.i = T{1}, .v_in = y.v_in, .v_out = bad});
            }
            CHECK_FALSE(map.modulate({.v = T{1}}, y).clipped); // the reading comes back
        });
    }

    TEST_CASE("where the duty has no authority the command is clipped, and v_sat is the voltage with the switch off") {
        const auto off = []<typename Map>(const Map& map, double v_in, double v_out, double v_off) {
            const auto out = map.modulate({.v = 3.0}, {.i = 0.0, .v_in = v_in, .v_out = v_out});
            CHECK(out.clipped);
            CHECK(out.duties == decltype(out.duties){});
            CHECK(out.v_sat == doctest::Approx(v_off));
        };
        off(BuckMap<double>{}, 0.0, 5.0, -5.0);
        off(BoostMap<double>{}, 12.0, 0.0, 12.0); // a discharged output charges through the rectifier
        off(BuckBoostMap<double>{}, 0.0, -5.0, -5.0);
        // Q1 and Q3 off ground both ends of the inductor: on, Q3 would put the output across it
        off(FourSwitchBuckBoostMap<double>{}, 0.0, 48.0, 0.0);
        off(FourSwitchBuckBoostMap<double>{}, -5.0, 48.0, 0.0);
        static_assert(BoostMap<float>{}.modulate({.v = 1.0F}, {.i = 0.0F, .v_in = 12.0F, .v_out = 0.0F}).clipped); // constant-evaluated, no division by 0
        static_assert(FourSwitchBuckBoostMap<float>{}.modulate({.v = 1.0F}, {.i = 0.0F, .v_in = 0.0F, .v_out = 0.0F}).clipped);
    }

    TEST_CASE_TEMPLATE("a command exactly on a duty limit is not clipped by rounding", T, float, double) {
        const Bounds<1, T>              range{.lower = static_cast<T>(0.05), .upper = static_cast<T>(0.95)};
        const BuckMap<T>                buck{.duty_limits = range};
        const BoostMap<T>               boost{.duty_limits = range};
        const BuckBoostMap<T>           buck_boost{.duty_limits = range};
        const FourSwitchBuckBoostMap<T> four_switch{.duty_limits = range};
        int                             cut = 0;
        for (int k = 0; k < 200; ++k) {
            const T    v_out = T{12} + (static_cast<T>(k) * static_cast<T>(0.0137));
            const auto clips = [&](const auto& map, T v_in, T v) {
                return map.modulate({.v = v}, {.i = T{0}, .v_in = v_in, .v_out = v_out}).clipped ? 1 : 0;
            };
            for (const T d : {range.lower[0], range.upper[0]}) {
                cut += clips(buck, T{24}, BuckMap<T>::inductor_voltage(T{24}, v_out, d));
                cut += clips(boost, T{8}, BoostMap<T>::inductor_voltage(T{8}, v_out, d));
                cut += clips(buck_boost, T{24}, BuckBoostMap<T>::inductor_voltage(T{24}, v_out, d));
                cut += clips(four_switch, T{24}, FourSwitchBuckBoostMap<T>::inductor_voltage(T{24}, v_out, d, T{1}));
                cut += clips(four_switch, T{8}, FourSwitchBuckBoostMap<T>::inductor_voltage(T{8}, v_out, T{1}, d));
            }
        }
        CHECK(cut == 0);
        CHECK(buck.modulate({.v = T{12}}, {.i = T{0}, .v_in = T{24}, .v_out = T{12}}).clipped); // d = 1
    }

    TEST_CASE("one current loop serves every converter and voltage behind its map") {
        constexpr auto pi = design::pid(TransferFunction{.num = {1.0}, .den = {100e-6, 0.0}}, kTs, design::PolePlacement{.omega_n = 2e4});
        static_assert(pi.success);
        // The same loop on a bare inductor, di/dt = v/L
        constexpr int         kTicks = 60;
        array<double, kTicks> bare{};
        PIController          bare_law{pi};
        double                i_bare = 2.0;
        for (double& i : bare) {
            i_bare += bare_law.step(3.0, i_bare) * kTs / 100e-6;
            i = i_bare;
        }
        CHECK(bare.back() == doctest::Approx(3.0).epsilon(1e-2));
        each_map<double>([&](const std::string& name, const auto& map, const auto& model, const auto& circuit, double v_out) {
            INFO("converter: ", name);
            auto x = model.rest_point(v_out).x;
            x[0] = 2.0;
            PIController law{pi};
            double       worst = 0.0;
            for (const double i : bare) {
                const DCDCFeedback<double> y{.i = x[0], .v_in = kVin, .v_out = v_out};
                const auto                 out = map.modulate({.v = law.step(3.0, y.i)}, y);
                law.back_calculate(out.v_sat);
                x = test::switched_period<1>(circuit, x, out.duties, kTs).x;
                worst = damp::max(worst, damp::abs(x[0] - i));
            }
            CHECK(worst < 1e-3);
        });
    }

    TEST_CASE("a clipped command reported with back_calculate leaves no windup") {
        constexpr auto pi = design::pid(TransferFunction{.num = {1.0}, .den = {100e-6, 0.0}}, kTs, design::PolePlacement{.omega_n = 2e4});
        const auto     overshoot = [&](bool report) {
            const BuckMap<double> map{.duty_limits = {.lower = 0.0, .upper = 0.55}};
            PIController          law{pi};
            auto                  x = kBuck.rest_point(12.0).x;
            double                peak = 0.0;
            x[0] = 0.0;
            for (int k = 0; k < 1500; ++k) { // 20 A at 1.2 V of headroom: clipped for 300 periods
                const DCDCFeedback<double> y{.i = x[0], .v_in = kVin, .v_out = 12.0};
                const auto                 out = map.modulate({.v = law.step(20.0, y.i)}, y);
                if (report) {
                    law.back_calculate(out.v_sat);
                }
                x = test::switched_period<1>(test::buck_circuit(kBuck), x, out.duties, kTs).x;
                peak = damp::max(peak, x[0]);
            }
            return peak - 20.0;
        };
        CHECK(overshoot(true) < 1.0);
        CHECK(overshoot(false) > 3.0);
    }

    TEST_CASE("maps convert to another scalar") {
        constexpr auto boost = BoostMap<double>{.duty_limits = {.lower = 0.05, .upper = 0.9}}.as<float>();
        static_assert(damp::is_same_v<decltype(boost), const BoostMap<float>>);
        static_assert(boost.duty_limits.upper[0] == 0.9F && boost.duty_limits.lower[0] == 0.05F);
        static_assert(FourSwitchBuckBoostMap<double>{.transition_band = 0.2}.as<float>().transition_band == 0.2F);
        CHECK(boost.valid());
    }
}

TEST_SUITE("Four-switch buck-boost map") {

    TEST_CASE("one leg switches away from the input voltage, and both do near it") {
        constexpr FourSwitchBuckBoostMap<double> map{};
        const auto                               at = [&](double v_out) { return map.modulate({.v = 0.0}, {.i = 0.0, .v_in = 12.0, .v_out = v_out}).duties; };
        CHECK(at(6.0)[0] == doctest::Approx(0.5)); // buck: Q3 on
        CHECK(at(6.0)[1] == 1.0);
        CHECK(at(24.0)[0] == 1.0); // boost: Q1 on
        CHECK(at(24.0)[1] == doctest::Approx(0.5));
        CHECK(at(12.0)[0] == doctest::Approx(0.75));
        CHECK(at(12.0)[1] == doctest::Approx(0.75));
        CHECK(map.boost_weight(12.0, 6.0) == 0.0);
        CHECK(map.boost_weight(12.0, 12.0) == doctest::Approx(0.5));
        CHECK(map.boost_weight(12.0, 24.0) == 1.0);
        static_assert(!FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.91}, .transition_band = 0.1}.valid()); // 0.91 clips inside the band
        static_assert(FourSwitchBuckBoostMap<double>{.duty_limits = {.lower = 0.0, .upper = 0.92}, .transition_band = 0.1}.valid());
        static_assert(!FourSwitchBuckBoostMap<double>{.transition_band = 0.0}.valid());
        static_assert(!FourSwitchBuckBoostMap<double>{.transition_band = 1.0}.valid());
    }

    TEST_CASE("the duties are continuous in the output voltage, inside their limits, and hold any output with settings that are valid") {
        for (const double lower : {0.0, 0.5}) {
            for (const double upper : {0.85, 0.92, 0.98}) {
                for (const double band : {(1.0 - upper + 1e-9) / ((2.0 * upper) - 1.0), 0.3}) { // the narrowest that is valid at this limit, and a wide one
                    CAPTURE(lower);
                    CAPTURE(upper);
                    CAPTURE(band);
                    const FourSwitchBuckBoostMap<double> map{.duty_limits = {.lower = lower, .upper = upper}, .transition_band = band};
                    REQUIRE(map.valid());
                    ColVec<2>     before{};
                    double        jump = 0.0;
                    int           clips = 0;
                    constexpr int kSteps = 40000; // 0.2 mV of output each
                    for (int k = 0; k <= kSteps; ++k) {
                        const double v_out = 7.0 + (8.0 * k / kSteps); // V_in = 12 V: a ratio of 0.58 to 1.25
                        const auto   out = map.modulate({.v = 0.0}, {.i = 0.0, .v_in = 12.0, .v_out = v_out});
                        clips += out.clipped ? 1 : 0;
                        if (k > 0) {
                            jump = damp::max(jump, damp::max(damp::abs(out.duties[0] - before[0]), damp::abs(out.duties[1] - before[1])));
                        }
                        before = out.duties;
                    }
                    CHECK(clips == 0);
                    CHECK(jump < 1e-3);
                }
            }
        }
    }

    TEST_CASE("the input sweeps through the output with the voltage held, on the switched circuit") {
        constexpr double kL = 100e-6;
        constexpr double kC = 100e-6;
        constexpr double kR = 20.0;
        constexpr double kVref = 12.0;
        constexpr auto   current = design::pid(TransferFunction{.num = {1.0}, .den = {kL, 0.0}}, kTs, design::PolePlacement{.omega_n = 3e4});
        constexpr auto   voltage = design::pid(
            TransferFunction{.num = {1.0}, .den = {kC, 1.0 / kR}}, kTs, design::PolePlacement{.omega_n = 2e3}, design::ActuatorLimits{.lower = 0.0, .upper = 6.0}
        );
        static_assert(current.success && voltage.success);
        PIController                             inner{current};
        PIController                             outer{voltage};
        constexpr FourSwitchBuckBoostMap<double> map{.duty_limits = {.lower = 0.02, .upper = 0.95}};

        FourSwitchBuckBoostModel plant{.L = kL, .C = kC, .R = kR, .v_in = 9.0};
        ColVec                   x = plant.rest_point(kVref).x;
        ColVec<2>                before{};
        double                   error = 0.0;
        double                   jump = 0.0;
        constexpr int            kSettle = 4000; // 20 ms at 9 V
        constexpr int            kSweep = 20000; // 100 ms: 9 V to 15 V and back
        for (int k = 0; k < kSettle + kSweep; ++k) {
            const double s = (k < kSettle) ? 0.0 : static_cast<double>(k - kSettle) / kSweep;
            plant.v_in = 9.0 + (6.0 * (1.0 - damp::abs((2.0 * s) - 1.0)));
            const DCDCFeedback<double> y{.i = x[0], .v_in = plant.v_in, .v_out = x[1]};
            const auto                 out = map.modulate({.v = inner.step(outer.step(kVref, y.v_out), y.i)}, y);
            inner.back_calculate(out.v_sat);
            x = test::switched_period<1>(test::four_switch_circuit(plant), x, out.duties, kTs).x;
            if (k > kSettle) {
                error = damp::max(error, damp::abs(x[1] - kVref));
                jump = damp::max(jump, damp::max(damp::abs(out.duties[0] - before[0]), damp::abs(out.duties[1] - before[1])));
            }
            before = out.duties;
        }
        CAPTURE(error);
        CAPTURE(jump);
        CHECK(error < 0.02 * kVref);
        CHECK(jump < 0.01);
    }
}

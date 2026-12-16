// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_converter_models.cpp
 * @brief The DC-DC converters' averaged models (#469): each against its switched intervals, at rest
 *        at its operating point, and linearized into the designs
 */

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
#include "damp/power/current_stage.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/zeta.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

namespace {

constexpr double kTs = 1e-5;

constexpr BuckModel                buck{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr BoostModel               boost{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr BuckBoostModel           buck_boost{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr FourSwitchBuckBoostModel four_switch{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr CukModel                 cuk{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr SepicModel               sepic{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr ZetaModel                zeta{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 10.0, .v_in = 24.0};

constexpr auto inductor_current = [](const ColVec<2>& x, const ColVec<1>& /*u*/) {
    return ColVec{x(0)};
};

/// ẋ is d·(the on-interval's) + (1 − d)·(the off-interval's), from the circuit's two topologies.
template<typename M, size_t N>
void check_average(const M& model, const ColVec<N>& x, const ColVec<N>& on, const ColVec<N>& off) {
    for (const double d : {0.0, 0.3, 0.8, 1.0}) {
        const ColVec<N> dx = model(x, ColVec{d});
        for (size_t i = 0; i < N; ++i) {
            CHECK(dx[i] == doctest::Approx((d * on[i]) + ((1.0 - d) * off[i])));
        }
    }
}

/// The model at its rest point is at rest, in double and in float, and the output is the one asked for.
template<typename M>
void check_rest(const M& model, double Vo) {
    const auto lin = design::linearize(model, model.rest_point(Vo));
    CHECK(lin.success);
    CHECK(lin.at_rest());
    CHECK(model.rest_point(Vo).x[decltype(lin)::Tolerance::states - 1] == doctest::Approx(Vo));
    const auto modelf = model.template as<float>();
    CHECK(design::linearize(modelf, modelf.rest_point(static_cast<float>(Vo))).at_rest());
}

} // namespace

TEST_SUITE("DC-DC converter models") {

    TEST_CASE("two-state models average the on and the off interval") {
        constexpr double L = 100e-6;
        constexpr double C = 220e-6;
        constexpr double R = 10.0;
        constexpr double Vin = 24.0;
        const ColVec     x{3.0, 17.0}; // not a rest point
        const double     i_load = x[1] / R;
        check_average(buck, x, ColVec{(Vin - x[1]) / L, (x[0] - i_load) / C}, ColVec{-x[1] / L, (x[0] - i_load) / C});
        check_average(boost, x, ColVec{Vin / L, -i_load / C}, ColVec{(Vin - x[1]) / L, (x[0] - i_load) / C});
        check_average(buck_boost, x, ColVec{Vin / L, -i_load / C}, ColVec{-x[1] / L, (x[0] - i_load) / C});
    }

    TEST_CASE("the two-state models stay linear in the output voltage through 0") {
        for (const double vo : {0.0, -2.0}) { // a discharged output, and one that rings past 0
            const ColVec x{3.0, vo};
            check_average(buck, x, ColVec{(24.0 - vo) / 100e-6, (3.0 - (vo / 10.0)) / 220e-6}, ColVec{-vo / 100e-6, (3.0 - (vo / 10.0)) / 220e-6});
            check_average(boost, x, ColVec{24.0 / 100e-6, -vo / 10.0 / 220e-6}, ColVec{(24.0 - vo) / 100e-6, (3.0 - (vo / 10.0)) / 220e-6});
            check_average(buck_boost, x, ColVec{24.0 / 100e-6, -vo / 10.0 / 220e-6}, ColVec{-vo / 100e-6, (3.0 - (vo / 10.0)) / 220e-6});
        }
        const auto lin = design::linearize(buck_boost, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.25}});
        CHECK(lin.A(0, 1) == doctest::Approx(-0.75 / 100e-6)); // −(1 − d)/L
    }

    TEST_CASE("four-state models average the on and the off interval") {
        constexpr double L1 = 100e-6;
        constexpr double L2 = 150e-6;
        constexpr double C1 = 10e-6;
        constexpr double C2 = 220e-6;
        constexpr double Vin = 24.0;
        const ColVec     x{3.0, 2.0, 30.0, 17.0};
        const double     i1 = x[0];
        const double     i2 = x[1];
        const double     v1 = x[2];
        const double     vo = x[3];
        const double     io = vo / 10.0;
        // On: C1 feeds L2 through the switch. Off: the diode closes, L1 charges C1.
        check_average(cuk, x, ColVec{Vin / L1, (v1 - vo) / L2, -i2 / C1, (i2 - io) / C2}, ColVec{(Vin - v1) / L1, -vo / L2, i1 / C1, (i2 - io) / C2});
        check_average(sepic, x, ColVec{Vin / L1, v1 / L2, -i2 / C1, -io / C2}, ColVec{(Vin - v1 - vo) / L1, -vo / L2, i1 / C1, (i1 + i2 - io) / C2});
        check_average(zeta, x, ColVec{Vin / L1, (Vin + v1 - vo) / L2, -i2 / C1, (i2 - io) / C2}, ColVec{-v1 / L1, -vo / L2, i1 / C1, (i2 - io) / C2});
    }

    TEST_CASE("each rest point is at rest, in double and float") {
        check_rest(buck, 12.0);
        check_rest(boost, 48.0);
        for (const double Vo : {9.0, 24.0, 40.0}) {
            check_rest(buck_boost, Vo);
            check_rest(four_switch, Vo); // buck, the transition and boost
            check_rest(cuk, Vo);
            check_rest(sepic, Vo);
            check_rest(zeta, Vo);
        }
    }

    TEST_CASE("the map's duty at rest is the model's, and design::trim finds the same point") {
        const auto op = boost.rest_point(48.0);
        CHECK(BoostMap<double>{}.modulate({.v = 0.0}, {.i = op.x[0], .v_in = 24.0, .v_out = 48.0}).duties[0] == doctest::Approx(op.u[0]));
        const auto held = design::trim(boost, design::OperatingPoint{.x = {15.0, 40.0}, .u = {0.5}}, design::FixedInputs{0});
        REQUIRE(held.success);
        CHECK(held.operating_point.x[0] == doctest::Approx(op.x[0]));
        CHECK(held.operating_point.x[1] == doctest::Approx(48.0));
    }

    TEST_CASE("the boost's duty-to-output response has the textbook's right-half-plane zero") {
        // Gvd's zero is at D'²R/L (Erickson, §8.2): at D' = 1/2, R = 10, L = 100 µH, 25 krad/s.
        constexpr auto voltage = [](const ColVec<2>& x, const ColVec<1>& /*u*/) {
            return ColVec{x(1)};
        };
        const auto lin = design::linearize(boost, voltage, boost.rest_point(48.0));
        // For C = [0 1], C·adj(sI − A)·B = A₁₀·B₀ + (s − A₀₀)·B₁, which is 0 at the zero
        const double zero = lin.A(0, 0) - ((lin.A(1, 0) * lin.B(0, 0)) / lin.B(1, 0));
        CHECK(zero == doctest::Approx(0.25 * 10.0 / 100e-6));
    }

    TEST_CASE("a linearized converter feeds state feedback, MPC and PID at compile time, and regulates the averaged model") {
        constexpr auto op = boost.rest_point(48.0);
        constexpr auto lin = design::linearize(boost, inductor_current, op);
        static_assert(lin.success && lin.at_rest());

        constexpr auto lqr = design::state_feedback(lin, kTs, design::LQRCost{.Q = diag(1.0, 0.1), .R = 100.0});
        static_assert(lqr.success);
        const auto mpc = design::mpc<10, 3>(lin, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 10.0}, design::ActuatorLimits{.lower = {0.0}, .upper = {0.95}});
        CHECK(mpc.success);

        // The current loop by the classical route, on the same linearization
        constexpr auto pid = design::pid(lin.to_state_space(), kTs, design::LoopShape{.wc = 2.0 * numbers::pi_v<double> * 3e3});
        static_assert(pid.success);

        LQR       law{lqr.as<float>()};
        ColVec<2> x{4.0, 40.0}; // off the point
        for (int k = 0; k < 4000; ++k) {
            const ColVec<2, float> xf = x.as<float>();
            const double           d = damp::clamp(static_cast<double>(law.step(xf)), 0.0, 0.95);
            for (int j = 0; j < 10; ++j) {
                x += boost(x, ColVec{d}) * (kTs / 10.0);
            }
        }
        CHECK(x[0] == doctest::Approx(op.x[0]).epsilon(1e-3));
        CHECK(x[1] == doctest::Approx(48.0).epsilon(1e-3));
    }
}

TEST_SUITE("CurrentStage") {

    TEST_CASE("inductor_current_pi: a double pole at ω above R/L, the plant's pole cancelled below it, and the two agree between") {
        constexpr double L = 1e-3;
        constexpr double w = 1000.0;
        // s·(L s + R) + Kp·s + Ki = L(s + ω)²
        const auto above = design::inductor_current_pi(L, 0.2, w, kTs);
        CHECK((above.gains.Kp + 0.2) / L == doctest::Approx(2.0 * w));
        CHECK(above.gains.Ki / L == doctest::Approx(w * w));
        const auto below = design::inductor_current_pi(L, 5.0, w, kTs);
        CHECK(below.gains.Ki / below.gains.Kp == doctest::Approx(5.0 / L)); // the PI's zero on the pole
        CHECK(below.gains.Kp / L == doctest::Approx(w));
        const auto at = design::inductor_current_pi(L, 1.0, w, kTs);
        CHECK(at.gains.Kp == doctest::Approx(w * L));
        CHECK(at.gains.Ki == doctest::Approx(w * 1.0));
        CHECK(design::inductor_current_pi(L, -1.0, w, kTs).status == design::DesignStatus::invalid_parameter);
        CHECK(design::inductor_current_pi(L, 0.0, w, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::inductor_current_pi(test::runtime_nan<double>(), 0.0, w, kTs).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("the stage holds its current reference on the averaged buck, and its integral does not wind up in a clip", T, float, double) {
        constexpr auto des = design::inductor_current_pi(100e-6, 0.0, 2.0 * numbers::pi_v<double> * 5e3, kTs);
        CurrentStage   stage{des.as<T>(), BuckMap<T>{}}; // deduced from its map
        ColVec<2>      x{};
        double         i_max = 0.0;
        for (int k = 0; k < 3000; ++k) {
            const double i_ref = 4.0; // from 0, the first ticks clip at duty_max
            const auto   out = stage.step(static_cast<T>(i_ref), {.i = static_cast<T>(x[0]), .v_in = T{24}, .v_out = static_cast<T>(x[1])});
            for (int j = 0; j < 10; ++j) {
                x += BuckModel{.L = 100e-6, .C = 220e-6, .R = 3.0, .v_in = 24.0}(x, ColVec{static_cast<double>(out.duties[0])}) * (kTs / 10.0);
            }
            i_max = damp::max(i_max, x[0]);
        }
        CHECK(x[0] == doctest::Approx(4.0).epsilon(1e-3));
        CHECK(i_max < 4.0 * 1.35); // the PI's zero, no windup on top
    }

    TEST_CASE("track: the first control after another source starts from its voltage") {
        constexpr auto                  des = design::inductor_current_pi(100e-6, 0.0, 2e4, kTs);
        CurrentStage                    stage{des, BuckMap<double>{}};
        const BuckMap<double>::Feedback y{.i = 2.0, .v_in = 24.0, .v_out = 12.0};
        constexpr double                d = 0.6; // the duty a start-up sequencer runs
        stage.track(BuckMap<double>::inductor_voltage(y.v_in, y.v_out, d), 2.5, y, 1.0);
        CHECK(stage.step(2.5, y, 1.0).duties[0] == doctest::Approx(d));
    }

    TEST_CASE("valid() covers the PI and the map's limits") {
        constexpr auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, kTs);
        CHECK(CurrentStage{des, BuckMap<double>{}}.valid());
        CHECK_FALSE(CurrentStage{des, BuckMap<double>{.duty_limits = {.lower = 0.0, .upper = 1.5}}}.valid());
        CHECK_FALSE(CurrentStage<BuckMap<double>>{}.valid());
    }

    TEST_CASE("set_gains, set_limits and set_map take a redesign and limits that can be used, and change nothing otherwise") {
        constexpr auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, kTs);
        CurrentStage   stage{des, BuckMap<double>{}};
        (void)stage.step(3.0, {.i = 1.0, .v_in = 24.0, .v_out = 12.0});
        const double i = stage.pi_control().i_term();

        CHECK_FALSE(stage.set_gains(design::inductor_current_pi(0.0, 0.0, 2e4, kTs)));
        CHECK(stage.pi_control().gains().Kp == des.gains.Kp);
        const auto faster = design::inductor_current_pi(100e-6, 0.0, 4e4, kTs);
        CHECK(stage.set_gains(faster));
        CHECK(stage.pi_control().gains().Kp == faster.gains.Kp);

        CHECK_FALSE(stage.set_limits({.actuator = {.lower = 1.0, .upper = -1.0}}));
        CHECK(stage.set_limits({.actuator = {.lower = -50.0, .upper = 50.0}}));
        CHECK(stage.pi_control().limits().actuator.upper[0] == 50.0);

        CHECK_FALSE(stage.set_map({.duty_limits = {.lower = 0.5, .upper = 0.1}}));
        CHECK(stage.map().duty_limits.upper[0] == 0.98);
        CHECK(stage.set_map({.duty_limits = {.lower = 0.0, .upper = 0.6}}));
        CHECK(stage.step(40.0, {.i = 0.0, .v_in = 24.0, .v_out = 12.0}).duties[0] == 0.6);
        CHECK(i != 0.0);
        stage.reset();
        CHECK(stage.pi_control().i_term() == 0.0);
        CHECK(stage.valid());
    }

    TEST_CASE_TEMPLATE("a bad bus reading holds the switch off and leaves the integral finite", T, float, double) {
        constexpr auto des = design::inductor_current_pi(100e-6, 0.0, 2e4, kTs);
        const auto     check = [&]<typename Map>(const Map& map, T d_next) {
            for (const T bad : {test::runtime_nan<T>(), test::runtime_inf<T>()}) {
                for (const auto& y : {typename Map::Feedback{.i = T{1}, .v_in = bad, .v_out = T{12}}, typename Map::Feedback{.i = T{1}, .v_in = T{12}, .v_out = bad}}) {
                    CurrentStage stage{des.as<T>(), map};
                    const auto   out = stage.step(T{1}, y);
                    CHECK(out.clipped);
                    CHECK(out.duties[0] == T{0});
                    CHECK(damp::isfinite(out.v_sat));
                    const auto next = stage.step(T{1}, {.i = T{1}, .v_in = T{12}, .v_out = T{12}}); // the reading comes back
                    CHECK(next.duties[0] == doctest::Approx(d_next).epsilon(1e-5));
                }
            }
        };
        check(BuckMap<T>{.duty_limits = {.lower = T{0}, .upper = T{1}}}, T{1});
        check(BoostMap<T>{}, T{0});
        check(BuckBoostMap<T>{}, static_cast<T>(0.5));
        check(SepicMap<T>{}, static_cast<T>(0.5));
        check(FourSwitchBuckBoostMap<T>{}, static_cast<T>(0.75));
    }

    TEST_CASE("maps and models convert to another scalar") {
        constexpr auto m = BoostMap<double, 2>{.duty_limits = {.lower = 0.05, .upper = 0.9}}.as<float>();
        static_assert(damp::is_same_v<decltype(m), const BoostMap<float, 2>>);
        static_assert(m.duty_limits.upper[0] == 0.9F && m.duty_limits.lower[0] == 0.05F);
        static_assert(FourSwitchBuckBoostMap<double>{.transition_band = 0.2}.as<float>().transition_band == 0.2F);
        static_assert(cuk.as<float>().L2 == 150e-6F);
        CHECK(m.valid());
    }
}

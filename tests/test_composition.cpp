// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/rls.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "chain_law.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

// Minimal SisoController for switch tests.
template<typename T>
struct GainController {
    T                         k{T{1}};
    T                         last_r{T{0}};
    T                         last_y{T{0}};
    int                       resets{0};
    int                       reports{0};
    [[nodiscard]] constexpr T step(T r, T y) {
        last_r = r;
        last_y = y;
        return k * (r - y);
    }
    constexpr void back_calculate(T /*u_sat*/, T /*u_ff*/ = T{0}) { ++reports; }
    constexpr void reset() {
        last_r = T{0};
        last_y = T{0};
        ++resets;
    }
};

} // namespace

TEST_SUITE("Cascade and SwitchedController") {
    TEST_CASE("Cascade outer then inner") {
        GainController<double>                                          outer{2.0};
        GainController<double>                                          inner{3.0};
        Cascade<GainController<double>, GainController<double>, double> cas{outer, inner};
        // r=1, y_o=0 → u_o = 2; y_i=0 → u = 3*2 = 6
        CHECK(cas.step(1.0, 0.0, 0.0) == doctest::Approx(6.0));
        cas.reset();
        // Two measurements: not a SisoController (that contract is one y).
        static_assert(!SisoController<decltype(cas), double>);
    }

    TEST_CASE("Cascade and SwitchedController tick under constant evaluation") {
        static_assert([] {
            using P = PController<double>;
            const P               outer{design::pid(design::Parallel{.Kp = 2.0}, 0.01)};
            const P               inner{design::pid(design::Parallel{.Kp = 3.0}, 0.01)};
            Cascade<P, P, double> cas{outer, inner};
            double                u = cas.step(1.0, 0.0, 0.0); // u_o = 2, u = 6
            cas.back_calculate(1.0);
            cas.track(1.0, 1.0, 0.0, 0.0);
            u += cas.step(1.0, 0.5, 0.25); // u_o = 1, u = 3·0.75
            return damp::abs(u - 8.25) < 1e-12;
        }());
        static_assert([] {
            using PI = PIController<double>;
            const PI                               pi{design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01)};
            SwitchedController<PI, PI, PI, double> sw{pi, pi, pi};
            static_cast<void>(sw.step(1.0, 0.0));
            sw.back_calculate(0.5);
            sw.track(0.75, 0.5, 0.25);
            sw.set_mode(SwitchMode::Backup);
            return damp::abs(sw.step(0.5, 0.25) - 0.75) < 0.01; // the law switched in starts from the input tracked
        }());
    }

    TEST_CASE_TEMPLATE("Cascade and SwitchedController run in the scalar of their laws, deduced or named", T, float, double) {
        using PI = PIController<T>;
        constexpr auto res = design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.5}, 0.01).as<T>();

        Cascade cascade{PI{res}, PI{res}};
        static_assert(damp::is_same_v<decltype(cascade), Cascade<PI, PI, T>> && damp::is_same_v<Cascade<PI, PI>, Cascade<PI, PI, T>>);
        static_assert(damp::is_same_v<decltype(cascade.step(T{1}, T{0}, T{0})), T>);
        static_assert(damp::is_same_v<decltype(Cascade{PI{res}, PI{res}, design::InnerTicks{1}}), Cascade<PI, PI, T>>);
        PI      outer{res};
        PI      inner{res};
        const T third = T{1} / T{3}; // rounds, and not alike in the two scalars
        CHECK(damp::test::within_ulps(cascade.step(T{1}, third, third), inner.step(outer.step(T{1}, third), third)));

        SwitchedController sw{PI{res}, PI{res}, PI{res}};
        static_assert(damp::is_same_v<decltype(sw), SwitchedController<PI, PI, PI, T>> && damp::is_same_v<SwitchedController<PI, PI, PI>, SwitchedController<PI, PI, PI, T>>);
        PI alone{res};
        CHECK(damp::test::within_ulps(sw.step(T{1}, third), alone.step(T{1}, third)));

        // a switch of laws nests in a cascade, and a controller of the user's own gives its scalar too
        Cascade nested{sw, GainController<T>{}};
        static_assert(damp::is_same_v<decltype(nested.step(T{1}, T{0}, T{0})), T>);
    }

    TEST_CASE("Cascade and SwitchedController of laws about an operating point start from its u") {
        constexpr double                 Ts = 1e-3;
        constexpr design::OperatingPoint op{.x = {20.0}, .u = {20.0}, .y = {20.0}};
        constexpr StateSpace             fast{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
        constexpr StateSpace             slow{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        // The inner command rests on its upper limit, so the first tick tells the outer law that it was held.
        const auto inner = design::pid(fast, Ts, design::PolePlacement{.omega_n = 100.0}, op, design::ActuatorLimits{.lower = {-40.0}, .upper = {20.0}});
        const auto outer = design::pid(slow, Ts, design::PolePlacement{.omega_n = 10.0}, op, design::AntiWindup{.tracking_time = 0.01});
        REQUIRE(inner.success);
        REQUIRE(outer.success);
        Cascade<PIDController<double, PIDMode::PID, void, Holds::point>, PIDController<double, PIDMode::PID, void, Holds::point>, double> cas{outer, inner};
        for (int run = 0; run < 2; ++run) {
            CHECK(cas.last_command() == 20.0);
            for (int k = 0; k < 5; ++k) { // at rest at the point: the command stays there
                CHECK(cas.step(20.0, 20.0, 20.0) == doctest::Approx(20.0));
            }
            cas.reset();
        }

        SwitchedController<PIDController<double, PIDMode::PID, void, Holds::point>, GainController<double>, PIDController<double, PIDMode::PID, void, Holds::point>, double> sw{outer, GainController<double>{}, outer};
        CHECK(sw.last_command() == 20.0);
        sw.set_mode(SwitchMode::Backup); // before the first tick
        CHECK(sw.step(20.0, 20.0) == doctest::Approx(20.0));
    }

    TEST_CASE("SwitchedController modes") {
        GainController<float>                                                                          n{1.0f};
        GainController<float>                                                                          e{5.0f};
        GainController<float>                                                                          b{0.1f};
        SwitchedController<GainController<float>, GainController<float>, GainController<float>, float> sw{
            n, e, b
        };
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(1.0f));
        sw.set_mode(SwitchMode::Experiment);
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(5.0f));
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(0.1f));
        sw.inject(99.0f); // ignored outside Experiment
        CHECK(sw.last_command() == doctest::Approx(0.1f));
        sw.set_mode(SwitchMode::Experiment);
        sw.inject(7.0f);
        CHECK(sw.last_command() == doctest::Approx(7.0f));
    }

    TEST_CASE("SwitchedController set_mode resets newly selected path") {
        GainController<double>                                                                             n{1.0};
        GainController<double>                                                                             e{2.0};
        GainController<double>                                                                             b{3.0};
        SwitchedController<GainController<double>, GainController<double>, GainController<double>, double> sw{
            n, e, b
        };
        (void)sw.step(1.0, 0.25); // warm normal (last_y = 0.25)
        CHECK(sw.normal().last_y == doctest::Approx(0.25));

        const int e_before = sw.experiment().resets;
        sw.set_mode(SwitchMode::Experiment);
        CHECK(sw.experiment().resets == e_before + 1);
        CHECK(sw.experiment().last_r == doctest::Approx(0.0));
        CHECK(sw.experiment().last_y == doctest::Approx(0.0));

        const int n_before = sw.normal().resets;
        sw.set_mode(SwitchMode::Normal);
        CHECK(sw.normal().resets == n_before + 1);
        CHECK(sw.normal().last_y == doctest::Approx(0.0));

        sw.back_calculate(0.5); // to the active law only
        CHECK(sw.normal().reports == 1);
        CHECK(sw.experiment().reports == 0);
    }

    TEST_CASE("Cascade holds the outer integral while the inner command is clamped") {
        const auto                                                 outer_gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01);
        const auto                                                 inner_gains = design::pid(design::Parallel{.Kp = 2.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
        Cascade<PIController<double>, PController<double>, double> cas{PIController<double>{outer_gains}, PController<double>{inner_gains}};
        for (int k = 0; k < 100; ++k) {
            CHECK(cas.step(5.0, 0.0, 0.0) == 1.0); // the inner loop sits on its limit
        }
        CHECK(cas.outer().i_term() == 0.0); // was 100·Ki·Ts·5 = 50: it ran on while the inner loop could not follow

        // The same through a clamp after the cascade, reported with back_calculate.
        const auto                                                 open_inner = design::pid(design::Parallel{.Kp = 2.0}, 0.01);
        Cascade<PIController<double>, PController<double>, double> told{PIController<double>{outer_gains}, PController<double>{open_inner}};
        for (int k = 0; k < 100; ++k) {
            told.back_calculate(damp::min(told.step(5.0, 0.0, 0.0), 1.0));
        }
        CHECK(told.outer().i_term() == 0.0);

        // Once the inner loop follows again, the outer integral moves.
        static_cast<void>(cas.step(0.4, 0.0, 0.5)); // r_inner = 0.44: inner 2·(0.44 − 0.5) inside ±1
        CHECK(cas.outer().i_term() > 0.0);
    }

    TEST_CASE("SwitchedController starts a PID switched in from the command the plant last received") {
        const auto gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01);
        using PI = PIController<double>;
        SwitchedController<PI, PI, PI, double> sw{PI{gains}, PI{gains}, PI{gains}};
        double                                 u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(1.0, 0.0); // the integral builds: u = 1 + 0.1·50
        }
        CHECK(u == doctest::Approx(6.0));
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(0.5, 0.5) == doctest::Approx(u)); // at zero error: was 0, the backup's reset state

        sw.back_calculate(4.0); // the plant received 4
        sw.set_mode(SwitchMode::Normal);
        CHECK(sw.step(0.5, 0.5) == doctest::Approx(4.0));
    }

    TEST_CASE("SwitchedController hands over exactly at r ≠ y with a setpoint weight b ≠ 1 (#87)") {
        //! The old track(u, y) preloaded the integral as if r = y: the first command of a PID switched
        //! in was u + Kp·(b·r − y) − Kp·(b − 1)·y, 2.4 off here. track(u, r, y) preloads at this r.
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0, .Kd = 0.05}, 0.01, design::SetpointWeights{.b = 0.4, .c = 0.0}, design::DerivativeFilter{.Tf = 0.01}, design::ActuatorLimits{.lower = {-20.0}, .upper = {20.0}});
        using Law = PIDController<double>;
        SwitchedController<Law, Law, Law, double> sw{Law{gains}, Law{gains}, Law{gains}};
        double                                    u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(3.0, 0.02 * static_cast<double>(k));
        }
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(2.5, 1.3) == doctest::Approx(u).epsilon(1e-12)); // r and y both moved at the switch
        CHECK(sw.backup().last_command() == doctest::Approx(u).epsilon(1e-12));
        const double next = sw.step(2.5, 1.3);
        CHECK(damp::abs(next - u) < 0.2); // then the law's own: one tick of the integral, no jump
    }

    TEST_CASE("SwitchedController hands a super-twisting law over too, now that it has track") {
        //! Only a PID had track(u, r, y): a super-twisting backup switched in started from v = 0.
        const auto pi_gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 1e-3);
        const auto st = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3);
        using PI = PIController<double>;
        using ST = STSMCController<double>;
        SwitchedController<PI, PI, ST, double> sw{PI{pi_gains}, PI{pi_gains}, ST{st}};
        double                                 u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(1.0, 0.0);
        }
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(1.0, 0.2) == doctest::Approx(u).epsilon(1e-12));
    }

    TEST_CASE("SwitchedController track: the active law lands on u, and a law switched in next starts from it") {
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0}, 0.01);
        using PI = PIController<double>;
        SwitchedController<PI, PI, PI, double> sw{PI{gains}, PI{gains}, PI{gains}};
        for (int k = 0; k < 20; ++k) {
            sw.track(3.0, 1.0, 0.4); // an operator drives the plant
        }
        CHECK(sw.last_command() == 3.0);
        CHECK(sw.step(1.0, 0.4) == doctest::Approx(3.0).epsilon(1e-12));
        sw.track(-1.5, 1.0, 0.4);
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(0.2, 0.9) == doctest::Approx(-1.5).epsilon(1e-12));
    }

    /// A law of the user's own: a PI that refuses an upper limit below 2
    struct AtLeastTwo : PIController<double> {
        [[nodiscard]] constexpr bool set_limits(const design::ActuatorLimits<>& lim) { return lim.upper[0] >= 2.0 && PIController<double>::set_limits(lim); }
    };

    TEST_CASE("SwitchedController::set_limits refuses as a whole what one law refuses (#516)") {
        //! It returned true, and the experiment kept its unbounded upper limit.
        static constexpr auto kBoxed = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
        static constexpr auto kFree = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01);
        using Boxed = Law<kBoxed, double>::Tunable;
        using Free = Law<kFree, double>::Tunable; // no limit in the design, so no place for one
        const design::ActuatorLimits tighter{.lower = -1.0, .upper = 1.0};
        static_assert(!detail::limits_held<Free, design::ActuatorLimits<>> && detail::limits_held<Boxed, design::ActuatorLimits<>>); // refused at compile time
        static_assert(detail::limits_held<Law<kFree, double>::Dense, design::ActuatorLimits<>>);

        SwitchedController<Boxed, AtLeastTwo, Boxed, double> mixed{};
        CHECK_FALSE(mixed.set_limits(tighter));
        CHECK(mixed.normal().actuator_limits().upper[0] == 2.0); // nothing changed, on the laws that could take them too
        CHECK(mixed.backup().actuator_limits().upper[0] == 2.0);
        CHECK(mixed.set_limits(design::ActuatorLimits{.lower = -3.0, .upper = 3.0}));
        CHECK(mixed.backup().actuator_limits().upper[0] == 3.0);

        SwitchedController<Boxed, Boxed, Boxed, double> alike{};
        CHECK(alike.set_limits(tighter));
        CHECK(alike.normal().actuator_limits().upper[0] == 1.0);
        CHECK(alike.experiment().actuator_limits().upper[0] == 1.0);
        CHECK(alike.backup().actuator_limits().upper[0] == 1.0);
    }

    TEST_CASE("SwitchedController limits: the active law's command limits, set on every law; refused when not a box") {
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0}, 0.01, design::IntegralLimits{.lower = -5.0, .upper = 5.0});
        using PI = PIController<double>;
        SMCController<double>                                     smc{design::smc({.lambda = 10.0, .k = 50.0, .b0 = 1.0}, 0.01)};
        SwitchedController<PI, PI, SMCController<double>, double> sw{PI{gains}, PI{gains}, smc};
        CHECK(sw.valid());
        auto lim = sw.actuator_limits();
        lim = {.lower = -2.0, .upper = 2.0};
        REQUIRE(sw.set_limits(lim));
        CHECK(sw.normal().actuator_limits().upper[0] == 2.0);
        CHECK(sw.experiment().actuator_limits().lower[0] == -2.0);
        CHECK(sw.backup().actuator_limits().upper[0] == 2.0);
        CHECK(sw.normal().integral_limits().upper[0] == 5.0); // each law's other limits are its own
        CHECK(sw.step(10.0, 0.0) == 2.0);
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(10.0, 0.0) == 2.0); // the relay's 50, clamped
        CHECK(sw.actuator_limits().upper[0] == 2.0);
        for (const double bad : {runtime_nan(), 3.0}) {
            auto l = sw.actuator_limits();
            l.lower = bad; // NaN, or above the upper end
            CHECK_FALSE(sw.set_limits(l));
            CHECK(sw.normal().actuator_limits().lower[0] == -2.0);
            CHECK(sw.backup().actuator_limits().lower[0] == -2.0);
        }
        SwitchedController<PI, PI, PI, double> broken{PI{gains}, PI{design::PIDResult<double>{}}, PI{gains}};
        CHECK_FALSE(broken.valid()); // a law it refuses in any slot
    }

    TEST_CASE("Cascade track: the inner reference follows the inner measurement, and the next step returns u") {
        //! Cascade had no handover: an outer PI and an inner PI switched in from manual started
        //! from their last integrals.
        const auto outer_gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01);
        const auto inner_gains = design::pid(design::Parallel{.Kp = 3.0, .Ki = 20.0}, 0.01, design::ActuatorLimits{.lower = {-4.0}, .upper = {4.0}});
        using PI = PIController<double>;
        Cascade<PI, PI, double> cas{PI{outer_gains}, PI{inner_gains}};
        for (int k = 0; k < 30; ++k) {
            (void)cas.step(1.0, 0.0, 0.0);
        }
        for (int k = 0; k < 30; ++k) {
            cas.track(1.25, 2.0, 0.6, 0.3); // an operator holds the actuator at 1.25
        }
        CHECK(cas.last_command() == 1.25);
        CHECK(cas.step(2.0, 0.6, 0.3) == doctest::Approx(1.25).epsilon(1e-12));
        CHECK(cas.outer().last_command() == doctest::Approx(0.3).epsilon(1e-12)); // the inner reference started at the inner measurement
        cas.track(9.0, 2.0, 0.6, 0.3);                                            // past the inner law's limit: lands on it
        CHECK(cas.step(2.0, 0.6, 0.3) == doctest::Approx(4.0).epsilon(1e-12));
    }

    TEST_CASE("Cascade limits are the inner law's; valid() asks both laws") {
        const auto outer_gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01, design::ActuatorLimits{.lower = {-8.0}, .upper = {8.0}});
        const auto inner_gains = design::pid(design::Parallel{.Kp = 3.0}, 0.01, design::ActuatorLimits{.lower = {-4.0}, .upper = {4.0}});
        using PI = PIController<double>;
        using P = PController<double>;
        Cascade<PI, P, double> cas{PI{outer_gains}, P{inner_gains}};
        CHECK(cas.valid());
        CHECK(cas.actuator_limits().upper[0] == 4.0);
        auto lim = cas.actuator_limits();
        lim = {.lower = -1.0, .upper = 1.0};
        REQUIRE(cas.set_limits(lim));
        CHECK(cas.inner().actuator_limits().upper[0] == 1.0);
        CHECK(cas.outer().actuator_limits().upper[0] == 8.0); // the outer law's are its own
        CHECK(cas.step(5.0, 0.0, 0.0) == 1.0);
        lim.upper = runtime_nan();
        CHECK_FALSE(cas.set_limits(lim));
        CHECK(cas.actuator_limits().upper[0] == 1.0);
        Cascade<PI, P, double> broken{PI{outer_gains}, P{design::PIDResult<double>{}}};
        CHECK_FALSE(broken.valid());
    }

    TEST_CASE("Cascade with InnerTicks runs the outer law on one tick in N, on the inner law's count (#546)") {
        //! A Cascade ran both laws at one rate, so an outer law designed on design::close_loop with
        //! InnerTicks{N} ran N times faster than its design. The outer law now runs on ticks 0, N, 2N, …
        //! and the inner law on every tick, on the outer command held in between.
        Cascade<GainController<double>, GainController<double>, double> cas{GainController<double>{2.0}, GainController<double>{1.0}, design::InnerTicks{4}};
        CHECK(cas.inner_ticks() == 4);
        CHECK(cas.valid()); // neither law reports a period
        for (int k = 0; k < 12; ++k) {
            const double y_outer = 0.1 * k;
            static_cast<void>(cas.step(1.0, y_outer, 0.0));
            const int at = k - (k % 4); // the outer law's last tick
            CHECK(cas.inner().last_r == doctest::Approx(2.0 * (1.0 - (0.1 * at))));
            CHECK(cas.outer().last_y == doctest::Approx(0.1 * at));
        }
        static_cast<void>(cas.step(1.0, 7.0, 0.0)); // tick 12: the outer law's
        static_cast<void>(cas.step(1.0, 9.0, 0.0)); // tick 13: not the outer law's
        CHECK(cas.outer().last_y == 7.0);
        cas.reset(); // the next step is the outer law's
        static_cast<void>(cas.step(1.0, 0.5, 0.0));
        CHECK(cas.outer().last_y == 0.5);

        Cascade<GainController<double>, GainController<double>, double> once{GainController<double>{2.0}, GainController<double>{1.0}, design::InnerTicks{1}};
        static_cast<void>(once.step(1.0, 0.25, 0.0));
        static_cast<void>(once.step(1.0, 0.5, 0.0));
        CHECK(once.outer().last_y == 0.5); // InnerTicks{1}: both laws on every tick, as without it
        CHECK_FALSE((Cascade<GainController<double>, GainController<double>, double>{GainController<double>{}, GainController<double>{}, design::InnerTicks{0}}.valid()));
    }

    TEST_CASE("Cascade with InnerTicks: the outer law's period is N times the inner law's, and a clamp holds it once per outer tick") {
        using PI = PIController<double>;
        const auto outer_at = [](double Ts) { return PI{design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, Ts, design::AntiWindup{.tracking_time = 0.05})}; };
        const auto inner = PI{design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}})};
        CHECK((Cascade<PI, PI, double>{outer_at(0.04), inner, design::InnerTicks{4}}.valid()));
        CHECK_FALSE((Cascade<PI, PI, double>{outer_at(0.04), inner, design::InnerTicks{3}}.valid()));
        CHECK_FALSE((Cascade<PI, PI, double>{outer_at(0.04), inner}.valid())); // InnerTicks{1}: the outer law's period is not the inner law's

        //! Held with a tracking time, the outer law unwinds by min(h/T_t, 1) of the excess: once for
        //! its tick, not once for each of the N inner ticks the clamp lasts.
        Cascade<PI, PI, double> slow{outer_at(0.04), inner, design::InnerTicks{4}};
        PI                      alone = outer_at(0.04);
        for (int k = 0; k < 8; ++k) {
            CHECK(slow.step(5.0, 0.0, 0.0) == 1.0); // the inner loop sits on its limit
        }
        for (int k = 0; k < 2; ++k) { // the outer law alone, held at the first reference, 0, once per tick
            static_cast<void>(alone.step(5.0, 0.0));
            alone.back_calculate(0.0);
        }
        CHECK(alone.i_term() != 0.0);
        CHECK(slow.outer().i_term() == doctest::Approx(alone.i_term()).epsilon(1e-12));
    }

    TEST_CASE("Cascade with InnerTicks of two Laws: constinit, the periods in the ratio") {
        static constexpr auto                                            kOuter = design::pid(design::Parallel{.Kp = 4.0, .Ki = 2.0}, 1e-3);
        static constexpr auto                                            kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, 1e-4);
        static constinit Cascade<Law<kOuter, float>, Law<kInner, float>> cascade{design::InnerTicks{10}};
        CHECK(cascade.valid());
        float u = 0.0f;
        for (int k = 0; k < 20; ++k) {
            u = cascade.step(1.0f, 0.0f, 0.0f);
        }
        CHECK(u > 0.0f);
        CHECK(cascade.outer().last_command() == doctest::Approx(4.0f + (2.0f * 2.0f * 1e-3f)));
    }

    TEST_CASE("Cascade without InnerTicks of two Laws: constinit at one period, both on every tick") {
        // Laws at 1e-3 and 1e-4 without InnerTicks{10} do not compile here, as with InnerTicks{3}: no compile-fail test holds it
        static constexpr auto                                            kOuter = design::pid(design::Parallel{.Kp = 4.0, .Ki = 2.0}, 1e-3);
        static constexpr auto                                            kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, 1e-3);
        static constinit Cascade<Law<kOuter, float>, Law<kInner, float>> cascade;
        static constinit Cascade<Law<kOuter, float>, Law<kInner, float>> given{Law<kOuter, float>{}, Law<kInner, float>{}};
        CHECK(cascade.valid());
        CHECK(given.valid());
        CHECK(cascade.inner_ticks() == 1);
        static_cast<void>(cascade.step(1.0f, 0.0f, 0.0f));
        static_cast<void>(cascade.step(1.0f, 0.0f, 0.0f));
        CHECK(cascade.outer().last_command() == doctest::Approx(4.0f + (2.0f * 2.0f * 1e-3f))); // the outer law on both ticks
    }
}

// =============================================================================================
// The machinery every composite law shares (#430, controllers/detail/composite.hpp), on the
// smallest composite (chain_law.hpp): u = inner(w·r + outer(r, y), y)
// =============================================================================================

namespace {

using damp::test::Chain;
using damp::test::chain;

constexpr double kTs = 0.01;

constexpr auto pi_at(double Kp, double Ki, double Ts = kTs) {
    return design::pid(design::Parallel{.Kp = Kp, .Ki = Ki}, Ts, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
}
constexpr auto lqr_at(double R) {
    return design::state_feedback(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, kTs, design::LQRCost{.Q = 1.0, .R = R});
}

constexpr auto kOuterPi = pi_at(1.0, 2.0);
constexpr auto kInnerPi = pi_at(3.0, 4.0);
constexpr auto kOuterLqr = lqr_at(1.0);
constexpr auto kPair = chain(kOuterPi, kInnerPi, 0.5);
constexpr auto kAlone = chain(detail::NoPart{}, kInnerPi, 0.5); // the outer part left out
constexpr auto kAloneTwice = chain(detail::NoPart{}, kAlone, 0.5);
constexpr auto kOnLqr = chain(kOuterLqr, kInnerPi, 0.5);
constexpr auto kOuterMpc = design::mpc<5, 2>(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, kTs, design::MPCCost{});
constexpr auto kOnMpc = chain(kOuterMpc, kInnerPi, 0.5); // a part whose data stay members, and which bounds no input
constexpr auto kNested = chain(kOuterPi, kOnLqr, 0.25);  // a composite's part is a composite
constexpr auto kSmithed = chain(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, kTs, design::InputDelay<12>{0.1}), kInnerPi, 0.5);

constexpr auto kRetuned = chain(pi_at(0.5, 1.0), chain(lqr_at(4.0), pi_at(2.0, 8.0), 0.75), 1.5);

static_assert(kNested.success && kSmithed.success && kRetuned.success);

// Status: the first part's failure, whatever the operator's own check says, then that check's.
constexpr auto kNoTs = pi_at(1.0, 2.0, -1.0);
constexpr auto kNoR = lqr_at(-1.0);
static_assert(kNoTs.status == design::DesignStatus::invalid_sample_time && kNoR.status == design::DesignStatus::bad_weights);
static_assert(!chain(kNoTs, kNoR, 0.5).success && chain(kNoTs, kNoR, 0.5).status == design::DesignStatus::invalid_sample_time);
static_assert(chain(kNoR, kNoTs, -1.0).status == design::DesignStatus::bad_weights);
static_assert(chain(kOuterPi, kNoTs, 0.5).status == design::DesignStatus::invalid_sample_time);
static_assert(chain(kOuterPi, kInnerPi, -1.0).status == design::DesignStatus::invalid_parameter);
static_assert(chain(kOuterPi, chain(kOuterLqr, kNoTs, 0.5), 0.5).status == design::DesignStatus::invalid_sample_time); // from two levels down

// Each part is on the composite's spelling, the part's own runtime there.
template<typename L>
using outer_of = damp::remove_cvref_t<decltype(damp::declval<L&>().outer())>;
template<typename L>
using inner_of = damp::remove_cvref_t<decltype(damp::declval<L&>().inner())>;
static_assert(damp::is_same_v<inner_of<Law<kPair, float>::Dense>, Law<kInnerPi, float>::Dense>);
static_assert(damp::is_same_v<outer_of<inner_of<Law<kNested, float>::Dense>>, Law<kOuterLqr, float>::Dense>);
static_assert(damp::is_same_v<Law<kNested, float>::Dense, decltype(Chain{kNested.as<float>()})>); // what a result alone deduces
static_assert(damp::is_same_v<outer_of<Law<kOnMpc, float>::Dense>, Law<kOuterMpc, float>::Dense>);
static_assert(sizeof(outer_of<Law<kOnMpc, float>>) < sizeof(Law<kOuterMpc, float>::Dense)); // its QP in flash, and no rows for the limit it leaves out, inside a composite too

// An operator with a clamp of its own has no output part: it holds a limit unless it says otherwise,
// whatever its first part holds, so a Cascade around it looks for saturation.
constexpr auto kUnlimitedFirst = chain(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), design::pid(design::Parallel{.Kp = 1.0}, kTs), 0.5);
template<typename Runtime>
struct store_of;
template<typename T, typename Store>
struct store_of<Chain<T, Store>> {
    using type = Store;
};
using UnlimitedStore = store_of<detail::law_runtime<kUnlimitedFirst, double, detail::Storage::constants>::type>::type;
using OwnClamp = detail::CompositeCore<double, UnlimitedStore, 2, 2>;
static_assert(!detail::Access::holds_limit<detail::CompositeCore<double, UnlimitedStore, 2>, design::kind::ActuatorLimits> && !detail::Access::holds_limit<detail::CompositeCore<double, UnlimitedStore, 2>, design::kind::ActuatorRateLimits>);
static_assert(detail::Access::holds_limit<OwnClamp, design::kind::ActuatorLimits> && detail::Access::holds_limit<OwnClamp, design::kind::ActuatorRateLimits>);

// A part left out costs no RAM, and the others what they cost alone; the operator's datum is one scalar where it is a member.
template<const auto& Res>
constexpr size_t law_size = sizeof(Law<Res, float>);
template<const auto& Res>
constexpr size_t tunable_size = sizeof(typename Law<Res, float>::Tunable);
static_assert(law_size<kAlone> == law_size<kInnerPi>);
static_assert(tunable_size<kAlone> == tunable_size<kInnerPi> + sizeof(float));
static_assert(law_size<kAloneTwice> == law_size<kInnerPi>); // at two levels
static_assert(law_size<kPair> == law_size<kOuterPi> + law_size<kInnerPi>);
static_assert(law_size<kNested> == law_size<kOuterPi> + law_size<kOuterLqr> + law_size<kInnerPi>);

// What retunes: nothing on the Law, the whole on ::Tunable and ::Dense, and not where a part has no set_gains.
template<typename L, typename R>
concept TakesRedesign = requires(L& l, const R& r) { l.set_gains(r); };
template<typename L>
concept SetsLimits = requires(L& l) { l.set_limits(l.actuator_limits()); };
static_assert(!TakesRedesign<Law<kNested, float>, decltype(kNested)> && !SetsLimits<Law<kNested, float>>);
static_assert(TakesRedesign<Law<kNested, float>::Tunable, decltype(kNested)> && TakesRedesign<Law<kNested, float>::Dense, decltype(kNested)>);
static_assert(TakesRedesign<Law<kAlone, float>::Tunable, decltype(kAlone)>);
static_assert(!TakesRedesign<Law<kSmithed, float>::Tunable, decltype(kSmithed)>);

/** @brief The worst difference between two laws' commands over a run, over 1 + |u|. */
template<typename T, typename A, typename B>
double worst_apart(A& a, B& b, int n = 300) {
    double worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const T      r = static_cast<T>(0.4 * damp::sin(0.05 * k));
        const T      y = static_cast<T>(0.2 * damp::sin(0.031 * k));
        const T      ua = a.step(r, y);
        const T      ub = b.step(r, y);
        const double ref = static_cast<double>(ub);
        worst = damp::max(worst, damp::abs(static_cast<double>(ua) - ref) / (1.0 + damp::abs(ref)));
    }
    return worst;
}

/** @brief The composite wired by hand from its parts' own laws, for comparison. */
template<typename T>
struct ByHand {
    typename Law<kOuterPi, T>::Dense  outer{kOuterPi};
    typename Law<kOuterLqr, T>::Dense middle{kOuterLqr.as<T>()};
    typename Law<kInnerPi, T>::Dense  inner{kInnerPi};

    T step(T r, T y) {
        const T r1 = (static_cast<T>(0.25) * r) + outer.step(r, y);
        const T r2 = (static_cast<T>(0.5) * r1) + middle.step(ColVec<1, T>{y});
        return inner.step(r2, y);
    }
};

// Estimators as parts, each beside a redesign: the outer part only has to be held and retuned here.
constexpr auto pll_at(double omega_n, double leak) {
    return design::pll({.frequency = 50.0, .omega_n = omega_n}, 1e-4, design::SinglePhase{.integrator_leak = leak});
}
constexpr auto kOnPll = chain(pll_at(100.0, 0.0), kInnerPi, 0.5);
constexpr auto kOnFll = chain(design::sogi_fll({.frequency = 50.0}, 1e-4), kInnerPi, 0.5);
constexpr auto kOnRls = chain(design::rls<2>({.memory = 1.0, .p0 = 100.0}, kTs), kInnerPi, 0.5);
constexpr auto kOnRate = chain(design::exact_differentiator({.second_derivative = 500.0}, 1e-3), kInnerPi, 0.5);

// Designed when the program starts: nothing of it is constexpr.
volatile double measured_gain = 3.0;
const auto      kStartUp = chain(pi_at(1.0, 2.0), chain(lqr_at(1.0), pi_at(measured_gain, 4.0), 0.5), 0.25);

} // namespace

TEST_SUITE("Composite laws") {
    TEST_CASE_TEMPLATE("a nested composite ticks as its parts wired by hand, on every spelling", T, float, double) {
        const double                      tol = 256.0 * static_cast<double>(eps<T>());
        Law<kNested, T>                   constant;
        typename Law<kNested, T>::Tunable tunable;
        typename Law<kNested, T>::Dense   dense{kNested.as<T>()};
        ByHand<T>                         h1;
        ByHand<T>                         h2;
        ByHand<T>                         h3;
        CHECK(worst_apart<T>(constant, h1) <= tol);
        CHECK(worst_apart<T>(tunable, h2) <= tol);
        CHECK(worst_apart<T>(dense, h3) <= tol);

        constant.reset(); // every part, two levels down
        Law<kNested, T> fresh;
        CHECK(worst_apart<T>(constant, fresh) == 0.0);
    }

    TEST_CASE("a part that is an MPC without an ActuatorLimits runs without its rows, and as it runs alone") {
        Law<kOnMpc, float>    law;
        Law<kOuterMpc, float> outer;
        Law<kInnerPi, float>  inner;
        REQUIRE(law.valid());
        CHECK(law.outer().valid());
        for (int k = 0; k < 20; ++k) {
            const float r = 0.4F * damp::sin(0.3F * static_cast<float>(k));
            const float y = 0.2F * damp::sin(0.2F * static_cast<float>(k));
            const float ref = (0.5F * r) + outer.step(ColVec{y});
            CHECK(law.step(r, y) == doctest::Approx(inner.step(ref, y)));
        }
    }

    TEST_CASE_TEMPLATE("a composite designed at start-up deploys as its ::Dense", T, float, double) {
        REQUIRE(kStartUp.success);
        typename Law<kStartUp, T>::Dense law{kStartUp.as<T>()};
        ByHand<T>                        hand;
        CHECK(law.valid());
        CHECK(worst_apart<T>(law, hand) <= 256.0 * static_cast<double>(eps<T>()));

        const auto refused = chain(pi_at(1.0, 2.0), pi_at(measured_gain, 4.0), -measured_gain); // its parts run; its own check fails
        Chain      idle{damp::as<T>(refused)};
        CHECK(idle.inner().valid());
        CHECK_FALSE(idle.valid());
        CHECK(idle.step(T{1}, T{0}) == T{0});
        const auto broken = chain(pi_at(1.0, 2.0), pi_at(-measured_gain, 4.0, -measured_gain), 0.5); // a part's
        CHECK(broken.status == design::DesignStatus::invalid_sample_time);
        CHECK_FALSE(Chain{damp::as<T>(broken)}.valid());
    }

    TEST_CASE_TEMPLATE("set_gains(res) installs every part and the operator's data, or nothing", T, float, double) {
        const auto check = [&](auto law) {
            const auto untouched = law;
            const auto unchanged = [&] {
                auto a = law;
                auto b = untouched;
                return worst_apart<T>(a, b) == 0.0 && law.weight() == untouched.weight() && law.outer().gains().Kp == untouched.outer().gains().Kp
                    && law.inner().weight() == untouched.inner().weight() && law.inner().inner().gains().Kp == untouched.inner().inner().gains().Kp;
            };
            const auto with_inner = [&](const auto& inner) { return chain(kRetuned.outer, chain(kRetuned.inner.outer, inner, 0.75), 1.5); };

            CHECK_FALSE(law.set_gains(chain(kRetuned.outer, kRetuned.inner, -1.0))); // the operator's check
            CHECK(unchanged());
            CHECK_FALSE(law.set_gains(with_inner(pi_at(2.0, 8.0, -1.0)))); // the last part's design failed
            CHECK(unchanged());
            CHECK_FALSE(law.set_gains(with_inner(pi_at(2.0, 8.0, 2.0 * kTs)))); // designed at another period than the part runs at
            CHECK(unchanged());
            auto poisoned = kRetuned; // a success whose last part, or whose data, the runtime refuses
            poisoned.inner.inner.gains.Kp = runtime_nan();
            CHECK_FALSE(law.set_gains(poisoned));
            CHECK(unchanged());
            poisoned = kRetuned;
            poisoned.weight = runtime_nan();
            CHECK_FALSE(law.set_gains(poisoned));
            CHECK(unchanged());

            REQUIRE(law.set_gains(kRetuned));
            Law<kRetuned, T> fresh;
            CHECK(worst_apart<T>(law, fresh) <= 256.0 * static_cast<double>(eps<T>()));
        };
        check(typename Law<kNested, T>::Tunable{});
        check(typename Law<kNested, T>::Dense{kNested.as<T>()});

        // A gain the design's structure has no term for: ::Tunable refuses the whole, ::Dense takes it.
        const auto                        pid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 8.0, .Kd = 0.1}, kTs);
        const auto                        wider = chain(kRetuned.outer, chain(kRetuned.inner.outer, pid, 0.75), 1.5);
        typename Law<kNested, T>::Tunable tunable;
        typename Law<kNested, T>::Dense   dense{kNested.as<T>()};
        CHECK_FALSE(tunable.set_gains(wider));
        CHECK(tunable.outer().gains().Kp == T{1});
        CHECK(dense.set_gains(wider));
        CHECK(dense.inner().inner().gains().Kd == static_cast<T>(0.1));
    }

    TEST_CASE_TEMPLATE("a part's accessor retunes that part alone, and the limits are the output part's", T, float, double) {
        typename Law<kNested, T>::Tunable law;
        auto                              g = law.inner().inner().gains();
        g.Kp = T{7};
        REQUIRE(law.inner().inner().set_gains(g));
        CHECK(law.inner().inner().gains().Kp == T{7});
        CHECK(law.outer().gains().Kp == T{1});
        CHECK(law.weight() == static_cast<T>(0.25));

        auto lim = law.actuator_limits();
        CHECK(lim.upper[0] == T{2});
        lim = {.lower = {T{-1}}, .upper = {T{1}}};
        REQUIRE(law.set_limits(lim));
        CHECK(law.inner().inner().actuator_limits().upper[0] == T{1});
        CHECK(law.outer().actuator_limits().upper[0] == T{2});
        CHECK(law.step(T{50}, T{0}) == T{1});
        CHECK(law.last_command() == T{1});
        lim.upper = static_cast<T>(runtime_nan());
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == T{1});
    }

    TEST_CASE("a composite that holds an estimator takes a whole redesign, at the estimator's own period") {
        Law<kOnPll, float>::Tunable on_pll;
        CHECK(on_pll.set_gains(chain(pll_at(200.0, 3.0), kInnerPi, 0.75)));
        CHECK(on_pll.outer().gains().omega_n == 200.0f);
        CHECK(on_pll.outer().input().integrator_leak == 3.0f);
        CHECK(on_pll.weight() == 0.75f);

        Law<kOnFll, float>::Tunable on_fll;
        CHECK(on_fll.set_gains(chain(design::sogi_fll({.frequency = 60.0}, 1e-4), kInnerPi, 0.5)));
        CHECK_FALSE(on_fll.set_gains(chain(design::sogi_fll({.frequency = 55.0}, 2e-4), kInnerPi, 0.5)));
        CHECK(on_fll.outer().gains().frequency == 60.0f);

        Law<kOnRls, float>::Tunable on_rls;
        CHECK(on_rls.set_gains(chain(design::rls<2>({.memory = 2.0, .p0 = 100.0}, kTs), kInnerPi, 0.5)));
        CHECK_FALSE(on_rls.set_gains(chain(design::rls<2>({.memory = 3.0, .p0 = 100.0}, 2.0 * kTs), kInnerPi, 0.5)));
        CHECK(on_rls.outer().gains().memory == 2.0f);

        Law<kOnRate, float>::Tunable on_rate;
        CHECK(on_rate.set_gains(chain(design::exact_differentiator({.second_derivative = 100.0}, 1e-3), kInnerPi, 0.5)));
        CHECK_FALSE(on_rate.set_gains(chain(design::exact_differentiator({.second_derivative = 50.0}, 2e-3), kInnerPi, 0.5)));
        CHECK(on_rate.outer().gains().second_derivative == 100.0f);
    }

    TEST_CASE_TEMPLATE("a composite hands over through its parts", T, float, double) {
        typename Law<kNested, T>::Tunable law;
        const T                           r = static_cast<T>(0.3);
        const T                           y = static_cast<T>(0.1);
        law.track(static_cast<T>(0.6), r, y);
        CHECK(static_cast<double>(law.step(r, y)) == doctest::Approx(0.6).epsilon(1e-5));
    }
}

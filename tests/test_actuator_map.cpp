// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_actuator_map.cpp
 * @brief design::actuator_map (#369): an actuator's dead zone and curve inverted after a law, whose integral holds against the actuator's own limit
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/conditioning.hpp"
#include "damp/toolbox/lookup.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

constexpr double     kTs = 1e-3;
constexpr StateSpace kTank{.A = Matrix{{-10.0}}, .B = Matrix{{0.5}}, .C = Matrix{{1.0}}}; // y' = -10 y + 0.5 q, q a flow [L/min]

// A valve: an overlap of 0.2 A each way, and a flow that grows faster past half its stroke.
constexpr design::ActuatorCurve  kCurve{.command = {-1.0, -0.5, 0.0, 0.5, 1.0}, .output = {-30.0, -10.0, 0.0, 10.0, 30.0}};
constexpr design::DeadZone       kOverlap{.lower = -0.2, .upper = 0.2};
constexpr design::ActuatorLimits kCoil{.lower = {-1.0}, .upper = {1.0}}; // [A]: 26 L/min at the end

constexpr auto pi_of = [](double tracking) { return design::pid(design::Parallel{.Kp = 20.0, .Ki = 200.0}, kTs, design::AntiWindup{.tracking_time = tracking}); };
constexpr auto kPi = pi_of(0.0);
constexpr auto kLqgi = design::state_feedback(kTank, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 1e-3}, design::KalmanNoise{.Q = Matrix{{1e-2}}, .R = 1e-4}, design::IntegralAction{.Q = 100.0});

constexpr auto kValve = design::actuator_map(kPi, kCurve, kOverlap, kCoil);
constexpr auto kSlewed = design::actuator_map(kPi, kCurve, kOverlap, kCoil, design::ActuatorRateLimits{.lower = {-50.0}, .upper = {50.0}});
constexpr auto kFree = design::actuator_map(kPi, kCurve);
constexpr auto kZone = design::actuator_map(kPi, design::DeadZone{.lower = -10.0, .upper = 5.0}, design::ActuatorLimits{.lower = {-100.0}, .upper = {100.0}});
constexpr auto kFalls = design::actuator_map(kPi, design::ActuatorCurve{.command = {0, 1, 2}, .output = {30.0, 10.0, 0.0}}); // normally open
constexpr auto kLqgiValve = design::actuator_map(kLqgi, kCurve, kOverlap, kCoil);
static_assert(kValve && kSlewed && kFree && kZone && kFalls && kLqgiValve);
static_assert(SisoLaw<Law<kSlewed, float>, float> && SisoLaw<Law<kSlewed, float>::Tunable, float> && SisoLaw<Law<kSlewed, float>::Dense, float>);

// The refusals: a curve that folds back or stands still, a limit past its ends, a dead zone without 0 in it, and the law's own failure.
template<typename... Opts>
constexpr design::DesignStatus status_of(const Opts&... opts) {
    return design::actuator_map(kPi, opts...).status;
}
constexpr auto kBad = design::DesignStatus::invalid_parameter;
static_assert(status_of(design::ActuatorCurve{.command = {0.0, 1.0, 2.0}, .output = {0.0, 10.0, 9.0}}) == kBad);
static_assert(status_of(design::ActuatorCurve{.command = {0.0, 1.0, 2.0}, .output = {0.0, 0.0, 9.0}}) == kBad);
static_assert(status_of(design::ActuatorCurve{.command = {0.0, 2.0, 1.0}, .output = {0.0, 5.0, 9.0}}) == kBad);
static_assert(status_of(kCurve, kOverlap, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}) == design::DesignStatus::ok); // its ends, the overlap added
static_assert(status_of(kCurve, kOverlap, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.3}}) == kBad);
static_assert(status_of(kCurve, design::ActuatorLimits{.lower = {-1.1}, .upper = {1.0}}) == kBad);
constexpr design::DeadZone kSoft{.lower = -0.2, .upper = 0.2, .step_width = 0.05};
static_assert(status_of(kCurve, kSoft, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}) == design::DesignStatus::ok); // the same ends, 1.19975 at most asked for
static_assert(status_of(kCurve, kSoft, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.3}}) == kBad);
static_assert(status_of(design::DeadZone{.lower = 0.1, .upper = 0.2}) == kBad);
static_assert(status_of(design::DeadZone{.lower = -0.1, .upper = 0.2, .step_width = -1.0}) == kBad);
static_assert(status_of(kOverlap, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}) == kBad);
static_assert(design::actuator_map(design::pid(design::Parallel{.Kp = 1.0}, -1.0), kCurve).status == design::DesignStatus::invalid_sample_time);
static_assert(design::actuator_map(kPi, design::ActuatorCurve{.command = {0.0, 1.0, 1.0 + 1e-12}, .output = {0.0, 1.0, 2.0}}));
static_assert(!design::actuator_map(kPi, design::ActuatorCurve{.command = {0.0, 1.0, 1.0 + 1e-12}, .output = {0.0, 1.0, 2.0}}).as<float>()); // two points meet

// The curve and the limits are the type's: the Law holds the record of its last command alone.
static_assert(sizeof(Law<kValve, float>) == sizeof(Law<kFree, float>));
static_assert(sizeof(Law<kZone, float>::Tunable) < sizeof(Law<kValve, float>::Tunable));

/** @brief The valve itself, written apart from the library's inverse: the flow at the current @p amps. */
template<typename T>
T valve_flow(T amps) {
    const T a = static_cast<T>(damp::abs(amps));
    const T x = damp::clamp(a - static_cast<T>(0.2), T{0}, T{1});
    const T q = (x < T{0.5}) ? T{20} * x : T{10} + (T{40} * (x - T{0.5}));
    return (amps < T{0}) ? -q : q;
}

/** @brief The tank, held over kTs. */
template<typename T>
struct Tank {
    T              y{0};
    constexpr void run(T q) {
        const T a = static_cast<T>(damp::exp(-10.0 * kTs));
        y = (a * y) + ((T{1} - a) * static_cast<T>(0.05) * q);
    }
};

} // namespace

TEST_SUITE("Actuator map") {
    TEST_CASE_TEMPLATE("inside the limits it is the law, the exchanged table, and inverse_deadband by hand, on every spelling", T, float, double) {
        const auto worst = [](auto law) {
            typename Law<kPi, T>::Dense pi{damp::as<T>(kPi)};
            const Lut1D<5, T>           inverse{{T{-30}, T{-10}, T{0}, T{10}, T{30}}, {T{-1}, T{-0.5}, T{0}, T{0.5}, T{1}}};
            T                           out{0};
            for (int k = 0; k < 500; ++k) {
                const T r = static_cast<T>(0.8 * damp::sin(0.05 * k));
                const T hand = inverse_deadband(inverse(pi.step(r, T{0})), static_cast<T>(0.2));
                out = damp::max(out, damp::abs(law.step(r, T{0}) - hand));
            }
            return out;
        };
        static constexpr auto kWide = design::actuator_map(kPi, kCurve, kOverlap, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}});
        CHECK(worst(Law<kWide, T>{}) <= T{8} * eps<T>());
        CHECK(worst(typename Law<kWide, T>::Tunable{}) <= T{8} * eps<T>());
        CHECK(worst(typename Law<kWide, T>::Dense{damp::as<T>(kWide)}) <= T{8} * eps<T>());
    }

    TEST_CASE_TEMPLATE("the inverse and the actuator go round to rounding, on a rising curve, a falling one, and a dead zone alone", T, float, double) {
        const auto check = [](const auto& map, T lo, T hi) {
            for (int k = 0; k <= 200; ++k) {
                const T v = lo + ((hi - lo) * static_cast<T>(k) / T{200});
                CHECK(damp::abs(map.output_at(map.command_for(v)) - v) <= T{32} * eps<T>() * damp::max(damp::abs(lo), damp::abs(hi)));
            }
        };
        check(damp::as<T>(kValve).map, T{-30}, T{30});
        check(damp::as<T>(kFalls).map, T{0}, T{30});
        check(damp::as<T>(kZone).map, T{-50}, T{50});

        const auto falls = damp::as<T>(kFalls).map;
        CHECK(falls.command_for(T{30}) == T{0});
        CHECK(falls.command_for(T{5}) == T{1.5});
        CHECK(falls.command_for(T{99}) == T{0}); // past the curve: its end
        CHECK(falls.output_at(T{0.5}) == T{20});

        const auto valve = damp::as<T>(kValve).map;
        for (int k = -120; k <= 120; ++k) {
            const T amps = static_cast<T>(0.01 * k);
            CHECK(damp::abs(valve.output_at(amps) - valve_flow(amps)) <= T{64} * eps<T>() * T{30});
        }

        // Inside a dead zone the actuator gives what its curve does at 0: nothing on a curve through the origin, and else that.
        CHECK(valve.output_at(static_cast<T>(0.1)) == T{0});
        const auto leaks = damp::as<T>(design::actuator_map(kPi, design::ActuatorCurve{.command = {0.0, 1.0}, .output = {2.0, 30.0}}, kOverlap)).map;
        CHECK(leaks.output_at(static_cast<T>(0.1)) == T{2});
        CHECK(leaks.output_at(leaks.command_for(T{1})) == T{2}); // the least it gives
        const auto open = damp::as<T>(design::actuator_map(kPi, design::ActuatorCurve{.command = {0.0, 1.0}, .output = {30.0, 0.0}}, kOverlap)).map;
        CHECK(open.output_at(static_cast<T>(0.1)) == T{30});

        // A soft step across the zone is continuous through 0, and full past it.
        const auto soft = damp::as<T>(design::actuator_map(kPi, design::DeadZone{.lower = -10.0, .upper = 5.0, .step_width = 0.1})).map;
        CHECK(damp::abs(soft.command_for(static_cast<T>(0.001)) - soft.command_for(static_cast<T>(-0.001))) < static_cast<T>(0.2));
        CHECK(static_cast<double>(soft.command_for(T{20})) == doctest::Approx(25.0).epsilon(1e-4));
        CHECK(static_cast<double>(soft.command_for(T{-20})) == doctest::Approx(-30.0).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("held at the coil's limit for long the integral holds, and the valve leaves the limit at once", T, float, double) {
        constexpr design::ActuatorLimits kHalf{.lower = {-0.6}, .upper = {0.6}}; // [A]: 8 L/min, which hold 0.4, far inside the curve
        const T                          end = static_cast<T>(0.6);
        for (const double tracking : {0.0, kTs, 0.05}) {
            CAPTURE(tracking);
            ActuatorMap   law{damp::as<T>(design::actuator_map(pi_of(tracking), kCurve, kOverlap, kHalf))};
            PIDController alone{damp::as<T>(pi_of(tracking))}; // the valve's inverse by hand, the clamp not reported
            Tank<T>       tank;
            Tank<T>       wound;
            T             held{0};
            int           leaves = 0;
            int           leaves_wound = 0;
            double        after = 0.0;
            for (int k = 0; k < 24000; ++k) {
                const T r = static_cast<T>((k > 200 && k < 20000) ? 0.5 : 0.2);
                const T amps = law.step(r, tank.y);
                CHECK(damp::abs(amps) <= end);
                if (k == 10000) {
                    held = law.law().i_term();
                    CHECK(amps == end);
                }
                if (k == 19999) {
                    CHECK(damp::abs(law.law().i_term() - held) <= static_cast<T>(1e-3) * damp::max(T{1}, damp::abs(held)));
                    CHECK(damp::abs(law.law().i_term()) < T{9}); // the 8 L/min the valve gives, not the 30 of its curve
                }
                leaves += (k >= 20000 && amps == end) ? 1 : 0;
                after += (k >= 20000) ? static_cast<double>(damp::abs(r - tank.y)) * kTs : 0.0;
                tank.run(valve_flow(amps));

                const T by_hand = damp::clamp(damp::as<T>(kValve).map.command_for(alone.step(r, wound.y)), -end, end);
                leaves_wound += (k >= 20000 && by_hand == end) ? 1 : 0;
                wound.run(valve_flow(by_hand));
            }
            CHECK(leaves == 0);
            CHECK(leaves_wound > 1000);
            CHECK(after < 0.15);
            CHECK(static_cast<double>(tank.y) == doctest::Approx(0.2).epsilon(1e-3));
        }
    }

    TEST_CASE_TEMPLATE("a soft step across the zone leaves the limits the actuator's whole travel", T, float, double) {
        ActuatorMap law{damp::as<T>(design::actuator_map(kPi, kCurve, kSoft))};
        auto        lim = law.limits();
        lim.actuator = {.lower = {static_cast<T>(-1.2)}, .upper = {static_cast<T>(1.2)}};
        CHECK(law.set_limits(lim));
        const T end = law.step(T{3}, T{0}); // past the curve
        CHECK(end <= static_cast<T>(1.2));
        CHECK(static_cast<double>(law.output_at(end)) == doctest::Approx(30.0).epsilon(1e-3));
        lim.actuator.upper(0) = static_cast<T>(1.21);
        CHECK_FALSE(law.set_limits(lim));
    }

    TEST_CASE_TEMPLATE("a law that asks past the curve is held at its end, with no limit given", T, float, double) {
        Law<kFree, T> law;
        for (int k = 0; k < 5000; ++k) {
            CHECK(law.step(T{3}, T{0}) == T{1});
        }
        CHECK(damp::abs(law.law().i_term()) < T{1}); // 20·3 alone is past the 30 L/min
        CHECK(law.step(T{-1}, T{0}) < T{0});
    }

    TEST_CASE_TEMPLATE("a later clamp and an added command are reported in the actuator's unit, and the estimator takes what the valve gave", T, float, double) {
        Law<kLqgiValve, T> law;
        Tank<T>            tank;
        for (int k = 0; k < 4000; ++k) {
            const T own = law.step(T{3}, tank.y);
            const T amps = damp::clamp(own + static_cast<T>(0.05), static_cast<T>(-0.8), static_cast<T>(0.8)); // 0.05 A added, then a tighter clamp
            law.back_calculate(amps, static_cast<T>(0.05));
            tank.run(valve_flow(amps));
        }
        CHECK(damp::abs(law.law().state_estimate()(0) - tank.y) < static_cast<T>(1e-3));

        // Nothing cut: the law goes on as if nothing was reported.
        Law<kValve, T> told;
        Law<kValve, T> alone;
        for (int k = 0; k < 50; ++k) {
            const T r = static_cast<T>(0.01 * k);
            const T u = told.step(r, T{0});
            CHECK(damp::abs(u - alone.step(r, T{0})) <= T{8} * eps<T>());
            told.back_calculate(u + static_cast<T>(0.1), static_cast<T>(0.1));
        }
    }

    TEST_CASE_TEMPLATE("the limits are the actuator's, in rate too, and one past the curve is refused", T, float, double) {
        typename Law<kSlewed, T>::Tunable law;
        T                                 last = law.last_command();
        CHECK(last == T{0});
        for (int k = 0; k < 200; ++k) {
            const T u = law.step((k % 100 < 50) ? T{2} : T{-2}, T{0});
            CHECK(damp::abs(u) <= T{1});
            CHECK(damp::abs(u - last) <= static_cast<T>(0.05) + (T{4} * eps<T>())); // 50 A/s over 1 ms, across the overlap too
            last = u;
        }
        auto lim = law.limits();
        lim.actuator.upper(0) = static_cast<T>(1.3); // the valve is fully open at 1.2
        CHECK_FALSE(law.set_limits(lim));
        lim.actuator.upper(0) = runtime_nan<T>();
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.limits().actuator.upper(0) == T{1});
        lim.actuator.upper(0) = static_cast<T>(0.6);
        CHECK(law.set_limits(lim));
        for (int k = 0; k < 100; ++k) {
            last = law.step(T{2}, T{0});
        }
        CHECK(last == static_cast<T>(0.6));

        const auto softer = design::pid(design::Parallel{.Kp = 1.0, .Ki = 1.0}, kTs, design::AntiWindup{.tracking_time = 0.0});
        const auto other = design::ActuatorCurve{.command = {-1.0, -0.5, 0.0, 0.5, 1.0}, .output = {-60.0, -20.0, 0.0, 20.0, 60.0}};
        CHECK(law.set_gains(design::actuator_map(softer, other, kOverlap)));
        CHECK(law.law().gains().Kp == T{1});
        CHECK(damp::abs(law.output_at(static_cast<T>(0.7)) - T{20}) <= T{64} * eps<T>() * T{20});
        CHECK(law.limits().actuator.upper(0) == static_cast<T>(0.6)); // the last ones set
    }

    TEST_CASE_TEMPLATE("a hand-over starts from the actuator's command", T, float, double) {
        const auto check = [](auto law) {
            const T y = static_cast<T>(0.1);
            for (const T u : {static_cast<T>(0.45), static_cast<T>(-0.9)}) {
                law.track(u, y, y);
                CHECK(law.last_command() == u);
                CHECK(static_cast<double>(law.step(y, y)) == doctest::Approx(static_cast<double>(u)).epsilon(1e-4));
            }
            law.track(T{5}, y, y); // past the limit
            CHECK(static_cast<double>(law.step(y, y)) == doctest::Approx(1.0).epsilon(1e-4));
            law.reset();
            CHECK(law.step(y, y) == T{0});
        };
        check(Law<kValve, T>{});
        check(typename Law<kValve, T>::Tunable{});
        check(typename Law<kValve, T>::Dense{damp::as<T>(kValve)});

        typename Law<kValve, T>::Dense started; // no design yet
        CHECK_FALSE(started.valid());
        CHECK(started.step(T{1}, T{0}) == T{0});
        CHECK(started.set_gains(kValve));
        CHECK(started.step(T{3}, T{0}) == T{1});
    }

    TEST_CASE_TEMPLATE("about an operating point it rests at the current for the point's flow, and moves with it", T, float, double) {
        constexpr auto        kAt = design::OperatingPoint{.x = {1.0}, .u = {20.0}, .y = {1.0}};
        static constexpr auto kAbout = design::actuator_map(design::pid(kTank, kTs, design::LoopShape{.crossover = 30.0}, kAt), kCurve, kOverlap, kCoil);
        static_assert(kAbout);
        typename Law<kAbout, T>::Tunable law;
        const double                     open = 0.95; // 0.2 + 0.75: 20 L/min
        CHECK(static_cast<double>(law.last_command()) == doctest::Approx(open).epsilon(1e-6));
        CHECK(static_cast<double>(law.step(T{1}, T{1})) == doctest::Approx(open).epsilon(1e-6));
        CHECK(law.set_operating_point(design::OperatingPoint{.x = {0.5}, .u = {10.0}, .y = {0.5}}));
        CHECK(static_cast<double>(law.step(T{0.5}, T{0.5})) == doctest::Approx(0.7).epsilon(1e-6));
        CHECK(law.operating_point().u(0) == T{10});
    }

    TEST_CASE_TEMPLATE("the map goes after a composite, and a prefilter ahead of it", T, float, double) {
        static constexpr auto kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);
        static constexpr auto kForward = design::actuator_map(design::feedforward(kPi, 20.0), kCurve, kOverlap, kCoil);
        static constexpr auto kFiltered = design::actuator_map(design::series(kPi, design::lowpass_1st({.cutoff = 100.0}, kTs)), kCurve, kOverlap, kCoil);
        static constexpr auto kAhead = design::prefilter(kValve, kSmooth);
        const auto            settles = [](auto law) {
            static_assert(SisoLaw<decltype(law), T>);
            Tank<T> tank;
            for (int k = 0; k < 6000; ++k) {
                tank.run(valve_flow(law.step((k < 3000) ? T{3} : T{0.5}, tank.y)));
            }
            CHECK(static_cast<double>(tank.y) == doctest::Approx(0.5).epsilon(0.01));
        };
        settles(Law<kForward, T>{});
        settles(Law<kFiltered, T>{});
        settles(Law<kAhead, T>{});
    }
}

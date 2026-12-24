// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_series.cpp
 * @brief design::series (#433): a filter on a law's command, the actuator's limits after it, and the law held against both
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/filters/fir.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/lowpass.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

constexpr double     kTs = 0.01;
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

constexpr auto kOne = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};
constexpr auto kTwo = design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}};

constexpr auto section_of = [](double b0, double b1, double a1, double Ts = kTs) { return design::FirstOrderSectionResult<double>{.b0 = b0, .b1 = b1, .a1 = a1, .Ts = Ts}; };

// The filters a command goes through.
constexpr auto kNotch = design::notch({.center = 5.0, .Q = 1.0}, kTs);
constexpr auto kLow = design::lowpass_2nd({.cutoff = 1.0}, kTs); // Tustin: a small direct term
constexpr auto kProper = section_of(0.0, 0.1, -0.9);             // strictly proper: none
constexpr auto kLead = section_of(4.0, -3.4, -0.4);              // a direct term of 4, a gain of 1 at DC
constexpr auto kHalf = section_of(0.05, 0.0, -0.9);              // a gain of 0.5

constexpr auto kPi = design::pid(design::Parallel{.Kp = 3.0, .Ki = 4.0}, kTs);
constexpr auto kPiTracking = design::pid(design::Parallel{.Kp = 3.0, .Ki = 4.0}, kTs, design::AntiWindup{.tracking_time = 0.3});
constexpr auto kLqi = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(4.0, 1.0), .R = 1.0}, design::IntegralAction{.Q = 2.0});
constexpr auto kLqiFast = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(4.0, 1.0), .R = 1.0}, design::IntegralAction{.Q = 2.0}, design::AntiWindup{.tracking_time = kTs});
constexpr auto kLqgi = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(4.0, 1.0), .R = 1.0}, design::KalmanNoise{.Q = diag(1e-3, 1e-1), .R = 1e-4}, design::IntegralAction{.Q = 2.0});
constexpr auto kMpc = design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::TrackedOutputs{});

constexpr auto kPiNotch = design::series(kPi, kNotch, kOne);
constexpr auto kPiTrackingLead = design::series(kPiTracking, kLead, kOne, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}});
constexpr auto kPiFree = design::series(kPi, kNotch);
constexpr auto kLqiNotch = design::series(kLqi, kNotch, kOne);
constexpr auto kLqgiHalf = design::series(kLqgi, kHalf, kOne);
constexpr auto kMpcLow = design::series(kMpc, kNotch, kOne);
static_assert(kPiNotch && kPiTrackingLead && kPiFree && kLqiNotch && kLqgiHalf && kMpcLow);

// The refusals: a gain at DC that is 0 or below, a filter that is not stable, another period, a limit that is no box, and a part's own failure first.
static_assert(design::series(kPi, design::FirResult<4, double>{.b = {0.5, 0.5, 0.5, 0.5}, .n_taps = 4, .Ts = kTs, .success = true, .status = design::DesignStatus::ok}));
static_assert(design::series(kPi, design::lowpass_2nd(design::SecondOrderSpec{.cutoff = 4.0F}, 0.01F))); // a filter in float beside a law in double: the Law runs both in its own scalar
static_assert(design::series(kPi, design::highpass_1st({.cutoff = 1.0}, kTs)).status == design::DesignStatus::bad_filter);
static_assert(design::series(kPi, design::FirResult<3, double>{.b = {0.3, -0.2, -0.1}, .n_taps = 3, .Ts = kTs, .success = true, .status = design::DesignStatus::ok}).status == design::DesignStatus::bad_filter);
static_assert(design::series(kPi, section_of(-0.1, 0.0, -0.9)).status == design::DesignStatus::bad_filter); // a sign inversion
static_assert(design::series(kPi, section_of(-0.1, 0.0, -1.1)).status == design::DesignStatus::bad_filter); // b/a = 1, its pole at z = 1.1
static_assert(design::series(kPi, section_of(0.1, 0.0, -0.9, 0.02)).status == design::DesignStatus::invalid_sample_time);
static_assert(design::series(kPi, kNotch, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
static_assert(design::series(design::pid(design::Parallel{.Kp = 1.0}, -1.0), section_of(-0.1, 0.0, -0.9)).status == design::DesignStatus::invalid_sample_time);

// The limits are the type's, and a limit left out is no RAM.
static_assert(sizeof(Law<kPiNotch, float>) == sizeof(Law<kPiFree, float>));
static_assert(sizeof(Law<kPiFree, float>) < sizeof(Law<kPiTrackingLead, float>)); // the move limit's base
static_assert(sizeof(Law<kPiFree, float>::Tunable) < sizeof(Law<kPiNotch, float>::Tunable));

/** @brief The parts wired by hand: the law, the filter on its command, a clamp, and the report the issue asks for, on the tick itself. */
template<typename T, typename Alone, typename Filter>
struct ByHand {
    Alone  law;
    Filter filter;
    T      dc;     // the filter's gain at DC
    T      direct; // its direct term

    template<typename Tick>
    T step(const Tick& tick) {
        const T u = tick(law);
        const T y = filter.step(u);
        const T v = damp::clamp(y, T{-1}, T{1});
        const T room = (v / dc) - u;
        T       cut = (v - y) / damp::max(dc, damp::abs(direct));
        cut = (y > v) ? damp::max(cut, damp::min(room, T{0})) : damp::min(cut, damp::max(room, T{0}));
        law.back_calculate(v, v - u - cut);
        return v;
    }
};

/** @brief The worst difference between @p Res's commands and those of its parts by hand, on each spelling, @p tick(law, k) running a law. */
template<const auto& Res, typename T, typename Tick>
double worst_apart(const Tick& tick) {
    static constexpr auto kLaw = Res.law;
    static constexpr auto kFilter = Res.filter;
    const auto            run = [&](auto law) {
        ByHand<T, typename Law<kLaw, T>::Dense, typename Law<kFilter, T>::Dense> hand{
            typename Law<kLaw, T>::Dense{damp::as<T>(kLaw)}, typename Law<kFilter, T>::Dense{damp::as<T>(kFilter)}, static_cast<T>(design::detail::signal_filter(kFilter).dc), static_cast<T>(kFilter.b0)
        };
        double worst = 0.0;
        for (int k = 0; k < 600; ++k) {
            const T u = tick(law, k);
            const T v = hand.step([&](auto& alone) { return tick(alone, k); });
            worst = damp::max(worst, static_cast<double>(damp::abs(u - v)));
        }
        return worst;
    };
    return damp::max(run(Law<Res, T>{}), damp::max(run(typename Law<Res, T>::Tunable{}), run(typename Law<Res, T>::Dense{damp::as<T>(Res)})));
}

/** @brief What a long clamp did to a law: its largest command while held, and the ticks until the input left the limit once the reference could be met. */
struct Held {
    double peak{0.0};
    int    leaves{-1};
};

/** @brief @p law on the plant @p sys, 20 s at @p far, which the clamp keeps out of reach, then at @p near. */
template<typename T, typename L, size_t NX, typename Tick>
Held held_long(L law, const StateSpace<NX, 1, 1>& sys, T far, T near, const Tick& tick) {
    const auto    plant = damp::as<T>(*discretize(sys, kTs));
    ColVec<NX, T> x{};
    Held          out;
    for (int k = 0; k < 2200; ++k) {
        const T u = tick(law, k < 2000 ? far : near, x);
        if (k > 100 && k < 2000) {
            out.peak = damp::max(out.peak, static_cast<double>(damp::abs(law.law().last_command())));
        }
        if (k >= 2000 && out.leaves < 0 && u < law.actuator_limits().upper[0]) {
            out.leaves = k - 2000;
        }
        x = ColVec<NX, T>((plant.A * x) + (plant.B * ColVec<1, T>{u}));
    }
    return out;
}

// A law whose Require passes on its own loop, and behind a low-pass that its design does not know of.
constexpr auto kSlowFilter = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kShape = design::LoopShape{.crossover = 10.0, .phase_margin = 60.0};
constexpr auto kChecked = design::pid(kLag, kTs, kShape, design::Require{.phase_margin = 55});
constexpr auto kUnchecked = design::series(kChecked, kSlowFilter);
constexpr auto kBehind = design::loop_margins(kLag, kUnchecked.law, design::MeasurementFilter{kUnchecked.filter});
static_assert(kChecked && kUnchecked && kBehind.success);
static_assert(kChecked.margins.phase_margin > 55.0 && kBehind.phase_margin < 30.0);
static_assert(![]<typename R>(const R&) { return requires(const R& r) { r.margins; }; }(kUnchecked.law)); // the composite carries no certificate that its filter voids
// With the filter in the law's design, its Require checks the loop that the series runs.
constexpr auto kKnown = design::pid(kLag, kTs, design::LoopShape{.crossover = 4.0, .phase_margin = 60.0}, design::MeasurementFilter{kSlowFilter}, design::Require{.phase_margin = 55});
static_assert(kKnown && kKnown.margins.phase_margin == design::loop_margins(kLag, design::series(kKnown, kSlowFilter).law, design::MeasurementFilter{kSlowFilter}).phase_margin);

/** @brief How much larger the output of kUnchecked's loop on kLag is after 30 s than after 10 s, the plant's input scaled by @p gain. */
double growth(double gain) {
    const auto              plant = *discretize(kLag, kTs);
    Law<kUnchecked, double> law;
    double                  x = 1.0;
    double                  early = 0.0;
    double                  late = 0.0;
    for (int k = 0; k < 3000; ++k) {
        x = (plant.A(0, 0) * x) + (plant.B(0, 0) * gain * law.step(0.0, x));
        double& peak = (k < 1000) ? early : late;
        if (k >= 2500 || (k >= 500 && k < 1000)) {
            peak = damp::max(peak, damp::abs(x));
        }
    }
    return late / early;
}

} // namespace

TEST_SUITE("Series") {
    TEST_CASE("the loop that runs has the margins of the law behind the filter, which loop_margins measures, and not its Require's") {
        const double limit = damp::pow(10.0, kBehind.gain_margin_db / 20.0);
        CHECK(growth(0.9 * limit) < 1.0);
        CHECK(growth(1.1 * limit) > 1.0);
        CHECK(kBehind.gain_margin_db > kChecked.margins.gain_margin_db + 6.0); // the law's own margins are another loop's, this one's too low and its phase margin too high
    }

    TEST_CASE_TEMPLATE("it is its parts wired by hand, with one report a tick, on every spelling", T, float, double) {
        const double tol = 512.0 * static_cast<double>(eps<T>());
        const auto   ref = [](int k) { return (k % 300 < 150) ? T{1} : static_cast<T>(-0.5); };
        const auto   reading = [](int k) { return static_cast<T>(0.6 * damp::sin(0.031 * k)); };
        const auto   by_y = [&](auto& law, int k) { return law.step(ref(k), reading(k)); };
        const auto   by_x = [&](auto& law, int k) { return law.step(ref(k), ColVec<2, T>{reading(k), reading(k + 9)}); };
        CHECK(worst_apart<kPiNotch, T>(by_y) <= tol);
        CHECK(worst_apart<kLqiNotch, T>(by_x) <= 4.0 * tol);
        CHECK(worst_apart<kLqgiHalf, T>(by_y) <= 8.0 * tol);
        CHECK(worst_apart<kMpcLow, T>(by_x) <= 64.0 * tol);
    }

    TEST_CASE_TEMPLATE("behind a clamp held for long the law does not wind up, and leaves it promptly", T, float, double) {
        const auto by_y = [](auto& law, T r, const auto& x) { return law.step(r, x(0)); };
        const auto on_pi = [&](auto law) { return held_long<T>(law, kLag, T{3}, static_cast<T>(0.5), by_y); };
        const auto check_filter = [&](const auto& filter, double gain) {
            for (const double tracking : {0.0, kTs, 0.05, 0.3}) {
                CAPTURE(tracking);
                const auto pi = design::pid(design::Parallel{.Kp = 3.0, .Ki = 4.0}, kTs, design::AntiWindup{.tracking_time = tracking});
                const Held held = on_pi(Series{damp::as<T>(design::series(pi, filter, kOne))});
                CHECK(held.peak < 11.0 / damp::min(gain, 1.0)); // Kp·r = 9, and what the filter's lag lets in; unheld it passes 160
                CHECK(held.leaves >= 0);
                CHECK(held.leaves <= 40); // the low-pass at 1 Hz answers in 35 ticks
            }
        };
        check_filter(kNotch, 1.0);
        check_filter(kLow, 1.0); // at a tracking time below its lag, a correction with no bound on it grows without end
        check_filter(design::lowpass_2nd({.cutoff = 5.0}, kTs), 1.0);
        check_filter(kProper, 1.0);
        check_filter(kLead, 1.0);
        check_filter(kHalf, 0.5);

        // An LQI: its command is the integrator's too. The cart runs to the reference at the limit, and settles.
        const auto on_lqi = [&](const auto& law, const auto& filter) {
            const auto   plant = damp::as<T>(*discretize(kCart, kTs));
            Series       loop{damp::as<T>(design::series(law, filter, kOne))};
            ColVec<2, T> x{};
            double       top = 0.0;
            for (int k = 0; k < 4000; ++k) {
                const T u = loop.step(T{8}, x);
                x = ColVec<2, T>((plant.A * x) + (plant.B * ColVec<1, T>{u}));
                top = damp::max(top, static_cast<double>(x(0)));
            }
            CHECK(top < 14.0);
            CHECK(static_cast<double>(x(0)) == doctest::Approx(8.0).epsilon(0.02));
        };
        on_lqi(kLqi, kNotch);
        on_lqi(kLqi, kLow);
        on_lqi(kLqiFast, kNotch);
        on_lqi(kLqiFast, kLow);
        on_lqi(kLqiFast, kProper);
        on_lqi(kLqiFast, kLead);
    }

    TEST_CASE_TEMPLATE("behind a filter that rings the input holds the limit from a tracking time of Q/(pi fc) on, or with none", T, float, double) {
        // The table on design::series, and one of its filters that do not ring.
        constexpr double kCut = 3.0;
        const auto       lowest = [](const auto& filter, double tracking) {
            const auto pi = design::pid(design::Parallel{.Kp = 3.0, .Ki = 4.0}, kTs, design::AntiWindup{.tracking_time = tracking});
            Series     loop{damp::as<T>(design::series(pi, filter, kOne))};
            const T    a = static_cast<T>(damp::exp(-kTs));
            T          y{0};
            T          low{1};
            for (int k = 0; k < 2000; ++k) {
                const T u = loop.step(T{3}, y);
                low = (k >= 300) ? damp::min(low, u) : low;
                y = (a * y) + ((T{1} - a) * u);
            }
            return static_cast<double>(low);
        };
        for (const double q : {1.0, 2.0, 3.0}) {
            CAPTURE(q);
            const auto filter = design::lowpass_2nd({.cutoff = kCut, .Q = q}, kTs);
            CHECK(lowest(filter, q / (damp::numbers::pi_v<double> * kCut)) == 1.0);
            CHECK(lowest(filter, 0.0) == 1.0);
        }
        CHECK(lowest(design::lowpass_2nd({.cutoff = kCut, .Q = 1.0}, kTs), kTs) == 1.0);
        CHECK(lowest(design::lowpass_2nd({.cutoff = kCut, .Q = 2.0}, kTs), kTs) == doctest::Approx(0.84).epsilon(0.02));
        CHECK(lowest(design::lowpass_2nd({.cutoff = kCut, .Q = 3.0}, kTs), kTs) == doctest::Approx(0.41).epsilon(0.05));
        CHECK(lowest(design::notch({.center = 2.0, .Q = 20.0}, kTs), kTs) == 1.0);
    }

    TEST_CASE_TEMPLATE("a clamp after its own is counted once: as if the limits were the tighter ones", T, float, double) {
        static constexpr auto kWide = design::series(kPiTracking, kNotch, kTwo);
        static constexpr auto kTight = design::series(kPiTracking, kNotch, kOne);
        Law<kWide, T>         wide;
        Law<kTight, T>        tight;
        for (int k = 0; k < 400; ++k) {
            const T r = (k < 300) ? T{3} : T{0};
            const T v = damp::clamp(wide.step(r, T{0}), T{-1}, T{1});
            wide.back_calculate(v);
            CHECK(static_cast<double>(damp::abs(v - tight.step(r, T{0}))) <= 64.0 * static_cast<double>(eps<T>()));
        }
        // With a feedforward added before that clamp, the law's share is what is left of it.
        Law<kTight, T> fed;
        Law<kTight, T> alone;
        CHECK(fed.step(T{0}, T{0}) == alone.step(T{0}, T{0}));
        fed.back_calculate(static_cast<T>(0.5), static_cast<T>(0.5)); // nothing was cut
        CHECK(damp::abs(fed.step(T{0}, T{0}) - alone.step(T{0}, T{0})) <= T{8} * eps<T>());
    }

    TEST_CASE_TEMPLATE("an estimator in the law takes the input the plant got", T, float, double) {
        const auto        plant = damp::as<T>(*discretize(kCart, kTs));
        Law<kLqgiHalf, T> loop; // a filter of gain 0.5, and the clamp: the law's own command is neither
        ColVec<2, T>      x{};
        double            worst = 0.0;
        for (int k = 0; k < 800; ++k) {
            const T u = loop.step(T{4}, x(0));
            worst = damp::max(worst, static_cast<double>(damp::abs(loop.law().state_estimate()(1) - x(1))));
            x = ColVec<2, T>((plant.A * x) + (plant.B * ColVec<1, T>{u}));
        }
        CHECK(worst <= 4096.0 * static_cast<double>(eps<T>()));
    }

    TEST_CASE_TEMPLATE("a hand-over starts from u, clamped into the limits", T, float, double) {
        const T    tol = static_cast<T>(256) * eps<T>();
        const auto check = [&](auto law, auto m, T u, T expected) {
            for (int k = 0; k < 7; ++k) {
                static_cast<void>(law.step(static_cast<T>(0.3), m));
            }
            const T r = static_cast<T>(0.1); // no error: the integral adds nothing on the next tick
            law.track(static_cast<T>(-0.4), T{2}, m);
            law.track(u, r, m);
            CHECK(law.last_command() == u);
            CHECK(damp::abs(law.step(r, m) - expected) <= tol);
        };
        static constexpr auto kPiHalf = design::series(kPiTracking, kHalf, kOne);
        static constexpr auto kTwice = design::series(kPiNotch, kHalf, kOne); // a composite is a law as any
        const T               y = static_cast<T>(0.1);
        const T               u = static_cast<T>(0.6);
        check(Law<kPiNotch, T>{}, y, u, u);
        check(Law<kPiHalf, T>{}, y, u, u); // the law tracks 1.2
        check(Law<kPiHalf, T>{}, y, T{5}, T{1});
        check(Law<kPiTrackingLead, T>{}, y, u, u);
        check(Law<kTwice, T>{}, y, static_cast<T>(0.4), static_cast<T>(0.4));
        check(Law<kLqiNotch, T>{}, ColVec<2, T>{y, T{0}}, u, u);
    }

    TEST_CASE_TEMPLATE("the limits are the output's, in rate too, and set_gains takes a redesign whole", T, float, double) {
        typename Law<kPiTrackingLead, T>::Tunable law;
        T                                         last{0};
        for (int k = 0; k < 60; ++k) {
            const T u = law.step((k % 20 < 10) ? T{3} : T{-3}, T{0});
            CHECK(damp::abs(u) <= T{1});
            CHECK(damp::abs(u - last) <= static_cast<T>(0.2) + (T{4} * eps<T>())); // 20 per second over 10 ms
            last = u;
        }
        auto lim = law.actuator_limits();
        lim.upper = runtime_nan<T>();
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == T{1});
        lim.upper = static_cast<T>(0.5);
        CHECK(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == static_cast<T>(0.5));

        const auto softer = design::pid(design::Parallel{.Kp = 1.0, .Ki = 1.0}, kTs, design::AntiWindup{.tracking_time = 0.3});
        CHECK_FALSE(law.set_gains(design::series(softer, section_of(0.1, -0.1, -0.9)))); // a washout
        CHECK(law.law().gains().Kp == T{3});
        CHECK(law.set_gains(design::series(softer, kHalf)));
        CHECK(law.law().gains().Kp == T{1});
        CHECK(law.actuator_limits().upper[0] == static_cast<T>(0.5));
        law.track(static_cast<T>(0.25), T{0}, T{0});
        CHECK(static_cast<double>(law.law().last_command()) == doctest::Approx(0.5)); // through the new gain at DC

        volatile double gain = -0.1;
        Series          idle{damp::as<T>(design::series(kPi, section_of(gain, 0.0, -0.9), kOne))};
        CHECK_FALSE(idle.valid());
        CHECK(idle.step(T{1}, T{0}) == T{0});

        typename Law<kPiNotch, T>::Dense started; // no design yet: it starts with the design's limits, as a PID does
        CHECK_FALSE(started.valid());
        CHECK(started.set_gains(kPiNotch));
        CHECK(started.valid());
        CHECK(started.step(T{3}, T{0}) == T{1});
    }

    TEST_CASE_TEMPLATE("it nests with a prefilter both ways, in a cascade on either side, and on a table's law", T, float, double) {
        static constexpr auto kSmooth = design::lowpass_1st({.cutoff = 3.0}, kTs);
        static constexpr auto kOuter = design::prefilter(kPiNotch, kSmooth);
        static constexpr auto kInner = design::series(design::prefilter(kPi, kSmooth), kNotch, kOne);
        static_assert(SisoLaw<Law<kOuter, T>, T> && SisoLaw<Law<kInner, T>, T>);
        Law<kOuter, T> outer;
        Law<kInner, T> inner;
        for (int k = 0; k < 300; ++k) {
            const T r = (k < 200) ? T{2} : T{0};
            const T y = static_cast<T>(0.2 * damp::sin(0.05 * k));
            CHECK(damp::abs(outer.step(r, y) - inner.step(r, y)) <= static_cast<T>(64) * eps<T>()); // the same three parts, in the same order
        }
        static constexpr auto kOnInside = design::cascade(kPi, kPiNotch);
        static constexpr auto kOnOutside = design::cascade(kPiNotch, kPi);
        Law<kOnInside, T>     on_inside;
        Law<kOnOutside, T>    on_outside;
        CHECK(on_inside.valid());
        CHECK(on_outside.valid());
        for (int k = 0; k < 2000; ++k) {
            CHECK(damp::abs(on_inside.step(T{1}, T{0}, T{0})) <= T{1});
            static_cast<void>(on_outside.step(T{1}, T{0}, T{0}));
        }
        CHECK(damp::abs(on_inside.outer().i_term()) < T{1}); // held against the series' clamp, 80 unheld

        static constexpr auto kTable = design::schedule({0.0, 1.0}, [](double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 2.0}, kTs); });
        static constexpr auto kOnTable = design::series(kTable, kNotch, kOne);
        Law<kOnTable, T>      scheduled;
        CHECK(scheduled.law().set_schedule(static_cast<T>(0.5)));
        CHECK(scheduled.step(static_cast<T>(0.1), T{0}) > T{0});
    }
}

// ---------------------------------------------------------------------------------------------
// About an operating point: r, y, and u absolute, against the same design without one on the
// deviations, at a point far from 0.
// ---------------------------------------------------------------------------------------------

namespace {

constexpr double kFar = 4096.0;
constexpr double kFarU = 512.0;
constexpr auto   kFarLimits = design::ActuatorLimits{.lower = {kFarU - 1.0}, .upper = {kFarU + 1.0}};
constexpr auto   kPiFar = design::pid(kLag, kTs, design::LoopShape{.crossover = 3.0}, design::AntiWindup{.tracking_time = 0.3}, design::OperatingPoint{.x = {kFar}, .u = {kFarU}, .y = {kFar}});
constexpr auto   kPiNear = design::pid(kLag, kTs, design::LoopShape{.crossover = 3.0}, design::AntiWindup{.tracking_time = 0.3});
constexpr auto   kLqiFar = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(4.0, 1.0), .R = 1.0}, design::IntegralAction{.Q = 2.0}, design::OperatingPoint{.x = {kFar, 0.0}, .u = {kFarU}, .y = {kFar}});

constexpr auto kPiAbout = design::series(kPiFar, kHalf, kFarLimits); // a gain of 0.5: at the point the plant gets u_op all the same
constexpr auto kPiAbove = design::series(kPiNear, kHalf, kOne);
constexpr auto kLqiAbout = design::series(kLqiFar, kNotch, kFarLimits);
static_assert(kPiAbout && kPiAbove && kLqiAbout);
static_assert(sizeof(Law<kPiAbout, float>) == sizeof(Law<kPiAbove, float>)); // the point is the type's

/** @brief A value handed over at run time, as a sensor's or an operator's is. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/** @brief The worst difference of the laws @p far about the point and @p near on the deviations, in ulps of the far output. */
template<typename T, typename Far, typename Near, typename Reading>
double ulps_apart(Far far, Near near, const Reading& reading) {
    double worst = 0.0;
    for (int k = 0; k < 500; ++k) {
        const T      dr = (k % 200 < 100) ? T{0.5} : T{-0.25};
        const T      dy = static_cast<T>(k % 64) / T{64}; // exact at the point's resolution, in float too
        const T      r = handed_over(static_cast<T>(kFar) + dr);
        const double about = static_cast<double>(far.step(r, reading(handed_over(static_cast<T>(kFar) + dy)))) - kFarU;
        const double alone = static_cast<double>(near.step(dr, reading(dy)));
        worst = damp::max(worst, damp::abs(about - alone));
    }
    return worst / (kFar * static_cast<double>(eps<T>()));
}

} // namespace

TEST_SUITE("Series") {
    TEST_CASE_TEMPLATE("about a far point it is the law on the deviations, to a few ulps of the point", T, float, double) {
        const auto number = [](T y) { return y; };
        const auto state = [](T y) { return ColVec<2, T>{y, T{0}}; };
        CHECK(ulps_apart<T>(Law<kPiAbout, T>{}, Law<kPiAbove, T>{}, number) <= 8.0);
        CHECK(ulps_apart<T>(typename Law<kPiAbout, T>::Dense{damp::as<T>(kPiAbout)}, Law<kPiAbove, T>{}, number) <= 8.0);
        CHECK(ulps_apart<T>(Law<kLqiAbout, T>{}, Law<kLqiNotch, T>{}, state) <= 16.0);
    }

    TEST_CASE_TEMPLATE("it rests at the point's u, tracks about it, and moves with it", T, float, double) {
        const auto check = [](auto law, auto at) {
            const T r = static_cast<T>(kFar);
            CHECK(law.last_command() == static_cast<T>(kFarU));
            CHECK(law.step(r, at(r)) == static_cast<T>(kFarU));
            static_cast<void>(law.step(r + T{1}, at(r)));
            law.reset();
            CHECK(law.last_command() == static_cast<T>(kFarU));
            CHECK(law.step(r, at(r)) == static_cast<T>(kFarU));

            const T u = static_cast<T>(kFarU + 0.5);
            law.track(u, r, at(r));
            CHECK(damp::abs(law.step(r, at(r)) - u) <= T{8} * eps<T>() * u);

            law.reset();
            CHECK(test::unbound_command(law));
            const auto to = design::OperatingPoint{.x = {2048.0, 0.0}, .u = {100.0}, .y = {2048.0}};
            auto       bad = to;
            bad.u(0) = runtime_nan<double>();
            CHECK_FALSE(law.set_operating_point(bad));
            CHECK(law.set_operating_point(to));
            CHECK(law.operating_point().u(0) == T{100});
            CHECK(law.step(T{2048}, at(T{2048})) == T{100}); // at once, and not through the filter
        };
        const auto number = [](T y) { return y; };
        const auto state = [](T y) { return ColVec<2, T>{y, T{0}}; };
        check(typename Law<kPiAbout, T>::Tunable{}, number);
        check(typename Law<kPiAbout, T>::Dense{damp::as<T>(kPiAbout)}, number);
        check(typename Law<kLqiAbout, T>::Tunable{}, state);
    }

    TEST_CASE_TEMPLATE("a point moved off its rest moves the input by the change of u at once on a PID, and through the filter by what an LQ law's gain adds", T, float, double) {
        const auto to = design::OperatingPoint{.x = {kFar + 0.25, 0.0}, .u = {kFarU + 0.25}, .y = {kFar + 0.25}};
        const T    r = static_cast<T>(kFar);
        const T    tol = T{16} * eps<T>() * r;

        typename Law<kPiAbout, T>::Tunable pid;
        for (int k = 0; k < 900; ++k) {
            static_cast<void>(pid.step((k < 20) ? r + static_cast<T>(0.25) : r, r)); // the integral holds something, and the filter has settled on it
        }
        const T before = pid.step(r, r);
        CHECK(damp::abs(before - static_cast<T>(kFarU)) > static_cast<T>(0.01));
        CHECK(pid.set_operating_point(to));
        CHECK(damp::abs((pid.step(r, r) - before) - static_cast<T>(0.25)) <= tol);

        typename Law<kLqiAbout, T>::Tunable lqi;
        auto                                alone = lqi.law();
        CHECK(lqi.step(r, ColVec<2, T>{r, T{0}}) == static_cast<T>(kFarU));
        CHECK(lqi.set_operating_point(to));
        CHECK(alone.set_operating_point(to));
        const T moved = alone.step(r, ColVec<2, T>{r, T{0}}) - static_cast<T>(kFarU);
        const T first = lqi.step(r, ColVec<2, T>{r, T{0}}) - static_cast<T>(kFarU);
        const T through = static_cast<T>(kNotch.b0) * (moved - static_cast<T>(0.25)); // the law's own change, less the point's: the filter's direct term of it
        CHECK(damp::abs(first - (static_cast<T>(0.25) + through)) <= tol);
    }

    TEST_CASE_TEMPLATE("a redesign and a point it refuses change nothing, the law not told of the clamp before its time", T, float, double) {
        typename Law<kPiAbout, T>::Tunable law;
        for (int k = 0; k < 20; ++k) {
            CHECK(law.step(static_cast<T>(kFar + 3.0), static_cast<T>(kFar)) <= static_cast<T>(kFarU + 1.0));
        }
        auto twin = law;
        CHECK_FALSE(law.set_gains(design::series(kPiFar, design::highpass_1st({.cutoff = 1.0}, kTs), kFarLimits)));
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {kFar}, .u = {runtime_nan<double>()}, .y = {kFar}}));
        CHECK(law.law().i_term() == twin.law().i_term());
        law.back_calculate(static_cast<T>(kFarU + 0.5)); // a later clamp: the law learns of both at once
        twin.back_calculate(static_cast<T>(kFarU + 0.5));
        CHECK(law.law().i_term() == twin.law().i_term());
        CHECK(law.step(static_cast<T>(kFar), static_cast<T>(kFar)) == twin.step(static_cast<T>(kFar), static_cast<T>(kFar)));
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_prefilter.cpp
 * @brief design::prefilter (#434): a filter on a law's reference, and the filters' reset(x), which starts one at rest
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/biquad.hpp"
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
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

constexpr double     kTs = 0.01;
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};

constexpr auto kSmooth = design::lowpass_2nd({.cutoff = 1.0}, kTs);
constexpr auto kPi = design::pid(design::Parallel{.Kp = 4.0, .Ki = 12.0}, kTs, design::ActuatorLimits{.lower = {-20.0}, .upper = {20.0}});
constexpr auto kLqi = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(20.0, 1.0), .R = 0.1}, design::IntegralAction{.Q = 50.0});
constexpr auto kLqgi = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(20.0, 1.0), .R = 0.1}, design::KalmanNoise{.Q = diag(1e-3, 1e-1), .R = 1e-4}, design::IntegralAction{.Q = 50.0});
constexpr auto kMpc = design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::TrackedOutputs{});

constexpr auto kOnPi = design::prefilter(kPi, kSmooth);
constexpr auto kZeroOut = design::prefilter(kPi, design::lowpass_1st({.cutoff = 12.0 / 4.0 / (2.0 * 3.14159265358979)}, kTs)); // the filter's pole on the PI's zero, at Ki/Kp
constexpr auto kOnLqi = design::prefilter(kLqi, kSmooth);
constexpr auto kOnLqgi = design::prefilter(kLqgi, kSmooth);
constexpr auto kOnMpc = design::prefilter(kMpc, kSmooth);
constexpr auto kTwice = design::prefilter(kOnPi, design::lowpass_1st({.cutoff = 3.0}, kTs)); // a composite is a law as any
static_assert(kOnPi && kOnLqi && kOnLqgi && kOnMpc && kTwice);

// Every filter of one signal, at a gain of 1 at DC.
static_assert(design::prefilter(kPi, design::lowpass<5>({.cutoff = 4.0}, kTs)));
static_assert(design::prefilter(kPi, design::lowpass_1st({.cutoff = 1e-3}, kTs))); // far below the sample rate
static_assert(design::prefilter(kPi, design::lowpass_2nd(design::SecondOrderSpec{.cutoff = 4.0F}, 0.01F)));
static_assert(design::prefilter(kPi, design::FirResult<4, double>{.b = {0.25, 0.25, 0.25, 0.25}, .n_taps = 4, .Ts = kTs, .success = true, .status = design::DesignStatus::ok}));

// The refusals: a gain at DC other than 1, a filter that is not stable, another period, and a part's own failure first.
constexpr auto section_of = [](double b0, double b1, double a1, double Ts = kTs) { return design::FirstOrderSectionResult<double>{.b0 = b0, .b1 = b1, .a1 = a1, .Ts = Ts}; };
static_assert(design::prefilter(kPi, section_of(0.1, 0.0, -0.9)));
static_assert(design::prefilter(kPi, section_of(0.09, 0.0, -0.9)).status == design::DesignStatus::bad_filter);                // a gain of 0.9
static_assert(design::prefilter(kPi, design::highpass_1st({.cutoff = 1.0}, kTs)).status == design::DesignStatus::bad_filter); // of 0
static_assert(design::prefilter(kPi, section_of(-0.1, 0.0, -1.1)).status == design::DesignStatus::bad_filter);                // b/a = 1, its pole at z = 1.1
static_assert(design::prefilter(kPi, section_of(1.0, 1.0, 1.0)).status == design::DesignStatus::bad_filter);                  // a pole at z = −1
static_assert(design::prefilter(kPi, section_of(0.1, 0.0, -0.9, 0.02)).status == design::DesignStatus::invalid_sample_time);
static_assert(design::prefilter(kPi, design::lowpass_2nd({.cutoff = -1.0}, kTs)).status == design::DesignStatus::invalid_parameter);
static_assert(design::prefilter(design::pid(design::Parallel{.Kp = 1.0}, -1.0), kSmooth).status == design::DesignStatus::invalid_sample_time);
static_assert(design::prefilter(kOnPi, section_of(0.09, 0.0, -0.9)).status == design::DesignStatus::bad_filter);

// The two parts in one type, and nothing more: no RAM for the operator.
static_assert(sizeof(Law<kOnPi, float>) == sizeof(Law<kSmooth, float>) + sizeof(Law<kPi, float>));
static_assert(sizeof(Law<kOnLqi, double>) == sizeof(Law<kSmooth, double>) + sizeof(Law<kLqi, double>));

/** @brief The worst difference, over 1 + |u|, between @p law's commands and those of its parts wired by hand, over a run where @p tick(law, r, k) runs a law. */
template<typename T, typename L, typename F, typename Alone, typename Tick>
double worst_apart(L law, F filter, Alone alone, const Tick& tick) {
    double worst = 0.0;
    for (int k = 0; k < 400; ++k) {
        const T      r = (k % 150 < 75) ? T{1} : static_cast<T>(-0.5);
        const double u = static_cast<double>(tick(law, r, k));
        const double by_hand = static_cast<double>(tick(alone, filter.step(r), k));
        worst = damp::max(worst, damp::abs(u - by_hand) / (1.0 + damp::abs(by_hand)));
    }
    return worst;
}

/** @brief The same on each spelling of @p Res. */
template<const auto& Res, const auto& Filter, const auto& Alone, typename T, typename Tick>
double worst_of_spellings(const Tick& tick) {
    using Hand = typename Law<Alone, T>::Dense;
    using Smooth = typename Law<Filter, T>::Dense;
    const Hand   hand{damp::as<T>(Alone)};
    const Smooth smooth{damp::as<T>(Filter)};
    const double a = worst_apart<T>(Law<Res, T>{}, smooth, hand, tick);
    const double b = worst_apart<T>(typename Law<Res, T>::Tunable{}, smooth, hand, tick);
    const double c = worst_apart<T>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, smooth, hand, tick);
    return damp::max(a, damp::max(b, c));
}

/** @brief A closed loop on the lag from @p r with a load step at half time, its output at each sample. */
template<typename T, typename L>
damp::array<T, 600> close(L law, T r, T load) {
    const auto          plant = damp::as<T>(*discretize(kLag, kTs));
    damp::array<T, 600> y{};
    ColVec<1, T>        x{};
    for (size_t k = 0; k < 600; ++k) {
        y[k] = x[0];
        const T u = law.step(r, y[k]) + ((k >= 300) ? load : T{0});
        x = ColVec<1, T>((plant.A * x) + (plant.B * ColVec<1, T>{u}));
    }
    return y;
}

} // namespace

TEST_SUITE("Prefilter") {
    TEST_CASE_TEMPLATE("a law takes the filtered reference and the rest as it is, on every spelling", T, float, double) {
        const double tol = 512.0 * static_cast<double>(eps<T>());
        const auto   reading = [](int k) { return static_cast<T>(0.3 * damp::sin(0.031 * k)); };
        const auto   by_y = [&](auto& law, T r, int k) { return law.step(r, reading(k)); };
        const auto   by_x = [&](auto& law, T r, int k) { return law.step(r, ColVec<2, T>{reading(k), reading(k + 9)}); };
        CHECK(worst_of_spellings<kOnPi, kSmooth, kPi, T>(by_y) <= tol);
        CHECK(worst_of_spellings<kOnLqi, kSmooth, kLqi, T>(by_x) <= tol);
        CHECK(worst_of_spellings<kOnLqgi, kSmooth, kLqgi, T>(by_y) <= 8.0 * tol);
        CHECK(worst_of_spellings<kOnMpc, kSmooth, kMpc, T>(by_x) <= 64.0 * tol);
    }

    TEST_CASE_TEMPLATE("the step is shaped, and the answer to a load is the law's own", T, float, double) {
        const auto peak = [](const auto& y, size_t from, size_t to) {
            T top{0};
            for (size_t k = from; k < to; ++k) {
                top = damp::max(top, y[k]);
            }
            return top;
        };
        const auto alone = close<T>(Law<kPi, T>{}, T{1}, T{0});
        const auto shaped = close<T>(Law<kZeroOut, T>{}, T{1}, T{0});
        CHECK(peak(alone, 0, 300) > static_cast<T>(1.05));
        CHECK(peak(shaped, 0, 300) < static_cast<T>(1.05));
        CHECK(shaped[5] < alone[5] / T{4});
        CHECK(static_cast<double>(shaped[599]) == doctest::Approx(1.0).epsilon(1e-3));

        const auto load_alone = close<T>(Law<kPi, T>{}, T{0}, T{2});
        const auto load_shaped = close<T>(Law<kZeroOut, T>{}, T{0}, T{2});
        for (size_t k = 0; k < 600; ++k) {
            CHECK(load_shaped[k] == load_alone[k]);
        }
    }

    TEST_CASE_TEMPLATE("a hand-over starts from u at once, with the reference moving until then", T, float, double) {
        const T    tol = static_cast<T>(256) * eps<T>();
        const auto check = [&](auto law, auto m) {
            for (int k = 0; k < 7; ++k) {
                static_cast<void>(law.step(T{1}, m));
            }
            const T u = static_cast<T>(0.6);
            const T r = static_cast<T>(0.3);
            law.track(u, static_cast<T>(-2), m);
            law.track(u, r, m);     // the reference moved on the last tracked tick
            auto alone = law.law(); // the law on r itself: from u, but for what its integrator adds on this tick
            CHECK(damp::abs(law.step(r, m) - alone.step(r, m)) <= tol);
            if constexpr (SisoLaw<decltype(law), T>) {
                CHECK(damp::abs(law.last_command() - u) <= tol);
            }
        };
        check(Law<kOnPi, T>{}, static_cast<T>(0.1));
        check(Law<kTwice, T>{}, static_cast<T>(0.1));
        check(Law<kOnLqi, T>{}, ColVec<2, T>{static_cast<T>(0.1), T{0}});
    }

    TEST_CASE_TEMPLATE("a composite that failed commands 0 and says so, and set_gains takes a redesign whole", T, float, double) {
        volatile double gain = 0.09;
        const auto      bad = design::prefilter(kPi, section_of(gain, 0.0, -0.9));
        Prefilter       idle{damp::as<T>(bad)};
        CHECK_FALSE(idle.valid());
        CHECK(idle.step(T{1}, T{0}) == T{0});

        typename Law<kOnPi, T>::Tunable law;
        static_cast<void>(law.step(T{1}, T{0}));
        const auto slower = design::prefilter(design::pid(design::Parallel{.Kp = 2.0, .Ki = 3.0}, kTs), design::lowpass_2nd({.cutoff = 0.5}, kTs));
        CHECK_FALSE(law.set_gains(design::prefilter(slower.law, design::highpass_2nd({.cutoff = 0.5}, kTs)))); // another filter, refused
        CHECK_FALSE(law.set_gains(design::prefilter(slower.law, design::lowpass_2nd({.cutoff = 0.5}, 2.0 * kTs))));
        CHECK(law.law().gains().Kp == T{4}); // nothing changed
        const T kept = law.filter().last_output();
        CHECK(law.set_gains(slower));
        CHECK(law.law().gains().Kp == T{2});
        CHECK(law.filter().last_output() == kept);
        auto lim = law.actuator_limits();
        lim = {.lower = {T{-1}}, .upper = {T{1}}};
        CHECK(law.set_limits(lim));
        CHECK(law.step(T{1}, T{-9}) == T{1}); // the law's limit
        CHECK(law.actuator_limits().upper[0] == T{1});
    }

    TEST_CASE_TEMPLATE("it is a part as any law: an inner loop of a cascade, and a prefilter of its own", T, float, double) {
        static_assert(SisoLaw<Law<kTwice, T>, T>);
        static constexpr auto kAround = design::cascade(kPi, kTwice);
        Law<kAround, T>       cascade;
        CHECK(cascade.valid());
        CHECK(damp::isfinite(cascade.step(T{1}, T{0}, T{0})));
        Law<kTwice, T>       law;
        FirstOrderSection<T> outer{damp::as<T>(kTwice.filter)};
        Law<kOnPi, T>        inner;
        for (int k = 0; k < 200; ++k) {
            const T y = static_cast<T>(0.2 * damp::sin(0.05 * k));
            CHECK(static_cast<double>(law.step(T{1}, y)) == doctest::Approx(static_cast<double>(inner.step(outer.step(T{1}), y))).epsilon(1e-4));
        }
    }

    TEST_CASE_TEMPLATE("a filter reset on a value rests there", T, float, double) {
        const auto rests = [](auto filter, T gain) {
            const T x = static_cast<T>(37.7);
            static_cast<void>(filter.step(T{-5}));
            REQUIRE(filter.reset(x));
            for (int k = 0; k < 50; ++k) {
                CHECK(damp::abs(filter.step(x) - (gain * x)) <= T{8} * eps<T>() * x);
            }
            for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) { // refused, and at rest as it was
                CHECK_FALSE(filter.reset(bad));
                CHECK(damp::abs(filter.step(x) - (gain * x)) <= T{8} * eps<T>() * x);
            }
            filter.reset();
            CHECK(filter.step(T{0}) == T{0});
        };
        static constexpr auto kLong = design::lowpass<5>({.cutoff = 0.2}, kTs);
        static constexpr auto kNotch = design::notch({.center = 10.0, .Q = 2.0}, kTs);
        rests(Law<kLong, T>{}, T{1});
        rests(LowPass{damp::as<T>(kLong)}, T{1});
        rests(Law<kNotch, T>{}, T{1});
        rests(FirstOrderSection{damp::as<T>(design::highpass_1st({.cutoff = 1.0}, kTs))}, T{0});
        rests(FirFilter{design::FirResult<3, T>{.b = {T{0.25}, T{0.5}, T{0.5}}, .n_taps = 3, .Ts = static_cast<T>(kTs), .success = true, .status = design::DesignStatus::ok}}, T{1.25});
        FirstOrderSection<T> integrator{design::FirstOrderSectionResult<T>{.b0 = T{1}, .b1 = T{0}, .a1 = T{-1}, .Ts = static_cast<T>(kTs)}}; // a pole at z = 1: no rest
        REQUIRE(integrator.reset(T{3}));
        CHECK(integrator.last_output() == T{0});
    }
}

// ---------------------------------------------------------------------------------------------
// About an operating point: r, y, and u absolute, against the same design without one on the
// deviations, at a point far from 0.
// ---------------------------------------------------------------------------------------------

namespace {

constexpr double kFar = 4096.0;
constexpr double kFarU = 512.0;
constexpr auto   kFarPoint = design::OperatingPoint{.x = {kFar, 0.0}, .u = {kFarU}, .y = {kFar}};
constexpr auto   kPiFar = design::pid(kLag, kTs, design::LoopShape{.crossover = 4.0}, design::OperatingPoint{.x = {kFar}, .u = {kFarU}, .y = {kFar}});
constexpr auto   kPiNear = design::pid(kLag, kTs, design::LoopShape{.crossover = 4.0});
constexpr auto   kLqiFar = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(20.0, 1.0), .R = 0.1}, design::IntegralAction{.Q = 50.0}, kFarPoint);
constexpr auto   kLqgiFar = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(20.0, 1.0), .R = 0.1}, design::KalmanNoise{.Q = diag(1e-3, 1e-1), .R = 1e-4}, design::IntegralAction{.Q = 50.0}, kFarPoint);

constexpr auto kPiAbout = design::prefilter(kPiFar, kSmooth);
constexpr auto kPiAbove = design::prefilter(kPiNear, kSmooth);
constexpr auto kLater = design::lowpass_2nd({.cutoff = 0.05}, kTs); // a time constant of 200 ticks and more: on the absolute r, its rounding adds up
constexpr auto kPiLater = design::prefilter(kPiFar, kLater);
constexpr auto kPiLaterAbove = design::prefilter(kPiNear, kLater);
constexpr auto kLqiAbout = design::prefilter(kLqiFar, kSmooth);
constexpr auto kLqgiAbout = design::prefilter(kLqgiFar, kSmooth);
constexpr auto kPiAboutTwice = design::prefilter(kPiAbout, design::lowpass_1st({.cutoff = 3.0}, kTs));
static_assert(kPiAbout && kLqiAbout && kLqgiAbout && kPiAboutTwice);
static_assert(sizeof(Law<kPiAbout, float>) == sizeof(Law<kPiAbove, float>)); // the point is the type's

/** @brief A value handed over at run time, as a sensor's or an operator's is. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/** @brief The worst difference of the prefiltered laws @p far about the point and @p near on the deviations, in ulps of the far output. */
template<typename T, typename Far, typename Near, typename Reading>
double ulps_apart(Far far, Near near, const Reading& reading) {
    double worst = 0.0;
    for (int k = 0; k < 500; ++k) {
        const T      dr = (k % 200 < 100) ? T{1} : T{-0.5};
        const T      dy = static_cast<T>(k % 64) / T{64}; // exact at the point's resolution, in float too
        const T      r = handed_over(static_cast<T>(kFar) + dr);
        const double about = static_cast<double>(far.step(r, reading(handed_over(static_cast<T>(kFar) + dy)))) - kFarU;
        const double alone = static_cast<double>(near.step(dr, reading(dy)));
        worst = damp::max(worst, damp::abs(about - alone));
    }
    return worst / (kFar * static_cast<double>(eps<T>()));
}

} // namespace

TEST_SUITE("Prefilter") {
    TEST_CASE_TEMPLATE("about a far point it is the law on the deviations, to a few ulps of the reference", T, float, double) {
        const auto number = [](T y) { return y; };
        const auto state = [](T y) { return ColVec<2, T>{y, T{0}}; };
        // The filter runs on r less the point's: what is left is half an ulp of r a tick, where the law takes the filtered one, in the integral
        CHECK(ulps_apart<T>(Law<kPiAbout, T>{}, Law<kPiAbove, T>{}, number) <= 32.0);
        CHECK(ulps_apart<T>(typename Law<kPiAbout, T>::Dense{damp::as<T>(kPiAbout)}, Law<kPiAbove, T>{}, number) <= 32.0);
        CHECK(ulps_apart<T>(Law<kPiLater, T>{}, Law<kPiLaterAbove, T>{}, number) <= 32.0); // 384 with the filter on r itself
        CHECK(ulps_apart<T>(Law<kLqiAbout, T>{}, Law<kOnLqi, T>{}, state) <= 32.0);
        CHECK(ulps_apart<T>(Law<kLqgiAbout, T>{}, Law<kOnLqgi, T>{}, number) <= 32.0);
    }

    TEST_CASE_TEMPLATE("it starts and resets at rest at the point, and a point moved leaves the reference where it is", T, float, double) {
        const T    r = static_cast<T>(kFar);
        const auto check = [&](auto law, auto at, const auto& moved) {
            CHECK(law.step(r, at(r)) == static_cast<T>(kFarU));
            static_cast<void>(law.step(r + T{8}, at(r)));
            const T shown = law.filter().last_output();
            law.reset();
            CHECK(law.filter().last_output() == T{0}); // it runs on r less the point's
            CHECK(law.step(r, at(r)) == static_cast<T>(kFarU));

            static_cast<void>(law.step(r + T{8}, at(r)));
            const T again = law.filter().last_output();
            CHECK(damp::test::within_ulps(again, shown)); // the same steps, to rounding
            auto bad = moved;
            bad.y(0) = runtime_nan<double>();
            CHECK_FALSE(law.set_operating_point(bad));
            CHECK(law.set_operating_point(moved));
            CHECK(damp::abs((law.filter().last_output() + T{2048}) - (again + r)) <= T{4} * eps<T>() * r);
            CHECK(law.operating_point().u(0) == T{100});
            law.reset();
            CHECK(law.filter().last_output() == T{0});
            CHECK(law.step(T{2048}, at(T{2048})) == T{100});
        };
        const auto number = [](T y) { return y; };
        const auto state = [](T y) { return ColVec<2, T>{y, T{0}}; };
        const auto to = design::OperatingPoint{.x = {2048.0, 0.0}, .u = {100.0}, .y = {2048.0}};
        check(typename Law<kPiAbout, T>::Tunable{}, number, to);
        check(typename Law<kPiAbout, T>::Dense{damp::as<T>(kPiAbout)}, number, to);
        check(typename Law<kPiAboutTwice, T>::Tunable{}, number, to);
        check(typename Law<kLqiAbout, T>::Tunable{}, state, to);
        check(typename Law<kLqgiAbout, T>::Tunable{}, number, to);
    }

    TEST_CASE_TEMPLATE("a redesign about another point leaves the reference where it is, and a law without a design starts at rest at its own", T, float, double) {
        static constexpr auto            kPiMoved = design::prefilter(design::pid(kLag, kTs, design::LoopShape{.crossover = 4.0}, design::OperatingPoint{.x = {2048.0}, .u = {256.0}, .y = {2048.0}}), kSmooth);
        typename Law<kPiAbout, T>::Dense law{damp::as<T>(kPiAbout)};
        const T                          r = static_cast<T>(kFar + 8.0);
        for (int k = 0; k < 5; ++k) {
            static_cast<void>(law.step(r, r));
        }
        const T before = law.filter().last_output() + static_cast<T>(kFar);
        CHECK(law.set_gains(kPiMoved));
        CHECK(damp::abs((law.filter().last_output() + T{2048}) - before) <= T{4} * eps<T>() * r);

        typename Law<kPiAbout, T>::Dense idle;
        CHECK(idle.set_gains(kPiMoved));
        CHECK(idle.filter().last_output() == T{0});
        CHECK(idle.step(T{2048}, T{2048}) == T{256});
    }

    TEST_CASE("a table's law takes one, resting at its first point") {
        static constexpr auto kTable = design::schedule({0.0, 1.0}, [](double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 2.0}, kTs); });
        static constexpr auto kSmoothTable = design::prefilter(kTable, kSmooth);
        static_assert(kSmoothTable);
        Law<kSmoothTable, float> law;
        CHECK(law.law().set_schedule(0.5F));
        CHECK(law.valid());
        CHECK(law.step(1.0F, 0.0F) > 0.0F);
    }
}

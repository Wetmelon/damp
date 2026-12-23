// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_sum.cpp
 * @brief design::augment and design::feedforward (#432): a disturbance observer, a repetitive controller, a PR, or a feedforward beside a law, behind one clamp that winds none of them up
 */

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/anti_windup.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

constexpr double     kTs = 1e-3;
constexpr double     kMains = 50.0; // [Hz]
constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
constexpr auto       kOne = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};

constexpr auto pi_of = [](double tracking) { return design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs, design::AntiWindup{.tracking_time = tracking}); };
constexpr auto lqi_of = [](double tracking) { return design::state_feedback(kPlant, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 0.1}, design::IntegralAction{.Q = 100.0}, design::AntiWindup{.tracking_time = tracking}); };
constexpr auto pr_of = [](double tracking) { return design::pr(design::PRSpec{.Kp = 0.0, .Ki = 40.0, .frequency = kMains, .bandwidth = 1.0}, kTs, design::AntiWindup{.tracking_time = tracking}); };

constexpr auto kPi = pi_of(0.0);
constexpr auto kLqi = lqi_of(0.0);
constexpr auto kLqgi = design::state_feedback(kPlant, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 0.1}, design::KalmanNoise{.Q = Matrix{{1e-2}}, .R = 1e-4}, design::IntegralAction{.Q = 100.0});
constexpr auto kDob = design::dob(kPlant, kTs, design::DOBSpec{.bandwidth = 200.0});
constexpr auto kRep = design::repetitive<24>({.frequency = kMains, .gain = 0.5, .lead = 2e-3}, kTs, design::BinomialFilter{});
constexpr auto kPr = pr_of(0.0);
constexpr auto kLag = design::lag(design::LagSpec{.crossover = 20.0, .dc_gain_boost = 5.0}, kTs);

constexpr auto kPiDob = design::augment(kPi, kDob, kOne);
constexpr auto kPiAll = design::augment(kPi, kPr, kDob, kRep, kOne, design::ActuatorRateLimits{.lower = {-200.0}, .upper = {200.0}});
constexpr auto kLqiRep = design::augment(kLqi, kRep, kOne);
constexpr auto kLqgiDob = design::augment(kLqgi, kDob, kOne);
constexpr auto kFree = design::augment(kPi, kDob);
static_assert(kPiDob && kPiAll && kLqiRep && kLqgiDob && kFree);
static_assert(SisoLaw<Law<kPiAll, float>, float> && SisoLaw<Law<kPiAll, float>::Tunable, float> && SisoLaw<Law<kPiAll, float>::Dense, float>);

// The refusals: another period, a limit that is no box, and a part's own failure, the law's first.
static_assert(design::augment(kPi, design::dob(kPlant, 2e-3, design::DOBSpec{.bandwidth = 200.0})).status == design::DesignStatus::invalid_sample_time);
static_assert(design::augment(kPi, kDob, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
static_assert(design::augment(kPi, design::dob(kPlant, kTs, design::DOBSpec{.bandwidth = -1.0})).status == design::DesignStatus::invalid_parameter);
static_assert(design::augment(design::pid(design::Parallel{.Kp = 1.0}, -1.0), kDob).status == design::DesignStatus::invalid_sample_time);

// The feedforward's: a filter at the edge of stability, another period, and a gain that is not finite.
constexpr auto kInverse = design::to_coeffs(TransferFunction<2, 2>{.num = {0.1, 1.0}, .den = {0.005, 1.0}}, kTs); // the plant's, rolled off
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);
constexpr auto kPiGain = design::feedforward(kPi, 1.0, kOne); // the plant's gain at DC is 1
constexpr auto kPiShaped = design::feedforward(kPi, kInverse, kOne);
constexpr auto kLqgiGain = design::feedforward(kLqgi, 0.5, kOne);
static_assert(kPiGain && kPiShaped && kLqgiGain && design::feedforward(kPi, 1));
static_assert(SisoLaw<Law<kPiGain, float>, float> && SisoLaw<Law<kPiShaped, float>::Tunable, float> && SisoLaw<Law<kPiShaped, float>::Dense, float>);
static_assert(design::feedforward(kPi, design::to_coeffs(StateSpace{.A = Matrix{{1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}, .Ts = kTs})).status == design::DesignStatus::bad_filter);
static_assert(design::feedforward(kPi, design::lowpass_1st({.cutoff = 20.0}, 2e-3)).status == design::DesignStatus::invalid_sample_time);
static_assert(design::feedforward(kPi, damp::numeric_limits<double>::infinity()).status == design::DesignStatus::invalid_parameter);
static_assert(design::feedforward(kPi, 1.0, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);

// The limits are the type's, and a limit left out is no RAM.
static_assert(sizeof(Law<kPiDob, float>) == sizeof(Law<kFree, float>));
static_assert(sizeof(Law<kFree, float>::Tunable) < sizeof(Law<kPiDob, float>::Tunable));

/** @brief The plant y' = −10·y + 10·(u + d), held over kTs. */
template<typename T>
struct Plant {
    T              y{0};
    constexpr void run(T u) {
        const T a = static_cast<T>(damp::exp(-10.0 * kTs));
        y = (a * y) + ((T{1} - a) * u);
    }
};

/** @brief What a long clamp did: the largest command of the law and of the first term at its end, their move over its second half, and the squared error after it. */
struct Held {
    double law{0.0};
    double term{0.0};
    double drift{0.0};
    double after{0.0};
};

/** @brief The last command of @p part, 0 for one that reports none (an LQ law, an observer). */
template<typename T, typename P>
T last_of(const P& part) {
    if constexpr (ReportsCommand<P, T>) {
        return part.last_command();
    } else {
        return T{0};
    }
}

/** @brief @p loop for 20 s out of reach, by its reference (or a disturbance past the actuator where @p loaded), then at 0.5 for 4 s, under a 50 Hz disturbance. */
template<typename T, typename L, typename Tick>
Held held_long(L loop, bool loaded, const Tick& tick) {
    Plant<T> plant;
    Held     out;
    T        mid{0};
    T        mid_term{0};
    for (int k = 0; k < 24000; ++k) {
        const bool out_of_reach = k > 200 && k < 20000;
        const T    r = (out_of_reach && !loaded) ? T{3} : T{0.5};
        const T    d = static_cast<T>((0.3 * damp::sin(2.0 * damp::numbers::pi_v<double> * kMains * kTs * k)) - ((out_of_reach && loaded) ? 3.0 : 0.0));
        const T    u = tick(loop, r, plant.y);
        const T    law = last_of<T>(loop.law());
        const T    term = last_of<T>(loop.template part<1>());
        if (k == 9960) { // whole periods of 50 Hz before the end
            mid = law;
            mid_term = term;
        }
        if (k == 19960) {
            out.law = static_cast<double>(damp::abs(law));
            out.term = static_cast<double>(damp::abs(term));
            out.drift = static_cast<double>(damp::max(damp::abs(law - mid), damp::abs(term - mid_term)));
        }
        out.after += (k >= 20000) ? static_cast<double>((r - plant.y) * (r - plant.y)) * kTs : 0.0;
        plant.run(u + d);
    }
    return out;
}

} // namespace

TEST_SUITE("Sum") {
    TEST_CASE_TEMPLATE("unclamped it is its parts added by hand, on every spelling", T, float, double) {
        const auto run = [](auto law) {
            typename Law<kPi, T>::Dense  pi{damp::as<T>(kPi)};
            typename Law<kPr, T>::Dense  pr{damp::as<T>(kPr)};
            typename Law<kDob, T>::Dense dob{damp::as<T>(kDob)};
            double                       worst = 0.0;
            for (int k = 0; k < 500; ++k) {
                const T r = static_cast<T>((k % 200 < 100) ? 0.2 : -0.1);
                const T y = static_cast<T>(0.15 * damp::sin(0.031 * k));
                const T hand = dob.step(y, pi.step(r, y) + pr.step(r - y));
                worst = damp::max(worst, static_cast<double>(damp::abs(law.step(r, y) - hand)));
            }
            return worst;
        };
        static constexpr auto kSum = design::augment(kPi, kPr, kDob, design::ActuatorLimits{.lower = {-100.0}, .upper = {100.0}});
        const double          tol = 4096.0 * static_cast<double>(eps<T>()); // the observer's inverse has a gain of 100 on y
        CHECK(run(Law<kSum, T>{}) <= tol);
        CHECK(run(typename Law<kSum, T>::Tunable{}) <= tol);
        CHECK(run(typename Law<kSum, T>::Dense{damp::as<T>(kSum)}) <= tol);
    }

    TEST_CASE_TEMPLATE("held on the clamp for long no part winds up, and none drifts against another", T, float, double) {
        const auto by_y = [](auto& loop, T r, T y) { return loop.step(r, y); };
        const auto by_x = [](auto& loop, T r, T y) { return loop.step(r, y, ColVec<1, T>{y}); };
        const auto check = [](const Held& held, double law, double after) {
            CHECK(held.law < law);
            CHECK(held.term < 3.0);
            CHECK(held.drift < 0.5);
            CHECK(held.after < after);
        };
        for (const double tracking : {0.0, kTs, 0.05}) { // at Ts, two parts that each took the whole excess grow without end
            CAPTURE(tracking);
            const auto pi = pi_of(tracking);
            const auto lqi = lqi_of(tracking);
            // Unreachable by the reference: the proportional part is 4 there.
            check(held_long<T>(Sum{damp::as<T>(design::augment(pi, kDob, kOne))}, false, by_y), 6.0, 0.05);
            check(held_long<T>(Sum{damp::as<T>(design::augment(pi, kRep, kOne))}, false, by_y), 6.0, 0.05);
            check(held_long<T>(Sum{damp::as<T>(design::augment(pi, pr_of(tracking), kOne))}, false, by_y), 6.0, 0.05);
            check(held_long<T>(Sum{damp::as<T>(design::augment(pi, pr_of(tracking), kRep, kDob, kOne))}, false, by_y), 6.0, 0.05);
            check(held_long<T>(Sum{damp::as<T>(design::augment(lqi, kRep, kOne))}, false, by_x), 12.0, 0.05);
            // Unreachable by the disturbance: what the observer adds, 3 past the limit, is not the law's to unwind.
            check(held_long<T>(Sum{damp::as<T>(design::augment(pi, kDob, kOne))}, true, by_y), 7.0, 0.4);
            check(held_long<T>(Sum{damp::as<T>(design::augment(lqi, kDob, kOne))}, true, by_x), 12.0, 0.4);
        }
    }

    TEST_CASE_TEMPLATE("the parts' shares of a cut add up to it: the input holds the limit, and does not swing to the other one", T, float, double) {
        // #719: a PI and a PR at 50 Hz, tracking time Ts, under ±1, from r = 0.5 to 3 (out of reach) for 6 s and
        // back. Each part told of all of the cut corrected the sum by twice or thrice it.
        const auto pr = [](double kp) { return design::pr(design::PRSpec{.Kp = kp, .Ki = 40.0, .frequency = kMains, .bandwidth = 1.0}, kTs, design::AntiWindup{.tracking_time = kTs}); };
        const auto run = [](auto loop, T& lowest, T& reached, T& settled) {
            Plant<T> plant;
            lowest = T{1};
            for (int k = 0; k < 12000; ++k) {
                const T r = (k >= 2000 && k < 8000) ? T{3} : T{0.5};
                const T u = loop.step(r, plant.y);
                lowest = (k >= 2000 && k < 8000) ? damp::min(lowest, u) : lowest;
                reached = (k == 7999) ? plant.y : reached;
                settled = (k >= 11000) ? damp::max(settled, damp::abs(r - plant.y)) : settled;
                plant.run(u);
            }
        };
        T lowest{0};
        T reached{0};
        T settled{0};
        run(Sum{damp::as<T>(design::augment(pi_of(kTs), pr(0.5), kOne))}, lowest, reached, settled);
        CHECK(lowest >= static_cast<T>(0.9)); // was −1, three ticks at the other limit with the error at +2.5
        CHECK(reached > static_cast<T>(0.99));
        CHECK(settled < static_cast<T>(0.01));

        // Three parts whose proportional parts are 5 each: it holds the limit too (#736).
        Sum      three{damp::as<T>(design::augment(pi_of(kTs), pr(2.0), pr(2.0), kOne))};
        Plant<T> plant;
        int      below = 0;
        settled = T{0};
        for (int k = 0; k < 12000; ++k) {
            const T r = (k >= 2000 && k < 8000) ? T{3} : T{0.5};
            const T u = three.step(r, plant.y);
            below += (k >= 2000 && k < 8000 && u < static_cast<T>(0.9)) ? 1 : 0;
            reached = (k == 7999) ? plant.y : reached;
            settled = (k >= 11000) ? damp::max(settled, damp::abs(r - plant.y)) : settled;
            plant.run(u);
        }
        CHECK(below == 0); // was 1855 ticks below 0.9 of 5950, and y at 0.786
        CHECK(reached > static_cast<T>(0.99));
        CHECK(settled < static_cast<T>(0.01));
    }

    TEST_CASE_TEMPLATE("the observer and an estimator in the law take the input the plant got, after a later clamp too", T, float, double) {
        Law<kLqgiDob, T> loop;
        Plant<T>         plant;
        for (int k = 0; k < 3000; ++k) {
            const T u = damp::clamp(loop.step(T{3}, plant.y), T{-0.5}, T{0.5}); // tighter than its own
            loop.back_calculate(u);
            plant.run(u + static_cast<T>(-0.2));
        }
        CHECK(static_cast<double>(loop.template part<1>().disturbance_estimate()) == doctest::Approx(-0.2).epsilon(0.01));
        CHECK(damp::abs(loop.law().state_estimate()(0) - plant.y) < static_cast<T>(0.05)); // the disturbance is the only thing it is not told

        Law<kPiDob, T> fed;
        Law<kPiDob, T> alone;
        CHECK(fed.step(T{0}, T{0}) == alone.step(T{0}, T{0}));
        fed.back_calculate(T{0}, T{0}); // nothing was cut
        CHECK(damp::abs(fed.step(T{0}, T{0}) - alone.step(T{0}, T{0})) <= T{8} * eps<T>());
    }

    TEST_CASE_TEMPLATE("a hand-over starts from u, clamped into the limits", T, float, double) {
        const auto check = [](auto law, T u, T expected, const auto&... own) {
            const T y = static_cast<T>(0.1);
            for (int k = 0; k < 200; ++k) {
                law.track(u, y, y, own...); // no error: the integral adds nothing on the next tick
            }
            CHECK(law.last_command() == u);
            CHECK(static_cast<double>(law.step(y, y, own...)) == doctest::Approx(static_cast<double>(expected)).epsilon(1e-3));
        };
        const T u = static_cast<T>(0.6);
        check(Law<kPiDob, T>{}, u, u);
        check(Law<kPiDob, T>{}, T{5}, T{1});
        check(Law<kPiAll, T>{}, u, u);
        check(Law<kLqiRep, T>{}, u, u, ColVec<1, T>{static_cast<T>(0.1)});
    }

    TEST_CASE_TEMPLATE("the limits are the sum's, in rate too, and set_gains takes a redesign whole", T, float, double) {
        typename Law<kPiAll, T>::Tunable law;
        T                                last{0};
        for (int k = 0; k < 60; ++k) {
            const T u = law.step((k % 20 < 10) ? T{3} : T{-3}, T{0});
            CHECK(damp::abs(u) <= T{1});
            CHECK(damp::abs(u - last) <= static_cast<T>(0.2) + (T{4} * eps<T>())); // 200 per second over 1 ms
            last = u;
        }
        auto lim = law.actuator_limits();
        lim.upper = runtime_nan<T>();
        CHECK_FALSE(law.set_limits(lim));
        lim.upper = static_cast<T>(0.5);
        CHECK(law.set_limits(lim));

        const auto softer = design::pid(design::Parallel{.Kp = 1.0, .Ki = 1.0}, kTs, design::AntiWindup{.tracking_time = 0.0});
        const auto slower = design::repetitive<24>({.frequency = 0.5 * kMains, .gain = 0.5, .lead = 2e-3}, kTs, design::BinomialFilter{}); // 40 samples
        CHECK_FALSE(law.set_gains(design::augment(softer, kPr, kDob, slower)));                                                            // past the buffer
        CHECK(law.law().gains().Kp == T{2});
        CHECK(law.set_gains(design::augment(softer, kPr, kDob, kRep)));
        CHECK(law.law().gains().Kp == T{1});
        CHECK(law.actuator_limits().upper[0] == static_cast<T>(0.5));

        typename Law<kPiDob, T>::Dense started; // no design yet: it starts with the design's limits, as a PID does
        CHECK_FALSE(started.valid());
        CHECK(started.step(T{1}, T{0}) == T{0});
        CHECK(started.set_gains(kPiDob));
        CHECK(started.step(T{3}, T{0}) == T{1});
    }

    TEST_CASE_TEMPLATE("it nests in a prefilter and a series, and a series is its law", T, float, double) {
        static constexpr auto kOuter = design::prefilter(kPiDob, kSmooth);
        static constexpr auto kAfter = design::series(design::augment(kPi, kRep), kSmooth, kOne);
        static constexpr auto kInner = design::augment(design::series(kPi, kSmooth), kLag, kDob, kOne);
        const auto            settles = [](auto loop) {
            static_assert(SisoLaw<decltype(loop), T>);
            Plant<T> plant;
            for (int k = 0; k < 6000; ++k) {
                plant.run(loop.step((k < 2000) ? T{3} : T{0.5}, plant.y));
            }
            CHECK(static_cast<double>(plant.y) == doctest::Approx(0.5).epsilon(0.01));
        };
        settles(Law<kOuter, T>{});
        settles(Law<kAfter, T>{});
        settles(Law<kInner, T>{});
        static constexpr auto kForward = design::feedforward(design::augment(kPi, kDob, kRep), kInverse, kOne);
        static constexpr auto kBeside = design::augment(design::feedforward(kPi, 1.0), kDob, kOne);
        settles(Law<kForward, T>{});
        settles(Law<kBeside, T>{});
    }

    TEST_CASE_TEMPLATE("a feedforward is F(r) added by hand, on every spelling, and a step arrives sooner with the same answer to a disturbance", T, float, double) {
        static constexpr auto kWide = design::feedforward(kPi, kInverse, design::ActuatorLimits{.lower = {-100.0}, .upper = {100.0}});
        const auto            by_hand = [](auto law) {
            typename Law<kPi, T>::Dense      pi{damp::as<T>(kPi)};
            typename Law<kInverse, T>::Dense inverse{damp::as<T>(kInverse)};
            T                                worst{0};
            for (int k = 0; k < 500; ++k) {
                const T r = static_cast<T>((k % 200 < 100) ? 0.2 : -0.1);
                const T y = static_cast<T>(0.15 * damp::sin(0.031 * k));
                worst = damp::max(worst, damp::abs(law.step(r, y) - (inverse.step(r) + pi.step(r, y))));
            }
            return worst;
        };
        CHECK(by_hand(Law<kWide, T>{}) <= T{256} * eps<T>());
        CHECK(by_hand(typename Law<kWide, T>::Tunable{}) <= T{256} * eps<T>());
        CHECK(by_hand(typename Law<kWide, T>::Dense{damp::as<T>(kWide)}) <= T{256} * eps<T>());

        // The error summed over a step of r at 0, and over one of the disturbance alone.
        const auto error = [](auto law, T r, T d) {
            Plant<T> plant;
            double   sum = 0.0;
            for (int k = 0; k < 1000; ++k) {
                plant.run(law.step(r, plant.y) + d);
                sum += static_cast<double>(damp::abs(r - plant.y)) * kTs;
            }
            return sum;
        };
        static constexpr auto kSlow = design::pid(design::Parallel{.Kp = 0.5, .Ki = 5.0}, kTs); // the loop is 5/s
        static constexpr auto kSlowGain = design::feedforward(kSlow, 1.0, kOne);
        static constexpr auto kSlowShaped = design::feedforward(kSlow, kInverse, kOne);
        const T               r = static_cast<T>(0.04); // inside the limits with the inverse's first kick
        const T               d = static_cast<T>(0.3);
        const double          alone = error(Law<kSlow, T>{}, r, T{0});
        const double          rejects = error(Law<kSlow, T>{}, T{0}, d);
        CHECK(error(Law<kSlowGain, T>{}, r, T{0}) < 0.7 * alone);
        CHECK(error(Law<kSlowShaped, T>{}, r, T{0}) < 0.3 * alone);
        CHECK(error(Law<kSlowGain, T>{}, T{0}, d) == doctest::Approx(rejects).epsilon(1e-5));
        CHECK(error(Law<kSlowShaped, T>{}, T{0}, d) == doctest::Approx(rejects).epsilon(1e-5));
    }

    TEST_CASE_TEMPLATE("held on the clamp by a feedforward, a law does not unwind for its excess, and leaves the clamp at once", T, float, double) {
        for (const double tracking : {0.0, kTs, 0.05}) {
            CAPTURE(tracking);
            Sum      law{damp::as<T>(design::feedforward(pi_of(tracking), 3.0, kOne))}; // 3 r: far past the limit
            Plant<T> plant;
            const T  d = static_cast<T>(-0.4); // which the law has to hold on the clamp too
            for (int k = 0; k < 5000; ++k) {
                plant.run(law.step(T{0}, plant.y) + d);
            }
            const T holds = law.law().last_command();
            CHECK(static_cast<double>(holds) == doctest::Approx(0.4).epsilon(0.02));
            for (int k = 0; k < 5000; ++k) {
                plant.y = T{1}; // on its reference: what is past the clamp is the feedforward's
                CHECK(law.step(T{1}, plant.y) == T{1});
            }
            CHECK(law.law().last_command() >= T{-1} * static_cast<T>(1e-3)); // told of its own command at most, never of the feedforward's 3
            CHECK(law.law().last_command() <= holds + static_cast<T>(1e-3));
            CHECK(law.step(T{0}, T{0}) < T{1}); // off the clamp on the tick r comes back
        }
        const auto by_y = [](auto& loop, T r, T y) { return loop.step(r, y); };
        for (const double tracking : {0.0, kTs, 0.05}) {
            CAPTURE(tracking);
            const Held held = held_long<T>(Sum{damp::as<T>(design::feedforward(pi_of(tracking), 1.0, kOne))}, false, by_y);
            CHECK(held.law < 6.0);
            CHECK(held.drift < 0.5);
            CHECK(held.after < 0.05);
        }
    }

    TEST_CASE_TEMPLATE("a hand-over takes the feedforward off what the law tracks, from the middle of its transient too", T, float, double) {
        const auto check = [](auto law) {
            const T y = static_cast<T>(0.2);
            static_cast<void>(law.step(T{0}, T{0}));
            static_cast<void>(law.step(T{1}, T{0})); // the filter is on its way
            const T u = static_cast<T>(0.6);
            law.track(u, y, y);
            CHECK(static_cast<double>(law.step(y, y)) == doctest::Approx(0.6).epsilon(1e-5));
            CHECK(static_cast<double>(law.step(y, y)) == doctest::Approx(0.6).epsilon(1e-5));
        };
        check(Law<kPiGain, T>{});
        check(Law<kPiShaped, T>{});
        check(typename Law<kPiShaped, T>::Tunable{});

        typename Law<kPiGain, T>::Tunable law;
        CHECK(law.set_gains(design::feedforward(kPi, 0.5)));
        CHECK(law.step(static_cast<T>(0.1), static_cast<T>(0.1)) == T{0.5} * static_cast<T>(0.1));
        CHECK_FALSE(law.set_gains(design::feedforward(kPi, runtime_nan<double>())));

        // Beside an LQ law on its own reading a feedforward reads no y, and the tick is the law's own.
        static constexpr auto           kLqiShaped = design::feedforward(kLqi, kSmooth, design::ActuatorLimits{.lower = {-100.0}, .upper = {100.0}});
        Law<kLqiShaped, T>              fed;
        typename Law<kLqi, T>::Dense    alone{damp::as<T>(kLqi)};
        typename Law<kSmooth, T>::Dense smooth{damp::as<T>(kSmooth)};
        for (int k = 0; k < 200; ++k) {
            const T            r = (k < 100) ? T{1} : T{0};
            const ColVec<1, T> x{static_cast<T>(0.01 * k)};
            CHECK(damp::abs(fed.step(r, x) - (alone.step(r, x) + smooth.step(r))) <= T{64} * eps<T>());
        }
        fed.track(T{0.5}, T{0}, ColVec<1, T>{T{0}});
        CHECK(fed.last_command() == T{0.5});
        static_assert(!requires(Law<kLqiShaped, T>& law) { law.step(T{0}, T{0}, ColVec<1, T>{}); }); // no y that nothing reads

        Law<kLqgiGain, T> lqgi; // whose filter refuses a bad reading, and the composite says so
        static_cast<void>(lqgi.step(T{1}, T{0}));
        CHECK(damp::isfinite(lqgi.step(T{1}, runtime_nan<T>())));
        CHECK(lqgi.last_status() == UpdateStatus::refused);
        CHECK(damp::isfinite(lqgi.step(T{1}, T{0})));
        CHECK(lqgi.last_status() == UpdateStatus::ok);
    }
}

// ---- about an operating point ----------------------------------------------------------

namespace {

constexpr double kFar = 4096.0;
constexpr double kFarU = 512.0;
constexpr auto   kAt = design::OperatingPoint{.x = {kFar}, .u = {kFarU}, .y = {kFar}};
constexpr auto   kFarLimits = design::ActuatorLimits{.lower = {kFarU - 1.0}, .upper = {kFarU + 1.0}};
constexpr auto   kPiAbout = design::augment(design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0}, kAt), kPr, kDob, kFarLimits);
constexpr auto   kPiNear = design::augment(design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0}), kPr, kDob, kOne);
constexpr auto   kFast = design::LQRCost{.Q = Matrix{{1.0}}, .R = 0.1};
constexpr auto   kNoise = design::KalmanNoise{.Q = Matrix{{1e-2}}, .R = 1e-4};
constexpr auto   kLqiAbout = design::augment(design::state_feedback(kPlant, kTs, kFast, design::IntegralAction{.Q = 100.0}, kAt), kRep, kFarLimits);
constexpr auto   kLqgiAbout = design::augment(design::state_feedback(kPlant, kTs, kFast, kNoise, design::IntegralAction{.Q = 100.0}, kAt), kDob, kFarLimits);
constexpr auto   kForwardAbout = design::feedforward(design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0}, kAt), kInverse, kFarLimits);
constexpr auto   kForwardNear = design::feedforward(design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0}), kInverse, kOne);
constexpr auto   kLqgiForward = design::feedforward(design::state_feedback(kPlant, kTs, kFast, kNoise, design::IntegralAction{.Q = 100.0}, kAt), 0.5, kFarLimits);
static_assert(kPiAbout && kPiNear && kLqiAbout && kLqgiAbout && kForwardAbout && kForwardNear && kLqgiForward);

/** @brief A value handed over at run time, as a sensor's or an operator's is. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/** @brief The worst difference of the laws @p far about the point and @p near on the deviations, in ulps of the point's u. */
template<typename T, typename Far, typename Near, typename Tick>
double ulps_apart(Far far, Near near, const Tick& tick) {
    double worst = 0.0;
    for (int k = 0; k < 500; ++k) {
        const T      dr = (k % 200 < 100) ? T{0.5} : T{-0.25};
        const T      dy = static_cast<T>(k % 64) / T{256}; // exact at the point's resolution, in float too
        const double about = static_cast<double>(tick(far, handed_over(static_cast<T>(kFar) + dr), handed_over(static_cast<T>(kFar) + dy))) - kFarU;
        worst = damp::max(worst, damp::abs(about - static_cast<double>(tick(near, dr, dy))));
    }
    return worst / (kFarU * static_cast<double>(eps<T>()));
}

} // namespace

TEST_SUITE("Sum") {
    TEST_CASE_TEMPLATE("about a far point it is the sum on the deviations, rests at the point's u, and moves with it", T, float, double) {
        const auto by_y = [](auto& law, T r, T y) { return law.step(r, y); };
        const auto by_x = [](auto& law, T r, T y) { return law.step(r, y, ColVec<1, T>{y}); };
        CHECK(ulps_apart<T>(Law<kPiAbout, T>{}, Law<kPiNear, T>{}, by_y) <= 256.0);
        CHECK(ulps_apart<T>(Law<kLqiAbout, T>{}, Law<kLqiRep, T>{}, by_x) <= 256.0);
        CHECK(ulps_apart<T>(Law<kLqgiAbout, T>{}, Law<kLqgiDob, T>{}, by_y) <= 256.0);
        CHECK(ulps_apart<T>(Law<kForwardAbout, T>{}, Law<kForwardNear, T>{}, by_y) <= 256.0);
        CHECK(ulps_apart<T>(Law<kLqgiForward, T>{}, Law<kLqgiGain, T>{}, by_y) <= 256.0);

        Law<kForwardAbout, T> forward;
        CHECK(forward.step(static_cast<T>(kFar), static_cast<T>(kFar)) == static_cast<T>(kFarU));
        const T u = static_cast<T>(kFarU) + T{0.5};
        forward.track(u, static_cast<T>(kFar) + T{0.25}, static_cast<T>(kFar) + T{0.25});
        CHECK(damp::abs(forward.step(static_cast<T>(kFar) + T{0.25}, static_cast<T>(kFar) + T{0.25}) - u) <= T{4} * eps<T>() * static_cast<T>(kFarU));

        typename Law<kPiAbout, T>::Tunable law;
        const T                            r = static_cast<T>(kFar);
        CHECK(law.last_command() == static_cast<T>(kFarU));
        CHECK(law.step(r, r) == static_cast<T>(kFarU));
        static_cast<void>(law.step(r + T{1}, r));
        law.reset();
        CHECK(law.step(r, r) == static_cast<T>(kFarU));

        CHECK(test::unbound_command(law));
        auto to = design::OperatingPoint{.x = {2048.0}, .u = {100.0}, .y = {2048.0}};
        CHECK(law.set_operating_point(to));
        CHECK(law.operating_point().u(0) == T{100});
        law.reset(); // the observer kept where the plant was, at the old point: at rest at the new one
        CHECK(law.step(T{2048}, T{2048}) == T{100});
        to.u(0) = runtime_nan<double>();
        CHECK_FALSE(law.set_operating_point(to));
    }

    TEST_CASE_TEMPLATE("on a new point the observer's estimate stays, a feedforward moves at once, and neither kicks the input", T, float, double) {
        // #719: at rest at y_op = 1, the point moved by 0.1 in y and u. The observer's plant inverse turned the
        // step of y − y_op into a first command of 2.92, and the plant's inverse as a feedforward into −0.73.
        static constexpr auto kAt1 = design::OperatingPoint{.x = {1.0}, .u = {1.0}, .y = {1.0}};
        static constexpr auto kPid = design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0}, kAt1);
        static constexpr auto kWide = design::ActuatorLimits{.lower = {-100.0}, .upper = {100.0}};
        const auto            moved = [](auto law) {
            Plant<T> plant{.y = T{1}};
            for (int k = 0; k < 2000; ++k) {
                plant.run(law.step(T{1}, plant.y));
            }
            damp::array<T, 6> out{};
            CHECK(law.set_operating_point(design::OperatingPoint{.x = {1.1}, .u = {1.1}, .y = {1.1}}));
            for (T& u : out) {
                u = law.step(T{1}, plant.y);
                plant.run(u);
            }
            return out;
        };
        const auto alone = moved(typename Law<kPid, T>::Dense{damp::as<T>(kPid)}); // 1.1, then back toward 1
        const auto observed = moved(Sum{damp::as<T>(design::augment(kPid, kDob, kWide))});
        const T    tol = static_cast<T>(1e-3);
        for (size_t k = 0; k < alone.size(); ++k) {
            CHECK(damp::abs(observed[k] - alone[k]) <= tol);
        }
        // A feedforward at the plant's inverse gain takes back the PID's move: the input stays at 1, a filter's too.
        for (const T u : moved(Sum{damp::as<T>(design::feedforward(kPid, 1.0, kWide))})) {
            CHECK(damp::abs(u - T{1}) <= tol);
        }
        for (const T u : moved(Sum{damp::as<T>(design::feedforward(kPid, kInverse, kWide))})) {
            CHECK(damp::abs(u - T{1}) <= tol);
        }
        for (const T u : moved(Sum{damp::as<T>(design::feedforward(kPid, kSmooth, kWide))})) {
            CHECK(damp::abs(u - T{1}) <= tol);
        }
        for (const T u : moved(Sum{damp::as<T>(design::feedforward(kPid, design::lowpass<3>({.cutoff = 20.0}, kTs), kWide))})) { // a cascade
            CHECK(damp::abs(u - T{1}) <= tol);
        }
    }
}

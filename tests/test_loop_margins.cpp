// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::loop_margins and design::Require: hand-checked loops, the LQR's guaranteed margins, and the
// host analysis (analysis::loop_metrics, disk_margin, norm_hinf) on the same loop, in float and
// double.

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <type_traits>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/analysis/disk_margin.hpp"
#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

/** @brief 1/(s³ + a₂s² + a₁s + a₀) in controllable form, its output the first state. */
template<typename T>
constexpr StateSpace<3, 1, 1, T> cubic(T a2, T a1, T a0) {
    return StateSpace<3, 1, 1, T>{
        .A = Matrix<3, 3, T>{{T{0}, T{1}, T{0}}, {T{0}, T{0}, T{1}}, {-a0, -a1, -a2}},
        .B = Matrix<3, 1, T>{{T{0}}, {T{0}}, {T{1}}},
        .C = Matrix<1, 3, T>{{T{1}, T{0}, T{0}}},
    };
}

/** @brief The static law u = −k·x₁ on @p plant: its loop at the input is k times the plant. */
template<typename T>
constexpr auto output_gain(const StateSpace<3, 1, 1, T>& plant, T k) {
    return design::state_feedback(plant, design::Gain{.K = Matrix<1, 3, T>{{k, T{0}, T{0}}}});
}

/** @brief Relative tolerance of a margin read by bisection and golden section in @p T. */
template<typename T>
constexpr double tol() {
    return std::is_same_v<T, float> ? 2e-3 : 1e-6;
}

/** @brief The loop L at the plant's input as a SISO model, for the host analysis: the plant's (A, B) read through −(law's D on x). */
template<size_t NX, typename T>
StateSpace<NX, 1, 1, double> static_loop(const StateSpace<NX, 1, 1, T>& plant, const Matrix<1, NX, T>& K) {
    StateSpace<NX, 1, 1, double> L{.A = damp::as<double>(plant.A), .B = damp::as<double>(plant.B), .C = damp::as<double>(K), .Ts = static_cast<double>(plant.Ts)};
    return L;
}

/** @brief The sensitivity 1/(1 + L) of a SISO loop with no feedthrough: (A − BC, B, −C, 1). */
template<size_t NX>
StateSpace<NX, 1, 1, double> sensitivity_of(const StateSpace<NX, 1, 1, double>& L) {
    return StateSpace<NX, 1, 1, double>{.A = L.A - (L.B * L.C), .B = L.B, .C = -L.C, .D = Matrix<1, 1, double>{{1.0}}, .Ts = L.Ts};
}

double db(double g) {
    return 20.0 * std::log10(g);
}

} // namespace

TEST_SUITE("Loop margins") {
    TEST_CASE_TEMPLATE("a static gain on 1/(s(s+1)(s+2)): the hand-checked gain margin, 6 at √2 rad/s, and the phase and delay margins", T, float, double) {
        const auto plant = cubic<T>(T{3}, T{2}, T{0});
        const auto res = output_gain(plant, T{1});
        REQUIRE(res.success);
        const auto m = design::loop_margins(plant, res);
        REQUIRE(m.success);
        CHECK(m.stable);
        CHECK(static_cast<double>(m.gain_margin_db) == doctest::Approx(db(6.0)).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.phase_crossover) == doctest::Approx(std::sqrt(2.0)).epsilon(tol<T>()));
        CHECK(m.gain_reduction_margin_db == std::numeric_limits<T>::max()); // the gain can fall to 0

        //! The crossover, |jω(jω + 1)(jω + 2)| = 1, by bisection in double: PM = 90° − atan ω − atan(ω/2).
        double lo = 0.1;
        double hi = 1.0;
        for (int i = 0; i < 200; ++i) {
            const double w = 0.5 * (lo + hi);
            (w * std::sqrt((w * w) + 1.0) * std::sqrt((w * w) + 4.0) > 1.0 ? hi : lo) = w;
        }
        const double wc = 0.5 * (lo + hi);
        const double pm = 90.0 - ((std::atan(wc) + std::atan(wc / 2.0)) * 180.0 / std::numbers::pi);
        CHECK(static_cast<double>(m.gain_crossover) == doctest::Approx(wc).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.phase_margin) == doctest::Approx(pm).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.delay_margin) == doctest::Approx(pm * std::numbers::pi / 180.0 / wc).epsilon(tol<T>()));
        REQUIRE(m.channel.size() == 1);
        CHECK(m.channel[0].phase_margin == m.phase_margin); // one input: the channel is the worst
    }

    TEST_CASE_TEMPLATE("MATLAB®'s disk-margin loop 25/(s³ + 10s² + 10s + 10): the classical margins, Ms, and the disk margin match the host analysis", T, float, double) {
        const auto plant = cubic<T>(T{10}, T{10}, T{10});
        const auto res = output_gain(plant, T{25});
        REQUIRE(res.success);
        const auto m = design::loop_margins(plant, res);
        REQUIRE(m.success);

        //! Im L = 0 at ω² = 10, where L = 25/(10 − 100): the gain can rise by 3.6.
        CHECK(static_cast<double>(m.gain_margin_db) == doctest::Approx(db(90.0 / 25.0)).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.phase_crossover) == doctest::Approx(std::sqrt(10.0)).epsilon(tol<T>()));

        //! The disk margin: MATLAB® reports DiskMargin 0.4581, GainMargin [0.6273 1.5942], PhaseMargin ±25.8017 at 1.9550 rad/s.
        const auto L = static_loop(plant, Matrix<1, 3, T>{{T{25}, T{0}, T{0}}});
        const auto dm = analysis::disk_margin(L);
        REQUIRE(dm.success);
        CHECK(static_cast<double>(m.disk_margin) == doctest::Approx(dm.alpha).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.disk_phase_margin) == doctest::Approx(dm.phase_margin_deg).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.disk_gain_margin_db) == doctest::Approx(db(dm.gain_high)).epsilon(tol<T>()));

        //! Ms = ‖S‖∞, the host's to its tolerance; the classical margins on a dense grid, interpolated.
        const auto ms = analysis::norm_hinf(sensitivity_of(L));
        REQUIRE(ms.success);
        CHECK(static_cast<double>(m.Ms) == doctest::Approx(ms.gain).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.Ms_frequency) == doctest::Approx(ms.frequency).epsilon(std::is_same_v<T, float> ? 2e-2 : 1e-3));
        const auto summary = analysis::loop_metrics(L, analysis::geomspace(1e-3, 1e3, 200000));
        REQUIRE(summary.phase_margin.has_value());
        CHECK(static_cast<double>(m.phase_margin) == doctest::Approx(summary.phase_margin->first).epsilon(1e-4));
        CHECK(static_cast<double>(m.gain_crossover) == doctest::Approx(summary.phase_margin->second).epsilon(1e-4));
        REQUIRE(summary.gain_margin.has_value());
        CHECK(static_cast<double>(m.gain_margin_db) == doctest::Approx(summary.gain_margin->first).epsilon(1e-4));
    }

    TEST_CASE_TEMPLATE("a continuous LQR holds its guaranteed margins at each input: 60° of phase, a gain falling to ½, any gain rise, and Ms ≤ 1", T, float, double) {
        //! Two carts on a spring, a force on each: the margins of each input's loop, the other closed.
        const StateSpace<4, 2, 2, T> plant{
            .A = Matrix<4, 4, T>{{T{0}, T{1}, T{0}, T{0}}, {T{-1}, T{-0.5}, T{1}, T{0}}, {T{0}, T{0}, T{0}, T{1}}, {T{1}, T{0}, T{-2}, T{-0.25}}},
            .B = Matrix<4, 2, T>{{T{0}, T{0}}, {T{1}, T{0}}, {T{0}, T{0}}, {T{0}, T{2}}},
            .C = Matrix<2, 4, T>{{T{1}, T{0}, T{0}, T{0}}, {T{0}, T{0}, T{1}, T{0}}},
        };
        const auto lqr = design::state_feedback(plant, design::LQRCost<4, 2, T>{.Q = Matrix<4, 4, T>::identity(), .R = Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{4}}}});
        REQUIRE(lqr.success);
        const auto m = design::loop_margins(plant, lqr);
        REQUIRE(m.success);
        const double slack = std::is_same_v<T, float> ? 1e-3 : 1e-9;
        for (const auto& c : m.channel) {
            CHECK(static_cast<double>(c.phase_margin) >= 60.0 - slack);
            CHECK(static_cast<double>(c.gain_reduction_margin_db) >= db(2.0) - slack);
            CHECK(c.gain_margin_db == std::numeric_limits<T>::max());
        }
        CHECK(static_cast<double>(m.Ms) <= 1.0 + slack); // Kalman's identity at each input

        //! Each channel's disk margin against the host's, loop-at-a-time on L = K(sI − A)⁻¹B.
        const StateSpace<4, 2, 2, double> L{.A = damp::as<double>(plant.A), .B = damp::as<double>(plant.B), .C = damp::as<double>(lqr.K)};
        const auto                        dm = analysis::loop_at_a_time_disk_margin(L);
        REQUIRE(dm.success);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(static_cast<double>(m.channel[i].disk_margin) == doctest::Approx(dm.channel[i].alpha).epsilon(tol<T>()));
        }
        CHECK(m.disk_margin == damp::min(m.channel[0].disk_margin, m.channel[1].disk_margin));
    }

    TEST_CASE_TEMPLATE("a sampled PID on a continuous plant: the margins of the discrete loop the firmware runs, as the host analysis reads them", T, float, double) {
        constexpr T kTs = static_cast<T>(0.01);
        const auto  plant = cubic<T>(T{3}, T{2}, T{0});
        const auto  res = design::pid(plant, kTs, design::LoopShape{.wc = static_cast<T>(0.2), .phase_margin = T{50}, .mode = PIDMode::PI});
        REQUIRE(res.success);
        const auto m = design::loop_margins(plant, res);
        REQUIRE(m.success);

        //! The same loop for the host: the plant held over each period, and the PI's response to y, negated.
        const auto sampled = discretize(StateSpace<3, 1, 1, double>{.A = damp::as<double>(plant.A), .B = damp::as<double>(plant.B), .C = damp::as<double>(plant.C)}, static_cast<double>(kTs));
        REQUIRE(sampled.success);
        const auto block = damp::as<double>(res).to_state_space();
        const StateSpace<2, 1, 1, double> on_y{.A = block.A, .B = -mat::block<2, 1>(block.B, 0, 1), .C = block.C, .D = -mat::block<1, 1>(block.D, 0, 1), .Ts = block.Ts};
        const auto                        L = *series(sampled.sys, on_y);
        const auto                        summary = analysis::loop_metrics(L, analysis::geomspace(1e-4, std::numbers::pi / static_cast<double>(kTs), 200000));
        REQUIRE(summary.phase_margin.has_value());
        CHECK(static_cast<double>(m.phase_margin) == doctest::Approx(summary.phase_margin->first).epsilon(std::is_same_v<T, float> ? 2e-3 : 1e-4));
        CHECK(static_cast<double>(m.phase_margin) == doctest::Approx(50.0).epsilon(2e-2)); // LoopShape's own, to the sampling's phase
        REQUIRE(summary.gain_margin.has_value());
        CHECK(static_cast<double>(m.gain_margin_db) == doctest::Approx(summary.gain_margin->first).epsilon(std::is_same_v<T, float> ? 2e-3 : 1e-4));
        const auto dm = analysis::disk_margin(L);
        REQUIRE(dm.success);
        CHECK(static_cast<double>(m.disk_margin) == doctest::Approx(dm.alpha).epsilon(tol<T>()));
    }

    TEST_CASE("a delay of two periods takes two periods from the delay margin, the crossover where it was") {
        constexpr double kTs = 0.01;
        const auto       plant = cubic(3.0, 2.0, 0.0);
        const auto       res = design::pid(design::Parallel{.Kp = 0.4, .Ki = 0.05}, kTs);
        const auto       bare = design::loop_margins(plant, res);
        const auto       late = design::loop_margins(plant, res, design::InputDelay<2>{2.0 * kTs});
        REQUIRE(bare.success);
        REQUIRE(late.success);
        CHECK(late.gain_crossover == doctest::Approx(bare.gain_crossover).epsilon(1e-9));
        CHECK(late.delay_margin == doctest::Approx(bare.delay_margin - (2.0 * kTs)).epsilon(1e-6));
        CHECK(late.phase_margin < bare.phase_margin);
    }

    TEST_CASE("another plant: the margins move with it, and a loop the law no longer holds is not_stabilizable") {
        const auto res = output_gain(cubic(3.0, 2.0, 0.0), 1.0);
        const auto nominal = design::loop_margins(cubic(3.0, 2.0, 0.0), res);
        const auto slower = design::loop_margins(cubic(2.0, 1.5, 0.0), res); // less damping: less margin
        REQUIRE(slower.success);
        CHECK(slower.phase_margin < nominal.phase_margin);
        const auto lost = design::loop_margins(cubic(0.5, 0.25, 0.0), res); // 1/(s(s² + 0.5s + 0.25)) at gain 1: unstable
        CHECK_FALSE(lost.success);
        CHECK_FALSE(lost.stable);
        CHECK(lost.status == design::DesignStatus::not_stabilizable);
    }

    TEST_CASE("design::Require refuses a PID whose loop misses a margin, and carries the margins it found") {
        constexpr double kTs = 0.01;
        constexpr auto   plant = cubic(3.0, 2.0, 0.0);
        const auto       thin = design::pid(plant, kTs, design::LoopShape{.wc = 0.2, .phase_margin = 30.0, .mode = PIDMode::PI}, design::Require{.phase_margin = 45});
        CHECK(thin.status == design::DesignStatus::margins_not_met);
        CHECK_FALSE(thin.success);
        CHECK(thin.margins.success);
        CHECK(thin.margins.phase_margin == doctest::Approx(30.0).epsilon(3e-2));
        CHECK(thin.gains.Kp > 0.0); // the design is there to read, refused

        const auto ample = design::pid(plant, kTs, design::LoopShape{.wc = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI}, design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6});
        CHECK(ample.success);
        CHECK(ample.margins.meets(design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6}));
        CHECK_FALSE(ample.margins.meets(design::Require{.Ms = 1.0}));
        const auto peaky = design::pid(plant, kTs, design::LoopShape{.wc = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI}, design::Require{.Ms = 1.05});
        CHECK(peaky.status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE("a Require out of its domain is invalid_parameter") {
        constexpr double  kTs = 0.01;
        constexpr auto    plant = cubic(3.0, 2.0, 0.0);
        volatile uint64_t bits = 0x7ff8000000000000ULL;
        const uint64_t    read = bits;
        const double      nan = std::bit_cast<double>(read);
        const auto        rule = design::LoopShape{.wc = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI};
        CHECK(design::pid(plant, kTs, rule, design::Require{.phase_margin = nan}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.phase_margin = 180.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.gain_margin_db = -1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.Ms = 0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.delay_margin = std::numeric_limits<double>::infinity()}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("Require on every family: an LQR, an LQI, an LQG, an ADRC, and an MPC's unconstrained loop, each the free function's margins", T, float, double) {
        constexpr T                      kTs = static_cast<T>(0.01);
        const StateSpace<2, 1, 1, T>     plant{.A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{0}, T{-1}}}, .B = Matrix<2, 1, T>{{T{0}}, {T{1}}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}};
        const auto                       cost = design::LQRCost<2, 1, T>{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<1, 1, T>{{T{1}}}};
        const design::Require            req{.phase_margin = 30, .gain_margin_db = 3};
        const auto                       lqr = design::state_feedback(plant, kTs, cost, req);
        const auto                       lqi = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = T{1}}, req);
        const auto                       lqg = design::state_feedback(plant, kTs, cost, design::KalmanNoise{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<1, 1, T>{{static_cast<T>(0.01)}}}, req);
        const auto                       adrc = design::adrc(TransferFunction<1, 3, T>{.num = {T{20}}, .den = {static_cast<T>(0.05), T{1}, T{0}}}, static_cast<T>(1e-3), design::ADRCGains{.wc = T{10}, .wo = T{50}}, req);
        const auto                       mpc = design::mpc<10, 3>(plant, kTs, design::MPCCost{.Qy = Matrix<1, 1, T>{{T{2}}}, .Rdu = Matrix<1, 1, T>{{static_cast<T>(1.6)}}, .Ru = Matrix<1, 1, T>{{static_cast<T>(0.1)}}}, req);
        REQUIRE(lqr.success);
        REQUIRE(lqi.success);
        REQUIRE(lqg.success);
        REQUIRE(adrc.success);
        REQUIRE(mpc.success);
        CHECK(lqr.margins.phase_margin == design::loop_margins(plant, lqr).phase_margin);
        CHECK(lqi.margins.phase_margin == design::loop_margins(plant, lqi).phase_margin);
        CHECK(lqg.margins.phase_margin == design::loop_margins(plant, lqg).phase_margin);
        CHECK(mpc.margins.phase_margin == design::loop_margins(plant, mpc).phase_margin);
        CHECK(lqg.margins.phase_margin < lqr.margins.phase_margin); // the filter's lag
        CHECK(adrc.margins.Ms > T{1});
    }

    TEST_CASE("a constexpr design checks its margins at compile time and deploys as its result, which pays nothing without a Require") {
        constexpr double         kTs = 0.01;
        static constexpr auto    kPlant = cubic(3.0, 2.0, 0.0);
        static constexpr auto    kRule = design::LoopShape{.wc = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI};
        static constexpr auto    kChecked = design::pid(kPlant, kTs, kRule, design::Require{.phase_margin = 45, .gain_margin_db = 6});
        static constexpr auto    kPlain = design::pid(kPlant, kTs, kRule);
        static_assert(kChecked);
        static_assert(kChecked.margins.phase_margin > 45.0);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(kPlain)>, design::PIDResult<double>>); // no Require: the result as it was
        static_assert(std::is_base_of_v<design::PIDResult<double>, std::remove_cvref_t<decltype(kChecked)>>);
        static constinit Law<kChecked, float> checked;
        static constinit Law<kPlain, float>   plain;
        static_assert(sizeof(checked) == sizeof(plain));
        CHECK(checked.step(1.0f, 0.0f) == plain.step(1.0f, 0.0f));
        PIDController runtime{kChecked.as<float>()};
        CHECK(runtime.valid());

        static constexpr auto kLqr = design::state_feedback(kPlant, kTs, design::LQRCost<3, 1, double>{.Q = Matrix<3, 3, double>::identity(), .R = Matrix<1, 1, double>{{1.0}}}, design::Require{.Ms = 2.0});
        static_assert(kLqr);
        static constinit Law<kLqr, float> lqr;
        StateFeedback                     from_result{kLqr};
        CHECK(from_result.valid());
        CHECK(lqr.valid());
    }
}

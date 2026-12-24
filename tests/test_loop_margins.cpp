// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::loop_margins and design::Require: hand-checked loops, the LQR's guaranteed margins, and the
// host analysis (analysis::loop_metrics, disk_margin, norm_hinf) on the same loop, in float and
// double.

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <random>
#include <type_traits>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/analysis/disk_margin.hpp"
#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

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

/** @brief The largest |λ| of A, by its eigenvalues. */
template<size_t N>
double spectral_radius(const Matrix<N, N, double>& A) {
    const auto e = mat::compute_eigenvalues(A);
    REQUIRE(e.success);
    double r = 0.0;
    for (const auto& v : e.values) {
        r = std::max(r, std::hypot(v.real(), v.imag()));
    }
    return r;
}

/** @brief The gain change that first loses a loop, by the eigenvalues [dB]: rising, up to kGainSpan, and falling, down to −kGainSpan; kGainSpan where none does. */
struct CriticalGains {
    double rise{};
    double fall{};
};
constexpr double kGainSpan = 40.0;

/** @brief The critical gains of the discrete plant @p sys's input @p input, closed with @p law from [references; z], z = S x: scanned at 0.1 dB, then bisected. */
template<size_t NR, size_t NX, size_t NU, size_t NY, size_t NZ, size_t NC, typename T>
CriticalGains critical_gains(const StateSpace<NX, NU, NY, T>& sys, const Matrix<NZ, NX, T>& S, const StateSpace<NC, NR + NZ, NU, T>& law, size_t input = 0) {
    const auto stable = [&](double change) {
        Matrix<NX, NU, double> B = damp::as<double>(sys.B);
        for (size_t i = 0; i < NX; ++i) {
            B(i, input) *= std::pow(10.0, change / 20.0);
        }
        return spectral_radius(damp::detail::closed_on<NR>(damp::as<double>(sys.A), B, damp::as<double>(S), damp::as<double>(law)).A) < 1.0;
    };
    const auto first_lost = [&](double sign) {
        for (int k = 1; k <= 400; ++k) {
            if (!stable(sign * 0.1 * k)) {
                double held = 0.1 * (k - 1);
                double lost = 0.1 * k;
                for (int step = 0; step < 40; ++step) {
                    const double mid = 0.5 * (held + lost);
                    (stable(sign * mid) ? held : lost) = mid;
                }
                return lost;
            }
        }
        return kGainSpan;
    };
    return {.rise = first_lost(1.0), .fall = first_lost(-1.0)};
}

/** @brief Whether the margins @p m of a loop at period @p Ts read its critical gains @p gains; counts in @p at_nyquist a loop whose smaller one is a pole at −1. */
template<typename T>
void check_gain_margins(const design::LoopMargins<T>& m, const CriticalGains& gains, T Ts, int& at_nyquist) {
    const auto agrees = [](T margin, double critical) {
        const double read = std::min(static_cast<double>(margin), kGainSpan);
        CHECK(read == doctest::Approx(critical).epsilon(tol<T>()).scale(kGainSpan));
    };
    agrees(m.gain_margin_db, gains.rise);
    agrees(m.gain_reduction_margin_db, gains.fall);
    at_nyquist += (std::min(gains.rise, gains.fall) < kGainSpan && m.phase_crossover == std::numbers::pi_v<T> / Ts) ? 1 : 0;
}

/** @brief The matrices random_loop draws: the shapes a sampled closed loop takes. */
enum class LoopForm {
    dense,      ///< Entries of one size
    slow,       ///< Near I, a loop sampled fast
    non_normal, ///< Entries of 100 above the diagonal and 0.01 below it
};

/** @brief A random N × N of spectral radius @p radius, its states then scaled by powers of two, which move no eigenvalue. */
template<size_t N>
Matrix<N, N, double> random_loop(std::mt19937& rng, LoopForm form, double radius) {
    std::normal_distribution<double> draw;
    Matrix<N, N, double>             A{};
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j) {
            const double a = draw(rng);
            if (form == LoopForm::dense) {
                A(i, j) = a;
            } else if (form == LoopForm::slow) {
                A(i, j) = (i == j ? 1.0 : 0.0) + (1e-3 * a);
            } else {
                A(i, j) = a * (j > i ? 100.0 : (j == i ? 1.0 : 0.01));
            }
        }
    }
    A = A * (radius / spectral_radius(A));
    for (size_t i = 0; i < N; ++i) {
        const double unit = std::exp2(std::round(4.0 * draw(rng)));
        for (size_t j = 0; j < N; ++j) {
            A(i, j) *= unit;
            A(j, i) /= unit;
        }
    }
    return A;
}

/// A Smith predictor's law with its delay among its states, which loop_margins measures as any SISO law's.
template<typename Smith>
struct DelayInStates {
    struct Limits {
        double actuator{0}; ///< What names a SISO law's result
    };
    Smith                        smith{};
    Limits                       limits{};
    bool                         success{true};
    design::DesignStatus         status{design::DesignStatus::ok};
    [[nodiscard]] constexpr auto to_state_space() const { return smith.to_state_space(); }
};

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
        CHECK(static_cast<double>(m.disk_phase_margin) == doctest::Approx(dm.phase_margin).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.disk_gain_margin_db) == doctest::Approx(db(dm.gain_high)).epsilon(tol<T>()));

        //! Ms = ‖S‖∞, the host's to its tolerance; the classical margins on a dense grid, interpolated.
        const auto ms = analysis::norm_hinf(sensitivity_of(L));
        REQUIRE(ms.success);
        CHECK(static_cast<double>(m.Ms) == doctest::Approx(ms.gain).epsilon(tol<T>()));
        CHECK(static_cast<double>(m.Ms_omega) == doctest::Approx(ms.omega).epsilon(std::is_same_v<T, float> ? 2e-2 : 1e-3));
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
        const auto  res = design::pid(plant, kTs, design::LoopShape{.crossover = static_cast<T>(0.2), .phase_margin = T{50}, .mode = PIDMode::PI});
        REQUIRE(res.success);
        const auto m = design::loop_margins(plant, res);
        REQUIRE(m.success);

        //! The same loop for the host: the plant held over each period, and the PI's response to y, negated.
        const auto sampled = discretize(StateSpace<3, 1, 1, double>{.A = damp::as<double>(plant.A), .B = damp::as<double>(plant.B), .C = damp::as<double>(plant.C)}, static_cast<double>(kTs));
        REQUIRE(sampled.success);
        const auto                        block = damp::as<double>(res).to_state_space();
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
        const auto       thin = design::pid(plant, kTs, design::LoopShape{.crossover = 0.2, .phase_margin = 30.0, .mode = PIDMode::PI}, design::Require{.phase_margin = 45});
        CHECK(thin.status == design::DesignStatus::margins_not_met);
        CHECK_FALSE(thin.success);
        CHECK(thin.margins.success);
        CHECK(thin.margins.phase_margin == doctest::Approx(30.0).epsilon(3e-2));
        CHECK(thin.gains.Kp > 0.0); // the design is there to read, refused

        const auto ample = design::pid(plant, kTs, design::LoopShape{.crossover = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI}, design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6});
        CHECK(ample.success);
        CHECK(ample.margins.meets(design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6}));
        CHECK_FALSE(ample.margins.meets(design::Require{.Ms = 1.0}));
        const auto peaky = design::pid(plant, kTs, design::LoopShape{.crossover = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI}, design::Require{.Ms = 1.05});
        CHECK(peaky.status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE("a Require out of its domain is invalid_parameter") {
        constexpr double  kTs = 0.01;
        constexpr auto    plant = cubic(3.0, 2.0, 0.0);
        volatile uint64_t bits = 0x7ff8000000000000ULL;
        const uint64_t    read = bits;
        const double      nan = std::bit_cast<double>(read);
        const auto        rule = design::LoopShape{.crossover = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI};
        CHECK(design::pid(plant, kTs, rule, design::Require{.phase_margin = nan}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.phase_margin = 180.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.gain_margin_db = -1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.Ms = 0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pid(plant, kTs, rule, design::Require{.delay_margin = damp::test::runtime_inf<double>()}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("Require on every family: an LQR, an LQI, an LQG, an ADRC, and an MPC's unconstrained loop, each the free function's margins", T, float, double) {
        constexpr T                  kTs = static_cast<T>(0.01);
        const StateSpace<2, 1, 1, T> plant{.A = Matrix<2, 2, T>{{T{0}, T{1}}, {T{0}, T{-1}}}, .B = Matrix<2, 1, T>{{T{0}}, {T{1}}}, .C = Matrix<1, 2, T>{{T{1}, T{0}}}};
        const auto                   cost = design::LQRCost<2, 1, T>{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<1, 1, T>{{T{1}}}};
        const design::Require        req{.phase_margin = 30, .gain_margin_db = 3};
        const auto                   lqr = design::state_feedback(plant, kTs, cost, req);
        const auto                   lqi = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = T{1}}, req);
        const auto                   lqg = design::state_feedback(plant, kTs, cost, design::KalmanNoise{.Q = Matrix<2, 2, T>::identity(), .R = Matrix<1, 1, T>{{static_cast<T>(0.01)}}}, req);
        const auto                   adrc = design::adrc(TransferFunction<1, 3, T>{.num = {T{20}}, .den = {static_cast<T>(0.05), T{1}, T{0}}}, static_cast<T>(1e-3), design::ADRCSpec{.bandwidth = T{10}, .observer_bandwidth = T{50}}, req);
        const auto                   mpc = design::mpc<10, 3>(plant, kTs, design::MPCCost{.Qy = Matrix<1, 1, T>{{T{2}}}, .Rdu = Matrix<1, 1, T>{{static_cast<T>(1.6)}}, .Ru = Matrix<1, 1, T>{{static_cast<T>(0.1)}}}, req);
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
        constexpr double      kTs = 0.01;
        static constexpr auto kPlant = cubic(3.0, 2.0, 0.0);
        static constexpr auto kRule = design::LoopShape{.crossover = 0.2, .phase_margin = 60.0, .mode = PIDMode::PI};
        static constexpr auto kChecked = design::pid(kPlant, kTs, kRule, design::Require{.phase_margin = 45, .gain_margin_db = 6});
        static constexpr auto kPlain = design::pid(kPlant, kTs, kRule);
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

    TEST_CASE_TEMPLATE("a PID on an FOPDT: its dead time's whole periods outside the loop's states give the margins the delay held in states gives", T, float, double) {
        constexpr T kTs = static_cast<T>(0.5);
        const auto  model = design::FOPDT{.K = static_cast<T>(2.5), .L = static_cast<T>(4.3), .tau = T{30}};
        const auto  rule = design::SIMC{.tau_c = static_cast<T>(4.3)};
        const auto  checked = design::pid(model, kTs, rule, design::Require{.phase_margin = 45, .gain_margin_db = 6});
        const auto  plain = design::pid(model, kTs, rule);
        const auto  held = design::loop_margins(design::detail::fopdt_lag(model), plain, design::InputDelay<9, T>{model.L}); // 8.6 periods in 9 states
        REQUIRE(checked.success);
        REQUIRE(held.success);
        CHECK(checked.margins.phase_margin == doctest::Approx(held.phase_margin).epsilon(tol<T>()));
        CHECK(checked.margins.gain_margin_db == doctest::Approx(held.gain_margin_db).epsilon(tol<T>()));
        CHECK(checked.margins.delay_margin == doctest::Approx(held.delay_margin).epsilon(tol<T>()));
        CHECK(checked.margins.Ms == doctest::Approx(held.Ms).epsilon(tol<T>()));
        //! SIMC's own robustness at τc = L (Skogestad, 2003): a gain margin near 3, Ms near 1.6, the sampling's half period aside.
        CHECK(static_cast<double>(checked.margins.gain_margin_db) == doctest::Approx(db(2.96)).epsilon(0.05));
        CHECK(static_cast<double>(checked.margins.Ms) == doctest::Approx(1.59).epsilon(0.05));
        CHECK(design::pid(model, kTs, rule, design::Require{.Ms = 1.4}).status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE_TEMPLATE("loop_margins on an FOPDT of 50 periods' dead time: the encirclements of −1 hold the loop where the eigenvalues of its 50 delay states do, and lose it where they do", T, float, double) {
        constexpr T kTs = static_cast<T>(0.1);
        const auto  model = design::FOPDT{.K = T{2}, .L = T{5}, .tau = T{3}};
        const auto  lag = design::detail::fopdt_lag(model);
        const auto  pi_at = [&](T kp) { return design::pid(design::Parallel{.Kp = kp, .Ki = kp / T{3}}, kTs); };
        const auto  base = design::loop_margins(model, pi_at(static_cast<T>(0.1)));
        REQUIRE(base.success);
        const T critical = static_cast<T>(0.1) * static_cast<T>(std::pow(10.0, static_cast<double>(base.gain_margin_db) / 20.0));
        for (const T scale : {static_cast<T>(0.95), static_cast<T>(1.05)}) {
            const auto counted = design::loop_margins(model, pi_at(scale * critical));
            const auto states = design::loop_margins(lag, pi_at(scale * critical), design::InputDelay<50, T>{model.L});
            CHECK(counted.success == (scale < T{1}));
            CHECK(states.success == counted.success);
            CHECK(counted.status == states.status);
        }
        const auto held = design::loop_margins(lag, pi_at(static_cast<T>(0.1)), design::InputDelay<50, T>{model.L});
        CHECK(base.phase_margin == doctest::Approx(held.phase_margin).epsilon(tol<T>()));
        CHECK(base.gain_margin_db == doctest::Approx(held.gain_margin_db).epsilon(tol<T>()));
        const auto shorter = design::FOPDT{.K = T{2}, .L = static_cast<T>(4.2), .tau = T{3}}; // the rest of the 5 s in the loop's delays
        const auto split = design::loop_margins(shorter, pi_at(static_cast<T>(0.1)), design::InputDelay<2, T>{static_cast<T>(0.15)}, design::OutputDelay<7, T>{static_cast<T>(0.65)});
        CHECK(split.phase_margin == doctest::Approx(base.phase_margin).epsilon(tol<T>()));
        CHECK(split.delay_margin == doctest::Approx(base.delay_margin).epsilon(tol<T>()));
    }

    TEST_CASE_TEMPLATE("AMIGO on a relay test's Ultimate checks a Require on the FOPDT through its point, and LoopShape there takes none", T, float, double) {
        constexpr T kTs = static_cast<T>(0.01);
        const auto  point = design::Ultimate{.Ku = T{4}, .Tu = T{2}, .K = T{1}};
        const auto  checked = design::pid(point, kTs, design::AMIGO{}, design::Require{.phase_margin = 45, .Ms = static_cast<T>(1.4)});
        REQUIRE(checked.success);
        const auto assumed = design::detail::fopdt_through_ultimate(point.K, point.Ku, point.Tu);
        REQUIRE(assumed.has_value());
        const auto held = design::loop_margins(design::detail::fopdt_lag(*assumed), design::pid(point, kTs, design::AMIGO{}), design::InputDelay<64, T>{assumed->L - (kTs / T{2})}); // the relay ran through the hold, which the margins sample
        REQUIRE(held.success);
        CHECK(checked.margins.phase_margin == doctest::Approx(held.phase_margin).epsilon(tol<T>()));
        CHECK(checked.margins.Ms == doctest::Approx(held.Ms).epsilon(tol<T>()));
        CHECK(checked.margins.Ms < static_cast<T>(1.4)); // AMIGO's constraint, Ms ≈ 1.4 at most
    }

    TEST_CASE("a lead, a lag, and a lead-lag on a plant are constexpr, at Ts and on a discrete plant, and loop_margins measures them there") {
        constexpr double              kTs = 1e-3;
        constexpr StateSpace          motor{.A = Matrix{{-5.0}}, .B = Matrix{{50.0}}, .C = Matrix{{1.0}}};
        constexpr StateSpace          held{.A = Matrix{{0.995}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}, .Ts = kTs};
        constexpr design::LeadSpec    lead{.phase_boost = 30.0, .crossover = 20.0};
        constexpr design::LagSpec     lag{.crossover = 20.0, .dc_gain_boost = 5.0};
        constexpr design::LeadLagSpec both{.phase_boost = 30.0, .crossover = 20.0, .dc_gain_boost = 5.0};
        constexpr design::Require     req{.phase_margin = 45};
        constexpr auto                crosses = [](const auto& m) { return m.success && damp::abs(m.gain_crossover - 20.0) < 1e-6; }; // rad/s, the spec's
        static_assert(crosses(design::loop_margins(motor, design::lead(motor, kTs, lead))) && crosses(design::loop_margins(held, design::lead(held, lead))));
        static_assert(crosses(design::loop_margins(motor, design::lag(motor, kTs, lag))) && crosses(design::loop_margins(held, design::lag(held, lag))));
        static_assert(crosses(design::loop_margins(motor, design::lead_lag(motor, kTs, both))) && crosses(design::loop_margins(held, design::lead_lag(held, both))));
        static_assert(design::lead(motor, kTs, lead, req).margins.phase_margin > 45.0);
    }

    TEST_CASE_TEMPLATE("Require on a lead, a lag, a lead-lag, and a Smith predictor: each the free function's margins on its plant", T, float, double) {
        constexpr T                  kTs = static_cast<T>(1e-3);
        const design::Require        req{.phase_margin = 30, .gain_margin_db = 6};
        const auto                   motor = TransferFunction<1, 3, T>{.num = {T{50}}, .den = {T{1}, T{5}, T{0}}};
        const auto                   motor_ss = *motor.to_state_space();
        const auto                   lead_spec = design::LeadSpec{.phase_boost = T{45}, .crossover = T{20}};
        const auto                   lead = design::lead(motor, kTs, lead_spec, req);
        const auto                   late = design::lead(motor, kTs, lead_spec, design::InputDelay<2, T>{static_cast<T>(1.5e-3)}, req);
        const auto                   lag = design::lag(motor, kTs, design::LagSpec{.crossover = T{5}, .dc_gain_boost = T{10}}, req);
        const auto                   both = design::lead_lag(motor, kTs, design::LeadLagSpec{.phase_boost = T{45}, .crossover = T{20}, .dc_gain_boost = T{10}}, req);
        const StateSpace<2, 1, 1, T> sampled = discretize(motor_ss, kTs).sys;
        const auto                   on_discrete = design::lead(sampled, lead_spec, req);
        REQUIRE(lead.success);
        REQUIRE(late.success);
        REQUIRE(lag.success);
        REQUIRE(both.success);
        REQUIRE(on_discrete.success);
        CHECK(lead.margins.phase_margin == design::loop_margins(motor_ss, design::lead(motor, kTs, lead_spec)).phase_margin);
        CHECK(late.margins.delay_margin == design::loop_margins(motor_ss, design::lead(motor, kTs, lead_spec, design::InputDelay<2, T>{static_cast<T>(1.5e-3)}), design::InputDelay<2, T>{static_cast<T>(1.5e-3)}).delay_margin);
        CHECK(late.margins.delay_margin < lead.margins.delay_margin);
        CHECK(lag.margins.phase_margin == design::loop_margins(motor_ss, design::lag(motor, kTs, design::LagSpec{.crossover = T{5}, .dc_gain_boost = T{10}})).phase_margin);
        CHECK(both.margins.Ms == design::loop_margins(motor_ss, design::lead_lag(motor, kTs, design::LeadLagSpec{.phase_boost = T{45}, .crossover = T{20}, .dc_gain_boost = T{10}})).Ms);
        CHECK(on_discrete.margins.phase_margin == design::loop_margins(sampled, design::lead(sampled, lead_spec)).phase_margin);
        CHECK(design::lead(motor, kTs, lead_spec, design::Require{.phase_margin = 89}).status == design::DesignStatus::margins_not_met);

        const auto model = design::FOPDT{.K = T{1}, .L = T{0}, .tau = T{5}};
        const auto delay = design::InputDelay<20, T>{T{2}};
        const auto smith = design::smith_predictor(model, static_cast<T>(0.1), delay, design::SIMC{.tau_c = T{2}}, design::ActuatorLimits{.lower = {T{0}}, .upper = {T{10}}}, req);
        const auto plain = design::smith_predictor(model, static_cast<T>(0.1), delay, design::SIMC{.tau_c = T{2}}, design::ActuatorLimits{.lower = {T{0}}, .upper = {T{10}}});
        REQUIRE(smith.success);
        CHECK(smith.margins.phase_margin == design::loop_margins(design::FOPDT{.K = model.K, .L = T{2}, .tau = model.tau}, plain).phase_margin);
        CHECK(smith.margins.phase_margin == doctest::Approx(design::loop_margins(design::detail::fopdt_lag(model), plain, delay).phase_margin).epsilon(tol<T>())); // the plant's delay in states
        CHECK(smith.pid.gains.Kp == plain.pid.gains.Kp);
    }

    TEST_CASE_TEMPLATE("the certificate's stability check agrees with the eigenvalues on random loops, stable and unstable, up to the unit circle", T, float, double) {
        std::mt19937 rng{576};
        const auto   agree = [&]<size_t N>(damp::integral_constant<size_t, N>, LoopForm form) {
            for (const double distance : {0.3, 1e-2, 1e-3, 1e-4, 1e-5}) {
                int wrong = 0;
                for (int k = 0; k < 100; ++k) {
                    const bool stable = k % 2 == 0;
                    const auto A = damp::as<T>(random_loop<N>(rng, form, stable ? 1.0 - distance : 1.0 + distance));
                    wrong += (stability::is_stable(StateSpace<N, 1, 1, T>{.A = A, .Ts = T{1}}) != stable) ? 1 : 0;
                }
                CAPTURE(N);
                CAPTURE(distance);
                CHECK(wrong == 0);
            }
        };
        for (const LoopForm form : {LoopForm::dense, LoopForm::slow, LoopForm::non_normal}) {
            agree(damp::integral_constant<size_t, 1>{}, form);
            agree(damp::integral_constant<size_t, 3>{}, form);
            agree(damp::integral_constant<size_t, 5>{}, form);
            agree(damp::integral_constant<size_t, 8>{}, form);
        }

        //! Three poles 0.02 apart beside z = 1, in companion form: an ill-conditioned basis of eigenvectors.
        for (const double last : {0.99, 1.01}) {
            const double p1 = 0.95;
            const double p2 = 0.97;
            const auto   A = damp::as<T>(Matrix{{p1 + p2 + last, -((p1 * p2) + (p1 * last) + (p2 * last)), p1 * p2 * last}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}});
            CHECK(stability::detail::poles_within(A, T{1}) == (last < 1.0));
        }

        //! On the circle is not inside it, but is inside one a little larger; a NaN is not stable, and no states are.
        const Matrix<2, 2, T> turning{{T{0}, T{1}}, {T{-1}, T{0}}};
        CHECK_FALSE(stability::detail::poles_within(Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{0.5}}}, T{1}));
        CHECK_FALSE(stability::detail::poles_within(turning, T{1}));
        CHECK(stability::detail::poles_within(turning, T{1} + (T{4} * std::numeric_limits<T>::epsilon())));
        CHECK(stability::detail::poles_within(Matrix<0, 0, T>{}, T{1}));
        static_assert(stability::detail::poles_within(Matrix<2, 2, T>{{T{0.5}, T{100}}, {T{0}, T{0.5}}}, T{1}));
    }

    TEST_CASE_TEMPLATE("a continuous model's stability check agrees with the eigenvalues on random models, stable and unstable, up to the axis, and on filters at any cutoff", T, float, double) {
        std::mt19937 rng{640};
        const auto   agree = [&]<size_t N>(damp::integral_constant<size_t, N>, LoopForm form) {
            for (const double distance : {0.3, 1e-2, 1e-3, 1e-4, 1e-5}) {
                int wrong = 0;
                for (int k = 0; k < 100; ++k) {
                    const bool stable = k % 2 == 0;
                    const auto M = random_loop<N>(rng, form, 1.0);
                    double     rightmost = -2.0;
                    for (const auto& v : mat::compute_eigenvalues(M).values) {
                        rightmost = std::max(rightmost, v.real());
                    }
                    const double shift = rightmost + (stable ? distance : -distance);
                    const auto   A = damp::as<T>(300.0 * (M - (shift * Matrix<N, N, double>::identity())));
                    wrong += (stability::is_stable(StateSpace<N, 1, 1, T>{.A = A}) != stable) ? 1 : 0;
                }
                CAPTURE(N);
                CAPTURE(distance);
                CHECK(wrong == 0);
            }
        };
        for (const LoopForm form : {LoopForm::dense, LoopForm::non_normal}) {
            agree(damp::integral_constant<size_t, 1>{}, form);
            agree(damp::integral_constant<size_t, 2>{}, form);
            agree(damp::integral_constant<size_t, 3>{}, form);
            agree(damp::integral_constant<size_t, 5>{}, form);
            agree(damp::integral_constant<size_t, 8>{}, form);
        }

        //! A Butterworth filter in companion form, its last coefficient the cutoff to the power 4: 1e-13 to 1e20.
        int refused = 0;
        for (double cutoff = 1e-4; cutoff < 2e4; cutoff *= 1.07) {
            const auto filter = design::lowpass<4, T>({.cutoff = static_cast<T>(cutoff)});
            REQUIRE(filter.success);
            refused += stability::is_stable(*filter.tf.to_state_space()) ? 0 : 1;
        }
        CHECK(refused == 0);

        //! On the axis is not left of it, but is left of a line a little to the right; a NaN is not stable, and no states are.
        const auto turn = [](T w) { return Matrix<4, 4, T>{{T{0}, w, T{0}, T{0}}, {-w, T{0}, T{0}, T{0}}, {T{0}, T{0}, T{-1}, T{0}}, {T{0}, T{0}, T{0}, T{-2}}}; };
        for (const T w : {T{1}, T{3}, static_cast<T>(0.01)}) {
            CHECK_FALSE(stability::detail::poles_left_of(turn(w), T{0}));
            CHECK(stability::detail::poles_left_of(turn(w), static_cast<T>(1e-5)));
            CHECK_FALSE(stability::detail::poles_left_of(Matrix<2, 2, T>{{T{0}, w}, {-w, T{0}}}, T{0}));
        }
        const Matrix<3, 3, T> integrators{{T{0}, T{1}, T{0}}, {T{0}, T{0}, T{1}}, {T{0}, T{0}, T{0}}};
        CHECK_FALSE(stability::detail::poles_left_of(integrators, T{0}));
        Matrix<3, 3, T> broken = T{-1} * Matrix<3, 3, T>::identity();
        CHECK(stability::detail::poles_left_of(broken, T{0}));
        broken(1, 1) = damp::test::runtime_nan<T>();
        CHECK_FALSE(stability::detail::poles_left_of(broken, T{0}));
        CHECK_FALSE(stability::detail::poles_left_of(Matrix<2, 2, T>(mat::block<2, 2>(broken, 0, 0)), T{0}));
        CHECK_FALSE(stability::detail::poles_within(Matrix<2, 2, T>(mat::block<2, 2>(broken, 0, 0)), T{2}));
        CHECK_FALSE(stability::detail::poles_left_of(Matrix<1, 1, T>(mat::block<1, 1>(broken, 1, 1)), T{0}));
        CHECK(stability::detail::poles_left_of(Matrix<0, 0, T>{}, T{0}));
        static_assert(stability::detail::poles_left_of(Matrix<3, 3, T>{{T{-1}, T{100}, T{0}}, {T{0}, T{-1}, T{100}}, {T{0}, T{0}, T{-1}}}, T{0}));

        //! Integrators alone, one of them not read: it is at rest, whatever the scale of the plant.
        const auto parked = design::detail::shown_modes(StateSpace<3, 1, 1, T>{.B = {{T{1}}, {T{1}}, {T{1}}}, .C = {{T{1}, T{0}, T{0}}}}, T{0});
        REQUIRE(parked.partial);
        CHECK(design::detail::hidden_rest<design::detail::TimeDomain::continuous>(parked));
    }

    TEST_CASE_TEMPLATE("the encirclement count of a loop with whole periods of delay agrees with the eigenvalues of its delay states, on random plants and laws, unstable ones too", T, float, double) {
        using Cplx = damp::complex<T>;
        std::mt19937                           rng{91};
        std::normal_distribution<double>       draw;
        std::uniform_real_distribution<double> angle{0.05, 2.5};
        const auto                             cplx = [](const auto& M) { return damp::as<Cplx>(damp::as<T>(M)); };
        int                                    compared = 0;
        int                                    wrong = 0;
        for (int k = 0; k < 1200; ++k) {
            const double         w = angle(rng);
            Matrix<2, 2, double> A{{0.9 * draw(rng), 0.9 * draw(rng)}, {0.9 * draw(rng), 0.9 * draw(rng)}};
            Matrix<2, 2, double> AK{{0.9 * draw(rng), 0.9 * draw(rng)}, {0.9 * draw(rng), 0.9 * draw(rng)}};
            if (k % 2 == 0) { // a law with a resonance on the unit circle, as design::pr's
                A = Matrix{{0.95 * std::cos(1.1 * w), -0.95 * std::sin(1.1 * w)}, {0.95 * std::sin(1.1 * w), 0.95 * std::cos(1.1 * w)}};
                AK = Matrix{{std::cos(w), -std::sin(w)}, {std::sin(w), std::cos(w)}};
            }
            const double               gain = std::exp((2.0 * draw(rng)) - 3.0);
            const Matrix<2, 1, double> B{{draw(rng)}, {draw(rng)}};
            const Matrix<1, 2, double> C{{draw(rng), draw(rng)}};
            const Matrix<2, 1, double> BK{{draw(rng)}, {draw(rng)}};
            const Matrix<1, 2, double> CK{{gain * draw(rng), gain * draw(rng)}};
            const Matrix<1, 1, double> DK{{gain * draw(rng)}};

            //! The same loop with its three periods of delay as states: [x; the law's; u(k−3), u(k−2), u(k−1)].
            Matrix<7, 7, double>       closed{};
            const Matrix<2, 2, double> read = BK * C;
            for (size_t i = 0; i < 2; ++i) {
                for (size_t j = 0; j < 2; ++j) {
                    closed(i, j) = A(i, j);
                    closed(2 + i, j) = read(i, j);
                    closed(2 + i, 2 + j) = AK(i, j);
                }
                closed(i, 4) = B(i, 0);
                closed(6, i) = DK(0, 0) * C(0, i);
                closed(6, 2 + i) = CK(0, i);
                closed(4 + i, 5 + i) = 1.0;
            }
            const double radius = spectral_radius(closed);
            if (std::abs(radius - 1.0) < 1e-4) {
                continue;
            }
            const design::detail::InputLoop<2, 1, 1, 2, T> loop{
                .A = damp::as<T>(A),
                .B = cplx(B),
                .S = cplx(C),
                .AK = damp::as<T>(AK),
                .BK = cplx(BK),
                .CK = cplx(CK),
                .DK = cplx(DK),
                .Ts = T{1},
                .whole = 3
            };
            const auto closes = design::detail::closes_stable(loop);
            if (closes) { // a grid point on the resonance itself, to rounding, leaves the loop uncounted
                ++compared;
                wrong += (*closes != (radius < 1.0)) ? 1 : 0;
            }
        }
        CHECK(wrong == 0);
        CHECK(compared > 1100);
    }

    TEST_CASE_TEMPLATE("a Smith predictor's delay in closed form gives the margins and the verdict of its delay in states, its own loop's poles counted", T, float, double) {
        std::mt19937 rng{646};
        const auto   draw = [&](double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); };
        const T      Ts = static_cast<T>(0.1);
        const double tol_margin = damp::is_same_v<T, float> ? 1e-3 : 1e-8;
        int          held = 0;
        int          lost = 0;
        for (int k = 0; k < 80; ++k) {
            const auto   model = design::FOPDT<T>{.K = static_cast<T>(draw(0.2, 3.0)), .L = T{0}, .tau = static_cast<T>(draw(0.2, 5.0))};
            const double theta = (k % 4 == 0) ? 0.04 : (k % 4 == 1 ? 0.5 : draw(0.0, 0.8)); // under a period, whole periods, and between
            const double kp = std::pow(10.0, draw(-0.7, 2.0)) / static_cast<double>(model.K);
            const auto   gains = design::Parallel<T>{.Kp = static_cast<T>(kp), .Ki = static_cast<T>(k % 5 == 0 ? 0.0 : kp / draw(0.3, 5.0)), .Kd = static_cast<T>(k % 3 == 0 ? 0.05 * kp : 0.0)};
            const auto   delay = design::InputDelay<8, T>{static_cast<T>(theta)};
            const auto   res = design::smith_predictor(model, Ts, delay, gains);
            REQUIRE(res.success);
            const auto filter = design::MeasurementFilter{design::lowpass<1, T>({.cutoff = static_cast<T>(draw(1.0, 4.0))}, Ts)};
            const auto off = design::FOPDT<T>{.K = model.K * static_cast<T>(draw(0.7, 1.4)), .L = static_cast<T>(theta * draw(0.6, 1.6)), .tau = model.tau * static_cast<T>(draw(0.7, 1.4))};

            const auto states = DelayInStates<decltype(res)>{.smith = res};
            const auto same = [&](const auto& closed_form, const auto& in_states) {
                CAPTURE(k);
                CHECK(closed_form.status == in_states.status);
                (in_states.success ? held : lost) += 1;
                if (!in_states.success || !closed_form.success) {
                    return;
                }
                CHECK(closed_form.phase_margin == doctest::Approx(in_states.phase_margin).epsilon(tol_margin));
                CHECK(closed_form.gain_margin_db == doctest::Approx(in_states.gain_margin_db).epsilon(tol_margin));
                CHECK(closed_form.delay_margin == doctest::Approx(in_states.delay_margin).epsilon(tol_margin));
                CHECK(closed_form.Ms == doctest::Approx(in_states.Ms).epsilon(tol_margin));
                CHECK(closed_form.disk_margin == doctest::Approx(in_states.disk_margin).epsilon(tol_margin));
                CHECK(closed_form.bandwidth == doctest::Approx(in_states.bandwidth).epsilon(tol_margin));
            };
            const auto lag = design::detail::fopdt_lag(model);
            same(design::smith_predictor(model, Ts, delay, gains, design::Require{}).margins, design::loop_margins(lag, states, delay));
            same(design::loop_margins(lag, res, delay), design::loop_margins(lag, states, delay));
            same(design::loop_margins(lag, res, delay, filter), design::loop_margins(lag, states, delay, filter));
            same(design::loop_margins(off, res), design::loop_margins(design::detail::fopdt_lag(off), states, design::InputDelay<16, T>{off.L})); // another delay than the predictor's
            same(design::loop_margins(off, res, filter), design::loop_margins(design::detail::fopdt_lag(off), states, design::InputDelay<16, T>{off.L}, filter));
        }
        CHECK(held > 100);
        CHECK(lost > 60);
    }

    TEST_CASE_TEMPLATE("a PI on a sampled first-order lag loses its loop at z = −1: the gain margin says at what gain, and a Require refuses it", T, float, double) {
        //! K/(s + 1) at 10 Hz with a PI of Ti = 3.3 s: the root locus leaves the circle at −1, where det(−I − A_cl) = 0 gives the gain.
        constexpr T  kTs = static_cast<T>(0.1);
        const auto   model = design::FOPDT<T>{.K = T{1}, .L = T{0}, .tau = T{1}};
        const double a = std::exp(-0.1);
        for (const double kp : {0.5, 2.0, 8.0, 18.0}) {
            CAPTURE(kp);
            const auto   gains = design::Parallel<T>{.Kp = static_cast<T>(kp), .Ki = static_cast<T>(0.3 * kp)};
            const double at_minus_one = (1.0 - a) / (1.0 + a) * kp * (1.0 + (0.5 * 0.03)); // −L(−1): the PI there is Kp + Ki·Ts/2
            const double critical = db(1.0 / at_minus_one);
            const auto   m = design::loop_margins(model, design::pid(gains, kTs));
            REQUIRE(m.success);
            CHECK(static_cast<double>(m.gain_margin_db) == doctest::Approx(critical).epsilon(tol<T>()));
            CHECK(static_cast<double>(m.phase_crossover) == doctest::Approx(std::numbers::pi / 0.1));
            if (kp >= 8.0) { // the curve is closest to −1 at z = −1 too, where |S| = 1/(1 + L) and |S − 1/2| = (1 − L)/(2(1 + L))
                CHECK(static_cast<double>(m.Ms) == doctest::Approx(1.0 / (1.0 - at_minus_one)).epsilon(tol<T>()));
                CHECK(static_cast<double>(m.Ms_omega) == doctest::Approx(std::numbers::pi / 0.1).epsilon(1e-3));
                CHECK(static_cast<double>(m.disk_margin) == doctest::Approx(2.0 * (1.0 - at_minus_one) / (1.0 + at_minus_one)).epsilon(tol<T>()));
            }

            //! A plant with that much more gain, less 0.1 dB and plus it.
            const auto scaled = [&](double change) { return design::FOPDT<T>{.K = static_cast<T>(std::pow(10.0, change / 20.0)), .L = T{0}, .tau = T{1}}; };
            CHECK(design::loop_margins(scaled(critical - 0.1), design::pid(gains, kTs)).success);
            CHECK(design::loop_margins(scaled(critical + 0.1), design::pid(gains, kTs)).status == design::DesignStatus::not_stabilizable);
        }
        const auto fast = [&](double gain_margin) { return design::pid(model, kTs, design::SIMC<T>{.tau_c = static_cast<T>(0.1)}, design::Require{.gain_margin_db = gain_margin}); };
        const T    has = fast(0.0).margins.gain_margin_db;
        REQUIRE(has > T{1});
        REQUIRE(has < T{40});
        CHECK(fast(static_cast<double>(has) - 0.1).success);
        CHECK(fast(static_cast<double>(has) + 0.1).status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE_TEMPLATE("the gain margins are the gains at which a closed-loop pole reaches the unit circle, at −1 too, on random loops of every kind", T, float, double) {
        std::mt19937 rng{656};
        const auto   draw = [&](double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); };
        const auto   log_draw = [&](double lo, double hi) { return static_cast<T>(std::pow(10.0, draw(lo, hi))); };
        const T      Ts = static_cast<T>(0.1);
        const auto   closed = [&](const auto& plant, const auto& res, const auto& delay) { // a SISO law's, by the eigenvalues
            const auto sampled = design::detail::plant_at_inner_period(plant, Ts, delay);
            REQUIRE(sampled.status == design::DesignStatus::ok);
            return critical_gains<1>(sampled.law, sampled.law.C, res.to_state_space());
        };
        int pid_loops = 0;
        int part_period_loops = 0; // a PID's, its dead time not whole periods: L(−1) is real there too
        int smith_loops = 0;
        int lead_loops = 0;
        int lqr_loops = 0;
        for (int k = 0; k < 60; ++k) {
            CAPTURE(k);
            const auto   model = design::FOPDT<T>{.K = log_draw(-0.5, 0.5), .L = T{0}, .tau = log_draw(-0.7, 0.7)};
            const auto   lag = design::detail::fopdt_lag(model);
            const double theta = (k % 4 == 0) ? 0.0 : (k % 4 == 1 ? 0.2 : (k % 4 == 2 ? draw(0.0, 0.1) : draw(0.1, 0.3))); // none, whole periods, under one, and between
            const auto   delay = design::InputDelay<3, T>{static_cast<T>(theta)};
            const auto   late = design::FOPDT<T>{.K = model.K, .L = static_cast<T>(theta), .tau = model.tau};
            const T      kp = log_draw(-1.0, 1.3) / model.K;
            const auto   gains = design::Parallel<T>{.Kp = kp, .Ki = kp / static_cast<T>(draw(0.3, 5.0)), .Kd = k % 3 == 0 ? static_cast<T>(0.05) * kp : T{0}};

            const auto pid = design::pid(gains, Ts);
            if (const auto m = design::loop_margins(late, pid); m.success) {
                const auto critical = closed(lag, pid, delay);
                check_gain_margins(m, critical, Ts, k % 4 < 2 ? pid_loops : part_period_loops);
                int again = 0;
                check_gain_margins(design::loop_margins(lag, pid, delay), critical, Ts, again); // its delay in states
            }
            const auto smith = design::smith_predictor(model, Ts, delay, gains);
            if (const auto m = design::loop_margins(late, smith); m.success) {
                check_gain_margins(m, closed(lag, smith, delay), Ts, smith_loops);
            }
            const StateSpace<2, 1, 1, T> motor{.A = {{T{0}, T{1}}, {T{0}, -log_draw(-0.5, 1.0)}}, .B = {{T{0}}, {log_draw(-0.5, 1.0)}}, .C = {{T{1}, T{0}}}};
            const auto                   lead = design::lead(motor, Ts, design::LeadSpec{.phase_boost = static_cast<T>(draw(23.0, 57.0)), .crossover = log_draw(-0.3, 1.0)});
            if (const auto m = design::loop_margins(motor, lead); m.success) {
                check_gain_margins(m, closed(motor, lead, design::InputDelay<1, T>{}), Ts, lead_loops);
            }
            const auto lqr = design::state_feedback(motor, Ts, design::LQRCost{.Q = Matrix<2, 2, T>{{log_draw(-1.0, 3.0), T{0}}, {T{0}, log_draw(-2.0, 1.0)}}, .R = Matrix<1, 1, T>{{T{1}}}});
            REQUIRE(lqr.success);
            const auto sampled = design::detail::plant_at_inner_period(motor, Ts);
            check_gain_margins(design::loop_margins(motor, lqr), critical_gains<design::detail::InnerLaw<decltype(lqr)>::references>(sampled.law, Matrix<2, 2, T>::identity(), lqr.to_state_space()), Ts, lqr_loops);
        }
        CHECK(std::min({pid_loops, part_period_loops, smith_loops, lqr_loops}) > 3);
        CHECK(lead_loops == 0); // a lead's loops here turn past −180° below π/Ts
    }

    TEST_CASE_TEMPLATE("a sampled law with two inputs: each channel's gain margins are its critical gains with the other closed, at −1 too", T, float, double) {
        std::mt19937 rng{657};
        const auto   draw = [&](double lo, double hi) { return static_cast<T>(std::uniform_real_distribution<double>(lo, hi)(rng)); };
        const T      Ts = static_cast<T>(0.2);
        int          lost = 0;
        for (int k = 0; k < 20; ++k) {
            CAPTURE(k);
            const StateSpace<3, 2, 1, T> plant{
                .A = Matrix<3, 3, T>{{draw(-2, 0), draw(-1, 1), T{0}}, {draw(-1, 1), draw(-2, 0), draw(-1, 1)}, {T{0}, draw(-1, 1), draw(-2, 0)}},
                .B = Matrix<3, 2, T>{{T{1}, draw(-0.5, 0.5)}, {draw(-0.5, 0.5), T{1}}, {draw(-1, 1), draw(-1, 1)}},
                .C = Matrix<1, 3, T>{{T{1}, T{0}, T{0}}},
            };
            const auto lqr = design::state_feedback(plant, Ts, design::LQRCost<3, 2, T>{.Q = Matrix<3, 3, T>::identity() * draw(1, 100), .R = Matrix<2, 2, T>::identity()});
            REQUIRE(lqr.success);
            const auto m = design::loop_margins(plant, lqr);
            REQUIRE(m.success);
            const auto sampled = design::detail::plant_at_inner_period(plant, Ts);
            for (size_t i = 0; i < 2; ++i) {
                CAPTURE(i);
                check_gain_margins(m.channel[i], critical_gains<design::detail::InnerLaw<decltype(lqr)>::references>(sampled.law, Matrix<3, 3, T>::identity(), lqr.to_state_space(), i), Ts, lost);
            }
        }
        CHECK(lost > 5);
    }

    TEST_CASE_TEMPLATE("a PR law on an FOPDT with dead time is held where its delay in states is: its resonance on the unit circle is no encirclement", T, float, double) {
        constexpr T kTs = static_cast<T>(1e-4);
        const auto  model = design::FOPDT{.K = T{1}, .L = static_cast<T>(3e-4), .tau = static_cast<T>(0.01)};
        const auto  lag = design::detail::fopdt_lag(model);
        const auto  delay = design::InputDelay<3, T>{model.L};
        for (const T kp : {T{1}, T{5}, T{10}, T{200}}) {
            const auto res = design::pr({.Kp = kp, .Ki = T{100} * kp, .frequency = T{160}, .bandwidth = T{0}}, kTs);
            REQUIRE(res.success);
            const auto counted = design::loop_margins(model, res);
            const auto states = design::loop_margins(lag, res, delay);
            CAPTURE(kp);
            CHECK(counted.status == states.status);
            CHECK(counted.success == (kp == T{5} || kp == T{10})); // at 1 the resonance's phase loses the loop, at 200 the dead time's
        }
    }
}

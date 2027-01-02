// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

/** A PLL at @p f_nom with the phase loop of Kp = 10, Ki = 100 (the PLLs' gains before design::pll): ω_n = √(200π), ζ = √(π/2). */
template<typename T>
constexpr design::PLLSpec<T> loop_spec(T f_nom) {
    return {.frequency = f_nom, .omega_n = static_cast<T>(25.066282746310005), .damping_ratio = static_cast<T>(1.2533141373155001)};
}

/** Its design on the input @p Input, the loop filter at a 10 kHz rate. */
template<template<typename> class Input = design::ThreePhase, typename T>
constexpr design::PLLResult<T, Input> loop_at(T f_nom) {
    return design::pll(loop_spec(f_nom), static_cast<T>(1e-4), Input<T>{});
}

} // namespace


namespace {

// Build a balanced three-phase set at the given amplitude/phase and Clarke it.
AlphaBeta<float> grid_ab(float amp, float wt) {
    const float            tp = 2.0f * std::numbers::pi_v<float> / 3.0f;
    const ColVec<3, float> abc = {amp * std::cos(wt), amp * std::cos(wt - tp), amp * std::cos(wt + tp)};
    return clarke_transform(abc);
}

} // namespace


TEST_SUITE("Single-Phase PLL") {
    TEST_CASE("Constructor initializes limits and outputs") {
        constexpr float Fnom = 50.0f;

        constexpr SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)};

        // Loop-filter output (frequency offset about nominal) is clamped to ±50%.
        static_assert(pll.loop_filter().actuator_limits().upper[0] == Fnom * 0.5f);
        static_assert(pll.loop_filter().actuator_limits().lower[0] == -Fnom * 0.5f);
        static_assert(pll.frequency() == Fnom);
        static_assert(pll.phase() == TurnPhase<float>{});

        CHECK(pll.loop_filter().gains().Kp == doctest::Approx(10.0f).epsilon(0.01)); // as Ts → 0
        CHECK(pll.loop_filter().gains().Ki == doctest::Approx(100.0f).epsilon(0.01));
        CHECK(pll.loop_filter().gains().tracking_time == doctest::Approx(10.0f / 100.0f).epsilon(0.01)); // T_t = T_i = Kp/Ki anti-windup
        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase().turns() == 0.0f);
    }

    TEST_CASE("Step keeps estimates finite and within configured bounds") {
        constexpr float Fnom = 50.0f;
        constexpr float Ts = 0.0001f;

        SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)};
        const float           two_pi = 2.0f * std::numbers::pi_v<float>;

        for (int i = 0; i < 5000; ++i) {
            const float t = static_cast<float>(i) * Ts;
            const float input = std::sin(two_pi * Fnom * t);
            pll.step(input, Ts);
        }

        CHECK(damp::isfinite(pll.frequency()));
        CHECK(damp::isfinite(pll.phase().to_radians()));
        CHECK(pll.frequency() <= Fnom * 1.5f);                                  // nominal + max offset
        CHECK(pll.frequency() >= Fnom * 0.5f);                                  // nominal − max offset
        CHECK(std::abs(pll.phase().to_radians()) <= std::numbers::pi_v<float>); // in [−π, π]
        CHECK(pll.frequency() == doctest::Approx(Fnom).epsilon(0.25f));
    }

    TEST_CASE("Tracks an off-nominal tone in the correct direction") {
        // Regression guard for the SOGI-mixer phase-detector sign: a faster input
        // must drive the estimate UP toward it, not down to the lower frequency
        // rail (the bug the +input·quadrature sign produced).
        constexpr float Fnom = 50.0f;
        constexpr float Fin = 55.0f; // above nominal
        constexpr float Ts = 0.001f;
        const float     two_pi = 2.0f * std::numbers::pi_v<float>;

        SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)};

        float phase = 0.0f;
        for (int i = 0; i < 30000; ++i) {
            phase += two_pi * Fin * Ts;
            pll.step(std::sin(phase), Ts);
        }

        CHECK(pll.frequency() > Fnom + 1.0f); // moved toward the input, not the rail
        CHECK(pll.frequency() == doctest::Approx(Fin).epsilon(0.1f));
    }

    TEST_CASE("Integrator leak defaults to zero (pure integrator)") {
        constexpr float Fnom = 50.0f;

        constexpr SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)};
        static_assert(pll.input().integrator_leak == 0.0f);
    }

    TEST_CASE("Integrator leak bleeds a parked offset back toward zero") {
        constexpr float Fnom = 50.0f;
        constexpr float Fin = 55.0f; // off-nominal drive
        constexpr float Ts = 0.001f;
        const float     two_pi = 2.0f * std::numbers::pi_v<float>;

        SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)}; // gentle default gains (stable for 1-phase)

        // Phase 1 (no leak): an off-nominal tone drives the estimator away from
        // nominal, parking a frequency offset in the integrator.
        float phase = 0.0f;
        for (int i = 0; i < 15000; ++i) {
            phase += two_pi * Fin * Ts;
            pll.step(std::sin(phase), Ts);
        }
        const float freq_charged = pll.frequency();
        CHECK(freq_charged > Fnom + 0.5f); // offset parked, and in the correct direction

        // Phase 2: enable the leak and remove excitation. phase_error → 0, so the
        // only dynamics are the leak, which pulls the estimate back to nominal.
        REQUIRE(pll.set_gains(design::pll(loop_spec(Fnom), 1e-4f, design::SinglePhase{.integrator_leak = 50.0f}))); // [1/s] → time constant 20 ms
        for (int i = 0; i < 15000; ++i) {
            pll.step(0.0f, Ts);
        }
        const float freq_bled = pll.frequency();

        CHECK(damp::abs(freq_bled - Fnom) < damp::abs(freq_charged - Fnom));
        CHECK(freq_bled == doctest::Approx(Fnom).epsilon(0.05f));
    }

    TEST_CASE("An amplitude whose square is subnormal is no signal, whether or not the CPU flushes subnormals") {
        // Constant evaluation keeps subnormals, unlike this runner: linking with -ffast-math
        // flushes them on x86, which hides the leak test above failing on a CPU that does not.
        // The floor is on |v|² = d² + q²: √min = 2⁻⁶³ in float is the smallest amplitude read.
        constexpr float smallest = std::numeric_limits<float>::min();
        constexpr float floor = 0x1p-63f;
        static_assert(floor * floor == smallest);
        constexpr float subnormal = detail::normalized_phase_error(DirectQuadrature<float>{smallest / 4.0f, smallest / 4.0f});
        constexpr float below = detail::normalized_phase_error(DirectQuadrature<float>{0.0f, floor / 2.0f});
        constexpr float normal = detail::normalized_phase_error(DirectQuadrature<float>{0.0f, floor});
        constexpr float halfway = detail::normalized_phase_error(DirectQuadrature<float>{floor, floor});

        CHECK(subnormal == 0.0f);
        CHECK(below == 0.0f);
        CHECK(normal == 1.0f);
        CHECK(halfway == doctest::Approx(std::sqrt(0.5f)));
    }

    TEST_CASE("Reset restores nominal frequency and zero phase") {
        constexpr float Fnom = 60.0f;
        constexpr float Ts = 0.0001f;

        SinglePhasePLL<float> pll{loop_at<design::SinglePhase>(Fnom)};

        // Drive the estimator away from initial state.
        for (int i = 0; i < 1000; ++i) {
            pll.step(0.5f, Ts);
        }

        pll.reset();

        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase() == TurnPhase<float>{});
    }

    TEST_CASE("SinglePhasePLL locks phase, not just frequency") {
        const double Ts = 1e-4;
        for (const double ph0 : {0.0, 1.5, -2.5}) {
            SinglePhasePLL<double> pll{loop_at<design::SinglePhase>(50.0)};
            double                 th = 0.0;
            for (int k = 0; k < 20000; ++k) {
                th = 2.0 * pi * 50.0 * k * Ts + ph0;
                pll.step(std::cos(th), Ts);
            }
            CHECK(std::cos(pll.phase().to_radians() - th) > 0.99);
            CHECK(pll.frequency() == doctest::Approx(50.0).epsilon(1e-3));
        }
    }
}

TEST_SUITE("Three-Phase PLL") {
    TEST_CASE("Default gains lock at any input amplitude (normalized phase detector)") {
        //! At a 325 V peak the raw q-axis error drove all three PLLs onto the ±50 % frequency rail.
        constexpr float Ts = 1e-4f;
        const float     two_pi = 2.0f * std::numbers::pi_v<float>;
        const float     tp = two_pi / 3.0f;
        for (const float A : {1.0f, 325.0f}) {
            ThreePhasePLL<float>  three{loop_at(50.0f)};
            DSOGIPLL<float>       dsogi{loop_at<design::PositiveSequence>(50.0f)};
            SinglePhasePLL<float> single{loop_at<design::SinglePhase>(50.0f)};
            float                 wt = 0.0f;
            for (int i = 0; i < 20000; ++i) {
                const ColVec<3, float> abc = {A * std::cos(wt), A * std::cos(wt - tp), A * std::cos(wt + tp)};
                three.step(abc, Ts);
                dsogi.step(clarke_transform(abc), Ts);
                single.step(abc(0), Ts);
                wt += two_pi * 50.0f * Ts;
                if (wt > two_pi) {
                    wt -= two_pi;
                }
            }
            CHECK(three.frequency() == doctest::Approx(50.0f).epsilon(5e-3f));
            CHECK(dsogi.frequency() == doctest::Approx(50.0f).epsilon(5e-3f));
            CHECK(single.frequency() == doctest::Approx(50.0f).epsilon(5e-3f));
            CHECK(std::cos(three.phase().to_radians() - wt) > 0.99f);
        }
    }

    TEST_CASE("Locks frequency and phase on a balanced set") {
        constexpr float Fnom = 50.0f;
        constexpr float Ts = 0.0001f;
        constexpr float two_pi = 2.0f * std::numbers::pi_v<float>;
        constexpr float Fin = 55.0f; // off-nominal, within ±50% lock range

        ThreePhasePLL<float> pll{loop_at(Fnom)};
        // A faster loop, Kp = 40 and Ki = 1000 (the defaults are too slow to pull 5 Hz): ω_n = √(2000π), ζ = √(0.8π).
        REQUIRE(pll.set_gains({.frequency = Fnom, .omega_n = 79.26654595212022f, .damping_ratio = 1.5853309190424044f}));
        CHECK(pll.loop_filter().gains().Kp == doctest::Approx(40.0f).epsilon(0.02)); // as Ts → 0
        CHECK(pll.loop_filter().gains().Ki == doctest::Approx(1000.0f).epsilon(0.02));

        float phase = 0.7f; // arbitrary input phase offset
        for (int i = 0; i < 20000; ++i) {
            phase += two_pi * Fin * Ts;
            const ColVec<3, float> abc = {
                std::cos(phase),
                std::cos(phase - (two_pi / 3.0f)),
                std::cos(phase + (two_pi / 3.0f)),
            };
            pll.step(abc, Ts);
        }

        CHECK(pll.frequency() == doctest::Approx(Fin).epsilon(0.01f));

        // Phase estimate tracks the input phase (compare on the circle so the
        // cos residual is wrap-invariant (phase may sit in [0, 2π)).
        CHECK(std::cos(pll.phase().to_radians() - phase) == doctest::Approx(1.0f).epsilon(0.02f));
    }

    TEST_CASE("Reset restores nominal frequency and zero phase") {
        constexpr float Fnom = 60.0f;
        constexpr float Ts = 0.0001f;

        ThreePhasePLL<float> pll{loop_at(Fnom)};
        pll.step({1.0f, -0.5f, -0.5f}, Ts);
        pll.reset();

        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase() == TurnPhase<float>{});
    }
}

TEST_SUITE("DSOGI-PLL") {

    TEST_CASE("Instantaneous sequence calculator: balanced input is pure positive") {
        // v = (1, 0); its 90° lag qv = (0, -1) for a positive-sequence rotation.
        const AlphaBeta<float> v = {1.0f, 0.0f};
        const AlphaBeta<float> qv = {0.0f, -1.0f};

        const auto pos = positive_sequence_ab(v, qv);
        const auto neg = negative_sequence_ab(v, qv);

        CHECK(pos.alpha == doctest::Approx(1.0f));
        CHECK(pos.beta == doctest::Approx(0.0f));
        CHECK(neg.abs() == doctest::Approx(0.0f).epsilon(1e-6f));
    }

    TEST_CASE("Locks frequency and phase on a balanced 50 Hz grid") {
        const float f0 = 50.0f;
        const float Ts = 1.0f / 10000.0f; // 10 kHz
        const float w = 2.0f * std::numbers::pi_v<float> * f0;

        DSOGIPLL<float> pll{loop_at<design::PositiveSequence>(f0)};

        // Run for ~0.5 s to settle.
        float wt = 0.0f;
        for (int i = 0; i < 5000; ++i) {
            pll.step(grid_ab(1.0f, wt), Ts);
            wt += w * Ts;
        }

        CHECK(pll.frequency() == doctest::Approx(f0).epsilon(0.01f));
        // At lock the positive-sequence dq aligns: d → amplitude, q → 0.
        CHECK(pll.positive_dq().d == doctest::Approx(1.0f).epsilon(0.02f));
        CHECK(pll.positive_dq().q == doctest::Approx(0.0f).epsilon(0.02f));
        // Balanced input ⇒ negligible negative sequence.
        CHECK(pll.negative_sequence().abs() == doctest::Approx(0.0f).epsilon(0.02f));
    }

    TEST_CASE("Extracts positive sequence from an unbalanced grid") {
        const float f0 = 50.0f;
        const float Ts = 1.0f / 10000.0f;
        const float w = 2.0f * std::numbers::pi_v<float> * f0;

        DSOGIPLL<float> pll{loop_at<design::PositiveSequence>(f0)};

        // Unbalanced: inject a negative-sequence component by scaling one phase.
        const float tp = 2.0f * std::numbers::pi_v<float> / 3.0f;
        float       wt = 0.0f;
        for (int i = 0; i < 6000; ++i) {
            const ColVec<3, float> abc = {std::cos(wt), 0.6f * std::cos(wt - tp), std::cos(wt + tp)};
            pll.step(clarke_transform(abc), Ts);
            wt += w * Ts;
        }

        // Still locks to the line frequency despite unbalance.
        CHECK(pll.frequency() == doctest::Approx(f0).epsilon(0.02f));
        // Negative sequence is non-trivial (unbalance is detected).
        CHECK(pll.negative_sequence().abs() > 0.05f);
    }

} // TEST_SUITE

TEST_SUITE("A PLL's phase") {
    /**
     * @brief Locks @p pll to a 50.5 Hz input 0.4 rad off its start, then checks over a few samples that a
     *        step returns its sample's phase, which phase() reads again, and that phase_after(Ts) is the
     *        phase the next step starts from
     *
     * The tolerance, 3e-3 rad, is a tenth of the period's turn 2π·50.5·Ts = 0.032 rad, by which the phase of
     * the next sample, what step returned before #552, is off.
     */
    template<typename T, typename PLL, typename Sample>
    void returns_its_samples_phase(PLL & pll, const Sample& sample) {
        constexpr double kTs = 1e-4;
        const auto       angle = [](int k) { return (2.0 * pi * 50.5 * kTs * k) + 0.4; };
        for (int k = 0; k < 10000; ++k) {
            static_cast<void>(pll.step(sample(angle(k))));
        }
        for (int k = 10000; k < 10010; ++k) {
            const TurnPhase<T> predicted = pll.phase_after(pll.sample_time());
            const TurnPhase<T> theta = pll.step(sample(angle(k)));
            CHECK(theta == predicted);   // the step advanced θ̂ as phase_after said, then corrected f̂ alone
            CHECK(theta == pll.phase()); // phase() is the sample's own
            CHECK(std::abs(std::remainder(static_cast<double>(theta.to_radians()) - angle(k), 2.0 * pi)) < 3e-3);
            CHECK(std::abs(std::remainder(static_cast<double>(pll.phase_after(static_cast<T>(kTs)).to_radians()) - angle(k + 1), 2.0 * pi)) < 3e-3);
        }
    }

    TEST_CASE_TEMPLATE("each PLL's step returns its sample's phase, phase() reads it again, and phase_after(Ts) is the next one's", T, float, double) {
        const auto phases = [](double angle) {
            return ColVec{static_cast<T>(std::cos(angle)), static_cast<T>(std::cos(angle - (2.0 * pi / 3.0))), static_cast<T>(std::cos(angle + (2.0 * pi / 3.0)))};
        };
        ThreePhasePLL<T> three{loop_at(T{50})};
        returns_its_samples_phase<T>(three, phases);
        SinglePhasePLL<T> single{loop_at<design::SinglePhase>(T{50})};
        returns_its_samples_phase<T>(single, [](double angle) { return static_cast<T>(std::cos(angle)); });
        DSOGIPLL<T> dsogi{loop_at<design::PositiveSequence>(T{50})};
        returns_its_samples_phase<T>(dsogi, [&](double angle) { return clarke_transform(phases(angle)); });
        // A step over a measured period advances θ̂ over it, from the last sample to this one
        ThreePhasePLL<T>   measured{loop_at(T{50})};
        const TurnPhase<T> start = measured.phase_after(static_cast<T>(3e-4));
        CHECK(measured.step(phases(0.0), static_cast<T>(3e-4)) == start);
    }
}

TEST_SUITE("design::pll") {
    TEST_CASE_TEMPLATE("the phase loop's poles are ω_n and ζ's at z = e^(s·Ts), its tracking time Kp/Ki, ±f/2 on the offset", T, float, double) {
        const T    f_nom = T{60};
        const auto res = design::pll({.frequency = f_nom, .omega_n = T{100}, .damping_ratio = static_cast<T>(0.707)}, static_cast<T>(1e-4));
        REQUIRE(res.success);
        const T two_pi = T{2} * std::numbers::pi_v<T>;
        // The phase error's polynomial, z² − (2 − P − Q) z + (1 − P), P = 2π Kp Ts and Q = 2π Ki Ts²
        for (const T wn : {T{100}, T{3000}, T{12000}}) {
            const auto                 fast = design::pll({.frequency = f_nom, .omega_n = wn, .damping_ratio = static_cast<T>(0.707)}, static_cast<T>(1e-4));
            const double               P = static_cast<double>(two_pi * fast.loop_filter.gains.Kp) * 1e-4;
            const double               Q = static_cast<double>(two_pi * fast.loop_filter.gains.Ki) * 1e-8;
            const std::complex<double> z = std::exp(static_cast<double>(wn) * 1e-4 * std::complex<double>{-0.707, std::sqrt(1.0 - (0.707 * 0.707))});
            REQUIRE(fast.success);
            CHECK(P == doctest::Approx(1.0 - std::norm(z)).epsilon(1e-6));
            CHECK(Q == doctest::Approx(std::norm(1.0 - z)).epsilon(1e-6));
        }
        CHECK(damp::test::within_ulps(res.loop_filter.gains.tracking_time, res.loop_filter.gains.Kp / res.loop_filter.gains.Ki));
        CHECK(res.loop_filter.limits.actuator.upper(0) == T{30});
        CHECK(res.loop_filter.limits.actuator.lower(0) == T{-30});
        CHECK(res.limits.lower == T{30});
        CHECK(res.limits.upper == T{90});

        ThreePhasePLL<T> pll{res};
        CHECK(pll.valid());
        CHECK(pll.gains().frequency == f_nom);
        CHECK(pll.gains().omega_n == T{100});
        CHECK(pll.loop_filter().gains().Kp == res.loop_filter.gains.Kp);

        // Each runtime takes the design of its own input alone: another's settings would be dropped.
        static_assert(std::is_constructible_v<SinglePhasePLL<T>, design::PLLResult<double, design::SinglePhase>>);
        static_assert(!std::is_constructible_v<SinglePhasePLL<T>, design::PLLResult<T, design::PositiveSequence>>);
        static_assert(!std::is_constructible_v<SinglePhasePLL<T>, design::PLLResult<double>>);
        static_assert(std::is_constructible_v<DSOGIPLL<T>, design::PLLResult<double, design::PositiveSequence>>);
        static_assert(!std::is_constructible_v<DSOGIPLL<T>, design::PLLResult<T, design::SinglePhase>>);
        static_assert(!std::is_constructible_v<ThreePhasePLL<T>, design::PLLResult<T, design::PositiveSequence>>);
    }

    TEST_CASE("a FrequencyLimits among the options bounds the frequency in Hz") {
        const auto res = design::pll(loop_spec(50.0), 1e-4, design::FrequencyLimits{.lower = 48.0, .upper = 53.0});
        REQUIRE(res.success);
        CHECK(res.loop_filter.limits.actuator.lower(0) == -2.0);
        CHECK(res.loop_filter.limits.actuator.upper(0) == 3.0);
        // A 52 Hz input locks inside the box; a 60 Hz one never takes the offset past it.
        for (const double f_in : {52.0, 60.0}) {
            ThreePhasePLL<double> pll{res};
            double                wt = 0.0;
            double                f_min = 50.0;
            double                f_max = 50.0;
            for (int k = 0; k < 20000; ++k) {
                wt += 2.0 * pi * f_in * 1e-4;
                pll.step({std::cos(wt), std::cos(wt - (2.0 * pi / 3.0)), std::cos(wt + (2.0 * pi / 3.0))}, 1e-4);
                f_min = std::min(f_min, pll.frequency());
                f_max = std::max(f_max, pll.frequency());
            }
            CHECK(f_min >= 48.0 - 1e-12);
            CHECK(f_max <= 53.0 + 1e-12);
            if (f_in == 52.0) {
                CHECK(pll.frequency() == doctest::Approx(52.0).epsilon(1e-6));
            }
        }
    }

    TEST_CASE("design::pll refuses what does not run, and a PLL of a failed design is inert") {
        CHECK(design::pll(loop_spec(50.0), 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::pll(loop_spec(0.0), 1e-4).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll({.frequency = 50.0, .omega_n = -1.0}, 1e-4).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll({.frequency = 50.0, .omega_n = 25.0, .damping_ratio = 0.0}, 1e-4).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll(loop_spec(50.0), 1e-4, design::FrequencyLimits{.lower = 55.0, .upper = 45.0}).status == design::DesignStatus::invalid_parameter);
        // A pair that oscillates at or above Nyquist is no sampled loop's
        CHECK(design::pll({.frequency = 50.0, .omega_n = 34000.0, .damping_ratio = 0.1}, 1e-4).status == design::DesignStatus::invalid_parameter);
        ThreePhasePLL<double> running{design::pll(loop_spec(50.0), 1e-4)};
        CHECK_FALSE(running.set_gains({.frequency = 50.0, .omega_n = 34000.0, .damping_ratio = 0.1}));
        ThreePhasePLL<double> bad{design::pll({.frequency = 50.0, .omega_n = -1.0}, 1e-4)};
        CHECK_FALSE(bad.valid());
        bad.step({1.0, -0.5, -0.5}, 1e-4);
        CHECK(bad.phase() == TurnPhase<double>{});
        CHECK_FALSE(ThreePhasePLL<double>{}.valid());
    }

    TEST_CASE_TEMPLATE("a PLL whose nominal frequency is below its band starts, and restarts, at the band's lower end", T, float, double) {
        const auto res = design::pll({.frequency = T{40}, .omega_n = T{60}}, static_cast<T>(1e-4), design::FrequencyLimits{.lower = T{45}, .upper = T{65}});
        REQUIRE(res.success);
        PLL pll{res};
        CHECK(pll.frequency() == T{45});
        REQUIRE(pll.set_limits(design::FrequencyLimits{.lower = T{46}, .upper = T{65}}));
        CHECK(pll.frequency() == T{46});
        pll.reset();
        CHECK(pll.frequency() == T{46});
    }

    TEST_CASE("a PLL behind a washout refuses a frequency its forward-Euler step cannot run at") {
        //! The washout multiplies its state by 1 − ω·Ts: a low sogi_gain let a design past ω·Ts = 2, which never locked.
        const auto at = [](double f) { return design::pll({.frequency = f, .omega_n = 300.0}, 1e-4, design::SinglePhase{.sogi_gain = 0.3}); };
        CHECK(at(3300.0).status == design::DesignStatus::invalid_parameter);
        const auto res = at(2500.0);
        REQUIRE(res.success);
        CHECK(design::pll({.frequency = 2500.0, .omega_n = 300.0}, 1e-4, design::SinglePhase{.sogi_gain = 0.3}, design::FrequencyLimits{.lower = 2000.0, .upper = 4000.0}).success); // held to 2865 Hz
        PLL    pll{res};
        double theta = 0.0;
        for (size_t k = 0; k < 20000; ++k) {
            theta += 2.0 * std::numbers::pi * 2500.0 * 1e-4;
            static_cast<void>(pll.step(std::cos(theta)));
        }
        CHECK(pll.frequency() == doctest::Approx(2500.0).epsilon(1e-6));
    }

    TEST_CASE_TEMPLATE("a band that is not one is design::pll's refusal, an empty result as every refusal", T, float, double) {
        constexpr auto res = design::pll(loop_spec(T{50}), static_cast<T>(1e-4), design::FrequencyLimits{.lower = T{55}, .upper = T{45}});
        static_assert(res.status == design::DesignStatus::invalid_parameter);
        static_assert(!res.success);
        static_assert(res.gains.frequency == T{0} && res.Ts == T{0} && res.gains.omega_n == T{0});
        static_assert(res.loop_filter.gains.Kp == T{0} && res.loop_filter.gains.Ki == T{0});
        ThreePhasePLL<T> pll{design::pll(loop_spec(T{50}), static_cast<T>(1e-4), design::FrequencyLimits{.lower = T{55}, .upper = T{45}})};
        CHECK_FALSE(pll.valid());
        CHECK(pll.gains().frequency == T{0});
    }

    TEST_CASE_TEMPLATE("step(…) at the design's Ts is step(…, Ts) at that Ts, on the loop filter's fixed-rate tick", T, float, double) {
        //! The fixed-rate tick reads Kᵢ·T_s formed when the gains were set, the measured one forms
        //! Kᵢ·dt: at dt = T_s the same value, so the two agree to rounding over a lock from 0.7 rad off.
        const T           Ts = static_cast<T>(1e-4);
        const T           two_pi = T{2} * std::numbers::pi_v<T>;
        const T           tp = two_pi / T{3};
        ThreePhasePLL<T>  three_fixed{loop_at(T{50})};
        ThreePhasePLL<T>  three_measured{loop_at(T{50})};
        SinglePhasePLL<T> single_fixed{loop_at<design::SinglePhase>(T{50})};
        SinglePhasePLL<T> single_measured{loop_at<design::SinglePhase>(T{50})};
        DSOGIPLL<T>       dsogi_fixed{loop_at<design::PositiveSequence>(T{50})};
        DSOGIPLL<T>       dsogi_measured{loop_at<design::PositiveSequence>(T{50})};
        REQUIRE(three_fixed.sample_time() == Ts);
        T wt = static_cast<T>(0.7);
        for (int k = 0; k < 4000; ++k) {
            wt += two_pi * T{52} * Ts;
            const ColVec<3, T> abc = {std::cos(wt), std::cos(wt - tp), std::cos(wt + tp)};
            three_fixed.step(abc);
            three_measured.step(abc, Ts);
            single_fixed.step(abc(0));
            single_measured.step(abc(0), Ts);
            dsogi_fixed.step(clarke_transform(abc));
            dsogi_measured.step(clarke_transform(abc), Ts);
        }
        const T tol = std::is_same_v<T, float> ? static_cast<T>(1e-3) : static_cast<T>(1e-9);
        CHECK(three_fixed.frequency() == doctest::Approx(three_measured.frequency()).epsilon(tol));
        CHECK(single_fixed.frequency() == doctest::Approx(single_measured.frequency()).epsilon(tol));
        CHECK(dsogi_fixed.frequency() == doctest::Approx(dsogi_measured.frequency()).epsilon(tol));
        CHECK(std::cos(two_pi * (three_fixed.phase() - three_measured.phase())) > T{1} - tol); // the difference in turns
        CHECK(std::cos(two_pi * (single_fixed.phase() - single_measured.phase())) > T{1} - tol);
        CHECK(std::cos(two_pi * (dsogi_fixed.phase() - dsogi_measured.phase())) > T{1} - tol);
        CHECK(three_fixed.frequency() == doctest::Approx(T{52}).epsilon(static_cast<T>(1e-2)));
        //! A PLL that is not valid() does nothing at either rate.
        ThreePhasePLL<T> idle{};
        idle.step({T{1}, static_cast<T>(-0.5), static_cast<T>(-0.5)});
        CHECK(idle.phase() == TurnPhase<T>{});
    }

    TEST_CASE_TEMPLATE("set_gains retunes the phase loop with the integral kept, all or none", T, float, double) {
        ThreePhasePLL<T> pll{loop_at(T{50})};
        for (int k = 0; k < 100; ++k) {
            pll.step({T{1}, static_cast<T>(-0.4), static_cast<T>(-0.6)}, static_cast<T>(1e-4));
        }
        const T held = pll.loop_filter().i_term();
        REQUIRE(pll.set_gains({.frequency = T{50}, .omega_n = T{50}, .damping_ratio = T{1}}));
        CHECK(pll.loop_filter().i_term() == held);
        CHECK(pll.gains().omega_n == T{50});
        CHECK(damp::test::within_ulps(pll.loop_filter().gains().Ki, design::pll({.frequency = T{50}, .omega_n = T{50}, .damping_ratio = T{1}}, pll.loop_filter().sample_time()).loop_filter.gains.Ki));
        CHECK_FALSE(pll.set_gains({.frequency = T{50}, .omega_n = T{-1}}));
        CHECK(pll.gains().omega_n == T{50});
    }

    TEST_CASE("a design this scalar cannot hold builds a PLL that is not valid(), as set_gains refuses it (#494)") {
        const auto design = design::pll({.frequency = 50.0, .omega_n = 1e25}, 1e-26, design::PositiveSequence{});
        REQUIRE(design.success);
        DSOGIPLL<float> pll{design.as<float>()}; // Ki overflows to +Inf
        CHECK_FALSE(pll.valid());
        CHECK(DSOGIPLL<double>{design}.valid());

        auto leaking = design::pll(loop_spec(50.0), 1e-4, design::SinglePhase{.integrator_leak = 50.0});
        leaking.input.integrator_leak = damp::test::runtime_nan();
        CHECK_FALSE(SinglePhasePLL<double>{leaking}.valid());
        auto nominal = design::pll(loop_spec(50.0), 1e-4);
        nominal.gains.frequency = damp::test::runtime_nan();
        CHECK_FALSE(ThreePhasePLL<double>{nominal}.valid());
    }

    TEST_CASE_TEMPLATE("set_gains refuses a redesign whose period is not finite, on every input (#494)", T, float, double) {
        auto             three = design::pll(loop_spec(T{50}), static_cast<T>(1e-4));
        auto             sequence = design::pll(loop_spec(T{50}), static_cast<T>(1e-4), design::PositiveSequence<T>{});
        ThreePhasePLL<T> a{three};
        DSOGIPLL<T>      b{sequence};
        CHECK(a.set_gains(three));
        three.Ts = damp::test::runtime_nan<T>();
        sequence.Ts = damp::test::runtime_nan<T>();
        CHECK_FALSE(a.set_gains(three));
        CHECK_FALSE(b.set_gains(sequence));
    }

    TEST_CASE_TEMPLATE("a leak over a late period empties the integral, never past zero (#494)", T, float, double) {
        SinglePhasePLL<T> pll{design::pll(loop_spec(T{50}), static_cast<T>(1e-3), design::SinglePhase{.integrator_leak = T{500}})};
        for (const T late : {static_cast<T>(2e-3), static_cast<T>(5e-3), static_cast<T>(0.1)}) { // a share of 1, 2.5 and 50
            CAPTURE(late);
            REQUIRE(pll.set_gains(loop_spec(T{50})));
            pll.reset();
            REQUIRE(pll.set_gains(loop_spec(T{46}))); // tracking 50 Hz still: 4 Hz in the integral
            REQUIRE(pll.loop_filter().i_term() == T{4});
            pll.step(T{0}, late); // no signal: the leak alone moves the integral
            CHECK(pll.loop_filter().i_term() >= T{0});
            CHECK(pll.loop_filter().i_term() <= T{4} * damp::eps<T>());
        }
    }

    TEST_CASE_TEMPLATE("a PLL's band is the frequency itself, held to what its front end runs at, and set_limits moves it at once (#494)", T, float, double) {
        const T Ts = static_cast<T>(1e-4);
        // A SOGI at k = √2 is stable below 0.196·fs; a three-phase input runs to half the sample rate.
        const auto wide = design::FrequencyLimits{.lower = 1.0};
        const auto single = design::pll(loop_spec(T{50}), Ts, design::SinglePhase{}, wide);
        const auto three = design::pll(loop_spec(T{50}), Ts, wide);
        REQUIRE((single.success && three.success));
        CHECK(static_cast<double>(single.loop_filter.limits.actuator.upper(0)) == doctest::Approx((0.9 * std::atan(1.0 / std::sqrt(2.0)) / (pi * 1e-4)) - 50.0));
        CHECK(static_cast<double>(three.loop_filter.limits.actuator.upper(0)) == doctest::Approx(4950.0));
        CHECK(single.limits.upper == std::numeric_limits<T>::max()); // as given
        CHECK(design::pll(loop_spec(T{1800}), Ts).success);
        CHECK(design::pll(loop_spec(T{1800}), Ts, design::SinglePhase{}).status == design::DesignStatus::invalid_parameter); // its front end is unstable there
        for (const T bad : {T{0}, T{-1}, damp::test::runtime_nan<T>(), damp::test::runtime_inf<T>()}) {
            const auto limits = design::FrequencyLimits{.lower = bad, .upper = T{60}};
            CHECK(design::pll(loop_spec(T{50}), Ts, design::SinglePhase{}, limits).status == design::DesignStatus::invalid_parameter);
            CHECK(design::pll(loop_spec(T{50}), Ts, design::PositiveSequence{}, limits).status == design::DesignStatus::invalid_parameter);
        }
        for (const T low : {T{0}, T{-1}}) { // three phases can stand still and turn either way
            CHECK(design::pll(loop_spec(T{50}), Ts, design::FrequencyLimits{.lower = low, .upper = T{60}}).success);
        }
        for (const T bad : {damp::test::runtime_nan<T>(), damp::test::runtime_inf<T>()}) {
            CHECK(design::pll(loop_spec(T{50}), Ts, design::FrequencyLimits{.lower = bad, .upper = T{60}}).status == design::DesignStatus::invalid_parameter);
        }

        ThreePhasePLL<T> pll{loop_at(T{50})};
        T                wt{};
        const auto       run = [&](int n) {
            for (int k = 0; k < n; ++k) {
                wt += static_cast<T>(2.0 * pi) * T{56} * Ts;
                pll.step({std::cos(wt), std::cos(wt - static_cast<T>(2.0 * pi / 3.0)), std::cos(wt + static_cast<T>(2.0 * pi / 3.0))});
            }
        };
        run(20000);
        REQUIRE(static_cast<double>(pll.frequency()) == doctest::Approx(56.0).epsilon(1e-3));
        CHECK(pll.set_limits(design::FrequencyLimits{.lower = T{45}, .upper = T{55}}));
        CHECK(static_cast<double>(pll.frequency()) == doctest::Approx(55.0)); // clamped at once
        run(1000);
        CHECK(pll.frequency() <= T{55} * (T{1} + (T{4} * eps<T>())));
        CHECK(pll.frequency_limits().upper == T{55});
        CHECK_FALSE(pll.set_limits(design::FrequencyLimits{.lower = T{45}, .upper = T{48}})); // the nominal frequency is above it
        CHECK_FALSE(pll.set_limits(design::FrequencyLimits{.lower = T{60}, .upper = T{55}}));
        CHECK_FALSE(pll.set_gains(loop_spec(T{58}))); // above the band in force
        CHECK(pll.frequency_limits().upper == T{55});
        CHECK(pll.gains().frequency == T{50});
    }

    TEST_CASE_TEMPLATE("a retune keeps the tracked frequency, where a new nominal one used to move it, and a PLL with no design starts on a redesign (#494)", T, float, double) {
        ThreePhasePLL<T> pll{loop_at(T{50})};
        T                wt{};
        const T          Ts = static_cast<T>(1e-4);
        const auto       tick = [&] {
            wt += static_cast<T>(2.0 * pi) * T{52} * Ts;
            pll.step({std::cos(wt), std::cos(wt - static_cast<T>(2.0 * pi / 3.0)), std::cos(wt + static_cast<T>(2.0 * pi / 3.0))});
        };
        for (int k = 0; k < 20000; ++k) {
            tick();
        }
        REQUIRE(static_cast<double>(pll.frequency()) == doctest::Approx(52.0).epsilon(1e-3));
        REQUIRE(pll.set_gains(design::pll(loop_spec(60.0), 1e-4))); // in another scalar
        CHECK(pll.gains().frequency == T{60});
        CHECK(static_cast<double>(pll.frequency()) == doctest::Approx(52.0).epsilon(1e-3));
        for (int k = 0; k < 100; ++k) {
            tick();
            CHECK(static_cast<double>(pll.frequency()) == doctest::Approx(52.0).epsilon(2e-3));
        }
        pll.reset();
        CHECK(pll.frequency() == T{60});

        ThreePhasePLL<T> none{};
        CHECK_FALSE(none.set_gains(loop_spec(T{50}))); // no period to run at
        CHECK_FALSE(none.set_gains(design::pll(loop_spec(0.0), 1e-4)));
        CHECK_FALSE(none.valid());
        CHECK(none.set_gains(design::pll(loop_spec(50.0), 1e-4, design::FrequencyLimits{.lower = 40.0, .upper = 60.0})));
        CHECK(none.valid());
        CHECK(none.frequency() == T{50});
        CHECK(none.frequency_limits().upper == T{60});
    }

    TEST_CASE_TEMPLATE("PositiveSequence{.reject_dc} takes a DC offset out of the positive sequence, and costs a Law nothing where it is left out (#494)", T, float, double) {
        static constexpr auto kPlain = design::pll(loop_spec(50.0), 1e-4, design::PositiveSequence{});
        static constexpr auto kRejecting = design::pll(loop_spec(50.0), 1e-4, design::PositiveSequence{.reject_dc = true});
        static_assert(std::is_same_v<decltype(kPlain), decltype(kRejecting)>);
        static_assert(sizeof(Law<kPlain, T>) < sizeof(Law<kRejecting, T>)); // no washout held
        const auto ripple = [](auto pll) {                                  // the widest swing of v_d at lock, 0.2 on α's unit amplitude
            T low{10};
            T high{-10};
            for (int k = 0; k < 20000; ++k) {
                const T wt = static_cast<T>(2.0 * pi * 50.0 * 1e-4) * static_cast<T>(k % 200);
                pll.step(AlphaBeta<T>{std::cos(wt) + static_cast<T>(0.2), std::sin(wt)});
                if (k >= 18000) {
                    low = std::min(low, pll.positive_dq().d);
                    high = std::max(high, pll.positive_dq().d);
                }
            }
            return static_cast<double>(high - low);
        };
        CHECK(ripple(Law<kPlain, T>{}) > 0.1);
        CHECK(ripple(Law<kRejecting, T>{}) < 0.02);
        CHECK(ripple(DSOGIPLL<T>{kPlain}) > 0.1);
        CHECK(ripple(DSOGIPLL<T>{kRejecting}) < 0.02);

        typename Law<kPlain, T>::Tunable tunable;
        CHECK_FALSE(tunable.set_gains(kRejecting)); // it holds no washout
        CHECK(tunable.set_gains(design::pll(loop_spec(50.0), 1e-4, design::PositiveSequence{.sogi_gain = 1.0})));
        CHECK(tunable.input().sogi_gain == T{1});
        CHECK(DSOGIPLL<T>{kPlain}.set_gains(kRejecting));
    }

    TEST_CASE("SinglePhase{.sogi_gain} sets the quadrature generator's damping: a lower one filters a harmonic harder (#494)") {
        const auto wobble = [](double gain) { // the widest swing of f̂ at lock, on a tone with a 20 % fifth harmonic
            SinglePhasePLL<double> pll{design::pll(loop_spec(50.0), 1e-4, design::SinglePhase{.sogi_gain = gain})};
            double                 low = 1e9;
            double                 high = 0.0;
            for (int k = 0; k < 40000; ++k) {
                const double wt = 2.0 * pi * 50.0 * 1e-4 * k;
                pll.step(std::cos(wt) + (0.2 * std::cos(5.0 * wt)));
                if (k >= 38000) {
                    low = std::min(low, pll.frequency());
                    high = std::max(high, pll.frequency());
                }
            }
            return high - low;
        };
        CHECK(wobble(0.5) < 0.6 * wobble(std::numbers::sqrt2));
        CHECK(design::pll(loop_spec(50.0), 1e-4, design::SinglePhase{.sogi_gain = 0.0}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("every PLL ticks in a constant expression, at its own period and at one given") {
        static constexpr auto track = [](auto pll, auto input) {
            for (int k = 0; k < 12; ++k) {
                static_cast<void>(pll.step(input(k)));
                static_cast<void>(pll.step(input(k), 1e-4));
            }
            return pll.valid() && damp::isfinite(pll.frequency()) && damp::abs(pll.frequency() - 50.0) <= 25.0;
        };
        static constexpr auto wave = [](int k, double shift) { return damp::cos((2.0 * pi * 50.0 * 2e-4 * k) + shift); };
        static_assert(track(SinglePhasePLL<double>{loop_at<design::SinglePhase>(50.0)}, [](int k) { return wave(k, 0.0); }));
        static_assert(track(ThreePhasePLL<double>{loop_at<design::ThreePhase>(50.0)}, [](int k) { return ColVec<3, double>{wave(k, 0.0), wave(k, -2.0 * pi / 3.0), wave(k, 2.0 * pi / 3.0)}; }));
        static_assert(track(DSOGIPLL<double>{loop_at<design::PositiveSequence>(50.0)}, [](int k) { return AlphaBeta<double>{wave(k, 0.0), wave(k, -pi / 2.0)}; }));
    }

    TEST_CASE_TEMPLATE("a three-phase PLL with a lower limit below 0 follows a vector through 0 Hz, from a phase and a frequency it is given", T, float, double) {
        const T    Ts = static_cast<T>(1e-4);
        const auto both = design::FrequencyLimits{.lower = T{-300}, .upper = T{300}};
        const auto spec = design::PLLSpec{.frequency = T{0}, .omega_n = T{400}};
        const auto res = design::pll(spec, Ts, both);
        REQUIRE(res.success);
        CHECK(design::pll(spec, Ts).status == design::DesignStatus::invalid_parameter); // 0 Hz needs the band
        CHECK(design::pll(design::PLLSpec{.frequency = T{301}, .omega_n = T{400}}, Ts, both).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll(design::PLLSpec{.frequency = damp::test::runtime_nan<T>(), .omega_n = T{400}}, Ts, both).status == design::DesignStatus::invalid_parameter);

        ThreePhasePLL<T> pll{res};
        double           turns = 0.3;
        const auto       frequency = [](int k) { return std::max(200.0 - (0.2 * k), -200.0); }; // through 0 at 2000 Hz/s
        REQUIRE(pll.reset(TurnPhase<T>{static_cast<T>(turns)}, T{200}));
        CHECK(pll.frequency() == T{200});
        double worst = 0;
        for (int k = 0; k < 4000; ++k) {
            turns += 0.5 * (frequency(k) + frequency(k + 1)) * 1e-4;
            const TurnPhase<T> theta = pll.step(AlphaBeta<T>{static_cast<T>(3.0 * std::cos(2.0 * pi * turns)), static_cast<T>(3.0 * std::sin(2.0 * pi * turns))});
            worst = std::max(worst, std::abs(theta.template as<double>() - TurnPhase<double>{turns}));
        }
        CHECK(static_cast<double>(pll.frequency()) == doctest::Approx(-200.0).epsilon(1e-3));
        CHECK(worst < 1.1 * 2000.0 / (400.0 * 400.0)); // a ramp of a [Hz/s] lags by a/ωn²

        // A period that varies, handed over with each step
        const T kept = pll.frequency();
        for (int k = 0; k < 500; ++k) {
            const double dt = (k % 2 == 0) ? 0.8e-4 : 1.2e-4;
            turns -= 200.0 * dt;
            const AlphaBeta<T> v_ab{static_cast<T>(std::cos(2.0 * pi * turns)), static_cast<T>(std::sin(2.0 * pi * turns))};
            CHECK(std::abs(pll.step(v_ab, static_cast<T>(dt)).template as<double>() - TurnPhase<double>{turns}) < 5e-3);
        }
        REQUIRE(pll.reset(TurnPhase<T>{}, kept));
        CHECK_FALSE(pll.reset(TurnPhase<T>{}, T{301}));
        CHECK_FALSE(pll.reset(TurnPhase<T>{}, damp::test::runtime_nan<T>()));
        CHECK_FALSE(ThreePhasePLL<T>{}.reset(TurnPhase<T>{}, T{0}));
        CHECK(pll.frequency() == kept);
    }
}

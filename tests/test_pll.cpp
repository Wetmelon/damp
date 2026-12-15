// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <limits>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/pll.hpp"
#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

/** The phase loop of Kp = 10, Ki = 100 (the PLLs' gains before design::pll): ω_n = √(200π), ζ = √(π/2). */
template<typename T>
constexpr design::PLLSpec<T> kLoop{.bandwidth = static_cast<T>(25.066282746310005), .damping = static_cast<T>(1.2533141373155001)};

/** A PLL design at @p f_nom with kLoop, the loop filter at a 10 kHz rate. */
template<typename T>
constexpr design::PLLResult<T> loop_at(T f_nom) {
    return design::pll(f_nom, static_cast<T>(1e-4), kLoop<T>);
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

        constexpr SinglePhasePLL<float> pll{loop_at(Fnom)};

        // Loop-filter output (frequency offset about nominal) is clamped to ±50%.
        static_assert(pll.loop_filter.limits().actuator.upper(0) == Fnom * 0.5f);
        static_assert(pll.loop_filter.limits().actuator.lower(0) == -Fnom * 0.5f);
        static_assert(pll.frequency() == Fnom);
        static_assert(pll.phase() == 0.0f);

        CHECK(pll.loop_filter.gains().Kp == doctest::Approx(10.0f));
        CHECK(pll.loop_filter.gains().Ki == doctest::Approx(100.0f));
        CHECK(pll.loop_filter.gains().tracking_time == doctest::Approx(10.0f / 100.0f)); // T_t = T_i = Kp/Ki anti-windup
        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase() == doctest::Approx(0.0f));
    }

    TEST_CASE("Step keeps estimates finite and within configured bounds") {
        constexpr float Fnom = 50.0f;
        constexpr float Ts = 0.0001f;

        SinglePhasePLL<float> pll{loop_at(Fnom)};
        const float           two_pi = 2.0f * std::numbers::pi_v<float>;

        for (int i = 0; i < 5000; ++i) {
            const float t = static_cast<float>(i) * Ts;
            const float input = std::sin(two_pi * Fnom * t);
            pll.step(input, Ts);
        }

        CHECK(damp::isfinite(pll.frequency()));
        CHECK(damp::isfinite(pll.phase()));
        CHECK(pll.frequency() <= Fnom * 1.5f); // nominal + max offset
        CHECK(pll.frequency() >= Fnom * 0.5f); // nominal − max offset
        CHECK(pll.phase() >= 0.0f);
        CHECK(pll.phase() < (2.0f * std::numbers::pi_v<float>)+1e-4f); // wrapped to [0, 2π)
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

        SinglePhasePLL<float> pll{loop_at(Fnom)};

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

        constexpr SinglePhasePLL<float> pll{loop_at(Fnom)};
        static_assert(pll.integrator_leak == 0.0f);
    }

    TEST_CASE("Integrator leak bleeds a parked offset back toward zero") {
        constexpr float Fnom = 50.0f;
        constexpr float Fin = 55.0f; // off-nominal drive
        constexpr float Ts = 0.001f;
        const float     two_pi = 2.0f * std::numbers::pi_v<float>;

        SinglePhasePLL<float> pll{loop_at(Fnom)}; // gentle default gains (stable for 1-phase)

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
        pll.integrator_leak = 50.0f; // [1/s] → time constant 20 ms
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

        SinglePhasePLL<float> pll{loop_at(Fnom)};

        // Drive the estimator away from initial state.
        for (int i = 0; i < 1000; ++i) {
            pll.step(0.5f, Ts);
        }

        pll.reset();

        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase() == doctest::Approx(0.0f));
    }

    TEST_CASE("SinglePhasePLL locks phase, not just frequency") {
        const double Ts = 1e-4;
        for (const double ph0 : {0.0, 1.5, -2.5}) {
            SinglePhasePLL<double> pll{loop_at(50.0)};
            double                 th = 0.0;
            for (int k = 0; k < 20000; ++k) {
                th = 2.0 * pi * 50.0 * k * Ts + ph0;
                pll.step(std::cos(th), Ts);
            }
            CHECK(std::cos(pll.phase() - th) > 0.99);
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
            DsogiPll<float>       dsogi{loop_at(50.0f)};
            SinglePhasePLL<float> single{loop_at(50.0f)};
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
            CHECK(std::cos(three.phase() - wt) > 0.99f);
        }
    }

    TEST_CASE("Locks frequency and phase on a balanced set") {
        constexpr float Fnom = 50.0f;
        constexpr float Ts = 0.0001f;
        constexpr float two_pi = 2.0f * std::numbers::pi_v<float>;
        constexpr float Fin = 55.0f; // off-nominal, within ±50% lock range

        ThreePhasePLL<float> pll{loop_at(Fnom)};
        // A faster loop, Kp = 40 and Ki = 1000 (the defaults are too slow to pull 5 Hz): ω_n = √(2000π), ζ = √(0.8π).
        REQUIRE(pll.set_gains({.bandwidth = 79.26654595212022f, .damping = 1.5853309190424044f}));
        CHECK(pll.loop_filter.gains().Kp == doctest::Approx(40.0f));
        CHECK(pll.loop_filter.gains().Ki == doctest::Approx(1000.0f));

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
        CHECK(std::cos(pll.phase() - phase) == doctest::Approx(1.0f).epsilon(0.02f));
    }

    TEST_CASE("Reset restores nominal frequency and zero phase") {
        constexpr float Fnom = 60.0f;
        constexpr float Ts = 0.0001f;

        ThreePhasePLL<float> pll{loop_at(Fnom)};
        pll.step({1.0f, -0.5f, -0.5f}, Ts);
        pll.reset();

        CHECK(pll.frequency() == doctest::Approx(Fnom));
        CHECK(pll.phase() == doctest::Approx(0.0f));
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

        DsogiPll<float> pll{loop_at(f0)};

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

        DsogiPll<float> pll{loop_at(f0)};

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

TEST_SUITE("design::pll") {
    TEST_CASE_TEMPLATE("the phase loop's ω_n and ζ give Kp = 2ζω_n/2π, Ki = ω_n²/2π, tracking time Kp/Ki, ±f/2 on the offset", T, float, double) {
        const T    f_nom = T{60};
        const auto res = design::pll(f_nom, static_cast<T>(1e-4), design::PLLSpec{.bandwidth = T{100}, .damping = static_cast<T>(0.707)});
        REQUIRE(res.success);
        const T two_pi = T{2} * std::numbers::pi_v<T>;
        CHECK(damp::test::within_ulps(res.loop_filter.gains.Kp, T{2} * static_cast<T>(0.707) * T{100} / two_pi));
        CHECK(damp::test::within_ulps(res.loop_filter.gains.Ki, T{100} * T{100} / two_pi));
        CHECK(damp::test::within_ulps(res.loop_filter.gains.tracking_time, res.loop_filter.gains.Kp / res.loop_filter.gains.Ki));
        CHECK(res.loop_filter.limits.actuator.upper(0) == T{30});
        CHECK(res.loop_filter.limits.actuator.lower(0) == T{-30});
        CHECK(res.nominal_frequency == f_nom);

        // Three kinds, one call: each runs the same result.
        ThreePhasePLL<T>  three{res};
        SinglePhasePLL<T> single{res};
        DsogiPll<T>       dsogi{res};
        CHECK((three.valid() && single.valid() && dsogi.valid()));
        CHECK(three.gains().bandwidth == T{100});
        CHECK(single.nominal_frequency() == f_nom);
        CHECK(dsogi.loop_filter.gains().Kp == res.loop_filter.gains.Kp);
    }

    TEST_CASE("an ActuatorLimits among the options bounds the frequency offset in Hz") {
        const auto res = design::pll(50.0, 1e-4, kLoop<double>, design::ActuatorLimits{.lower = {-2.0}, .upper = {3.0}});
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
        CHECK(design::pll(50.0, 0.0, kLoop<double>).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::pll(0.0, 1e-4, kLoop<double>).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll(50.0, 1e-4, design::PLLSpec{.bandwidth = -1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll(50.0, 1e-4, design::PLLSpec{.bandwidth = 25.0, .damping = 0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pll(50.0, 1e-4, kLoop<double>, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
        ThreePhasePLL<double> bad{design::pll(50.0, 1e-4, design::PLLSpec{.bandwidth = -1.0})};
        CHECK_FALSE(bad.valid());
        bad.step({1.0, -0.5, -0.5}, 1e-4);
        CHECK(bad.phase() == 0.0);
        CHECK_FALSE(ThreePhasePLL<double>{}.valid());
    }

    TEST_CASE_TEMPLATE("a loop filter design::pid refuses is design::pll's refusal, an empty result as every refusal", T, float, double) {
        constexpr auto res = design::pll(T{50}, static_cast<T>(1e-4), kLoop<T>, design::ActuatorLimits{.lower = {T{1}}, .upper = {T{-1}}});
        static_assert(res.status == design::DesignStatus::invalid_parameter);
        static_assert(!res.success);
        static_assert(res.nominal_frequency == T{0} && res.Ts == T{0} && res.gains.bandwidth == T{0});
        static_assert(res.loop_filter.gains.Kp == T{0} && res.loop_filter.gains.Ki == T{0});
        ThreePhasePLL<T> pll{design::pll(T{50}, static_cast<T>(1e-4), kLoop<T>, design::ActuatorLimits{.lower = {T{1}}, .upper = {T{-1}}})};
        CHECK_FALSE(pll.valid());
        CHECK(pll.nominal_frequency() == T{0});
    }

    TEST_CASE_TEMPLATE("step(…) at the design's Ts is step(…, Ts) at that Ts, on the loop filter's fixed-rate tick", T, float, double) {
        //! The fixed-rate tick reads Kᵢ·T_s formed when the gains were set, the measured one forms
        //! Kᵢ·dt: at dt = T_s the same value, so the two agree to rounding over a lock from 0.7 rad off.
        const T           Ts = static_cast<T>(1e-4);
        const T           two_pi = T{2} * std::numbers::pi_v<T>;
        const T           tp = two_pi / T{3};
        ThreePhasePLL<T>  three_fixed{loop_at(T{50})};
        ThreePhasePLL<T>  three_measured{loop_at(T{50})};
        SinglePhasePLL<T> single_fixed{loop_at(T{50})};
        SinglePhasePLL<T> single_measured{loop_at(T{50})};
        DsogiPll<T>       dsogi_fixed{loop_at(T{50})};
        DsogiPll<T>       dsogi_measured{loop_at(T{50})};
        REQUIRE(three_fixed.loop_filter.sample_time() == Ts);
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
        CHECK(std::cos(three_fixed.phase() - three_measured.phase()) > T{1} - tol);
        CHECK(std::cos(single_fixed.phase() - single_measured.phase()) > T{1} - tol);
        CHECK(std::cos(dsogi_fixed.phase() - dsogi_measured.phase()) > T{1} - tol);
        CHECK(three_fixed.frequency() == doctest::Approx(T{52}).epsilon(static_cast<T>(1e-2)));
        //! A PLL that is not valid() does nothing at either rate.
        ThreePhasePLL<T> idle{};
        idle.step({T{1}, static_cast<T>(-0.5), static_cast<T>(-0.5)});
        CHECK(idle.phase() == T{0});
    }

    TEST_CASE_TEMPLATE("set_gains retunes the phase loop with the integral kept, all or none", T, float, double) {
        ThreePhasePLL<T> pll{loop_at(T{50})};
        for (int k = 0; k < 100; ++k) {
            pll.step({T{1}, static_cast<T>(-0.4), static_cast<T>(-0.6)}, static_cast<T>(1e-4));
        }
        const T held = pll.loop_filter.i_term();
        REQUIRE(pll.set_gains({.bandwidth = T{50}, .damping = T{1}}));
        CHECK(pll.loop_filter.i_term() == held);
        CHECK(pll.gains().bandwidth == T{50});
        CHECK(damp::test::within_ulps(pll.loop_filter.gains().Ki, T{2500} / (T{2} * std::numbers::pi_v<T>)));
        CHECK_FALSE(pll.set_gains({.bandwidth = T{-1}}));
        CHECK(pll.gains().bandwidth == T{50});
    }
}

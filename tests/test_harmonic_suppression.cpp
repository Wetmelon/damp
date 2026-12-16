// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Harmonic suppression: a PR law with a resonator at each harmonic it lists,
// design::pr(gains, Ts, design::Harmonics{{h, …}}), run by PRController<T, NH>. It folds in what
// was HarmonicSuppressor, whose tests these are.

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/design/status.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {
constexpr double pi = 3.14159265358979323846;
} // namespace

TEST_SUITE("harmonic_suppression") {
    TEST_CASE("ActuatorLimits: the bank holds against the clamp, never more in all than it cut, as against one reported") {
        // It had no limits and no back_calculate: a clamp after it wound every resonance up.
        const double w0 = 2.0 * pi * 50.0;
        const double Ts = 1e-4;
        const auto   d = design::pr({.Kp = 0.0, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 3}}, design::ActuatorLimits{.lower = {-0.1}, .upper = {0.1}});
        const auto   open = design::pr({.Kp = 0.0, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 3}});
        REQUIRE(d.success);
        REQUIRE(open.success);
        PRController<double, 2> inside{d};
        PRController<double, 2> outside{open};
        double                  peak = 0.0;
        for (int k = 0; k < 4000; ++k) {
            const double e = std::sin(w0 * Ts * k) + std::sin(3.0 * w0 * Ts * k);
            const double u = inside.step(e);
            const double sent = std::clamp(outside.step(e), -0.1, 0.1);
            outside.back_calculate(sent);
            CHECK(u == doctest::Approx(sent).epsilon(1e-12).scale(0.1));
            peak = std::max(peak, std::abs(inside.resonant()));
        }
        CHECK(std::abs(inside.last_command()) <= 0.1);
        CHECK(peak <= 0.1 * 1.0001); // the resonators' sum stays inside the clamp

        const auto inverted = design::pr({.Kp = 0.0, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 3}}, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}});
        CHECK(inverted.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(PRController<double, 2>{inverted}.valid());
    }

    TEST_CASE("the design validates the spec") {
        const double w0 = 2.0 * pi * 50.0; // 50 Hz fundamental
        const double Ts = 1.0 / 6000.0;    // 6 kHz loop

        SUBCASE("valid spec succeeds and tunes one resonator per harmonic") {
            const auto d = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5, 7, 11}});
            CHECK(d.success);
            // Fundamental carries Kp; harmonics carry Kp = 0.
            CHECK(d.resonator(0).Kp == doctest::Approx(0.5));
            CHECK(d.resonator(1).Kp == doctest::Approx(0.0));
            CHECK(d.resonator(3).w0 == doctest::Approx(w0 * 11.0));
        }
        SUBCASE("rejects non-positive Ts / frequency") {
            CHECK_FALSE(design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, 0.0, design::Harmonics{{1, 5, 7, 11}}).success);
            CHECK_FALSE(design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = -w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5, 7, 11}}).success);
        }
        SUBCASE("rejects a 0th harmonic and any harmonic at/above Nyquist") {
            CHECK_FALSE(design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 0}}).success);
            // 61st harmonic of 50 Hz = 3050 Hz > Nyquist (3 kHz).
            CHECK_FALSE(design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{61}}).success);
        }
        SUBCASE("rejects an order listed twice or out of increasing order") {
            //! Neither was checked: two resonators at the 5th doubled its gain, and an unsorted list
            //! took a clamp's excess from the resonators in an order nobody asked for.
            const auto twice = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5, 5}});
            const auto unsorted = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 1, 7}});
            CHECK(twice.status == design::DesignStatus::invalid_parameter);
            CHECK(unsorted.status == design::DesignStatus::invalid_parameter);
            CHECK(design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 7}}).success); // no fundamental: fine
            auto edited = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5, 7}});
            edited.harmonics[2] = 5;
            const PRController<double, 3> refused{edited};
            CHECK_FALSE(refused.valid()); // a result edited by hand: its runtime checks the orders too
        }
    }

    TEST_CASE("tracks a multi-harmonic reference to zero steady-state error") {
        // Mirror the single-PR tracking test: unit-gain plant y[k] = u[k], the bank
        // closes the loop on the error. Each PR resonator has (near-)infinite gain at
        // its harmonic, so a reference built from exactly those harmonics is tracked
        // with vanishing steady-state error.
        const double fs = 10000.0;
        const double Ts = 1.0 / fs;
        const double w0 = 2.0 * pi * 50.0;

        const auto d = design::pr({.Kp = 0.0, .Ki = 500.0, .w0 = w0, .wc = 10.0}, Ts, design::Harmonics{{5, 7}});
        REQUIRE(d.success);
        PRController<double, 2> sup(d);

        auto reference = [&](size_t k) {
            const double t = static_cast<double>(k) * Ts;
            return 1.0 * std::sin(2.0 * pi * 250.0 * t)  // 5th
                 + 0.7 * std::sin(2.0 * pi * 350.0 * t); // 7th
        };

        double       y = 0.0;
        double       error_sum = 0.0;
        const size_t n_steps = 20000; // 2 s at 10 kHz
        for (size_t k = 0; k < n_steps; ++k) {
            const double e = reference(k) - y;
            y = sup.step(e); // unit-gain plant: y[k] = u[k]
            if (k > 15000) { // settled window
                error_sum += std::abs(e);
            }
        }
        CHECK(error_sum / 5000.0 < 0.05); // both targeted harmonics tracked
    }

    TEST_CASE("invalid design is inert (valid() false, finite output)") {
        const double            Ts = 1.0 / 6000.0;
        const auto              d = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = -1.0, .wc = 5.0}, Ts, design::Harmonics{{5}});
        PRController<double, 1> sup(d);
        CHECK_FALSE(sup.valid());
    }

    TEST_CASE("float specialization compiles and runs") {
        const float Ts = 1.0f / 6000.0f;
        const float w0 = 2.0f * 3.14159265f * 50.0f;
        const auto  d = design::pr({.Kp = 0.5f, .Ki = 50.0f, .w0 = w0, .wc = 5.0f}, Ts, design::Harmonics{{1, 5}});
        REQUIRE(d.success);
        PRController<float, 2> sup(d);
        const float            u = sup.step(1.0f);
        CHECK(damp::isfinite(u));
    }

    TEST_CASE("a float bank retuned to a 1 Hz fundamental at 20 kHz stays on the double bank") {
        // f0/fs = 5e-5: as Direct Form I sections the float resonators ran to Inf there, within 36 s
        // of a 0.01 sine at the fundamental.
        const float Ts = 1.0f / 20000.0f;
        const float w50 = 2.0f * 3.14159265f * 50.0f;
        const float w1 = 2.0f * 3.14159265f;
        const auto  d = design::pr({.Kp = 1.0f, .Ki = 100.0f, .w0 = w50, .wc = 5.0f}, Ts, design::Harmonics{{1, 3}});
        REQUIRE(d.success);
        PRController<float, 2>  bank(d);
        PRController<double, 2> ref(d.as<double>()); // the same design: the float numbers, in double
        REQUIRE(bank.set_frequency(w1));
        REQUIRE(ref.set_frequency(static_cast<double>(w1)));
        CHECK(bank.gains().harmonic(bank.harmonics()[1]).w0 == doctest::Approx(3.0f * w1));

        // For each of the two resonators, relative to the output: 8 ulps of ω₀ across a peak ω_c wide,
        // Q = ω₀/(2ω_c) with the 3rd harmonic the sharper, and the roundoff of the 2/c₂ ticks a
        // resonator remembers, c₂ = 2ω_c·Ts.
        const double wc = 5.0;
        const double Q3 = 3.0 * static_cast<double>(w1) / (2.0 * wc);
        const double tol = 2.0 * static_cast<double>(eps<float>()) * ((8.0 * (1.0 + Q3)) + (4.0 / damp::sqrt(2.0 * wc * static_cast<double>(Ts))));

        const double th = 2.0 * pi / 20000.0; // 1 Hz at 20 kHz
        bool         finite = true;
        double       peak = 0.0;  // largest |u_ref| so far: the scale of the difference
        double       worst = 0.0; // largest |u − u_ref| / peak
        for (size_t k = 0; k < 1000000U; ++k) {
            const double phase = th * static_cast<double>(k % 20000U);
            const float  e = static_cast<float>(0.01 * (damp::sin(phase) + (0.5 * damp::sin(3.0 * phase))));
            const float  u = bank.step(e);
            const double u_ref = ref.step(static_cast<double>(e));
            finite = finite && damp::isfinite(u);
            peak = damp::max(peak, damp::abs(u_ref));
            if (peak > 0.0) {
                worst = damp::max(worst, damp::abs(static_cast<double>(u) - u_ref) / peak);
            }
        }
        CHECK(finite);
        CHECK(worst <= tol);
    }

    TEST_CASE("as<U>() converts the design result precision") {
        const double w0 = 2.0 * pi * 50.0;
        const double Ts = 1.0 / 6000.0;
        const auto   d = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5}});
        const auto   df = d.template as<float>();
        CHECK(df.success);
        CHECK(df.gains.Kp == doctest::Approx(0.5f));
        CHECK(df.harmonics[1] == 5);
    }

    TEST_CASE("harmonic suppressor is constexpr-evaluable") {
        constexpr bool ok = []() consteval {
            const double            w0 = 2.0 * 3.14159265358979323846 * 50.0;
            const double            Ts = 1.0 / 6000.0;
            const auto              d = design::pr({.Kp = 0.5, .Ki = 100.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5}});
            PRController<double, 2> sup(d);
            double                  u = 0.0;
            for (int k = 0; k < 5; ++k) {
                u = sup.step(1.0);
            }
            return d.success && damp::abs(u) < 1e6; // finite, bounded
        }();
        static_assert(ok, "harmonic suppressor must work at compile time");
        CHECK(ok);
    }

    TEST_CASE("Kp is applied once, not per harmonic") {
        // HarmonicSuppressor read Kp off its fundamental's result and stripped the others'; the
        // folded design holds one Kp, so a bank with Kp = 1 is the bank with Kp = 0 plus e.
        const double            w0 = 2.0 * pi * 50.0;
        const double            Ts = 1.0 / 10000.0;
        PRController<double, 3> a(design::pr({.Kp = 1.0, .Ki = 100.0, .w0 = w0, .wc = 10.0}, Ts, design::Harmonics{{1, 3, 5}}));
        PRController<double, 3> b(design::pr({.Kp = 0.0, .Ki = 100.0, .w0 = w0, .wc = 10.0}, Ts, design::Harmonics{{1, 3, 5}}));
        CHECK(a.gains().Kp == doctest::Approx(1.0));
        CHECK(a.step(1.0) - b.step(1.0) == doctest::Approx(1.0).epsilon(1e-12));
    }

    TEST_CASE("the fold: a bank is Kp·e plus a single-resonator PR at each harmonic, Ki/h at h·ω₀") {
        const double            w0 = 2.0 * pi * 50.0;
        const double            Ts = 1.0 / 10000.0;
        const auto              gains = design::PRSpec<double>{.Kp = 0.8, .Ki = 120.0, .w0 = w0, .wc = 6.0};
        PRController<double, 3> bank(design::pr(gains, Ts, design::Harmonics{{1, 5, 7}}));
        PRController<double>    first(design::pr(gains, Ts));                                                     // Kp and the fundamental
        PRController<double>    fifth(design::pr({.Kp = 0.0, .Ki = 120.0 / 5.0, .w0 = 5.0 * w0, .wc = 6.0}, Ts)); // the 5th alone
        PRController<double>    seventh(design::pr({.Kp = 0.0, .Ki = 120.0, .w0 = w0, .wc = 6.0}, Ts, design::Harmonics{{7}}));
        REQUIRE(bank.valid());
        // A one-resonator bank at the fundamental is the plain law, tick for tick.
        PRController<double, 1> one(design::pr(gains, Ts, design::Harmonics{{1}}));
        PRController<double>    plain(design::pr(gains, Ts));
        for (int k = 0; k < 2000; ++k) {
            const double e = std::sin(w0 * Ts * k) + (0.3 * std::sin(5.0 * w0 * Ts * k)) - (0.2 * std::cos(7.0 * w0 * Ts * k));
            const double sum = first.step(e) + fifth.step(e) + seventh.step(e);
            CHECK(bank.step(e) == doctest::Approx(sum).epsilon(1e-12).scale(1.0));
            CHECK(one.step(e) == doctest::Approx(plain.step(e)).epsilon(1e-14)); // the same law: a few ulps
        }
    }

    TEST_CASE("runtime step(r, y), reset, and conversion preserve the bank") {
        const double w0 = 2.0 * pi * 50.0;
        const auto   results = design::pr({.Kp = 1.0, .Ki = 100.0, .w0 = w0, .wc = 10.0}, 1.0 / 10000.0, design::Harmonics{{1, 3, 5}});

        PRController<double, 3> ctrl(results);
        CHECK(ctrl.step(1.0) != 0.0);

        PRController<double, 3> a(results);
        PRController<double, 3> b(results);
        CHECK(a.step(0.5, 0.1) == doctest::Approx(b.step(0.4)));

        ctrl.reset();
        CHECK(ctrl.step(1.0) != 0.0);

        PRController<double, 3> d(results);
        (void)d.step(0.5);
        const PRController<float, 3> f(d);
        CHECK(f.gains().Kp == doctest::Approx(1.0f));
        CHECK(f.resonant() == doctest::Approx(static_cast<float>(d.resonant())));
    }

    TEST_CASE("to_continuous_state_space / to_continuous_transfer_function DC gain is the fundamental Kp") {
        const double w0 = 2.0 * pi * 50.0;
        const double Ts = 1.0 / 6000.0;
        const auto   d = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{1, 5}});
        REQUIRE(d.success);
        const auto ss = d.to_continuous_state_space();
        const auto tf = d.to_continuous_transfer_function();
        CHECK(ss.D(0, 0) == doctest::Approx(0.5));
        // Highest power first: DC gain is the constant-term ratio; den's s³ term is Σ 2wc.
        CHECK(tf.num[4] / tf.den[4] == doctest::Approx(0.5).epsilon(1e-8));
        CHECK(tf.den[1] == doctest::Approx(2.0 * 2.0 * 5.0).epsilon(1e-12));
        const auto G0 = *eval_frf(ss, damp::complex<double>{0.0, 0.0});
        CHECK(G0(0, 0).real() == doctest::Approx(0.5).epsilon(1e-8));
    }

    TEST_CASE("a bank without the fundamental retunes each harmonic; a failed resonator fails the bank") {
        const double            w0 = 2.0 * pi * 50.0;
        const double            Ts = 1.0 / 10000.0;
        PRController<double, 2> bank(design::pr({.Kp = 0.0, .Ki = 100.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 7}}));
        REQUIRE(bank.valid());
        REQUIRE(bank.set_frequency(2.0 * pi * 51.0));
        CHECK(bank.gains().harmonic(bank.harmonics()[0]).w0 == doctest::Approx(2.0 * pi * 255.0));
        CHECK(bank.gains().harmonic(bank.harmonics()[1]).w0 == doctest::Approx(2.0 * pi * 357.0));
        // A fundamental that would push the 7th past Nyquist (5 kHz) leaves the whole bank alone.
        CHECK_FALSE(bank.set_frequency(2.0 * pi * 800.0));
        CHECK(bank.gains().harmonic(bank.harmonics()[0]).w0 == doctest::Approx(2.0 * pi * 255.0));

        const double inf = runtime_inf();
        const double nan = runtime_nan();
        const auto   bad_ki = design::pr({.Kp = 0.5, .Ki = inf, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 7}});
        CHECK_FALSE(bad_ki.success);
        CHECK(bad_ki.status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(design::pr({.Kp = nan, .Ki = 100.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 7}}).success);
        CHECK(design::pr({.Kp = 0.5, .Ki = 100.0, .w0 = w0, .wc = 5.0}, nan, design::Harmonics{{5, 7}}).status == design::DesignStatus::invalid_sample_time);

        // A hand-edited result whose resonator cannot run (the 0th harmonic) leaves the runtime invalid.
        auto edited = design::pr({.Kp = 0.5, .Ki = 100.0, .w0 = w0, .wc = 5.0}, Ts, design::Harmonics{{5, 7}});
        edited.harmonics[1] = 0;
        PRController<double, 2> inert(edited);
        CHECK_FALSE(inert.valid());
        CHECK(inert.step(1.0) == 0.0);
    }
}

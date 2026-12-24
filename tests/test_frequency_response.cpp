// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/spectral.hpp"
#include "damp/identification/excitation.hpp"
#include "damp/identification/frequency_response.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "damp/design/stability.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// Discrete FRF of a SISO plant at frequency f [Hz]: G(z) with z = e^{j 2π f Ts}.
template<size_t NX>
void discrete_siso_frf(
    const StateSpace<NX, 1, 1, double>& sys_d, double f_hz, double& mag, double& phase
) {
    const double                w = 2.0 * damp::numbers::pi_v<double> * f_hz;
    const double                th = w * sys_d.Ts;
    const damp::complex<double> z{std::cos(th), std::sin(th)};
    const auto                  G = *eval_frf(sys_d, z);
    mag = damp::abs(G(0, 0));
    phase = damp::arg(G(0, 0));
}

// Continuous second-order: G(s) = wn² / (s² + 2 ζ wn s + wn²) — for mode-extractor table only.
void second_order_analytic(
    double wn, double zeta, double f_hz, double& mag, double& phase
) {
    const double w = 2.0 * damp::numbers::pi_v<double> * f_hz;
    const double re = (wn * wn) - (w * w);
    const double im = 2.0 * zeta * wn * w;
    const double den = (re * re) + (im * im);
    const double gr = (wn * wn) * re / den;
    const double gi = -(wn * wn) * im / den;
    mag = std::hypot(gr, gi);
    phase = std::atan2(gi, gr);
}

} // namespace

TEST_SUITE("Frequency response estimator") {
    TEST_CASE("the estimator and the stepped sine of one spec spend the same samples at each frequency") {
        constexpr double                  kTs = 1e-3;
        constexpr design::SteppedSineSpec kTable{.frequencies = {50.0, 25.0, 30.0}, .cycles_per_freq = 10, .settle_cycles = 4, .blocks = 2};
        static_assert(damp::is_same_v<decltype(kTable), const design::SteppedSineSpec<3, double>>);
        constexpr auto kSine = design::stepped_sine(kTable, kTs);
        constexpr auto kFrf = design::frequency_response_estimator(kTable, kTs);
        static_assert(kSine.success && kFrf.success && !kFrf.bank && kFrf.blocks == 2);
        static_assert(kFrf.settle_samples[0] == 80 && kFrf.block_samples[0] == 100); // 4 and 5 periods of 20 samples
        static_assert(kFrf.settle_samples[1] == 160 && kFrf.block_samples[1] == 200);
        static_assert(kFrf.block_samples[2] == 167); // 5 periods of 33.3 samples, rounded
        for (std::size_t i = 0; i < 3; ++i) {
            CHECK(kSine.samples[i] == kFrf.settle_samples[i] + (2 * kFrf.block_samples[i]));
        }

        // Fed the generator's samples, the estimator completes a point exactly as the generator moves on.
        SteppedSine                excitation{kSine.as<float>()};
        FrequencyResponseEstimator frf{kFrf.as<float>()};
        static_assert(damp::is_same_v<decltype(frf), FrequencyResponseEstimator<3, float>>);
        std::size_t points = 0;
        while (!excitation.done()) {
            const std::size_t at = excitation.frequency_index();
            const float       u = excitation.step();
            if (frf.push(u, 0.5f * u)) {
                ++points;
                CHECK((excitation.done() || excitation.frequency_index() == at + 1));
                CHECK(frf.frequency_index() == at + 1);
            }
        }
        CHECK(points == 3);
        CHECK(frf.done());
        CHECK(frf.valid_count() == 3);
        CHECK(frf.point(2).magnitude == doctest::Approx(0.5f).epsilon(1e-4));
        CHECK_FALSE(frf.push(1.0f, 1.0f)); // done: nothing more to measure
        frf.reset();
        CHECK_FALSE(frf.done());
        CHECK(frf.valid_count() == 0);
        CHECK(frf.point(1).frequency == 25.0f);
    }

    TEST_CASE("H1 lock-in matches analytic first-order plant") {
        // Plant: G = 2 / (0.05 s + 1). fs = 1 kHz, pure sine in → discrete ZOH sim.
        constexpr double Ts = 0.001;
        constexpr double K = 2.0;
        constexpr double tau = 0.05;

        TransferFunction<1, 2, double> tf{
            .num = {K},
            .den = {tau, 1.0},
        };
        const auto sys_c = tf.to_state_space().value();
        const auto sys_d = *discretize(sys_c, Ts, DiscretizationMethod::ZOH);

        constexpr design::SteppedSineSpec kTable{.frequencies = {5.0, 10.0, 20.0, 40.0, 80.0}, .cycles_per_freq = 40, .settle_cycles = 10, .blocks = 2};
        SteppedSine                       excitation{design::stepped_sine(kTable, Ts)};
        FrequencyResponseEstimator        frf{design::frequency_response_estimator(kTable, Ts)};
        static_assert(damp::is_same_v<decltype(frf), FrequencyResponseEstimator<5, double>>);

        ColVec<1, double> x{};
        while (!excitation.done()) {
            const double u = excitation.step();
            // y = C x + D u; x+ = A x + B u
            const double y = (sys_d.C * x + sys_d.D * ColVec<1, double>{u})(0, 0);
            x = sys_d.A * x + sys_d.B * ColVec<1, double>{u};
            (void)frf.push(u, y);
        }
        REQUIRE(frf.done());
        for (std::size_t i = 0; i < frf.size(); ++i) {
            REQUIRE(frf.point(i).valid);
            double mag_a = 0.0;
            double ph_a = 0.0;
            discrete_siso_frf(sys_d, kTable.frequencies[i], mag_a, ph_a);
            CHECK(frf.point(i).magnitude == doctest::Approx(mag_a).epsilon(0.03));
            CHECK(frf.point(i).phase == doctest::Approx(damp::rad2deg(ph_a)).epsilon(0.05));
            CHECK(frf.point(i).coherence == doctest::Approx(1.0).epsilon(1e-6));
        }
    }

    TEST_CASE("a multi-sine's estimator measures every tone over each period of the signal") {
        constexpr double               Ts = 0.001;
        TransferFunction<1, 2, double> tf{.num = {1.0}, .den = {0.01, 1.0}};
        const auto                     sys_d = *discretize(*tf.to_state_space(), Ts, DiscretizationMethod::ZOH);

        constexpr design::MultiSineSpec kTones{.tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 1.0, .frequency = 20.0}, {.amplitude = 1.0, .frequency = 40.0}}};
        constexpr auto                  kFrf = design::frequency_response_estimator(kTones, Ts);
        static_assert(kFrf.success && kFrf.bank && kFrf.block_samples[0] == 100 && kFrf.block_samples[2] == 100); // one period of 10 Hz: 1, 2, and 4 periods
        MultiSine                  excitation{design::multi_sine(kTones, Ts)};
        FrequencyResponseEstimator frf{kFrf};
        CHECK_FALSE(frf.done());

        // The first block holds the plant's transient (τ = 10 ms): read the second.
        ColVec<1, double> x{};
        std::size_t       blocks = 0;
        for (std::size_t k = 0; k < 200; ++k) {
            const double u = excitation.step();
            const double y = (sys_d.C * x + sys_d.D * ColVec<1, double>{u})(0, 0);
            x = sys_d.A * x + sys_d.B * ColVec<1, double>{u};
            blocks += frf.push(u, y) ? std::size_t{1} : std::size_t{0};
        }
        CHECK(blocks == 2);
        CHECK(frf.done());
        CHECK(frf.valid_count() == 3);
        CHECK(frf.point(0).coherence == 0.0); // single block: γ² not measured
        for (std::size_t i = 0; i < 3; ++i) {
            double mag_a = 0.0;
            double ph_a = 0.0;
            discrete_siso_frf(sys_d, kTones.tones[i].frequency, mag_a, ph_a);
            CHECK(frf.point(i).magnitude == doctest::Approx(mag_a).epsilon(0.05));
            CHECK(frf.point(i).phase == doctest::Approx(damp::rad2deg(ph_a)).epsilon(0.08));
        }
    }

    TEST_CASE("a multi-sine's block is found, or refused, as a constant expression, inside Clang's budget") {
        constexpr double                kTs = 1e-3;
        constexpr design::MultiSineSpec kTones{.tones = {{.amplitude = 1.0, .frequency = 1.0}, {.amplitude = 1.0, .frequency = 2.3}, {.amplitude = 1.0, .frequency = 5.7}, {.amplitude = 1.0, .frequency = 13.1}, {.amplitude = 1.0, .frequency = 29.9}}};
        static_assert(design::frequency_response_estimator(kTones, kTs).block_samples[4] == 10000); // 23 periods of 2.3 Hz, 299 of 29.9 Hz
        static_assert(design::frequency_response_estimator(kTones.as<float>(), static_cast<float>(kTs)).block_samples[4] == 10000);
        // A refusal tests every count up to 2¹⁶: a tone of 33.7123 Hz holds no whole period at 1 ms, nor one of 0.01 Hz within the block
        constexpr design::MultiSineSpec kNone{.tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 1.0, .frequency = 33.7123}}};
        static_assert(design::frequency_response_estimator(kNone, kTs).status == design::DesignStatus::invalid_parameter);
        constexpr design::MultiSineSpec<2, float> kSlow{.tones = {{.amplitude = 1.0f, .frequency = 0.01f}, {.amplitude = 1.0f, .frequency = 10.0f}}};
        static_assert(design::frequency_response_estimator(kSlow, static_cast<float>(kTs)).status == design::DesignStatus::invalid_parameter);
        CHECK(design::frequency_response_estimator(kNone, kTs).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("SteppedSine walks the frequency table") {
        constexpr design::SteppedSineSpec spec{
            .frequencies = {10.0, 20.0, 40.0},
            .amplitude = 1.5,
            .cycles_per_freq = 2,
        };
        static_assert(spec.valid());
        constexpr auto design = design::stepped_sine(spec, 0.001);
        static_assert(design.success);

        SteppedSine<3, double> exc(design);
        CHECK(exc.frequency_index() == 0);
        CHECK(exc.frequency() == doctest::Approx(10.0));

        std::size_t last_idx = 0;
        int         steps = 0;
        while (!exc.done() && steps < 100000) {
            (void)exc.step();
            if (exc.frequency_index() != last_idx) {
                last_idx = exc.frequency_index();
            }
            ++steps;
        }
        CHECK(exc.done());
        CHECK(last_idx == 2);
        CHECK(steps == 200 + 100 + 50);
    }

    TEST_CASE("margins_from_frf finds the gain margin from wrapped measured phase") {
        // L = 2 / (s (s+1) (s+2)): phase −180° at ω = √2 with |L| = 1/3 → GM = 9.54 dB.
        // Measured phase is atan2-wrapped to (−180°, 180°], so it jumps from −180° to +180°
        // at the crossover instead of passing through −180°.
        constexpr std::size_t             Nf = 60;
        damp::array<FrfPoint<double>, Nf> table{};
        const double                      two_pi = 2.0 * damp::numbers::pi_v<double>;
        for (std::size_t i = 0; i < Nf; ++i) {
            const double w = 0.2 + 0.05 * static_cast<double>(i);
            const double mag = 2.0 / (w * damp::sqrt(1.0 + w * w) * damp::sqrt(4.0 + w * w));
            const double ph = -damp::numbers::pi_v<double> / 2.0 - damp::atan(w) - damp::atan(w / 2.0);
            table[i] = {w / two_pi, mag, damp::rad2deg(damp::atan2(damp::sin(ph), damp::cos(ph))), 1.0, true};
        }
        const auto m = design::margins_from_frf(table);
        REQUIRE(m.has_gain_margin);
        CHECK(m.gain_margin_db == doctest::Approx(20.0 * damp::log10(3.0)).epsilon(0.02));
        CHECK(m.phase_crossover_frequency * two_pi == doctest::Approx(damp::sqrt(2.0)).epsilon(0.02));
        REQUIRE(m.has_phase_margin);
        CHECK(m.phase_margin > 0.0);
        CHECK(m.phase_margin < 90.0);
    }

    TEST_CASE("margins_from_frf reports a negative phase margin for an unstable loop") {
        // L = 10 / (s (s+1) (s+2)): crossover phase ≈ −193°, PM ≈ −13.0° (python-control ct.margin).
        // Wrapping the phase before adding 180° read this as +347°.
        constexpr std::size_t             Nf = 120;
        damp::array<FrfPoint<double>, Nf> table{};
        const double                      two_pi = 2.0 * damp::numbers::pi_v<double>;
        for (std::size_t i = 0; i < Nf; ++i) {
            const double w = 0.5 + 0.025 * static_cast<double>(i);
            const double mag = 10.0 / (w * damp::sqrt(1.0 + w * w) * damp::sqrt(4.0 + w * w));
            const double ph = -damp::numbers::pi_v<double> / 2.0 - damp::atan(w) - damp::atan(w / 2.0);
            table[i] = {w / two_pi, mag, damp::rad2deg(damp::atan2(damp::sin(ph), damp::cos(ph))), 1.0, true};
        }
        const auto m = design::margins_from_frf(table);
        REQUIRE(m.has_phase_margin);
        CHECK(m.phase_margin == doctest::Approx(-12.997).epsilon(0.01));
        CHECK(m.gain_crossover_frequency * two_pi == doctest::Approx(1.8022).epsilon(0.01));
    }

    TEST_CASE("coherence is measured only over two or more blocks") {
        // y is noise uncorrelated with u: over one block |Y·conj(U)|² = |U|²·|Y|² for any data,
        // so the single-block γ² read 1 and passed every min_coherence gate.
        constexpr double Ts = 1e-3;
        std::uint32_t    s = 12345U;
        const auto       noise = [&s] {
            s = (s * 1664525U) + 1013904223U;
            return (static_cast<double>(s >> 8) / static_cast<double>(1U << 24)) - 0.5;
        };
        const auto measure = [&](std::size_t blocks) {
            const design::SteppedSineSpec spec{.frequencies = {50.0}, .cycles_per_freq = 10 * blocks, .blocks = blocks}; // blocks of 10 cycles
            SteppedSine                   excitation{design::stepped_sine(spec, Ts)};
            FrequencyResponseEstimator    frf{design::frequency_response_estimator(spec, Ts)};
            REQUIRE(frf.done() == false);
            while (!excitation.done()) {
                (void)frf.push(excitation.step(), noise());
            }
            REQUIRE(frf.done());
            REQUIRE(frf.point(0).valid);
            return frf.point(0).coherence;
        };
        CHECK(measure(1) == 0.0);
        CHECK(measure(8) < 0.6);
    }

    TEST_CASE_TEMPLATE("the operating point drops out, blocks of whole samples or not", T, float, double) {
        constexpr double                  Ts = 1e-3;
        constexpr design::SteppedSineSpec kTable{.frequencies = {37.0, 120.0, 333.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 20, .blocks = 2};
        const auto                        measured = [&](double u_op) {
            SteppedSine                      excitation{design::stepped_sine(kTable, Ts)};
            FrequencyResponseEstimator<3, T> frf{design::frequency_response_estimator(kTable, Ts)};
            double                           x = 2.0 * u_op;
            while (!frf.done()) {
                const double u = u_op + excitation.step();
                const double y = (0.1 * u) + x;
                x = (0.9 * x) + (0.2 * u);
                (void)frf.push(static_cast<T>(u), static_cast<T>(y));
            }
            return frf;
        };
        const auto at_zero = measured(0.0);
        for (const double u_op : {5.0, 4096.0}) { // a float at 4096 resolves 4.9e-4, 1e-3 of the excitation
            const auto frf = measured(u_op);
            for (std::size_t i = 0; i < 3; ++i) {
                REQUIRE(frf.point(i).valid);
                CHECK(static_cast<double>(frf.point(i).magnitude) == doctest::Approx(static_cast<double>(at_zero.point(i).magnitude)).epsilon(2e-3));
                CHECK(static_cast<double>(frf.point(i).phase) == doctest::Approx(static_cast<double>(at_zero.point(i).phase)).epsilon(2e-3));
            }
        }
    }

    TEST_CASE("float estimator is accurate at f/fs = 1e-4") {
        // First-order lag τ = 0.1 s at 1 Hz, fs = 10 kHz. The float Goertzel pair this replaced
        // read |G| 4 % low and the phase 1 rad off here.
        constexpr double                     Ts = 1e-4;
        constexpr double                     f = 1.0;
        const double                         a = std::exp(-Ts / 0.1);
        constexpr design::SteppedSineSpec    kTable{.frequencies = {f}, .cycles_per_freq = 20, .settle_cycles = 5, .blocks = 2};
        FrequencyResponseEstimator<1, float> frf{design::frequency_response_estimator(kTable, Ts)};
        REQUIRE(frf.sample_time() == static_cast<float>(Ts));
        double      y = 0.0;
        std::size_t k = 0;
        while (!frf.done() && k < 300000) {
            const double u = std::sin(2.0 * damp::numbers::pi_v<double> * f * static_cast<double>(k) * Ts);
            (void)frf.push(static_cast<float>(u), static_cast<float>(y));
            y = (a * y) + ((1.0 - a) * u); // y[k+1]: the plant's one-sample ZOH delay
            ++k;
        }
        CHECK(k == 250000); // 5 settling and 20 measured periods of 10 000 samples
        REQUIRE(frf.point(0).valid);
        // G(z) = (1 − a)/(z − a) at z = e^{jωTs}
        const double                w = 2.0 * damp::numbers::pi_v<double> * f * Ts;
        const damp::complex<double> G = damp::complex<double>{1.0 - a, 0.0}
                                      / (damp::complex<double>{std::cos(w), std::sin(w)} - damp::complex<double>{a, 0.0});
        CHECK(frf.point(0).magnitude == doctest::Approx(damp::abs(G)).epsilon(2e-3));
        CHECK(frf.point(0).phase == doctest::Approx(damp::rad2deg(damp::arg(G))).epsilon(5e-3));
        CHECK(frf.point(0).coherence == doctest::Approx(1.0f).epsilon(1e-3));
    }

    TEST_CASE("frequency_response_estimator refuses a table it could never measure") {
        constexpr double kTs = 1e-3;
        CHECK(design::frequency_response_estimator(design::SteppedSineSpec{.frequencies = {50.0, 600.0}}, kTs).status == design::DesignStatus::invalid_parameter); // above Nyquist
        CHECK(design::frequency_response_estimator(design::SteppedSineSpec{.frequencies = {500.0}}, kTs).status == design::DesignStatus::invalid_parameter);       // at Nyquist
        CHECK(design::frequency_response_estimator(design::SteppedSineSpec{.frequencies = {50.0}, .cycles_per_freq = 10, .blocks = 3}, kTs).status == design::DesignStatus::invalid_parameter);
        CHECK(design::frequency_response_estimator(design::SteppedSineSpec{.frequencies = {50.0}}, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::stepped_sine(design::SteppedSineSpec{.frequencies = {50.0}, .cycles_per_freq = 10, .blocks = 3}, kTs).status == design::DesignStatus::invalid_parameter);
        const design::MultiSineSpec dc{.tones = {{.amplitude = 1.0, .frequency = 0.0}, {.amplitude = 1.0, .frequency = 10.0}}};
        CHECK(design::multi_sine(dc, kTs).success);
        CHECK(design::frequency_response_estimator(dc, kTs).status == design::DesignStatus::invalid_parameter); // a tone at 0 Hz is no point
        const design::MultiSineSpec incommensurate{.tones = {{.amplitude = 1.0, .frequency = damp::numbers::pi_v<double>}}};
        CHECK(design::frequency_response_estimator(incommensurate, kTs).status == design::DesignStatus::invalid_parameter); // no period within 2¹⁶ samples
        CHECK(design::frequency_response_estimator(dc, -1.0).status == design::DesignStatus::invalid_sample_time);

        FrequencyResponseEstimator<2, double> none{};
        CHECK(none.done());
        CHECK_FALSE(none.push(1.0, 1.0));
        FrequencyResponseEstimator<2, double> refused{design::frequency_response_estimator(design::SteppedSineSpec{.frequencies = {50.0, 600.0}}, kTs)};
        CHECK(refused.done());
        CHECK_FALSE(refused.push(1.0, 1.0));
    }
}

TEST_SUITE("Mode extractor") {
    TEST_CASE("recovers underdamped second-order resonance from analytic FRF") {
        // G = wn² / (s² + 2ζwn s + wn²), fn = 25 Hz, ζ = 0.05
        constexpr double fn = 25.0;
        constexpr double wn = 2.0 * damp::numbers::pi_v<double> * fn;
        constexpr double zeta = 0.05;

        constexpr std::size_t             Nf = 41;
        damp::array<FrfPoint<double>, Nf> table{};
        // Dense log-ish grid around the resonance: 5..80 Hz
        for (std::size_t i = 0; i < Nf; ++i) {
            const double f = 5.0 + static_cast<double>(i) * (75.0 / static_cast<double>(Nf - 1));
            double       mag = 0.0;
            double       ph = 0.0;
            second_order_analytic(wn, zeta, f, mag, ph);
            table[i] = FrfPoint<double>{f, mag, damp::rad2deg(ph), 1.0, true};
        }

        const auto modes = design::extract_modes<2>(table);
        REQUIRE(modes.success);
        REQUIRE(modes.count >= 1);
        CHECK(modes.modes[0].frequency == doctest::Approx(fn).epsilon(0.08));
        // Half-power on a discrete grid is approximate for light damping.
        CHECK(modes.modes[0].damping_ratio == doctest::Approx(zeta).epsilon(0.35));
        CHECK(modes.modes[0].valid);
        CHECK(modes.modes[0].gain > 1.0);
    }

    TEST_CASE("extract_modes is constexpr on a tiny table") {
        constexpr bool ok = []() consteval {
            damp::array<FrfPoint<double>, 5> table{};
            // Synthetic triangle peak at 30 Hz.
            table[0] = {10.0, 0.5, 0.0, 1.0, true};
            table[1] = {20.0, 1.0, 0.0, 1.0, true};
            table[2] = {30.0, 2.0, 0.0, 1.0, true};
            table[3] = {40.0, 1.0, 0.0, 1.0, true};
            table[4] = {50.0, 0.5, 0.0, 1.0, true};
            design::ModeExtractorSpec<double> cfg{};
            cfg.require_damping_ratio = false; // coarse 5-point table
            const auto modes = design::extract_modes<1>(table, cfg);
            return modes.success && modes.modes[0].frequency == 30.0
                && modes.modes[0].kind == FrfFeatureKind::Peak;
        }();
        static_assert(ok);
        CHECK(ok);
    }

    TEST_CASE("extract_valleys and extract_frf_features are constexpr on a tiny table: a peak at 20 Hz, a valley at 40 Hz") {
        static_assert([] {
            const damp::array<FrfPoint<double>, 5> table{{{10.0, 1.0, 0.0, 1.0, true}, {20.0, 3.0, 0.0, 1.0, true}, {30.0, 1.0, 0.0, 1.0, true}, {40.0, 0.2, 0.0, 1.0, true}, {50.0, 1.0, 0.0, 1.0, true}}};
            design::ModeExtractorSpec<double>      cfg{};
            cfg.require_damping_ratio = false; // a coarse table
            const auto valleys = design::extract_valleys<1>(table, cfg);
            const auto both = design::extract_frf_features<1, 1>(table, cfg);
            return valleys.success && valleys.modes[0].frequency == 40.0 && both.success && both.peak_count == 1 && both.valley_count == 1
                && both.peaks[0].frequency == 20.0 && both.peaks[0].kind == FrfFeatureKind::Peak && both.valleys[0].frequency == 40.0 && both.valleys[0].kind == FrfFeatureKind::Valley;
        }());
    }

    TEST_CASE("margins_from_frf is constexpr on a tiny table") {
        // |L| crosses 1 two thirds of the way from 1 Hz to 2 Hz, at −130°; ∠L crosses −180° halfway from 2 Hz to 3 Hz, at |L| = 0.375.
        constexpr auto m = design::margins_from_frf(damp::array<FrfPoint<double>, 3>{{{1.0, 2.0, -90.0, 1.0, true}, {2.0, 0.5, -150.0, 1.0, true}, {3.0, 0.25, -210.0, 1.0, true}}});
        static_assert(m.success && m.has_phase_margin && m.has_gain_margin);
        static_assert(damp::abs(m.phase_margin - 50.0) < 1e-9 && damp::abs(m.gain_crossover_frequency - (5.0 / 3.0)) < 1e-9);
        static_assert(damp::abs(m.gain_margin_db + (20.0 * damp::log10(0.375))) < 1e-9 && damp::abs(m.phase_crossover_frequency - 2.5) < 1e-9);
    }

    TEST_CASE("extract_valleys finds a synthetic anti-resonance") {
        damp::array<FrfPoint<double>, 7> table{};
        // Magnitude dips at 40 Hz.
        const double freqs[] = {10, 20, 30, 40, 50, 60, 70};
        const double mags[] = {1.0, 0.9, 0.5, 0.1, 0.5, 0.9, 1.0};
        for (std::size_t i = 0; i < 7; ++i) {
            table[i] = {freqs[i], mags[i], 0.0, 1.0, true};
        }
        design::ModeExtractorSpec<double> cfg{};
        cfg.require_damping_ratio = false;
        cfg.min_prominence = 0.05;
        const auto valleys = design::extract_valleys<2>(table, cfg);
        REQUIRE(valleys.success);
        CHECK(valleys.modes[0].frequency == doctest::Approx(40.0));
        CHECK(valleys.modes[0].kind == FrfFeatureKind::Valley);
    }

    TEST_CASE("margins_from_frf recovers PM of a first-order loop shape") {
        // L = K / (j w tau) style table: |L|=K/(w tau), phase = -90°
        // Gain crossover when K/(w tau)=1 → w = K/tau
        constexpr double                  K = 10.0;
        constexpr double                  tau = 0.1;
        constexpr std::size_t             Nf = 20;
        damp::array<FrfPoint<double>, Nf> table{};
        for (std::size_t i = 0; i < Nf; ++i) {
            const double f = 1.0 + static_cast<double>(i) * 2.0; // 1..39 Hz
            const double w = 2.0 * damp::numbers::pi_v<double> * f;
            const double mag = K / (w * tau);
            table[i] = {f, mag, -90.0, 1.0, true};
        }
        const auto m = design::margins_from_frf(table);
        REQUIRE(m.has_phase_margin);
        // PM = 180 + (-90) = 90°
        CHECK(m.phase_margin == doctest::Approx(90.0).epsilon(0.05));
        const double f_c_expect = (K / tau) / (2.0 * damp::numbers::pi_v<double>);
        CHECK(m.gain_crossover_frequency == doctest::Approx(f_c_expect).epsilon(0.15));
    }
}

TEST_SUITE("Goertzel FRF accessors") {
    TEST_CASE("real/imag match magnitude/phase") {
        const double      fs = 1000.0;
        const double      f = 50.0;
        const std::size_t N = 200;
        Goertzel<double>  g(f, 1.0 / fs, N);
        for (std::size_t k = 0; k < N; ++k) {
            g.push(std::cos(2.0 * damp::numbers::pi_v<double> * f * static_cast<double>(k) / fs));
        }
        REQUIRE(g.complete());
        CHECK(std::hypot(g.real(), g.imag()) == doctest::Approx(g.magnitude()).epsilon(1e-12));
        CHECK(std::atan2(g.imag(), g.real()) == doctest::Approx(g.phase()).epsilon(1e-12));
    }
}

TEST_SUITE("observable canonical form") {
    TEST_CASE("the dual realization has the same response and is observable") {
        // G(s) = (s + 2) / (s³ + 3s² + 3s + 1), strictly proper
        const TransferFunction<2, 4> G{.num = {1.0, 2.0}, .den = {1.0, 3.0, 3.0, 1.0}};
        const auto                   ccf = G.to_controllable_canonical_form();
        const auto                   ocf = G.to_observable_canonical_form();
        REQUIRE(ccf.has_value());
        REQUIRE(ocf.has_value());
        // structure: A_o = A_cᵀ, B_o = C_cᵀ, C_o = B_cᵀ
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                CHECK(ocf->A(i, j) == ccf->A(j, i));
            }
            CHECK(ocf->B(i, 0) == ccf->C(0, i));
            CHECK(ocf->C(0, i) == ccf->B(i, 0));
        }
        CHECK(ocf->A(0, 2) == doctest::Approx(-1.0)); // −den[3]/den[0] in the last column
        CHECK(ocf->A(1, 0) == 1.0);                   // shift structure below the diagonal
        CHECK(stability::is_observable(ocf->A, ocf->C));
        CHECK(stability::is_controllable(ccf->A, ccf->B));
        for (double w : {0.1, 0.7, 3.0}) {
            const auto gc = eval_frf(*ccf, damp::complex<double>{0.0, w});
            const auto go = eval_frf(*ocf, damp::complex<double>{0.0, w});
            REQUIRE(gc.has_value());
            REQUIRE(go.has_value());
            CHECK(((*go)(0, 0) - (*gc)(0, 0)).abs() <= 1e-12 * (*gc)(0, 0).abs());
            const damp::complex<double> s{0.0, w};
            const auto                  ref = (s + 2.0) / (s * s * s + s * s * 3.0 + s * 3.0 + 1.0);
            CHECK(((*gc)(0, 0) - ref).abs() <= 1e-12 * ref.abs());
        }
    }

    TEST_CASE("biproper: feedthrough and reduced numerator carry over") {
        const TransferFunction<3, 3> G{.num = {2.0, 0.5, 1.0}, .den = {1.0, 1.0, 4.0}}; // (2s² + 0.5s + 1)/(s² + s + 4)
        const auto                   ocf = G.to_observable_canonical_form();
        REQUIRE(ocf.has_value());
        CHECK(ocf->D(0, 0) == doctest::Approx(2.0));
        const auto g = eval_frf(*ocf, damp::complex<double>{0.0, 1.5});
        REQUIRE(g.has_value());
        // direct evaluation of the rational function at s = 1.5j
        const damp::complex<double> s{0.0, 1.5};
        const auto                  ref = (s * s * 2.0 + s * 0.5 + 1.0) / (s * s + s + 4.0);
        CHECK(((*g)(0, 0) - ref).abs() <= 1e-12 * ref.abs());
    }

    TEST_CASE("FrequencyResponseEstimator ticks in a constant expression") {
        static_assert([] {
            constexpr design::SteppedSineSpec kSine{.frequencies = {10.0, 20.0}, .cycles_per_freq = 2};
            SteppedSine                       excitation{design::stepped_sine(kSine, 0.005)};
            FrequencyResponseEstimator        frf{design::frequency_response_estimator(kSine, 0.005)};
            while (!excitation.done()) {
                const double u = excitation.step();
                static_cast<void>(frf.push(u, 0.5 * u));
            }
            return frf.done() && damp::abs(frf.point(0).magnitude - 0.5) < 1e-9 && damp::abs(frf.point(1).magnitude - 0.5) < 1e-9;
        }());
    }
}

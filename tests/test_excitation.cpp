// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/identification/excitation.hpp"
#include "damp/math/math.hpp"
#include "nonfinite.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

} // namespace

TEST_SUITE("Excitation Design") {
    TEST_CASE("chirp config validates and converts") {
        constexpr design::ChirpSpec<double> cfg{
            .amplitude = 2.0,
            .start_frequency = 1.0,
            .end_frequency = 10.0,
            .duration = 3.0,
            .mode = design::ChirpMode::Linear,
        };
        static_assert(cfg.valid());

        constexpr auto chirp = design::chirp(cfg);
        static_assert(chirp.success);

        constexpr auto chirp_f = damp::as<float>(chirp);
        static_assert(chirp_f.success);
        static_assert(chirp_f.spec.amplitude == 2.0f);
        static_assert(chirp_f.spec.mode == design::ChirpMode::Linear);
    }

    TEST_CASE("chirp log mode rejects non-positive endpoints") {
        constexpr design::ChirpSpec<double> cfg{
            .amplitude = 1.0,
            .start_frequency = 0.0,
            .end_frequency = 10.0,
            .duration = 1.0,
            .mode = design::ChirpMode::Log,
        };
        static_assert(!cfg.valid());

        constexpr auto chirp = design::chirp(cfg);
        static_assert(!chirp.success);
    }

    TEST_CASE("prbs config reports period") {
        constexpr design::PRBSSpec<double> cfg{
            .amplitude = 1.0,
            .lfsr_order = 5,
            .clock_period = 0.1,
            .seed = 0x1u,
        };
        static_assert(cfg.valid());

        constexpr auto prbs = design::prbs(cfg, 0.1);
        static_assert(prbs.success);
        static_assert(prbs.period_bits == 31);
    }

    TEST_CASE("step train config validates") {
        constexpr design::StepTrainSpec<double> good{
            .amplitude = 1.0,
            .hold = 0.1,
            .cycles = 2,
        };
        static_assert(good.valid());

        constexpr design::StepTrainSpec<double> bad{
            .amplitude = 1.0,
            .hold = 0.1,
            .cycles = 0,
        };
        static_assert(!bad.valid());
    }

    TEST_CASE("ramp config validates") {
        constexpr design::RampSpec<double> good{
            .target = -1.0,
            .rate = 2.0,
            .hold_at_end = 0.2,
        };
        static_assert(good.valid());

        constexpr design::RampSpec<double> bad{
            .target = 1.0,
            .rate = 0.0,
            .hold_at_end = 0.2,
        };
        static_assert(!bad.valid());
    }

    TEST_CASE("multi-sine validates and converts") {
        constexpr design::MultiSineSpec cfg{.tones = {{.amplitude = 1.0, .frequency = 1.0}, {.amplitude = 0.5, .frequency = 2.0}}};
        static_assert(damp::is_same_v<decltype(cfg), const design::MultiSineSpec<2, double>>); // the count from the braces
        static_assert(cfg.valid());

        constexpr auto ms = design::multi_sine(cfg);
        static_assert(ms.success);

        constexpr auto ms_f = damp::as<float>(ms);
        static_assert(ms_f.spec.tones[0].amplitude == 1.0f);
        static_assert(ms_f.spec.tones[1].frequency == 2.0f);
    }
} // TEST_SUITE

TEST_SUITE("Excitation Runtime") {
    TEST_CASE("linear chirp with constant frequency matches sine samples") {
        constexpr design::ChirpSpec<double> cfg{
            .amplitude = 1.0,
            .start_frequency = 1.0,
            .end_frequency = 1.0,
            .duration = 1.0,
            .mode = design::ChirpMode::Linear,
        };
        constexpr auto design = design::chirp(cfg, 0.1);
        Chirp<double>  chirp(design);

        CHECK(chirp.step(0.0) == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(chirp.step(0.25) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(chirp.done(1.0));

        (void)chirp.step();
        CHECK(chirp.time() == doctest::Approx(0.1).epsilon(1e-12));
        chirp.reset();
        CHECK(chirp.time() == doctest::Approx(0.0).epsilon(1e-12));
    }

    TEST_CASE("step train alternates sign and ends after configured cycles") {
        constexpr design::StepTrainSpec<double> cfg{
            .amplitude = 2.0,
            .hold = 0.1,
            .cycles = 2,
        };
        constexpr auto    design = design::step_train(cfg, 0.1);
        StepTrain<double> st(design);

        CHECK(st.step(0.05) == doctest::Approx(2.0));
        CHECK(st.step(0.15) == doctest::Approx(-2.0));
        CHECK(st.step(0.25) == doctest::Approx(2.0));
        CHECK(st.step(0.35) == doctest::Approx(-2.0));
        CHECK(st.done(0.4));
        CHECK(st.step(0.41) == doctest::Approx(0.0));
    }

    TEST_CASE("ramp follows slew rate and then holds target") {
        constexpr design::RampSpec<double> cfg{
            .target = -1.0,
            .rate = 2.0,
            .hold_at_end = 0.2,
        };
        constexpr auto design = design::ramp(cfg, 0.1);
        Ramp<double>   ramp(design);

        CHECK(ramp.ramp_duration() == doctest::Approx(0.5).epsilon(1e-12));
        CHECK(ramp.step(0.25) == doctest::Approx(-0.5).epsilon(1e-12));
        CHECK(ramp.step(0.75) == doctest::Approx(-1.0).epsilon(1e-12));
        CHECK_FALSE(ramp.done(0.69));
        CHECK(ramp.done(0.71)); // not at 0.5 + 0.2 itself, which rounds either way
    }

    TEST_CASE("multi-sine sums tones") {
        constexpr design::MultiSineSpec cfg{.tones = {{.amplitude = 1.0, .frequency = 1.0}, {.amplitude = 0.5, .frequency = 2.0}}};
        static_assert(damp::is_same_v<decltype(cfg), const design::MultiSineSpec<2, double>>); // the count from the braces
        constexpr auto       design = design::multi_sine(cfg, 0.1);
        MultiSine<2, double> ms(design);

        CHECK(ms.step(0.0) == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(ms.step(0.25) == doctest::Approx(1.0).epsilon(1e-6));
        CHECK_FALSE(ms.done());
    }

    TEST_CASE("prbs is reproducible and supports time-based sampling") {
        constexpr design::PRBSSpec<float> cfg{
            .amplitude = 1.0f,
            .lfsr_order = 5,
            .clock_period = 0.1f,
            .seed = 0x1u,
        };
        constexpr auto design = design::prbs(cfg, 0.1f);

        PRBS<float> seq_a(design);
        PRBS<float> seq_b(design);

        for (int i = 0; i < 40; ++i) {
            CHECK(seq_a.step() == doctest::Approx(seq_b.step()));
        }

        PRBS<float> seq_t(design);
        for (int i = 0; i < 10; ++i) {
            const float t = static_cast<float>(i) * cfg.clock_period;
            CHECK(seq_t.step(t) == doctest::Approx(seq_b.step(t)));
        }

        CHECK(seq_t.done(static_cast<float>(design.period_bits) * cfg.clock_period));
    }

    TEST_CASE("prbs order-5 covers all non-zero states exactly once per period") {
        constexpr design::PRBSSpec<float> cfg{
            .amplitude = 1.0f,
            .lfsr_order = 5,
            .clock_period = 0.1f,
            .seed = 0x1u,
        };
        constexpr auto design = design::prbs(cfg, cfg.clock_period);

        PRBS<float>          seq(design);
        std::array<bool, 32> seen{};

        for (std::size_t i = 0; i < design.period_bits; ++i) {
            const std::uint32_t s = seq.state();
            REQUIRE(s > 0u);
            REQUIRE(s < seen.size());
            CHECK_FALSE(seen[s]);
            seen[s] = true;
            (void)seq.step();
        }

        CHECK(seq.done());
        CHECK(seq.state() == (cfg.seed & 0x1Fu));
    }

    TEST_CASE("Log chirp phase matches the closed-form integral") {
        design::ChirpSpec<double> cfg{};
        cfg.start_frequency = 1.0;
        cfg.end_frequency = 100.0;
        cfg.duration = 2.0;
        cfg.mode = design::ChirpMode::Log;
        const Chirp<double> c(design::chirp(cfg));
        const double        beta = std::log(100.0) / 2.0;
        const double        t = 1.3;
        const double        ph = 2.0 * pi * (std::exp(beta * t) - 1.0) / beta;
        CHECK(c.step(t) == doctest::Approx(std::sin(ph)).epsilon(1e-9));
    }

    TEST_CASE("PRBS step(t) at a huge time stays periodic and in range") {
        design::PRBSSpec<double> cfg{};
        cfg.lfsr_order = 5;
        cfg.clock_period = 1.0;
        const PRBS<double> p(design::prbs(cfg, 1.0));
        const double       period = 31.0;
        CHECK(p.step(3.0) == p.step(3.0 + period * 1e6));
        CHECK(std::abs(p.step(1e30)) == doctest::Approx(1.0));
    }

    TEST_CASE_TEMPLATE("a PRBS chip of whole samples lasts that many, whatever the sum of the periods rounds to", T, float, double) {
        for (const int per_chip : {3, 7, 10, 30, 100}) {
            CAPTURE(per_chip);
            const T    Ts = static_cast<T>(1e-3);
            const auto design = design::prbs(design::PRBSSpec<T>{.amplitude = T{1}, .lfsr_order = 5, .clock_period = static_cast<T>(per_chip * 1e-3)}, Ts);
            REQUIRE(design.success);
            PRBS<T> p{design};
            int     samples = 0;
            while (!p.done() && samples < 10000) {
                static_cast<void>(p.step());
                ++samples;
            }
            CHECK(samples == 31 * per_chip);
        }
    }

    TEST_CASE("a PRBS with no design is done and gives 0, as the other signals are (#516)") {
        //! done() was false for ever, and step(t) gave the default configuration's level.
        PRBS<float> none{};
        CHECK(none.done());
        CHECK(none.done(0.0F));
        CHECK(none.step() == 0.0F);
        CHECK(none.step(0.5F) == 0.0F);
        const design::PRBSSpec<float> fast{.amplitude = 1.0F, .lfsr_order = 5, .clock_period = 0.01F, .seed = 1u};
        PRBS<float>                   failed{design::prbs(fast, 0.1F)}; // Ts past the chip: the configuration is sound, the design is not
        CHECK(failed.done());
        CHECK(failed.step(0.5F) == 0.0F);
        none = PRBS<float>{design::prbs(fast, 0.01F)};
        CHECK_FALSE(none.done());
        CHECK(damp::abs(none.step()) == 1.0F);
    }

    TEST_CASE("PRBS feedback masks are maximal length") {
        for (std::size_t order = 2; order <= 16; ++order) {
            std::uint32_t s = 1u;
            std::size_t   n = 0;
            do {
                s = damp::detail::prbs_advance(s, order);
                ++n;
            } while (s != 1u && n < (std::size_t{1} << order));
            CHECK(n == (std::size_t{1} << order) - 1);
        }
    }
} // TEST_SUITE

TEST_SUITE("Excitation Impulse / Step / Schroeder") {
    TEST_CASE("Impulse emits width samples then done") {
        constexpr auto d = design::impulse(
            design::ImpulseSpec<double>{
                .amplitude = 3.0,
                .width = 2e-3,
            },
            1e-3
        );
        static_assert(d.success);
        static_assert(d.width_samples == 2);
        Impulse<double> imp(d);
        CHECK(imp.step() == doctest::Approx(3.0));
        CHECK(imp.step() == doctest::Approx(3.0));
        CHECK(imp.done());
        CHECK(imp.step() == doctest::Approx(0.0));
        imp.reset();
        CHECK_FALSE(imp.done());
        CHECK(imp.step() == doctest::Approx(3.0));

        // From a design in another scalar, as its siblings: converted, and deduced from the result.
        Impulse<float> narrow = d;
        CHECK(narrow.step() == 3.0f);
        Impulse deduced{d.as<float>()};
        static_assert(damp::is_same_v<decltype(deduced), Impulse<float>>);
        CHECK(deduced.step() == 3.0f);
    }

    TEST_CASE("Impulse width is a time, rounded to whole samples, at least one") {
        const auto width = [](double w, double ts) { return design::impulse(design::ImpulseSpec<double>{.width = w}, ts); };
        CHECK(width(3e-3, 1e-3).width_samples == 3); // 3e-3/1e-3 rounds below 3 in double: read as 3
        CHECK(width(3e-3, 0.5e-3).width_samples == 6);
        CHECK(width(1.4e-3, 1e-3).width_samples == 1);
        CHECK(width(1.6e-3, 1e-3).width_samples == 2);
        CHECK(width(0.0, 1e-3).width_samples == 1); // the default: a unit sample pulse
        CHECK(width(0.2e-3, 1e-3).width_samples == 1);
        CHECK(width(-1e-3, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(width(1e-3, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::impulse(design::ImpulseSpec<double>{.amplitude = damp::test::runtime_nan<double>()}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(design::impulse(design::ImpulseSpec<double>{.width = damp::test::runtime_nan<double>()}, 1e-3).status == design::DesignStatus::invalid_parameter);
        const auto f = width(2e-3, 1e-3).as<float>();
        CHECK(f.width_samples == 2);
        CHECK(f.Ts == 1e-3f);
    }

    TEST_CASE("timed Step ends after min_hold") {
        constexpr auto d = design::step(design::StepSpec<double>{
                                            .amplitude = 1.5,
                                            .min_hold = 0.1,
                                            .max_hold = 1.0,
                                            .settle_rate_tol = 0.0,
                                        },
                                        0.05);
        static_assert(d.success);
        Step<double> st(d);
        CHECK(st.step() == doctest::Approx(1.5));
        CHECK_FALSE(st.done());
        CHECK(st.step() == doctest::Approx(1.5)); // t=0.10
        CHECK(st.done());
        CHECK(st.settled());
    }

    TEST_CASE("Step settle detection ends early when quiet") {
        auto         d = design::step(design::StepSpec<double>{
                                          .amplitude = 1.0,
                                          .min_hold = 0.05,
                                          .max_hold = 5.0,
                                          .settle_rate_tol = 0.1,
                                          .confirm_time = 0.1,
                                      },
                                      0.05);
        Step<double> st(d);
        // Ramp y then hold constant → rate 0 after min hold.
        for (int k = 0; k < 20 && !st.done(); ++k) {
            (void)st.step();
            const double y = (k < 2) ? static_cast<double>(k) : 1.0;
            st.observe(y);
        }
        CHECK(st.done());
        CHECK(st.settled());
        CHECK(st.time() < 1.0);
    }

    TEST_CASE("Schroeder phases: first tone 0, second -360°/N") {
        design::MultiSineSpec<4, double> cfg{};
        for (std::size_t i = 0; i < 4; ++i) {
            cfg.tones[i] = {1.0, 1.0 + static_cast<double>(i), 0.0};
        }
        cfg = design::with_schroeder_phases(cfg);
        CHECK(cfg.tones[0].phase == doctest::Approx(0.0).epsilon(1e-12));
        // n=2: −180° * 2 * 1 / 4 = −90°
        CHECK(cfg.tones[1].phase == doctest::Approx(-90.0).epsilon(1e-12));

        design::MultiSineSpec<4, double> cfg2{};
        for (std::size_t i = 0; i < 4; ++i) {
            cfg2.tones[i] = {1.0, 1.0 + static_cast<double>(i), 99.0};
        }
        const auto s = design::schroeder_multi_sine(cfg2);
        CHECK(s.success);
        CHECK(s.spec.tones[0].phase == doctest::Approx(0.0));
        // The Schroeder helper carries the step() clock like multi_sine.
        CHECK(design::schroeder_multi_sine(cfg2, 0.01).Ts == 0.01);
        CHECK_FALSE(design::schroeder_multi_sine(cfg2, -0.01).success);

        constexpr design::MultiSineSpec<2, double> two{.tones = {{1.0, 1.0, 99.0}, {1.0, 2.0, 99.0}}};
        static_assert(design::with_schroeder_phases(two).tones[0].phase == 0.0 && design::with_schroeder_phases(two).tones[1].phase == -180.0);
        static_assert(design::schroeder_multi_sine(two, 0.01).success && design::schroeder_multi_sine(two, 0.01).spec.tones[1].phase == -180.0);
    }

    TEST_CASE("the design carries the step() clock; an invalid one is refused") {
        constexpr design::ChirpSpec<double> cfg{.amplitude = 1.0, .start_frequency = 1.0, .end_frequency = 10.0, .duration = 1.0};
        static_assert(design::chirp(cfg).success);          // absolute-time step(t) only
        static_assert(design::chirp(cfg, 0.01).Ts == 0.01); // the runtime ticks at 10 ms
        static_assert(!design::chirp(cfg, -0.01).success);
        constexpr design::PRBSSpec<double> pcfg{.amplitude = 1.0, .lfsr_order = 5, .clock_period = 0.1, .seed = 0x1u};
        static_assert(!design::prbs(pcfg, 0.0).success); // PRBS steps on its clock: Ts > 0
        CHECK(design::prbs(pcfg, 0.1).success);
    }

    TEST_CASE("SteppedSine and Step need a positive Ts") {
        // Neither has an absolute-time step(t): with Ts = 0 their step() never advanced, so a
        // successful design emitted a constant forever and done() never became true.
        constexpr design::SteppedSineSpec scfg{.frequencies = {10.0, 20.0}};
        static_assert(!design::stepped_sine(scfg, 0.0).success);
        static_assert(design::stepped_sine(scfg, 0.001).success);
        constexpr design::StepSpec<double> stcfg{.amplitude = 1.0, .min_hold = 0.1, .max_hold = 1.0};
        static_assert(!design::step(stcfg, 0.0).success);
        static_assert(design::step(stcfg, 0.01).success);
    }

    TEST_CASE("designs that know Ts refuse tones at or above Nyquist, and PRBS chips shorter than a sample") {
        constexpr double                    Ts = 1e-3; // Nyquist 500 Hz
        constexpr design::ChirpSpec<double> ccfg{.start_frequency = 10.0, .end_frequency = 600.0};
        static_assert(!design::chirp(ccfg, Ts).success);
        static_assert(design::chirp(ccfg).success); // absolute-time step(t) only: no sample rate to alias against
        static_assert(design::chirp(design::ChirpSpec<double>{.start_frequency = 10.0, .end_frequency = 400.0}, Ts).success);
        constexpr design::MultiSineSpec mcfg{.tones = {{.amplitude = 1.0, .frequency = 50.0}, {.amplitude = 1.0, .frequency = 500.0}}};
        static_assert(!design::multi_sine(mcfg, Ts).success);
        static_assert(!design::stepped_sine(design::SteppedSineSpec{.frequencies = {50.0, 700.0}}, Ts).success);
        constexpr design::PRBSSpec<double> pcfg{.amplitude = 1.0, .lfsr_order = 5, .clock_period = 0.5e-3, .seed = 0x1u};
        static_assert(!design::prbs(pcfg, Ts).success);
        static_assert(design::prbs(pcfg, 0.5e-3).success);
    }

    TEST_CASE("Chirp emits 0 once the sweep is done") {
        // step(t) used to clamp t to the duration, holding A·sin(φ(T)) as a DC step after the sweep.
        constexpr design::ChirpSpec<double> cfg{.amplitude = 1.0, .start_frequency = 1.0, .end_frequency = 10.0, .duration = 1.05};
        Chirp<double>                       c(design::chirp(cfg, 1e-3));
        while (!c.done()) {
            (void)c.step();
        }
        CHECK(c.step() == 0.0);
        CHECK(c.step() == 0.0);
        CHECK(c.step(1.05) == 0.0);
        CHECK(c.step(2.0) == 0.0);
    }

    TEST_CASE("float generators keep time by sample count, not by summing Ts") {
        // t += Ts in float ran 6 ms ahead after 10 s at 10 kHz (MultiSine off by up to 1.67 there) and
        // froze once ulp(t) exceeded 2·Ts.
        constexpr float                 Ts = 1e-4f;
        constexpr design::MultiSineSpec mcfg{.tones = {design::Tone{.amplitude = 1.0f, .frequency = 50.0f}}}; // MultiSineSpec<1, float>
        MultiSine<1, float>             ms(design::multi_sine(mcfg, Ts));
        Chirp<float>                    c(design::chirp(design::ChirpSpec<float>{.start_frequency = 50.0f, .end_frequency = 50.0f, .duration = 20.0f}, Ts));
        double                          worst = 0.0;
        for (std::size_t k = 0; k < 100000; ++k) {
            const double exact = std::sin(2.0 * pi * 50.0 * static_cast<double>(k) * 1e-4);
            worst = std::fmax(worst, std::fabs(static_cast<double>(ms.step()) - exact));
            (void)c.step();
        }
        CHECK(worst < 0.05);
        CHECK(c.time() == doctest::Approx(10.0f).epsilon(1e-6));
    }

    TEST_CASE("every test signal ticks in a constant expression, on its clock and at a time given") {
        static constexpr double kTs = 0.01;
        static_assert([] {
            Chirp chirp{design::chirp(design::ChirpSpec{.amplitude = 2.0, .start_frequency = 1.0, .end_frequency = 5.0, .duration = 0.05}, kTs)};
            while (!chirp.done()) {
                if (damp::abs(chirp.step()) > 2.0) {
                    return false;
                }
            }
            return chirp.step() == 0.0 && damp::abs(chirp.step(0.02)) <= 2.0;
        }());
        static_assert([] {
            Impulse impulse{design::impulse(design::ImpulseSpec{.amplitude = 3.0, .width = 2.0 * kTs}, kTs)};
            return impulse.step() == 3.0 && impulse.step() == 3.0 && impulse.step() == 0.0;
        }());
        static_assert([] {
            MultiSine    tones{design::multi_sine(design::MultiSineSpec{.tones = {{.amplitude = 1.0, .frequency = 1.0}, {.amplitude = 0.5, .frequency = 2.0}}}, kTs)};
            const double first = tones.step();
            return test::within_ulps(first, tones.step(0.0)) && damp::abs(tones.step()) <= 1.5;
        }());
        static_assert([] {
            PRBS   prbs{design::prbs(design::PRBSSpec{.amplitude = 1.0, .lfsr_order = 5, .clock_period = kTs, .seed = 0x1U}, kTs)};
            double sum = 0.0;
            for (int k = 0; k < 31; ++k) {
                sum += prbs.step();
            }
            return damp::abs(sum) == 1.0 && damp::abs(prbs.step(0.05)) == 1.0; // a maximal sequence: one more of one level than of the other
        }());
        static_assert([] {
            Ramp ramp{design::ramp(design::RampSpec{.target = -1.0, .rate = 10.0, .hold_at_end = 0.2}, kTs)};
            static_cast<void>(ramp.step());
            return ramp.step() < 0.0 && ramp.step(0.15) == -1.0;
        }());
        static_assert([] {
            Step step{design::step(design::StepSpec{.amplitude = 1.5, .min_hold = 2.0 * kTs, .max_hold = 1.0, .settle_rate_tol = 0.01}, kTs)};
            int  ticks = 0;
            for (; !step.done() && ticks < 100; ++ticks) {
                static_cast<void>(step.step());
                step.observe(1.0); // the output rests
            }
            return step.settled() && ticks < 100;
        }());
        static_assert([] {
            StepTrain train{design::step_train(design::StepTrainSpec{.amplitude = 2.0, .hold = kTs, .cycles = 2}, kTs)};
            return train.step() == 2.0 && train.step() == -2.0 && train.step(0.5 * kTs) == 2.0;
        }());
        static_assert([] {
            SteppedSine sine{design::stepped_sine(design::SteppedSineSpec{.frequencies = {10.0, 20.0}, .amplitude = 1.5, .cycles_per_freq = 1}, kTs)};
            int         ticks = 0;
            for (; !sine.done(); ++ticks) {
                if (damp::abs(sine.step()) > 1.5) {
                    return false;
                }
            }
            return ticks == 10 + 5;
        }());
    }
}

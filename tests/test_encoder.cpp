// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/encoder/axis_position.hpp"
#include "damp/encoder/quadrature.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/encoder/unwrap.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/split_real.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/colvec.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;

namespace {

/** A tracker of bandwidth @p bw [rad/s] certified at a reading every @p Ts, from @p x0 [counts, counts/s]. */
template<typename T>
EncoderTracker<T> tracker_at(T bw, T Ts = static_cast<T>(1e-4), ColVec<2, T> x0 = {}) {
    return EncoderTracker<T>{design::encoder_tracker<T>({.bandwidth = bw}, Ts, design::InitialEstimate<2, T>{{x0(0), x0(1)}})};
}

} // namespace

namespace {
// Quadrature cycles in (A, B), each starting and ending at state 00 so repeated
// cycles chain cleanly from the 00 state drive() starts a new decoder at.
// Forward: 00 -> 01 -> 11 -> 10 -> 00.
constexpr std::array<damp::pair<bool, bool>, 4> kForward{{{false, true}, {true, true}, {true, false}, {false, false}}};
// Reverse: 00 -> 10 -> 11 -> 01 -> 00.
constexpr std::array<damp::pair<bool, bool>, 4> kReverse{{{true, false}, {true, true}, {false, true}, {false, false}}};

template<typename Dec>
constexpr void drive(Dec& d, const std::array<damp::pair<bool, bool>, 4>& seq, int cycles) {
    d.update(false, false);
    for (int c = 0; c < cycles; ++c) {
        for (const auto& s : seq) {
            d.update(s.first, s.second);
        }
    }
}
} // namespace

TEST_SUITE("Quadrature encoder & speed") {
    TEST_CASE("X4 counts every edge, both directions") {
        QuadratureDecoder fwd{QuadMode::X4};
        drive(fwd, kForward, 3);
        CHECK(fwd.position() == 12); // 4 edges * 3 cycles

        QuadratureDecoder rev{QuadMode::X4};
        drive(rev, kReverse, 3);
        CHECK(rev.position() == -12);
    }

    TEST_CASE("X1 counts one detent per cycle") {
        QuadratureDecoder x1{QuadMode::X1};
        drive(x1, kForward, 5);
        CHECK(x1.position() == 5);
    }

    TEST_CASE("X2 counts two edges per cycle") {
        QuadratureDecoder x2{QuadMode::X2};
        drive(x2, kForward, 5);
        CHECK(x2.position() == 10);
    }

    TEST_CASE("the first sample counts nothing, whatever the levels of a shaft at rest (#516)") {
        for (const QuadMode mode : {QuadMode::X1, QuadMode::X2, QuadMode::X4}) {
            for (const auto& rest : {damp::pair{false, false}, damp::pair{false, true}, damp::pair{true, false}, damp::pair{true, true}}) {
                QuadratureDecoder d{mode};
                for (int again = 0; again < 2; ++again) {
                    for (int k = 0; k < 3; ++k) {
                        CHECK(d.update(rest.first, rest.second) == 0);
                    }
                    d.update(!rest.first, rest.second); // one step, so reset() has something to forget
                    d.reset();
                }
            }
        }
        QuadratureDecoder d{QuadMode::X4};
        d.update(false, true);
        CHECK(d.update(true, true) == 1); // the second sample counts as before
    }

    TEST_CASE("illegal (double-bit) transition is ignored") {
        QuadratureDecoder d{QuadMode::X4};
        d.update(false, false); // state 00
        d.update(true, true);   // 00 -> 11 : illegal, no count
        CHECK(d.position() == 0);
    }

    TEST_CASE("index resets position to zero") {
        QuadratureDecoder d{QuadMode::X4};
        drive(d, kForward, 2);
        CHECK(d.position() == 8);
        d.index(true);
        CHECK(d.position() == 0);
    }

    TEST_CASE("wrapped_delta handles counter rollover") {
        CHECK(wrapped_delta<uint16_t>(0xFFFE, 0x0002) == 4);  // wrap up
        CHECK(wrapped_delta<uint16_t>(0x0002, 0xFFFE) == -4); // wrap down
        CHECK(wrapped_delta<uint16_t>(100, 150) == 50);
    }

    TEST_CASE("PhaseUnwrapper accumulates continuously across the wrap seam") {
        PhaseUnwrapper<double> unwrap;                              // phase in turns, [−0.5, 0.5)
        CHECK(unwrap.update(0.4).value() == doctest::Approx(0.4));  // first sample: from 0
        CHECK(unwrap.update(-0.4).value() == doctest::Approx(0.6)); // +0.2 forward across the seam, not −0.8
        CHECK(unwrap.update(0.4).value() == doctest::Approx(0.4));  // −0.2 back across the seam
        CHECK(unwrap.update(0.3).value() == doctest::Approx(0.3));  // plain −0.1, no wrap
    }

    TEST_CASE("an encoder's count, its unwrapped position and an integrated angle are one angle") {
        // A 14-bit absolute encoder turning a fifth of a turn a sample, 12 turns
        PhaseUnwrapper<float> unwrap;
        MultiTurn<float>      shaft{};
        constexpr TurnStep    kStep = 3277 * TurnStep::from_count(int64_t{1} << 18);
        for (int k = 1; k <= 60; ++k) {
            shaft += kStep;
            unwrap.update(TurnPhase<float>::from_count((static_cast<uint32_t>(k * 3277) & 0x3fffU) << 18U));
            CHECK(MultiTurn<float>{unwrap.position()} == shaft); // a 14-bit count is exact in float
        }
        const AxisPosition<float> axis{SplitReal<float>{60 * 3277, 0.0F}, 16384};
        CHECK(axis.periods() == unwrap.position());
        CHECK(MultiTurn<float>{axis.periods()}.phase() == TurnPhase<float>{axis.phase()});
        CHECK(AxisPosition<float>{.counts = shaft.split()}.phase() == axis.phase());
        CHECK(AxisPosition<float>{SplitReal<float>{-5, 0.0F}, 4}.periods() == SplitReal<float>{-1, -0.25F});
        CHECK(AxisPosition<float>{SplitReal<float>{5, 0.0F}, 0}.periods() == SplitReal<float>{});
    }

    TEST_CASE("PhaseUnwrapper takes radians as a fraction of a turn, several turns") {
        PhaseUnwrapper<double> unwrap;
        const double           two_pi = 2.0 * std::numbers::pi_v<double>;
        const double           step = 2.0; // rad/sample, under half a turn (π)
        for (int i = 1; i <= 10; ++i) {
            unwrap.update(std::remainder(static_cast<double>(i) * step, two_pi) / two_pi);
        }
        CHECK(unwrap.position().value() * two_pi == doctest::Approx(10.0 * step)); // 20 rad, several wraps
    }

    TEST_CASE("QuadratureDecoder X1 does not drift while dithering on an A edge") {
        QuadratureDecoder dec{QuadMode::X1};
        dec.update(false, true); // state 01
        for (int i = 0; i < 10; ++i) {
            dec.update(true, true);  // 01 -> 11 (A rises, forward)
            dec.update(false, true); // 11 -> 01 (A falls, reverse)
        }
        CHECK(dec.position() == 0);
    }
}

TEST_SUITE("EncoderTracker") {
    TEST_CASE("ctor seeds omega from x0 like reset") {
        const ColVec x0{0.25, 12.5}; // [counts, counts/s]
        auto         obs = tracker_at(2000.0, 1e-4, x0);
        CHECK(obs.position().value() == doctest::Approx(0.25));
        CHECK(obs.velocity() == doctest::Approx(12.5));

        // Default x0 leaves omega at 0
        auto zeroed = tracker_at(1000.0);
        CHECK(zeroed.velocity() == doctest::Approx(0.0));

        // The design's InitialEstimate and reset() agree
        EncoderTracker<double> from_cfg{design::encoder_tracker({.bandwidth = 1500.0}, 1e-4, design::InitialEstimate{{-0.1, -3.0}})};
        CHECK(from_cfg.position().value() == doctest::Approx(-0.1));
        CHECK(from_cfg.velocity() == doctest::Approx(-3.0));

        CHECK(zeroed.reset(x0));
        CHECK(zeroed.position().value() == doctest::Approx(0.25));
        CHECK(zeroed.velocity() == doctest::Approx(12.5));
    }

    TEST_CASE_TEMPLATE("reset() returns to the design's InitialEstimate, on members and on Law, and set_gains(res) installs another's", T, float, double) {
        static constexpr auto kStart = design::encoder_tracker<T>({.bandwidth = T{1000}}, T{1} / T{8192}, design::InitialEstimate<2, T>{{T{-2}, T{40}}});
        static constexpr auto kZero = design::encoder_tracker<T>({.bandwidth = T{1000}}, T{1} / T{8192});
        const auto            run_and_reset = [](auto tracker) {
            tracker.predict(T{1} / T{64});
            tracker.update(SplitReal<T>{T{7}}, T{1} / T{64});
            tracker.reset();
            return ColVec{tracker.position().value(), tracker.velocity()};
        };
        CHECK(run_and_reset(EncoderTracker<T>{kStart}) == ColVec{T{-2}, T{40}});
        CHECK(run_and_reset(Law<kStart, T>{}) == ColVec{T{-2}, T{40}});
        CHECK(run_and_reset(typename Law<kStart, T>::Tunable{}) == ColVec{T{-2}, T{40}});
        CHECK(run_and_reset(EncoderTracker<T>{kZero}) == ColVec{T{0}, T{0}}); // none given: 0
        static_assert(sizeof(Law<kStart, T>) == sizeof(Law<kZero, T>));       // a constant of the type

        EncoderTracker<T> retuned{kZero};
        REQUIRE(retuned.set_gains({.bandwidth = T{500}})); // the spec keeps the state reset() returns to
        retuned.reset();
        CHECK(retuned.velocity() == T{0});
        REQUIRE(retuned.set_gains(kStart)); // a design installs its own
        retuned.reset();
        CHECK(retuned.velocity() == T{40});
    }

    TEST_CASE("predict advances the position with seeded omega") {
        auto obs = tracker_at(2000.0, 1e-4, ColVec{0.0, 10.0}); // 10 counts/s
        obs.predict(0.01);                                      // 0.1 counts
        CHECK(obs.position().value() == doctest::Approx(0.1));
        CHECK(obs.velocity() == doctest::Approx(10.0));
    }

    TEST_CASE("update tracks constant speed") {
        // Critically-damped tracker: predict (free run) then update (encoder sample).
        auto         obs = tracker_at(100.0, 1e-3);
        const double dt = 0.001;
        const double omega = 0.5; // counts/s
        double       true_pos = 0.0;

        for (int k = 0; k < 3000; ++k) {
            true_pos += omega * dt;
            obs.predict(dt);
            obs.update(SplitReal<double>(true_pos), dt);
        }
        CHECK(obs.velocity() == doctest::Approx(omega).epsilon(0.05));
        CHECK(obs.position().value() == doctest::Approx(true_pos).epsilon(0.02));
    }
    TEST_CASE("position is the reading exactly; only speed is smoothed") {
        auto         obs = tracker_at(50.0, 1e-3); // slow velocity loop: ω is far from settled early on
        const double dt = 1e-3;
        double       true_pos = 0.0;
        int          mismatches = 0;
        for (int k = 0; k < 200; ++k) {
            true_pos += 2.0 * dt; // 2 turns/s
            const auto reading = SplitReal<double>(true_pos);
            obs.predict(dt);
            obs.update(reading, dt);
            mismatches += (obs.position() == reading) ? 0 : 1;
        }
        CHECK(mismatches == 0);
        CHECK(obs.velocity() < 2.0); // still converging — and the position never waited for it
    }

    TEST_CASE("extrapolates the last reading by ω between readings") {
        auto obs = tracker_at(2000.0, 1e-4, ColVec{0.0, 10.0});
        obs.update(SplitReal<double>(0.25), 1e-4);
        const double w = obs.velocity();
        for (int k = 0; k < 4; ++k) { // a 40 kHz current loop between 10 kHz readings
            obs.predict(2.5e-5);
        }
        CHECK((obs.position() - SplitReal<double>(0.25)) == doctest::Approx(w * 1e-4));
    }

    TEST_CASE("speed from quantized counts is much smoother than differencing") {
        constexpr double cpr = 4096.0;
        const double     dt = 1e-4;
        const double     speed = 10.0; // turns/s
        auto             obs = tracker_at(300.0, dt, ColVec<2, double>{0.0, speed * cpr});
        double           prev = 0.0;
        double           worst_diff = 0.0;
        double           worst_obs = 0.0;
        for (int k = 1; k <= 20000; ++k) {
            const double counts = std::floor(speed * k * dt * cpr + 0.3); // quantized reading
            const double turns = counts / cpr;
            obs.predict(dt);
            obs.update(SplitReal<double>(counts), dt);
            if (k > 5000) { // settled
                worst_diff = std::max(worst_diff, std::abs(((turns - prev) / dt) - speed));
                worst_obs = std::max(worst_obs, std::abs((obs.velocity() / cpr) - speed));
            }
            prev = turns;
        }
        CHECK(worst_diff > 1.0);             // one count per sample = 2.4 turns/s of jitter
        CHECK(worst_obs < 0.1 * worst_diff); // the velocity loop removes >90% of it
    }

    TEST_CASE("interpolate_position: the loop's estimate moves within a count, the reading steps") {
        // 100 counts/s read every 0.1 ms: a count every 100 samples. At ω_n = 50 rad/s the loop
        // filters the reading's staircase (a sawtooth at 628 rad/s) to a few hundredths of a
        // count, so the interpolated position follows the ramp less the −½ count cell offset.
        const double            dt = 1e-4;
        const double            speed = 100.0; // counts/s
        const ColVec<2, double> x0{0.0, speed};
        EncoderTracker<double>  raw{design::encoder_tracker({.bandwidth = 50.0}, dt, design::InitialEstimate{{x0(0), x0(1)}})};
        EncoderTracker<double>  interp{design::encoder_tracker({.bandwidth = 50.0}, dt, design::InitialEstimate{{x0(0), x0(1)}}, design::InterpolatePosition{})};
        double                  worst_interp = 0.0;
        double                  worst_step = 0.0;
        double                  prev_interp = 0.0;
        bool                    raw_in_cell = true;
        for (int k = 1; k <= 20000; ++k) {
            const double truth = speed * k * dt;
            const auto   reading = SplitReal<double>(std::floor(truth)); // quadrature: count n is [n, n + 1)
            for (auto* obs : {&raw, &interp}) {
                obs->predict(dt);
                obs->update(reading, dt);
            }
            const double p = interp.position().value();
            if (k > 10000) { // settled (≈ 10/ω_n)
                worst_interp = std::max(worst_interp, std::abs(p - (truth - 0.5)));
                worst_step = std::max(worst_step, std::abs(p - prev_interp));
                const double e = truth - raw.position().value();
                raw_in_cell = raw_in_cell && e >= 0.0 && e < 1.0;
            }
            prev_interp = p;
        }
        CHECK(raw_in_cell);         // the default is the reading itself
        CHECK(worst_interp < 0.15); // within a sixth of a count of the cell-centred ramp
        CHECK(worst_step < 0.05);   // no one-count steps (the ramp moves 0.01 count per sample)
    }

    TEST_CASE("float tracker in counts: 40M count/rev speed noise is the same everywhere in the turn") {
        // A float angle in turns cannot resolve every count of a 40M count/rev encoder near
        // half a turn, and the speed loop's sub-count corrections round away there: speed noise
        // was ~10x larger near ±½ turn than near 0. Counted in counts it is uniform.
        constexpr std::int64_t cpr = 40'000'000;
        constexpr double       dt = 1.0 / 20000.0;
        constexpr double       rps = 0.3712345678; // not a whole number of counts per sample
        auto                   obs = tracker_at(2000.0F, static_cast<float>(dt), ColVec<2, float>{0.0F, static_cast<float>(rps * static_cast<double>(cpr))});
        double                 sq_near_zero = 0.0;
        double                 sq_near_half = 0.0;
        int                    n_zero = 0;
        int                    n_half = 0;
        for (int k = 0; k < 60000; ++k) {
            const auto c = static_cast<std::int64_t>(std::floor(rps * (k * dt) * static_cast<double>(cpr)));
            obs.predict(static_cast<float>(dt));
            obs.update(SplitReal<float>{c, 0.0F}, static_cast<float>(dt));
            if (k < 10000) {
                continue; // settle
            }
            const double err = static_cast<double>(obs.velocity()) - (rps * static_cast<double>(cpr)); // [counts/s]
            const double phase = std::abs(static_cast<double>(AxisPosition<float>{obs.position(), cpr}.phase()));
            if (phase < 0.125) {
                sq_near_zero += err * err;
                ++n_zero;
            } else if (phase > 0.375) {
                sq_near_half += err * err;
                ++n_half;
            }
        }
        REQUIRE(n_zero > 1000);
        REQUIRE(n_half > 1000);
        const double rms_zero = std::sqrt(sq_near_zero / n_zero);
        const double rms_half = std::sqrt(sq_near_half / n_half);
        CHECK(rms_half < 1.5 * rms_zero);
        CHECK(rms_half < 200.0); // the encoder's own quantization floor here is ~73 counts/s
        // The exact count comes back out, near half a turn included.
        CHECK(obs.position().frac == 0.0F);
    }

    TEST_CASE("AxisPosition: phase and distance_to work from the exact count") {
        constexpr std::int64_t    cpr = 40'000'000;
        const AxisPosition<float> p{SplitReal<float>{(7 * cpr) + (cpr / 2) - 1000, 0.0F}, cpr}; // 1000 counts short of 7½ turns
        CHECK(p.phase() == doctest::Approx(0.5F - (1000.0F / static_cast<float>(cpr))).epsilon(1e-7));
        CHECK(p.distance_to(p.counts + 1.0F) == doctest::Approx(1.0F / static_cast<float>(cpr)));
        CHECK(AxisPosition<float>{SplitReal<float>{-3 * cpr, 0.25F}, cpr}.phase() == doctest::Approx(0.25F / static_cast<float>(cpr)));
    }

    TEST_CASE("AxisPosition: the same type for belt travel and a glass scale") {
        // A 23-bit motor encoder on a 40 mm/rev pulley: one period is one turn, 0.040 m of belt.
        constexpr std::int64_t    cpr = std::int64_t{1} << 23;
        const AxisPosition<float> belt{SplitReal<float>{(2 * cpr) + (cpr / 4), 0.0F}, cpr, 0.040F};
        CHECK(belt.value() == doctest::Approx(0.090F)); // 2¼ turns of belt
        CHECK(belt.distance_to(belt.counts + 1.0F) == doctest::Approx(0.040F / static_cast<float>(cpr)));
        CHECK(belt.phase() == doctest::Approx(0.25F)); // a quarter turn in
        // A glass scale with a 20 µm grating interpolated ×400 (50 nm counts), 1.6 m out.
        const AxisPosition<float> scale{SplitReal<float>{32'000'000, 0.0F}, 400, 20e-6F};
        CHECK(scale.distance_to(scale.counts + 3.0F) == doctest::Approx(150e-9F)); // exact 3 counts, far from zero
        CHECK(scale.distance_to(SplitReal<float>{31'999'999, 0.0F}) == doctest::Approx(-50e-9F));
    }

    TEST_CASE_TEMPLATE("design::encoder_tracker places its double pole at −ω_n with a reading every Ts, at any ω_n", T, float, double) {
        const auto res = design::encoder_tracker<T>({.bandwidth = T{1000}}, static_cast<T>(1e-4), design::InitialEstimate<2, T>{{static_cast<T>(0.25), T{3}}});
        REQUIRE(res.success);
        CHECK(static_cast<double>(res.kp) == doctest::Approx((1.0 - std::exp(-0.2)) / 1e-4).epsilon(1e-6)); // 2ω_n and ω_n² as Ts → 0
        CHECK(static_cast<double>(res.ki) == doctest::Approx(std::pow((1.0 - std::exp(-0.1)) / 1e-4, 2)).epsilon(1e-6));
        CHECK(res.x0(0) == static_cast<T>(0.25));
        CHECK_FALSE(res.interpolate_position);
        const auto rf = damp::as<float>(res);
        CHECK(rf.x0(1) == doctest::Approx(3.0F));
        CHECK(design::encoder_tracker<T>({.bandwidth = T{0}}, static_cast<T>(1e-4)).status == design::DesignStatus::invalid_parameter);
        CHECK(design::encoder_tracker<T>({.bandwidth = T{100}}, T{0}).status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("the loop decays as e^(−ω_n t) with a reading every Ts, past the 0.83 where the continuous gains diverge") {
        const double Ts = 1e-3;
        for (const double x : {0.1, 0.5, 0.86, 2.0}) {
            CAPTURE(x);
            const auto res = design::encoder_tracker({.bandwidth = x / Ts}, Ts);
            REQUIRE(res.success);
            double ep = 1.0;
            double ew = 0.0;
            for (int k = 1; k <= 12; ++k) {
                ep += ew * Ts;
                const double d = ep;
                ep -= res.kp * Ts * d;
                ew -= res.ki * Ts * d;
            }
            // z² − 2 e^{−x} z + e^{−2x}: (c₀ + c₁ k) e^{−kx}, c₀ = 1
            const double c1 = ((1.0 - (res.kp * Ts)) / std::exp(-x)) - 1.0;
            CHECK(ep == doctest::Approx((1.0 + (12.0 * c1)) * std::exp(-12.0 * x)).epsilon(1e-6));
        }
    }

    TEST_CASE("gains() and set_gains() retune the bandwidth, the state kept; update refuses a bad reading") {
        auto obs = tracker_at(1000.0, 1e-4, ColVec{0.0, 5.0});
        CHECK(obs.valid());
        CHECK(obs.gains().bandwidth == 1000.0);
        REQUIRE(obs.set_gains({.bandwidth = 500.0}));
        CHECK(obs.gains().bandwidth == 500.0);
        CHECK(obs.velocity() == 5.0);
        CHECK_FALSE(obs.set_gains({.bandwidth = -1.0}));
        CHECK(obs.gains().bandwidth == 500.0);

        obs.update(SplitReal<double>(0.1), 1e-4);
        REQUIRE(obs.last_status() == UpdateStatus::ok);
        const double w = obs.velocity();
        obs.update(SplitReal<double>(0.2), -1e-4);
        CHECK(obs.last_status() == UpdateStatus::refused);
        CHECK(obs.velocity() == w);

        EncoderTracker<double> none{};
        CHECK_FALSE(none.valid());
        none.update(SplitReal<double>(0.1), 1e-4);
        CHECK(none.last_status() == UpdateStatus::refused);
    }

    TEST_CASE("QuadratureDecoder, PhaseUnwrapper, and EncoderTracker tick in a constant expression") {
        static_assert([] {
            QuadratureDecoder decoder{QuadMode::X4};
            static_cast<void>(decoder.update(false, false));
            static_cast<void>(decoder.update(true, false));
            const int32_t two = decoder.update(true, true);
            decoder.index(true);
            return (two == 2 || two == -2) && decoder.position() == 0;
        }());
        static_assert([] {
            PhaseUnwrapper<double> unwrap;
            static_cast<void>(unwrap.update(0.4));
            return test::within_ulps(unwrap.update(-0.4).value(), 0.6); // forward across the seam
        }());
        static_assert([] {
            EncoderTracker<double> tracker{design::encoder_tracker({.bandwidth = 500.0}, 1e-3)};
            for (int k = 1; k <= 60; ++k) {
                tracker.predict(1e-3);
                tracker.update(SplitReal<double>{k, 0.0}, 1e-3); // a count a tick
            }
            return damp::abs(tracker.velocity() - 1000.0) < 1.0;
        }());
    }
}

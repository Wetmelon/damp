// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/fir.hpp"
#include "ulps.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 1e-3;   // [s] the sample time every design below is at
constexpr float  kTsF = 1e-3f; // the same, in float

// Sum of coefficients = DC gain for a linear FIR
template<size_t MaxTaps>
double dc_gain(const design::FirDesignResult<MaxTaps, double>& des) {
    double s = 0.0;
    for (size_t i = 0; i < des.n_taps; ++i) {
        s += des.b[i];
    }
    return s;
}

// Alternating sum ≈ Nyquist gain
template<size_t MaxTaps>
double nyquist_gain(const design::FirDesignResult<MaxTaps, double>& des) {
    double s = 0.0;
    for (size_t i = 0; i < des.n_taps; ++i) {
        s += ((i % 2) == 0 ? 1.0 : -1.0) * des.b[i];
    }
    return s;
}

} // namespace

TEST_SUITE("FIR") {
    TEST_CASE("lowpass DC gain ≈ 1") {
        const auto des = design::fir<64, double>(31, 100.0, kTs, design::FirType::Lowpass, design::FirWindow::Hamming);
        REQUIRE(des.success);
        CHECK(des.n_taps == 31);
        CHECK(dc_gain(des) == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE("highpass rejects DC and passes Nyquist") {
        const auto des = design::fir<64, double>(31, 150.0, kTs, design::FirType::Highpass, design::FirWindow::Hann);
        REQUIRE(des.success);
        CHECK(des.n_taps % 2 == 1); // Type I
        CHECK(std::abs(dc_gain(des)) < 1e-12);
        // Zero-phase gain at Nyquist is +1; alternating sum equals (−1)^α times that
        // gain, so only the magnitude is checked here.
        CHECK(std::abs(nyquist_gain(des)) == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("impulse response equals coefficients") {
        const auto des = design::fir<32, double>(9, 200.0, kTs, design::FirType::Lowpass, design::FirWindow::Rectangular);
        REQUIRE(des.success);

        FirFilter<32, double> fir(des);
        // Impulse at t=0, then zeros: y[k] must equal b[k]
        for (size_t k = 0; k < des.n_taps; ++k) {
            const double x = (k == 0) ? 1.0 : 0.0;
            const double y = fir(x);
            CHECK(y == doctest::Approx(des.b[k]).epsilon(1e-12));
        }
        // After the impulse fully exits the delay line, output is ~0
        CHECK(std::abs(fir(0.0)) < 1e-12);
    }

    TEST_CASE("runtime lowpass settles to DC input") {
        const auto des = design::fir<64, double>(21, 50.0, kTs, design::FirType::Lowpass);
        REQUIRE(des.success);
        FirFilter<64, double> fir(des);

        double y = 0.0;
        for (int k = 0; k < 200; ++k) {
            y = fir(3.0);
        }
        CHECK(y == doctest::Approx(3.0).epsilon(1e-6));
    }

    TEST_CASE("highpass runtime rejects constant") {
        const auto des = design::fir<64, double>(33, 100.0, kTs, design::FirType::Highpass);
        REQUIRE(des.success);
        FirFilter<64, double> fir(des);

        double y = 0.0;
        for (int k = 0; k < 300; ++k) {
            y = fir(2.5);
        }
        CHECK(std::abs(y) < 1e-6);
    }

    TEST_CASE("bandpass and bandstop design succeed") {
        const auto bp = design::fir<64, double>(41, 100.0, 250.0, kTs, design::FirType::Bandpass, design::FirWindow::Blackman);
        REQUIRE(bp.success);
        CHECK(std::abs(dc_gain(bp)) < 0.15); // stopband at DC (window leakage ok)

        const auto bs = design::fir<64, double>(41, 100.0, 250.0, kTs, design::FirType::Bandstop, design::FirWindow::Hamming);
        REQUIRE(bs.success);
        CHECK(dc_gain(bs) == doctest::Approx(1.0).epsilon(1e-6));
    }

    TEST_CASE("invalid fc → success=false") {
        CHECK_FALSE(design::fir<32, double>(15, 0.0, kTs).success);
        CHECK_FALSE(design::fir<32, double>(15, 500.0, kTs).success);
        CHECK_FALSE(design::fir<32, double>(15, -100.0, kTs).success);
        CHECK_FALSE(design::fir<32, double>(15, 600.0, kTs).success);
        CHECK_FALSE(design::fir<32, double>(0, 100.0, kTs).success);
        CHECK_FALSE(design::fir<32, double>(64, 100.0, kTs).success); // > MaxTaps
        CHECK_FALSE(design::fir<32, double>(15, 300.0, 100.0, kTs, design::FirType::Bandpass).success);
        CHECK_FALSE(design::fir<32, double>(15, 100.0, kTs, design::FirType::Bandpass).success);
    }

    TEST_CASE("refusals carry a DesignStatus; two cutoffs refuse a one-cutoff type") {
        CHECK(design::fir<32, double>(15, 600.0, kTs).status == design::DesignStatus::invalid_parameter);
        CHECK(design::fir<32, double>(15, 100.0, kTs, design::FirType::Bandpass).status == design::DesignStatus::invalid_parameter);
        CHECK(design::fir<32, double>(15, 100.0, kTs).status == design::DesignStatus::ok);
        // f_hi is not silently dropped: a low-pass / high-pass with two cutoffs is refused.
        const auto lp2 = design::fir<64, double>(31, 100.0, 250.0, kTs, design::FirType::Lowpass);
        CHECK_FALSE(lp2.success);
        CHECK(lp2.status == design::DesignStatus::invalid_parameter);
        CHECK(design::fir<64, double>(31, 100.0, 250.0, kTs, design::FirType::Highpass).status == design::DesignStatus::invalid_parameter);
        CHECK(design::fir<32, double>(15, 100.0, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::fir<32, double>(15, 100.0, -kTs).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::fir<32, double>(15, 100.0, 250.0, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::fir<32, double>(15, 600.0, kTs).as<float>().status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("windows: rectangular, hann, hamming, blackman") {
        for (auto w : {design::FirWindow::Rectangular, design::FirWindow::Hann, design::FirWindow::Hamming, design::FirWindow::Blackman}) {
            const auto des = design::fir<32, double>(17, 120.0, kTs, design::FirType::Lowpass, w);
            REQUIRE(des.success);
            CHECK(dc_gain(des) == doctest::Approx(1.0).epsilon(1e-9));
        }
    }

    TEST_CASE("highpass even length is adjusted to odd") {
        const auto des = design::fir<64, double>(20, 200.0, kTs, design::FirType::Highpass);
        REQUIRE(des.success);
        CHECK(des.n_taps == 21); // bumped to odd
    }

    TEST_CASE("the taps depend on the cutoff over the sample rate: 100 Hz at 1 kHz is 200 Hz at 2 kHz") {
        const auto a = design::fir<32, double>(15, 100.0, kTs);
        const auto b = design::fir<32, double>(15, 200.0, kTs / 2.0);
        REQUIRE(a.success);
        REQUIRE(b.success);
        REQUIRE(a.n_taps == b.n_taps);
        for (size_t i = 0; i < a.n_taps; ++i) {
            CHECK(test::within_ulps(a.b[i], b.b[i], 64.0, 1.0));
        }
    }

    TEST_CASE("design::fir as<float>") {
        constexpr auto des = design::fir<16, double>(9, 200.0, kTs);
        static_assert(des.success);
        const auto f = des.as<float>();
        CHECK(f.success);
        CHECK(f.n_taps == 9);
        CHECK(static_cast<double>(f.b[0]) == doctest::Approx(des.b[0]).epsilon(1e-6));
    }

    TEST_CASE("constexpr design smoke") {
        constexpr auto des = design::fir<16, double>(7, 250.0, kTs, design::FirType::Lowpass, design::FirWindow::Rectangular);
        static_assert(des.success);
        static_assert(des.n_taps == 7);
        // DC gain ≈ 1 at compile time
        constexpr double g = des.b[0] + des.b[1] + des.b[2] + des.b[3] + des.b[4] + des.b[5]
                           + des.b[6];
        static_assert(g > 0.999 && g < 1.001);
        CHECK(g == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE("FirFilter reset and zero default") {
        FirFilter<8, double> fir;
        CHECK(fir.n_taps() == 1);
        CHECK(fir(4.0) == doctest::Approx(0.0));

        damp::array<double, 8> b{};
        b[0] = 0.5;
        b[1] = 0.5;
        REQUIRE(fir.init(b, 2));
        fir(1.0);
        fir.reset();
        // After reset delay is zero: first sample → 0.5 * x
        CHECK(fir(2.0) == doctest::Approx(1.0));
    }

    TEST_CASE("NLMS identifies a short FIR plant") {
        // Plant: y = 0.5 x[n] + 0.3 x[n-1] + 0.1 x[n-2]
        const double b_true[3] = {0.5, 0.3, 0.1};
        double       x_hist[3] = {0.0, 0.0, 0.0};

        NlmsFilter<8, double> nlms;
        nlms.init(3, 1.0, 1e-12);

        // LCG white ±1 excitation (period 2^31 — persistently exciting for length 3)
        unsigned state = 1u;
        auto     next = [&]() -> double {
            state = state * 1103515245u + 12345u;
            return (state & 0x10000u) ? 1.0 : -1.0;
        };

        double err2 = 0.0;
        for (int k = 0; k < 5000; ++k) {
            const double x = next();
            x_hist[2] = x_hist[1];
            x_hist[1] = x_hist[0];
            x_hist[0] = x;
            const double d = b_true[0] * x_hist[0] + b_true[1] * x_hist[1] + b_true[2] * x_hist[2];
            nlms(x, d);
            if (k >= 4000) {
                err2 += nlms.last_error() * nlms.last_error();
            }
        }

        CHECK(nlms.coefficient(0) == doctest::Approx(b_true[0]).epsilon(0.02));
        CHECK(nlms.coefficient(1) == doctest::Approx(b_true[1]).epsilon(0.02));
        CHECK(nlms.coefficient(2) == doctest::Approx(b_true[2]).epsilon(0.02));
        CHECK(err2 / 1000.0 < 1e-6); // mean-square residual over last 1000 samples
    }

    TEST_CASE("FirFilter from a failed design outputs zero") {
        FirFilter<4, double> f(design::FirDesignResult<4, double>{});
        CHECK(f(1.0) == doctest::Approx(0.0));
        CHECK(f(2.0) == doctest::Approx(0.0));
        FirFilter<64, double> refused(design::fir<64, double>(31, 100.0, 250.0, kTs, design::FirType::Lowpass));
        CHECK(refused(1.0) == doctest::Approx(0.0));
    }

    TEST_CASE("NLMS with the default ε identifies a plant at any input scale") {
        for (const double A : {1.0, 1e-6}) {
            const double b_true[3] = {0.5, 0.3, 0.1};
            double       x_hist[3] = {0.0, 0.0, 0.0};

            NlmsFilter<8, double> nlms;
            nlms.init(3, 1.0);
            CHECK(nlms(0.0, 0.0) == doctest::Approx(0.0)); // zero input: no update, no 0/0
            CHECK(nlms.coefficient(0) == doctest::Approx(0.0));

            unsigned state = 1u;
            for (int k = 0; k < 2000; ++k) {
                state = state * 1103515245u + 12345u;
                const double x = (state & 0x10000u) ? A : -A;
                x_hist[2] = x_hist[1];
                x_hist[1] = x_hist[0];
                x_hist[0] = x;
                nlms(x, b_true[0] * x_hist[0] + b_true[1] * x_hist[1] + b_true[2] * x_hist[2]);
            }
            CHECK(nlms.coefficient(0) == doctest::Approx(b_true[0]).epsilon(1e-3));
            CHECK(nlms.coefficient(1) == doctest::Approx(b_true[1]).epsilon(1e-3));
            CHECK(nlms.coefficient(2) == doctest::Approx(b_true[2]).epsilon(1e-3));
        }
    }

    TEST_CASE("FIR design normalization is scale-free (float lowpass still succeeds)") {
        const auto des = design::fir<31, float>(31, 100.0f, kTsF, design::FirType::Highpass, design::FirWindow::Blackman);
        REQUIRE(des.success);
        float g = 0.0f;
        for (size_t n = 0; n < des.n_taps; ++n) {
            g += des.b[n];
        }
        CHECK(std::abs(g) < 1e-5f); // DC null
    }
}

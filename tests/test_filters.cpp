// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <string>
#include <type_traits>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/backend.hpp"
#include "damp/design/model_result.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/filters.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

double gain1(const design::FirstOrderSectionResult<double>& c, double w) {
    const std::complex<double> z = std::exp(std::complex<double>(0.0, -w));
    return std::abs((c.b0 + c.b1 * z) / (1.0 + c.a1 * z));
}

double gain2(const design::BiquadResult<double>& c, double w) {
    const std::complex<double> z = std::exp(std::complex<double>(0.0, -w));
    return std::abs((c.b0 + c.b1 * z + c.b2 * z * z) / (1.0 + c.a1 * z + c.a2 * z * z));
}

} // namespace

namespace {

// |H(jω)| for a first-order analog TF (highest power first: {b1, b0}).
[[nodiscard]] double mag_jw(const TransferFunction<2, 2, double>& tf, double w) {
    const double nr = tf.num[1];
    const double ni = tf.num[0] * w;
    const double dr = tf.den[1];
    const double di = tf.den[0] * w;
    return damp::hypot(nr, ni) / damp::hypot(dr, di);
}

// |H(jω)| for a second-order analog TF (highest power first: {b2, b1, b0}).
[[nodiscard]] double mag_jw(const TransferFunction<3, 3, double>& tf, double w) {
    const double w2 = w * w;
    const double nr = tf.num[2] - (tf.num[0] * w2);
    const double ni = tf.num[1] * w;
    const double dr = tf.den[2] - (tf.den[0] * w2);
    const double di = tf.den[1] * w;
    return damp::hypot(nr, ni) / damp::hypot(dr, di);
}

template<size_t Nnum, size_t Nden>
void check_tf_finite(const TransferFunction<Nnum, Nden, double>& tf) {
    for (size_t i = 0; i < Nnum; ++i) {
        CHECK(damp::isfinite(tf.num[i]));
    }
    for (size_t i = 0; i < Nden; ++i) {
        CHECK(damp::isfinite(tf.den[i]));
    }
}

} // namespace

/**
 * @brief Tests for filter design and runtime implementations
 */

TEST_SUITE("Filter Design") {
    TEST_CASE("First-order low-pass design") {
        const auto coeffs = design::lowpass_1st<double>({.cutoff = 10.0}, 0.001); // 10 Hz cutoff, 1kHz sample rate
        // Check that coefficients are reasonable (non-zero)
        CHECK(coeffs.b0 != doctest::Approx(0.0));
        CHECK(coeffs.b1 != doctest::Approx(0.0));
        CHECK(coeffs.a1 != doctest::Approx(0.0));

        // Unit DC gain by construction: (b0+b1) == (1+a1) exactly under -ffast-math
        CHECK((coeffs.b0 + coeffs.b1) == doctest::Approx(1.0 + coeffs.a1).epsilon(1e-12));
        const double dc_gain = (coeffs.b0 + coeffs.b1) / (1.0 + coeffs.a1);
        CHECK(dc_gain == doctest::Approx(1.0).epsilon(1e-12));
    }

    TEST_CASE("First-order high-pass has exact DC null and unit Nyquist by construction") {
        const auto c = design::highpass_1st<double>({.cutoff = 10.0}, 0.001);
        CHECK(c.b1 == doctest::Approx(-c.b0).epsilon(1e-15)); // DC null shape
        const double dc = (c.b0 + c.b1) / (1.0 + c.a1);
        CHECK(damp::abs(dc) < 1e-12);
        const double nyq = (c.b0 - c.b1) / (1.0 - c.a1);
        CHECK(nyq == doctest::Approx(1.0).epsilon(1e-12));
    }

    TEST_CASE("Invalid fc/Ts are refused with zero first-order coeffs") {
        using design::DesignStatus;
        const auto fc0 = design::lowpass_1st<double>({.cutoff = 0.0}, 0.001);
        CHECK_FALSE(fc0.success);
        CHECK(fc0.status == DesignStatus::invalid_parameter);
        CHECK(fc0.b0 == doctest::Approx(0.0));
        CHECK(design::lowpass_1st<double>({.cutoff = 10.0}, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(design::lowpass_1st<double>({.cutoff = 600.0}, 0.001).status == DesignStatus::invalid_parameter); // past Nyquist
        CHECK(design::highpass_1st<double>({.cutoff = -1.0}, 0.001).status == DesignStatus::invalid_parameter);
        CHECK(design::lowpass_2nd<double>({.cutoff = 10.0, .Q = 0.0}, 0.001).status == DesignStatus::invalid_parameter);
        CHECK(design::lowpass_1st<double>({.cutoff = 10.0}, 0.001).success);
    }

    TEST_CASE("Second-order low-pass design") {
        const auto coeffs = design::lowpass_2nd<double>({.cutoff = 10.0, .Q = 0.707}, 0.001); // 10 Hz, Butterworth, 1kHz sample rate
        // Check that coefficients are reasonable (non-zero)
        CHECK(coeffs.b0 != doctest::Approx(0.0));
        CHECK(coeffs.b1 != doctest::Approx(0.0));
        CHECK(coeffs.b2 != doctest::Approx(0.0));
        CHECK(coeffs.a1 != doctest::Approx(0.0));
        CHECK(coeffs.a2 != doctest::Approx(0.0));

        // DC gain should be 1: (b0 + b1 + b2) / (1 + a1 + a2) ≈ 1
        const double dc_gain = (coeffs.b0 + coeffs.b1 + coeffs.b2) / (1.0 + coeffs.a1 + coeffs.a2);
        CHECK(dc_gain == doctest::Approx(1.0).epsilon(0.01));
    }

    TEST_CASE("First-order Pade delay") {
        constexpr double T_delay = 0.01; // 10ms delay
        constexpr auto   tf = design::pade_delay_1st<double>(design::DelaySpec{.delay = T_delay}).tf;

        // First-order Pade: H(s) = (1 - sT/2) / (1 + sT/2)
        const double half_T = T_delay / 2.0;

        // Numerator, highest power first: -T/2, 1
        CHECK(tf.num[0] == doctest::Approx(-half_T));
        CHECK(tf.num[1] == doctest::Approx(1.0));

        // Denominator: T/2, 1
        CHECK(tf.den[0] == doctest::Approx(half_T));
        CHECK(tf.den[1] == doctest::Approx(1.0));
    }

    TEST_CASE("Second-order Pade delay") {
        constexpr double T_delay = 0.01; // 10ms delay
        constexpr auto   tf = design::pade_delay_2nd<double>(design::DelaySpec{.delay = T_delay}).tf;

        // Second-order Pade: H(s) = (1 - sT/2 + (sT)²/12) / (1 + sT/2 + (sT)²/12)
        const double half_T = T_delay / 2.0;
        const double T_sq_12 = T_delay * T_delay / 12.0;

        // Numerator, highest power first: T²/12, -T/2, 1
        CHECK(tf.num[0] == doctest::Approx(T_sq_12));
        CHECK(tf.num[1] == doctest::Approx(-half_T));
        CHECK(tf.num[2] == doctest::Approx(1.0));

        // Denominator: T²/12, T/2, 1
        CHECK(tf.den[0] == doctest::Approx(T_sq_12));
        CHECK(tf.den[1] == doctest::Approx(half_T));
        CHECK(tf.den[2] == doctest::Approx(1.0));
    }

    TEST_CASE("Tustin Padé delays keep their all-pass coefficients in float") {
        //! T = Ts: H(z) = (z²/7 + 4z/7 + 1)/(z² + 4z/7 + 1/7); T = 5·Ts: H(z) = (1 − 2z/3)/(z − 2/3).
        //! Both have unity gain at z = 1, which a numerator from moved zeros loses.
        const auto second = design::pade_delay_2nd<float>({.delay = 1e-4F}, 1e-4F);
        REQUIRE(second.success);
        CHECK(static_cast<double>(second.tf.num[0]) == doctest::Approx(1.0 / 7.0).epsilon(1e-5));
        CHECK(static_cast<double>(second.tf.num[1]) == doctest::Approx(4.0 / 7.0).epsilon(1e-5));
        CHECK(static_cast<double>(second.tf.num[2]) == doctest::Approx(1.0).epsilon(1e-5));
        CHECK(static_cast<double>(second.tf.den[1]) == doctest::Approx(4.0 / 7.0).epsilon(1e-5));
        CHECK(static_cast<double>(second.tf.den[2]) == doctest::Approx(1.0 / 7.0).epsilon(1e-5));

        const auto first = design::pade_delay_1st<float>({.delay = 5e-4F}, 1e-4F);
        REQUIRE(first.success);
        CHECK(static_cast<double>(first.tf.num[0]) == doctest::Approx(-2.0 / 3.0).epsilon(1e-5));
        CHECK(static_cast<double>(first.tf.num[1]) == doctest::Approx(1.0).epsilon(1e-5));
        CHECK(static_cast<double>(first.tf.den[1]) == doctest::Approx(-2.0 / 3.0).epsilon(1e-5));
    }

    TEST_CASE("Padé delays default to double with Ts as without it") {
        //! Braces in both slots leave nothing to deduce the scalar from: it is the default, double, as every design's.
        static_assert(damp::is_same_v<decltype(design::pade_delay_1st({.delay = 0.01}, {0.001})), design::TransferFunctionResult<2, 2, double>>);
        static_assert(damp::is_same_v<decltype(design::pade_delay_2nd({.delay = 0.01}, {0.001})), design::TransferFunctionResult<3, 3, double>>);
        static_assert(damp::is_same_v<decltype(design::pade_delay_1st({.delay = 0.01})), design::TransferFunctionResult<2, 2, double>>);
        CHECK(design::pade_delay_1st({.delay = 0.01}, {0.001}).success);

        constexpr auto first = design::pade_delay_1st({.delay = 5e-4}, 1e-4);  // H(z) = (1 − 2z/3)/(z − 2/3)
        constexpr auto second = design::pade_delay_2nd({.delay = 1e-4}, 1e-4); // H(z) = (z²/7 + 4z/7 + 1)/(z² + 4z/7 + 1/7)
        static_assert(first.success && damp::abs(first.tf.num[0] + (2.0 / 3.0)) < 1e-12 && damp::abs(first.tf.den[1] + (2.0 / 3.0)) < 1e-12);
        static_assert(second.success && damp::abs(second.tf.num[0] - (1.0 / 7.0)) < 1e-12 && damp::abs(second.tf.den[2] - (1.0 / 7.0)) < 1e-12);
    }

    TEST_CASE("Continuous first-order low-pass TF is 1/(τs+1)") {
        constexpr double fc = 10.0;
        constexpr auto   tf = design::lowpass_1st<double>(design::CutoffSpec{.cutoff = fc}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * fc;
        const double     tau = 1.0 / omega;

        // Highest power first: num = 1, den = τs + 1
        CHECK(tf.num[0] == doctest::Approx(0.0));
        CHECK(tf.num[1] == doctest::Approx(1.0));
        CHECK(tf.den[0] == doctest::Approx(tau));
        CHECK(tf.den[1] == doctest::Approx(1.0));

        // Companion SS: pole at −1/τ = −ω, DC gain C(−A)⁻¹B = 1
        const auto sys = tf.to_state_space().value();
        CHECK(sys.A(0, 0) == doctest::Approx(-omega));
        CHECK(sys.C(0, 0) == doctest::Approx(omega));
        CHECK(sys.D(0, 0) == doctest::Approx(0.0));
    }

    TEST_CASE("Continuous second-order low-pass TF is ω²/(s²+(ω/Q)s+ω²)") {
        constexpr double fc = 25.0;
        constexpr double Q = 0.5;
        constexpr auto   tf = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = Q}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * fc;
        const double     w2 = omega * omega;

        CHECK(tf.num[0] == doctest::Approx(0.0));
        CHECK(tf.num[1] == doctest::Approx(0.0));
        CHECK(tf.num[2] == doctest::Approx(w2));
        // den highest power first: s² + (ω/Q) s + ω² (monic)
        CHECK(tf.den[0] == doctest::Approx(1.0));
        CHECK(tf.den[1] == doctest::Approx(omega / Q));
        CHECK(tf.den[2] == doctest::Approx(w2));

        const auto sys = tf.to_state_space().value();
        CHECK(sys.A(1, 0) == doctest::Approx(-w2));
        CHECK(sys.A(1, 1) == doctest::Approx(-omega / Q));
        CHECK(sys.C(0, 0) == doctest::Approx(w2));
        CHECK(sys.C(0, 1) == doctest::Approx(0.0));

        // The default Q is the Butterworth 1/√2
        const auto def = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc}).tf;
        const auto exp = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = damp::numbers::inv_sqrt2_v<double>}).tf;
        CHECK(def.den[0] == doctest::Approx(exp.den[0]));
        CHECK(def.den[1] == doctest::Approx(exp.den[1]));
        CHECK(def.den[2] == doctest::Approx(exp.den[2]));
    }

    TEST_CASE("Butterworth continuous factors use correct damping") {
        constexpr double fc = 10.0;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * fc;
        const double     inv_sqrt2 = damp::sin(damp::numbers::pi_v<double> / 4.0);

        // n=2: single quadratic Q = 1/√2
        {
            const auto tf = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = inv_sqrt2}).tf;
            CHECK(tf.den[1] == doctest::Approx(2.0 * inv_sqrt2 * omega));
            const auto sys = design::lowpass<2>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space().value();
            CHECK(sys.A.rows() == 2);
            CHECK(sys.A(1, 0) == doctest::Approx(-omega * omega));
            CHECK(sys.A(1, 1) == doctest::Approx(-2.0 * inv_sqrt2 * omega));
        }

        // n=3: real pole × quadratic Q = 1 — product den matches cascade
        {
            const auto   tf1 = design::lowpass_1st<double>(design::CutoffSpec{.cutoff = fc}).tf;
            const auto   tf2 = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = 1.0}).tf;
            const auto   prod = tf1 * tf2;
            const double tau = 1.0 / omega;
            CHECK(prod.den.size() == 4); // degree 3
            // (τ s + 1)(s² + ω s + ω²) → leading τ, constant ω²
            CHECK(prod.den[0] == doctest::Approx(tau));
            CHECK(prod.den[3] == doctest::Approx(omega * omega));
            // Companion monicizes by den[0]: pole sum / leading = den[1]/den[0]
            const auto sys = design::lowpass<3>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space().value();
            CHECK(sys.A.rows() == 3);
            CHECK(sys.A(2, 2) == doctest::Approx(-prod.den[1] / prod.den[0]));
        }

        // n=4: ζ = sin(π/8), sin(3π/8) — not two copies of 0.707
        {
            const double z1 = damp::sin(damp::numbers::pi_v<double> / 8.0);
            const double z2 = damp::sin(3.0 * damp::numbers::pi_v<double> / 8.0);
            CHECK(z1 == doctest::Approx(0.38268343236).epsilon(1e-9));
            CHECK(z2 == doctest::Approx(0.92387953251).epsilon(1e-9));
            CHECK(z1 != doctest::Approx(inv_sqrt2).epsilon(1e-3));

            const auto a = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = 1.0 / (2.0 * z1)}).tf;
            const auto b = design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = 1.0 / (2.0 * z2)}).tf;
            const auto prod = a * b;
            const auto sys = design::lowpass<4>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space().value();
            CHECK(sys.A.rows() == 4);
            // Cascade product is monic degree 4 with constant ω⁴
            CHECK(prod.den[0] == doctest::Approx(1.0));
            CHECK(prod.den[4] == doctest::Approx(omega * omega * omega * omega));
            // Companion last-row constant term matches −den[4]/den[0]
            CHECK(sys.A(3, 0) == doctest::Approx(-prod.den[4]));
        }
    }

    TEST_CASE("Butterworth discrete Tustin has unit DC gain") {
        constexpr double fc = 20.0;
        constexpr double Ts = 0.001;
        const auto       sys = design::lowpass<3>({.cutoff = fc}, Ts).to_state_space();
        CHECK(sys.is_discrete());
        // Steady-state gain of discrete SS for constant u: C(I−A)⁻¹B + D
        const auto I = Matrix<3, 3, double>::identity();
        const auto solved = mat::solve(I - sys.A, sys.B);
        REQUIRE(solved.has_value());
        const auto y_ss = sys.C * (*solved) + sys.D;
        CHECK(y_ss(0, 0) == doctest::Approx(1.0).epsilon(1e-9));
    }

    TEST_CASE("Continuous first-order high-pass TF is s/(s+ωc)") {
        constexpr double fc = 10.0;
        constexpr auto   tf = design::highpass_1st<double>(design::CutoffSpec{.cutoff = fc}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * fc;

        // Highest power first: num = s, den = s + ωc
        CHECK(tf.num[0] == doctest::Approx(1.0));
        CHECK(tf.num[1] == doctest::Approx(0.0));
        CHECK(tf.den[0] == doctest::Approx(1.0));
        CHECK(tf.den[1] == doctest::Approx(omega));

        CHECK(mag_jw(tf, 0.0) == doctest::Approx(0.0).epsilon(1e-12));          // DC = 0
        CHECK(mag_jw(tf, 100.0 * omega) == doctest::Approx(1.0).epsilon(1e-4)); // HF → 1
        CHECK(mag_jw(tf, omega) == doctest::Approx(damp::numbers::inv_sqrt2_v<double>).epsilon(1e-12));
    }

    TEST_CASE("Continuous second-order high-pass TF is s²/(s²+(ω/Q)s+ω²)") {
        constexpr double fc = 25.0;
        constexpr double Q = 2.0;
        constexpr auto   tf = design::highpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = Q}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * fc;
        const double     w2 = omega * omega;

        CHECK(tf.num[0] == doctest::Approx(1.0));
        CHECK(tf.num[1] == doctest::Approx(0.0));
        CHECK(tf.num[2] == doctest::Approx(0.0));
        CHECK(tf.den[0] == doctest::Approx(1.0));
        CHECK(tf.den[1] == doctest::Approx(omega / Q));
        CHECK(tf.den[2] == doctest::Approx(w2));

        CHECK(mag_jw(tf, 0.0) == doctest::Approx(0.0).epsilon(1e-12));          // DC = 0
        CHECK(mag_jw(tf, 100.0 * omega) == doctest::Approx(1.0).epsilon(1e-4)); // HF → 1

        // One-arg convenience matches Butterworth Q = 1/√2
        const auto def = design::highpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc}).tf;
        const auto exp = design::highpass_2nd<double>(design::SecondOrderSpec{.cutoff = fc, .Q = damp::numbers::inv_sqrt2_v<double>}).tf;
        CHECK(def.den[2] == doctest::Approx(exp.den[2]));
        CHECK(def.den[1] == doctest::Approx(exp.den[1]));
        CHECK(def.num[0] == doctest::Approx(exp.num[0]));
    }

    TEST_CASE("Continuous band-pass TF peaks at unity at ω0") {
        constexpr double f0 = 40.0;
        constexpr double Q = 5.0;
        constexpr auto   tf = design::bandpass<double>(design::ResonanceSpec{.center = f0, .Q = Q}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * f0;

        CHECK(tf.num[0] == doctest::Approx(0.0));
        CHECK(tf.num[1] == doctest::Approx(omega / Q));
        CHECK(tf.num[2] == doctest::Approx(0.0));
        CHECK(tf.den[0] == doctest::Approx(1.0));

        CHECK(mag_jw(tf, 0.0) == doctest::Approx(0.0).epsilon(1e-12));   // DC = 0
        CHECK(mag_jw(tf, omega) == doctest::Approx(1.0).epsilon(1e-12)); // peak
        CHECK(mag_jw(tf, 100.0 * omega) < 0.01);                         // HF → 0
    }

    TEST_CASE("Continuous notch TF nulls ω0 and is unity at DC/HF") {
        constexpr double f0 = 50.0;
        constexpr double Q = 8.0;
        constexpr auto   tf = design::notch<double>(design::ResonanceSpec{.center = f0, .Q = Q}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * f0;
        const double     w2 = omega * omega;

        CHECK(tf.num[0] == doctest::Approx(1.0));
        CHECK(tf.num[1] == doctest::Approx(0.0));
        CHECK(tf.num[2] == doctest::Approx(w2));
        CHECK(tf.den[0] == doctest::Approx(1.0));
        CHECK(tf.den[1] == doctest::Approx(omega / Q));
        CHECK(tf.den[2] == doctest::Approx(w2));

        CHECK(mag_jw(tf, 0.0) == doctest::Approx(1.0).epsilon(1e-12));          // DC = 1
        CHECK(mag_jw(tf, omega) == doctest::Approx(0.0).epsilon(1e-12));        // |H(jω0)| ≈ 0
        CHECK(mag_jw(tf, 100.0 * omega) == doctest::Approx(1.0).epsilon(1e-4)); // HF → 1
    }

    TEST_CASE("Continuous all-pass TF has |H(jω)| = 1") {
        constexpr double f0 = 30.0;
        constexpr double Q = 0.7;
        constexpr auto   tf = design::allpass<double>(design::ResonanceSpec{.center = f0, .Q = Q}).tf;
        const double     omega = 2.0 * damp::numbers::pi_v<double> * f0;

        CHECK(tf.num[0] == doctest::Approx(tf.den[0]));
        CHECK(tf.num[1] == doctest::Approx(-tf.den[1]));
        CHECK(tf.num[2] == doctest::Approx(tf.den[2]));
        CHECK(tf.den[0] == doctest::Approx(1.0));

        CHECK(mag_jw(tf, 0.0) == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(mag_jw(tf, omega) == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(mag_jw(tf, 0.3 * omega) == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(mag_jw(tf, 10.0 * omega) == doctest::Approx(1.0).epsilon(1e-12));
    }

    TEST_CASE("Invalid analog designers are refused") {
        using design::DesignStatus;
        const auto hp1 = design::highpass_1st<double>(design::CutoffSpec{.cutoff = 0.0});
        CHECK_FALSE(hp1.success);
        CHECK(hp1.status == DesignStatus::invalid_parameter);
        check_tf_finite(hp1.tf);

        CHECK(design::highpass_1st<double>(design::CutoffSpec{.cutoff = -5.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::lowpass_1st<double>(design::CutoffSpec{.cutoff = 0.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::highpass_2nd<double>(design::SecondOrderSpec{.cutoff = 10.0, .Q = 0.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::bandpass<double>(design::ResonanceSpec{.center = -1.0, .Q = 2.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::notch<double>(design::ResonanceSpec{.center = 50.0, .Q = -1.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::allpass<double>(design::ResonanceSpec{.center = 0.0, .Q = 1.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_1st<double>(design::DelaySpec{.delay = -0.01}).status == DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_2nd<double>({.delay = 0.01}, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(design::lowpass<3>(design::CutoffSpec{.cutoff = 0.0}).status == DesignStatus::invalid_parameter);
        CHECK(design::lowpass<3>({.cutoff = 600.0}, 0.001).status == DesignStatus::invalid_parameter); // past Nyquist
        CHECK(design::lowpass<3>({.cutoff = 10.0}, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(design::lowpass_2nd<double>(design::SecondOrderSpec{.cutoff = 10.0}).success);
    }


    TEST_CASE("First/second-order bilinear designs put the -3 dB corner at fc (prewarped)") {
        const double fc = 250.0;
        const double Ts = 1e-3; // fc = fs/4: unwarped Tustin gave |H(fc)| = 0.618
        const double w = 2.0 * pi * fc * Ts;
        CHECK(gain1(design::lowpass_1st<double>({.cutoff = fc}, Ts), w) == doctest::Approx(1.0 / std::sqrt(2.0)).epsilon(1e-9));
        CHECK(gain1(design::highpass_1st<double>({.cutoff = fc}, Ts), w) == doctest::Approx(1.0 / std::sqrt(2.0)).epsilon(1e-9));
        CHECK(gain2(design::lowpass_2nd<double>({.cutoff = fc, .Q = damp::numbers::inv_sqrt2_v<double>}, Ts), w) == doctest::Approx(1.0 / std::sqrt(2.0)).epsilon(1e-9));
        // Same prewarped bilinear as the RBJ cookbook high-pass: |H(fc)| equal.
        CHECK(gain2(design::highpass_2nd<double>({.cutoff = fc, .Q = damp::numbers::inv_sqrt2_v<double>}, Ts), w) == doctest::Approx(1.0 / std::sqrt(2.0)).epsilon(1e-9));
    }

    TEST_CASE("Discrete Butterworth corner lands on fc") {
        const double fc = 200.0;
        const double Ts = 1e-3;
        const auto   sys = design::lowpass<3>({.cutoff = fc}, Ts).to_state_space();
        REQUIRE(sys.is_discrete());
        const auto b = analysis::bode(sys, std::vector<double>{2.0 * pi * fc});
        REQUIRE(b.points.size() == 1);
        CHECK(b.points[0].magnitude == doctest::Approx(1.0 / std::sqrt(2.0)).epsilon(1e-9));
    }
} // TEST_SUITE

TEST_SUITE("Runtime Filters") {
    TEST_CASE("LowPass runtime") {
        // 10 Hz cutoff, 1 kHz sample rate, designed in double and deployed in float
        LowPass<1, float> lpf{design::lowpass<1>({.cutoff = 10.0}, 0.001)};

        // Test step response
        lpf.reset();
        float output = lpf.step(1.0f); // Step input

        // Should start responding
        CHECK(output > 0.0f);
        CHECK(output < 1.0f);

        // Let it settle
        for (int i = 0; i < 1000; ++i) {
            output = lpf.step(1.0f);
        }

        // Should be close to 1.0 (DC gain = 1)
        CHECK(output == doctest::Approx(1.0).epsilon(0.01));
    }

    TEST_CASE("a LowPass of a refused design outputs 0 at run time, and set_gains refuses one") {
        LowPass<1, double> refused{design::lowpass<1>({.cutoff = 50.0}, 0.01)}; // the cutoff at Nyquist
        CHECK(refused.step(1.0) == 0.0);
        LowPass<2, double> lpf{design::lowpass<2>({.cutoff = 10.0}, 1e-3)};
        CHECK_FALSE(lpf.set_gains(design::lowpass<2>({.cutoff = 600.0}, 1e-3)));
        for (int k = 0; k < 2000; ++k) {
            lpf.step(1.0);
        }
        CHECK(lpf.set_gains(design::lowpass<2>({.cutoff = 20.0}, 1e-3)));
        CHECK(lpf.step(1.0) == doctest::Approx(1.0).epsilon(1e-9)); // the delay lines kept: no bump at a constant
    }

    TEST_CASE("LowPass2nd runtime") {
        const auto        coeffs = design::lowpass<2>({.cutoff = 10.0f}, 0.001f); // 10 Hz cutoff, Butterworth, 1kHz sample rate
        LowPass<2, float> lpf{coeffs};

        lpf.reset();
        float output = lpf.step(1.0f); // Step input

        // The first sample of a step is the direct feedthrough b0 — a proper
        // 2nd-order low-pass barely responds on sample one. (The old buggy
        // coefficients made b0 ≈ 1, i.e. a near-passthrough; this guards against
        // regressing to that.)
        CHECK(output > 0.0f);
        CHECK(output == doctest::Approx(coeffs.sections[0].b0));
        CHECK(output < 0.01f); // nowhere near settled yet

        // Let it settle
        for (int i = 0; i < 2000; ++i) {
            output = lpf.step(1.0f);
        }

        // Should settle at 1.0. lowpass_2nd derives its numerator taps from the
        // unit-DC-gain identity (b0 + b1 + b2) = (1 + a1 + a2) by construction, so
        // unity DC gain holds exactly even under the test runner's -ffast-math (the
        // taps are dc_sum·{1/4, 1/2, 1/4}, exact powers of two).
        CHECK(output == doctest::Approx(1.0).epsilon(0.01));
    }

    TEST_CASE("Discrete delay runtime") {
        Delay<10, float> delay; // Max 10 sample delay
        CHECK(delay.set_delay(3));

        delay.reset();

        // Test impulse response
        float output = delay.step(1.0f);       // Input impulse at t=0
        CHECK(output == doctest::Approx(0.0)); // Should output 0 (no history)

        output = delay.step(0.0f);             // t=1
        CHECK(output == doctest::Approx(0.0)); // Still no output

        output = delay.step(0.0f);             // t=2
        CHECK(output == doctest::Approx(0.0)); // Still no output

        output = delay.step(0.0f);             // t=3
        CHECK(output == doctest::Approx(1.0)); // Should output the impulse from t=0

        output = delay.step(0.0f);             // t=4
        CHECK(output == doctest::Approx(0.0)); // Back to zero

        // Test reset
        delay.reset();
        output = delay.step(2.0f); // New impulse
        CHECK(output == doctest::Approx(0.0));

        output = delay.step(0.0f);
        CHECK(output == doctest::Approx(0.0));

        output = delay.step(0.0f);
        CHECK(output == doctest::Approx(0.0));

        output = delay.step(0.0f);
        CHECK(output == doctest::Approx(2.0)); // Should output the reset impulse
    }


    TEST_CASE("Delay<1> reports the delay it actually realizes") {
        Delay<1, double> d;
        CHECK(d.delay_samples() == 0);
        CHECK(d.step(5.0) == doctest::Approx(5.0));
        Delay<3, double> d3;
        CHECK(d3.delay_samples() == 1);
        CHECK(d3.step(5.0) == doctest::Approx(0.0));
        CHECK(d3.step(6.0) == doctest::Approx(5.0));
    }

    TEST_CASE("Delay takes a time that is a whole number of samples, and refuses one that is not") {
        Delay<10, float> d;
        CHECK(d.set_delay(0.003, 1e-3)); // 0.003/0.001 rounds below 3 in double: read as 3
        CHECK(d.delay_samples() == 3);
        CHECK(d.set_delay(0.0, 1e-3));
        CHECK(d.delay_samples() == 0);
        CHECK(d.set_delay(4.5e-3f, 0.5e-3f)); // float: 9 samples
        CHECK(d.delay_samples() == 9);

        CHECK(d.set_delay(0.003, 1e-3));
        CHECK_FALSE(d.set_delay(0.0035, 1e-3)); // half a sample: refused, never rounded
        CHECK_FALSE(d.set_delay(0.010, 1e-3));  // 10 samples: past MaxDelay − 1
        CHECK_FALSE(d.set_delay(-0.001, 1e-3));
        CHECK_FALSE(d.set_delay(0.001, 0.0));
        CHECK_FALSE(d.set_delay(10));
        CHECK(d.delay_samples() == 3); // nothing changed
    }

    TEST_CASE("Delay takes its delay at construction, in samples or as a time") {
        static constinit Delay<16, float> line{3};
        static constinit Delay<16, float> same{3e-3, 1e-3};
        static_assert(Delay<16, double>{15}.delay_samples() == 15);
        static_assert(Delay<4, double>{0}.delay_samples() == 0);
        static_assert(Delay<16, float>{4.5e-3f, 0.5e-3f}.delay_samples() == 9); // float: 9 samples
        CHECK(line.delay_samples() == 3);
        CHECK(same.delay_samples() == 3);
        CHECK(line.step(1.0f) == 0.0f);
        CHECK(line.step(0.0f) == 0.0f);
        CHECK(line.step(0.0f) == 0.0f);
        CHECK(line.step(0.0f) == 1.0f);

        // At run time a delay it cannot hold is refused as set_delay refuses it: the default stays
        volatile size_t        too_long = 16;
        const Delay<16, float> past{static_cast<size_t>(too_long)};
        CHECK(past.delay_samples() == 1);
        volatile double         half = 3.5e-3;
        const Delay<16, double> fraction{static_cast<double>(half), 1e-3};
        CHECK(fraction.delay_samples() == 1);
        const Delay<1, double> none{static_cast<size_t>(too_long)};
        CHECK(none.delay_samples() == 0);
    }

    TEST_CASE("Delay keeps its samples when the delay changes") {
        Delay<5, double> d;
        CHECK(d.set_delay(1));
        for (int k = 1; k <= 4; ++k) {
            static_cast<void>(d.step(static_cast<double>(k)));
        }
        CHECK(d.set_delay(3));
        CHECK(d.step(5.0) == 2.0); // three samples ago
        d.reset();
        CHECK(d.step(6.0) == 0.0);
        CHECK(d.delay_samples() == 3);
    }
} // TEST_SUITE

TEST_SUITE("Discrete designer guards") {
    TEST_CASE("lowpass_1st invalid Ts/fc returns zero coeffs") {
        const auto z_ts = design::lowpass_1st<double>({.cutoff = 10.0}, 0.0);
        CHECK(z_ts.b0 == doctest::Approx(0.0));
        CHECK(z_ts.b1 == doctest::Approx(0.0));
        CHECK(z_ts.a1 == doctest::Approx(0.0));

        const auto z_fc = design::lowpass_1st<double>({.cutoff = 0.0}, 0.001);
        CHECK(z_fc.b0 == doctest::Approx(0.0));

        // fc at/above Nyquist (fs=1000 → Nyquist 500)
        const auto z_nyq = design::lowpass_1st<double>({.cutoff = 500.0}, 0.001);
        CHECK(z_nyq.b0 == doctest::Approx(0.0));
    }

    TEST_CASE("a float low-pass section whose poles round onto z = 1 is refused, designed or cast, not ok with an output of 0 (#503)") {
        constexpr float  ts = 1e-4F;
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, int n) {
            float y = 0.0F;
            for (int k = 0; k < n; ++k) {
                y = filter.step(1.0F);
            }
            return y;
        };
        for (const float ratio : {3e-5F, 1e-5F, 1e-6F}) { // fc/fs
            CAPTURE(ratio);
            CHECK(design::lowpass_2nd({.cutoff = ratio / ts}, ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::lowpass<4>({.cutoff = ratio / ts}, ts).status == design::DesignStatus::invalid_parameter);
        }
        CHECK(design::lowpass_1st({.cutoff = 1e-9F / ts}, ts).status == design::DesignStatus::invalid_parameter);
        for (const double ratio : {1e-5, 1e-6}) {
            CAPTURE(ratio);
            const auto wide = design::lowpass_2nd({.cutoff = ratio / tsd}, tsd);
            REQUIRE(wide.success);
            CHECK(wide.as<float>().status == design::DesignStatus::invalid_parameter);
            CHECK(design::lowpass<2>({.cutoff = ratio / tsd}, tsd).as<float>().status == design::DesignStatus::invalid_parameter);
        }
        CHECK(design::lowpass_1st({.cutoff = 1e-9 / tsd}, tsd).as<float>().status == design::DesignStatus::invalid_parameter);

        //! What works stays: fc = fs/10⁴ designed in float, and a section with no DC gain or a pole on the circle.
        //! It settles to its gain at DC on every build, which Direct Form I missed by 14 to 25% (#519).
        const auto slow = design::lowpass_2nd({.cutoff = 1e-4F / ts}, ts);
        REQUIRE(slow.success);
        CHECK(settled(Biquad<float>{slow}, 200000) == doctest::Approx(1.0).epsilon(0.01));
        CHECK(settled(Biquad<float>{design::lowpass_2nd({.cutoff = 1e-3F / ts}, ts)}, 20000) == doctest::Approx(1.0).epsilon(0.01));
        CHECK(design::highpass_2nd({.cutoff = 10.0}, tsd).as<float>().success);
        const design::BiquadResult<double> integrator{.b0 = 1.0, .a1 = -1.0, .Ts = tsd};
        CHECK(integrator.as<float>().success);
    }

    TEST_CASE("every float second-order section far below the sample rate settles to its design's gain at DC, designed in float or in double (#519, #528)") {
        //! A step through each design at fc = fs/10⁴ and fs/10³, of a size that rounds its products, to within 1e-3
        //! of the design's gain at DC. Designed in float, a notch's, a peaking section's, or a shelf's taps hold
        //! that gain only to 15% there: the filter runs on the sums at z = 1 the design carries.
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, float x, int n) {
            volatile float reading = x; // read as a sensor's would, not a constant the compiler folds into the tick
            double         y = 0.0;
            for (int k = 0; k < n; ++k) {
                y = static_cast<double>(filter.step(reading));
            }
            return y;
        };
        const auto near_dc = [](double y, double gain, double x) { // within 1e-3 of the step, or of the gain's output where that is larger
            return std::abs(y - (gain * x)) < 1e-3 * std::max(std::abs(gain), 1.0) * x;
        };
        const auto designs = [](auto f, auto Ts) {
            using T = decltype(f);
            return damp::array<design::BiquadResult<T>, 9>{
                design::lowpass_2nd<T>({.cutoff = f}, Ts),
                design::highpass_2nd<T>({.cutoff = f}, Ts),
                design::bandpass<T>({.center = f, .Q = T{2}}, Ts),
                design::notch<T>({.center = f, .Q = T{2}}, Ts),
                design::allpass<T>({.center = f, .Q = T{2}}, Ts),
                design::peaking<T>({.frequency = f, .gain_db = T{6}}, Ts),
                design::peaking<T>({.frequency = f, .gain_db = T{-6}}, Ts),
                design::lowshelf<T>({.frequency = f, .gain_db = T{6}}, Ts),
                design::highshelf<T>({.frequency = f, .gain_db = T{-6}}, Ts),
            };
        };
        const damp::array<double, 9> gain{1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, std::pow(10.0, 6.0 / 20.0), 1.0};
        for (const double ratio : {1e-4, 1e-3}) {
            const int  n = static_cast<int>(40.0 / ratio);
            const auto in_double = designs(ratio / tsd, tsd);
            const auto in_float = designs(static_cast<float>(ratio / tsd), static_cast<float>(tsd));
            for (size_t i = 0; i < in_double.size(); ++i) {
                CAPTURE(ratio);
                CAPTURE(i);
                REQUIRE(in_double[i].success);
                REQUIRE(in_float[i].success);
                for (const float x : {1.0F, 0.7F}) {
                    CAPTURE(x);
                    const double x_d = static_cast<double>(x);
                    CHECK(near_dc(settled(Biquad<float>{in_double[i]}, x, n), gain[i], x_d));
                    CHECK(near_dc(settled(Biquad<float>{damp::as<float>(in_double[i])}, x, n), gain[i], x_d));
                    CHECK(near_dc(settled(Biquad<float>{in_float[i]}, x, n), gain[i], x_d));
                    CHECK(near_dc(settled(Biquad<double>{in_double[i]}, x, n), gain[i], x_d));
                }
            }
        }
        //! On the constants of a `constexpr` design, whose sums at an exact 0 are no terms, and in a cascade.
        static constexpr auto kLow = design::lowpass_2nd({.cutoff = 1.0}, tsd);
        static constexpr auto kHigh = design::highpass_2nd({.cutoff = 1.0}, tsd);
        static constexpr auto kNotch = design::notch<float>({.center = 1.0F, .Q = 2.0F}, static_cast<float>(tsd));
        static constexpr auto kSections = design::SecondOrderSectionsResult<2, double>{design::lowpass<3>({.cutoff = 1.0}, tsd)}; // its sections, which Law deploys as a cascade
        CHECK(near_dc(settled(Law<kLow, float>{}, 0.7F, 400000), 1.0, 0.7));
        CHECK(near_dc(settled(Law<kHigh, float>{}, 0.7F, 400000), 0.0, 0.7));
        CHECK(near_dc(settled(Law<kNotch, float>{}, 0.7F, 400000), 1.0, 0.7));
        CHECK(near_dc(settled(Law<kNotch, float>::Tunable{}, 0.7F, 400000), 1.0, 0.7));
        CHECK(near_dc(settled(Law<kSections, float>{}, 0.7F, 400000), 1.0, 0.7));
        CHECK(near_dc(settled(BiquadCascade<2, float>{kSections}, 0.7F, 400000), 1.0, 0.7));
    }

    TEST_CASE("every float second-order section far below the sample rate settles within a few ulps of its gain at DC (#531)") {
        //! Each section feeds the rounding of y back on 1 − a2: without it the rounding reached the gain at DC as
        //! (1 − a2)/κ ulps of y, 7e-5 of a low-pass at fs/10⁴. Within 1e-6 here, 8 ulps of 1.
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, float x, int n) {
            volatile float reading = x;
            double         y = 0.0;
            for (int k = 0; k < n; ++k) {
                y = static_cast<double>(filter.step(reading));
            }
            return y;
        };
        const auto                                         within_ulps = [](double y, double gain, double x) { return std::abs(y - (gain * x)) < 1e-6 * std::max(std::abs(gain), 1.0) * x; };
        constexpr double                                   ratio = 1e-4;
        const int                                          n = static_cast<int>(40.0 / ratio);
        const damp::array<design::BiquadResult<double>, 5> designs{
            design::lowpass_2nd({.cutoff = ratio / tsd}, tsd),
            design::highpass_2nd({.cutoff = ratio / tsd}, tsd),
            design::notch({.center = ratio / tsd, .Q = 2.0}, tsd),
            design::peaking({.frequency = ratio / tsd, .gain_db = -6.0}, tsd),
            design::lowshelf({.frequency = ratio / tsd, .gain_db = 6.0}, tsd),
        };
        const damp::array<double, 5> gain{1.0, 0.0, 1.0, 1.0, std::pow(10.0, 6.0 / 20.0)};
        for (size_t i = 0; i < designs.size(); ++i) {
            CAPTURE(i);
            REQUIRE(designs[i].success);
            const auto in_float = designs[i].as<float>();
            REQUIRE(in_float.success);
            for (const float x : {1.0F, 0.7F}) {
                CAPTURE(x);
                CHECK(within_ulps(settled(Biquad<float>{designs[i]}, x, n), gain[i], static_cast<double>(x)));
                CHECK(within_ulps(settled(Biquad<float>{in_float}, x, n), gain[i], static_cast<double>(x)));
            }
        }
        static constexpr auto kLow = design::lowpass_2nd({.cutoff = 1.0}, tsd);
        CHECK(within_ulps(settled(Law<kLow, float>{}, 0.7F, n), 1.0, 0.7));
        CHECK(within_ulps(settled(Law<kLow, float>::Tunable{}, 0.7F, n), 1.0, 0.7));
    }

    TEST_CASE("a float LowPass far below the sample rate settles within a few ulps of its gain at DC (#551)") {
        //! LowPass ran one difference equation in Direct Form I: in float, order 2 settled 9e-4 to 6% off at fs/5000
        //! and was refused at fs/10⁴, and order 1 settled 4e-4 off at fs/10⁵. Its Biquad sections settle within 1e-6.
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, float x, double ratio) {
            volatile float reading = x;
            double         y = 0.0;
            const int      n = static_cast<int>(40.0 / ratio);
            for (int k = 0; k < n; ++k) {
                y = static_cast<double>(filter.step(reading));
            }
            return y;
        };
        const auto off = [](double y, double x) { return std::abs(y - x) / x; };
        for (const float x : {1.0F, 0.7F}) {
            CAPTURE(x);
            const auto xd = static_cast<double>(x);
            CHECK(off(settled(LowPass<2, float>{design::lowpass<2>({.cutoff = 2e-4 / tsd}, tsd)}, x, 2e-4), xd) < 1e-6);
            CHECK(off(settled(LowPass<2, float>{design::lowpass<2>({.cutoff = 1e-4 / tsd}, tsd)}, x, 1e-4), xd) < 1e-6);
            CHECK(off(settled(LowPass<1, float>{design::lowpass<1>({.cutoff = 1e-5 / tsd}, tsd)}, x, 1e-5), xd) < 1e-6);
            CHECK(off(settled(LowPass{design::lowpass<2>({.cutoff = 1e-4F / 1e-4F}, 1e-4F)}, x, 1e-4), xd) < 1e-6); // designed in float
            CHECK(off(settled(LowPass{design::lowpass<1>({.cutoff = 1e-5F / 1e-4F}, 1e-4F)}, x, 1e-5), xd) < 1e-6);
        }
        static constexpr auto kLow2 = design::lowpass<2>({.cutoff = 1e-4 / tsd}, tsd);
        static constexpr auto kLow1 = design::lowpass<1>({.cutoff = 1e-5 / tsd}, tsd);
        CHECK(off(settled(Law<kLow2, float>{}, 0.7F, 1e-4), 0.7) < 1e-6);
        CHECK(off(settled(Law<kLow2, float>::Tunable{}, 0.7F, 1e-4), 0.7) < 1e-6);
        CHECK(off(settled(Law<kLow1, float>{}, 0.7F, 1e-5), 0.7) < 1e-6);
        static_assert(sizeof(Law<kLow1, float>) == 3 * sizeof(float)); // a first-order section on constants: x[n−1], y[n−1], and the rounding of y
        static_assert(sizeof(Law<kLow2, float>) == 4 * sizeof(float)); // a second-order one: x[n−1], x[n−1] − x[n−2], y[n−1], and a₂·Δy[n−1] with the rounding of y
    }

    TEST_CASE("set_gains keeps the delay line of Direct Form I, across a change of a2 and of order") {
        //! The section holds a2·Δy + e, which set_gains moves by the change in a2 times the last increment: the
        //! output then follows a Direct Form I section that switches its taps and keeps x[n−1], x[n−2], y[n−1], y[n−2].
        constexpr double                                   tsd = 1e-3;
        const damp::array<design::BiquadResult<double>, 4> steps{
            design::lowpass_2nd({.cutoff = 10.0}, tsd),
            design::notch({.center = 100.0, .Q = 2.0}, tsd),
            design::lowpass<1>({.cutoff = 20.0}, tsd).sections[0], // a2 = 0
            design::bandpass({.center = 50.0, .Q = 1.0}, tsd),
        };
        Biquad<double> f{steps[0]};
        double         x1 = 0.0, x2 = 0.0, y1 = 0.0, y2 = 0.0;
        double         worst = 0.0;
        for (size_t s = 0; s < steps.size(); ++s) {
            const auto& c = steps[s];
            REQUIRE(c.success);
            if (s > 0) {
                REQUIRE(f.set_gains(c));
            }
            for (int k = 0; k < 40; ++k) {
                const double x = std::sin(0.37 * static_cast<double>((40 * static_cast<int>(s)) + k)) + 0.5;
                const double y = (c.b0 * x) + (c.b1 * x1) + (c.b2 * x2) - (c.a1 * y1) - (c.a2 * y2);
                x2 = x1;
                x1 = x;
                y2 = y1;
                y1 = y;
                worst = std::max(worst, std::abs(f.step(x) - y));
            }
        }
        CHECK(worst < 1e-10); // without moving s by the change in a2, about 1e-2 at the first switch
    }

    TEST_CASE("a section's sums at z = 1 are its taps' where it is built by hand, and the filter gives back those it runs (#528)") {
        const design::BiquadResult<double> hand{.b0 = 0.5, .b1 = 0.25, .b2 = 0.125, .a1 = -0.5, .a2 = 0.25, .Ts = 1e-3};
        CHECK(hand.b_dc == 0.875);
        CHECK(hand.a_dc == 0.75);
        const design::FirstOrderSectionResult<double> first{.b0 = 0.5, .b1 = 0.25, .a1 = -0.5, .Ts = 1e-3};
        CHECK(first.b_dc == 0.75);
        CHECK(first.a_dc == 0.5);
        //! A float notch far below the sample rate: its sums are not its taps', and come back as installed.
        const auto notch = design::notch<float>({.center = 1.0F, .Q = 2.0F}, 1e-4F);
        REQUIRE(notch.success);
        CHECK(notch.b_dc != design::detail::dc_numerator(notch.b0, notch.b1, notch.b2));
        const auto held = Biquad<float>{notch}.gains();
        CHECK(held.b_dc == notch.b_dc);
        CHECK(held.a_dc == notch.a_dc);
        const auto low = design::lowpass_1st<float>({.cutoff = 1e-2F}, 1e-4F);
        const auto low_held = FirstOrderSection<float>{low}.gains();
        CHECK(low_held.b_dc == low.b_dc);
        CHECK(low_held.a_dc == low.a_dc);
        CHECK(low_held.b0 == low.b0);
    }

    TEST_CASE("a first-order section far below the sample rate settles to its gain at DC, in float (#529)") {
        //! Each sample adds κ·(x − y), under half an ulp of y once y is within ε/κ of the gain: Direct Form I and
        //! the form around z = 1 stalled 0.7% off at fs/10⁶ and 5% at fs/10⁷. Fed back, the rounding adds up.
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, float x, long n) {
            volatile float reading = x;
            double         y = 0.0;
            for (long k = 0; k < n; ++k) {
                y = static_cast<double>(filter.step(reading));
            }
            return y;
        };
        const auto near_dc = [](double y, double gain, double x) { return std::abs(y - (gain * x)) < 1e-3 * x; };
        for (const double ratio : {1e-3, 1e-4, 1e-6, 1e-7}) {
            const long n = static_cast<long>(2.5 / ratio); // e^(−2π·2.5): settled to 2e-7
            const auto low_d = design::lowpass_1st({.cutoff = ratio / tsd}, tsd);
            const auto low_f = design::lowpass_1st({.cutoff = static_cast<float>(ratio / tsd)}, static_cast<float>(tsd));
            const auto high_f = design::highpass_1st({.cutoff = static_cast<float>(ratio / tsd)}, static_cast<float>(tsd));
            CAPTURE(ratio);
            REQUIRE(low_d.success);
            REQUIRE(low_f.success);
            REQUIRE(high_f.success);
            for (const float x : {1.0F, 0.7F}) {
                CAPTURE(x);
                const double x_d = static_cast<double>(x);
                CHECK(near_dc(settled(FirstOrderSection<float>{low_d}, x, n), 1.0, x_d));
                CHECK(near_dc(settled(FirstOrderSection<float>{low_f}, x, n), 1.0, x_d));
                CHECK(near_dc(settled(FirstOrderSection<float>{high_f}, x, n), 0.0, x_d));
                CHECK(near_dc(settled(FirstOrderSection<double>{low_d}, x, n), 1.0, x_d));
            }
        }
        //! On the constants of a `constexpr` design: the high-pass's numerator at z = 1, exactly 0, is no term.
        static constexpr auto kLow = design::lowpass_1st({.cutoff = 1e-2}, tsd);
        static constexpr auto kHigh = design::highpass_1st({.cutoff = 1e-2}, tsd);
        CHECK(near_dc(settled(Law<kLow, float>{}, 0.7F, 4000000L), 1.0, 0.7));
        CHECK(near_dc(settled(Law<kHigh, float>{}, 0.7F, 4000000L), 0.0, 0.7));
        CHECK(near_dc(settled(Law<kLow, float>::Tunable{}, 0.7F, 4000000L), 1.0, 0.7));
        CHECK(near_dc(settled(Law<kLow, float>::Dense{kLow}, 0.7F, 4000000L), 1.0, 0.7));
    }

    TEST_CASE("an odd-order cascade far below the sample rate settles to its gain at DC, in float (#531)") {
        //! Its first-order section, a Biquad with a2 = 0, has no a2·d term to take out the rounding of y: it
        //! stalled up to 0.7% off at fs/10⁶ and 7% at fs/10⁷. Fed back as in FirstOrderSection, the rounding adds up. A second-order
        //! section at fs/10⁶ is refused in float, so the cascade's second section is at fs/10³, which holds its
        //! gain to 1e-5 (Biquad).
        constexpr double tsd = 1e-4;
        const auto       settled = [](auto filter, float x, long n) {
            volatile float reading = x;
            double         y = 0.0;
            for (long k = 0; k < n; ++k) {
                y = static_cast<double>(filter.step(reading));
            }
            return y;
        };
        const auto off = [](double y, double gain, double x) { return std::abs(y - (gain * x)) / x; }; // relative to the step
        const auto odd = [](const auto& first, auto ts) {
            using T = decltype(ts);
            const auto second = design::lowpass_2nd<T>({.cutoff = static_cast<T>(1e-3 / tsd), .Q = static_cast<T>(0.7)}, ts);
            return design::SecondOrderSectionsResult<2, T>{.sections = {first.sections[0], second}, .Ts = ts, .success = first.success && second.success, .status = design::DesignStatus::ok};
        };
        for (const double ratio : {1e-4, 1e-6, 1e-7}) {
            const long  n = static_cast<long>(3.0 / ratio); // e^(−2π·3): settled to 7e-9
            const float tsf = static_cast<float>(tsd);
            const auto  low_d = odd(design::lowpass<1>({.cutoff = ratio / tsd}, tsd), tsd);
            const auto  low_f = odd(design::lowpass<1>({.cutoff = static_cast<float>(ratio / tsd)}, tsf), tsf);
            const auto  high_f = odd(design::highpass<1>({.cutoff = static_cast<float>(ratio / tsd)}, tsf), tsf);
            CAPTURE(ratio);
            REQUIRE(low_d.success);
            REQUIRE(low_f.success);
            REQUIRE(high_f.success);
            for (const float x : {1.0F, 0.7F}) {
                CAPTURE(x);
                const double x_d = static_cast<double>(x);
                CHECK(off(settled(BiquadCascade<2, float>{low_d}, x, n), 1.0, x_d) < 3e-5);
                CHECK(off(settled(BiquadCascade<2, float>{low_f}, x, n), 1.0, x_d) < 3e-5);
                CHECK(off(settled(BiquadCascade<2, float>{high_f}, x, n), 0.0, x_d) < 3e-5);
                CHECK(off(settled(BiquadCascade<2, double>{low_d}, x, n), 1.0, x_d) < 3e-5);
            }
        }
        //! On the constants of a `constexpr` design: only the first-order section keeps the rounding of y.
        static constexpr auto kOdd = design::SecondOrderSectionsResult<2, double>{.sections = {design::lowpass<1>({.cutoff = 1e-2}, tsd).sections[0], design::lowpass_2nd({.cutoff = 10.0, .Q = 0.7}, tsd)}, .Ts = tsd, .success = true, .status = design::DesignStatus::ok};
        CHECK(off(settled(Law<kOdd, float>{}, 0.7F, 3000000L), 1.0, 0.7) < 3e-5);
        CHECK(off(settled(Law<kOdd, float>::Tunable{}, 0.7F, 3000000L), 1.0, 0.7) < 3e-5);
        CHECK(off(settled(Law<kOdd, float>::Dense{kOdd}, 0.7F, 3000000L), 1.0, 0.7) < 3e-5);
        static_assert(sizeof(Law<kOdd, float>) == 7 * sizeof(float)); // x[n−1], y[n−1], and the rounding of y; x[n−1], x[n−1] − x[n−2], y[n−1], and a₂·Δy[n−1] with the rounding of y
    }

    TEST_CASE("no float section reports success with a pole on or outside the unit circle, at any frequency or Q (#513)") {
        //! The stability triangle, in double, where sums of floats this close to it are exact.
        const auto inside = [](const auto& r) {
            const double a1 = static_cast<double>(r.a1);
            const double a2 = static_cast<double>(r.a2);
            return 1.0 + a1 + a2 > 0.0 && 1.0 - a1 + a2 > 0.0 && 1.0 - a2 > 0.0;
        };
        const auto each = [](auto f, auto Ts, auto judge) {
            using T = decltype(f);
            const T Q{T{0.75}};
            const T dB{6};
            judge("lowpass_2nd", design::lowpass_2nd<T>({.cutoff = f, .Q = Q}, Ts));
            judge("highpass_2nd", design::highpass_2nd<T>({.cutoff = f, .Q = Q}, Ts));
            judge("bandpass", design::bandpass<T>({.center = f, .Q = T{20}}, Ts));
            judge("notch", design::notch<T>({.center = f, .Q = T{20}}, Ts));
            judge("allpass", design::allpass<T>({.center = f, .Q = Q}, Ts));
            judge("peaking", design::peaking<T>({.frequency = f, .gain_db = dB, .Q = Q}, Ts));
            judge("lowshelf", design::lowshelf<T>({.frequency = f, .gain_db = dB, .Q = Q}, Ts));
            judge("highshelf", design::highshelf<T>({.frequency = f, .gain_db = dB, .Q = Q}, Ts));
        };
        constexpr float  ts = 1e-4F;
        constexpr double tsd = 1e-4;
        for (int i = 0; i <= 400; ++i) {
            const double ratio = 1e-7 * std::pow(10.0, i / 100.0); // fc/fs, from 1e-7 to 1e-3
            CAPTURE(ratio);
            for (const bool nyquist : {false, true}) { // that far from DC, or from Nyquist
                CAPTURE(nyquist);
                const double f = (nyquist ? 0.5 - ratio : ratio) / tsd;
                const auto   judge = [&](const std::string& name, const auto& r) {
                    CAPTURE(name);
                    CHECK((!r.success || inside(r)));
                    if (ratio < 2e-5 || ratio > 1e-4) { // lost for certain, or held
                        CHECK(r.success == (ratio > 1e-4));
                    }
                };
                each(static_cast<float>(f), ts, judge);
                each(f, tsd, [&](const std::string& name, const auto& r) { // designed in double, converted or installed
                    REQUIRE(r.success);
                    judge(name, damp::as<float>(r));
                    //! The filter's sums hold 1 − a1 + a2 to an ulp of 4 where the taps hold it to an ulp of 2, so next
                    //! to Nyquist it refuses a little more (#519).
                    Biquad<float> filter;
                    const bool    taken = filter.set_gains(r);
                    CHECK((!taken || damp::as<float>(r).success));
                    CHECK((taken || !damp::as<float>(r).success || (nyquist && ratio < 1e-4)));
                    CHECK(filter.valid() == taken);
                });
            }
            //! The float design holds 1 + a1 + a2 as well as a double design rounded once does.
            if (ratio > 1e-4) {
                const auto r = design::highpass_2nd<float>({.cutoff = static_cast<float>(ratio / tsd)}, ts);
                const auto d = design::highpass_2nd<double>({.cutoff = ratio / tsd}, tsd);
                CHECK((1.0 + static_cast<double>(r.a1) + static_cast<double>(r.a2)) == doctest::Approx(1.0 + d.a1 + d.a2).epsilon(0.25));
            }
        }

        //! A Q so high that a2 rounds to 1: the pair is on the circle.
        for (const float Q : {1e7F, 1e8F}) {
            CAPTURE(Q);
            CHECK(design::notch<float>({.center = 500.0F, .Q = Q}, ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::bandpass<float>({.center = 500.0F, .Q = Q}, ts).status == design::DesignStatus::invalid_parameter);
            CHECK(design::notch<double>({.center = 500.0, .Q = static_cast<double>(Q)}, tsd).as<float>().status == design::DesignStatus::invalid_parameter);
        }
        CHECK(design::notch<float>({.center = 500.0F, .Q = 1e4F}, ts).success);

        //! The first-order high-pass, whose a1 rounded to −1, and the runtimes that skipped as()'s test.
        CHECK(design::highpass_1st<float>({.cutoff = 1e-9F / ts}, ts).status == design::DesignStatus::invalid_parameter);
        CHECK(design::highpass<3, float>({.cutoff = 1e-5F / ts}, ts).status == design::DesignStatus::invalid_parameter);
        FirstOrderSection<float> washout;
        CHECK_FALSE(washout.set_gains(design::highpass_1st<double>({.cutoff = 1e-9 / tsd}, tsd)));
        CHECK_FALSE(washout.valid());
        BiquadCascade<2, float> cascade;
        CHECK_FALSE(cascade.set_gains(design::highpass<4, double>({.cutoff = 1e-5 / tsd}, tsd)));
        const Biquad<double> wide{design::highpass_2nd<double>({.cutoff = 1e-5 / tsd}, tsd)};
        Biquad<float>        narrow{wide};
        CHECK_FALSE(narrow.valid());
        CHECK(narrow.step(1.0F) == 0.0F);
    }

    TEST_CASE("lowpass_2nd refuses Q = 0 with invalid_parameter and zero coeffs") {
        const auto z = design::lowpass_2nd<double>({.cutoff = 10.0, .Q = 0.0}, 0.001);
        CHECK_FALSE(z.success);
        CHECK(z.status == design::DesignStatus::invalid_parameter);
        CHECK(z.b0 == doctest::Approx(0.0));
        CHECK(z.a1 == doctest::Approx(0.0));
    }

    TEST_CASE("highpass_1st matches Tustin and rejects invalid") {
        const auto ok = design::highpass_1st<double>({.cutoff = 10.0}, 0.001);
        // DC gain of high-pass: (b0+b1)/(1+a1) = 0
        const double dc = (ok.b0 + ok.b1) / (1.0 + ok.a1);
        CHECK(dc == doctest::Approx(0.0).epsilon(1e-12));
        CHECK(ok.b0 > 0.0);

        const auto bad = design::highpass_1st<double>({.cutoff = -1.0}, 0.001);
        CHECK(bad.b0 == doctest::Approx(0.0));
    }

    TEST_CASE("RBJ designers zero on bad Q or Nyquist") {
        const auto n = design::notch<double>({.center = 50.0, .Q = 0.0}, 0.001);
        CHECK(n.b0 == doctest::Approx(0.0));
        const auto bp = design::bandpass<double>({.center = 600.0, .Q = 5.0}, 0.001); // above Nyquist
        CHECK(bp.b0 == doctest::Approx(0.0));
    }

    TEST_CASE("discrete allpass puts −180° at f0, keeps |H| = 1 in float, and rejects invalid") {
        const auto c = design::allpass<double>({.center = 50.0, .Q = 0.7}, 0.001);
        CHECK(damp::isfinite(c.b0));
        CHECK(damp::isfinite(c.a1));
        const double dc = (c.b0 + c.b1 + c.b2) / (1.0 + c.a1 + c.a2);
        CHECK(dc == doctest::Approx(1.0).epsilon(1e-9));

        // Plain Tustin put the −180° point at 286 Hz for f0 = 400 Hz (Ts = 1 ms, Q = 0.7).
        for (const double f0 : {50.0, 150.0, 250.0, 400.0}) {
            const auto                 d = design::allpass<double>({.center = f0, .Q = 0.7}, 0.001);
            const std::complex<double> z = std::exp(std::complex<double>(0.0, -2.0 * pi * f0 * 0.001));
            const std::complex<double> h = (d.b0 + d.b1 * z + d.b2 * z * z) / (1.0 + d.a1 * z + d.a2 * z * z);
            CHECK(std::abs(h) == doctest::Approx(1.0).epsilon(1e-12));
            CHECK(std::abs(std::arg(h)) == doctest::Approx(pi).epsilon(1e-9));

            const auto                         f = design::allpass<float>({.center = static_cast<float>(f0), .Q = 0.7f}, 0.001f);
            const design::BiquadResult<double> fd{
                .b0 = static_cast<double>(f.b0),
                .b1 = static_cast<double>(f.b1),
                .b2 = static_cast<double>(f.b2),
                .a1 = static_cast<double>(f.a1),
                .a2 = static_cast<double>(f.a2),
            };
            for (const double w : {0.01, 0.5, 1.5, 3.0}) {
                CHECK(gain2(fd, w) == doctest::Approx(1.0).epsilon(1e-12)); // mirrored taps: exact under rounding
            }
        }

        const auto bad = design::allpass<double>({.center = 50.0, .Q = 0.0}, 0.001);
        CHECK(bad.b0 == doctest::Approx(0.0));
        CHECK(bad.a1 == doctest::Approx(0.0));
        const auto nyq = design::allpass<double>({.center = 600.0, .Q = 1.0}, 0.001);
        CHECK(nyq.b0 == doctest::Approx(0.0));
    }

    TEST_CASE("design::lowpass in float holds the poles one direct form lost, with unit DC gain (#551)") {
        //! One difference equation of order 3 or 4 in float was refused at lowpass<4>(1 Hz or 499 Hz, 1 kHz) and
        //! lowpass<3>(0.1 Hz, 1 kHz), and wandered 1 % about its DC gain at 10 Hz. Its sections hold each pole pair.
        const auto settled = [](auto filter) {
            float y = 0.0F;
            for (int k = 0; k < 400000; ++k) {
                y = filter.step(0.7F);
            }
            return static_cast<double>(y);
        };
        const auto f3 = design::lowpass<3>({.cutoff = 10.0F}, 1e-3F);
        const auto f4 = design::lowpass<4>({.cutoff = 10.0F}, 1e-3F);
        REQUIRE(f3.success);
        REQUIRE(f4.success);
        CHECK(settled(LowPass{f3}) == doctest::Approx(0.7).epsilon(1e-6));
        CHECK(settled(LowPass{f4}) == doctest::Approx(0.7).epsilon(1e-6));
        for (const auto& r : {design::lowpass<4>({.cutoff = 1.0F}, 1e-3F), design::lowpass<4>({.cutoff = 499.0F}, 1e-3F), design::lowpass<4>({.cutoff = 1.0}, 1e-3).as<float>()}) {
            REQUIRE(r.success);
            CHECK(LowPass{r}.valid());
        }
        CHECK(settled(LowPass{design::lowpass<3>({.cutoff = 0.1F}, 1e-3F)}) == doctest::Approx(0.7).epsilon(1e-6));
        CHECK(settled(LowPass<4, float>{design::lowpass<4>({.cutoff = 1.0}, 1e-3)}) == doctest::Approx(0.7).epsilon(1e-6));

        //! Where float loses a section's poles, the design is refused, made in float or converted, as lowpass_2nd's is.
        CHECK(design::lowpass<4>({.cutoff = 1e-5F / 1e-3F}, 1e-3F).status == design::DesignStatus::invalid_parameter);
        constexpr auto low = design::lowpass<4>({.cutoff = 1e-5 / 1e-3}, 1e-3);
        REQUIRE(low.success); // double holds these poles
        CHECK(low.as<float>().status == design::DesignStatus::invalid_parameter);
        CHECK_FALSE(LowPass<4, float>{low}.valid());
        LowPass<4, float> held{design::lowpass<4>({.cutoff = 50.0}, 1e-3)};
        CHECK_FALSE(held.set_gains(low));
        CHECK(held.valid());
    }

    TEST_CASE("design::lowpass is the Butterworth's sections, any order, and its model is of order N") {
        const auto lp = design::lowpass<5>({.cutoff = 30.0}, 1e-3);
        REQUIRE(lp.success);
        // The first-order section first, then the pairs from the lowest Q to the highest: Qₖ = 1 / (2 sin((2k − 1)π / 2N)).
        const auto                                         first = design::lowpass_1st({.cutoff = 30.0}, 1e-3);
        const damp::array<design::BiquadResult<double>, 3> sos{
            design::BiquadResult<double>{.b0 = first.b0, .b1 = first.b1, .a1 = first.a1},
            design::lowpass_2nd({.cutoff = 30.0, .Q = 1.0 / (2.0 * std::sin(3.0 * std::numbers::pi / 10.0))}, 1e-3),
            design::lowpass_2nd({.cutoff = 30.0, .Q = 1.0 / (2.0 * std::sin(std::numbers::pi / 10.0))}, 1e-3),
        };
        for (size_t i = 0; i < 3; ++i) {
            CHECK(lp.sections[i].a1 == doctest::Approx(sos[i].a1).epsilon(1e-12));
            CHECK(lp.sections[i].a2 == doctest::Approx(sos[i].a2).epsilon(1e-12));
            CHECK(lp.sections[i].b0 == doctest::Approx(sos[i].b0).epsilon(1e-12));
        }
        const StateSpace<5, 1, 1, double> sys = lp.to_state_space(); // one state for the first-order section
        CHECK(sys.Ts == 1e-3);
        LowPass       f{lp};
        BiquadCascade cascade{lp}; // a cascade runs the same sections
        ColVec<5>     x{};
        for (int k = 0; k < 60; ++k) {
            const double u = (k < 30) ? 1.0 : -0.5;
            const double y = (sys.C * x + sys.D * ColVec{u})(0, 0);
            const double out = f.step(u);
            CHECK(out == doctest::Approx(y).epsilon(1e-9));
            CHECK(out == doctest::Approx(cascade.step(u)).epsilon(1e-12)); // the same sections
            x = (sys.A * x) + (sys.B * ColVec{u});
        }
    }

    TEST_CASE("Padé delays refuse T_delay = 0 or non-finite as invalid_parameter") {
        CHECK(design::pade_delay_1st<double>(design::DelaySpec{.delay = 0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_2nd<double>(design::DelaySpec{.delay = 0.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_1st<double>({.delay = 0.0}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_2nd<double>({.delay = 0.0}, 1e-3).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("design::lowpass<N>({.cutoff = fc}, Ts) refuses an invalid cutoff or sample time") {
        CHECK(design::lowpass<1>({.cutoff = 0.0}, 0.001).status == design::DesignStatus::invalid_parameter);
        CHECK(design::lowpass<2>({.cutoff = 600.0}, 0.001).status == design::DesignStatus::invalid_parameter);
        CHECK(design::lowpass<3>({.cutoff = 10.0}, 0.0).status == design::DesignStatus::invalid_sample_time);
        // Third order: unit DC gain, each section's b_dc / a_dc = 1.
        const auto r3 = design::lowpass<3>({.cutoff = 20.0}, 0.001);
        REQUIRE(r3.success);
        for (const auto& c : r3.sections) {
            CHECK(c.b_dc / c.a_dc == doctest::Approx(1.0).epsilon(1e-9));
        }
    }

    TEST_CASE_TEMPLATE("design::lowpass<N> is the continuous design by prewarped Tustin", T, float, double) {
        // fc at a tenth of the sample rate, where the warping is 3 %
        const T    fc = T{100};
        const T    Ts = static_cast<T>(1e-3);
        const T    prewarped = damp::tan(damp::numbers::pi_v<T> * fc * Ts) / (damp::numbers::pi_v<T> * Ts);
        const auto check = [&](const auto& res, const auto& continuous, double tol) {
            REQUIRE(res.success);
            REQUIRE(continuous.success);
            const auto sd = discretize(continuous.tf.to_state_space().value(), Ts, DiscretizationMethod::Tustin);
            REQUIRE(sd);
            LowPass                 lpf{res};
            decltype(sd->A * sd->B) x{}; // the state, on a step of 1
            for (int k = 0; k < 30; ++k) {
                CHECK(static_cast<double>(lpf.step(T{1})) == doctest::Approx(static_cast<double>((sd->C * x + sd->D)(0, 0))).epsilon(tol));
                x = (sd->A * x) + sd->B;
            }
        };
        const double tol = 1e4 * static_cast<double>(eps<T>());
        check(design::lowpass<1>({.cutoff = fc}, Ts), design::lowpass<1>(design::CutoffSpec{.cutoff = prewarped}), tol);
        check(design::lowpass<2>({.cutoff = fc}, Ts), design::lowpass<2>(design::CutoffSpec{.cutoff = prewarped}), tol);
        check(design::lowpass<3>({.cutoff = fc}, Ts), design::lowpass<3>(design::CutoffSpec{.cutoff = prewarped}), tol);
        check(design::lowpass<4>({.cutoff = fc}, Ts), design::lowpass<4>(design::CutoffSpec{.cutoff = prewarped}), tol);
    }
}

namespace {

// What every runtime of an IIR or FIR design answers for, on a design and a redesign at 1 kHz.
template<typename Res>
void check_filter_contract(const Res& res, const Res& redesign) {
    using T = std::remove_cvref_t<decltype(res.Ts)>;
    const auto near = [](T a, T b) { return damp::abs(a - b) <= T{1000} * eps<T>(); }; // two copies of a filter may round apart
    REQUIRE(res.success);
    REQUIRE(redesign.success);
    using Runtime = decltype([](const Res& r) {
        if constexpr (requires { LowPass{r}; }) {
            return LowPass{r};
        } else if constexpr (requires { r.sections; }) {
            return BiquadCascade{r};
        } else if constexpr (requires { r.n_taps; }) {
            return FirFilter{r};
        } else if constexpr (requires { r.b2; }) {
            return Biquad{r};
        } else {
            return FirstOrderSection{r};
        }
    }(res));

    Runtime f{res};
    CHECK(f.valid());
    CHECK(f.sample_time() == res.Ts);
    CHECK(f.gains().success);
    Runtime same{f.gains()};
    for (int k = 0; k < 20; ++k) {
        const T x = damp::sin(static_cast<T>(0.7) * static_cast<T>(k));
        const T y = f.step(x);
        CHECK(near(y, same.step(x)));
        if constexpr (requires { f.last_output(); }) { // an IIR runtime's; a FIR holds no output
            CHECK(f.last_output() == y);
        }
    }

    Res failed{res};
    failed.success = false;
    failed.status = design::DesignStatus::invalid_parameter;
    Res no_period{res};
    no_period.Ts = T{0};
    for (const Res& bad : {failed, no_period}) {
        Runtime refused{bad};
        CHECK_FALSE(refused.valid());
        CHECK_FALSE(refused.gains().success);
        CHECK(refused.step(T{1}) == T{0});
        CHECK_FALSE(f.set_gains(bad));
        CHECK(f.valid());
        CHECK(f.sample_time() == res.Ts);
    }

    Runtime empty{};
    CHECK_FALSE(empty.valid());
    CHECK(empty.step(T{1}) == T{0}); // as a refused design: one behavior for no design (#551)
    CHECK(empty.step(T{1}) == T{0});
    CHECK(empty.set_gains(redesign));
    CHECK(empty.valid());

    // No test on the tick: a NaN stays in an IIR filter until reset(), and leaves a FIR with its last tap.
    Runtime fresh{res};
    f.reset();
    static_cast<void>(f.step(test::runtime_nan<T>()));
    CHECK_FALSE(damp::isfinite(f.step(T{1})));
    f.reset();
    for (int k = 0; k < 5; ++k) {
        CHECK(near(f.step(T{1}), fresh.step(T{1})));
    }
}

} // namespace

TEST_CASE_TEMPLATE("every filter runtime has valid(), gains(), sample_time() and set_gains(res)", T, float, double) {
    const T Ts = static_cast<T>(1e-3);
    check_filter_contract(design::highpass_1st({.cutoff = T{5}}, Ts), design::lowpass_1st({.cutoff = T{50}}, Ts));
    check_filter_contract(design::notch({.center = T{50}, .Q = T{5}}, Ts), design::notch({.center = T{60}, .Q = T{5}}, Ts));
    check_filter_contract<design::SecondOrderSectionsResult<3, T>>(design::lowpass<5>({.cutoff = T{50}}, Ts), design::highpass<5>({.cutoff = T{50}}, Ts)); // a cascade
    check_filter_contract(design::lowpass<3>({.cutoff = T{50}}, Ts), design::lowpass<3>({.cutoff = T{70}}, Ts));
    check_filter_contract(design::lowpass<2>({.cutoff = T{50}}, Ts), design::lowpass<2>({.cutoff = T{70}}, Ts));
    check_filter_contract(design::fir<16>({.taps = 9, .cutoff = T{100}}, Ts), design::fir<16>({.taps = 9, .cutoff = T{50}}, Ts));
}

TEST_SUITE("Coeff <-> StateSpace conversion") {
    TEST_CASE("First-order coeffs round-trip through a discrete state space") {
        const design::FirstOrderSectionResult<double> c{.b0 = 0.3, .b1 = 0.2, .a1 = -0.5, .Ts = 0.001};
        const auto                                    sys = c.to_state_space();
        CHECK(sys.is_discrete());

        const auto c2 = design::to_coeffs(sys); // sys already discrete: no re-discretization
        CHECK(c2.b0 == doctest::Approx(c.b0));
        CHECK(c2.b1 == doctest::Approx(c.b1));
        CHECK(c2.a1 == doctest::Approx(c.a1));
    }

    TEST_CASE("Second-order coeffs round-trip with D != 0") {
        // notch has b0 != 0, so the D-dependent numerator terms (b1's −D·trace and
        // the full b2) must be correct — the case the old to_coeffs got wrong.
        constexpr auto c = design::notch<double>({.center = 50.0, .Q = 5.0}, 1.0 / 1000.0);
        constexpr auto back = design::to_coeffs(c.to_state_space());
        static_assert(back.success && damp::abs(back.b1 - c.b1) < 1e-12 && damp::abs(back.b2 - c.b2) < 1e-12 && damp::abs(back.a2 - c.a2) < 1e-12);
        REQUIRE(c.b0 != doctest::Approx(0.0));

        const auto sys = c.to_state_space();
        const auto c2 = design::to_coeffs(sys);
        CHECK(c2.b0 == doctest::Approx(c.b0));
        CHECK(c2.b1 == doctest::Approx(c.b1));
        CHECK(c2.b2 == doctest::Approx(c.b2));
        CHECK(c2.a1 == doctest::Approx(c.a1));
        CHECK(c2.a2 == doctest::Approx(c.a2));
    }

    TEST_CASE("to_coeffs of a transfer function in s is constexpr: Tustin's coefficients") {
        // At Ts = 1, s + 2 = 4/(1 + z⁻¹): 1/(s + 2) is (1 + z⁻¹)/4, and 4/(s + 2)² is (1 + z⁻¹)²/4.
        constexpr auto first = design::to_coeffs(TransferFunction<1, 2, double>{.num = {1.0}, .den = {1.0, 2.0}}, 1.0);
        static_assert(first.success && damp::abs(first.b0 - 0.25) < 1e-15 && damp::abs(first.b1 - 0.25) < 1e-15 && damp::abs(first.a1) < 1e-15);
        constexpr auto second = design::to_coeffs(TransferFunction<3, 3, double>{.num = {0.0, 0.0, 4.0}, .den = {1.0, 4.0, 4.0}}, 1.0);
        static_assert(second.success && damp::abs(second.b0 - 0.25) < 1e-15 && damp::abs(second.b1 - 0.5) < 1e-15 && damp::abs(second.b2 - 0.25) < 1e-15 && damp::abs(second.a2) < 1e-15);
    }

    TEST_CASE("Biquad coeffs and their state-space realization share an impulse response") {
        const double   Ts = 1.0 / 2000.0;
        const auto     c = design::peaking<double>({.frequency = 100.0, .gain_db = 6.0, .Q = 2.0}, Ts); // D != 0
        Biquad<double> bq{c};
        const auto     sys = c.to_state_space();

        ColVec<2, double> x{};
        for (int k = 0; k < 32; ++k) {
            const double u = (k == 0) ? 1.0 : 0.0; // impulse
            const double y_bq = bq.step(u);
            const double y_ss = (sys.C * x)(0, 0) + (sys.D(0, 0) * u);
            x = (sys.A * x) + (sys.B * u);
            CHECK(y_ss == doctest::Approx(y_bq).epsilon(1e-9));
        }
    }
}
TEST_SUITE("Section sums against their taps") {
    //! A sum at z = 1 off its taps by more than rounding is taken from the taps: taps changed after the design, or set
    //! one by one, run as written (detail::kept_sums), and a design's own sums are kept.
    const auto settled = [](auto filter) {
        float y = 0.0F;
        for (int k = 0; k < 20000; ++k) {
            y = filter.step(1.0F);
        }
        return y;
    };
    const auto taps_gain = [](const auto& g) {
        const double b = static_cast<double>(g.b0) + static_cast<double>(g.b1) + static_cast<double>(g.b2);
        const double a = 1.0 + static_cast<double>(g.a1) + static_cast<double>(g.a2);
        return b / a;
    };

    TEST_CASE("a Biquad retuned through its gains() runs the taps it was given") {
        Biquad<float> f{design::lowpass_2nd({.cutoff = 10.0F}, 1e-3F)};
        auto          g = f.gains();
        g.a1 *= 0.99F;
        g.a2 = -1.0F - g.a1 + 0.01F; // a stable section with 1 + a1 + a2 = 0.01, whose DC gain is the taps' sum over it
        REQUIRE(f.set_gains(g));
        CHECK(settled(f) == doctest::Approx(taps_gain(g)).epsilon(1e-3));
        CHECK(f.gains().a1 == doctest::Approx(g.a1).epsilon(1e-6));
    }

    TEST_CASE("a BiquadResult filled member by member runs its taps' sums") {
        const auto                  d = design::lowpass_2nd({.cutoff = 10.0F}, 1e-3F);
        design::BiquadResult<float> r{};
        r.b0 = d.b0;
        r.b1 = d.b1;
        r.b2 = d.b2;
        r.a1 = d.a1;
        r.a2 = d.a2;
        r.Ts = d.Ts;
        Biquad<float> f{r};
        REQUIRE(f.valid());
        CHECK(settled(f) == doctest::Approx(1.0).epsilon(2e-3));
    }

    TEST_CASE("a design's own sums are kept where its taps agree with them") {
        const auto d = design::notch({.center = 0.2F, .Q = 2.0F}, 1e-3F); // fc·Ts = 2e-4: the taps alone lose the gain at DC
        REQUIRE(d.success);
        Biquad<float> f{d};
        CHECK(f.gains().b_dc == d.b_dc);
        CHECK(f.gains().a_dc == d.a_dc);
    }

    TEST_CASE("a FirstOrderSection retuned through its gains(), or filled member by member, runs its taps") {
        FirstOrderSection<float> f{design::lowpass_1st({.cutoff = 10.0F}, 1e-3F)};
        auto                     g = f.gains();
        g.a1 = -0.98F; // 1 + a1 = 0.02
        REQUIRE(f.set_gains(g));
        const double gain = (static_cast<double>(g.b0) + static_cast<double>(g.b1)) / (1.0 + static_cast<double>(g.a1));
        CHECK(settled(f) == doctest::Approx(gain).epsilon(1e-3));

        design::FirstOrderSectionResult<float> r{};
        r.b0 = 0.01F;
        r.a1 = -0.99F;
        r.Ts = 1e-3F;
        FirstOrderSection<float> h{r};
        REQUIRE(h.valid());
        CHECK(settled(h) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("a numerator changed without its b_dc keeps the design's a_dc") {
        //! The two sums are decided apart: the taps' denominator at fc·Ts = 2e-4 would lose the gain at DC.
        const auto d = design::notch({.center = 0.2F, .Q = 2.0F}, 1e-3F);
        REQUIRE(d.success);
        Biquad<float> f{d};
        auto          g = f.gains();
        g.b0 += 1e-3F;
        REQUIRE(f.set_gains(g));
        CHECK(f.gains().a_dc == d.a_dc);
        CHECK(f.gains().b_dc == doctest::Approx((g.b0 + g.b1) + g.b2).epsilon(1e-6));
    }

    TEST_CASE("a section with a pole at z = 1 runs a numerator changed without its b_dc") {
        //! a_dc = 0: the gain at DC is not finite, so the numerator is compared alone.
        FirstOrderSection<float> f{design::FirstOrderSectionResult<float>{.b0 = 1e-3F, .b1 = 0.0F, .a1 = -1.0F, .Ts = 1e-3F}};
        REQUIRE(f.valid());
        auto g = f.gains();
        g.b0 = 2e-3F;
        REQUIRE(f.set_gains(g));
        CHECK(f.gains().b_dc == doctest::Approx(g.b0 + g.b1).epsilon(1e-6));
        CHECK(f.gains().a_dc == 0.0F);
    }

    TEST_CASE("LowPass and Delay tick in a constant expression") {
        static_assert([] {
            LowPass low{design::lowpass<3>({.cutoff = 50.0}, 1e-3)};
            double  y = 0.0;
            for (int k = 0; k < 200; ++k) {
                y = low.step(1.0);
            }
            return damp::abs(y - 1.0) < 1e-6;
        }());
        static_assert([] {
            Delay<4, double> delay{2};
            static_cast<void>(delay.step(1.0));
            static_cast<void>(delay.step(2.0));
            return delay.step(3.0) == 1.0;
        }());
    }
} // TEST_SUITE

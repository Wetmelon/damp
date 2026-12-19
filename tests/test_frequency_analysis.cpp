// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <plotlypp/figure.hpp>
#include <vector>

#include "damp/analysis/analysis.hpp"
#include "damp/backend.hpp"
#include "damp/design/stability.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

/**
 * @brief Tests for system analysis functions (analysis.hpp)
 *
 * Covers controllability, observability, Bode response, DC gain,
 * gain/phase margins, bandwidth, pole analysis, and damping.
 */

TEST_SUITE("Analysis - Controllability and Observability") {
    TEST_CASE("Controllable 2x2 system") {
        // A = [0 1; -2 -3], B = [0; 1]
        // Controllability matrix [B, AB] = [0 1; 1 -3] — rank 2
        Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
        Matrix B{{0.0}, {1.0}};

        auto Co = stability::controllability_matrix(A, B);
        CHECK(stability::rank(Co) == 2);
        CHECK(stability::is_controllable(A, B));

        // Compile-time check
        static_assert(stability::is_controllable(
            Matrix{{0.0, 1.0}, {-2.0, -3.0}},
            Matrix{{0.0}, {1.0}}
        ));
    }

    TEST_CASE("Uncontrollable 2x2 system") {
        // A = [1 0; 0 2], B = [0; 0] — zero input, uncontrollable
        Matrix A{{1.0, 0.0}, {0.0, 2.0}};
        Matrix B{{0.0}, {0.0}};

        CHECK_FALSE(stability::is_controllable(A, B));
    }

    TEST_CASE("Observable 2x2 system") {
        Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
        Matrix C{{1.0, 0.0}};

        auto Ob = stability::observability_matrix(A, C);
        CHECK(stability::rank(Ob) == 2);
        CHECK(stability::is_observable(A, C));
    }

    TEST_CASE("Unobservable 2x2 system") {
        // A diagonal, C only sees first state, second state unobservable
        Matrix A{{1.0, 0.0}, {0.0, 2.0}};
        Matrix C{{1.0, 0.0}};

        auto Ob = stability::observability_matrix(A, C);
        // Ob = [1 0; 1 0] — rank 1, not rank 2
        CHECK(stability::rank(Ob) == 1);
        CHECK_FALSE(stability::is_observable(A, C));
    }

    TEST_CASE("Controllable 3x3 system") {
        // Companion form: always controllable
        Matrix A{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {-6.0, -11.0, -6.0}};
        Matrix B{{0.0}, {0.0}, {1.0}};

        CHECK(stability::is_controllable(A, B));
    }

    TEST_CASE("MIMO controllability") {
        Matrix A{{0.0, 1.0}, {-2.0, -3.0}};
        Matrix B{{1.0, 0.0}, {0.0, 1.0}};

        auto Co = stability::controllability_matrix(A, B);
        // Controllability matrix is 2x4, should have rank 2
        CHECK(stability::rank(Co) == 2);
        CHECK(stability::is_controllable(A, B));
    }

    TEST_CASE_TEMPLATE("is_controllable and is_observable take a StateSpace, in either time domain", T, float, double) {
        //! Two decoupled modes: the input drives the first only, the output reads the second only
        const StateSpace sys{
            .A = Matrix<2, 2, T>{{T{-1}, T{0}}, {T{0}, T{-2}}},
            .B = Matrix<2, 1, T>{{T{1}}, {T{0}}},
            .C = Matrix<1, 2, T>{{T{0}, T{1}}},
        };
        CHECK_FALSE(stability::is_controllable(sys));
        CHECK_FALSE(stability::is_observable(sys));
        CHECK(stability::is_controllable(sys) == stability::is_controllable(sys.A, sys.B));

        StateSpace coupled = sys;
        coupled.A(1, 0) = T{1};           // the first mode now drives the second, which the output reads
        coupled.Ts = static_cast<T>(0.1); // the test is the same in discrete time
        CHECK(stability::is_controllable(coupled));
        CHECK(stability::is_observable(coupled));
    }

    TEST_CASE("Matrix rank computation") {
        // Full rank 3x3
        Matrix M1{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
        CHECK(stability::rank(M1) == 3);

        // Rank 2 (third row = first + second)
        Matrix M2{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}};
        CHECK(stability::rank(M2) == 2);

        // Rank 1
        Matrix M3{{1.0, 2.0, 3.0}, {2.0, 4.0, 6.0}, {3.0, 6.0, 9.0}};
        CHECK(stability::rank(M3) == 1);
    }
}

TEST_SUITE("Analysis - Bode Response") {
    TEST_CASE("First-order lowpass Bode data") {
        // G(s) = 1/(s+1), DC gain = 0 dB, -3dB at ω=1 rad/s
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}}
        };

        auto omega = analysis::geomspace(0.01, 100.0, 200);
        auto result = analysis::bode(sys, omega);

        // DC gain should be 0 dB
        CHECK(result.points[0].magnitude_db == doctest::Approx(0.0).epsilon(0.1));

        // At ω=1, magnitude should be -3 dB
        // Find the point closest to ω=1
        auto bw = result.bandwidth();
        REQUIRE(bw.has_value());
        CHECK(bw.value() == doctest::Approx(1.0).epsilon(0.05));

        // Phase at DC should be ~0°
        CHECK(result.points[0].phase_deg == doctest::Approx(0.0).epsilon(1.0));
    }

    TEST_CASE("Second-order system Bode response") {
        // G(s) = wn²/(s² + 2*zeta*wn*s + wn²)
        // wn = 10 rad/s, zeta = 0.5
        double     wn = 10.0;
        double     zeta = 0.5;
        StateSpace sys{
            .A = Matrix<2, 2>{{0.0, 1.0}, {-wn * wn, -2 * zeta * wn}},
            .B = Matrix<2, 1>{{0.0}, {wn * wn}},
            .C = Matrix{{1.0, 0.0}},
            .D = Matrix{{0.0}}
        };

        auto omega = analysis::geomspace(0.1, 1000.0, 500);
        auto result = analysis::bode(sys, omega);

        // DC gain should be 0 dB (unity)
        CHECK(result.points[0].magnitude_db == doctest::Approx(0.0).epsilon(0.1));

        // There should be a resonant peak around wn (zeta < 0.707)
        double peak_db = -300;
        for (const auto& pt : result.points) {
            peak_db = damp::max(pt.magnitude_db, peak_db);
        }
        CHECK(peak_db > 0.0); // Should have resonant peak above 0 dB
    }

    TEST_CASE("Bode from transfer function coefficients") {
        // G(s) = 10/(s+10), highest power first: num = {10}, den = {1, 10}
        std::array<double, 1> num = {10.0};
        std::array<double, 2> den = {1.0, 10.0};

        auto omega = analysis::geomspace(0.1, 1000.0, 200);
        auto result = analysis::bode(num, den, omega);

        // DC gain = 10/10 = 1 = 0 dB
        CHECK(result.points[0].magnitude_db == doctest::Approx(0.0).epsilon(0.1));
    }

    TEST_CASE("TF bode is invariant to scaling the denominator") {
        TransferFunction<1, 2, double> tf{{1e-15}, {1e-15, 1e-15}};
        const auto                     b = analysis::bode(tf, std::vector<double>{1.0});
        REQUIRE(b.points.size() == 1);
        CHECK(b.points[0].magnitude == doctest::Approx(1.0 / std::sqrt(2.0)));
    }
}

TEST_SUITE("Analysis - Stability Margins") {
    TEST_CASE("Gain and phase margin of first-order system") {
        // G(s) = 10/(s+1) — gain margin infinite (phase never crosses -180°)
        // Phase margin: at crossover |G(jω)| = 1, find phase
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{10.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}}
        };

        auto omega = analysis::geomspace(0.01, 1000.0, 1000);
        auto result = analysis::bode(sys, omega);

        // Phase margin should exist (there is a 0 dB crossing)
        auto pm = result.phase_margin();
        REQUIRE(pm.has_value());
        CHECK(pm->first > 0.0);  // Positive = stable
        CHECK(pm->second > 0.0); // Crossover frequency

        // Gain margin should not exist (first-order system phase never hits -180°)
        auto gm = result.gain_margin();
        CHECK_FALSE(gm.has_value());
    }

    TEST_CASE("Phase margin of integrator with gain") {
        // G(s) = K/s — always 90° phase lag, PM = 90° when |G|=1 at ω=K
        // Use state-space: A=0, B=K, C=1, D=0
        double     K = 5.0;
        StateSpace sys{
            .A = Matrix{{0.0}},
            .B = Matrix<1, 1>{{K}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}}
        };

        auto omega = analysis::geomspace(0.01, 1000.0, 2000);
        auto result = analysis::bode(sys, omega);

        auto pm = result.phase_margin();
        REQUIRE(pm.has_value());
        // Pure integrator has -90° phase everywhere, so PM = 180 - 90 = 90°
        CHECK(pm->first == doctest::Approx(90.0).epsilon(2.0));
    }

    TEST_CASE("Gain margin finds a +180 deg phase crossover") {
        // L = (s+1)^2 / s^3: phase -270 -> -90, crosses -180 (wrapped +180) at w = 1, |L| = 2.
        TransferFunction<3, 4, double> tf{{1.0, 2.0, 1.0}, {1.0, 0.0, 0.0, 0.0}};
        const auto                     b = analysis::bode(tf, analysis::geomspace(0.01, 100.0, 2000));
        const auto                     gm = b.gain_margin();
        REQUIRE(gm.has_value());
        CHECK(gm->first == doctest::Approx(-20.0 * std::log10(2.0)).epsilon(1e-3));
        CHECK(gm->second == doctest::Approx(1.0).epsilon(1e-2));
    }
}

TEST_SUITE("Analysis - Phase Wrapping") {
    TEST_CASE("canonical phase margin maps to (-180, 180]") {
        CHECK(analysis::detail::canonical_phase_margin(540.0) == doctest::Approx(180.0));
        CHECK(analysis::detail::canonical_phase_margin(181.0) == doctest::Approx(-179.0));
        CHECK(analysis::detail::canonical_phase_margin(-180.0) == doctest::Approx(180.0));
        CHECK(analysis::detail::canonical_phase_margin(-179.0) == doctest::Approx(-179.0));
    }

    TEST_CASE("canonical phase margin supports float") {
        constexpr float wrapped = analysis::detail::canonical_phase_margin(181.0f);
        static_assert(wrapped < 0.0f);
        CHECK(wrapped == doctest::Approx(-179.0f));
    }
}

TEST_SUITE("Analysis - DC Gain") {
    TEST_CASE("DC gain of first-order system") {
        // G(s) = 5/(s+2) — DC gain = 5/2 = 2.5
        StateSpace sys{
            .A = Matrix{{-2.0}},
            .B = Matrix{{5.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}}
        };

        auto dc = analysis::dcgain(sys);
        REQUIRE(dc.has_value());
        CHECK((*dc)(0, 0) == doctest::Approx(2.5).epsilon(1e-12));
    }

    TEST_CASE("DC gain of discrete system") {
        // Discrete first-order: A=0.9, B=0.1, C=1, D=0
        // DC gain = C*(I-A)^{-1}*B = 1*(1-0.9)^{-1}*0.1 = 10*0.1 = 1.0
        StateSpace sys{
            .A = Matrix{{0.9}},
            .B = Matrix{{0.1}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
            .Ts = 0.01
        };

        auto dc = analysis::dcgain(sys);
        REQUIRE(dc.has_value());
        CHECK((*dc)(0, 0) == doctest::Approx(1.0).epsilon(1e-10));
    }
}

TEST_SUITE("Analysis - Pole Analysis") {
    TEST_CASE("Natural frequency and damping of 2nd order system") {
        // G(s) = wn²/(s² + 2*zeta*wn*s + wn²)
        // Poles at s = -zeta*wn ± wn*sqrt(1-zeta²)*j
        double       wn = 10.0;
        double       zeta = 0.7;
        Matrix<2, 2> A{{0.0, 1.0}, {-wn * wn, -2 * zeta * wn}};

        const auto info = analysis::damp(A);
        REQUIRE(info.has_value());

        // Both poles should have natural frequency ≈ wn
        for (const auto& p : *info) {
            CHECK(p.natural_freq == doctest::Approx(wn).epsilon(1e-6));
            CHECK(p.damping_ratio == doctest::Approx(zeta).epsilon(1e-6));
        }
    }

    TEST_CASE("Continuous stability check") {
        // Stable: eigenvalues in LHP
        Matrix A_stable{{0.0, 1.0}, {-2.0, -3.0}};
        CHECK(stability::is_stable(StateSpace<2, 1, 1>{.A = A_stable}));

        // Unstable: positive real eigenvalue
        Matrix A_unstable{{0.0, 1.0}, {2.0, -1.0}};
        CHECK_FALSE(stability::is_stable(StateSpace<2, 1, 1>{.A = A_unstable}));
    }

    TEST_CASE("Pole computation") {
        Matrix     A{{0.0, 1.0}, {-6.0, -5.0}};
        const auto p = analysis::poles(A);
        REQUIRE(p.has_value());
        // Poles at s = -2, -3
        // Sort by real part
        auto r0 = (*p)[0].real();
        auto r1 = (*p)[1].real();
        if (r0 > r1) {
            damp::swap(r0, r1);
        }
        CHECK(r0 == doctest::Approx(-3.0).epsilon(1e-10));
        CHECK(r1 == doctest::Approx(-2.0).epsilon(1e-10));
    }
}

TEST_SUITE("Analysis - Unwrapped Margins and Discrete Bode") {
    TEST_CASE("Phase unwrap removes 180-degree discontinuity") {
        std::vector<double> wrapped{170.0, 179.0, -179.0, -170.0};
        auto                unwrapped = analysis::unwrap_phase_deg(wrapped);

        REQUIRE(unwrapped.size() == wrapped.size());
        CHECK(unwrapped[0] == doctest::Approx(170.0));
        CHECK(unwrapped[1] == doctest::Approx(179.0));
        CHECK(unwrapped[2] == doctest::Approx(181.0));
        CHECK(unwrapped[3] == doctest::Approx(190.0));
    }

    TEST_CASE("Unwrapped phase and gain margins handle wrapped trajectories") {
        analysis::BodeResult<double> result_pm{};
        result_pm.points.push_back({1.0, 1.122018454, 1.0, 170.0});
        result_pm.points.push_back({2.0, 0.891250938, -1.0, 170.0});

        auto pm = analysis::phase_margin_unwrapped(result_pm);
        REQUIRE(pm.has_value());
        CHECK(pm->first == doctest::Approx(-10.0).epsilon(1e-9));
        CHECK(pm->second == doctest::Approx(1.5).epsilon(1e-9));

        analysis::BodeResult<double> result_gm{};
        result_gm.points.push_back({10.0, 0.501187234, -6.0, -179.0});
        result_gm.points.push_back({20.0, 0.630957344, -4.0, 179.0});

        auto gm = analysis::gain_margin_unwrapped(result_gm);
        REQUIRE(gm.has_value());
        CHECK(gm->first == doctest::Approx(5.0).epsilon(1e-9));
        CHECK(gm->second == doctest::Approx(15.0).epsilon(1e-9));
    }

    TEST_CASE("Discrete bode evaluates frequency response on unit circle") {
        StateSpace sys{
            .A = Matrix{{0.9}},
            .B = Matrix{{0.1}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
            .Ts = 0.01,
        };

        std::vector<double> omega{0.1, 10.0};
        auto                result = analysis::bode(sys, omega);

        REQUIRE(result.points.size() == omega.size());
        CHECK(result.points[0].magnitude_db == doctest::Approx(0.0).epsilon(0.1));

        // Cross-check one point against direct FRF evaluation at z = exp(j*w*Ts)
        const double                w = omega[1];
        const damp::complex<double> z{std::cos(w * sys.Ts), std::sin(w * sys.Ts)};
        const auto                  frf = *eval_frf(sys, z);
        const double                mag_db_ref = 20.0 * std::log10(damp::abs(frf(0, 0)));
        CHECK(result.points[1].magnitude_db == doctest::Approx(mag_db_ref).epsilon(1e-10));
    }
}

TEST_SUITE("Analysis - Loop and Nyquist Utilities") {
    TEST_CASE("Continuous-time loop response returns L, S, T and Nyquist data") {
        // L(s) = 10/(s+1)
        StateSpace loop{
            .A = Matrix{{-1.0}},
            .B = Matrix{{10.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };

        auto omega = analysis::geomspace(0.01, 1000.0, 200);
        auto resp = analysis::loop_response(loop, omega);

        REQUIRE(resp.open_loop.points.size() == omega.size());
        REQUIRE(resp.sensitivity.points.size() == omega.size());
        REQUIRE(resp.complementary_sensitivity.points.size() == omega.size());
        REQUIRE(resp.nyquist.points.size() == omega.size());

        // At low frequency, L ~ 10 -> 20 dB
        CHECK(resp.open_loop.points.front().magnitude_db == doctest::Approx(20.0).epsilon(0.05));

        // For L(0)=10: S(0)=1/11, T(0)=10/11
        CHECK(resp.sensitivity.points.front().magnitude == doctest::Approx(1.0 / 11.0).epsilon(0.02));
        CHECK(resp.complementary_sensitivity.points.front().magnitude == doctest::Approx(10.0 / 11.0).epsilon(0.02));

        auto min_dist = resp.nyquist.min_distance_to_minus_one();
        REQUIRE(min_dist.has_value());
        CHECK(min_dist->first > 0.0);

        auto pm = resp.phase_margin_unwrapped();
        REQUIRE(pm.has_value());
        CHECK(pm->first > 0.0);
    }

    TEST_CASE("Discrete-time nyquist utility matches direct FRF") {
        StateSpace sys{
            .A = Matrix{{0.9}},
            .B = Matrix{{0.1}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
            .Ts = 0.01,
        };

        std::vector<double> omega{10.0};
        auto                nyq = analysis::nyquist(sys, omega);

        REQUIRE(nyq.points.size() == 1);

        const double                w = omega[0];
        const damp::complex<double> z{std::cos(w * sys.Ts), std::sin(w * sys.Ts)};
        const auto                  frf = *eval_frf(sys, z);
        CHECK(nyq.points[0].real == doctest::Approx(frf(0, 0).real()).epsilon(1e-12));
        CHECK(nyq.points[0].imag == doctest::Approx(frf(0, 0).imag()).epsilon(1e-12));
    }
}

TEST_SUITE("Analysis - Loop Summary Convenience") {
    TEST_CASE("loop_metrics condenses common robustness metrics in one call") {
        // L(s) = 10/(s+1)
        StateSpace loop{
            .A = Matrix{{-1.0}},
            .B = Matrix{{10.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };

        const auto omega = analysis::geomspace(0.01, 1000.0, 200);
        const auto summary = analysis::loop_metrics(loop, omega);

        REQUIRE(summary.phase_margin.has_value());
        REQUIRE(summary.bandwidth.has_value());
        REQUIRE(summary.min_nyquist_distance.has_value());

        CHECK(summary.phase_margin->first > 0.0);
        CHECK(summary.bandwidth.value() > 0.0);
        CHECK(summary.min_nyquist_distance->first > 0.0);

        // Some stable loops (for example first-order with no -180 crossing)
        // have undefined gain margin; if present, it must be positive.
        if (summary.gain_margin.has_value()) {
            CHECK(summary.gain_margin->first > 0.0);
        }

        // Sensitivity peak should be finite and not absurdly large for this stable first-order loop.
        CHECK(damp::isfinite(summary.peak_sensitivity_db));
        CHECK(summary.peak_sensitivity_db < 20.0);
    }

    TEST_CASE("summarize_loop_response matches explicit loop_response post-processing") {
        StateSpace loop{
            .A = Matrix{{-2.0}},
            .B = Matrix{{6.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };

        const auto omega = analysis::geomspace(0.05, 800.0, 180);
        const auto resp = analysis::loop_response(loop, omega);
        const auto summary = analysis::summarize_loop_response(resp);

        REQUIRE(summary.phase_margin.has_value());
        REQUIRE(summary.bandwidth.has_value());
        REQUIRE(summary.min_nyquist_distance.has_value());

        CHECK(summary.phase_margin->first == doctest::Approx(resp.phase_margin_unwrapped()->first).epsilon(1e-12));
        CHECK(summary.bandwidth.value() == doctest::Approx(resp.closed_loop_bandwidth().value()).epsilon(1e-12));
        CHECK(summary.min_nyquist_distance->first == doctest::Approx(resp.nyquist.min_distance_to_minus_one()->first).epsilon(1e-12));

        const auto gm_ref = resp.gain_margin_unwrapped();
        CHECK(summary.gain_margin.has_value() == gm_ref.has_value());
        if (summary.gain_margin.has_value() && gm_ref.has_value()) {
            CHECK(summary.gain_margin->first == doctest::Approx(gm_ref->first).epsilon(1e-12));
            CHECK(summary.gain_margin->second == doctest::Approx(gm_ref->second).epsilon(1e-12));
        }
    }

    TEST_CASE("loop utilities accept transfer function directly") {
        // L(s) = 10/(s+1)
        TransferFunction<1, 2, double> loop_tf{
            .num = {10.0},
            .den = {1.0, 1.0},
        };

        const auto omega = analysis::geomspace(0.01, 1000.0, 200);
        const auto resp = analysis::loop_response(loop_tf, omega);
        const auto summary = analysis::loop_metrics(loop_tf, omega);

        REQUIRE(resp.open_loop.points.size() == omega.size());
        REQUIRE(summary.phase_margin.has_value());
        REQUIRE(summary.bandwidth.has_value());
        CHECK(summary.phase_margin->first > 0.0);
        CHECK(summary.bandwidth.value() > 0.0);
    }
}

TEST_SUITE("Analysis - Nichols") {
    TEST_CASE("Nichols from Bode matches phase and magnitude") {
        // G(s) = 1/(s+1)
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };
        const auto omega = analysis::geomspace(0.01, 100.0, 100);
        const auto bd = analysis::bode(sys, omega);
        const auto nc = analysis::nichols(sys, omega);

        REQUIRE(nc.points.size() == bd.points.size());
        for (size_t i = 0; i < nc.points.size(); ++i) {
            CHECK(nc.points[i].omega == doctest::Approx(bd.points[i].omega));
            CHECK(nc.points[i].phase_deg == doctest::Approx(bd.points[i].phase_deg));
            CHECK(nc.points[i].magnitude_db == doctest::Approx(bd.points[i].magnitude_db));
        }

        // DC: |G|=1 → 0 dB, phase → 0°
        CHECK(nc.points.front().magnitude_db == doctest::Approx(0.0).epsilon(0.1));
        CHECK(nc.points.front().phase_deg == doctest::Approx(0.0).epsilon(1.0));
    }

    TEST_CASE("Nichols from BodeResult conversion") {
        TransferFunction<1, 2, double> tf{{1.0}, {1.0, 1.0}};
        const auto                     omega = analysis::geomspace(0.1, 10.0, 20);
        const auto                     bd = analysis::bode(tf, omega);
        const auto                     nc = analysis::nichols(bd);
        REQUIRE(nc.points.size() == bd.points.size());
        CHECK(nc.points[0].magnitude_db == doctest::Approx(bd.points[0].magnitude_db));
    }

    TEST_CASE("Nichols M-circle samples satisfy |G/(1+G)| = M") {
        plotlypp::Figure fig;
        plot::detail::add_nichols_m_circle(fig, 2.0, "M=2");
        const auto& data = fig.json()["data"][0];
        const auto& xs = data["x"];
        const auto& ys = data["y"];
        REQUIRE(xs.size() > 10);
        for (std::size_t i = 0; i < xs.size(); ++i) {
            const double               ph = xs[i].get<double>() * std::numbers::pi / 180.0;
            const double               mag = std::pow(10.0, ys[i].get<double>() / 20.0);
            const std::complex<double> G = std::polar(mag, ph);
            CHECK(std::abs(G / (1.0 + G)) == doctest::Approx(2.0).epsilon(1e-9));
        }
    }
}

TEST_SUITE("Analysis - Sigma") {
    TEST_CASE("SISO sigma matches Bode magnitude") {
        // G(s) = 1/(s+1) → σ₁ = |G|
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };
        const auto omega = analysis::geomspace(0.01, 100.0, 80);
        const auto bd = analysis::bode(sys, omega);
        const auto sg = analysis::sigma(sys, omega);

        REQUIRE(sg.points.size() == bd.points.size());
        for (size_t i = 0; i < sg.points.size(); ++i) {
            CHECK(sg.points[i].sigma[0] == doctest::Approx(bd.points[i].magnitude).epsilon(1e-10));
            CHECK(sg.points[i].sigma_db[0] == doctest::Approx(bd.points[i].magnitude_db).epsilon(1e-8));
        }

        // DC gain 1
        CHECK(sg.points.front().sigma[0] == doctest::Approx(1.0).epsilon(0.01));
        auto peak = sg.peak_sigma_max();
        REQUIRE(peak.has_value());
        CHECK(peak->first == doctest::Approx(1.0).epsilon(0.05));
    }

    TEST_CASE("MIMO diagonal sigma returns both singular values") {
        // Two independent channels: G = diag(1/(s+1), 2/(s+2))
        // At s=0: G = diag(1, 1) → σ = {1, 1}
        // Realized as block-diagonal SS:
        StateSpace sys{
            .A = Matrix{{-1.0, 0.0}, {0.0, -2.0}},
            .B = Matrix{{1.0, 0.0}, {0.0, 2.0}},
            .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
            .D = Matrix{{0.0, 0.0}, {0.0, 0.0}},
        };
        const auto omega = analysis::geomspace(0.001, 0.01, 5); // near DC
        const auto sg = analysis::sigma(sys, omega);

        REQUIRE(sg.points.size() == omega.size());
        // Near DC: G ≈ diag(1, 1) → both singular values ≈ 1
        CHECK(sg.points.front().sigma[0] == doctest::Approx(1.0).epsilon(0.02));
        CHECK(sg.points.front().sigma[1] == doctest::Approx(1.0).epsilon(0.02));
        // Ordered descending
        CHECK(sg.points.front().sigma[0] >= sg.points.front().sigma[1]);
    }

    TEST_CASE("Sigma from transfer function is SISO magnitude") {
        TransferFunction<1, 2, double> tf{{10.0}, {1.0, 10.0}}; // 10/(s+10)
        const auto                     omega = analysis::geomspace(0.1, 1000.0, 50);
        const auto                     sg = analysis::sigma(tf, omega);
        REQUIRE(sg.points.size() == omega.size());
        CHECK(sg.points.front().sigma_db[0] == doctest::Approx(0.0).epsilon(0.1)); // DC = 1
    }

    TEST_CASE("Discrete H-infinity norm includes DC") {
        StateSpace s{
            .A = Matrix{{0.999}},
            .B = Matrix{{0.001}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
            .Ts = 0.01,
        };
        const auto hinf = analysis::norm_hinf(s);
        REQUIRE(hinf.success);
        CHECK(hinf.gain == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(hinf.frequency == 0.0);
    }
}

TEST_SUITE("Analysis - Root Locus") {
    TEST_CASE("rlocus at k=0 recovers open-loop poles") {
        // G(s) = 1/(s+1) → open-loop pole at -1
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };
        const auto gains = analysis::linspace(0.0, 10.0, 21);
        const auto rl = analysis::rlocus(sys, gains);

        REQUIRE_FALSE(rl.gains.empty());
        CHECK(rl.gains.front() == doctest::Approx(0.0));
        REQUIRE(rl.poles.front().size() == 1);
        CHECK(rl.poles.front()[0].real() == doctest::Approx(-1.0).epsilon(1e-9));
        CHECK(rl.poles.front()[0].imag() == doctest::Approx(0.0).epsilon(1e-9));

        REQUIRE(rl.open_loop_poles.size() == 1);
        CHECK(rl.open_loop_poles[0].real() == doctest::Approx(-1.0).epsilon(1e-9));
    }

    TEST_CASE("rlocus first-order closed-loop pole is -(1+k)") {
        // A_cl = -1 - k → pole = -(1+k)
        StateSpace sys{
            .A = Matrix{{-1.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };
        const std::vector<double> gains{0.0, 1.0, 4.0, 9.0};
        const auto                rl = analysis::rlocus(sys, gains);

        REQUIRE(rl.gains.size() == gains.size());
        for (size_t i = 0; i < gains.size(); ++i) {
            REQUIRE(rl.poles[i].size() == 1);
            const double expected = -(1.0 + gains[i]);
            CHECK(rl.poles[i][0].real() == doctest::Approx(expected).epsilon(1e-8));
            CHECK(rl.poles[i][0].imag() == doctest::Approx(0.0).epsilon(1e-8));
        }
    }

    TEST_CASE("rlocus TF path fills open-loop zeros") {
        // G(s) = (s+2)/(s+1)  — zero at -2, pole at -1
        TransferFunction<2, 2, double> tf{{1.0, 2.0}, {1.0, 1.0}};
        const auto                     gains = analysis::linspace(0.0, 5.0, 11);
        const auto                     rl = analysis::rlocus(tf, gains);

        REQUIRE(rl.open_loop_zeros.size() == 1);
        CHECK(rl.open_loop_zeros[0].real() == doctest::Approx(-2.0).epsilon(1e-6));
        REQUIRE(rl.open_loop_poles.size() == 1);
        CHECK(rl.open_loop_poles[0].real() == doctest::Approx(-1.0).epsilon(1e-6));
        // At k=0 closed-loop = open-loop
        REQUIRE_FALSE(rl.poles.empty());
        CHECK(rl.poles.front()[0].real() == doctest::Approx(-1.0).epsilon(1e-6));
    }

    TEST_CASE("rlocus second-order plant stays continuous on gain grid") {
        // G(s) = 1/(s^2 + s + 1)  open-loop poles: complex pair
        TransferFunction<1, 3, double> tf{{1.0}, {1.0, 1.0, 1.0}};
        const auto                     gains = analysis::linspace(0.0, 20.0, 41);
        const auto                     rl = analysis::rlocus(tf, gains);

        REQUIRE(rl.poles.size() == gains.size());
        for (const auto& pk : rl.poles) {
            REQUIRE(pk.size() == 2);
            // Continuous-time plant with positive feedback gain should stay LHP for this plant
            // (unity negative feedback on 1/(s^2+s+1) is stable for all k>0 by Routh)
            CHECK(pk[0].real() < 0.5); // loose bound; mainly shape/continuity
            CHECK(pk[1].real() < 0.5);
        }
        // Branch ordering: consecutive samples should not jump far for this smooth plant
        for (size_t i = 1; i < rl.poles.size(); ++i) {
            for (size_t b = 0; b < 2; ++b) {
                const double d = damp::abs(rl.poles[i][b] - rl.poles[i - 1][b]);
                CHECK(d < 2.0); // nearest-neighbor matching keeps steps modest
            }
        }
    }
}

TEST_SUITE("Analysis - Contour pole skip (optional FRF)") {
    TEST_CASE("bode/nyquist/sigma omit jω-axis poles without Inf/NaN") {
        // Pure integrator G(s)=1/s — pole at s=0. Evaluating at ω=0 is singular.
        StateSpace sys{
            .A = Matrix{{0.0}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .D = Matrix{{0.0}},
        };
        std::vector<double> omega{0.0, 1.0, 10.0};

        const auto bd = analysis::bode(sys, omega);
        const auto nq = analysis::nyquist(sys, omega);
        const auto sg = analysis::sigma(sys, omega);

        // ω=0 omitted; remaining two samples present
        REQUIRE(bd.points.size() == 2);
        REQUIRE(nq.points.size() == 2);
        REQUIRE(sg.points.size() == 2);
        CHECK(bd.points[0].omega == doctest::Approx(1.0));
        CHECK(bd.points[1].omega == doctest::Approx(10.0));
        for (const auto& pt : bd.points) {
            CHECK(damp::isfinite(pt.magnitude));
            CHECK(damp::isfinite(pt.magnitude_db));
            CHECK(damp::isfinite(pt.phase_deg));
        }
    }

    TEST_CASE("TF poly bode skips den(jω)≈0 poles") {
        // G(s)=1/s → den = {1, 0}; pole at ω=0
        damp::array<double, 1> num{1.0};
        damp::array<double, 2> den{1.0, 0.0};
        std::vector<double>    omega{0.0, 2.0};

        const auto bd = analysis::bode(num, den, omega);
        REQUIRE(bd.points.size() == 1);
        CHECK(bd.points[0].omega == doctest::Approx(2.0));
        CHECK(damp::isfinite(bd.points[0].magnitude_db));
    }

    TEST_CASE("bad TF realization yields empty FRF/rlocus packages") {
        // Zero leading den coefficient → to_state_space() nullopt
        TransferFunction<1, 2, double> bad{{1.0}, {0.0, 1.0}};
        const auto                     omega = analysis::geomspace(0.1, 10.0, 5);
        const auto                     gains = analysis::linspace(0.0, 1.0, 3);

        CHECK(analysis::nyquist(bad, omega).points.empty());
        CHECK(analysis::sigma(bad, omega).points.empty());
        CHECK(analysis::loop_response(bad, omega).open_loop.points.empty());
        CHECK(analysis::rlocus(bad, gains).gains.empty());
        CHECK(analysis::rlocus(bad, gains).poles.empty());
    }
}

TEST_SUITE("Analysis - Margins over several crossings") {
    TEST_CASE("phase margin is the smallest over every 0 dB crossing") {
        // L = 100/(s(s+1)(s² + 0.04s + 100)): the resonance at 10 rad/s pokes above 0 dB after
        // the first crossover. python-control: PM = 51.68°, −17.62°, −150.27°; min −17.62° at 9.95.
        const TransferFunction<1, 5, double> L{{100.0}, {1.0, 1.04, 100.04, 100.0, 0.0}};
        const auto                           pm = analysis::bode(L, analysis::geomspace(0.01, 100.0, 20000)).phase_margin();
        REQUIRE(pm.has_value());
        CHECK(pm->first == doctest::Approx(-17.62).epsilon(0.01));
        CHECK(pm->second == doctest::Approx(9.95).epsilon(0.005));
    }

    TEST_CASE("gain margin is the smallest |GM_dB| over every phase crossing") {
        // Conditionally stable L = 30(s+1)²/(s³(s/20+1)²). python-control: GM = −33.65 dB at
        // 1.12 rad/s and +0.58 dB at 17.88 rad/s; the critical one is 0.58 dB.
        const TransferFunction<3, 6, double> L{{12000.0, 24000.0, 12000.0}, {1.0, 40.0, 400.0, 0.0, 0.0, 0.0}};
        const auto                           gm = analysis::bode(L, analysis::geomspace(0.1, 1000.0, 20000)).gain_margin();
        REQUIRE(gm.has_value());
        CHECK(gm->first == doctest::Approx(0.58).epsilon(0.02));
        CHECK(gm->second == doctest::Approx(17.88).epsilon(0.005));
    }

    TEST_CASE("a zero divisor on the grid is skipped, not reported as −300 dB") {
        const std::vector<double> omega{0.0, 0.1, 1.0};
        // Y = s/(s+1): Y(0) = 0, so Z = 1/Y is not finite at ω = 0.
        const StateSpace Y{.A = {{-1.0}}, .B = {{1.0}}, .C = {{-1.0}}, .D = {{1.0}}};
        const auto       Z = analysis::impedance_from_admittance(Y, omega);
        REQUIRE(Z.points.size() == 2);
        CHECK(Z.points[0].omega == doctest::Approx(0.1));
        // L = −1/(s+1): 1 + L = 0 at ω = 0, a closed-loop pole on the grid.
        const StateSpace L{.A = {{-1.0}}, .B = {{1.0}}, .C = {{-1.0}}};
        const auto       lr = analysis::loop_response(L, omega);
        REQUIRE(lr.sensitivity.points.size() == 2);
        CHECK(lr.open_loop.points.size() == 2);
        CHECK(lr.sensitivity.points[0].omega == doctest::Approx(0.1));
        // Z_L = 0 at a sample: T_m = Z_s/Z_L is dropped there.
        analysis::ImpedanceResult<double> zs;
        analysis::ImpedanceResult<double> zl;
        zs.points.push_back({1.0, {1.0, 0.0}, 1.0, 0.0, 0.0});
        zs.points.push_back({2.0, {1.0, 0.0}, 1.0, 0.0, 0.0});
        zl.points.push_back({1.0, {0.0, 0.0}, 0.0, -300.0, 0.0});
        zl.points.push_back({2.0, {4.0, 0.0}, 4.0, 12.0, 0.0});
        const auto mb = analysis::middlebrook(zs, zl);
        REQUIRE(mb.minor_loop_gain.points.size() == 1);
        CHECK(mb.minor_loop_gain.points[0].omega == doctest::Approx(2.0));
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <numbers>

#include "damp/design/status.hpp"
#include "damp/identification/rls.hpp"
#include "damp/identification/state_variable_filter.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::design::state_variable_filter;

namespace {
constexpr double pi = std::numbers::pi_v<double>;

/** @brief A command of ±1, from the seed's next value. */
double coin(std::uint32_t& seed) {
    seed = (seed * 1103515245u) + 12345u;
    return ((seed >> 16) & 1u) != 0u ? 1.0 : -1.0;
}

/** @brief Batch least squares on y = φᵀθ, in double, so a test reads the filter's bias and no estimator's. */
template<size_t NP>
struct Fit {
    Matrix<NP, NP> gram{};
    ColVec<NP>     moment{};

    void add(const ColVec<NP>& phi, double y) {
        gram += phi * phi.transpose();
        moment += phi * y;
    }
    [[nodiscard]] ColVec<NP> solve() const { return ColVec<NP>(*mat::solve(gram, moment)); }
};

/** @brief Whether every coefficient of two designs agrees to a few ulps of itself, not of the largest one. */
template<typename T>
constexpr bool same_coefficients(const design::StateVariableFilterResult<T>& a, const design::StateVariableFilterResult<T>& b) {
    bool same = a.success && b.success;
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            same = same && test::within_ulps(a.Ad(i, j), b.Ad(i, j), 4);
        }
        same = same && test::within_ulps(a.Bd[i], b.Bd[i], 4) && test::within_ulps(a.B_ramp[i], b.B_ramp[i], 4);
    }
    return same;
}
} // namespace

TEST_SUITE("StateVariableFilter") {
    TEST_CASE("design succeeds and rejects nonsense") {
        static_assert(state_variable_filter({.cutoff = 20.0}, 1e-3).success);
        CHECK(state_variable_filter({.cutoff = 0.0}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(state_variable_filter({.cutoff = 10.0}, 0.0).status == design::DesignStatus::invalid_sample_time);
        CHECK_FALSE(StateVariableFilter<2, float>{}.valid());
    }

    TEST_CASE("its derivatives are the filtered derivatives, with no differencing") {
        // Filter sin(ωt) and, separately, its true derivative ω·cos(ωt): the first filter's
        // derivative outputs must match the second filter's value outputs.
        constexpr double               Ts = 1e-4;
        constexpr auto                 svf = state_variable_filter({.cutoff = 50.0}, Ts);
        StateVariableFilter<2, double> f{svf};
        const double                   w = 2.0 * pi * 3.0;
        double                         worst_d = 0.0;
        double                         worst_dd = 0.0;
        for (int k = 0; k < 20000; ++k) {
            const double t = k * Ts;
            f.step(ColVec<2, double>{std::sin(w * t), w * std::cos(w * t)});
            if (t > 0.5) {
                worst_d = std::max(worst_d, std::abs(f[0].dx - f[1].x));
                worst_dd = std::max(worst_dd, std::abs(f[0].ddx - f[1].dx));
            }
        }
        CHECK(worst_d < 0.01 * w);      // derivative amplitude is w
        CHECK(worst_dd < 0.01 * w * w); // second derivative amplitude is w²
    }

    TEST_CASE("identifies a belt's stiffness and damping from quantized encoder counts") {
        // F = k δ + c δ̇, with δ read through 4.8 nm encoder counts and F with a little noise.
        // The regression runs in µm so the RLS prior (p₀ = 10⁶) does not outweigh the data.
        constexpr double               k_true = 2.0e4; // [N/m]
        constexpr double               c_true = 15.0;  // [N·s/m]
        constexpr double               um = 1e6;       // [µm/m]
        constexpr double               Ts = 1e-3;
        constexpr double               count = 4.8e-9; // [m]
        constexpr auto                 svf = state_variable_filter({.cutoff = 30.0}, Ts);
        StateVariableFilter<2, double> f{svf};
        RLS<2, double>                 rls{design::rls<2>({.p0 = 1.0e6}, Ts)};
        std::uint32_t                  seed = 7u;
        for (int k = 0; k < 20000; ++k) {
            const double t = k * Ts;
            // Stretch from a few overlapping moves: 1–10 µm, 1–9 Hz.
            const double delta = (5e-6 * std::sin(2.0 * pi * 1.3 * t)) + (3e-6 * std::sin(2.0 * pi * 4.1 * t)) + (1e-6 * std::sin(2.0 * pi * 8.7 * t));
            const double ddelta = (5e-6 * 2.0 * pi * 1.3 * std::cos(2.0 * pi * 1.3 * t)) + (3e-6 * 2.0 * pi * 4.1 * std::cos(2.0 * pi * 4.1 * t))
                                + (1e-6 * 2.0 * pi * 8.7 * std::cos(2.0 * pi * 8.7 * t));
            seed = (seed * 1664525u) + 1013904223u;
            const double noise = 0.005 * ((static_cast<double>(seed >> 8) / 8388608.0) - 1.0); // ±5 mN
            const double force = (k_true * delta) + (c_true * ddelta) + noise;
            const double delta_counts = std::round(delta / count) * count;
            f.step(ColVec<2, double>{delta_counts * um, force});
            if (k > 200) { // past the filter's start-up transient
                rls.update(ColVec<2, double>{f[0].x, f[0].dx}, f[1].x);
            }
        }
        CHECK(rls.state().theta[0] * um == doctest::Approx(k_true).epsilon(0.01)); // [N/µm] → [N/m]
        CHECK(rls.state().theta[1] * um == doctest::Approx(c_true).epsilon(0.05));
    }

    TEST_CASE("identifies a mass and its damping from position counts alone (uses the second derivative)") {
        // F = m ẍ + b ẋ; position read through 50 nm counts, float like a target. In mm the
        // regressors are ~10²–10⁵ and the parameters ~10⁻³, so a prior p₀ = 1 is both loose enough
        // for the data and small enough that φᵀPφ stays inside float's range.
        constexpr double              m_true = 0.35; // [kg]
        constexpr double              b_true = 1.5;  // [N·s/m]
        constexpr double              Ts = 1e-3;
        constexpr double              count = 50e-9; // [m]
        constexpr double              mm = 1e3;
        StateVariableFilter<2, float> f{state_variable_filter({.cutoff = 30.0}, Ts)};
        RLS<2, float>                 rls{design::rls<2>({.p0 = 1.0}, Ts)};
        for (int k = 0; k < 20000; ++k) {
            const double t = k * Ts;
            const double w1 = 2.0 * pi * 2.0;
            const double w2 = 2.0 * pi * 7.0;
            const double x = (2e-3 * std::sin(w1 * t)) + (2e-4 * std::sin(w2 * t));
            const double v = (2e-3 * w1 * std::cos(w1 * t)) + (2e-4 * w2 * std::cos(w2 * t));
            const double a = -(2e-3 * w1 * w1 * std::sin(w1 * t)) - (2e-4 * w2 * w2 * std::sin(w2 * t));
            const double force = (m_true * a) + (b_true * v);
            const double x_counts = std::round(x / count) * count;
            f.step(ColVec<2, float>{static_cast<float>(x_counts * mm), static_cast<float>(force)});
            if (k > 200) {
                rls.update(ColVec<2, float>{f[0].ddx, f[0].dx}, f[1].x);
            }
        }
        CHECK(static_cast<double>(rls.state().theta[0]) * mm == doctest::Approx(m_true).epsilon(0.02));
        CHECK(static_cast<double>(rls.state().theta[1]) * mm == doctest::Approx(b_true).epsilon(0.1));
    }

    TEST_CASE("its corner is in Hz, the triple pole: 9 dB down there, and its design holds Ts (#494)") {
        constexpr double Ts = 1e-5;
        const auto       res = state_variable_filter({.cutoff = 50.0}, Ts);
        REQUIRE(res.success);
        CHECK(res.Ts == Ts);
        CHECK(res.to_state_space().Ts == Ts);
        CHECK(res.Ad(0, 0) == doctest::Approx(1.0));
        StateVariableFilter<1, double> f{res};
        double                         peak = 0.0;
        for (int k = 0; k < 20000; ++k) {
            f.step(ColVec{std::sin(2.0 * pi * 50.0 * k * Ts)});
            peak = (k > 10000) ? std::max(peak, std::abs(f[0].x)) : peak;
        }
        CHECK(peak == doctest::Approx(std::pow(0.5, 1.5)).epsilon(1e-3));
    }

    TEST_CASE("set_gains(res) installs another design with the states kept, and starts a filter that had none (#494)") {
        StateVariableFilter<1, float> f{};
        CHECK_FALSE(f.gains().success);
        CHECK_FALSE(f.set_gains(state_variable_filter({.cutoff = -1.0}, 1e-3)));
        CHECK_FALSE(f.valid());
        REQUIRE(f.set_gains(state_variable_filter({.cutoff = 20.0}, 1e-3)));
        CHECK(f.valid());
        CHECK(f.sample_time() == 1e-3f);
        for (int k = 0; k < 10; ++k) {
            f.step(ColVec{1.0f});
        }
        const float x = f[0].x;
        REQUIRE(f.set_gains(state_variable_filter({.cutoff = 40.0}, 1e-3)));
        CHECK(f[0].x == x);
        CHECK(f.gains().gains.cutoff == 40.0f);
    }

    TEST_CASE_TEMPLATE("a held command and a measured output give the plant's parameters without bias", T, float, double) {
        // The loop of a digital controller: y is read, then u is sent and held until the next tick. With y taken as
        // held too, the pole came out 2.3%, 2.9%, 3.5%, and 7.6% low at these corners.
        constexpr double Ts = 1e-3;
        constexpr double a = 20.0; // ẏ = −a·y + b·u
        constexpr double b = 30.0;
        const double     ad = std::exp(-a * Ts);
        for (const double corner : {20.0, 60.0, 150.0, 300.0}) {
            CAPTURE(corner);
            StateVariableFilter<2, T> f{state_variable_filter({.cutoff = corner}, Ts)};
            Fit<2>                    fit{};
            std::uint32_t             seed = 1u;
            double                    y = 0.0;
            double                    u = 0.0;
            for (int k = 0; k < 40000; ++k) {
                u = (k % 37 == 0) ? coin(seed) : u;
                f.step({static_cast<T>(y)}, {static_cast<T>(u)});
                if (k > 1000) {
                    fit.add({-static_cast<double>(f[0].x), static_cast<double>(f[1].x)}, static_cast<double>(f[0].dx));
                }
                y = (ad * y) + (b / a * (1.0 - ad) * u);
            }
            const auto theta = fit.solve();
            CHECK(theta[0] == doctest::Approx(a).epsilon(1e-3));
            CHECK(theta[1] == doctest::Approx(b).epsilon(1e-3));
        }
    }

    TEST_CASE_TEMPLATE("a second-order plant's three parameters come out without bias, by the second derivative", T, float, double) {
        // ÿ = −a₀·y − a₁·ẏ + b·u at ωn = 60 rad/s, ζ = 0.3. With y taken as held, a₁ came out 5.6% high at 60 Hz.
        constexpr double Ts = 1e-3;
        constexpr double a0 = 3600.0;
        constexpr double a1 = 36.0;
        const auto       plant = discretize(StateSpace{.A = Matrix{{0.0, 1.0}, {-a0, -a1}}, .B = Matrix{{0.0}, {a0}}, .C = Matrix{{1.0, 0.0}}}, Ts);
        REQUIRE(plant);
        for (const double corner : {20.0, 60.0}) {
            CAPTURE(corner);
            StateVariableFilter<2, T> f{state_variable_filter({.cutoff = corner}, Ts)};
            Fit<3>                    fit{};
            std::uint32_t             seed = 1u;
            ColVec<2>                 x{};
            double                    u = 0.0;
            for (int k = 0; k < 40000; ++k) {
                u = (k % 37 == 0) ? coin(seed) : u;
                f.step({static_cast<T>(x[0])}, {static_cast<T>(u)});
                if (k > 1000) { // in units of a₀, a₁, and b, so the normal equations are well scaled
                    fit.add({-a0 * static_cast<double>(f[0].x), -a1 * static_cast<double>(f[0].dx), a0 * static_cast<double>(f[1].x)}, static_cast<double>(f[0].ddx));
                }
                x = (plant->A * x) + (plant->B * ColVec{u});
            }
            const auto theta = fit.solve();
            CHECK(theta[0] == doctest::Approx(1.0).epsilon(2e-3));
            CHECK(theta[1] == doctest::Approx(1.0).epsilon(2e-3));
            CHECK(theta[2] == doctest::Approx(1.0).epsilon(2e-3));
        }
    }

    TEST_CASE_TEMPLATE("the documented loop, a held command and its plant's output into RLS, finds a and b", T, float, double) {
        constexpr double          Ts = 1e-3;
        constexpr double          a = 20.0;
        StateVariableFilter<2, T> f{state_variable_filter({.cutoff = 60.0}, Ts)};
        RLS<2, T>                 rls{damp::as<T>(design::rls<2>({.p0 = 1.0e4}, Ts))};
        std::uint32_t             seed = 1u;
        double                    y = 0.0;
        double                    u = 0.0;
        for (int k = 0; k < 40000; ++k) {
            u = (k % 37 == 0) ? coin(seed) : u;
            f.step({static_cast<T>(y)}, {static_cast<T>(u)});
            if (k > 200) {
                rls.update(ColVec{-f[0].x, f[1].x}, f[0].dx);
            }
            y = (std::exp(-a * Ts) * y) + ((1.0 - std::exp(-a * Ts)) * u);
        }
        CHECK(static_cast<double>(rls.state().theta[0]) == doctest::Approx(a).epsilon(2e-3));
        CHECK(static_cast<double>(rls.state().theta[1]) == doctest::Approx(a).epsilon(2e-3));
    }

    TEST_CASE("measured signals alone keep the parameters, with the corner near the sample rate too") {
        // F = k·δ + c·δ̇, every signal measured. Taken as held, they were in step but let their steps through:
        // c came out 3.6% high with the corner at 0.3 of the sample rate.
        constexpr double Ts = 1e-3;
        constexpr double k_true = 2.0;
        constexpr double c_true = 0.0015;
        for (const double corner : {20.0, 60.0, 300.0}) {
            CAPTURE(corner);
            StateVariableFilter<2, double> f{state_variable_filter({.cutoff = corner}, Ts)};
            Fit<2>                         fit{};
            for (int k = 0; k < 20000; ++k) {
                double delta = 0.0;
                double ddelta = 0.0;
                for (const double hz : {1.3, 8.7, 41.0, 97.0}) {
                    delta += std::sin(2.0 * pi * hz * k * Ts) / hz;
                    ddelta += 2.0 * pi * std::cos(2.0 * pi * hz * k * Ts);
                }
                f.step({delta, (k_true * delta) + (c_true * ddelta)});
                if (k > 1000) {
                    fit.add({f[0].x, f[0].dx}, f[1].x);
                }
            }
            const auto theta = fit.solve();
            CHECK(theta[0] == doctest::Approx(k_true).epsilon(1e-4));
            CHECK(theta[1] == doctest::Approx(c_true).epsilon(1e-3));
        }
    }

    TEST_CASE("each signal is F(s)'s own response at the sample's instant: a held one's to a step, a measured one's to a ramp") {
        constexpr double               Ts = 1e-3;
        constexpr double               w = 2.0 * pi * 50.0;
        StateVariableFilter<2, double> f{state_variable_filter({.cutoff = 50.0}, Ts)};
        for (int k = 0; k < 100; ++k) {
            const double t = k * Ts;
            const double wt = w * t;
            const double e = std::exp(-wt);
            f.step({t}, {1.0}); // the command steps to 1 at t = 0
            CHECK(f[1].x == doctest::Approx(1.0 - (e * (1.0 + wt + (wt * wt / 2.0)))).epsilon(1e-9));
            CHECK(f[1].dx == doctest::Approx(w * e * wt * wt / 2.0).epsilon(1e-9));
            CHECK(f[0].dx == doctest::Approx(f[1].x).epsilon(1e-9)); // the ramp's derivative is the step
            CHECK(f[0].x == doctest::Approx(t - (3.0 / w) + (e * ((3.0 / w) + (2.0 * t) + (w * t * t / 2.0)))).epsilon(1e-9));
        }
    }

    TEST_CASE("a design computed in float holds every coefficient to a few ulps, with the corner far below the sample rate too (#579)") {
        // ω·Ts = 0.0126: Bd[0], about (ω·Ts)³/6, came out 18% off
        static_assert(same_coefficients(state_variable_filter({.cutoff = 2.0f}, 1e-3f), state_variable_filter({.cutoff = 2.0}, double{1e-3f}).as<float>()));

        for (const float Ts : {5e-5f, 1e-3f, 0.02f}) {
            for (double angle = 1e-4; angle < 0.5; angle *= 1.07) { // ω·Ts
                CAPTURE(Ts);
                CAPTURE(angle);
                const auto corner = static_cast<float>(angle / (2.0 * pi * double{Ts}));
                const auto wide = state_variable_filter({.cutoff = double{corner}}, double{Ts});
                CHECK(same_coefficients(state_variable_filter({.cutoff = corner}, Ts), wide.as<float>()));

                // The double design against F(s)'s step and ramp responses, as series whose terms are all positive.
                const double wt = 2.0 * pi * double{corner} * double{Ts};
                double       term = wt * wt / 2.0; // (ω·Ts)ᵏ/k!
                double       step = 0.0;
                double       ramp = 0.0;
                for (int k = 3; k < 20; ++k) {
                    term *= wt / k;
                    step += term;
                    ramp += (k - 3) * term;
                }
                CHECK(test::within_ulps(wide.Bd[0], std::exp(-wt) * step, 8));
                CHECK(test::within_ulps(wide.B_ramp[0], std::exp(-wt) * ramp / wt, 8));
            }
        }
    }

    TEST_CASE("held commands: a ColVec or braces, refused whole on a NaN, and at rest after reset(u0)") {
        const auto                    res = state_variable_filter({.cutoff = 50.0}, 1e-3);
        StateVariableFilter<3, float> f{res};
        StateVariableFilter<3, float> g{res};
        for (int k = 0; k < 20; ++k) {
            const auto y = static_cast<float>(k);
            f.step({y}, {1.0f, -y});
            g.step(ColVec{y}, ColVec{1.0f, -y});
            CHECK(f[0].x == doctest::Approx(g[0].x).epsilon(1e-5));
            CHECK(f[2].ddx == doctest::Approx(g[2].ddx).epsilon(1e-5));
        }
        volatile std::uint32_t nan_bits = 0x7FC00000u;
        const auto             before = f[0].x;
        f.step({1.0f, 2.0f}, {std::bit_cast<float>(std::uint32_t{nan_bits})});
        CHECK(f.last_status() == UpdateStatus::refused);
        CHECK(f[0].x == before);

        StateVariableFilter<2, double> rest{res};
        REQUIRE(rest.reset({3.0, 5.0}));
        rest.step({3.0}, {5.0});
        CHECK(rest[0].x == doctest::Approx(3.0));
        CHECK(rest[1].x == doctest::Approx(5.0));
        CHECK(std::abs(rest[1].dx) < 1e-9);
    }

    TEST_CASE("StateVariableFilter ticks in a constant expression, with every signal sampled and with one held") {
        static_assert([] {
            StateVariableFilter<2, double> filter{state_variable_filter({.cutoff = 50.0}, 1e-3)};
            for (int k = 0; k < 100; ++k) {
                static_cast<void>(filter.step(ColVec<2, double>{1e-3 * k, 1.0}));
            }
            const bool sampled = damp::abs(filter[0].dx - 1.0) < 1e-6 && damp::abs(filter[1].x - 1.0) < 1e-6;
            static_cast<void>(filter.step(ColVec<1, double>{0.1}, ColVec<1, double>{1.0}));
            static_cast<void>(filter.step(ColVec<1, double>{0.101}, {1.0}));
            return sampled && damp::abs(filter[1].x - 1.0) < 1e-6;
        }());
    }
}

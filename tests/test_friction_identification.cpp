// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/friction_identification.hpp"
#include "damp/systems/friction.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

// A linear-guide carriage: 0.5 N sliding, 0.8 N breakaway below ~10 mm/s, 2 N·s/m viscous.
constexpr FrictionParams<double> guide{.Fc = 0.5, .Fs = 0.8, .vs = 0.01, .Fv = 2.0};

// Deterministic pseudo-noise, uniform in [-amp, amp].
struct Noise {
    std::uint32_t s{12345}; ///< seed
    double        operator()(double amp) {
        s = (s * 1664525U) + 1013904223U;
        return ((static_cast<double>(s >> 8) / static_cast<double>(1U << 24)) - 0.5) * 2.0 * amp;
    }
};

constexpr std::size_t per_side = 16;
constexpr std::size_t N = 2 * per_side;

/// Steady-velocity test: speeds log-spaced from v_lo to v_hi in both directions.
struct Experiment {
    damp::array<double, N> v{};
    damp::array<double, N> F{};

    Experiment(
        const FrictionParams<double>& p, double v_lo, double v_hi, double noise_amp, double offset = 0.0,
        std::uint32_t seed = 12345
    ) {
        Noise noise{seed};
        for (std::size_t i = 0; i < per_side; ++i) {
            const double speed = v_lo * std::pow(v_hi / v_lo, static_cast<double>(i) / static_cast<double>(per_side - 1));
            for (const std::size_t j : {2 * i, (2 * i) + 1}) {
                v[j] = (j % 2 == 0) ? speed : -speed;
                F[j] = stribeck_force(p, v[j]) + offset + noise(noise_amp);
            }
        }
    }
};

/// Relative error of a fitted parameter.
double rel(double fitted, double truth) {
    return (fitted / truth) - 1.0;
}

/// Scatter of a fit over many noise seeds: mean (bias), RMS and worst relative error.
struct Scatter {
    double sum{}, sum2{}, worst{};
    int    n{};
    void   add(double e) {
        sum += e;
        sum2 += e * e;
        worst = std::max(worst, std::abs(e));
        ++n;
    }
    [[nodiscard]] double mean() const { return sum / n; }
    [[nodiscard]] double rms() const { return std::sqrt(sum2 / n); }
};

constexpr int seeds = 200;

/// The i-th of `seeds` well-spread noise seeds.
constexpr std::uint32_t seed_of(int i) {
    return 12345U + (static_cast<std::uint32_t>(i) * 2654435761U);
}

} // namespace

TEST_SUITE("Friction identification") {

    // Accuracy of this experiment (16 speeds per direction, ±10 mN uniform noise), measured over
    // 1000 noise seeds: relative 1σ of Fc 0.5 %, Fs 0.3 %, vs 1.6 %, Fv 1.3 %, no bias; worst Fv
    // 4.0 %. Single-seed tolerances below sit at ≥ 5σ, so they hold for any seed.
    TEST_CASE("recovers Fc, Fs, vs and Fv from noisy steady-velocity data") {
        const Experiment e{guide, 1e-3, 0.2, 0.01}; // ±10 mN of noise on a 0.5 N level
        const auto       fit = design::fit_friction(e.v, e.F);
        REQUIRE(fit.success);
        CHECK(fit.params.Fc == doctest::Approx(guide.Fc).epsilon(0.03));
        CHECK(fit.params.Fs == doctest::Approx(guide.Fs).epsilon(0.03));
        CHECK(fit.params.vs == doctest::Approx(guide.vs).epsilon(0.10));
        CHECK(fit.params.Fv == doctest::Approx(guide.Fv).epsilon(0.065));
        CHECK(std::abs(fit.offset) < 0.01);
        CHECK(fit.rms_residual < 0.01);  // the noise is all that is left (uniform ±0.01: RMS 0.0058)
        CHECK(fit.params.sigma0 == 0.0); // presliding is not seen at steady speed
    }

    TEST_CASE("over many noise seeds the fit is unbiased, with the scatter the noise implies") {
        Scatter Fc, Fs, vs, Fv;
        for (int i = 0; i < seeds; ++i) {
            const Experiment e{guide, 1e-3, 0.2, 0.01, 0.0, seed_of(i)};
            const auto       fit = design::fit_friction(e.v, e.F);
            REQUIRE(fit.success);
            Fc.add(rel(fit.params.Fc, guide.Fc));
            Fs.add(rel(fit.params.Fs, guide.Fs));
            vs.add(rel(fit.params.vs, guide.vs));
            Fv.add(rel(fit.params.Fv, guide.Fv));
        }
        CAPTURE(Fv.rms());
        CAPTURE(Fv.worst);
        // Bias: well inside the standard error of the mean over 200 seeds (σ/√200 ≈ 0.1 % for Fv).
        CHECK(std::abs(Fc.mean()) < 0.002);
        CHECK(std::abs(Fs.mean()) < 0.002);
        CHECK(std::abs(vs.mean()) < 0.005);
        CHECK(std::abs(Fv.mean()) < 0.004);
        // Scatter (1000-seed RMS: 0.5 %, 0.3 %, 1.6 %, 1.3 %) and the worst seed.
        CHECK(Fc.rms() < 0.008);
        CHECK(Fs.rms() < 0.004);
        CHECK(vs.rms() < 0.025);
        CHECK(Fv.rms() < 0.02);
        CHECK(Fv.worst < 0.065);
    }

    TEST_CASE("noise-free data are fitted exactly") {
        const Experiment e{guide, 1e-3, 0.2, 0.0};
        const auto       fit = design::fit_friction(e.v, e.F);
        REQUIRE(fit.success);
        CHECK(fit.params.Fc == doctest::Approx(guide.Fc).epsilon(1e-6));
        CHECK(fit.params.Fs == doctest::Approx(guide.Fs).epsilon(1e-6));
        CHECK(fit.params.vs == doctest::Approx(guide.vs).epsilon(1e-5));
        CHECK(fit.params.Fv == doctest::Approx(guide.Fv).epsilon(1e-6));
        CHECK(fit.rms_residual < 1e-6);
    }

    TEST_CASE("a direction-independent force (gravity, sensor offset) is separated out") {
        const Experiment e{guide, 1e-3, 0.2, 0.01, /*offset=*/0.3};
        const auto       fit = design::fit_friction(e.v, e.F);
        REQUIRE(fit.success);
        CHECK(fit.offset == doctest::Approx(0.3).epsilon(0.03));
        CHECK(fit.params.Fc == doctest::Approx(guide.Fc).epsilon(0.03));
        CHECK(fit.params.Fs == doctest::Approx(guide.Fs).epsilon(0.03));
        CHECK(fit.params.Fv == doctest::Approx(guide.Fv).epsilon(0.065)); // 1σ 1.3 %, as above
    }

    // The dip is kept only when it earns its two parameters by the Bayesian information
    // criterion. On data without one, noise alone passes that test with probability
    // P(χ²₂ > 2 ln n) = 1/n (3 % for n = 32; 4.4 % measured over 1000 seeds), so the claim is
    // statistical: checked over many seeds, not on one. Such a draw reports a dip, or fails when its
    // vs lands above half the fastest speed (a dip there would leave Fc and Fv unidentified).
    TEST_CASE("no Stribeck dip in the data: Fs stays at Fc") {
        constexpr FrictionParams<double> plain{.Fc = 0.5, .Fs = 0.5, .vs = 0.01, .Fv = 2.0};
        Scatter                          Fc, Fv;
        int                              dips = 0;
        for (int i = 0; i < seeds; ++i) {
            const Experiment e{plain, 1e-3, 0.2, 0.01, 0.0, seed_of(i)};
            const auto       fit = design::fit_friction(e.v, e.F);
            if (!fit.success || fit.params.Fs != fit.params.Fc) {
                ++dips; // what a dip could explain here is noise
                continue;
            }
            Fc.add(rel(fit.params.Fc, 0.5));
            Fv.add(rel(fit.params.Fv, 2.0));
        }
        CAPTURE(dips);
        CHECK(dips < seeds / 10);
        CHECK(Fc.worst < 0.03);  // 1000 seeds: 1σ 0.3 %, worst 1.1 %
        CHECK(Fv.worst < 0.065); // 1000 seeds: 1σ 0.9 %, worst 3.4 %
    }

    TEST_CASE("a dip below the slowest measurement is not invented: Fs = Fc") {
        // Every speed is ≥ 5·vs: the dip is invisible, so no Stribeck term is reported (but for
        // the same 1/n of noise draws as above).
        Scatter Fc, Fv;
        int     dips = 0;
        for (int i = 0; i < seeds; ++i) {
            const Experiment e{guide, 0.05, 0.5, 0.01, 0.0, seed_of(i)};
            const auto       fit = design::fit_friction(e.v, e.F);
            if (!fit.success || fit.params.Fs != fit.params.Fc) {
                ++dips;
                continue;
            }
            Fc.add(rel(fit.params.Fc, guide.Fc));
            Fv.add(rel(fit.params.Fv, guide.Fv));
        }
        CAPTURE(dips);
        CHECK(dips < seeds / 10);
        CHECK(Fc.worst < 0.03); // 1000 seeds: 1σ 0.4 %, worst 1.6 %
        CHECK(Fv.worst < 0.03); // 1000 seeds: 1σ 0.4 %, worst 1.3 %
    }

    TEST_CASE("float data") {
        const Experiment      e{guide, 1e-3, 0.2, 0.01};
        damp::array<float, N> v{};
        damp::array<float, N> F{};
        for (std::size_t i = 0; i < N; ++i) {
            v[i] = static_cast<float>(e.v[i]);
            F[i] = static_cast<float>(e.F[i]);
        }
        const auto fit = design::fit_friction(v, F);
        REQUIRE(fit.success);
        CHECK(fit.params.Fc == doctest::Approx(0.5F).epsilon(0.05));
        CHECK(fit.params.Fs == doctest::Approx(0.8F).epsilon(0.05));
        CHECK(fit.params.Fv == doctest::Approx(2.0F).epsilon(0.05));
        CHECK(design::fit_friction(e.v, e.F).as<float>().params.Fc == doctest::Approx(fit.params.Fc).epsilon(0.01));
    }

    TEST_CASE("a dip that runs past the fastest measurement is refused") {
        // Speeds 1–8 mm/s never leave the Stribeck region (vs = 10 mm/s): Fc and Fv are extrapolations.
        const Experiment clean{guide, 1e-3, 8e-3, 0.0};
        CHECK(design::fit_friction(clean.v, clean.F).status == design::DesignStatus::singular);
        const Experiment noisy{guide, 1e-3, 8e-3, 0.01};
        CHECK_FALSE(design::fit_friction(noisy.v, noisy.F).success);
    }

    TEST_CASE("float data with a large offset keep the double accuracy") {
        // SSR = yᵀy − θᵀb cancelled in float when the offset dominated yᵀy (worst vs error 28 % at 30 N).
        Scatter vs_f;
        for (int i = 0; i < 100; ++i) {
            const Experiment      e{guide, 1e-3, 0.2, 0.01, /*offset=*/30.0, seed_of(i)};
            damp::array<float, N> v{};
            damp::array<float, N> F{};
            for (std::size_t j = 0; j < N; ++j) {
                v[j] = static_cast<float>(e.v[j]);
                F[j] = static_cast<float>(e.F[j]);
            }
            const auto fit = design::fit_friction(v, F);
            REQUIRE(fit.success);
            CHECK(fit.offset == doctest::Approx(30.0F).epsilon(1e-3));
            vs_f.add(rel(static_cast<double>(fit.params.vs), guide.vs));
        }
        CHECK(vs_f.worst < 0.07); // double: 0.043 worst over the same seeds
    }

    TEST_CASE("bad samples are skipped; one direction only is not enough") {
        Experiment e{guide, 1e-3, 0.2, 0.0};
        e.v[3] = test::runtime_nan<double>(); // NaN speed
        e.F[6] = test::runtime_inf<double>(); // ∞ force
        e.v[9] = 0.0;                         // at rest: not sliding
        const auto fit = design::fit_friction(e.v, e.F);
        REQUIRE(fit.success);
        CHECK(fit.params.Fc == doctest::Approx(guide.Fc).epsilon(1e-5));

        damp::array<double, N> forward = e.v;
        for (double& s : forward) {
            s = std::abs(s);
        }
        CHECK(design::fit_friction(forward, e.F).status == design::DesignStatus::invalid_parameter);
        constexpr damp::array<double, 4> few_v{0.1, -0.1, 0.2, -0.2};
        constexpr damp::array<double, 4> few_F{0.7, -0.7, 0.9, -0.9};
        CHECK_FALSE(design::fit_friction(few_v, few_F).success);
    }

    TEST_CASE("constexpr") {
        constexpr damp::array<double, 10> v{0.002, -0.002, 0.006, -0.006, 0.015, -0.015, 0.05, -0.05, 0.2, -0.2};
        constexpr auto                    F = [](const damp::array<double, 10>& speeds) {
            damp::array<double, 10> f{};
            for (std::size_t i = 0; i < 10; ++i) {
                f[i] = stribeck_force(guide, speeds[i]);
            }
            return f;
        }(v);
        constexpr auto fit = design::fit_friction(v, F);
        static_assert(fit.success);
        CHECK(fit.params.Fc == doctest::Approx(guide.Fc).epsilon(1e-4));
        CHECK(fit.params.Fs == doctest::Approx(guide.Fs).epsilon(1e-4));
        CHECK(fit.params.vs == doctest::Approx(guide.vs).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("noise-free data without a dip: rounding is not a dip, in float either", T, float, double) {
        for (const double offset : {0.0, 30.0}) {
            CAPTURE(offset);
            constexpr FrictionParams<double> plain{.Fc = 0.5, .Fs = 0.5, .vs = 0.01, .Fv = 2.0};
            const Experiment                 e{plain, 1e-3, 0.2, 0.0, offset};
            damp::array<T, N>                v{};
            damp::array<T, N>                F{};
            for (size_t i = 0; i < N; ++i) {
                v[i] = static_cast<T>(e.v[i]);
                F[i] = static_cast<T>(e.F[i]);
            }
            const auto fit = design::fit_friction(v, F);
            REQUIRE(fit.success);
            CHECK(fit.params.Fs == fit.params.Fc);
            CHECK(static_cast<double>(fit.params.Fc) == doctest::Approx(0.5).epsilon(1e-4));
            CHECK(fit.params.valid());
        }
    }

    TEST_CASE("one speed in both directions cannot tell Coulomb from viscous friction") {
        constexpr damp::array<double, 6> v{0.1, -0.1, 0.1, -0.1, 0.1, -0.1};
        constexpr damp::array<double, 6> F{0.7, -0.7, 0.71, -0.69, 0.7, -0.7};
        CHECK(design::fit_friction(v, F).status == design::DesignStatus::singular);
    }

    TEST_CASE_TEMPLATE("speeds too few to tell the parameters apart are refused", T, float, double) {
        using design::DesignStatus;
        const auto sweep = [](const auto& speeds) {
            auto F = speeds;
            for (size_t i = 0; i < F.size(); ++i) {
                F[i] = static_cast<T>(stribeck_force(guide, static_cast<double>(speeds[i])));
            }
            return design::fit_friction(speeds, F);
        };
        // One speed per direction: Fc, Fv and the offset from two forces.
        CHECK(sweep(damp::array<T, 5>{T(0.1), T(0.1), T(0.1), T(-0.2), T(-0.2)}).status == DesignStatus::singular);
        // A dip on three speeds: Fc, Fs, vs and Fv from three forces.
        CHECK(sweep(damp::array<T, 6>{T(0.005), T(-0.005), T(0.05), T(-0.05), T(0.2), T(-0.2)}).status == DesignStatus::singular);
        // Two speeds, both past the dip, give the line; four give the dip.
        const auto line = sweep(damp::array<T, 6>{T(0.1), T(-0.1), T(0.1), T(-0.1), T(0.2), T(-0.2)});
        REQUIRE(line.success);
        CHECK(line.params.Fc == doctest::Approx(0.5).epsilon(1e-4));
        const auto dip = sweep(damp::array<T, 8>{T(0.005), T(-0.005), T(0.012), T(-0.012), T(0.05), T(-0.05), T(0.2), T(-0.2)});
        REQUIRE(dip.success);
        CHECK(dip.params.Fs == doctest::Approx(0.8).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("a fit that succeeds gives parameters LuGre takes, on data with no sliding friction too", T, float, double) {
        // Breakaway friction over an oil film: the best Fc >= 0 is 0 for many noise draws.
        for (int k = 0; k < seeds; ++k) {
            CAPTURE(k);
            Noise             noise{seed_of(k)};
            const Experiment  e{guide, 1e-3, 0.2, 0.0};
            damp::array<T, N> v{};
            damp::array<T, N> F{};
            for (size_t i = 0; i < N; ++i) {
                const double s = e.v[i];
                v[i] = static_cast<T>(s);
                F[i] = static_cast<T>(std::copysign(0.8 * std::exp(-(s / 0.01) * (s / 0.01)), s) + (2.0 * s) + noise(0.01));
            }
            const auto fit = design::fit_friction(v, F);
            CHECK((fit.success ? fit.params.valid() : fit.status == design::DesignStatus::singular));
        }
    }
}

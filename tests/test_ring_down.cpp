// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/identification/ring_down_fit.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/input_shaper.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using design::DesignStatus;
using design::fit_ring_down;

namespace {

constexpr double kTs = 0.01; // [s]

// A mode to record: ωn from the number of periods in the record, so that a case reads in periods
struct Swing {
    double periods{10.0};
    double zeta{0.02};
    double phase{0.0};  // [rad] at the first sample
    double offset{0.0}; // the level it swings about
    double noise{0.0};  // RMS, against an amplitude of 1

    [[nodiscard]] constexpr double omega_n(size_t n) const {
        return 2.0 * damp::numbers::pi_v<double> * periods / (static_cast<double>(n - 1) * kTs) / damp::sqrt(1.0 - (zeta * zeta));
    }
};

// Noise of RMS 1, near enough to normal: the sum of 12 uniform draws, the same on every compiler
struct Noise {
    uint32_t state{1};

    constexpr double operator()() {
        double sum = -6.0;
        for (int i = 0; i < 12; ++i) {
            state = (state * 1664525U) + 1013904223U;
            sum += static_cast<double>(state >> 8U) / 16777216.0;
        }
        return sum;
    }
};

template<typename T, size_t N>
constexpr damp::array<T, N> record(const Swing& s, uint32_t seed = 1) {
    damp::array<T, N> y{};
    Noise             noise{seed};
    const double      sigma = s.zeta * s.omega_n(N);
    const double      omega = s.omega_n(N) * damp::sqrt(1.0 - (s.zeta * s.zeta));
    for (size_t i = 0; i < N; ++i) {
        const double t = static_cast<double>(i) * kTs;
        y[i] = static_cast<T>(s.offset + (damp::exp(-sigma * t) * damp::cos((omega * t) + s.phase)) + (s.noise * noise()));
    }
    return y;
}

} // namespace

TEST_SUITE("Ring-down fit") {
    TEST_CASE("a clean record gives the mode back, in a constant expression") {
        constexpr Swing kSwing{.periods = 4.0, .zeta = 0.05, .phase = 0.7, .offset = 3.0};
        constexpr auto  kFit = fit_ring_down(record<double, 60>(kSwing), kTs);
        static_assert(kFit.success);
        static_assert(damp::abs((kFit.mode.omega_n / kSwing.omega_n(60)) - 1.0) < 1e-6);
        static_assert(damp::abs(kFit.mode.damping_ratio - 0.05) < 1e-6);
        CHECK(kFit.offset == doctest::Approx(3.0).epsilon(1e-6));
        CHECK(kFit.amplitude == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(kFit.rms_residual < 1e-6);

        constexpr auto kFloat = kFit.as<float>();
        CHECK(kFloat.success);
        CHECK(kFloat.mode.damping_ratio == doctest::Approx(0.05F));
    }

    TEST_CASE_TEMPLATE("the record may start anywhere in a swing, hold from one period and a half to 50, and stop before it has died down", T, float, double) {
        for (const double periods : {1.5, 3.0, 12.0, 50.0}) {
            for (const double zeta : {0.0, 0.01, 0.1, 0.25}) {
                for (int k = 0; k < 8; ++k) {
                    const Swing s{.periods = periods, .zeta = zeta, .phase = 0.785 * k, .offset = -20.0};
                    const auto  fit = fit_ring_down(record<T, 500>(s), static_cast<T>(kTs));
                    CAPTURE(periods);
                    CAPTURE(zeta);
                    CAPTURE(k);
                    REQUIRE(fit.status == DesignStatus::ok);
                    CHECK(double(fit.mode.omega_n) == doctest::Approx(s.omega_n(500)).epsilon(1e-4));
                    CHECK(std::abs(double(fit.mode.damping_ratio) - zeta) < 1e-4);
                    CHECK(double(fit.offset) == doctest::Approx(-20.0).epsilon(1e-4));
                }
            }
        }
    }

    TEST_CASE("in float, a swing of 1 on a level of 4096 is found to three digits") {
        const Swing s{.periods = 12.0, .zeta = 0.03, .phase = 1.0, .offset = 4096.0};
        const auto  fit = fit_ring_down(record<float, 500>(s), static_cast<float>(kTs));
        REQUIRE(fit.success);
        CHECK(double(fit.mode.omega_n) == doctest::Approx(s.omega_n(500)).epsilon(1e-3));
        CHECK(std::abs(double(fit.mode.damping_ratio) - 0.03) < 1e-3);
    }

    TEST_CASE("with 5 % of noise the mode is found to half a percent, also where most of the record comes after it has died down") {
        for (uint32_t seed = 1; seed <= 50; ++seed) {
            // gone after a tenth of the record: 200 periods at a damping ratio of 1 %
            const Swing tail{.periods = 200.0, .zeta = 0.01, .phase = 0.1 * seed, .offset = 2.0, .noise = 0.05};
            const auto  late = fit_ring_down(record<double, 2000>(tail, seed), kTs);
            CAPTURE(seed);
            REQUIRE(late.success);
            CHECK(late.mode.omega_n == doctest::Approx(tail.omega_n(2000)).epsilon(5e-3));
            CHECK(std::abs(late.mode.damping_ratio - 0.01) < 5e-3);
            CHECK(late.rms_residual == doctest::Approx(0.05).epsilon(0.1));

            const Swing s{.periods = 8.0, .zeta = 0.03, .phase = 0.1 * seed, .offset = 2.0, .noise = 0.05};
            const auto  fit = fit_ring_down(record<float, 500>(s, seed), static_cast<float>(kTs));
            REQUIRE(fit.success);
            CHECK(double(fit.mode.omega_n) == doctest::Approx(s.omega_n(500)).epsilon(5e-3));
            CHECK(std::abs(double(fit.mode.damping_ratio) - 0.03) < 5e-3);
        }
    }

    TEST_CASE("an undamped mode in noise is not refused as one that grows, and its damping ratio is not below 0") {
        for (uint32_t seed = 1; seed <= 50; ++seed) {
            const auto fit = fit_ring_down(record<double, 500>({.periods = 10.0, .zeta = 0.0, .noise = 0.1}, seed), kTs);
            CAPTURE(seed);
            REQUIRE(fit.success);
            CHECK(fit.mode.damping_ratio >= 0.0);
            CHECK(fit.mode.damping_ratio < 2e-3);
        }
    }

    TEST_CASE("a record with no free vibration is refused") {
        constexpr size_t N = 200;
        const auto       good = record<double, N>({});
        CHECK(fit_ring_down(good, 0.0).status == DesignStatus::invalid_sample_time);
        CHECK(fit_ring_down(good, damp::test::runtime_nan<double>()).status == DesignStatus::invalid_sample_time);

        auto broken = good;
        broken[17] = damp::test::runtime_nan<double>();
        CHECK(fit_ring_down(broken, kTs).status == DesignStatus::invalid_parameter);

        damp::array<double, N> still{};
        still.fill(5.0);
        const auto refused = fit_ring_down(still, kTs);
        CHECK(refused.status == DesignStatus::invalid_parameter);
        CHECK(refused.mode.omega_n == 0.0); // which input_shaper refuses too

        damp::array<double, N> settling{}; // a lag alone
        for (size_t i = 0; i < N; ++i) {
            settling[i] = std::exp(-static_cast<double>(i) / 30.0);
        }
        CHECK(!fit_ring_down(settling, kTs));

        CHECK(fit_ring_down(record<double, N>({.periods = 6.0, .zeta = -0.03}), kTs).status == DesignStatus::invalid_parameter); // it grows

        for (uint32_t seed = 1; seed <= 50; ++seed) {
            damp::array<double, N> noise{};
            Noise                  draw{seed};
            for (double& v : noise) {
                v = draw();
            }
            CHECK(!fit_ring_down(noise, kTs));
        }
    }

    TEST_CASE("a second mode shows in the residual") {
        auto       y = record<double, 500>({.periods = 8.0, .zeta = 0.02});
        const auto second = record<double, 500>({.periods = 21.0, .zeta = 0.02});
        for (size_t i = 0; i < y.size(); ++i) {
            y[i] += 0.3 * second[i];
        }
        const auto fit = fit_ring_down(y, kTs);
        REQUIRE(fit.success);
        CHECK(fit.mode.omega_n == doctest::Approx(Swing{.periods = 8.0, .zeta = 0.02}.omega_n(500)).epsilon(0.01));
        CHECK(fit.rms_residual > 0.05 * fit.amplitude);
    }

    TEST_CASE("the fitted mode goes to an input shaper as it is") {
        const Swing s{.periods = 10.0, .zeta = 0.02, .noise = 0.02};
        const auto  fit = fit_ring_down(record<float, 500>(s), static_cast<float>(kTs));
        REQUIRE(fit.success);
        const auto shaper = design::input_shaper(fit.mode, static_cast<float>(kTs), design::ZVD{});
        CHECK(shaper.success);
        CHECK(static_cast<double>(shaper.max_delay()) * kTs == doctest::Approx(2.0 * damp::numbers::pi_v<double> / s.omega_n(500)).epsilon(0.02));
    }
}

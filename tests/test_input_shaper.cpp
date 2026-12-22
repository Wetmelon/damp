// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/input_shaper.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {
// Simulate a lightly-damped 2nd-order mode driven by a command stream, and
// return the worst residual |position - command_final| after the move settles.
// x'' + 2 zeta wn x' + wn^2 x = wn^2 u  (unity DC gain), explicit Euler.
template<typename Shaper>
double residual(Shaper& shaper, double fn, double zeta, double dt, bool shape) {
    const double wn = 2.0 * 3.14159265358979323846 * fn;
    double       x = 0.0, v = 0.0;
    double       worst = 0.0;
    const int    steps = 8000;
    for (int k = 0; k < steps; ++k) {
        const double cmd = (k > 0) ? 1.0 : 0.0;          // unit step at k=1
        const double u = shape ? shaper.step(cmd) : cmd; // shaped or raw
        const double a = wn * wn * (u - x) - 2.0 * zeta * wn * v;
        v += dt * a;
        x += dt * v;
        if (k > steps / 2) { // residual after the move has had time to settle
            worst = std::max(worst, std::abs(x - 1.0));
        }
    }
    return worst;
}
} // namespace

TEST_SUITE("input_shaper") {
    TEST_CASE("ZV shaper: amplitudes [1, K]/(1+K), normalized, correct delay") {
        const double fn = 2.0, zeta = 0.1, Ts = 1.0e-3;
        const auto   r = design::input_shaper({.frequency = fn, .damping_ratio = zeta}, Ts, design::ZV{});
        REQUIRE(r.success);
        REQUIRE(r.count == 2);

        const double K = std::exp(-zeta * 3.14159265358979323846 / std::sqrt(1.0 - zeta * zeta));
        CHECK(r.amplitudes[0] == doctest::Approx(1.0 / (1.0 + K)));
        CHECK(r.amplitudes[1] == doctest::Approx(K / (1.0 + K)));
        CHECK(r.amplitudes[0] + r.amplitudes[1] == doctest::Approx(1.0)); // unity DC gain

        // 2nd impulse at Td/2 = pi/wd.
        const double wd = 2.0 * 3.14159265358979323846 * fn * std::sqrt(1.0 - zeta * zeta);
        CHECK(r.times[1] == doctest::Approx(3.14159265358979323846 / wd));
        CHECK(r.delays[1] == static_cast<size_t>(r.times[1] / Ts + 0.5));
    }

    TEST_CASE("ZVD: binomial [1,2K,K^2] normalized; ZVDD: [1,3K,3K^2,K^3]") {
        const double fn = 5.0, zeta = 0.05, Ts = 1.0e-3;
        const double K = std::exp(-zeta * 3.14159265358979323846 / std::sqrt(1.0 - zeta * zeta));

        const auto zvd = design::input_shaper({.frequency = fn, .damping_ratio = zeta}, Ts, design::ZVD{});
        REQUIRE(zvd.count == 3);
        const double s3 = 1.0 + 2.0 * K + K * K;
        CHECK(zvd.amplitudes[0] == doctest::Approx(1.0 / s3));
        CHECK(zvd.amplitudes[1] == doctest::Approx(2.0 * K / s3));
        CHECK(zvd.amplitudes[2] == doctest::Approx(K * K / s3));

        const auto zvdd = design::input_shaper({.frequency = fn, .damping_ratio = zeta}, Ts, design::ZVDD{});
        REQUIRE(zvdd.count == 4);
        double sum = 0.0;
        for (size_t i = 0; i < 4; ++i) {
            sum += zvdd.amplitudes[i];
        }
        CHECK(sum == doctest::Approx(1.0));
    }

    TEST_CASE("rejects bad specs") {
        CHECK_FALSE(design::input_shaper({.frequency = 0.0, .damping_ratio = 0.1}, 1e-3, design::ZV{}).success);                 // fn <= 0
        CHECK_FALSE(design::input_shaper({.frequency = 2.0, .damping_ratio = 1.0}, 1e-3, design::ZV{}).success);                 // zeta >= 1
        CHECK_FALSE(design::input_shaper({.frequency = 2.0, .damping_ratio = 0.1}, 0.0, design::ZV{}).success);                  // Ts <= 0
        CHECK_FALSE(design::input_shaper({.frequency = 2.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = 0.0}).success); // V <= 0
    }

    TEST_CASE("shaping strongly attenuates residual vibration") {
        const double fn = 2.0, zeta = 0.02, dt = 1.0e-3;
        // Buffer must hold the longest delay: ZVD -> Td = 1/(fn*sqrt(1-z^2)) ~ 0.5 s -> 500 samples.
        const auto art = design::input_shaper({.frequency = fn, .damping_ratio = zeta}, dt, design::ZVD{});
        REQUIRE(art.success);
        InputShaper<800, double> shaper(art);
        REQUIRE(shaper.valid());

        InputShaper<800, double> dummy(art);
        const double             raw = residual(dummy, fn, zeta, dt, false);
        const double             shaped = residual(shaper, fn, zeta, dt, true);

        CHECK(raw > 0.1);           // unshaped step rings hard
        CHECK(shaped < 0.02 * raw); // shaped kills the residual (>50x)
    }

    TEST_CASE("ZVD is more robust to a detuned mode than ZV") {
        const double fn = 2.0, zeta = 0.02, dt = 1.0e-3;
        const double fn_actual = fn * 1.15; // 15% frequency error

        InputShaper<800, double> zv(design::input_shaper({.frequency = fn, .damping_ratio = zeta}, dt, design::ZV{}));
        InputShaper<800, double> zvd(design::input_shaper({.frequency = fn, .damping_ratio = zeta}, dt, design::ZVD{}));

        const double zv_res = residual(zv, fn_actual, zeta, dt, true);
        const double zvd_res = residual(zvd, fn_actual, zeta, dt, true);
        CHECK(zvd_res < zv_res); // ZVD's extra impulse buys robustness to detuning
    }

    TEST_CASE("unity DC gain: a seeded shaper passes a constant command from the first sample") {
        const auto               art = design::input_shaper({.frequency = 3.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{});
        InputShaper<800, double> shaper(art);
        shaper.reset(2.5);
        for (int k = 0; k < 2000; ++k) {
            REQUIRE(shaper.step(2.5) == doctest::Approx(2.5)); // steady command unaffected
        }
        shaper.reset();
        CHECK(shaper.step(2.5) < 2.5); // a zero history ramps in over max_delay samples
    }

    TEST_CASE("design status names the cause") {
        CHECK(design::input_shaper({.frequency = 3.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{}).status == design::DesignStatus::ok);
        CHECK(design::input_shaper({.frequency = -1.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.frequency = 3.0, .damping_ratio = 1.0}, 1e-3, design::ZVD{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.frequency = 3.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = 1.5}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.frequency = 3.0, .damping_ratio = 0.1}, 1e-3, design::ZV{}).as<float>().status == design::DesignStatus::ok);
    }

    TEST_CASE("the Law of a constexpr design sizes its delay line and holds its impulses as constants") {
        static constexpr auto        kShaper = design::input_shaper({.frequency = 5.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
        Law<kShaper, float>          law;
        Law<kShaper, float>::Tunable tunable;
        InputShaper<200, float>      shaper{kShaper.as<float>()};
        static_assert(Law<kShaper, float>::kBufferLength == kShaper.max_delay() + 1);
        static_assert(sizeof(law) < sizeof(tunable)); // no RAM for the impulses
        CHECK(law.valid());
        for (int k = 0; k < 700; ++k) {
            const float u = (k % 150 < 80) ? 1.0f : -0.5f;
            const float want = shaper.step(u);
            REQUIRE(law.step(u) == doctest::Approx(want));
            REQUIRE(tunable.step(u) == doctest::Approx(want));
        }
        CHECK(tunable.set_gains(design::input_shaper({.frequency = 6.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK_FALSE(tunable.set_gains(design::input_shaper({.frequency = 4.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{}))); // a longer delay than the design's
    }

    TEST_CASE("an EI without its tolerance is refused") {
        CHECK(design::input_shaper({.frequency = 5.0}, 1e-3, design::EI{.tolerance = 0.05}).status == design::DesignStatus::ok);
        CHECK(design::input_shaper({.frequency = 5.0}, 1e-3, design::EI{}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("undersized buffer -> invalid -> pass-through") {
        const auto              art = design::input_shaper({.frequency = 0.5, .damping_ratio = 0.0}, 1e-3, design::ZVDD{}); // long delays
        InputShaper<10, double> tiny(art);                                                                                  // 10 samples << needed
        CHECK_FALSE(tiny.valid());
        CHECK(tiny.step(7.0) == doctest::Approx(7.0));
    }

    TEST_CASE("multi-axis: an array of shapers, each axis with its own mode") {
        damp::array<InputShaper<800, double>, 2> shapers{
            InputShaper<800, double>(design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{})),
            InputShaper<800, double>(design::input_shaper({.frequency = 4.0, .damping_ratio = 0.05}, 1e-3, design::ZV{})),
        };
        REQUIRE(shapers[0].valid());
        REQUIRE(shapers[1].valid());
        // Steady command passes through on both axes (unity DC gain).
        const damp::array<double, 2> u{1.0, -2.0};
        damp::array<double, 2>       y{};
        for (int k = 0; k < 2000; ++k) {
            for (size_t a = 0; a < 2; ++a) {
                y[a] = shapers[a].step(u[a]);
            }
        }
        CHECK(y[0] == doctest::Approx(1.0));
        CHECK(y[1] == doctest::Approx(-2.0));
    }

    TEST_CASE("float deployment via as<float>()") {
        const auto              art = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
        InputShaper<800, float> shaper(art.as<float>());
        CHECK(shaper.valid());
        const float u = shaper.step(1.0f);
        CHECK(damp::isfinite(u));
        CHECK(u < 1.0f); // first output is only the first impulse's share
    }

    TEST_CASE("input shaper is constexpr-evaluable") {
        constexpr bool ok = []() consteval {
            auto                     art = design::input_shaper({.frequency = 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
            InputShaper<800, double> shaper(art);
            double                   last = 0.0;
            for (int k = 0; k < 1000; ++k) {
                last = shaper.step(1.0);
            }
            return art.success && shaper.valid() && damp::abs(last - 1.0) < 1e-9;
        }();
        static_assert(ok, "input shaper must work at compile time");
        CHECK(ok);
    }

    TEST_CASE("what is not finite, and a mode too fast to place on samples, are refused") {
        const double nan = damp::test::runtime_nan<double>();
        const double inf = damp::test::runtime_inf<double>();
        for (const double bad : {nan, inf, -inf}) {
            CHECK(design::input_shaper({.frequency = bad, .damping_ratio = 0.1}, 1e-3, design::ZV{}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::input_shaper({.frequency = 2.0, .damping_ratio = bad}, 1e-3, design::ZV{}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::input_shaper({.frequency = 2.0, .damping_ratio = 0.1}, bad, design::ZV{}).status == design::DesignStatus::invalid_sample_time);
            CHECK(design::input_shaper({.frequency = 2.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = bad}).status == design::DesignStatus::invalid_parameter);
        }
        CHECK(design::input_shaper({.frequency = 499.0, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success);        // half a period is one sample
        CHECK_FALSE(design::input_shaper({.frequency = 1001.0, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success); // and here under half of one: no delay left
        CHECK_FALSE(design::input_shaper({.frequency = 1e-12, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success);  // a delay past any buffer
    }

    TEST_CASE("a redesign keeps the delay line; one that does not fit changes nothing") {
        constexpr auto kShaper = design::input_shaper({.frequency = 5.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
        static_assert(kShaper.success);
        InputShaper<kShaper.max_delay()> shaper{kShaper.as<float>()}; // the design sizes the buffer
        shaper.reset(2.0f);
        CHECK(shaper.set_gains(design::input_shaper({.frequency = 6.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK(shaper.step(2.0f) == doctest::Approx(2.0f));
        CHECK_FALSE(shaper.set_gains(design::input_shaper({.frequency = 4.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{}))); // longer than the buffer
        CHECK_FALSE(shaper.set_gains(design::input_shaper({.frequency = 0.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK(shaper.valid());
        CHECK(shaper.step(2.0f) == doctest::Approx(2.0f));
    }
}

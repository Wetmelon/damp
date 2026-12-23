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
#include "ulps.hpp"

using namespace damp;
using namespace damp::trajectory;

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi; // [rad]: the cases are in Hz

// Simulate a lightly-damped 2nd-order mode driven by a command stream, and
// return the worst residual |position - command_final| after the move settles.
// x'' + 2 zeta wn x' + wn^2 x = wn^2 u  (unity DC gain), explicit Euler.
template<typename Shaper>
double residual(Shaper& shaper, double fn, double zeta, double dt, bool shape) {
    const double wn = kTwoPi * fn;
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

// The vibration three impulses leave of a mode, as a fraction of what one of size 1 starts, at `w` times the
// frequency `fn` they were designed for: the published formula, in double whatever the design's scalar.
template<typename Array>
double left_at(const Array& amplitudes, const Array& times, double fn, double zeta, double w) {
    const double wn = 2.0 * kPi * fn * w;
    const double wd = wn * std::sqrt(1.0 - (zeta * zeta));
    double       re = 0.0, im = 0.0;
    for (size_t i = 0; i < 3; ++i) {
        const double size = double(amplitudes[i]) * std::exp(-zeta * wn * (double(times[2]) - double(times[i])));
        re += size * std::cos(wd * double(times[i]));
        im += size * std::sin(wd * double(times[i]));
    }
    return std::sqrt((re * re) + (im * im));
}

// Half the overshoot of a mode to a step, the largest tolerance an EI takes.
double largest_tolerance(double zeta) { return 0.5 * std::exp(-kPi * zeta / std::sqrt(1.0 - (zeta * zeta))); }

// The width of the band around the design frequency, relative to it, whose vibration is at most V (searched up to 3).
template<typename Array>
double band(const Array& amplitudes, const Array& times, double fn, double zeta, double V) {
    constexpr double kStep = 1e-3;
    const double     most = V * (1.0 + 1e-9);
    if (left_at(amplitudes, times, fn, zeta, 1.0) > most) {
        return 0.0;
    }
    int below = 0, above = 0;
    while (below < 999 && left_at(amplitudes, times, fn, zeta, 1.0 - (kStep * (below + 1))) <= most) {
        ++below;
    }
    while (above < 2000 && left_at(amplitudes, times, fn, zeta, 1.0 + (kStep * (above + 1))) <= most) {
        ++above;
    }
    return kStep * (below + above);
}

// The amplitude a mode swings with after a step shaped by the impulses, over that of the unshaped step's response as
// it starts: x″ + 2ζω·x′ + ω²·(x − u) = 0 integrated by RK4 between the impulses, with no use of the formula above.
template<typename Array>
double simulated(const Array& amplitudes, const Array& times, double fn, double zeta) {
    const double wn = 2.0 * kPi * fn;
    const double wd = wn * std::sqrt(1.0 - (zeta * zeta));
    const auto   accel = [&](double x, double v, double u) { return (wn * wn * (u - x)) - (2.0 * zeta * wn * v); };
    double       x = 0.0, v = 0.0, u = 0.0;
    for (size_t i = 0; i < 2; ++i) {
        u += double(amplitudes[i]);
        const int    steps = 2000;
        const double h = (double(times[i + 1]) - double(times[i])) / steps;
        for (int k = 0; k < steps; ++k) {
            const double v1 = v, a1 = accel(x, v, u);
            const double v2 = v + (0.5 * h * a1), a2 = accel(x + (0.5 * h * v1), v2, u);
            const double v3 = v + (0.5 * h * a2), a3 = accel(x + (0.5 * h * v2), v3, u);
            const double v4 = v + (h * a3), a4 = accel(x + (h * v3), v4, u);
            x += h / 6.0 * (v1 + (2.0 * v2) + (2.0 * v3) + v4);
            v += h / 6.0 * (a1 + (2.0 * a2) + (2.0 * a3) + a4);
        }
    }
    const auto swing = [&](double off, double speed) { return std::hypot(off, (speed + (zeta * wn * off)) / wd); };
    return swing(x - (u + double(amplitudes[2])), v) / swing(-1.0, 0.0);
}
} // namespace

TEST_SUITE("input_shaper") {
    TEST_CASE("ZV shaper: amplitudes [1, K]/(1+K), normalized, correct delay") {
        const double fn = 2.0, zeta = 0.1, Ts = 1.0e-3;
        const auto   r = design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, Ts, design::ZV{});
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

        const auto zvd = design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, Ts, design::ZVD{});
        REQUIRE(zvd.count == 3);
        const double s3 = 1.0 + 2.0 * K + K * K;
        CHECK(zvd.amplitudes[0] == doctest::Approx(1.0 / s3));
        CHECK(zvd.amplitudes[1] == doctest::Approx(2.0 * K / s3));
        CHECK(zvd.amplitudes[2] == doctest::Approx(K * K / s3));

        const auto zvdd = design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, Ts, design::ZVDD{});
        REQUIRE(zvdd.count == 4);
        double sum = 0.0;
        for (size_t i = 0; i < 4; ++i) {
            sum += zvdd.amplitudes[i];
        }
        CHECK(sum == doctest::Approx(1.0));
    }

    TEST_CASE("rejects bad specs") {
        CHECK_FALSE(design::input_shaper({.omega_n = 0.0, .damping_ratio = 0.1}, 1e-3, design::ZV{}).success);                          // fn <= 0
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 1.0}, 1e-3, design::ZV{}).success);                 // zeta >= 1
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.1}, 0.0, design::ZV{}).success);                  // Ts <= 0
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = 0.0}).success); // V <= 0
    }

    TEST_CASE("shaping strongly attenuates residual vibration") {
        const double fn = 2.0, zeta = 0.02, dt = 1.0e-3;
        // Buffer must hold the longest delay: ZVD -> Td = 1/(fn*sqrt(1-z^2)) ~ 0.5 s -> 500 samples.
        const auto art = design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, dt, design::ZVD{});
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

        InputShaper<800, double> zv(design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, dt, design::ZV{}));
        InputShaper<800, double> zvd(design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, dt, design::ZVD{}));

        const double zv_res = residual(zv, fn_actual, zeta, dt, true);
        const double zvd_res = residual(zvd, fn_actual, zeta, dt, true);
        CHECK(zvd_res < zv_res); // ZVD's extra impulse buys robustness to detuning
    }

    TEST_CASE("unity DC gain: a seeded shaper passes a constant command from the first sample") {
        const auto               art = design::input_shaper({.omega_n = kTwoPi * 3.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{});
        InputShaper<800, double> shaper(art);
        REQUIRE(shaper.reset(2.5));
        CHECK_FALSE(shaper.reset(damp::test::runtime_nan<double>())); // the delay line as it was
        for (int k = 0; k < 2000; ++k) {
            REQUIRE(shaper.step(2.5) == doctest::Approx(2.5)); // steady command unaffected
        }
        shaper.reset();
        CHECK(shaper.step(2.5) < 2.5); // a zero history ramps in over max_delay samples
    }

    TEST_CASE("design status names the cause") {
        CHECK(design::input_shaper({.omega_n = kTwoPi * 3.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{}).status == design::DesignStatus::ok);
        CHECK(design::input_shaper({.omega_n = -1.0, .damping_ratio = 0.1}, 1e-3, design::ZVD{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.omega_n = kTwoPi * 3.0, .damping_ratio = 1.0}, 1e-3, design::ZVD{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.omega_n = kTwoPi * 3.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = 1.5}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::input_shaper({.omega_n = kTwoPi * 3.0, .damping_ratio = 0.1}, 1e-3, design::ZV{}).as<float>().status == design::DesignStatus::ok);
    }

    TEST_CASE("the Law of a constexpr design sizes its delay line and holds its impulses as constants") {
        static constexpr auto        kShaper = design::input_shaper({.omega_n = kTwoPi * 5.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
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
        CHECK(tunable.set_gains(design::input_shaper({.omega_n = float(kTwoPi * 6.0), .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK_FALSE(tunable.set_gains(design::input_shaper({.omega_n = float(kTwoPi * 4.0), .damping_ratio = 0.05f}, 1e-3f, design::ZVD{}))); // a longer delay than the design's
    }

    TEST_CASE_TEMPLATE("an EI leaves its tolerance of a damped mode's vibration (#482)", T, double, float) {
        const double fn = 2.0;
        const double ulp = double(damp::eps<T>());
        for (int i = 0; i <= 90; ++i) {
            const double zeta = double(T(0.01) * T(i));
            const double most = largest_tolerance(zeta) * (1.0 - 1e-5);
            for (double tolerance : {1e-6, 1e-4, 1e-3, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5}) {
                const double V = double(T(std::min(tolerance, most))); // past the largest, the largest
                CAPTURE(zeta);
                CAPTURE(V);
                const auto r = design::input_shaper({.omega_n = T(kTwoPi * fn), .damping_ratio = T(zeta)}, T(1e-3), design::EI{.tolerance = T(V)});
                REQUIRE(r.status == design::DesignStatus::ok);

                const double left = left_at(r.amplitudes, r.times, fn, zeta, 1.0);
                CHECK(left <= V + (16.0 * ulp)); // of amplitudes that sum to 1
                CHECK(left >= V - (16.0 * ulp));
                CHECK(std::abs(simulated(r.amplitudes, r.times, fn, zeta) - left) <= 1e-9);

                const double sum = double(r.amplitudes[0]) + double(r.amplitudes[1]) + double(r.amplitudes[2]);
                CHECK(std::abs(sum - 1.0) <= 4.0 * ulp);
                CHECK(r.amplitudes[0] > T{0});
                CHECK(r.amplitudes[1] > T{0});
                CHECK(r.amplitudes[2] > T{0});
                CHECK(r.times[0] == T{0});
                CHECK(r.times[1] > T{0});
                CHECK(r.times[2] > r.times[1]);
            }
        }
    }

    TEST_CASE_TEMPLATE("an undamped mode's EI is the closed form", T, double, float) {
        for (T V : {T(0.001), T(0.01), T(0.05), T(0.15), T(0.3), T(0.5)}) {
            CAPTURE(V);
            const auto r = design::input_shaper({.omega_n = T(kTwoPi * 2.0)}, T(1e-3), design::EI{.tolerance = V});
            REQUIRE(r.success);
            CHECK(test::within_ulps(r.amplitudes[0], (T(1) + V) / T(4), T(4), T(1)));
            CHECK(test::within_ulps(r.amplitudes[1], (T(1) - V) / T(2), T(4), T(1)));
            CHECK(test::within_ulps(r.amplitudes[2], (T(1) + V) / T(4), T(4), T(1)));
            CHECK(test::within_ulps(r.times[1], T(0.25), T(4)));
            CHECK(test::within_ulps(r.times[2], T(0.5), T(4)));
        }
    }

    TEST_CASE("an EI holds its tolerance over a band no narrower than the undamped amplitudes give") {
        const double fn = 2.0;
        double       undamped = 0.0;
        for (double V : {0.01, 0.05, 0.1, 0.15}) {
            for (int i = 0; i <= 30; ++i) {
                const double zeta = 0.01 * i;
                CAPTURE(zeta);
                CAPTURE(V);
                const auto r = design::input_shaper({.omega_n = kTwoPi * fn, .damping_ratio = zeta}, 1e-3, design::EI{.tolerance = V});
                REQUIRE(r.success);
                const double                 half = 0.5 / (fn * std::sqrt(1.0 - (zeta * zeta)));
                const damp::array<double, 4> amplitudes{(1.0 + V) / 4.0, (1.0 - V) / 2.0, (1.0 + V) / 4.0, 0.0};
                const damp::array<double, 4> times{0.0, half, 2.0 * half, 0.0};

                const double width = band(r.amplitudes, r.times, fn, zeta, V);
                CHECK(width >= band(amplitudes, times, fn, zeta, V));
                undamped = (i == 0) ? width : undamped;
                CHECK(width >= undamped); // damping widens it
            }
        }
        // the published width at V = 0.05, 0.399 for an undamped mode
        CHECK(band(design::input_shaper({.omega_n = kTwoPi * fn}, 1e-3, design::EI{.tolerance = 0.05}).amplitudes, damp::array<double, 4>{0.0, 0.25, 0.5, 0.0}, fn, 0.0, 0.05) == doctest::Approx(0.399).epsilon(0.005));
    }

    TEST_CASE("a constexpr EI of a damped mode deploys as its Law") {
        static constexpr auto kShaper = design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.3}, 1e-3, design::EI{.tolerance = 0.05});
        static_assert(kShaper.success);
        static constexpr auto kHeavy = design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.9}, 1e-3, design::EI{.tolerance = 0.0007}); // the most steps to it
        static_assert(kHeavy.success);
        static constinit Law<kShaper, float> shaper;
        float                                out = 0.0f;
        for (size_t k = 0; k <= kShaper.max_delay(); ++k) {
            out = shaper.step(1.0f);
        }
        CHECK(out == doctest::Approx(1.0f));
    }

    TEST_CASE("an EI's tolerance past half the mode's overshoot is refused") {
        for (double zeta : {0.0, 0.1, 0.3, 0.5, 0.7, 0.9}) {
            CAPTURE(zeta);
            const double most = largest_tolerance(zeta);
            CHECK(design::input_shaper({.omega_n = kTwoPi * 5.0, .damping_ratio = zeta}, 1e-3, design::EI{.tolerance = 0.999 * most}).status == design::DesignStatus::ok);
            CHECK(design::input_shaper({.omega_n = kTwoPi * 5.0, .damping_ratio = zeta}, 1e-3, design::EI{.tolerance = 1.001 * most}).status == design::DesignStatus::invalid_parameter);
        }
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 5.0, .damping_ratio = 0.99999999}, 1e-3, design::EI{.tolerance = 1e-300}).success); // an overshoot that underflows
    }

    TEST_CASE("an EI without its tolerance is refused") {
        CHECK(design::input_shaper({.omega_n = kTwoPi * 5.0}, 1e-3, design::EI{.tolerance = 0.05}).status == design::DesignStatus::ok);
        CHECK(design::input_shaper({.omega_n = kTwoPi * 5.0}, 1e-3, design::EI{}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("undersized buffer -> invalid -> pass-through") {
        const auto              art = design::input_shaper({.omega_n = kTwoPi * 0.5, .damping_ratio = 0.0}, 1e-3, design::ZVDD{}); // long delays
        InputShaper<10, double> tiny(art);                                                                                         // 10 samples << needed
        CHECK_FALSE(tiny.valid());
        CHECK(tiny.step(7.0) == doctest::Approx(7.0));
    }

    TEST_CASE("multi-axis: an array of shapers, each axis with its own mode") {
        damp::array<InputShaper<800, double>, 2> shapers{
            InputShaper<800, double>(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{})),
            InputShaper<800, double>(design::input_shaper({.omega_n = kTwoPi * 4.0, .damping_ratio = 0.05}, 1e-3, design::ZV{})),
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
        const auto              art = design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
        InputShaper<800, float> shaper(art.as<float>());
        CHECK(shaper.valid());
        const float u = shaper.step(1.0f);
        CHECK(damp::isfinite(u));
        CHECK(u < 1.0f); // first output is only the first impulse's share
    }

    TEST_CASE("input shaper is constexpr-evaluable") {
        constexpr bool ok = []() consteval {
            auto                     art = design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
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
            CHECK(design::input_shaper({.omega_n = bad, .damping_ratio = 0.1}, 1e-3, design::ZV{}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = bad}, 1e-3, design::ZV{}).status == design::DesignStatus::invalid_parameter);
            CHECK(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.1}, bad, design::ZV{}).status == design::DesignStatus::invalid_sample_time);
            CHECK(design::input_shaper({.omega_n = kTwoPi * 2.0, .damping_ratio = 0.1}, 1e-3, design::EI{.tolerance = bad}).status == design::DesignStatus::invalid_parameter);
        }
        CHECK(design::input_shaper({.omega_n = kTwoPi * 499.0, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success);        // half a period is one sample
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 1001.0, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success); // and here under half of one: no delay left
        CHECK_FALSE(design::input_shaper({.omega_n = kTwoPi * 1e-12, .damping_ratio = 0.0}, 1e-3, design::ZV{}).success);  // a delay past any buffer
    }

    TEST_CASE("a redesign keeps the delay line; one that does not fit changes nothing") {
        constexpr auto kShaper = design::input_shaper({.omega_n = kTwoPi * 5.0, .damping_ratio = 0.05}, 1e-3, design::ZVD{});
        static_assert(kShaper.success);
        InputShaper<kShaper.max_delay()> shaper{kShaper.as<float>()}; // the design sizes the buffer
        REQUIRE(shaper.reset(2.0f));
        CHECK(shaper.set_gains(design::input_shaper({.omega_n = float(kTwoPi * 6.0), .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK(shaper.step(2.0f) == doctest::Approx(2.0f));
        CHECK_FALSE(shaper.set_gains(design::input_shaper({.omega_n = float(kTwoPi * 4.0), .damping_ratio = 0.05f}, 1e-3f, design::ZVD{}))); // longer than the buffer
        CHECK_FALSE(shaper.set_gains(design::input_shaper({.omega_n = 0.0f, .damping_ratio = 0.05f}, 1e-3f, design::ZVD{})));
        CHECK(shaper.valid());
        CHECK(shaper.step(2.0f) == doctest::Approx(2.0f));
    }
}

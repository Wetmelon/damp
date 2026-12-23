// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {
// Run the ESC loop on a static scalar objective J(u); return the converged û.
template<typename Obj>
double seek(const design::ESCResult<double>& art, Obj J, int steps) {
    ExtremumSeekingController<double> esc(art);
    double                            u = esc.input();
    for (int k = 0; k < steps; ++k) {
        u = esc.step(J(u));
    }
    return esc.optimum();
}

/** @brief The angular frequency [rad/s] of @p hz: the cases were written in Hz, as the spec was. */
template<typename T>
constexpr T w(T hz) {
    return T{2} * std::numbers::pi_v<T> * hz;
}
} // namespace

TEST_SUITE("esc") {
    TEST_CASE("synthesize computes coefficients and validates") {
        const auto r = design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0, .type = ExtremumType::Maximize}, 1e-3);
        REQUIRE(r.success);
        CHECK(r.direction == doctest::Approx(1.0));
        CHECK(r.gains.dither_omega == doctest::Approx(2.0 * std::numbers::pi * 50.0));
        CHECK(r.gains.highpass_omega == doctest::Approx(r.gains.dither_omega / 5.0)); // a spec's 0 resolved: the corner in force
        const double hp_alpha = damp::detail::esc_lpf_alpha(r.gains.highpass_omega, r.Ts);
        CHECK(hp_alpha > 0.0);
        CHECK(hp_alpha <= 1.0);

        // Minimize flips the integration direction.
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0, .type = ExtremumType::Minimize}, 1e-3).direction == doctest::Approx(-1.0));

        // Bad specs rejected.
        CHECK_FALSE(design::esc({.dither_amplitude = 0.0, .dither_omega = w(50.0), .gain = 20.0}, 1e-3).success);  // a <= 0
        CHECK_FALSE(design::esc({.dither_amplitude = 0.1, .dither_omega = 0.0, .gain = 20.0}, 1e-3).success);      // freq <= 0
        CHECK_FALSE(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 0.0}, 1e-3).success);   // gain <= 0
        CHECK_FALSE(design::esc({.dither_amplitude = 0.1, .dither_omega = w(600.0), .gain = 20.0}, 1e-3).success); // dither >= Nyquist (500 Hz)
    }

    TEST_CASE("climbs to the maximum of an unknown quadratic map") {
        // J(u) = 5 - 0.5*(u - 2.3)^2, peak at u* = 2.3 (unknown to the ESC).
        const double u_star = 2.3;
        const auto   art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0)}, 1e-3);
        REQUIRE(art.success);
        const double u_opt = seek(art, [&](double u) { return 5.0 - 0.5 * (u - u_star) * (u - u_star); }, 12000);
        CHECK(u_opt == doctest::Approx(u_star).epsilon(0.03)); // within ~3% (plus residual dither)
    }

    TEST_CASE("descends to the minimum when minimizing") {
        const double u_star = -1.5;
        const auto   art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .type = ExtremumType::Minimize, .lowpass_omega = w(8.0), .u_init = 1.0}, 1e-3);
        REQUIRE(art.success);
        const double u_opt = seek(art, [&](double u) { return 2.0 + 0.5 * (u - u_star) * (u - u_star); }, 12000);
        CHECK(u_opt == doctest::Approx(u_star).epsilon(0.05));
    }

    TEST_CASE("the demodulation phase, in degrees, undoes the plant's lag at the dither") {
        // J is read 12 ticks late, 12·360/25 = 172.8° of the 40 Hz dither. Less the high-pass's lead of 11.3°, that is 161.5°.
        const double u_star = 2.3;
        const auto   seek_late = [&](double phase) {
            ExtremumSeekingController<double> esc(design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 30.0, .lowpass_omega = w(8.0), .u_init = 2.0, .demodulation_phase = phase}, 1e-3));
            double                            late[12];
            double                            u = esc.input();
            std::fill(std::begin(late), std::end(late), -0.5 * (u - u_star) * (u - u_star));
            for (int k = 0; k < 12000; ++k) {
                const double J = late[k % 12];
                late[k % 12] = -0.5 * (u - u_star) * (u - u_star);
                u = esc.step(J);
            }
            return esc.optimum();
        };
        CHECK(std::abs(seek_late(161.5) - u_star) < 0.05);
        CHECK(std::abs(seek_late(0.0) - u_star) > 0.5); // the gradient's sign is wrong: û leaves the optimum
    }

    TEST_CASE("tracks a slowly drifting optimum") {
        // u*(t) ramps; the ESC should follow it (online optimization, not one-shot).
        const auto art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 80.0, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0)}, 1e-3);
        REQUIRE(art.success);
        ExtremumSeekingController<double> esc(art);
        double                            u = esc.input();
        double                            u_star = 0.0;
        for (int k = 0; k < 30000; ++k) {
            u_star = 1.0 + 0.5 * (k * 1e-3); // drifts from 1.0 upward
            u = esc.step(-(u - u_star) * (u - u_star));
        }
        CHECK(esc.optimum() == doctest::Approx(u_star).epsilon(0.05)); // tracking, not lagging far
    }

    TEST_CASE("freezes the integrator on a degraded measurement") {
        const auto                        art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0}, 1e-3);
        ExtremumSeekingController<double> esc(art);
        // Converge near the peak first.
        double u = esc.input();
        for (int k = 0; k < 8000; ++k) {
            u = esc.step(5.0 - 0.5 * (u - 2.0) * (u - 2.0));
        }
        const double held = esc.optimum();
        // Now feed garbage with measurement_valid=false: û must not move.
        for (int k = 0; k < 2000; ++k) {
            u = esc.step(1e6 * std::sin(0.01 * k), false);
        }
        CHECK(esc.optimum() == doctest::Approx(held)); // frozen exactly
    }

    TEST_CASE("MPPT wrapper clamps the optimum to its band") {
        // Maximize a "power curve" peaking outside the allowed band -> clamp holds.
        const auto art = design::esc_mppt({.dither_amplitude = 0.02, .dither_omega = w(100.0), .gain = 200.0, .u_init = 0.5}, 1e-4, design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
        REQUIRE(art.success);
        ExtremumSeekingController<double> esc(art);
        double                            u = esc.input();
        for (int k = 0; k < 20000; ++k) {
            u = esc.step(-(u - 1.5) * (u - 1.5)); // optimum at 1.5, above the 0.8 cap
        }
        CHECK(esc.optimum() <= 0.8 + 1e-6); // pinned at the upper limit
        CHECK(esc.optimum() > 0.7);         // and pushed up against it
    }

    TEST_CASE("invalid design is inert; reset restores the initial point") {
        ExtremumSeekingController<double> bad(design::esc({.dither_amplitude = 0.0, .dither_omega = w(50.0), .gain = 1.0}, 1e-3)); // invalid
        CHECK_FALSE(bad.valid());
        CHECK(bad.step(1.0) == doctest::Approx(0.0));

        ExtremumSeekingController<double> esc(design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0), .u_init = 1.0}, 1e-3));
        for (int k = 0; k < 1000; ++k) {
            (void)esc.step(5.0 - 0.5 * (esc.input() - 2.0) * (esc.input() - 2.0));
        }
        esc.reset();
        CHECK(esc.optimum() == doctest::Approx(1.0)); // back to u_init
        CHECK(esc.last_command() == esc.input());
    }

    TEST_CASE("float specialization seeks the maximum") {
        const auto                       art = design::esc({.dither_amplitude = 0.05f, .dither_omega = w(40.0f), .gain = 60.0f, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0f)}, 1e-3f);
        ExtremumSeekingController<float> esc(art.as<float>());
        float                            u = esc.input();
        for (int k = 0; k < 12000; ++k) {
            u = esc.step(5.0f - 0.5f * (u - 1.7f) * (u - 1.7f));
        }
        CHECK(esc.optimum() == doctest::Approx(1.7f).epsilon(0.05));
    }

    TEST_CASE("ESC is constexpr-evaluable") {
        constexpr double u_opt = []() consteval {
            auto                              art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0)}, 1e-3);
            ExtremumSeekingController<double> esc(art);
            double                            u = esc.input();
            for (int k = 0; k < 8000; ++k) {
                u = esc.step(5.0 - 0.5 * (u - 1.0) * (u - 1.0));
            }
            return esc.optimum();
        }();
        static_assert(u_opt > 0.9 && u_opt < 1.1, "ESC must converge at compile time");
        CHECK(u_opt == doctest::Approx(1.0).epsilon(0.05));
    }

    TEST_CASE("dither phasor keeps phase and amplitude over a long run") {
        // Frozen estimator: only the dither advances, so input() − û = a·sin(kωTs).
        constexpr double                  a = 0.1;
        const auto                        art = design::esc({.dither_amplitude = a, .dither_omega = w(50.0), .gain = 20.0, .type = ExtremumType::Maximize}, 1e-3);
        ExtremumSeekingController<double> esc(art);
        constexpr int                     N = 1000000;
        for (int k = 1; k <= N; ++k) {
            (void)esc.step(0.0, false);
        }
        const double phase = std::fmod(2.0 * std::numbers::pi * 50.0 * 1e-3 * N, 2.0 * std::numbers::pi);
        CHECK(esc.input() - esc.optimum() == doctest::Approx(a * std::sin(phase)).epsilon(1e-9).scale(a));

        ExtremumSeekingController<float> escf(art.as<float>());
        float                            peak = 0.0f;
        for (int k = 1; k <= N; ++k) {
            (void)escf.step(0.0f, false);
            if (k > N - 100) { // last few cycles
                peak = std::max(peak, std::abs(escf.input() - escf.optimum()));
            }
        }
        CHECK(peak == doctest::Approx(0.1f).epsilon(1e-4));
    }

    TEST_CASE("ESC: a flagged-bad objective does not leak into the estimate") {
        const auto art = design::esc({.dither_amplitude = 0.1, .dither_omega = w(5.0), .gain = 2.0}, 1e-3);
        REQUIRE(art.success);
        ExtremumSeekingController<double> a(art);
        ExtremumSeekingController<double> b(art);
        auto                              J = [](double u) { return -((u - 1.0) * (u - 1.0)); };
        double                            ua = a.input();
        double                            ub = b.input();
        for (int k = 0; k < 2000; ++k) {
            const bool fault = (k >= 500 && k < 510);
            ua = a.step(fault ? 1e6 : J(ua), !fault); // sensor spike, flagged
            ub = b.step(J(ub), !fault);               // same flag, sane value
        }
        CHECK(a.optimum() == doctest::Approx(b.optimum()).epsilon(1e-12));
    }

    TEST_CASE("ESC refuses NaN and negative corners, naming the cause") {
        const double nan = runtime_nan();
        // A NaN Ts used to pass, and the runtime's dither rotation cos(NaN) emitted NaN forever.
        const auto bad_ts = design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0}, nan);
        CHECK_FALSE(bad_ts.success);
        CHECK(bad_ts.status == design::DesignStatus::invalid_sample_time);
        ExtremumSeekingController<double> inert(bad_ts);
        CHECK_FALSE(inert.valid());
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0}, 0.0).status == design::DesignStatus::invalid_sample_time);

        CHECK(design::esc({.dither_amplitude = nan, .dither_omega = w(50.0), .gain = 20.0}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = nan}, 1e-3).status == design::DesignStatus::invalid_parameter);
        // A negative corner used to mean "no low-pass" or "the default high-pass".
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0, .lowpass_omega = -w(8.0)}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0, .highpass_omega = -w(8.0)}, 1e-3).status == design::DesignStatus::invalid_parameter);
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(600.0), .gain = 20.0}, 1e-3).status == design::DesignStatus::invalid_parameter);
        //! A dither faster than Ts allows was refused with the gains filled in; a refusal ships none.
        const auto fast = design::esc({.dither_amplitude = 0.1, .dither_omega = w(600.0), .gain = 20.0, .u_init = 0.5}, 1e-3);
        CHECK(fast.gains.dither_amplitude == 0.0);
        CHECK(fast.gains.dither_omega == 0.0);
        CHECK(fast.u_init == 0.0);
        CHECK(fast.Ts == 0.0);
    }

    TEST_CASE("ActuatorLimits is a box or the design is refused; it starts û inside and moves at run time") {
        //! lower ≥ upper, or a NaN end, switched the clamp off without a word.
        const double nan = runtime_nan();
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0}, 1e-3, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::esc({.dither_amplitude = 0.1, .dither_omega = w(50.0), .gain = 20.0}, 1e-3, design::ActuatorLimits{.lower = {nan}, .upper = {1.0}}).status == design::DesignStatus::invalid_parameter);

        const auto art = design::esc_mppt({.dither_amplitude = 0.02, .dither_omega = w(100.0), .gain = 200.0, .u_init = 2.0}, 1e-4, design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
        REQUIRE(art.success);
        ExtremumSeekingController<double> esc(art);
        CHECK(esc.optimum() == 0.8); // u_init outside the box starts on it
        auto lim = esc.actuator_limits();
        lim.upper = 0.5; // a rail that moves
        REQUIRE(esc.set_limits(lim));
        CHECK(esc.optimum() == 0.5); // û moves inside at once
        double u = esc.input();
        for (int k = 0; k < 2000; ++k) {
            u = esc.step(-(u - 1.5) * (u - 1.5));
            CHECK(u <= 0.5);
        }
        CHECK(esc.optimum() == 0.5);
        esc.reset();
        CHECK(esc.optimum() == 0.5); // u_init into the box as it stands
    }

    TEST_CASE("the optimum's own limit keeps the dither unclipped; set_limits refuses a limit that is not a box") {
        const double a = 0.02;
        const auto   art = design::esc_mppt({.dither_amplitude = a, .dither_omega = w(100.0), .gain = 200.0, .u_init = 0.5}, 1e-4, design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
        REQUIRE(art.success);
        ExtremumSeekingController<double> esc(art);
        auto                              lim = esc.optimum_limits();
        lim = {.lower = 0.2 + a, .upper = 0.8 - a}; // a dither's amplitude inside
        REQUIRE(esc.set_limits(lim));
        double u = esc.input();
        double lo = 1.0;
        double hi = 0.0;
        for (int k = 0; k < 20000; ++k) {
            u = esc.step(-(u - 1.5) * (u - 1.5)); // optimum above the band
            if (k > 15000) {
                lo = std::min(lo, u);
                hi = std::max(hi, u);
            }
        }
        CHECK(esc.optimum() == doctest::Approx(0.8 - a));
        CHECK(hi - lo == doctest::Approx(2.0 * a).epsilon(1e-3)); // the whole dither, never clipped

        const double nan = runtime_nan();
        for (int end = 0; end < 4; ++end) {
            auto    input = esc.actuator_limits();
            auto    optimum = esc.optimum_limits();
            double* ends[] = {&input.lower[0], &input.upper[0], &optimum.lower[0], &optimum.upper[0]};
            *ends[end] = nan;
            CHECK_FALSE(esc.set_limits(input, optimum));
            CHECK(esc.optimum_limits().upper[0] == 0.8 - a);
            CHECK(esc.actuator_limits().upper[0] == 0.8);
        }
        auto inverted = esc.optimum_limits();
        inverted = {.lower = 0.7, .upper = 0.3};
        CHECK_FALSE(esc.set_limits(inverted));
        CHECK(esc.optimum() == doctest::Approx(0.8 - a)); // nothing changed
    }

    TEST_CASE("track(u) starts the optimum from the input applied, with no stale gradient") {
        //! An operator drove the plant at 1.2 while the law was parked; without a handover it resumed
        //! at its old û and its old gradient.
        const auto art = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .lowpass_omega = w(8.0)}, 1e-3);
        REQUIRE(art.success);
        ExtremumSeekingController<double> esc(art);
        double                            u = esc.input();
        for (int k = 0; k < 3000; ++k) {
            u = esc.step(5.0 - 0.5 * (u - 2.0) * (u - 2.0));
        }
        REQUIRE(esc.gradient() != 0.0);
        for (int k = 0; k < 100; ++k) {
            esc.track(1.2);
        }
        CHECK(esc.optimum() == 1.2);
        CHECK(esc.last_command() == 1.2);
        CHECK(esc.gradient() == 0.0);
        const double first = esc.step(5.0 - 0.5 * (1.2 - 2.0) * (1.2 - 2.0)); // the objective at the input applied
        CHECK(esc.optimum() == 1.2);                                          // the high-pass seeds: no gradient yet
        CHECK(damp::abs(first - 1.2) <= 0.05 + 1e-12);                        // u plus the dither
        u = first;
        for (int k = 0; k < 12000; ++k) {
            u = esc.step(5.0 - 0.5 * (u - 2.0) * (u - 2.0));
        }
        CHECK(esc.optimum() == doctest::Approx(2.0).epsilon(0.03)); // and seeks from there
    }

    TEST_CASE("back_calculate keeps the optimum where a clamp after the law left the input") {
        //! With no way to report a clamp downstream, û climbed past it until the whole dither sat
        //! above the clamp and the objective stopped answering.
        const auto art = design::esc_mppt({.dither_amplitude = 0.02, .dither_omega = w(100.0), .gain = 200.0, .u_init = 0.5}, 1e-4);
        REQUIRE(art.success);
        ExtremumSeekingController<double> told(art);
        ExtremumSeekingController<double> untold(art);
        const auto                        objective = [](double u) { return -(u - 1.5) * (u - 1.5); }; // optimum above the clamp
        const double                      rail = 0.8;
        double                            ua = told.input();
        double                            ub = untold.input();
        for (int k = 0; k < 20000; ++k) {
            ua = damp::min(told.step(objective(ua)), rail);
            told.back_calculate(ua);
            ub = damp::min(untold.step(objective(ub)), rail);
        }
        CHECK(untold.optimum() > rail);
        CHECK(told.optimum() <= rail);
        CHECK(told.optimum() >= rail - (2.0 * 0.02) - 1e-9); // within the dither's swing of it

        //! An input applied as commanded changes nothing: the two are one run.
        ExtremumSeekingController<double> plain(art);
        ExtremumSeekingController<double> echoed(art);
        double                            up = plain.input();
        double                            ue = echoed.input();
        for (int k = 0; k < 2000; ++k) {
            up = plain.step(-(up - 0.6) * (up - 0.6));
            ue = echoed.step(-(ue - 0.6) * (ue - 0.6));
            echoed.back_calculate(ue);
        }
        CHECK(within_ulps(echoed.optimum(), plain.optimum(), 64.0, 1.0)); // two inlined copies of the tick: to rounding, carried over the run

        //! After track(u) the command that went out is u, not û + dither: reporting it applied as
        //! tracked moves nothing, where back_calculate read input() and pulled û by the dither.
        ExtremumSeekingController<double> tracked(art);
        for (int k = 0; k < 37; ++k) {
            static_cast<void>(tracked.step(-(tracked.input() - 0.6) * (tracked.input() - 0.6))); // a dither phase away from 0
        }
        tracked.track(0.55);
        REQUIRE(tracked.input() != 0.55);
        tracked.back_calculate(0.55);
        CHECK(tracked.optimum() == 0.55);
    }

    TEST_CASE("Law of an extremum-seeking design runs the same law") {
        static constexpr auto             kMppt = design::esc_mppt({.dither_amplitude = 0.02, .dither_omega = w(100.0), .gain = 200.0, .u_init = 0.5}, 1e-4, design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
        Law<kMppt, double>::Tunable       law;
        ExtremumSeekingController<double> held{kMppt};
        double                            ul = law.input();
        double                            uh = held.input();
        for (int k = 0; k < 500; ++k) {
            ul = law.step(-(ul - 0.6) * (ul - 0.6));
            uh = held.step(-(uh - 0.6) * (uh - 0.6));
        }
        CHECK(ul == doctest::Approx(uh).epsilon(1e-12)); // two inlined copies of the tick: a few ulps
        CHECK(law.actuator_limits().upper[0] == 0.8);
    }
}

namespace {
inline constexpr auto kSeek = design::esc({.dither_amplitude = 0.05, .dither_omega = w(40.0), .gain = 60.0, .type = ExtremumType::Maximize, .lowpass_omega = w(8.0), .u_init = 1.0}, 1e-3);

/** @brief A law whose gains set_gains changes at run time. */
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief J(u) = 5 − 0.5(u − 2.3)², its peak at u* = 2.3. */
double peaked(double u) {
    return 5.0 - (0.5 * (u - 2.3) * (u - 2.3));
}
} // namespace

TEST_SUITE("esc: set_gains") {
    TEST_CASE("gains() reads the design's, the high-pass corner resolved; set_gains of the same gains changes nothing") {
        ExtremumSeekingController<double> esc{kSeek};
        const auto                        g = esc.gains();
        CHECK(g.dither_amplitude == 0.05);
        CHECK(g.dither_omega == doctest::Approx(w(40.0)));
        CHECK(g.gain == 60.0);
        CHECK(g.highpass_omega == doctest::Approx(w(40.0) / 5.0)); // the spec's 0: ω/5
        CHECK(g.lowpass_omega == doctest::Approx(w(8.0)));
        CHECK(esc.sample_time() == 1e-3);

        ExtremumSeekingController<double> same{kSeek};
        double                            ua = esc.input();
        double                            ub = same.input();
        for (int k = 0; k < 3000; ++k) {
            if (k == 1500) {
                REQUIRE(esc.set_gains(esc.gains())); // nothing to change: the state is kept, the run goes on as it was
            }
            ua = esc.step(peaked(ua));
            ub = same.step(peaked(ub));
        }
        CHECK(esc.optimum() == doctest::Approx(same.optimum()).epsilon(1e-12));
    }

    TEST_CASE("a new dither amplitude keeps û and the dither's phase: the input steps by Δa·sin φ") {
        ExtremumSeekingController<double> esc{kSeek};
        double                            u = esc.input();
        for (int k = 0; k < 37; ++k) { // partway into a dither period: sin φ away from 0
            u = esc.step(peaked(u));
        }
        const double uhat = esc.optimum();
        const double ripple = esc.input() - uhat; // a·sin φ
        REQUIRE(std::abs(ripple) > 1e-3);
        auto g = esc.gains();
        g.dither_amplitude = 0.01;
        REQUIRE(esc.set_gains(g));
        CHECK(esc.optimum() == uhat);                                                        // no jump in û
        CHECK(esc.input() - uhat == doctest::Approx(ripple * (0.01 / 0.05)).epsilon(1e-12)); // the same phase, the new amplitude
        CHECK(esc.gains().dither_amplitude == 0.01);
    }

    TEST_CASE("a new dither frequency, gain and corners: û is kept and the law still finds the peak") {
        ExtremumSeekingController<double> esc{kSeek};
        double                            u = esc.input();
        for (int k = 0; k < 4000; ++k) {
            u = esc.step(peaked(u));
        }
        const double uhat = esc.optimum();
        const auto   g = design::ESCGains<double>{.dither_amplitude = 0.04, .dither_omega = w(25.0), .gain = 80.0, .highpass_omega = 0.0, .lowpass_omega = w(5.0)};
        REQUIRE(esc.set_gains(g));
        CHECK(esc.optimum() == uhat);
        CHECK(esc.gains().highpass_omega == doctest::Approx(w(25.0) / 5.0)); // 0 is ω/5, as design::esc takes it
        CHECK(esc.gains().dither_omega == doctest::Approx(w(25.0)));
        for (int k = 0; k < 30000; ++k) {
            u = esc.step(peaked(u));
        }
        CHECK(esc.optimum() == doctest::Approx(2.3).epsilon(0.03)); // within ~3%, as from the design's gains
    }

    TEST_CASE("set_gains refuses a gain out of its domain and changes nothing") {
        ExtremumSeekingController<double> esc{kSeek};
        double                            u = esc.input();
        for (int k = 0; k < 100; ++k) {
            u = esc.step(peaked(u));
        }
        const auto   held = esc.gains();
        const double uhat = esc.optimum();
        const double input = esc.input();
        const double nan = runtime_nan();
        auto         bad = held;
        bad.dither_amplitude = 0.0;
        CHECK_FALSE(esc.set_gains(bad));
        bad = held;
        bad.dither_omega = w(200.0); // 5 samples per period at 1 kHz: fewer than 8
        CHECK_FALSE(esc.set_gains(bad));
        bad = held;
        bad.gain = -1.0;
        CHECK_FALSE(esc.set_gains(bad));
        bad = held;
        bad.highpass_omega = -1.0;
        CHECK_FALSE(esc.set_gains(bad));
        bad = held;
        bad.lowpass_omega = nan;
        CHECK_FALSE(esc.set_gains(bad));
        bad = held;
        bad.gain = nan;
        CHECK_FALSE(esc.set_gains(bad));
        CHECK(esc.gains().dither_amplitude == held.dither_amplitude);
        CHECK(esc.gains().dither_omega == held.dither_omega);
        CHECK(esc.gains().gain == held.gain);
        CHECK(esc.gains().lowpass_omega == held.lowpass_omega);
        CHECK(esc.optimum() == uhat);
        CHECK(esc.input() == input);

        ExtremumSeekingController<double> inert; // no design: no T_s to compute the coefficients at
        CHECK_FALSE(inert.set_gains(held));
    }
}

TEST_SUITE("ESC Law") {
    TEST_CASE("Law<kRes, T>::Tunable of a constexpr extremum-seeking design: its gains members, retuned with set_gains") {
        //! The Law is the ExtremumSeekingController with its gains members and the actuator limit its
        //! design gives, and ::Dense is the runtime with every limit held.
        static_assert(std::is_same_v<Law<kSeek, float>::Dense, ExtremumSeekingController<float>>);
        static_assert(sizeof(Law<kSeek, float>::Tunable) <= sizeof(ExtremumSeekingController<float>));
        static_assert(Retunable<Law<kSeek, float>::Tunable>);

        static constinit Law<kSeek, float>::Tunable       law;
        static constinit ExtremumSeekingController<float> same{kSeek};
        float                                             ul = law.input();
        float                                             us = same.input();
        for (int k = 0; k < 1000; ++k) {
            ul = law.step(static_cast<float>(peaked(static_cast<double>(ul))));
            us = same.step(static_cast<float>(peaked(static_cast<double>(us))));
            CHECK(ul == doctest::Approx(us).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and û integrates it
        }
        //! set_gains takes a new dither and keeps the optimum; a negative amplitude is refused, nothing changed.
        const float uhat = law.optimum();
        auto        g = law.gains();
        g.dither_amplitude = 0.02f;
        REQUIRE(law.set_gains(g));
        CHECK(law.gains().dither_amplitude == 0.02f);
        CHECK(law.optimum() == uhat);
        auto bad = g;
        bad.dither_amplitude = -1.0f;
        CHECK_FALSE(law.set_gains(bad));
        CHECK(law.gains().dither_amplitude == 0.02f);
    }

    TEST_CASE("Law<kRes, T> of a constexpr extremum-seeking design: the rotation, the filters' coefficients and k·Ts constants of the type") {
        //! The dither's amplitude and rotation, the demodulation's, the filters' coefficients, ±k·T_s,
        //! û₀ and T_s are the type's: the Law stores only the optimum, the dither's phasor, the
        //! filters' memory and the limits, and it has no set_gains.
        static_assert(sizeof(Law<kSeek, float>) < sizeof(ExtremumSeekingController<float>));
        static_assert(!Retunable<Law<kSeek, float>>);
        static_assert(Retunable<ExtremumSeekingController<float>>);

        static constinit Law<kSeek, float>                law;
        static constinit ExtremumSeekingController<float> same{kSeek}; // the rotation computed at compile time, as the Law's is
        CHECK(law.valid());
        CHECK(law.gains().gain == 60.0f);
        CHECK(law.sample_time() == 1e-3f);
        float ul = law.input();
        float us = same.input();
        for (int k = 0; k < 4000; ++k) {
            ul = law.step(static_cast<float>(peaked(static_cast<double>(ul))));
            us = same.step(static_cast<float>(peaked(static_cast<double>(us))));
            CHECK(ul == doctest::Approx(us).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and û integrates it
        }
        //! Its limits are constants of the type, as its gains are: read, and not set. kSeek gives
        //! none, so it reads them unbounded and clamps nothing; the runtime with members takes them.
        static_assert(ReadsLimits<Law<kSeek, float>> && !HoldsLimits<Law<kSeek, float>>);
        auto input = law.actuator_limits();
        auto optimum = law.optimum_limits();
        CHECK(input.upper[0] == damp::numeric_limits<float>::max());
        CHECK(optimum.upper[0] == damp::numeric_limits<float>::max());
        input.upper = 1.5f;
        optimum.upper = 1.5f;
        ExtremumSeekingController<float> held{kSeek};
        CHECK(held.set_limits(input, optimum));
        // law = ExtremumSeekingController<float>{kSeek}; // ill-formed: nothing replaces the type's gains (ConstantLaw::operator=)
        //! Its state carries over to a ::Dense, which retunes.
        Law<kSeek, float>::Dense copied{law};
        CHECK(copied.valid());
        CHECK(copied.optimum() == law.optimum());
        CHECK(copied.input() == law.input());
        for (int k = 0; k < 100; ++k) {
            const float J = static_cast<float>(peaked(static_cast<double>(law.input())));
            const auto  a = copied.step(J);
            const auto  b = law.step(J);
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the law's memory carries it on
        }
        auto g = copied.gains();
        g.dither_amplitude = 0.02f;
        CHECK(copied.set_gains(g));
    }
}

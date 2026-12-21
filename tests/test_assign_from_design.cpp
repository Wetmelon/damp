// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// One construction path for the non-LQ runtimes: a design result in any scalar converts
// implicitly (`Law law = res;`), the runtime type deduces from the result, and
// `static constinit` deploys a double design without an explicit .as<float>().

#include <numbers>
#include <type_traits>

#include "damp/controllers/adrc.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/excitation/chirp.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/lowpass.hpp"
#include "damp/matrix/core.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 1e-3;

// Double designs, deployed in float below with no .as<float>().
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs);
constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, kTs);
constexpr auto kEso = design::eso<2>({.wo = 50.0, .b0 = 1.0}, kTs);
constexpr auto kSmc = design::smc({.lambda = 10.0, .k = 8.0, .b0 = 1.0}, kTs);
constexpr auto kStsmc = design::stsmc({.disturbance_bound = 4.0, .b0 = 1.0, .lambda = 10.0}, kTs);
constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.5}, kTs, design::InputDelay<8>{0.005});
constexpr auto kPr = design::pr({.Kp = 0.0, .Ki = 10.0, .w0 = 2.0 * std::numbers::pi * 50.0, .wc = 6.0}, kTs);
constexpr auto kLead = design::lead({.phase_max = 0.6, .wc = 20.0}, kTs);
constexpr auto kEsc = design::esc({.dither_amplitude = 0.1, .dither_omega = 2.0 * std::numbers::pi * 50.0, .gain = 20.0}, kTs);
constexpr auto kRep = design::repetitive({.w0 = 2.0 * std::numbers::pi * 50.0}, kTs);
constexpr auto kLowPass = design::lowpass<2>({.cutoff = 50.0}, kTs);
constexpr auto kNotch = design::notch({.center = 50.0, .Q = 2.0}, kTs);
constexpr auto kHighPass = design::highpass_1st({.cutoff = 5.0}, kTs);
constexpr auto kChirp = design::chirp(design::ChirpSpec<double>{.amplitude = 1.0, .f_start_hz = 1.0, .f_end_hz = 10.0, .duration = 1.0}, kTs);
constexpr auto kObserver = design::observer(
    StateSpace{
        .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},
        .B = Matrix{{0.005}, {0.1}},
        .C = Matrix{{1.0, 0.0}},
        .Ts = 0.1,
    },
    design::ObserverPoles{0.3, 0.4}
);

static constinit PIDController<float>                                               pid = kPid;
static constinit ADRCController<2, float>                                           adrc = kAdrc;
static constinit ESO<2, float>                                                      eso = kEso;
static constinit SMCController<float>                                               smc = kSmc;
static constinit STSMCController<float>                                             stsmc = kStsmc;
static constinit SmithPredictor<8, float>                                           smith = kSmith;
static constinit PRController<float>                                                pr = kPr;
static constinit LeadLagController<float>                                           lead = kLead;
static constinit ExtremumSeekingController<float>                                   esc = kEsc;
static constinit RepetitiveController<64, float, 0>                                 rep = kRep;
static constinit LowPass<2, float>                                                  lowpass = kLowPass;
static constinit Biquad<float>                                                      notch = kNotch;
static constinit FirstOrderSection<float>                                           highpass = kHighPass;
static constinit Chirp<float>                                                       chirp = kChirp;
static constinit FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float> observer = kObserver;

} // namespace

TEST_SUITE("assign from design") {
    TEST_CASE("a double design converts into a float runtime under constinit") {
        CHECK(pid.gains().Kp == doctest::Approx(2.0f));
        CHECK(observer.valid());
        CHECK(static_cast<double>(lowpass.step(1.0f)) == doctest::Approx(kLowPass.sections[0].b0).epsilon(1e-6));
        CHECK(static_cast<double>(highpass.step(1.0f)) == doctest::Approx(kHighPass.b0).epsilon(1e-6));
        CHECK(static_cast<double>(notch.step(1.0f)) == doctest::Approx(kNotch.b0).epsilon(1e-6));
        const Chirp chirp_d{kChirp}; // deduces Chirp<double>
        static_assert(std::is_same_v<std::remove_const_t<decltype(chirp_d)>, Chirp<double>>);
        CHECK(static_cast<double>(chirp.step(0.25f)) == doctest::Approx(chirp_d.step(0.25)).epsilon(1e-5));
        CHECK(eso.valid());
        (void)adrc;
        (void)smc;
        (void)stsmc;
        CHECK(smith.valid());
        (void)pr;
        (void)lead;
        (void)esc;
        (void)rep;
    }

    TEST_CASE("the runtime type deduces from the result's scalar") {
        PIDController             pd{kPid};
        ADRCController            ad{kAdrc};
        ESO                       es{kEso};
        SMCController             sd{kSmc};
        STSMCController           td{kStsmc};
        SmithPredictor            sp{kSmith};
        PRController              prd{kPr};
        LeadLagController         ld{kLead};
        ExtremumSeekingController ed{kEsc};
        LowPass                   lp{kLowPass};
        Biquad                    bq{kNotch};
        FirstOrderSection         hp{kHighPass};
        FixedGainObserver         ob{kObserver};
        static_assert(std::is_same_v<decltype(pd), PIDController<double>>);
        static_assert(std::is_same_v<decltype(ad), ADRCController<2, double>>);
        static_assert(std::is_same_v<decltype(es), ESO<2, double>>);
        static_assert(std::is_same_v<decltype(sd), SMCController<double>>);
        static_assert(std::is_same_v<decltype(td), STSMCController<double>>);
        static_assert(std::is_same_v<decltype(sp), SmithPredictor<8, double>>);
        static_assert(std::is_same_v<decltype(prd), PRController<double>>);
        static_assert(std::is_same_v<decltype(ld), LeadLagController<double>>);
        static_assert(std::is_same_v<decltype(ed), ExtremumSeekingController<double>>);
        static_assert(std::is_same_v<decltype(lp), LowPass<2, double>>);
        static_assert(std::is_same_v<decltype(bq), Biquad<double>>);
        static_assert(std::is_same_v<decltype(hp), FirstOrderSection<double>>);
        static_assert(std::is_same_v<decltype(ob), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
        CHECK(pd.gains().Kp == doctest::Approx(2.0));
    }

    TEST_CASE("if (result) reads a design result's success") {
        constexpr StateSpace plant{
            .A = Matrix{{0.95}},
            .B = Matrix{{1.0}},
            .C = Matrix{{1.0}},
            .G = Matrix{{1.0}},
            .H = Matrix{{1.0}},
            .Ts = 1.0,
        };

        const auto lqr = design::state_feedback(plant, design::LQRCost{.Q = Matrix{{1.0}}, .R = Matrix{{0.1}}});
        const auto lqr_bad = design::state_feedback(plant, design::LQRCost{.Q = Matrix{{-1.0}}, .R = Matrix{{0.1}}}); // Q not PSD
        REQUIRE(lqr.success);
        REQUIRE_FALSE(lqr_bad.success);
        CHECK(static_cast<bool>(lqr));
        CHECK_FALSE(static_cast<bool>(lqr_bad));

        const auto kalman = design::kalman(plant, design::KalmanNoise{.Q = Matrix{{0.1}}, .R = Matrix{{0.25}}});
        REQUIRE(kalman.success);
        CHECK(static_cast<bool>(kalman));
        CHECK_FALSE(static_cast<bool>(decltype(kalman){}));

        constexpr auto pid = design::pid(design::FOPDT{.K = 1.0, .L = 0.5, .tau = 2.0}, kTs, design::SIMC{.tau_c = 0.5});
        static_assert(pid); // contextual conversion under constant evaluation
        static_assert(!design::pid(design::FOPDT{.K = 0.0, .L = 0.5, .tau = 2.0}, kTs, design::SIMC{.tau_c = 0.5}));

        const auto mpc = design::mpc<4, 2>(plant, design::MPCCost{}, design::TrackedOutputs{});
        REQUIRE(mpc.success);
        CHECK(static_cast<bool>(mpc));
        CHECK_FALSE(static_cast<bool>(decltype(mpc){}));

        int designed = 0;
        if (lqr) {
            ++designed;
        }
        if (kalman) {
            ++designed;
        }
        if (pid) {
            ++designed;
        }
        if (mpc) {
            ++designed;
        }
        if (lqr_bad) {
            ++designed;
        }
        CHECK(designed == 4);
    }

    TEST_CASE("a refused design is not a constant-evaluated runtime") {
        // A refused cutoff: the conversion compiles at run time (zero taps) but not under constant
        // evaluation, where the constructor calls refuse_failed_design(). That half cannot be a
        // static_assert (the constructor exists; only its evaluation is ill-formed):
        // static constinit LowPass<1, float> refused{design::lowpass<1>({.cutoff = 0.0}, kTs)}; // ill-formed
        static_assert(!design::lowpass<1>({.cutoff = 0.0}, kTs).success);
        LowPass<1, float> lp = design::lowpass<1>({.cutoff = 0.0}, kTs);
        CHECK(lp.step(1.0f) == 0.0f);
    }
}

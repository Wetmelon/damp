// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_smith_predictor.cpp
 * @brief Smith predictor: design, L=0 equivalence to PID, dead-time closed loop,
 *        a fraction of a sample of delay, custom SisoLaw primary, handover
 */

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/filters/delay.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

/// ZOH first-order plant step: x <- a x + b u, y = x (before update)
struct FirstOrderPlant {
    double a{};
    double b{};
    double x{0.0};

    double step(double u) {
        const double y = x;
        x = (a * x) + (b * u);
        return y;
    }

    void reset() { x = 0.0; }
};

/// First-order + pure delay plant (FOPDT discrete)
template<size_t MaxD>
struct FopdtPlant {
    FirstOrderPlant     fo{};
    Delay<MaxD, double> delay{};
    size_t              d{0};

    void init(double K, double tau, double L, double Ts) {
        fo.a = std::exp(-Ts / tau);
        fo.b = K * (1.0 - fo.a);
        d = static_cast<size_t>((L / Ts) + 0.5);
        REQUIRE(delay.set_delay(d));
        reset();
    }

    double step(double u) {
        // Delay-free FO steps on u; measurement is delayed output
        const double y_undelayed = fo.step(u);
        return delay.step(y_undelayed);
    }

    void reset() {
        fo.reset();
        delay.reset();
    }
};

/// Minimal custom primary to prove Primary is not PID-only: a proportional law on the SISO contract
struct ProportionalPrimary {
    double            k{1.0};
    Bounds<1, double> lim{};
    double            u_cmd{0.0};

    [[nodiscard]] constexpr double step(double r, double y) {
        u_cmd = lim.saturate(k * (r - y));
        return u_cmd;
    }

    constexpr void back_calculate(double /*u_sat*/, double /*u_ff*/ = 0.0) {}

    constexpr void track(double u, double /*r*/, double /*y*/) { u_cmd = u; }

    /// Its limits, the command's, as a design's option
    [[nodiscard]] constexpr design::ActuatorLimits<> actuator_limits() const { return {.lower = lim.lower(0), .upper = lim.upper(0)}; }

    [[nodiscard]] constexpr bool set_limits(const design::ActuatorLimits<>& l) {
        const Bounds<1, double> box{.lower = {l.lower[0]}, .upper = {l.upper[0]}};
        if (!box.valid()) {
            return false;
        }
        lim = box;
        return true;
    }

    [[nodiscard]] constexpr double last_command() const { return u_cmd; }

    [[nodiscard]] constexpr bool valid() const { return true; }


    constexpr void reset() { u_cmd = 0.0; }
};

/// The Smith predictor as it stood before its model ran on the delayed command: the delay-free FO
/// model x and a Delay line of its output. The oracle for the rebuilt law.
template<size_t MaxDelay, typename Primary>
struct LegacySmith {
    Primary                 primary{};
    Delay<MaxDelay, double> delay{};
    double                  a{0.0};
    double                  b{0.0};
    double                  x{0.0};

    LegacySmith(const Primary& c, double a_, double b_, size_t d) : primary(c), a(a_), b(b_) { REQUIRE(delay.set_delay(d)); }

    double step(double r, double y) {
        const double y_hat = x;
        const double y_delayed = delay.step(y_hat);
        const double u = primary.step(r, y + y_hat - y_delayed);
        x = (a * x) + (b * u);
        return u;
    }
};

/// Largest |u_new − u_old| over @p N ticks of the rebuilt and the legacy law, each in closed loop
/// with its own copy of the FOPDT plant (K, τ, L at Ts), reference steps at 0 and N/2.
template<size_t MaxD, typename Primary>
double max_command_gap(const Primary& c, double K, double tau, double L, double Ts, size_t N) {
    const auto res = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<MaxD>{L});
    REQUIRE(res.success);
    const double                          a = std::exp(-Ts / tau);
    const double                          b = K * (1.0 - a);
    const auto                            d = static_cast<size_t>((L / Ts) + 0.5);
    SmithPredictor<MaxD, double, Primary> rebuilt(c, res);
    LegacySmith<MaxD + 1, Primary>        legacy(c, a, b, d);
    FopdtPlant<MaxD + 1>                  plant_new{};
    FopdtPlant<MaxD + 1>                  plant_old{};
    plant_new.init(K, tau, L, Ts);
    plant_old.init(K, tau, L, Ts);
    double y_new = 0.0;
    double y_old = 0.0;
    double gap = 0.0;
    for (size_t k = 0; k < N; ++k) {
        const double r = (k < N / 2) ? 1.0 : -0.5;
        const double u_new = rebuilt.step(r, y_new);
        const double u_old = legacy.step(r, y_old);
        gap = std::max(gap, std::abs(u_new - u_old));
        y_new = plant_new.step(u_new);
        y_old = plant_old.step(u_old);
    }
    return gap;
}

static_assert(SisoLaw<ProportionalPrimary, double>);
static_assert(SisoLaw<SmithPredictor<8, double>, double>);
static_assert(SisoLaw<SmithPredictor<8, float, PIController<float>>, float>);
static_assert(SisoLaw<SmithPredictor<8, double, ProportionalPrimary>, double>);

/// A P primary, which has no integral to preload, with a Handover and without; the first about a point, u_op = 3 and y_op = 0.5, too
constexpr double                         kFade = 1.0; // [s]
constexpr double                         kFadeTs = 0.05;
constexpr design::FOPDT                  kFadeModel{.K = 1.0, .tau = 1.0};
constexpr design::InputDelay<16, double> kFadeDelay{0.5};
constexpr design::Parallel               kP{.Kp = 2.0};
constexpr auto                           kFaded = design::smith_predictor(kFadeModel, kFadeTs, kFadeDelay, kP, design::Handover{.fade_time = kFade});
constexpr auto                           kUnfaded = design::smith_predictor(kFadeModel, kFadeTs, kFadeDelay, kP);
constexpr auto                           kFadedAbout = design::smith_predictor(
    kFadeModel, kFadeTs, kFadeDelay, kP, design::Handover{.fade_time = kFade}, design::OperatingPoint{.x = {}, .u = {3.0}, .y = {0.5}}
);
static_assert(kFaded && kUnfaded && kFadedAbout);
static_assert(std::is_same_v<std::remove_cvref_t<decltype(kUnfaded)>, design::SmithPredictorResult<double, 16>>); // without one it is the type it was
static_assert(sizeof(Law<kFaded, float>) > sizeof(Law<kUnfaded, float>));                                         // the mismatch and its flag
static_assert(design::smith_predictor(kFadeModel, kFadeTs, kFadeDelay, design::SIMC{.tau_c = 0.5}, design::Handover{.fade_time = kFade}));
static_assert(design::smith_predictor(kFadeModel, kFadeTs, kFadeDelay, kP, design::Handover{}).status == design::DesignStatus::invalid_parameter);

/// @p smith, whose primary is kP about @p u_op, tracks an input at a fixed (r, y): its next command is that input, and what the
/// command holds beyond the primary's own on the prediction then decays by exp(−Ts/fade_time) a tick
template<typename T, typename Smith>
void check_smith_fade(Smith smith, T u_op) {
    const T r{1};
    const T y = static_cast<T>(0.25);
    const T tracked{4};
    for (int k = 0; k < 40; ++k) {
        smith.track(tracked, r, y);
    }
    const T decay = static_cast<T>(std::exp(-kFadeTs / kFade));
    T       e{0};
    for (int k = 0; k < 200; ++k) {
        const T own = u_op + (static_cast<T>(kP.Kp) * (r - (y + (smith.model_output() - smith.delayed_model_output()))));
        const T u = smith.step(r, y);
        e = (k == 0) ? tracked - own : e * decay;
        CHECK(within_ulps(u, own + e, T{64}, damp::abs(own) + damp::abs(e) + T{4}));
        if (k == 0) {
            CHECK(within_ulps(u, tracked, T{16}, tracked + damp::abs(own)));
            CHECK(damp::abs(e) > static_cast<T>(0.1)); // there is something to fade
        }
    }
    CHECK(damp::abs(e) < static_cast<T>(1e-3));
}

} // namespace

TEST_SUITE("Smith Predictor") {

    TEST_CASE("design::smith_predictor packs the FO model, the delay and a PI on the delay-free plant") {
        constexpr double K = 1.0;
        constexpr double tau = 5.0;
        constexpr double L = 2.0;
        constexpr double Ts = 0.1;
        constexpr double tau_c = 2.0;

        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<20>{L}, design::SIMC{.tau_c = tau_c});
        static_assert(sp.success);
        static_assert(sp.delay_samples == 20); // 2.0/0.1
        static_assert(sp.b_stale == 0.0);      // whole samples

        const double a_ref = std::exp(-Ts / tau);
        const double b_ref = K * (1.0 - a_ref);
        CHECK(sp.a == doctest::Approx(a_ref).epsilon(1e-12));
        CHECK(sp.b == doctest::Approx(b_ref).epsilon(1e-12));
        CHECK(sp.b_fresh == sp.b);
        CHECK(sp.delay == L);
        CHECK(sp.pid.Ts == doctest::Approx(Ts));
        CHECK(sp.pid.gains.Kp > 0.0);
        CHECK(sp.pid.gains.Ki > 0.0); // PI from SIMC

        // SIMC on the delay-free plant, the hold's half period its dead time: Kp = tau / (K (tau_c + Ts/2)). The packed PIDResult carries the
        // continuous gains and Ts (the discrete Ki·Ts is the runtime's).
        const auto cont = design::pid(design::FOPDT{.K = K, .L = 0.0, .tau = tau}, Ts, design::SIMC{.tau_c = tau_c}).gains;
        CHECK(sp.pid.gains.Kp == doctest::Approx(cont.Kp));
        CHECK(sp.pid.gains.Ki == doctest::Approx(cont.Ki));
        CHECK(sp.pid.gains.Kp == doctest::Approx(tau / (K * (tau_c + (0.5 * Ts)))));

        // Without a rule: SIMC's PI with τ_c = τ, as the old τ_c ≤ 0 default.
        constexpr auto by_default = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<20>{L});
        CHECK(by_default.pid.gains.Kp == doctest::Approx(tau / (K * (tau + (0.5 * Ts)))));

        // SIMC with τ_c left out: the plant's dead time, the delay and the hold's half period, as design::pid takes it.
        constexpr auto left_out = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<20>{L}, design::SIMC{});
        constexpr auto given = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<20>{L}, design::SIMC{.tau_c = L + (0.5 * Ts)});
        static_assert(left_out.success && left_out.pid.gains.Kp == given.pid.gains.Kp && left_out.pid.gains.Ki == given.pid.gains.Ki);

        // It holds with a real delay half again the modeled one; the fastest loop the period allows does not at a tenth more.
        const auto with_margin = [&](design::SIMC<double> rule, double extra) {
            return design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<20>{L}, rule, design::Require{.delay_margin = extra});
        };
        CHECK(with_margin(design::SIMC{}, 0.5 * L).success);
        CHECK(with_margin(design::SIMC{.tau_c = 0.5 * Ts}, 0.1 * L).status == design::DesignStatus::margins_not_met);
    }

    TEST_CASE("the design refuses a non-physical plant, a dead time in the model, and a delay past N·Ts") {
        CHECK_FALSE(design::smith_predictor(design::FOPDT{.K = 0.0, .tau = 5.0}, 0.1, design::InputDelay<16>{1.0}).success);
        CHECK_FALSE(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.0}, 0.1, design::InputDelay<16>{1.0}).success);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, 0.0, design::InputDelay<16>{1.0}).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, 0.1, design::InputDelay<16>{-1.0}).status == design::DesignStatus::invalid_parameter);
        //! The dead time is the InputDelay's: an FOPDT that carries one too is refused, not added.
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .L = 1.0, .tau = 5.0}, 0.1, design::InputDelay<16>{1.0}).status == design::DesignStatus::invalid_parameter);
        //! N delay states hold N·Ts: θ = 0.8 fits N = 8 at 0.1 s, θ = 0.9 does not.
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.1, design::InputDelay<8>{0.8}, design::SIMC{.tau_c = 1.0}).success);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.1, design::InputDelay<8>{0.9}, design::SIMC{.tau_c = 1.0}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("as<float> preserves success, the delay and N") {
        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 3.0}, 0.05, design::InputDelay<32>{1.5}, design::SIMC{.tau_c = 1.0});
        static_assert(sp.success);
        constexpr auto spf = sp.as<float>();
        static_assert(spf.success);
        static_assert(spf.delay_samples == sp.delay_samples);
        static_assert(std::is_same_v<decltype(spf), const design::SmithPredictorResult<float, 32>>);
        CHECK(static_cast<double>(spf.a) == doctest::Approx(sp.a).epsilon(1e-6));
    }

    TEST_CASE("gains you have as the primary: Parallel, with the PID's options") {
        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, 0.1, design::InputDelay<10>{1.0}, design::Parallel{.Kp = 2.0, .Ki = 0.4}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
        static_assert(sp.success);
        CHECK(sp.pid.gains.Kp == doctest::Approx(2.0));
        CHECK(sp.pid.gains.Ki == doctest::Approx(0.4)); // continuous, at sp.pid.Ts = 0.1
        CHECK(sp.pid.Ts == doctest::Approx(0.1));
        CHECK(sp.pid.limits.actuator.upper(0) == 1.0);
        CHECK(sp.delay_samples == 10);
        SmithPredictor smith{sp};
        CHECK(smith.actuator_limits().upper[0] == 1.0); // the primary's limits are the predictor's
        CHECK(smith.step(10.0, 0.0) == 1.0);
    }

    TEST_CASE("L=0 Smith predictor matches bare PI on FO plant") {
        constexpr double K = 1.0;
        constexpr double tau = 2.0;
        constexpr double Ts = 0.05;
        constexpr double tau_c = 1.0;

        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<8>{0.0}, design::SIMC{.tau_c = tau_c});
        static_assert(sp.success);
        static_assert(sp.delay_samples == 0);

        SmithPredictor<8, double> smith(sp);
        PIController<double>      bare(sp.pid);

        FirstOrderPlant plant{.a = sp.a, .b = sp.b, .x = 0.0};
        FirstOrderPlant plant_bare{.a = sp.a, .b = sp.b, .x = 0.0};

        constexpr double r = 1.0;
        constexpr size_t N = 400;
        double           max_diff = 0.0;
        double           y = 0.0;
        double           y_bare = 0.0;
        for (size_t k = 0; k < N; ++k) {
            const double u = smith.step(r, y);
            const double u_b = bare.step(r, y_bare);
            max_diff = std::max(max_diff, std::abs(u - u_b));
            y = plant.step(u);
            y_bare = plant_bare.step(u_b);
        }

        // With L=0, y_pred = y so the primary PI is identical; model path cancels.
        CHECK(max_diff < 1e-9);
        CHECK(std::abs(y - r) < 0.05); // settled near setpoint
    }

    TEST_CASE("with dead time Smith tracks better than aggressive bare PI") {
        // Plant: G(s) = e^{-3s}/(s+1). PI designed for the delay-free plant with
        // tight tau_c; raw feedback of the delayed measurement is poorly damped,
        // while Smith restores the delay-free loop (output still waits ~L).
        constexpr double K = 1.0;
        constexpr double tau = 1.0;
        constexpr double L = 3.0;
        constexpr double Ts = 0.05;
        constexpr double tau_c = 0.5; // aggressive on the FO plant alone

        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<128>{L}, design::SIMC{.tau_c = tau_c});
        REQUIRE(sp.success);
        REQUIRE(sp.delay_samples == 60);

        SmithPredictor       smith(sp);
        PIController<double> bare(sp.pid);
        static_assert(std::is_same_v<decltype(smith), SmithPredictor<128, double>>);

        FopdtPlant<128> plant_s{};
        FopdtPlant<128> plant_b{};
        plant_s.init(K, tau, L, Ts);
        plant_b.init(K, tau, L, Ts);

        constexpr double r = 1.0;
        constexpr size_t N = 800; // 40 s
        double           y_s = 0.0;
        double           y_b = 0.0;
        double           iae_s = 0.0;
        double           iae_b = 0.0;
        double           max_y_s = 0.0;
        double           max_y_b = 0.0;
        double           y_s_final = 0.0;
        double           peak_abs_e_b = 0.0;

        for (size_t k = 0; k < N; ++k) {
            const double u_s = smith.step(r, y_s);
            const double u_b = bare.step(r, y_b);
            y_s = plant_s.step(u_s);
            y_b = plant_b.step(u_b);
            iae_s += std::abs(r - y_s) * Ts;
            iae_b += std::abs(r - y_b) * Ts;
            max_y_s = std::max(max_y_s, y_s);
            max_y_b = std::max(max_y_b, y_b);
            peak_abs_e_b = std::max(peak_abs_e_b, std::abs(r - y_b));
            if (k + 100 >= N) {
                y_s_final = y_s;
            }
        }

        // Smith settles near the reference with modest overshoot
        CHECK(std::abs(y_s_final - r) < 0.05);
        CHECK(max_y_s < 1.25);
        // Same gains without Smith: larger overshoot / IAE on the delayed plant
        CHECK(max_y_b > max_y_s);
        CHECK(iae_s < iae_b);
        CHECK(iae_s < 0.75 * iae_b);
        // Bare loop is not well damped for this L/tau with delay-free tuning
        CHECK(peak_abs_e_b > 0.2);
    }

    TEST_CASE("a delay of a fraction of a sample: the model is the plant's, exactly") {
        //! The delay was rounded to whole samples, L/Ts = 2.5 to 3 here, and the model's ŷ_d
        //! disagreed with the plant's output by the half sample, in every transient.
        constexpr double K = 2.0;
        constexpr double tau = 0.4;
        constexpr double Ts = 0.1;
        constexpr double theta = 0.25; // 2.5 samples
        constexpr auto   sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<4>{theta}, design::SIMC{.tau_c = 0.3});
        REQUIRE(sp.success);
        CHECK(sp.delay_samples == 2);
        CHECK(sp.b_stale > 0.0);
        CHECK(sp.b_fresh + sp.b_stale == doctest::Approx(sp.b).epsilon(1e-15));

        // The plant: K/(τs + 1) with the delay, as discretize samples it.
        const StateSpace<1, 1, 1> plant{.A = {{-1.0 / tau}}, .B = {{K / tau}}, .C = {{1.0}}};
        const auto                delayed = discretize(plant, Ts, design::InputDelay<4>{theta});
        REQUIRE(delayed.success);
        SmithPredictor<4, double> smith{sp};
        ColVec<5, double>         x{};
        double                    worst = 0.0;
        for (int k = 0; k < 200; ++k) {
            const double y = (delayed->C * x)(0, 0);
            worst = std::max(worst, std::abs(y - smith.delayed_model_output()));
            const double u = smith.step((k < 100) ? 1.0 : -0.5, y);
            x = (delayed->A * x) + (delayed->B * ColVec<1, double>{u});
        }
        CHECK(worst < 1e-12); // ŷ_d is the plant's output: y − ŷ_d = 0
    }

    TEST_CASE("reset clears model and delay so next step is cold-start") {
        constexpr auto             sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, design::InputDelay<16>{0.5}, design::SIMC{.tau_c = 1.0});
        SmithPredictor<16, double> ctrl(sp);
        REQUIRE(ctrl.valid());

        double          y = 0.0;
        FirstOrderPlant plant{.a = sp.a, .b = sp.b};
        // Drive some state
        for (int i = 0; i < 30; ++i) {
            const double u = ctrl.step(1.0, y);
            y = plant.step(u);
        }
        CHECK(std::abs(ctrl.model_output()) > 1e-6);

        ctrl.reset();
        CHECK(ctrl.model_output() == doctest::Approx(0.0));
        CHECK(ctrl.last_command() == 0.0);
        // First post-reset command with y=0,r=0 should be ~0 (no integral yet)
        CHECK(ctrl.step(0.0, 0.0) == doctest::Approx(0.0));
    }

    TEST_CASE("an invalid design yields zero control; a design of fewer delay states fits a larger runtime") {
        SmithPredictor<8, double> bad(design::smith_predictor(design::FOPDT{.K = 0.0, .tau = 1.0}, 0.1, design::InputDelay<8>{0.0}));
        CHECK_FALSE(bad.valid());
        CHECK(bad.step(1.0, 0.0) == doctest::Approx(0.0));

        constexpr auto             d_eq = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.1, design::InputDelay<8>{0.8}, design::SIMC{.tau_c = 1.0});
        SmithPredictor<16, double> roomy(d_eq); // N = 8 into 16
        SmithPredictor             exact(d_eq);
        CHECK(roomy.valid());
        for (int k = 0; k < 50; ++k) {
            CHECK(within_ulps(roomy.step(1.0, 0.0), exact.step(1.0, 0.0), 64.0, 1.0)); // two instantiations of the tick: to rounding, which the PI integrates
        }
    }

    TEST_CASE("the law on its two models reproduces the Delay-line law's commands") {
        // The same plants as the cases above. ŷ_d is now the model run on the delayed command,
        // which is the delay-free model delayed for whole samples: the two agree to the rounding
        // of the multiply-adds on commands of order 1–10, 1e-12 absolute.
        const auto pi = [](double K, double tau, double tau_c, double Ts) {
            return PIController<double>(design::pid(design::FOPDT{.K = K, .L = 0.0, .tau = tau}, Ts, design::SIMC{.tau_c = tau_c}));
        };
        const double gap_l0 = max_command_gap<8>(pi(1.0, 2.0, 1.0, 0.05), 1.0, 2.0, 0.0, 0.05, 400);
        const double gap_l3 = max_command_gap<128>(pi(1.0, 1.0, 0.5, 0.05), 1.0, 1.0, 3.0, 0.05, 800);
        const double gap_l05 = max_command_gap<16>(pi(1.0, 2.0, 1.0, 0.1), 1.0, 2.0, 0.5, 0.1, 400);
        const double gap_p = max_command_gap<32>(ProportionalPrimary{.k = 1.5}, 1.0, 2.0, 1.0, 0.05, 400);
        CHECK(gap_l0 < 1e-12); // d = 0: ŷ − ŷ_d is zero in both
        CHECK(gap_l3 < 1e-12);
        CHECK(gap_l05 < 1e-12);
        CHECK(gap_p < 1e-12);
    }

    TEST_CASE("custom SisoLaw primary (not PID-family)") {
        constexpr double K = 1.0;
        constexpr double tau = 2.0;
        constexpr double Ts = 0.05;
        const auto       model = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<8>{0.0});
        REQUIRE(model.success);

        // L = 0: y_pred = y, so Smith + pure P matches bare P on the FO plant
        ProportionalPrimary primary{.k = 1.5};
        SmithPredictor      smith(primary, model);
        static_assert(std::is_same_v<decltype(smith), SmithPredictor<8, double, ProportionalPrimary>>);
        REQUIRE(smith.valid());

        ProportionalPrimary bare{.k = 1.5};
        FirstOrderPlant     plant{.a = model.a, .b = model.b};
        FirstOrderPlant     plant_bare{.a = model.a, .b = model.b};

        constexpr double r = 1.0;
        double           y = 0.0;
        double           y_bare = 0.0;
        double           max_diff = 0.0;
        for (size_t k = 0; k < 200; ++k) {
            const double u = smith.step(r, y);
            const double u_b = bare.step(r, y_bare);
            max_diff = std::max(max_diff, std::abs(u - u_b));
            y = plant.step(u);
            y_bare = plant_bare.step(u_b);
        }
        // L=0 residual is identity: Smith+P and bare P must match sample-for-sample.
        // Pure P on a type-0 plant does not eliminate steady-state error — only compare u.
        CHECK(max_diff < 1e-12);
        CHECK(smith.primary().k == doctest::Approx(1.5));
        //! The limits are the primary's.
        REQUIRE(smith.set_limits(design::ActuatorLimits{.lower = -0.1, .upper = 0.1}));
        CHECK(smith.primary().lim.upper(0) == 0.1);
        CHECK(smith.step(10.0, 0.0) == 0.1);
    }

    TEST_CASE("full PID primary via template parameter") {
        // Smith SIMC hides the delay from C, so the packed primary is a PI; the point of this
        // case is that Primary can be PIDController (full mode), not only PI.
        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.05, design::InputDelay<8>{0.0}, design::SIMC{.tau_c = 1.0});
        REQUIRE(sp.success);
        SmithPredictor<8, double, PIDController<double>> smith(sp);
        REQUIRE(smith.valid());
        CHECK(damp::isfinite(smith.step(1.0, 0.0)));
    }

    TEST_CASE("as<float> converting ctor preserves model coeffs") {
        constexpr auto             sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 3.0}, 0.1, design::InputDelay<16>{0.55}, design::SIMC{.tau_c = 1.0});
        SmithPredictor<16, double> src(sp);
        REQUIRE(src.valid());
        for (int k = 0; k < 10; ++k) {
            (void)src.step(1.0, 0.0);
        }
        SmithPredictor<16, float> dst(src);
        REQUIRE(dst.valid());
        CHECK(static_cast<double>(dst.model_output()) == doctest::Approx(src.model_output()).epsilon(1e-6));
        CHECK(static_cast<double>(detail::Access::model_gains(dst).stale) == doctest::Approx(detail::Access::model_gains(src).stale).epsilon(1e-6));
        CHECK(detail::Access::delay_samples(dst) == detail::Access::delay_samples(src));
        CHECK(static_cast<double>(dst.step(1.0f, 0.0f)) == doctest::Approx(src.step(1.0, 0.0)).epsilon(1e-5));
    }

    TEST_CASE("constexpr constructibility of design result") {
        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.05, design::InputDelay<8>{0.2}, design::SIMC{.tau_c = 0.5});
        static_assert(sp.success);
        static_assert(sp.delay_samples == 4);
        constexpr auto disc = sp.pid;
        static_assert(disc.Ts > 0.0);
        (void)disc;
        // The runtime ticks under constant evaluation too (the commands in flight are a fixed array).
        constexpr double u2 = [] {
            SmithPredictor<8, double> c(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, 0.05, design::InputDelay<8>{0.2}, design::SIMC{.tau_c = 0.5}));
            (void)c.step(1.0, 0.0);
            return c.step(1.0, 0.0);
        }();
        static_assert(u2 > 0.0);
    }

    TEST_CASE("primary_pid() is the SIMC primary; plant_tf is K/(τs+1)") {
        constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 2.0, .tau = 5.0}, 0.1, design::InputDelay<16>{1.0}, design::SIMC{.tau_c = 2.0});
        REQUIRE(sp.success);
        const auto C = design::pid(design::FOPDT{.K = 2.0, .L = 0.0, .tau = 5.0}, 0.1, design::SIMC{.tau_c = 2.0}).gains;
        const auto tf = sp.primary_pid().to_continuous_transfer_function();
        const auto cref = C.to_continuous_transfer_function();
        CHECK(tf.num[1] == doctest::Approx(cref.num[1])); // Kp
        CHECK(tf.num[2] == doctest::Approx(cref.num[2])); // Ki
        CHECK(tf.den[1] == doctest::Approx(cref.den[1]));
        const auto Ghat = sp.plant_tf();
        CHECK(Ghat.num[0] == doctest::Approx(2.0));
        CHECK(Ghat.den[0] == doctest::Approx(5.0)); // τ
        CHECK(Ghat.den[1] == doctest::Approx(1.0));
    }

    TEST_CASE("smith designs carry a failed primary's status and refuse a delay that is not finite") {
        // A negative tracking time is refused by the PID design; the Smith design used to report success.
        const auto from_bad_tt = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, 0.1, design::InputDelay<16>{1.0}, design::Parallel{.Kp = 2.0, .Ki = 0.4}, design::AntiWindup{.tracking_time = -1.0});
        CHECK_FALSE(from_bad_tt.success);
        CHECK(from_bad_tt.status == design::DesignStatus::invalid_parameter);
        SmithPredictor<16, double> runtime(from_bad_tt);
        CHECK_FALSE(runtime.valid());

        const double inf = runtime_inf();
        const double nan = runtime_nan();
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, 0.1, design::InputDelay<16>{inf}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, 0.1, design::InputDelay<16>{1e300}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = nan}, 0.1, design::InputDelay<16>{1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, nan, design::InputDelay<16>{1.0}).status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("back_calculate: the model runs on the input that reached the plant, and the primary holds") {
        //! A clamp after the law could not be reported: the model stepped on the unclamped command
        //! and predicted an output the plant never produced, and the primary wound up behind it.
        constexpr double K = 1.0;
        constexpr double tau = 1.0;
        constexpr double L = 1.0;
        constexpr double Ts = 0.05;
        constexpr double rail = 0.8;
        constexpr auto   sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<64>{L}, design::SIMC{.tau_c = 0.5});
        REQUIRE(sp.success);
        SmithPredictor<64, double> told(sp);
        SmithPredictor<64, double> untold(sp);
        FopdtPlant<64>             plant_t{};
        FopdtPlant<64>             plant_u{};
        plant_t.init(K, tau, L, Ts);
        plant_u.init(K, tau, L, Ts);
        double y_t = 0.0;
        double y_u = 0.0;
        int    cut = 0;
        for (int k = 0; k < 1000; ++k) {
            const double r = (k < 600) ? 2.0 : 0.5; // out of the rail's reach, then within it
            const double asked = told.step(r, y_t);
            const double u_t = damp::min(asked, rail);
            told.back_calculate(u_t);
            if (asked > rail) {
                ++cut;
                CHECK(told.last_command() == asked);                                                      // the command, not the input reported
                CHECK(detail::Access::commands_in_flight(told)[detail::Access::ring_head(told)] == rail); // which the models run on
            }
            const double u_u = damp::min(untold.step(r, y_u), rail);
            y_t = plant_t.step(u_t);
            y_u = plant_u.step(u_u);
            if (k == 599) {
                CHECK(told.delayed_model_output() == doctest::Approx(rail * K).epsilon(1e-3)); // the plant's own output
                CHECK(untold.delayed_model_output() > 10.0 * rail);                            // an output the plant never had
            }
        }
        CHECK(cut > 100);
        CHECK(y_t == doctest::Approx(0.5).epsilon(0.02)); // back on the reference
        CHECK(y_u > 0.75);                                // still unwinding, on the rail
    }

    TEST_CASE("track: the models run on the input applied, and the next step at the same r and y returns it") {
        //! It had no handover: a predictor switched in started from its last commands in flight and
        //! its primary's last integral.
        constexpr double K = 1.0;
        constexpr double tau = 1.0;
        constexpr double L = 0.5;
        constexpr double Ts = 0.05;
        constexpr auto   sp = design::smith_predictor(design::FOPDT{.K = K, .tau = tau}, Ts, design::InputDelay<16>{L}, design::SIMC{.tau_c = 0.5});
        REQUIRE(sp.success);
        SmithPredictor smith{sp};
        // The plant K/(τs + 1) with its delay, as discretize samples it, read before each period's input.
        const StateSpace<1, 1, 1> plant{.A = {{-1.0 / tau}}, .B = {{K / tau}}, .C = {{1.0}}};
        const auto                delayed = discretize(plant, Ts, design::InputDelay<16>{L});
        REQUIRE(delayed.success);
        ColVec<17, double> x{};
        const double       u_op = 0.6; // an operator drives the plant
        for (int k = 0; k < 200; ++k) {
            smith.track(u_op, 1.0, (delayed->C * x)(0, 0));
            x = (delayed->A * x) + (delayed->B * ColVec<1, double>{u_op});
        }
        const double y = (delayed->C * x)(0, 0);
        CHECK(smith.last_command() == u_op);
        CHECK(smith.delayed_model_output() == doctest::Approx(y).epsilon(1e-12)); // the model followed the plant
        smith.track(u_op, 1.0, y);
        CHECK(smith.step(1.0, y) == doctest::Approx(u_op).epsilon(1e-12));
    }

    TEST_CASE_TEMPLATE("with a Handover a primary with no integral starts from the input tracked and fades to its own command", T, float, double) {
        SUBCASE("its Law") {
            check_smith_fade<T>(Law<kFaded, T>{}, T{0});
        }
        SUBCASE("its ::Tunable") {
            check_smith_fade<T>(typename Law<kFaded, T>::Tunable{}, T{0});
        }
        SUBCASE("the runtime its result deduces") {
            check_smith_fade<T>(SmithPredictor{kFaded.as<T>()}, T{0});
        }
        SUBCASE("about an operating point") {
            check_smith_fade<T>(Law<kFadedAbout, T>{}, T{3});
        }
    }

    TEST_CASE("Law of a Smith predictor design: N deduced, a failed design refused where it is declared") {
        static constexpr auto       kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, design::InputDelay<12>{1.0}, design::SIMC{.tau_c = 1.0});
        Law<kSmith, float>::Tunable law;
        static_assert(std::is_base_of_v<detail::law_runtime<detail::law_named<kSmith, float>(), float, detail::Storage::members>::type, Law<kSmith, float>::Tunable>); // SIMC's PI, on the structure its gains need
        static_assert(std::is_same_v<Law<kSmith, float>::Dense, SmithPredictor<12, float, PIDController<float>>>);                                                     // a full PID primary
        SmithPredictor<12, float> held{kSmith};
        for (int k = 0; k < 30; ++k) {
            const float a = law.step(1.0f, 0.0f);
            const float b = held.step(1.0f, 0.0f);
            CHECK(a == doctest::Approx(b).epsilon(1e-6)); // two inlined copies of the tick: a few ulps
        }
    }
}

namespace {
/** @brief A law whose gains set_gains changes at run time. */
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

// K/(τs + 1) with 1.05 s of delay at 0.1 s: 10 whole samples and half of one, so the delayed model has a stale gain.
inline constexpr auto kLate = design::smith_predictor(design::FOPDT{.K = 1.5, .tau = 2.0}, 0.1, design::InputDelay<12>{1.05}, design::SIMC{.tau_c = 1.0}, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
} // namespace

TEST_SUITE("Smith Law") {
    TEST_CASE("Law<kRes, T>::Tunable of a constexpr Smith design: its delay states and its PID's mode, the model and the gains members") {
        using Smith = Law<kLate, float>::Tunable;
        //! The structure is the design's: 12 delay states and SIMC's PI as the primary, as that PI's own
        //! Law runs it (b = 1 and T_t = 0 no member). ::Dense takes a full PID primary, which any
        //! Smith design of 12 states fits.
        static_assert(std::is_base_of_v<SmithPredictor<12, float, detail::law_runtime<detail::law_part<detail::law_named<kLate, float>(), 0>, float, detail::Storage::members>::type, detail::TunableGainSet<detail::law_named<kLate, float>(), float>>, Smith>);
        static_assert(std::is_same_v<Law<kLate, float>::Dense, SmithPredictor<12, float, PIDController<float>>>);
        static_assert(sizeof(Smith) < sizeof(Law<kLate, float>::Dense)); // no derivative memory or gains
        using Primary = damp::remove_cvref_t<decltype(damp::declval<Smith&>().primary())>;
        static_assert(std::is_same_v<Primary, detail::law_runtime<detail::law_part<detail::law_named<kLate, float>(), 0>, float, detail::Storage::members>::type> && Retunable<Primary>);
        static_assert(sizeof(Primary) < sizeof(PIController<float>));

        static constinit Smith                     law;
        static constinit SmithPredictor<12, float> same{kLate};
        for (int k = 0; k < 100; ++k) {
            const float a = law.step(1.0f, 0.1f * static_cast<float>(k % 7));
            const float b = same.step(1.0f, 0.1f * static_cast<float>(k % 7));
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick: a few ulps, which the PI integrates
        }
        //! The primary retunes within its mode: a D term is refused, nothing changed.
        auto g = law.primary().gains();
        g.Kp = 0.5f * g.Kp;
        REQUIRE(law.primary().set_gains(g));
        CHECK(law.primary().gains().Kp == g.Kp);
        auto with_d = g;
        with_d.Kd = 0.1f;
        CHECK_FALSE(law.primary().set_gains(with_d));
        //! A primary that gains a term is the ::Dense: built from the Law, its state carried over.
        Law<kLate, float>::Dense full{law};
        CHECK(full.valid());
        CHECK(full.model_output() == law.model_output());
        CHECK(full.primary().i_term() == law.primary().i_term());
        CHECK(full.primary().set_gains(with_d));
    }

    TEST_CASE("Law<kRes, T> of a constexpr Smith design: its model and its PID's gains constants of the type") {
        using Smith = Law<kLate, float>;
        //! The model's pole, gains and whole samples of delay are the type's, and the primary is the
        //! PID's constant-gains runtime, its gains, T_s and coefficients the type's too: the Law stores
        //! the commands in flight, both models' outputs, the PI's integral and the limits.
        static_assert(sizeof(Smith) < sizeof(Law<kLate, float>::Tunable));
        using Primary = damp::remove_cvref_t<decltype(damp::declval<Smith&>().primary())>;
        static_assert(sizeof(Primary) < sizeof(PIController<float>));
        static_assert(!Retunable<Primary>);
        static_assert(Retunable<PIController<float>>);
        static_assert(kLate.success && kLate.b_stale != 0.0);

        static constinit Smith                     law;
        static constinit SmithPredictor<12, float> same{kLate}; // the PI's coefficients computed at compile time, as the Law's are
        const StateSpace<1, 1, 1>                  plant{.A = {{-1.0 / 2.0}}, .B = {{1.5 / 2.0}}, .C = {{1.0}}};
        const auto                                 delayed = discretize(plant, 0.1, design::InputDelay<12>{1.05});
        REQUIRE(delayed.success);
        ColVec<13, double> xa{};
        ColVec<13, double> xb{};
        for (int k = 0; k < 600; ++k) {
            const float r = ((k / 150) % 2 == 0) ? 1.0f : 0.3f;
            const float ua = law.step(r, static_cast<float>((delayed->C * xa)(0, 0)));
            const float ub = same.step(r, static_cast<float>((delayed->C * xb)(0, 0)));
            CHECK(ua == doctest::Approx(ub).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the PI integrates it
            xa = (delayed->A * xa) + (delayed->B * ColVec<1, double>{static_cast<double>(ua)});
            xb = (delayed->A * xb) + (delayed->B * ColVec<1, double>{static_cast<double>(ub)});
        }
        CHECK((delayed->C * xa)(0, 0) == doctest::Approx(0.3).epsilon(0.02)); // the loop holds the reference
        //! Its limits, the primary's, are constants of the type, as its gains are: read, and not set.
        static_assert(ReadsLimits<Law<kLate, float>> && !HoldsLimits<Law<kLate, float>>);
        CHECK(law.actuator_limits().upper[0] == 2.0f);
        CHECK(law.step(10.0f, 0.0f) == 2.0f);
        // law = Law<kLate, float>::Dense{kLate}; // ill-formed: nothing replaces the type's model and gains (ConstantLaw::operator=)
        //! Its state carries over to a ::Dense: the commands in flight, both models and the PI's integral.
        Law<kLate, float>::Dense copied{law};
        CHECK(copied.valid());
        CHECK(copied.model_output() == law.model_output());
        CHECK(copied.delayed_model_output() == law.delayed_model_output());
        CHECK(copied.primary().i_term() == law.primary().i_term());
        CHECK(detail::Access::delay_samples(copied) == detail::Access::delay_samples(law));
        for (int k = 0; k < 50; ++k) {
            const auto a = copied.step(0.3f, 0.2f);
            const auto b = law.step(0.3f, 0.2f);
            CHECK(a == doctest::Approx(b).epsilon(1e-5)); // two inlined copies of the tick may round differently under -ffast-math, and the law's memory carries it on
        }
        CHECK(copied.primary().set_gains(copied.primary().gains()));
    }
}

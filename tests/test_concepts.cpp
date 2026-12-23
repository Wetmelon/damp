// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/identification/excitation.hpp"
#include "damp/identification/parameter_estimation.hpp"
#include "damp/identification/relay_autotune.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

// ============================================================================
// Conformance: every runtime pinned to its taxonomy role. API drift on any of
// these becomes a compile error here, not a surprise in user code.
// ============================================================================

// --- SisoController: u = control(r, y) --------------------------------------
static_assert(SisoController<PIDController<double>, double>);
static_assert(SisoController<PIController<double>, double>);
static_assert(SisoController<PDController<double>, double>);
static_assert(SisoController<PController<float>, float>);
inline constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3);
static_assert(SisoController<Law<kAdrc, float>::Dense, float>); // ADRC, an alias of StateFeedback
static_assert(SisoController<SMCController<double>, double>);
static_assert(SisoController<STSMCController<float>, float>);
static_assert(SisoController<LeadLagController<double>, double>);
static_assert(SisoController<PRController<double>, double>);
static_assert(SisoController<PRController<double, 3>, double>);    // a PR bank, design::Harmonics
static_assert(SisoController<SmithPredictor<16, double>, double>); // default PI primary
static_assert(SisoController<SmithPredictor<16, float, PIController<float>>, float>);

// Not SISO controllers in this vocabulary (deliberate):
static_assert(!SisoController<ExtremumSeekingController<double>, double>); // an optimizer: control(J, valid)
static_assert(!SisoController<RepetitiveController<64, double>, double>);  // a plug-in add-on: control(e)
static_assert(!SisoController<RelayAutotuner<double>, double>);            // an experiment: step(y) + status

// --- FeedbackRuntime: lifecycle only (update, predict, back_calculate, reset) ---
// The seven LQ and MPC runtimes on a two-state, one-input, one-output plant.
using PlantFilter = FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>;          // on [x]
using LoadFilter = FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double>;  // on [x; d], one disturbance state
using LqrLaw = LQR<LqShape{.nx = 2, .nu = 1}, double>;                                            // design::state_feedback
using LqrTrackLaw = LQR<LqShape{.nx = 2, .nu = 1, .nz = 1}, double>;                              // design::state_feedback, one tracked output
using LqiLaw = LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, double>;                 // design::state_feedback with an IntegralAction, one integrated output
using LqgLaw = LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, PlantFilter, double>;                      // design::state_feedback with a KalmanNoise
using LqgTrackLaw = LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1}, PlantFilter, double>;        // design::state_feedback with a KalmanNoise, one tracked output
using LqgiLaw = LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, PlantFilter, double>;  // design::state_feedback with a KalmanNoise and an IntegralAction
using LqgLoadLaw = LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1}, LoadFilter, double>; // design::state_feedback with a KalmanNoise and a disturbance model, one controlled output

using MpcLaw = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, double>;                          // design::mpc with TrackedOutputs{}: every output held
using MpcLoadLaw = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1, .nd = 1}, double, LoadFilter>; // design::mpc with a KalmanNoise and a disturbance model

static_assert(FeedbackRuntime<LqrLaw, 1, 2, double>);     // m = x
static_assert(FeedbackRuntime<LqiLaw, 1, 2, double>);     // m = x
static_assert(FeedbackRuntime<LqgLaw, 1, 1, double>);     // m = y
static_assert(FeedbackRuntime<LqgiLaw, 1, 1, double>);    // m = y
static_assert(FeedbackRuntime<LqgLoadLaw, 1, 1, double>); // m = y
static_assert(FeedbackRuntime<MpcLaw, 1, 2, double>);     // m = x
static_assert(FeedbackRuntime<MpcLoadLaw, 1, 1, double>); // m = y
static_assert(!FeedbackRuntime<LqrLaw, 1, 1, double>);    // needs x, not y
static_assert(!FeedbackRuntime<LqgLaw, 1, 2, double>);    // needs y, not x
static_assert(!FeedbackRuntime<MpcLaw, 1, 1, double>);    // needs x, not y

// FeedbackLaw: control(r), step(r, m). Regulators have no r.
static_assert(FeedbackLaw<LqiLaw, 1, 1, 2, double>);
static_assert(FeedbackLaw<LqgiLaw, 1, 1, 1, double>);
static_assert(FeedbackLaw<LqgLoadLaw, 1, 1, 1, double>);
static_assert(FeedbackLaw<MpcLaw, 1, 1, 2, double>);
static_assert(FeedbackLaw<MpcLoadLaw, 1, 1, 1, double>);
static_assert(FeedbackLaw<LqrTrackLaw, 1, 1, 2, double>);
static_assert(FeedbackLaw<LqgTrackLaw, 1, 1, 1, double>);
static_assert(!FeedbackLaw<LqrLaw, 1, 1, 2, double>); // regulator: control(), step(x)
static_assert(!FeedbackLaw<LqgLaw, 1, 1, 1, double>);

// The references each law's control and step take. Every law has the basic call control(r),
// step(r, m), r the outputs' reference; LQR and LQG without tracked outputs have none, control()
// and step(m). The LQ laws add the feedforward form with (x_ref, u_ref), MPC the measured
// disturbance d when its design has one, and then only that form. No default arguments.
template<typename C, typename... A>
concept ControlsWith = requires(C c, const A&... a) { c.control(a...); };
template<typename C, typename... A>
concept StepsWith = requires(C c, const A&... a) { c.step(a...); };

using MpcMdLaw = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1, .nm = 1}, double>; // design::mpc with design::MeasuredDisturbance, one channel

using X2 = ColVec<2, double>; // x, x_ref
using V1 = ColVec<1, double>; // u_ref, y, r, d
using D0 = ColVec<0, double>; // a measured disturbance of no channels

// The basic call: control(r), step(r, m); the regulator control(), step(m).
static_assert(ControlsWith<LqrLaw> && StepsWith<LqrLaw, X2>);                   // control(), step(x)
static_assert(ControlsWith<LqgLaw> && StepsWith<LqgLaw, V1>);                   // control(), step(y)
static_assert(ControlsWith<LqrTrackLaw, V1> && StepsWith<LqrTrackLaw, V1, X2>); // control(r), step(r, x)
static_assert(ControlsWith<LqgTrackLaw, V1> && StepsWith<LqgTrackLaw, V1, V1>); // control(r), step(r, y)
static_assert(!ControlsWith<LqrLaw, X2> && !StepsWith<LqrLaw, X2, X2>);         // a state setpoint is the feedforward form's x_ref
static_assert(!ControlsWith<LqrTrackLaw> && !StepsWith<LqrTrackLaw, X2>);       // a tracking design always takes r
static_assert(ControlsWith<LqiLaw, V1> && StepsWith<LqiLaw, V1, X2>);           // control(r), step(r, x)
static_assert(ControlsWith<LqgiLaw, V1> && StepsWith<LqgiLaw, V1, V1>);         // control(r), step(r, y)
static_assert(ControlsWith<LqgLoadLaw, V1> && StepsWith<LqgLoadLaw, V1, V1>);   // control(r), step(r, y)
static_assert(ControlsWith<MpcLaw, V1> && StepsWith<MpcLaw, V1, X2>);           // control(r), step(r, x)
static_assert(ControlsWith<MpcLoadLaw, V1> && StepsWith<MpcLoadLaw, V1, V1>);   // control(r), step(r, y)

// The LQ feedforward form from a planned trajectory (x_ref, u_ref).
static_assert(ControlsWith<LqrLaw, X2, V1> && StepsWith<LqrLaw, X2, V1, X2>);                   // control(x_ref, u_ref), step(x_ref, u_ref, x)
static_assert(ControlsWith<LqiLaw, V1, X2, V1> && StepsWith<LqiLaw, V1, X2, V1, X2>);           // control(r, x_ref, u_ref), step(r, x_ref, u_ref, x)
static_assert(ControlsWith<LqgLaw, X2, V1> && StepsWith<LqgLaw, X2, V1, V1>);                   // control(x_ref, u_ref), step(x_ref, u_ref, y)
static_assert(ControlsWith<LqrTrackLaw, V1, X2, V1> && StepsWith<LqrTrackLaw, V1, X2, V1, X2>); // control(r, x_ref, u_ref), step(r, x_ref, u_ref, x)
static_assert(ControlsWith<LqgTrackLaw, V1, X2, V1> && StepsWith<LqgTrackLaw, V1, X2, V1, V1>); // control(r, x_ref, u_ref), step(r, x_ref, u_ref, y)
static_assert(ControlsWith<LqgiLaw, V1, X2, V1> && StepsWith<LqgiLaw, V1, X2, V1, V1>);         // control(r, x_ref, u_ref), step(r, x_ref, u_ref, y)
static_assert(ControlsWith<LqgLoadLaw, V1, X2, V1> && StepsWith<LqgLoadLaw, V1, X2, V1, V1>);   // control(r, x_ref, u_ref), step(r, x_ref, u_ref, y)
static_assert(!ControlsWith<LqiLaw, V1, X2> && !StepsWith<LqiLaw, V1, X2, X2>);                 // x_ref goes with u_ref, never alone

// A y_ref on a regulator is refused in words by a deleted form, and asking for it still answers no.
static_assert(!ControlsWith<LqrLaw, V1> && !StepsWith<LqrLaw, V1, X2>);
static_assert(!ControlsWith<LqrLaw, V1, X2, V1> && !StepsWith<LqrLaw, V1, X2, V1, X2>);

// MPC: the d argument follows the design. Without a measured disturbance there is none to pass,
// not even {}; with one, it is always passed.
template<typename C>
concept StepsWithEmptyD = requires(C c, const V1& r, const X2& x) { c.step(r, {}, x); };
template<typename C>
concept ControlsWithEmptyD = requires(C c, const V1& r) { c.control(r, {}); };

static_assert(!StepsWithEmptyD<MpcLaw> && !ControlsWithEmptyD<MpcLaw>);
static_assert(!ControlsWith<MpcLaw, V1, D0> && !StepsWith<MpcLaw, V1, D0, X2>);
static_assert(StepsWithEmptyD<MpcMdLaw> && ControlsWithEmptyD<MpcMdLaw>);
static_assert(ControlsWith<MpcMdLaw, V1, V1> && StepsWith<MpcMdLaw, V1, V1, X2>); // control(r, d), step(r, d, x)
static_assert(!ControlsWith<MpcMdLaw, V1> && !StepsWith<MpcMdLaw, V1, X2>);

// An MPC with no TrackedOutputs is a regulator (NZ = 0), as LQR is: no r, and no r form.
using MpcRegulator = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4}, double>;            // design::mpc
using MpcMdRegulator = MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nm = 1}, double>; // design::mpc with a MeasuredDisturbance
static_assert(FeedbackRuntime<MpcRegulator, 1, 2, double> && !FeedbackLaw<MpcRegulator, 1, 1, 2, double>);
static_assert(ControlsWith<MpcRegulator> && StepsWith<MpcRegulator, X2>);                             // control(), step(x)
static_assert(ControlsWith<MpcRegulator, X2, V1> && StepsWith<MpcRegulator, X2, V1, X2>);             // control(x_ref, u_ref), step(x_ref, u_ref, x)
static_assert(!ControlsWith<MpcRegulator, V1> && !StepsWith<MpcRegulator, V1, X2>);                   // no control(r), no step(r, x)
static_assert(!ControlsWith<MpcLaw> && !StepsWith<MpcLaw, X2>);                                       // a tracking design always takes r
static_assert(ControlsWith<MpcMdRegulator, V1> && StepsWith<MpcMdRegulator, V1, X2>);                 // control(d), step(d, x)
static_assert(ControlsWith<MpcMdRegulator, X2, V1, V1> && StepsWith<MpcMdRegulator, X2, V1, V1, X2>); // control(x_ref, u_ref, d), step(x_ref, u_ref, d, x)
static_assert(!ControlsWith<MpcMdRegulator> && !ControlsWith<MpcMdRegulator, V1, V1>);                // d always passed, and no r

// --- StateEstimator: step(y, u) + state() ------------------------------------
static_assert(StateEstimator<KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>, 2, 1, 1, double>); // recursive
static_assert(requires(const KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>& f) {
    { f.valid() } -> damp::convertible_to<bool>; // and reports whether it runs, as every runtime does
});
static_assert(StateEstimator<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>, 2, 1, 1, double>);          // fixed gain
static_assert(StateEstimator<FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double>, 3, 1, 1, double>); // fixed gain, anchored
static_assert(StateEstimator<MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4}, double>, 1, 1, 1, double>);
static_assert(StateEstimator<MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1}, double>, 1, 1, 1, double>); // a StateLimits on one state
static_assert(StateEstimator<MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nd = 1}, double>, 2, 1, 1, double>);  // offset-free: the estimate [x; d]
static_assert(StateEstimator<ESO<1, double>, 2, 1, 1, double>);                                                      // 1st-order plant, z = [ŷ, f̂]
static_assert(StateEstimator<ESO<2, double>, 3, 1, 1, double>);                                                      // 2nd-order plant, z = [ŷ, ẏ, f̂]
struct ConstantVelocityModel {                                                                                       // ẋ = [v, 0]
    ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& /*u*/) const { return ColVec<2>{x[1], 0.0}; }
};
static_assert(!StateEstimator<ExtendedKalmanFilter<ConstantVelocityModel, double>, 2, 1, 1, double>); // update(h, y, R): no step

// --- SignalSource: step() + done() -------------------------------------------
static_assert(SignalSource<Chirp<double>, double>);
static_assert(SignalSource<PRBS<double>, double>);
static_assert(SignalSource<StepTrain<double>, double>);
static_assert(SignalSource<Ramp<double>, double>);
static_assert(SignalSource<MultiSine<3, double>, double>);
static_assert(SignalSource<SteppedSine<4, double>, double>);
static_assert(SignalSource<Impulse<double>, double>);
static_assert(SignalSource<Step<double>, double>);

// --- ParameterEstimator: parameters() + valid() + confidence() ---------------
static_assert(ParameterEstimator<FirstOrderPlantEstimator<double>, 2, double>);
static_assert(ParameterEstimator<FirstOrderPlantEstimator<float>, 2, float>);

// ============================================================================
// Runtime equivalence: the normalized forms are exactly the originals.
// ============================================================================

TEST_CASE("fixed-rate PID equals its measured-period step ticked at the same Ts") {
    constexpr double Ts = 1e-3;

    SUBCASE("PID (step(r, y) vs step(r, y, dt) at dt = Ts)") {
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0, .Kd = 0.05}, Ts);

        PIDController<double> disc{gains};
        PIDController<double> cont{gains};
        for (int k = 0; k < 50; ++k) {
            const double r = 1.0;
            const double y = 0.1 * k * Ts;
            CHECK(disc.step(r, y) == doctest::Approx(cont.step(r, y, Ts)).epsilon(1e-15));
        }
    }
}

TEST_CASE("fused step(y, u) equals the manual predict/update sequence") {
    constexpr double Ts = 0.1;

    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    sys.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    sys.C = Matrix{{1.0, 0.0}};
    sys.Ts = Ts;

    SUBCASE("KalmanFilter") {
        const auto kd = design::kalman(sys, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
        REQUIRE(kd.success);

        KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> fused{kd};
        KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> manual{kd};
        CHECK(fused.valid());
        for (int k = 0; k < 30; ++k) {
            const ColVec<1> y{0.1 * k};
            const ColVec    u{0.5};
            const auto      xf = fused.step(y, u);
            manual.predict(u);
            manual.update(y);
            CHECK(xf(0) == doctest::Approx(manual.state()(0)).epsilon(1e-15));
            CHECK(xf(1) == doctest::Approx(manual.state()(1)).epsilon(1e-15));
        }
    }

    SUBCASE("FixedGainObserver") {
        const auto ld = design::observer(sys, design::ObserverPoles{0.5, 0.6});
        REQUIRE(ld.success);
        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> fused{ld};
        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> manual{ld};
        for (int k = 0; k < 30; ++k) {
            const ColVec<1> y{0.1 * k};
            const ColVec    u{0.5};
            const auto      xf = fused.step(y, u);
            manual.predict(u);
            manual.update(y, u);
            CHECK(within_ulps(xf, manual.state(), 64.0, 1.0)); // step and predict then update: two inlined copies, to rounding
            CHECK(xf(0) == fused.state()(0));
        }
    }

    SUBCASE("ESO") {
        const auto ed = design::eso<2>({.bandwidth = 8.0, .b0 = 1.0}, Ts);
        REQUIRE(ed.success);
        ESO<2, double> fused{ed};
        ESO<2, double> manual{ed};
        for (int k = 0; k < 30; ++k) {
            const ColVec<1> y{0.1 * k};
            const ColVec    u{0.5};
            const auto      xf = fused.step(y, u);
            manual.predict(u);
            manual.update(y);
            CHECK(xf[0] == doctest::Approx(manual.state()[0]).epsilon(1e-12));
            CHECK(xf[1] == doctest::Approx(manual.state()[1]).epsilon(1e-12));
            CHECK(xf[2] == doctest::Approx(manual.state()[2]).epsilon(1e-12));
            CHECK(xf[0] == fused.state()[0]);
        }
    }

    SUBCASE("MHE") {
        StateSpace<1, 1, 1, double, 1, 1> tank{};
        tank.A = Matrix{{0.9}};
        tank.B = Matrix{{0.1}};
        tank.C = Matrix{{1.0}};
        tank.Ts = Ts;
        const auto art = design::mhe<4>(tank, design::KalmanNoise{.Q = 1e-4, .R = 1e-3});
        REQUIRE(art.success);

        MHE est{art};
        for (int k = 0; k < 20; ++k) {
            const ColVec<1> y{0.3 + (0.01 * k)};
            const ColVec    u{0.1};
            const auto      xf = est.step(y, u); // no predict/update split: step returns the window's last state
            CHECK(est.state()(0) == doctest::Approx(xf(0)));
        }

        //! The same with a hard ceiling under the readings: the runtime sized by the design.
        const auto bounded = design::mhe<4>(tank, design::KalmanNoise{.Q = 1e-4, .R = 1e-3}, design::StateLimits{.states = {0}, .upper = {0.35}, .softness = {.upper = {0.0}}});
        REQUIRE(bounded.success);
        MHE capped{bounded};
        static_assert(damp::is_same_v<decltype(capped), MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4, .nxc = 1}, double>>);
        for (int k = 0; k < 20; ++k) {
            const ColVec<1> y{0.3 + (0.01 * k)};
            const auto      xf = capped.step(y, ColVec{0.1});
            CHECK(capped.state()(0) == doctest::Approx(xf(0)));
            CHECK(xf(0) <= 0.35);
        }
    }
}

namespace {

/// Tick two copies of @p law in closed loop on @p sys from x = [1; 0], one through @p basic and one through @p full,
/// alternating step with update then control; the commands are equal at every tick (to rounding:
/// under -ffast-math the folded zeros of the basic call may reassociate the sums).
template<typename Law, typename Plant, typename Measure, typename Basic, typename Full>
void check_basic_equals_full(const Law& law, const Plant& sys, Measure measure, Basic basic, Full full) {
    Law    a = law;
    Law    b = law;
    ColVec xa{1.0, 0.0};
    ColVec xb{1.0, 0.0};
    for (int k = 0; k < 40; ++k) {
        const bool      split = (k % 2) == 1;
        const ColVec<1> ua = basic(a, measure(xa), split);
        const ColVec<1> ub = full(b, measure(xb), split);
        CHECK(ua(0) == doctest::Approx(ub(0)).epsilon(1e-12));
        xa = sys.A * xa + sys.B * ua;
        xb = sys.A * xb + sys.B * ub;
    }
    CHECK(xa(0) != 1.0); // the loop moved
}

} // namespace

TEST_CASE("each LQ law's basic step(r, m) and control(r) equal the feedforward form with x_ref = 0 and u_ref = 0") {
    constexpr double                  Ts = 0.1;
    StateSpace<2, 1, 1, double, 2, 1> sys{};
    sys.A = Matrix<2, 2>{{1.0, Ts}, {0.0, 1.0}};
    sys.B = Matrix<2, 1>{{0.5 * Ts * Ts}, {Ts}};
    sys.C = Matrix{{1.0, 0.0}};
    sys.Ts = Ts;

    const Matrix<2, 2>        Q = Matrix<2, 2>::identity();
    const Matrix              R{{0.1}};
    const Matrix              Qi{{10.0}};
    const design::KalmanNoise noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = Matrix{{0.1}}};
    const design::KalmanNoise load_noise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.01}}, .R = Matrix{{0.1}}};

    const auto      state = [](const ColVec<2>& x) { return x; };
    const auto      output = [&](const ColVec<2>& x) { return ColVec<1>{(sys.C * x)(0, 0)}; };
    const ColVec    r{0.5}; // the controlled outputs' reference
    const ColVec<2> x0{};
    const ColVec<1> u0{};

    // The LQR and LQG regulators: control(), step(m) against control(0, 0), step(0, 0, m).
    const auto basic_reg = [&](auto& law, const auto& m, bool split) {
        if (split) {
            law.predict();
            law.update(m);
            return law.control();
        }
        return law.step(m);
    };
    const auto full_reg = [&](auto& law, const auto& m, bool split) {
        if (split) {
            law.predict();
            law.update(m);
            return law.control(x0, u0);
        }
        return law.step(x0, u0, m);
    };
    // The laws with a reference: control(r), step(r, m) against control(r, 0, 0), step(r, 0, 0, m).
    const auto basic_r = [&](auto& law, const auto& m, bool split) {
        if (split) {
            law.predict();
            law.update(m);
            return law.control(r);
        }
        return law.step(r, m);
    };
    const auto full_r = [&](auto& law, const auto& m, bool split) {
        if (split) {
            law.predict();
            law.update(m);
            return law.control(r, x0, u0);
        }
        return law.step(r, x0, u0, m);
    };

    SUBCASE("LQR") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R});
        REQUIRE(res.success);
        check_basic_equals_full(LQR{res}, sys, state, basic_reg, full_reg);
    }
    SUBCASE("LQG") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, noise);
        REQUIRE(res.success);
        check_basic_equals_full(LQG{res}, sys, output, basic_reg, full_reg);
    }
    SUBCASE("LQR with a tracked output") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, design::TrackedOutputs{});
        REQUIRE(res.success);
        check_basic_equals_full(LQR{res}, sys, state, basic_r, full_r);
    }
    SUBCASE("LQG with a tracked output") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, noise, design::TrackedOutputs{});
        REQUIRE(res.success);
        check_basic_equals_full(LQG{res}, sys, output, basic_r, full_r);
    }
    SUBCASE("LQI") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, design::IntegralAction{.Q = Qi});
        REQUIRE(res.success);
        check_basic_equals_full(LQI{res}, sys, state, basic_r, full_r);
    }
    SUBCASE("LQGI") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, noise, design::IntegralAction{.Q = Qi});
        REQUIRE(res.success);
        check_basic_equals_full(LQGI{res}, sys, output, basic_r, full_r);
    }
    SUBCASE("LQG with a disturbance model") {
        const auto res = design::state_feedback(sys, design::LQRCost{.Q = Q, .R = R}, load_noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(res.success);
        check_basic_equals_full(LQG{res}, sys, output, basic_r, full_r);
    }
}

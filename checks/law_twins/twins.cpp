// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Two files that each name their design kRes (#774). checks/Tupfile.lua builds this file twice, with
// TWIN 0 and 1, links the two, and runs them, at -O0 and at -Os. Each file has a `static constexpr
// auto kRes` per family that deploys as a Law, with other numbers in the other file.
//
// g++ 14 gives what a template forms from such a kRes one name in both files, and the linker keeps one
// copy. Without the design's type and numbers in the name (detail::named), a law here ticks with the
// other file's design. Each Law and its ::Tunable must give the commands of the design's own ::Dense,
// whose numbers are members, read from this file's kRes.

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "damp/motor/flux_observer.hpp"
#include "damp/motor/foc.hpp"

using namespace damp;

constexpr size_t kMaxCases = 128;

/// What a file's laws gave: how many are not their design's, and what each design's ::Dense gave, for main to see that the twins differ
struct TwinRun {
    size_t      cases{0};
    size_t      wrong{0};
    const char* name[kMaxCases]{};
    float       value[kMaxCases]{};
};

TwinRun run_twin_0();
TwinRun run_twin_1();

namespace {

constexpr double kTs = 0.01;   // [s]
constexpr double kFast = 1e-3; // [s]

/// This file's number: the first file's, or the second's
constexpr double pick(double first, double second) { return (TWIN == 0) ? first : second; }

/// A signal with some structure at tick @p k
float wave(int k) { return (0.5F * std::sin(0.037F * static_cast<float>(k))) + (((k / 25) % 2 == 0) ? 0.3F : -0.2F); }

constexpr StateSpace kSpring{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr Matrix     kProcess{{1e-4, 0.0}, {0.0, 1e-2}};
constexpr auto       kCost = design::LQRCost{.Q = diag(pick(10.0, 1000.0), 1.0), .R = 0.1};
constexpr auto       kNoise = design::KalmanNoise{.Q = kProcess, .R = pick(1e-4, 1e-2)};
constexpr auto       kCommand = design::ActuatorLimits{.lower = -4.0, .upper = pick(4.0, 3.0)};
constexpr auto       kPi = design::pid(design::Parallel{.Kp = pick(2.0, 6.0), .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = -10.0, .upper = 10.0});

// ---- the laws -------------------------------------------------------------------------------

namespace pid {
static constexpr auto kRes = design::pid(design::Parallel{.Kp = pick(10.0, 1000.0), .Ki = 1.0, .Kd = 0.1}, kTs, design::DerivativeFilter{.Tf = 0.02}, design::ActuatorLimits{.lower = -1e4, .upper = 1e4});
}
namespace pr {
static constexpr auto kRes = design::pr({.Kp = pick(0.5, 2.0), .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, kFast);
}
namespace lead_lag {
static constexpr auto kRes = design::lead_lag({.phase_boost = 35.0, .crossover = pick(20.0, 60.0), .dc_gain_boost = 10.0}, kFast);
}
namespace smc {
static constexpr auto kRes = design::smc({.lambda = 10.0, .k = pick(5.0, 50.0), .b0 = 1.0}, kTs);
}
namespace stsmc {
static constexpr auto kRes = design::stsmc({.disturbance_bound = pick(2.0, 40.0), .b0 = 1.0, .lambda = 5.0}, kFast);
}
namespace adrc {
static constexpr auto kRes = design::adrc<2>({.bandwidth = pick(10.0, 30.0), .observer_bandwidth = 50.0, .b0 = 2.0}, kFast);
}
namespace smith {
static constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, design::InputDelay<12>{1.05}, design::SIMC{.tau_c = pick(1.0, 0.3)});
}
namespace repetitive {
static constexpr auto kRes = design::repetitive({.frequency = 50.0, .gain = pick(0.5, 0.9)}, 1e-3, design::BinomialFilter{.half_width = 2});
}
namespace esc {
static constexpr auto kRes = design::esc({.dither_amplitude = 0.05, .dither_omega = 250.0, .gain = pick(60.0, 600.0), .lowpass_omega = 50.0}, kFast);
}
namespace lqr {
static constexpr auto kRes = design::state_feedback(kSpring, kTs, kCost);
}
namespace lqi {
static constexpr auto kRes = design::state_feedback(kSpring, kTs, kCost, design::IntegralAction{.Q = pick(1e2, 1e3)}, kCommand);
}
namespace lqgi {
static constexpr auto kRes = design::state_feedback(kSpring, kTs, kCost, kNoise, design::IntegralAction{.Q = pick(1e2, 1e3)}, design::IntegralLimits{.lower = -2.0, .upper = pick(2.0, 1.0)});
}
namespace lqg_disturbance {
static constexpr auto kRes = design::state_feedback(kSpring, kTs, kCost, kNoise, design::InputDisturbance{.walk = 1e-2}, design::TrackedOutputs{}, kCommand);
}
namespace feedforward {
static constexpr auto kRes = design::state_feedforward(StateSpace{.A = {{0.0, 1.0}, {-4.0, -0.4}}, .B = {{0.0}, {pick(1.0, 3.0)}}, .C = {{1.0, 0.0}}}, kTs);
}
struct Lever { // a model without members, and one with: another number in the other file
    template<typename T>
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return {x[1], damp::sin(x[0]) + u[0]}; }
};
namespace nonlinear {
static constexpr auto kRes = design::nmpc<6>(
    Lever{}, 0.05, design::LQRCost{.Q = diag(pick(1.0, 50.0), 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0}, design::ActuatorLimits{.lower = -2.0, .upper = pick(2.0, 1.0)}
);
}
namespace allocation {
static constexpr auto kRes = design::control_allocation(Matrix{{1.0, pick(1.0, 2.0)}}, design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}});
}
namespace inverse {
static constexpr auto kRes = design::output_inverse<3>(StateSpace{.A = {{pick(-2.0, -8.0)}}, .B = {{2.0}}, .C = {{1.0}}}, kTs);
}
namespace mpc_state {
static constexpr auto kRes = design::mpc<10, 2>(kSpring, kTs, design::MPCCost{.Qy = 1.0, .Rdu = pick(1e-3, 1e-1)}, kCommand);
}
namespace mpc {
static constexpr auto kRes = design::mpc<10, 2>(kSpring, kTs, design::MPCCost{.Qy = 1.0, .Rdu = pick(1e-3, 1e-1)}, kNoise, design::InputDisturbance{.walk = 1e-2}, kCommand);
}
namespace explicit_mpc {
static constexpr auto kOnline = design::mpc<10, 1>(StateSpace{.A = {{-2.0}}, .B = {{2.0}}, .C = {{1.0}}}, kTs, design::MPCCost{.Qy = 1.0, .Rdu = pick(1e-3, 1e-1)}, kCommand, design::TrackedOutputs{});
static constexpr auto kRes = design::explicit_mpc<8, 8>(kOnline, design::ExplicitRange{.state = Bounds{.lower = ColVec{-5.0}, .upper = ColVec{5.0}}, .input = Bounds{.lower = ColVec{-4.0}, .upper = ColVec{4.0}}, .reference = Bounds{.lower = ColVec{-5.0}, .upper = ColVec{5.0}}});
} // namespace explicit_mpc
namespace schedule {
static constexpr auto kRes = design::schedule({0.0, 1.0, 3.0}, [](double p) { return design::pid(design::Parallel{.Kp = pick(1.0, 5.0) + p, .Ki = 4.0 + (2.0 * p)}, kTs, design::ActuatorLimits{.lower = -10.0, .upper = 10.0}); });
} // namespace schedule
namespace schedule_lqg {
static constexpr auto kRes = design::schedule({0.0, 1.0}, [](double p) { return design::state_feedback(StateSpace{.A = {{-2.0}}, .B = {{2.0 + p}}, .C = {{1.0}}}, kTs, design::LQRCost{.Q = pick(1.0, 100.0), .R = 1.0}, design::KalmanNoise{.Q = 1e-2, .R = 1e-3}); });
} // namespace schedule_lqg
namespace adaptive { // the same first design in both files: only the function, which set_plant calls, tells the two laws apart
static constexpr auto kRes = design::adaptive(1.0, [](double p) { return design::pid(design::Parallel{.Kp = 1.0 + ((p - 1.0) * pick(1.0, 5.0)), .Ki = 4.0}, kTs); });
} // namespace adaptive

// ---- the composites, whose parts are laws of their own --------------------------------------

namespace prefilter {
static constexpr auto kRes = design::prefilter(kPi, design::lowpass_2nd({.cutoff = pick(5.0, 20.0)}, kTs));
}
namespace series {
static constexpr auto kRes = design::series(kPi, design::notch({.center = pick(10.0, 20.0), .Q = 1.0}, kTs), design::ActuatorLimits{.lower = -10.0, .upper = 10.0});
}
namespace augment {
static constexpr auto kRes = design::augment(kPi, design::dob(StateSpace{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}}, kTs, design::DOBSpec{.bandwidth = pick(5.0, 20.0)}), design::ActuatorLimits{.lower = -10.0, .upper = 10.0});
}
namespace sum {
static constexpr auto kRes = design::feedforward(kPi, pick(0.5, 3.0));
}
namespace actuator_map {
static constexpr auto kRes = design::actuator_map(kPi, design::ActuatorCurve{.command = {-10.0, 0.0, 10.0}, .output = {-20.0, 0.0, pick(30.0, 300.0)}}, design::DeadZone{.lower = -0.1, .upper = 0.2}, design::ActuatorLimits{.lower = -10.0, .upper = 10.0});
}

namespace cascade {
static constexpr auto kRes = design::cascade(design::pid(design::Parallel{.Kp = pick(2.0, 6.0), .Ki = 1.0}, 2.0 * kTs), kPi, design::InnerTicks{2});
}

/// Two commands and two references, a part for each (design::per_channel)
namespace axes {
static constexpr auto kLaw = design::state_feedback(StateSpace{.A = {{-1.0, 0.3}, {0.2, -2.0}}, .B = {{1.0, 0.2}, {0.1, 1.5}}, .C = {{1.0, 0.0}, {0.0, 1.0}}}, kTs, design::LQRCost{.Q = diag(4.0, 2.0), .R = diag(1.0, 1.0)}, design::IntegralAction{.Q = diag(2.0, 2.0)});
} // namespace axes
namespace per_channel {
static constexpr auto kRes = design::per_channel(design::notch({.center = pick(10.0, 20.0), .Q = 1.0}, kTs), design::Through{});
}
namespace series_axes {
static constexpr auto kRes = design::series(axes::kLaw, design::per_channel(design::Through{}, design::lowpass_1st({.cutoff = pick(3.0, 20.0)}, kTs)), design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, pick(1.0, 0.2)}});
}
namespace map_axes {
static constexpr auto kRes = design::actuator_map(axes::kLaw, design::per_channel(design::DeadZone{.lower = -0.1, .upper = pick(0.2, 0.6)}, design::Through{}));
}
namespace prefilter_axes {
static constexpr auto kRes = design::prefilter(axes::kLaw, design::per_channel(design::lowpass_1st({.cutoff = pick(1.0, 20.0)}, kTs), design::Through{}));
}
namespace feedforward_axes {
static constexpr auto kRes = design::feedforward(axes::kLaw, Matrix{{pick(2.0, 0.5), 0.0}, {0.1, 1.5}});
}

// ---- the estimators and the filters ---------------------------------------------------------

namespace kalman {
static constexpr auto kRes = design::kalman(kSpring, kTs, kNoise);
}
namespace observer {
static constexpr auto kRes = design::observer(kSpring, kTs, design::ObserverPoles{pick(0.9, 0.3), 0.92});
}
namespace mhe {
static constexpr auto kRes = design::mhe<4>(kSpring, kTs, kNoise, design::StateLimits{.states = {0}, .lower = pick(-0.1, 0.0), .upper = 10.0});
}
namespace eso {
static constexpr auto kRes = design::eso<2>({.bandwidth = pick(20.0, 80.0), .b0 = 2.0}, kFast);
}
namespace pll {
static constexpr auto kRes = design::pll({.frequency = 50.0, .omega_n = pick(60.0, 200.0), .damping_ratio = 0.7}, 1e-4, design::SinglePhase{});
}
namespace foc {
static constexpr auto kRes = design::foc(motor::PMSMModel{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4}, 1e-4, {.bandwidth = pick(500.0, 2000.0)});
}
namespace flux_observer {
static constexpr auto kRes = design::flux_observer(motor::PMSMModel{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4}, 1e-4, {.flux_bandwidth = 100.0, .omega_n = pick(200.0, 400.0)});
}
namespace sogi_fll {
static constexpr auto kRes = design::sogi_fll({.frequency = pick(48.0, 53.0)}, 1e-4);
}
namespace tracker {
static constexpr auto kRes = design::encoder_tracker({.bandwidth = pick(50.0, 500.0)}, 1e-4);
}
namespace differentiator {
static constexpr auto kRes = design::exact_differentiator({.second_derivative = pick(1.0, 500.0)}, kFast);
}
namespace dob {
static constexpr auto kRes = design::dob(kSpring, kFast, design::DOBSpec{.bandwidth = pick(20.0, 90.0)});
}
namespace innovation_dob {
static constexpr auto kRes = design::innovation_dob({.bandwidth = pick(20.0, 90.0), .leak_time = 2.0}, kFast);
}
namespace complementary {
static constexpr auto kRes = design::complementary({.tau = pick(0.01, 9.0)}, design::ScalarEstimate{});
}
/// One set of numbers in two types, an angle's filter in the first file and an attitude's in the second: only the type in the name tells them apart
namespace two_types {
#if TWIN == 0
static constexpr auto kRes = design::complementary({.tau = 0.5}, design::ScalarEstimate{});
#else
static constexpr auto kRes = design::complementary({.tau = 0.5});
#endif
} // namespace two_types
namespace madgwick {
static constexpr auto kRes = design::madgwick(design::MadgwickGains{.beta = pick(0.1, 2.0)});
}
namespace mahony {
static constexpr auto kRes = design::mahony({.Kp = pick(0.5, 8.0), .Ki = 0.05});
}
namespace parameters { // the same numbers in both files: the model function tells the two apart
static constexpr auto kRes = design::parameter_estimator([](const ColVec<1, float>& p) { return StateSpace<1, 1, 1, float>{.A = {{-p[0]}}, .B = {{static_cast<float>(pick(1.0, 3.0)) * p[0]}}, .C = {{1.0F}}}; }, ColVec{2.0F}, static_cast<float>(kTs), design::KalmanNoise{.Q = 1e-2F, .R = 1e-4F});
} // namespace parameters
namespace rls {
static constexpr auto kRes = design::rls<2>({.memory = pick(0.05, 5.0), .p0 = 1.0}, kTs);
}
namespace plant_estimator {
static constexpr auto kRes = design::first_order_plant_estimator({.memory = pick(0.1, 5.0)}, kTs);
}
namespace drift_monitor {
static constexpr auto kRes = design::parameter_drift_monitor({.fast_time = pick(0.05, 0.5), .slow_time = 2.0}, kTs);
}
namespace first_order {
static constexpr auto kRes = design::lowpass_1st({.cutoff = pick(1.0, 10.0)}, kTs);
}
namespace biquad {
static constexpr auto kRes = design::lowpass_2nd({.cutoff = pick(1.0, 10.0)}, kTs);
}
namespace low_pass {
static constexpr auto kRes = design::lowpass<4>({.cutoff = pick(1.0, 10.0)}, kTs);
}
namespace sections {
static constexpr auto kLowPass = design::lowpass<3>({.cutoff = pick(1.0, 10.0)}, kTs);
static constexpr auto kRes = design::SecondOrderSectionsResult<2, double>{kLowPass};
} // namespace sections
namespace fir {
static constexpr auto kRes = design::fir<16>({.taps = (TWIN == 0) ? 3U : 15U, .cutoff = 2.0}, kTs);
}

// ---- the motion pack ------------------------------------------------------------------------

namespace shaper {
static constexpr auto kRes = design::input_shaper({.omega_n = 40.0, .damping_ratio = pick(0.05, 0.5)}, kTs, design::ZV{});
}
namespace move {
static constexpr auto kRes = design::trajectory(design::StartBoundary{0.0}, design::EndBoundary{pick(1.0, 3.0)}, design::VelocityLimit{1.0}, design::AccelerationLimit{2.0}, design::JerkLimit{10.0});
}
namespace cam {
static constexpr auto kRes = design::cam_profile(design::periodic_spline<3>(damp::array{0.0, 0.25, 0.5, 0.75, 1.0}, damp::array{0.0, 0.5, pick(1.0, 3.0), 0.5, 0.0}));
}

// ---- a constant of a user's own tick --------------------------------------------------------

namespace own {
static constexpr Matrix kA = (TWIN == 0) ? Matrix{{0.5F, 0.0F}, {0.0F, 1.0F}} : Matrix{{1.0F, 0.0F}, {2.0F, 1.0F}};
static constexpr auto   kPattern = (TWIN == 0) ? SparsityPattern<2, 2>::identity().values(0, 1, 1, 1) : SparsityPattern<2, 2>::identity().values(1, 0, 1, 1);
} // namespace own

/// @p tick(law, k) of 60 ticks, summed
template<typename L, typename Tick>
float total(L law, const Tick& tick) {
    float sum = 0.0F;
    for (int k = 0; k < 60; ++k) {
        sum += tick(law, k);
    }
    return sum;
}

/// Adds the case @p name to @p run: the Law's total and the ::Tunable's against the ::Dense's
template<typename L, typename M, typename D, typename Tick>
void add(TwinRun& run, const char* name, L law, M tunable, D dense, const Tick& tick) {
    if (run.cases == kMaxCases) {
        std::printf("FAIL: no room for %s: raise kMaxCases\n", name);
        ++run.wrong;
        return;
    }
    const float want = total(dense, tick);
    const float room = 1e-3F * (1.0F + std::fabs(want));
    const float got[] = {total(law, tick), total(tunable, tick)};
    if (!(std::fabs(got[0] - want) <= room) || !(std::fabs(got[1] - want) <= room)) {
        std::printf("FAIL: file %d's %s: Law %g, ::Tunable %g, and its own design %g\n", TWIN, name, static_cast<double>(got[0]), static_cast<double>(got[1]), static_cast<double>(want));
        ++run.wrong;
    }
    run.name[run.cases] = name;
    run.value[run.cases] = want;
    ++run.cases;
}

/// The laws are declared as a user declares them, without braces, which call their constructor
#define TWIN_CASE(family, tick)                                                 \
    {                                                                           \
        Law<family::kRes, float>          law;                                  \
        Law<family::kRes, float>::Tunable tunable;                              \
        Law<family::kRes, float>::Dense   dense{damp::as<float>(family::kRes)}; \
        add(run, #family, law, tunable, dense, tick);                           \
    }                                                                           \
    static_assert(true)

/// Every family that deploys as a Law, in the order of law.hpp's table where it can be
TwinRun run_all() {
    TwinRun    run{};
    const auto loop = [](auto& law, int k) { return law.step(wave(k), 0.5F * wave(k + 3)); };
    const auto error = [](auto& law, int k) { return law.step(wave(k)); };
    const auto state = [](auto& law, int k) { return law.step(ColVec{wave(k), wave(k + 3)}); };
    const auto tracked_state = [](auto& law, int k) { return law.step(wave(k), ColVec{wave(k + 5), wave(k + 3)}); };
    const auto both = [](auto& law, int k) { const auto u = law.step(ColVec{wave(k), wave(k + 7)}, ColVec{wave(k + 5), wave(k + 3)}); return u[0] + (2.0F * u[1]); };
    const auto estimate = [](auto& filter, int k) { return filter.step(ColVec{wave(k)}, ColVec{wave(k + 3)})[0]; };

    TWIN_CASE(pid, loop);
    TWIN_CASE(pr, error);
    TWIN_CASE(lead_lag, error);
    TWIN_CASE(smc, loop);
    TWIN_CASE(stsmc, loop);
    TWIN_CASE(adrc, loop);
    TWIN_CASE(smith, loop);
    TWIN_CASE(repetitive, error);
    TWIN_CASE(esc, error);
    TWIN_CASE(lqr, state);
    TWIN_CASE(lqi, tracked_state);
    TWIN_CASE(lqgi, loop);
    TWIN_CASE(lqg_disturbance, loop);
    TWIN_CASE(feedforward, ([](auto& ff, int k) { return ff.control(ColVec{wave(k), wave(k + 1)}, ColVec{wave(k + 1), wave(k + 2)}); }));
    TWIN_CASE(nonlinear, ([](auto& of, int k) { return of.step(ColVec{wave(k), 0.1F}); }));
    TWIN_CASE(allocation, ([](auto& share, int k) { return share.step(ColVec{wave(k)})(0); }));
    TWIN_CASE(inverse, ([](auto& inv, int k) { return inv.step(damp::array{ColVec{wave(k)}, ColVec{wave(k + 1)}, ColVec{wave(k + 2)}}).u[0]; }));
    TWIN_CASE(mpc_state, state);
    TWIN_CASE(mpc, loop);
    TWIN_CASE(explicit_mpc, loop);
    TWIN_CASE(schedule, ([](auto& table, int k) { static_cast<void>(table.set_schedule(0.04F * static_cast<float>(k))); return table.step(wave(k), wave(k + 3)); }));
    TWIN_CASE(schedule_lqg, ([](auto& table, int k) { static_cast<void>(table.set_schedule(0.02F * static_cast<float>(k))); return table.step(wave(k)); }));
    TWIN_CASE(adaptive, ([](auto& running, int k) { static_cast<void>(k == 0 && running.set_plant(2.0)); return running.step(wave(k), 0.5F * wave(k + 3)); }));

    TWIN_CASE(prefilter, loop);
    TWIN_CASE(series, loop);
    TWIN_CASE(cascade, ([](auto& loops, int k) { return loops.step(wave(k), wave(k + 3), wave(k + 7)); }));
    TWIN_CASE(augment, loop);
    TWIN_CASE(sum, loop);
    TWIN_CASE(actuator_map, loop);
    TWIN_CASE(per_channel, ([](auto& filters, int k) { return filters.step(ColVec{wave(k), wave(k + 3)})[0]; }));
    TWIN_CASE(series_axes, both);
    TWIN_CASE(map_axes, both);
    TWIN_CASE(prefilter_axes, both);
    TWIN_CASE(feedforward_axes, both);

    TWIN_CASE(kalman, estimate);
    TWIN_CASE(observer, estimate);
    TWIN_CASE(mhe, estimate);
    TWIN_CASE(eso, ([](auto& eso, int k) { return eso.step(wave(k), wave(k + 3))[0]; }));
    TWIN_CASE(pll, ([](auto& pll, int k) { pll.step(std::cos(0.0331F * static_cast<float>(k))); return pll.frequency(); }));
    TWIN_CASE(foc, ([](auto& loops, int k) { return loops.step({.d = 0.0F, .q = 5.0F}, {.d = 0.0F, .q = wave(k)}, 10.0F, 24.0F).q; }));
    TWIN_CASE(flux_observer, ([](auto& observer, int k) { const float at = 0.0331F * static_cast<float>(k); observer.step({-3.0F * std::sin(at), 3.0F * std::cos(at)}, {-std::sin(at), std::cos(at)}); return observer.speed(); }));
    TWIN_CASE(sogi_fll, ([](auto& fll, int k) { fll.step(std::cos(0.0331F * static_cast<float>(k))); return fll.frequency(); }));
    TWIN_CASE(tracker, ([](auto& tracker, int k) { tracker.predict(1e-4F); tracker.update(SplitReal<float>{std::floor(0.5F * static_cast<float>(k))}, 1e-4F); return tracker.velocity(); }));
    TWIN_CASE(differentiator, error);
    TWIN_CASE(dob, ([](auto& dob, int k) { return dob.step(wave(k), wave(k + 3)); }));
    TWIN_CASE(innovation_dob, ([](auto& dob, int k) { dob.update(0.0F, wave(k)); return dob.compensate(0.0F); }));
    TWIN_CASE(complementary, ([](auto& filter, int k) { return filter.step(wave(k), wave(k + 3), 0.01F); }));
#if TWIN == 1
    TWIN_CASE(two_types, ([](auto& filter, int k) { filter.step(Vec3<float>{0.1F, wave(k), 0.0F}, Vec3<float>{1.0F, 0.0F, 9.0F}, 0.01F); return filter.orientation().y(); }));
#else
    TWIN_CASE(two_types, ([](auto& filter, int k) { return filter.step(wave(k), wave(k + 3), 0.01F); }));
#endif
    TWIN_CASE(madgwick, ([](auto& filter, int k) { filter.step(Vec3<float>{0.1F, wave(k), 0.0F}, Vec3<float>{1.0F, 0.0F, 9.0F}, 0.01F); return filter.orientation().y(); }));
    TWIN_CASE(mahony, ([](auto& filter, int k) { filter.step(Vec3<float>{0.1F, wave(k), 0.0F}, Vec3<float>{1.0F, 0.0F, 9.0F}, 0.01F); return filter.orientation().y(); }));
    TWIN_CASE(parameters, ([](auto& fit, int k) { return fit.step(ColVec{wave(k)}, ColVec{wave(k + 3)})[0]; }));
    TWIN_CASE(rls, ([](auto& rls, int k) { rls.update(ColVec{wave(k), wave(k + 3)}, 2.0F * wave(k)); return rls.state().theta(0); }));
    TWIN_CASE(plant_estimator, ([](auto& plant, int k) { plant.update(wave(k), wave(k + 3)); return plant.pole(); }));
    TWIN_CASE(drift_monitor, ([](auto& monitor, int k) { monitor.update(1.0F + wave(k)); return monitor.drift_score(); }));
    TWIN_CASE(first_order, error);
    TWIN_CASE(biquad, error);
    TWIN_CASE(low_pass, error);
    TWIN_CASE(sections, error);
    TWIN_CASE(fir, error);

    TWIN_CASE(shaper, error);
    TWIN_CASE(move, ([](auto& move, int /*k*/) { return move.step(0.05F).position; }));
    TWIN_CASE(cam, ([](auto& cam, int k) { return cam.follow(0.02F * static_cast<float>(k), 0.0F, 0.0F).position; }));

    // A Kalman design's KalmanFilter, which has no ::Tunable
    add(run, "recursive", Law<kalman::kRes, float>::Recursive{}, Law<kalman::kRes, float>::Recursive{}, KalmanFilter{kalman::kRes.as<float>()}, estimate);

    // A user's own matrix and pattern, against the dense product
    const auto apply = [](const auto& A, int k) { return (A * ColVec{wave(k), 1.0F})[TWIN]; };
    add(run, "ConstMatrix", ConstMatrix<own::kA>{}, ConstMatrix<own::kA>{}, own::kA, apply);
    PatternMatrix<own::kPattern, float> sparse;
    sparse.values[0] = 3.0F;
    const Matrix full = (TWIN == 0) ? Matrix{{1.0F, 3.0F}, {0.0F, 1.0F}} : Matrix{{1.0F, 0.0F}, {3.0F, 1.0F}};
    add(run, "PatternMatrix", sparse, sparse, full, apply);
    return run;
}

} // namespace

#if TWIN == 0
TwinRun run_twin_0() { return run_all(); }

int main() {
    const TwinRun first = run_twin_0();
    const TwinRun second = run_twin_1();
    size_t        alike = 0;
    for (size_t i = 0; i < first.cases; ++i) {
        // Twins that give the same commands would pass with either file's design
        if (std::fabs(first.value[i] - second.value[i]) <= 1e-2F * (1.0F + std::fabs(first.value[i]))) {
            std::printf("FAIL: the two files' %s designs give the same commands, %g: nothing is checked\n", first.name[i], static_cast<double>(first.value[i]));
            ++alike;
        }
    }
    const size_t wrong = first.wrong + second.wrong;
    std::printf("law_twins: %zu designs in each file, %zu whose laws run the other file's\n", first.cases, wrong);
    return (wrong + alike == 0) ? 0 : 1;
}
#else
TwinRun run_twin_1() { return run_all(); }
#endif

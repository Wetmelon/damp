// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_contract.cpp
 * @brief The SISO runtime contract (#142) and the estimators' (#152), checked for every runtime at
 *        compile time
 *
 * Every SISO law holds its limits behind a getter per kind and set_limits(opts...), a move limit among them,
 * hands over with track(u, r, y),
 * reports its command with last_command() and whether it runs with valid(), and is built from its
 * design's result (concepts.hpp: SisoLaw). A law on the whole contract is listed under "Full
 * contract", and every law is. One that lacks part of it gets a list of its own, "Known gaps", a
 * static_assert that it lacks it each: a PR that closes a gap breaks that line, and moves the law up.
 *
 * A `constexpr` design's three spellings, Law<kRes, T>, its ::Tunable and its ::Dense, are
 * checked against each other, for the SISO laws and for the matrix families (the LQ laws, the
 * observers, the ESO and MPC): what each holds, which retunes, and that they run the same law.
 *
 * Every law's ticks run under constant evaluation as well (AGENTS.md, Tenets), on each spelling: a row of
 * `ticks_at_compile_time`, and the matrix families' beside their runs.
 *
 * A runtime law default-constructed has no design, so it is not valid() until it is assigned one
 * (#256), as an estimator is; its Law and ::Tunable carry the design in their type.
 *
 * Every estimator says whether it runs with valid() and what its last update did with
 * last_status(), and is built from its design (concepts.hpp: RecursiveEstimator for the recursive
 * filters), with its own list of gaps.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "chain_law.hpp"
#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/action_governor.hpp"
#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/delay.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/lowpass.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/excitation.hpp"
#include "damp/identification/parameter_estimation.hpp"
#include "damp/identification/relay_autotune.hpp"
#include "damp/identification/rls.hpp"
#include "damp/identification/state_variable_filter.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/split_real.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"

using namespace damp;

namespace {

using PI = PIController<float>;
inline constexpr auto kCascaded = design::cascade(
    design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01),
    design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = -1.0, .upper = 1.0}, design::ActuatorRateLimits{.lower = -20.0, .upper = 20.0})
); // design::cascade (#88)
using CascadePI = Law<kCascaded, float>::Dense;
using SwitchedPI = SwitchedController<PI, PI, PI, float>;

/** @brief A table of PIs over one scheduling variable (design::schedule) and its spellings. */
struct kScheduledPi {
    static constexpr auto table = design::schedule({0.0, 1.0}, [](double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 2.0}, 0.01); });
    using Law = damp::Law<table, float>;          ///< The table in flash
    using Dense = damp::Law<table, float>::Dense; ///< The table in RAM
};

/** @brief A cascade's handover: track(u, r, y_outer, y_inner), as its step takes both readings. */
template<typename C, typename T>
concept CascadeTracking = requires(C c, T u, T r, T y_outer, T y_inner) { c.track(u, r, y_outer, y_inner); };

/** @brief An optimizer's handover: track(u), its operating point started from the input applied, as its step takes no reference. */
template<typename C, typename T>
concept OptimizerTracking = requires(C c, T u) { c.track(u); };

using ESC = ExtremumSeekingController<float>;
/** @brief The handover of a law with an error-form step(e): track(u, e). */
template<typename C, typename T>
concept ErrorTracking = requires(C c, T u, T e) { c.track(u, e); };

/** @brief A law with a move limit, a rate per second, read and set as the design's ActuatorRateLimits. */
template<typename C, typename T>
concept HoldsMoveLimit = HoldsLimits<C>
                      && requires(C& law, const C& c) {
                             { c.actuator_rate_limits() } -> damp::same_as<design::ActuatorRateLimits<1, T>>;
                             { law.set_limits(c.actuator_rate_limits()) } -> damp::same_as<bool>;
                         };

/** @brief The limits of a runtime are the library's storage, which no user reads (#701). */
template<typename C>
concept ShowsStorage = requires(const C& c) { c.limits(); };

} // namespace

// ---------------------------------------------------------------------------------------------
// Full contract
// ---------------------------------------------------------------------------------------------

static_assert(SisoLaw<PIDController<float>, float>);
static_assert(SisoLaw<PIDController<double>, double>);
static_assert(SisoLaw<PIController<float>, float>);
static_assert(SisoLaw<PDController<float>, float>);
static_assert(SisoLaw<PController<float>, float>);
static_assert(SisoLaw<PIDController<float, PIDMode::PID, void, Holds::point | Holds::handover>, float>); // about an operating point, with a Handover (#475)
static_assert(SisoLaw<PDController<float, Holds::point>, float>);
static_assert(SisoLaw<SMCController<float>, float>);
static_assert(SisoLaw<SMCController<double>, double>);
static_assert(SisoLaw<STSMCController<float>, float>);
static_assert(SisoLaw<SmithPredictor<16, float>, float>);
static_assert(SisoLaw<SmithPredictor<16, float, SMCController<float>>, float>);
static_assert(SisoLaw<SwitchedPI, float>);
static_assert(SisoLaw<kScheduledPi::Law, float> && SisoLaw<kScheduledPi::Dense, float>); // a table of PIs (design::schedule, #93)

// Each holds a move limit beside its actuator limit (#193), as the LQ laws and MPC do.
static_assert(HoldsMoveLimit<PIDController<float>, float> && HoldsMoveLimit<PController<float>, float> && HoldsMoveLimit<PRController<double, 3>, double>);
static_assert(HoldsMoveLimit<LeadLagController<float, 2>, float> && HoldsMoveLimit<SMCController<float>, float> && HoldsMoveLimit<STSMCController<float>, float>);
static_assert(HoldsMoveLimit<SmithPredictor<16, float>, float> && HoldsMoveLimit<SwitchedPI, float>);
static_assert(HoldsMoveLimit<CascadePI, float>); // the inner law's

// A limit is read as the option its design takes: none of them gives its storage, nor a getter for a kind it has not (#701).
static_assert(!ShowsStorage<PIDController<float>> && !ShowsStorage<PRController<float>> && !ShowsStorage<LeadLagController<float>> && !ShowsStorage<SMCController<float>> && !ShowsStorage<STSMCController<float>>);
static_assert(!ShowsStorage<ESC> && !ShowsStorage<SmithPredictor<16, float>> && !ShowsStorage<SwitchedPI> && !ShowsStorage<CascadePI> && !ShowsStorage<RelayAutotuner<float>>);
static_assert(!ShowsStorage<InnovationDOB<float>> && !ShowsStorage<DOB<1, 2, 1, 2, float>> && !ShowsStorage<RLS<2, float>> && !ShowsStorage<SOGIFLL<float>> && !ShowsStorage<SinglePhasePLL<float>>);
static_assert(!ShowsStorage<StateFeedback<LqShape{.nx = 2, .nu = 1}>> && !ShowsStorage<KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>> && !ShowsStorage<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>>);
template<typename C>
concept HasIntegralLimits = requires(const C& c) { c.integral_limits(); };
static_assert(HasIntegralLimits<PIDController<float>> && HasIntegralLimits<PRController<float>> && HasIntegralLimits<SmithPredictor<16, float>> && HasIntegralLimits<CascadePI>);
static_assert(!HasIntegralLimits<PController<float>> && !HasIntegralLimits<PDController<float>> && !HasIntegralLimits<SMCController<float>> && !HasIntegralLimits<SwitchedPI>);

// Cascade: not a SisoController (step(r, y_outer, y_inner)); its contract is its limits (the inner law's), track(u, r, y_outer, y_inner), last_command() and valid().
static_assert(HoldsLimits<CascadePI> && CascadeTracking<CascadePI, float> && ReportsCommand<CascadePI, float> && ReportsValidity<CascadePI>);

// ExtremumSeekingController: an optimizer (step(J, valid)), not a SisoController; its contract is its limits, track(u), last_command() and valid().
static_assert(HoldsLimits<ESC> && OptimizerTracking<ESC, float> && ReportsCommand<ESC, float> && ReportsValidity<ESC>);
static_assert(!SisoController<ESC, float>);
static_assert(!HoldsMoveLimit<ESC, float>); // its input is û plus a dither, which a move limit would clip: design::esc refuses an ActuatorRateLimits
static_assert(SisoLaw<PRController<float>, float> && ErrorTracking<PRController<float>, float>);
static_assert(SisoLaw<PRController<double, 3>, double>); // a bank, design::Harmonics
static_assert(SisoLaw<LeadLagController<float>, float> && ErrorTracking<LeadLagController<float>, float>);
static_assert(SisoLaw<LeadLagController<double, 2>, double>);                      // design::lead_lag's series
static_assert(SisoLaw<PRController<float, 1, void, Holds::handover>, float>);      // with a Handover (#522)
static_assert(SisoLaw<LeadLagController<float, 1, void, Holds::handover>, float>); // with a Handover, its pole at z = 0 (#523)

// RepetitiveController: a plug-in add-on (step(e)), clamped with the law it adds to, so it holds no limits of its own.
static_assert(ErrorTracking<RepetitiveController<64, float>, float>);
static_assert(ReportsCommand<RepetitiveController<64, float>, float> && ReportsValidity<RepetitiveController<64, float>>);

// ---------------------------------------------------------------------------------------------
// Built from a design: every runtime that is a law (not a composite) takes its design's result.
// ---------------------------------------------------------------------------------------------

static_assert(damp::constructible_from<PIDController<float>, design::PIDResult<float>>);
static_assert(damp::constructible_from<PRController<float>, design::PRResult<float>>);
static_assert(damp::constructible_from<PRController<float, 3>, design::PRResult<float, 3>>);
static_assert(damp::constructible_from<LeadLagController<float>, design::LeadLagResult<float>>);
static_assert(damp::constructible_from<LeadLagController<float, 2>, design::LeadLagResult<float, 2>>);
static_assert(damp::constructible_from<RepetitiveController<64, float>, design::RepetitiveResult<float, 0>>);
static_assert(damp::constructible_from<SMCController<float>, design::SMCResult<float>>);
static_assert(damp::constructible_from<STSMCController<float>, design::STSMCResult<float>>);
static_assert(damp::constructible_from<ExtremumSeekingController<float>, design::ESCResult<float>>);
static_assert(damp::constructible_from<SmithPredictor<16, float>, design::SmithPredictorResult<float, 16>>);

// ---------------------------------------------------------------------------------------------
// A constexpr design's Law has three spellings (#160). Law<kRes, T>, the default, takes its
// structure from the design (PID's narrowest mode, the PR bank's resonators, the lead-lag sections,
// the repetitive buffer, the Smith delay states and its primary's mode) and holds its gains as
// constants of the type, with no set_gains. ::Tunable has the same structure with its gains
// members, so it retunes with set_gains where its ::Dense does. ::Dense is the family's runtime,
// which any design of the same shape fits. RAM is Law ≤ ::Tunable ≤ ::Dense: every family's
// ::Tunable has gains the Law drops, so the Law is strictly smaller, and ::Tunable is smaller than
// the ::Dense where the structure leaves out a term (a PI, a Smith predictor's PI primary). A Smith
// predictor has no set_gains: it retunes through its primary.
// ---------------------------------------------------------------------------------------------

namespace {

inline constexpr double kPi = 3.14159265358979323846;

inline constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01, design::DerivativeFilter{.Tf = 0.02});
inline constexpr auto kPidRaw = design::pid(design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});                                                               // T_f = 0, b = c = 1, T_t = 0: no member
inline constexpr auto kIpd = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01, design::DerivativeFilter{.Tf = 0.02}, design::SetpointWeights{.b = 0.0, .c = 0.0}, design::AntiWindup{.tracking_time = 0.4}); // b = c = 0: no member
inline constexpr auto kPiLoop = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
inline constexpr auto kPidPoint = design::pid(StateSpace{.A = Matrix{{-2.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}}, 0.01, design::LoopShape{.crossover = 6.0}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::OperatingPoint{.x = {0.5}, .u = {0.5}, .y = {0.5}}, design::Handover{.fade_time = 0.05}); // about a point, with a Handover (#475)
inline constexpr auto kPiSlewed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-2.0}, .upper = {2.0}});                                                                                                           // 0.02 a tick
inline constexpr auto kPr = design::pr({.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4, design::Harmonics{{1, 5, 7}});
inline constexpr auto kLeadLag = design::lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, 1e-3);
inline constexpr auto kPrFaded = design::pr({.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::Handover{.fade_time = 0.01}); // #522
inline constexpr auto kLeadLagFaded = design::lead_lag({.K = 2.0, .z = 100.0, .p = 2.0 / 1e-3}, 1e-3, design::Handover{.fade_time = 0.01});                                                                     // its pole at z = 0 (#523)
inline constexpr auto kRepetitive = design::repetitive({.frequency = 50.0, .gain = 0.5}, 1e-4, design::BinomialFilter{.half_width = 2});
inline constexpr auto kSmc = design::smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, 0.01);
inline constexpr auto kStsmc = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3);
inline constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3);
inline constexpr auto kAdrc1 = design::adrc<1>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
inline constexpr auto kAdrcSlewed = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}});
inline constexpr auto kEsc = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lowpass_omega = 2.0 * kPi * 8.0}, 1e-3);
inline constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, design::InputDelay<12>{1.05}, design::SIMC{.tau_c = 1.0});
inline constexpr auto kChain = test::chain(kPiLoop, kPidRaw, 0.5);                                                                                                                                                                  // a composite (#430) of two PIDs
inline constexpr auto kChainNested = test::chain(kLeadLag, test::chain(detail::NoPart{}, kPiSlewed, 2.0), 0.5);                                                                                                                     // and of one within another, its outer part left out
inline constexpr auto kPrefiltered = design::prefilter(kPiSlewed, design::lowpass_2nd({.cutoff = 5.0}, 0.01));                                                                                                                      // design::prefilter (#434)
inline constexpr auto kPrefilteredPoint = design::prefilter(kPidPoint, design::lowpass_1st({.cutoff = 5.0}, 0.01));                                                                                                                 // on a law about a point
inline constexpr auto kSeries = design::series(kPiSlewed, design::notch({.center = 10.0, .Q = 1.0}, 0.01), design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}}); // design::series (#433)
inline constexpr auto kSeriesPoint = design::series(kPidPoint, design::lowpass_1st({.cutoff = 5.0}, 0.01));                                                                                                                         // on a law about a point
inline constexpr auto kAugmentDob = design::dob(StateSpace{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}, 0.01, design::DOBSpec{.bandwidth = 20.0});
inline constexpr auto kSum = design::augment(kPiSlewed, kAugmentDob, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}});                                                                                                                           // design::augment (#432)
inline constexpr auto kSumPoint = design::augment(kPidPoint, kAugmentDob);                                                                                                                                                                                                                                              // on a law about a point
inline constexpr auto kForward = design::feedforward(kPiSlewed, design::lowpass_1st({.cutoff = 5.0}, 0.01), design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}});                                                                                    // design::feedforward (#432)
inline constexpr auto kForwardPoint = design::feedforward(kPidPoint, 0.5);                                                                                                                                                                                                                                              // on a law about a point
inline constexpr auto kMapped = design::actuator_map(kPiSlewed, design::ActuatorCurve{.command = {-1.0, 0.0, 1.0}, .output = {-2.0, 0.0, 3.0}}, design::DeadZone{.lower = -0.1, .upper = 0.2}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}}); // design::actuator_map (#369)
inline constexpr auto kMappedPoint = design::actuator_map(kPidPoint, design::DeadZone{.lower = -0.1, .upper = 0.2});                                                                                                                                                                                                    // on a law about a point

/** @brief A law whose gains set_gains changes at run time: it takes back the gains it reports. */
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief The ::Tunable of @p Res in float holds no more than its ::Dense, and its Law strictly less than it: the gains it drops. */
template<const auto& Res>
inline constexpr bool ram_ordered = (sizeof(Law<Res, float>) < sizeof(typename Law<Res, float>::Tunable)) && (sizeof(typename Law<Res, float>::Tunable) <= sizeof(typename Law<Res, float>::Dense));

/** @brief The ::Tunable of @p Res in float retunes where its ::Dense does, and its Law never does. */
template<const auto& Res>
inline constexpr bool retunes_as_its_runtime = (Retunable<typename Law<Res, float>::Tunable> == Retunable<typename Law<Res, float>::Dense>) && !Retunable<Law<Res, float>>;

/** @brief The primary controller a Smith predictor @p S runs. */
template<typename S>
using primary_t = damp::remove_cvref_t<decltype(damp::declval<S&>().primary())>;

/** @brief Each of the three spellings of @p Res's Law in float is a SisoLaw. */
template<const auto& Res>
inline constexpr bool all_on_contract = SisoLaw<typename Law<Res, float>::Tunable, float> && SisoLaw<Law<Res, float>, float> && SisoLaw<typename Law<Res, float>::Dense, float>;

} // namespace

static_assert(ram_ordered<kPid> && retunes_as_its_runtime<kPid> && Retunable<Law<kPid, float>::Tunable>);
static_assert(ram_ordered<kPidRaw> && retunes_as_its_runtime<kPidRaw> && Retunable<Law<kPidRaw, float>::Tunable>);
static_assert(ram_ordered<kIpd> && retunes_as_its_runtime<kIpd> && Retunable<Law<kIpd, float>::Tunable>);
static_assert(ram_ordered<kPiLoop> && retunes_as_its_runtime<kPiLoop> && Retunable<Law<kPiLoop, float>::Tunable>);
static_assert(ram_ordered<kPiSlewed> && retunes_as_its_runtime<kPiSlewed> && Retunable<Law<kPiSlewed, float>::Tunable>);
static_assert(ram_ordered<kPr> && retunes_as_its_runtime<kPr> && Retunable<Law<kPr, float>::Tunable>);
static_assert(ram_ordered<kLeadLag> && retunes_as_its_runtime<kLeadLag> && Retunable<Law<kLeadLag, float>::Tunable>);
static_assert(ram_ordered<kSmc> && retunes_as_its_runtime<kSmc> && Retunable<Law<kSmc, float>::Tunable>);
static_assert(ram_ordered<kStsmc> && retunes_as_its_runtime<kStsmc> && Retunable<Law<kStsmc, float>::Tunable>);
static_assert(ram_ordered<kAdrc> && retunes_as_its_runtime<kAdrc> && Retunable<Law<kAdrc, float>::Tunable>);
static_assert(ram_ordered<kEsc> && retunes_as_its_runtime<kEsc> && Retunable<Law<kEsc, float>::Tunable>);
static_assert(ram_ordered<kRepetitive> && retunes_as_its_runtime<kRepetitive> && Retunable<Law<kRepetitive, float>::Tunable>);
static_assert(ram_ordered<kSmith> && retunes_as_its_runtime<kSmith> && !Retunable<Law<kSmith, float>::Tunable>);
static_assert(Retunable<primary_t<Law<kSmith, float>::Tunable>> && Retunable<primary_t<Law<kSmith, float>::Dense>>);
static_assert(!Retunable<primary_t<Law<kSmith, float>>>); // the primary's gains are the type's too

static_assert(ram_ordered<kChain> && all_on_contract<kChain>); // a composite is a law as any
static_assert(ram_ordered<kChainNested> && all_on_contract<kChainNested> && HoldsMoveLimit<Law<kChainNested, float>::Tunable, float>);
static_assert(ram_ordered<kPrefiltered> && all_on_contract<kPrefiltered> && HoldsMoveLimit<Law<kPrefiltered, float>::Tunable, float>);
static_assert(ram_ordered<kPrefilteredPoint> && all_on_contract<kPrefilteredPoint>);
static_assert(ram_ordered<kSeries> && all_on_contract<kSeries> && HoldsMoveLimit<Law<kSeries, float>::Tunable, float>);
static_assert(ram_ordered<kSeriesPoint> && all_on_contract<kSeriesPoint>);
static_assert(ram_ordered<kSum> && all_on_contract<kSum> && HoldsMoveLimit<Law<kSum, float>::Tunable, float>);
static_assert(ram_ordered<kSumPoint> && all_on_contract<kSumPoint>);
static_assert(ram_ordered<kForward> && all_on_contract<kForward> && HoldsMoveLimit<Law<kForward, float>::Tunable, float>);
static_assert(ram_ordered<kForwardPoint> && all_on_contract<kForwardPoint>);
static_assert(ram_ordered<kMapped> && all_on_contract<kMapped> && HoldsMoveLimit<Law<kMapped, float>::Tunable, float>);
static_assert(ram_ordered<kMappedPoint> && all_on_contract<kMappedPoint>);
static_assert(ram_ordered<kCascaded> && HoldsMoveLimit<Law<kCascaded, float>::Tunable, float> && CascadeTracking<Law<kCascaded, float>, float> && ReportsCommand<Law<kCascaded, float>, float> && ReportsValidity<Law<kCascaded, float>>);

// The structure is the design's: a PI's Law and a Smith predictor's with a PI primary hold no derivative,
// and a PID's Law no gain its design leaves out (T_f = 0, b and c at 1 or 0, T_t = 0).
static_assert(sizeof(Law<kPidRaw, float>::Tunable) < sizeof(Law<kPidRaw, float>::Dense));
static_assert(sizeof(Law<kIpd, float>::Tunable) < sizeof(Law<kIpd, float>::Dense));
static_assert(sizeof(Law<kPiLoop, float>::Tunable) < sizeof(Law<kPiLoop, float>::Dense));
static_assert(sizeof(Law<kSmith, float>::Tunable) < sizeof(Law<kSmith, float>::Dense));

// All three spellings are on the contract the ::Dense is on.
static_assert(all_on_contract<kPidRaw> && all_on_contract<kIpd>);
static_assert(all_on_contract<kPid> && all_on_contract<kPiLoop> && all_on_contract<kPiSlewed> && all_on_contract<kPr> && all_on_contract<kLeadLag>);
static_assert(all_on_contract<kSmc> && all_on_contract<kStsmc> && all_on_contract<kSmith>);
static_assert(all_on_contract<kAdrc> && all_on_contract<kAdrc1> && all_on_contract<kAdrcSlewed> && HoldsMoveLimit<Law<kAdrcSlewed, float>::Dense, float>); // ADRC is a SISO law, of any order (#91)
static_assert(SisoLaw<SmithPredictor<16, float, Law<kAdrc1, float>::Dense>, float>);                                                                       // and a Smith predictor's primary
static_assert(damp::constructible_from<Law<kAdrc, float>::Dense, decltype(kAdrc.as<float>())>);
static_assert(HoldsLimits<Law<kEsc, float>::Tunable> && OptimizerTracking<Law<kEsc, float>::Tunable, float> && ReportsCommand<Law<kEsc, float>::Tunable, float> && ReportsValidity<Law<kEsc, float>::Tunable>);
static_assert(ReadsLimits<Law<kEsc, float>> && OptimizerTracking<Law<kEsc, float>, float> && ReportsCommand<Law<kEsc, float>, float>);
static_assert(!HoldsLimits<Law<kEsc, float>>); // its limits are the type's, as its gains are
static_assert(ErrorTracking<Law<kRepetitive, float>::Tunable, float> && ReportsCommand<Law<kRepetitive, float>::Tunable, float> && ReportsValidity<Law<kRepetitive, float>::Tunable>);
static_assert(ErrorTracking<Law<kRepetitive, float>, float> && ReportsCommand<Law<kRepetitive, float>, float>);

// =============================================================================================
// The estimator side (#152). A recursive filter is a RecursiveEstimator (concepts.hpp):
// valid(), last_status(), state(), covariance(), predict(u), reset(), reset(x0), and reset(x0, P0), its
// measurement update returning whether the reading was taken, and built from its design (or its
// model and the KalmanNoise the designs take). The other estimators are checked on the share of
// it their shape has, and every design they are built from carries success, status and as<U>().
// =============================================================================================

namespace {

struct Cart { // ẋ = [v, u]: the nonlinear filters' model
    ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const { return ColVec<2, float>{x[1], u[0]}; }
};
struct CartPosition { // y = p
    ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

using KF = KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>;
using Mhe = MHE<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4}, float>;
using EKF = ExtendedKalmanFilter<Cart, float>;
using UKF = UnscentedKalmanFilter<Cart, float>;
using ESKF = ErrorStateKalmanFilter<6, float>;
using Attitude = ESKFOrientationFilter<float, 6>;
using Navigator = InsNavigator<float>;

/** @brief A measurement update through a Measurement h that returns nothing, last_status() saying whether the reading was taken: update(h, y, R). */
template<typename E, typename H, size_t NY, typename T>
concept UpdatesThrough = requires(E e, const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R) {
    requires std::is_void_v<decltype(e.update(h, y, R))>;
};

/** @brief A measurement update with a linear reading that returns nothing, last_status() saying whether it was taken: update(y, C, R). */
template<typename E, size_t NX, size_t NY, typename T>
concept UpdatesLinear = requires(E e, const ColVec<NY, T>& y, const Matrix<NY, NX, T>& C, const Matrix<NY, NY, T>& R) {
    requires std::is_void_v<decltype(e.update(y, C, R))>;
};

/** @brief An error-state update from an innovation through H that returns nothing, last_status() saying whether it was taken: update_innovation(ν, H, R). */
template<typename E, size_t NX, size_t NY, typename T>
concept UpdatesInnovation = requires(E e, const ColVec<NY, T>& nu, const Matrix<NY, NX, T>& H, const Matrix<NY, NY, T>& R) {
    requires std::is_void_v<decltype(e.update_innovation(nu, H, R))>;
};

/** @brief One estimator tick's rule (#294): the update with @p Args returns nothing, its outcome last_status(). */
template<typename E, typename... Args>
concept UpdatesInPlace = requires(E e, const Args&... args) {
    requires std::is_void_v<decltype(e.update(args...))>;
};

/** @brief One estimator tick's rule (#294): the step with @p Args returns the estimate @p Estimate (by const reference, a scalar by value). */
template<typename E, typename Estimate, typename... Args>
concept StepsTo = requires(E e, const Args&... args) {
    requires std::is_same_v<decltype(e.step(args...)), Estimate>;
};

/** @brief A filter that keeps the innovation of its own reading (#295). */
template<typename E>
concept KeepsInnovation = requires(const E& e) { e.innovation(); };

/** @brief A runtime that names a gain() beside its gains(): a name before the contract (#259). */
template<typename E>
concept NamesGain = requires(const E& e) { e.gain(); };

/** @brief An action governor's old setter, before its limits were limits() and set_limits (#259). */
template<typename G>
concept SetsBounds = requires(G& g) { g.set_bounds(g.limits().b); };

/** @brief A design result as every design's: success, a DesignStatus that says why it failed, and as<U>(). */
template<typename R>
concept CarriesStatus = requires(const R& r) {
    { r.success } -> damp::convertible_to<bool>;
    { r.status } -> damp::convertible_to<design::DesignStatus>;
    damp::as<float>(r);
};

} // namespace

// ---------------------------------------------------------------------------------------------
// Full contract: the recursive filters
// ---------------------------------------------------------------------------------------------

static_assert(RecursiveEstimator<KF, 2, 1, float> && UpdatesLinear<KF, 2, 1, float>);
static_assert(damp::constructible_from<KF, design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>> && damp::constructible_from<KF, StateSpace<2, 1, 1, float, 2, 1>, design::KalmanNoise<2, 1, float>>);
static_assert(RecursiveEstimator<EKF, 2, 1, float> && UpdatesThrough<EKF, CartPosition, 1, float>);
static_assert(damp::constructible_from<EKF, Cart, float, design::KalmanNoise<2, 0, float>>); // the model, Ts and the noise as design::kalman reads it
static_assert(RecursiveEstimator<UKF, 2, 1, float> && UpdatesThrough<UKF, CartPosition, 1, float>);
static_assert(damp::constructible_from<UKF, Cart, float, design::KalmanNoise<2, 0, float>>);

// ---------------------------------------------------------------------------------------------
// The error-state filters: valid(), last_status(), reset(δx₀, P₀) and an update that says whether
// it took the reading; the nominal state is outside the filter, so predict takes the error
// transition F and the step's dt (or an IMU sample and its dt), not u. Each is built from its
// design::ESKFResult, whose process noise is a density each predict integrates over its dt.
// ---------------------------------------------------------------------------------------------

static_assert(ReportsValidity<ESKF> && ReportsUpdateStatus<ESKF> && ResetsEstimate<ESKF, 6, float> && UpdatesInnovation<ESKF, 6, 3, float>);
static_assert(damp::constructible_from<ESKF, design::ESKFResult<6, 3, float>>);
static_assert(!RecursiveEstimator<ESKF, 6, 1, float>); // its shape: predict(F, dt), error_state()
static_assert(requires(ESKF e) { e.reset(); });        // forgets the last status, δx and P kept: its reset after an injection is reset_error_state(G)
static_assert(ReportsValidity<Attitude> && ReportsUpdateStatus<Attitude> && damp::constructible_from<Attitude, design::ESKFResult<6, 6, float>>);
static_assert(ReportsValidity<Navigator> && ReportsUpdateStatus<Navigator> && damp::constructible_from<Navigator, design::ESKFResult<kInsErrorDim, kInsMeasDim, float>>);

// ---------------------------------------------------------------------------------------------
// The fused-tick estimators (StateEstimator: step(y, u), state()), the parameter estimators and
// the disturbance observers, each built from its design and saying whether it runs.
// ---------------------------------------------------------------------------------------------

static_assert(StateEstimator<Mhe, 1, 1, 1, float> && ReportsValidity<Mhe> && ReportsUpdateStatus<Mhe>);
static_assert(damp::constructible_from<Mhe, design::MHEResult<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4}, float>>);
static_assert(StateEstimator<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, 2, 1, 1, float> && ReportsValidity<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>>);
static_assert(damp::constructible_from<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nw = 0, .nv = 0}, float>>);
static_assert(StateEstimator<ESO<2, float>, 3, 1, 1, float> && ReportsValidity<ESO<2, float>> && damp::constructible_from<ESO<2, float>, design::ESOResult<2, float>>);
static_assert(ReportsValidity<InnovationDOB<float>> && ReportsUpdateStatus<InnovationDOB<float>> && damp::constructible_from<InnovationDOB<float>, design::InnovationDOBResult<float>>);
static_assert(ReportsValidity<DOB<1, 2, 1, 2, float>> && ReportsUpdateStatus<DOB<1, 2, 1, 2, float>>);
static_assert(damp::constructible_from<DOB<1, 2, 1, 2, float>, design::DOBResult<1, 2, 1, 2, float>>);
static_assert(ReportsValidity<RLS<2, float>> && ReportsUpdateStatus<RLS<2, float>> && damp::constructible_from<RLS<2, float>, design::RLSResult<2, float>>);
static_assert(ReportsValidity<EncoderTracker<float>> && ReportsUpdateStatus<EncoderTracker<float>> && damp::constructible_from<EncoderTracker<float>, design::EncoderTrackerResult<float>>);
static_assert(ReportsValidity<StateVariableFilter<2, float>> && ReportsUpdateStatus<StateVariableFilter<2, float>>);
static_assert(damp::constructible_from<StateVariableFilter<2, float>, design::StateVariableFilterResult<float>>);
static_assert(ParameterEstimator<FirstOrderPlantEstimator<float>, 2, float>);
static_assert(ReportsValidity<ParameterDriftMonitor<float>> && ReportsUpdateStatus<ParameterDriftMonitor<float>> && damp::constructible_from<ParameterDriftMonitor<float>, design::ParameterDriftMonitorResult<double>>);
static_assert(CarriesStatus<design::ParameterDriftMonitorResult<double>> && CarriesStatus<design::FirstOrderPlantEstimatorResult<double>>);

// ---------------------------------------------------------------------------------------------
// One return type per tick (#294): predict and update return nothing, what the last update did is
// last_status(), and step returns the estimate it holds, by const reference (a scalar by value).
// A DOB's step returns its command u − d̂, as a law's does.
// ---------------------------------------------------------------------------------------------

using C1 = ColVec<1, float>;
static_assert(UpdatesInPlace<KF, ColVec<1, float>> && UpdatesInPlace<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, C1> && UpdatesInPlace<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, C1, C1>);
static_assert(UpdatesInPlace<Mhe, C1> && UpdatesInPlace<ESO<2, float>, C1>);
static_assert(UpdatesInPlace<InnovationDOB<float>, float, float> && UpdatesInPlace<RLS<2, float>, ColVec<2, float>, float> && UpdatesInPlace<EncoderTracker<float>, SplitReal<float>, float>);
static_assert(UpdatesInPlace<FirstOrderPlantEstimator<float>, float, float> && UpdatesInPlace<ParameterDriftMonitor<float>, float>);
static_assert(requires(Navigator n, const Vec3<float>& p, const Matrix<3, 3, float>& R) {
    requires std::is_void_v<decltype(n.update_position(p))> && std::is_void_v<decltype(n.update_velocity(p, R))> && std::is_void_v<decltype(n.update_zupt(R))>;
});
static_assert(requires(RLS<2, float> r, const ColVec<2, float>& phi) { // the model's output is a query, not a time update
    { r.output(phi) } -> std::same_as<float>;
});
static_assert(StepsTo<KF, const ColVec<2, float>&, C1, C1> && StepsTo<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, const ColVec<2, float>&, C1, C1>);
static_assert(StepsTo<Mhe, const ColVec<1, float>&, C1, C1> && StepsTo<ESO<2, float>, const ColVec<3, float>&, C1, C1>);
static_assert(StepsTo<ComplementaryFilter<float>, const Quaternion<float>&, Vec3<float>, Vec3<float>, float> && StepsTo<ComplementaryFilter<float, float>, float, float, float, float>);
static_assert(StepsTo<MadgwickFilter<float>, const Quaternion<float>&, Vec3<float>, Vec3<float>, Vec3<float>, float>);
static_assert(StepsTo<MahonyFilter<float>, const Quaternion<float>&, Vec3<float>, Vec3<float>, Vec3<float>, float>);
static_assert(StepsTo<ESKFOrientationFilter<float, 6>, const Quaternion<float>&, Vec3<float>, Vec3<float>, Vec3<float>, float, Vec3<float>, Vec3<float>>);
static_assert(!StepsTo<ESKFOrientationFilter<float, 6>, const Quaternion<float>&, Vec3<float>, Vec3<float>, Vec3<float>, float>); // the local field has no default (#516)
static_assert(StepsTo<ESKFOrientationFilter<float, 3>, const Quaternion<float>&, Vec3<float>, Vec3<float>, float>);
static_assert(StepsTo<kinematics::SerialArmPoseFilter<2, float>, const damp::array<float, 2>&, damp::array<ImuSample<float>, 3>, float>);
static_assert(ReportsValidity<kinematics::SerialArmPoseFilter<2, float>> && ReportsUpdateStatus<kinematics::SerialArmPoseFilter<2, float>> && CarriesStatus<design::SerialArmPoseResult<2, double>>);
static_assert(requires(kinematics::SerialArmPoseFilter<2, float> a, const damp::array<ImuSample<float>, 3>& imus, const Vec3<float>& p) {
    requires damp::is_same_v<decltype(a.set_state(a.state())), bool> && damp::is_same_v<decltype(a.reset(a.state())), bool> && damp::is_same_v<decltype(a.reset(a.state(), a.covariance())), bool>;
    requires std::is_void_v<decltype(a.predict(imus, 0.01F))> && std::is_void_v<decltype(a.update_joint(0, 0.1F))> && std::is_void_v<decltype(a.update_position(2, p))>;
});
static_assert(StepsTo<StateVariableFilter<2, float>, const damp::array<FilteredSignal<float>, 2>&, ColVec<2, float>>);
static_assert(StepsTo<SinglePhasePLL<float>, TurnPhase<float>, float> && StepsTo<SinglePhasePLL<float>, TurnPhase<float>, float, float>); // θ̂ of its sample, in turns
static_assert(StepsTo<ThreePhasePLL<float>, TurnPhase<float>, ColVec<3, float>> && StepsTo<DSOGIPLL<float>, TurnPhase<float>, AlphaBeta<float>>);
static_assert(StepsTo<SOGIFLL<float>, float, float>);
static_assert(StepsTo<DOB<1, 2, 1, 2, float>, float, float, float>); // the command, as a law's step
static_assert(StepsTo<ExactDifferentiator<float>, float, float>);    // ḟ, by value

// What a tick that is all step did with its sample: the PLLs, the SOGI-FLL and the differentiator.
static_assert(ReportsUpdateStatus<SinglePhasePLL<float>> && ReportsUpdateStatus<ThreePhasePLL<float>> && ReportsUpdateStatus<DSOGIPLL<float>>);
static_assert(ReportsUpdateStatus<SOGIFLL<float>> && ReportsUpdateStatus<ExactDifferentiator<float>>);

// The INS aiding helpers are the ESKF's measurement updates: they return nothing, the filter's
// last_status() says whether the reading was taken.
static_assert(requires(ErrorStateKalmanFilter<kInsErrorDim, float>& f, InsState<float>& x, const Vec3<float>& p, const Matrix<3, 3, float>& R) {
    requires std::is_void_v<decltype(ins_update_position(f, x, p, R))> && std::is_void_v<decltype(ins_update_velocity(f, x, p, R))>;
    requires std::is_void_v<decltype(ins_update_zupt(f, x, R))> && std::is_void_v<decltype(ins_update_orientation(f, x, Quaternion<float>{}, R))>;
    requires std::is_void_v<decltype(ins_update_pose(f, x, p, Quaternion<float>{}, R, R))>;
});

// A filter with a reading of its own keeps the last innovation of that reading; the EKF and the
// UKF, whose readings each bring their size, keep none.
static_assert(requires(const KF& k, const ESO<2, float>& e) {
    { k.innovation() } -> std::same_as<const ColVec<1, float>&>;
    { e.innovation() } -> std::same_as<const ColVec<1, float>&>;
});
static_assert(!KeepsInnovation<EKF> && !KeepsInnovation<UKF>);

// The orientation filters tuned by a gain or τ: built from their design (design::complementary,
// madgwick, mahony), valid() on whether it succeeded, last_status() on whether the step's readings
// could be used, reset(). No gain alone builds one.
static_assert(ReportsValidity<ComplementaryFilter<float>> && ReportsUpdateStatus<ComplementaryFilter<float>>);
static_assert(ReportsValidity<ComplementaryFilter<float, float>> && ReportsUpdateStatus<ComplementaryFilter<float, float>>);
static_assert(ReportsValidity<MadgwickFilter<float>> && ReportsUpdateStatus<MadgwickFilter<float>>);
static_assert(ReportsValidity<MahonyFilter<float>> && ReportsUpdateStatus<MahonyFilter<float>>);
static_assert(damp::constructible_from<ComplementaryFilter<float>, design::ComplementaryResult<double>> && damp::constructible_from<ComplementaryFilter<float, float>, design::ComplementaryResult<double, design::ScalarEstimate>>);
static_assert(damp::constructible_from<MadgwickFilter<float>, design::MadgwickResult<double>> && damp::constructible_from<MahonyFilter<float>, design::MahonyResult<double>>);
static_assert(!damp::constructible_from<ComplementaryFilter<float>, float> && !damp::constructible_from<ComplementaryFilter<float, float>, float>);
static_assert(!damp::constructible_from<MadgwickFilter<float>, float> && !damp::constructible_from<MahonyFilter<float>, float, float>);

// The fixed-gain filters refuse a reading that is not finite, or any reading when not valid() (#187).
static_assert(ReportsValidity<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>> && ReportsUpdateStatus<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>>);
static_assert(ReportsValidity<ESO<2, float>> && ReportsUpdateStatus<ESO<2, float>>);

// Every estimator design carries success, its status and as<U>().
static_assert(CarriesStatus<design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nw = 0, .nv = 0}, double>> && CarriesStatus<design::MHEResult<MheShape{.nx = 1, .nu = 1, .ny = 1, .nh = 4}, double>> && CarriesStatus<design::ESOResult<2, double>>);
static_assert(CarriesStatus<design::ESKFResult<6, 3, double>> && CarriesStatus<design::ESKFResult<kInsErrorDim, kInsMeasDim, double>>);
static_assert(CarriesStatus<design::InnovationDOBResult<double>> && CarriesStatus<design::DOBResult<1, 2, 1, 2, double>>);
static_assert(CarriesStatus<design::RLSResult<2, double>> && CarriesStatus<design::StateVariableFilterResult<double>>);
static_assert(CarriesStatus<design::ChirpResult<double>> && CarriesStatus<design::ImpulseResult<double>> && CarriesStatus<design::MultiSineResult<3, double>>);
static_assert(CarriesStatus<design::PRBSResult<double>> && CarriesStatus<design::RampResult<double>> && CarriesStatus<design::StepResult<double>>);
static_assert(CarriesStatus<design::StepTrainResult<double>> && CarriesStatus<design::SteppedSineResult<3, double>>);
static_assert(CarriesStatus<design::ComplementaryResult<double>> && CarriesStatus<design::MadgwickResult<double>> && CarriesStatus<design::MahonyResult<double>>);

// ---------------------------------------------------------------------------------------------
// Known gaps on the estimator side, each a static_assert(!…) of what the estimator lacks, until a
// PR closes it and moves the estimator up.
// ---------------------------------------------------------------------------------------------


namespace {

/**
 * @brief The largest difference over @p n ticks between the commands of @p Res's three spellings
 *        in @p T: the ::Tunable's and the Law's, each against ::Dense's, relative to
 *        1 + |its command|
 *
 * Each tick is evaluated into a local before it is compared: two inlined copies of one formula
 * may round apart under -ffast-math and fused multiply-adds, and a constant folds where a member
 * is loaded, so the three agree to a few ulps of the command, carried on by the law's memory,
 * never bit for bit.
 */
template<const auto& Res, typename T, typename Tick>
constexpr double worst_of_three(Tick tick, int n) {
    Law<Res, T>                   constant;
    typename Law<Res, T>::Tunable law;
    typename Law<Res, T>::Dense   runtime{Res};
    double                        worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const T      uc = tick(constant, k);
        const T      ul = tick(law, k);
        const T      ur = tick(runtime, k);
        const double scale = 1.0 + damp::abs(static_cast<double>(ur));
        worst = std::max({worst, damp::abs(static_cast<double>(uc) - static_cast<double>(ur)) / scale, damp::abs(static_cast<double>(ul) - static_cast<double>(ur)) / scale});
    }
    return worst;
}

/** @brief A reference that keeps every law inside its limits and away from a steady state. */
template<typename T>
constexpr T reference_at(int k) {
    return static_cast<T>(0.5 * damp::sin(0.05 * k));
}

/** @brief The reading paired with reference_at. */
template<typename T>
constexpr T reading_at(int k) {
    return static_cast<T>((0.3 * damp::sin(0.031 * k)) + 0.1);
}

/** @brief Tick @p k of a law's every form: step, once an input applied that was not the command (back_calculate), and once a handover (track). */
inline constexpr auto kEveryTick = []<typename L>(L& law, int k) {
    using T = damp::remove_cvref_t<decltype(law.last_command())>;
    const T r = reference_at<T>(k);
    const T y = reading_at<T>(k);
    const T applied = static_cast<T>(0.2);
    T       u{};
    if constexpr (SisoLaw<L, T>) {
        if (k == 3) {
            law.track(applied, r, y);
        }
        u = law.step(r, y);
    } else {
        if (k == 3) {
            if constexpr (OptimizerTracking<L, T>) {
                law.track(applied);
            } else {
                law.track(applied, r - y);
            }
        }
        u = law.step(r - y); // an error, or an ESC's objective
    }
    if (k == 1) {
        law.back_calculate(static_cast<T>(0.5) * u);
    }
    return u;
};

/** @brief Whether the three spellings of every design of @p Res tick under constant evaluation, and give the same commands there. */
template<const auto&... Res>
inline constexpr bool ticks_at_compile_time = ((worst_of_three<Res, float>(kEveryTick, 6) <= 1024.0 * static_cast<double>(eps<float>())) && ...);

} // namespace

// Every SISO law's ticks are constant-evaluated (AGENTS.md, Tenets), on its Law, its ::Tunable, and its ::Dense.
static_assert(ticks_at_compile_time<kPid, kPidRaw, kIpd, kPiLoop, kPidPoint, kPiSlewed>);
static_assert(ticks_at_compile_time<kPr, kPrFaded, kLeadLag, kLeadLagFaded, kRepetitive>);
static_assert(ticks_at_compile_time<kSmc, kStsmc, kAdrc, kAdrc1, kAdrcSlewed, kEsc, kSmith>);
static_assert(ticks_at_compile_time<kChain, kChainNested, kPrefiltered, kPrefilteredPoint, kSeries, kSeriesPoint>);
static_assert(ticks_at_compile_time<kSum, kSumPoint, kForward, kForwardPoint, kMapped, kMappedPoint, kScheduledPi::table>);

/** @brief Whether each composite and wrapper built from a design in @p T, `Series law{res}`, is deduced to run in it. */
template<typename T>
inline constexpr bool deduced_in = detail::laws_run_in<
    T,
    decltype(test::Chain{damp::as<T>(kChain)}),
    decltype(Prefilter{damp::as<T>(kPrefiltered)}),
    decltype(Series{damp::as<T>(kSeries)}),
    decltype(Sum{damp::as<T>(kSum)}),
    decltype(Sum{damp::as<T>(kForward)}),
    decltype(ActuatorMap{damp::as<T>(kMapped)}),
    decltype(SmithPredictor{damp::as<T>(kSmith)}),
    decltype(SmithPredictor{PIController{damp::as<T>(kPiLoop)}, damp::as<T>(kSmith)}),
    decltype(Scheduled{damp::as<T>(kScheduledPi::table)}),
    decltype(SwitchedController{PIController{damp::as<T>(kPiLoop)}, PIController{damp::as<T>(kPiLoop)}, PIController{damp::as<T>(kPiLoop)}})>;
static_assert(deduced_in<float> && deduced_in<double>);

TEST_SUITE("Runtime contract") {
    TEST_CASE("a recursive filter that cannot run changes nothing and refuses every reading") {
        KF   kf{};
        EKF  ekf{};
        UKF  ukf{};
        ESKF eskf{};
        CHECK_FALSE(kf.valid());
        CHECK_FALSE(ekf.valid());
        CHECK_FALSE(ukf.valid());
        CHECK_FALSE(eskf.valid());
        const ColVec<1, float> u{1.0F};
        kf.predict(u);
        ekf.predict(u);
        ukf.predict(u);
        CHECK(kf.state()[1] == 0.0F);
        CHECK(ekf.state()[1] == 0.0F);
        CHECK(ukf.state()[1] == 0.0F);
        kf.update(ColVec<1, float>{1.0F}, Matrix<1, 2, float>{{1.0F, 0.0F}}, 1.0F);
        CHECK(kf.last_status() == UpdateStatus::refused);
        ekf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F);
        CHECK(ekf.last_status() == UpdateStatus::refused);
        ukf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F);
        CHECK(ukf.last_status() == UpdateStatus::refused);
        eskf.update_innovation(ColVec<1, float>{1.0F}, Matrix<1, 6, float>{{1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F}}, 1.0F);
        CHECK(eskf.last_status() == UpdateStatus::refused);

        // The same filters from a model and its noise run, and take the reading.
        EKF running_ekf{Cart{}, 0.01F, {.Q = Matrix<2, 2, float>::identity()}};
        UKF running_ukf{Cart{}, 0.01F, {.Q = Matrix<2, 2, float>::identity()}};
        REQUIRE(running_ekf.valid());
        REQUIRE(running_ukf.valid());
        running_ekf.predict(u);
        running_ukf.predict(u);
        running_ekf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F);
        CHECK(running_ekf.last_status() == UpdateStatus::ok);
        running_ukf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F);
        CHECK(running_ukf.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("an estimator handed a reading while not valid() reports refused, never the status it had") {
        //! ESKFOrientationFilter and InsNavigator skipped the update and kept the last one's status.
        const float       nan = damp::test::runtime_nan<float>();
        const Vec3<float> level{0.0F, 0.0F, 9.81F};
        const Vec3<float> north{0.0F, 1.0F, 0.0F};
        const Vec3<float> gravity = gravity_nav(NavFrame::ENU, kStandardGravity<float>);

        // Default-constructed: no design to run.
        ESKFOrientationFilter<float, 6> marg{};
        ESKFOrientationFilter<float, 3> imu{};
        Navigator                       nav{};
        marg.step(level, Vec3<float>{}, north, 0.01F, gravity, north);
        imu.step(level, Vec3<float>{}, 0.01F);
        nav.update_position(Vec3<float>{});
        CHECK(marg.last_status() == UpdateStatus::refused);
        CHECK(imu.last_status() == UpdateStatus::refused);
        CHECK(nav.last_status() == UpdateStatus::refused);

        // Running with an update taken: a covariance that is not one is refused, and the filter runs on (#589).
        constexpr design::AttitudeNoise<double> noise{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3, .mag_std = 3.0};
        ESKFOrientationFilter<float, 6>         running{design::eskf_marg(noise)};
        running.step(level, Vec3<float>{}, north, 0.01F, gravity, north);
        REQUIRE(running.last_status() == UpdateStatus::ok);
        CHECK_FALSE(running.set_covariance(Matrix<6, 6, float>::identity() * nan));
        CHECK(running.valid());
        running.step(level, Vec3<float>{}, north, 0.01F, gravity, north);
        CHECK(running.last_status() == UpdateStatus::ok);

        const auto ins = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2});
        Navigator  aided{ins, NavFrame::ENU};
        aided.update_position(Vec3<float>{});
        REQUIRE(aided.last_status() == UpdateStatus::ok);
        InsState<float> x0{};
        x0.q = Quaternion<float>::identity();
        CHECK_FALSE(aided.reset(x0, Matrix<kInsErrorDim, kInsErrorDim, float>::identity() * nan));
        CHECK(aided.valid());
        aided.update_velocity(Vec3<float>{}, Matrix<3, 3, float>::identity());
        CHECK(aided.last_status() == UpdateStatus::ok);

        // A navigator whose error filter runs but whose position R is not a covariance.
        Navigator bad_r{design::KalmanNoise{.Q = ins.Q.as<float>(), .R = Matrix<3, 3, float>::identity() * nan}, design::InitialCovariance{.P0 = ins.P0.as<float>()}, NavFrame::ENU};
        REQUIRE(bad_r.filter().valid());
        REQUIRE_FALSE(bad_r.valid());
        bad_r.update_position(Vec3<float>{});
        CHECK(bad_r.last_status() == UpdateStatus::refused);

        // The rest of the estimators #181 and #194 put on the contract, default-constructed.
        ComplementaryFilter<float>        comp{};
        ComplementaryFilter<float, float> scalar{};
        MadgwickFilter<float>             madgwick{};
        MahonyFilter<float>               mahony{};
        DOB<1, 2, 1, 2, float>            dob{};
        StateVariableFilter<2, float>     svf{};
        InnovationDOB<float>              innovation_dob{};
        RLS<2, float>                     rls{};
        comp.step(level, Vec3<float>{}, 0.01F);
        scalar.step(1.0F, 0.0F, 0.01F);
        madgwick.step(level, Vec3<float>{}, north, 0.01F);
        mahony.step(level, Vec3<float>{}, north, 0.01F);
        (void)dob.step(1.0F, 0.5F);
        svf.step(ColVec<2, float>{1.0F, 1.0F});
        innovation_dob.update(0.0F, 1.0F);
        rls.update(ColVec<2, float>{1.0F, 1.0F}, 1.0F);
        for (const UpdateStatus status : {comp.last_status(), scalar.last_status(), madgwick.last_status(), mahony.last_status(), dob.last_status(), svf.last_status(), innovation_dob.last_status(), rls.last_status()}) {
            CHECK(status == UpdateStatus::refused);
        }

        // MHE reports its update as every estimator does, and its QP's status beside it, Refused when there was no design to solve on (#184).
        static_assert(damp::is_same_v<decltype(Mhe{}.last_status()), UpdateStatus>);
        Mhe mhe{};
        REQUIRE_FALSE(mhe.valid());
        REQUIRE(mhe.last_status() == UpdateStatus::ok);
        CHECK(mhe.last_qp_status() == QPStatus::Success);
        mhe.update(ColVec<1, float>{1.0F});
        CHECK(mhe.last_status() == UpdateStatus::refused);
        CHECK(mhe.last_qp_status() == QPStatus::Refused);
        mhe.reset();
        CHECK(mhe.last_status() == UpdateStatus::ok);
        CHECK(mhe.last_qp_status() == QPStatus::Success);
        (void)mhe.step(ColVec<1, float>{1.0F}, ColVec<1, float>{0.0F});
        CHECK(mhe.last_status() == UpdateStatus::refused);
        CHECK(mhe.last_qp_status() == QPStatus::Refused);
    }

    TEST_CASE_TEMPLATE("DOB, StateVariableFilter, and InnovationDOB refuse a reading that is not finite, and say so", T, float, double) {
        const T nan = damp::test::runtime_nan<T>();
        const T inf = damp::test::runtime_inf<T>();

        // DOB: the filters and d̂ hold through the refused sample, and the command is less the d̂ held.
        const auto dob_design = design::detail::dob_from(damp::array<double, 1>{0.1}, damp::array<double, 2>{1.0, -0.9}, damp::array<double, 1>{0.2}, damp::array<double, 2>{1.0, -0.8});
        REQUIRE(dob_design.success);
        DOB<1, 2, 1, 2, T> dob{damp::as<T>(dob_design)};
        for (int k = 0; k < 10; ++k) {
            (void)dob.step(static_cast<T>(0.1 * k), static_cast<T>(0.5));
        }
        CHECK(dob.last_status() == UpdateStatus::ok);
        for (const T bad : {nan, inf}) {
            (void)dob.step(T{1}, static_cast<T>(0.5)); // a good one first, so the refusal must write the status
            REQUIRE(dob.last_status() == UpdateStatus::ok);
            const T d_hat = dob.disturbance_estimate();
            CHECK(static_cast<double>(dob.step(bad, static_cast<T>(0.5))) == doctest::Approx(static_cast<double>(static_cast<T>(0.5) - d_hat)).epsilon(4.0 * static_cast<double>(eps<T>())));
            CHECK(dob.last_status() == UpdateStatus::refused);
            CHECK(dob.disturbance_estimate() == d_hat);
        }
        (void)dob.step(static_cast<T>(1.0), nan); // a NaN command is returned as it is, never held
        CHECK(dob.last_status() == UpdateStatus::ok);
        CHECK(damp::isfinite(dob.step(static_cast<T>(1.0), static_cast<T>(0.5))));
        dob.reset();
        CHECK(dob.last_status() == UpdateStatus::ok);
        DOB<1, 2, 1, 2, T> inert{};
        CHECK(inert.step(T{1}, static_cast<T>(0.5)) == static_cast<T>(0.5));
        CHECK(inert.last_status() == UpdateStatus::refused);

        // StateVariableFilter: a sample with a NaN in any channel is refused whole, every channel held.
        StateVariableFilter<2, T> svf{design::state_variable_filter({.cutoff = 20.0}, 1e-3)};
        for (int k = 0; k < 10; ++k) {
            svf.step(ColVec<2, T>{static_cast<T>(k), static_cast<T>(2 * k)});
        }
        CHECK(svf.last_status() == UpdateStatus::ok);
        for (const T bad : {nan, inf}) {
            svf.step(ColVec<2, T>{T{3}, T{5}}); // a good one first, so the refusal must write the status
            REQUIRE(svf.last_status() == UpdateStatus::ok);
            const FilteredSignal<T> first = svf[0];
            svf.step(ColVec<2, T>{T{1}, bad});
            CHECK(svf.last_status() == UpdateStatus::refused);
            CHECK(svf[0].x == first.x);
            CHECK(svf[0].dx == first.dx);
            CHECK(damp::isfinite(svf[1].ddx));
        }
        svf.reset();
        CHECK(svf.last_status() == UpdateStatus::ok);
        StateVariableFilter<2, T> no_design{};
        no_design.step(ColVec<2, T>{T{1}, T{1}});
        CHECK(no_design.last_status() == UpdateStatus::refused);

        // InnovationDOB: an innovation that is not finite is refused, d̂ held.
        InnovationDOB<T> innovation_dob{damp::as<T>(design::innovation_dob({.bandwidth = 700.0}, 1e-3))};
        const auto       refused = [&innovation_dob](T y_predicted, T y_measured) { // after a good reading, so the refusal must write the status
            innovation_dob.update(T{0}, T{1});
            REQUIRE(innovation_dob.last_status() == UpdateStatus::ok);
            const T held = innovation_dob.disturbance_estimate();
            innovation_dob.update(y_predicted, y_measured);
            CHECK(innovation_dob.last_status() == UpdateStatus::refused);
            CHECK(innovation_dob.disturbance_estimate() == held);
        };
        for (const T bad : {nan, inf}) {
            refused(T{0}, bad);
            refused(bad, T{0});
        }
    }

    TEST_CASE("every SISO runtime is checked against the contract at compile time") {
        CHECK(SisoLaw<PIDController<float>, float>); // the static_asserts above are the test
    }

    TEST_CASE_TEMPLATE("set_limits takes the design's options: one kind leaves the others, several are all or nothing, and a bad box is refused (#591, #701)", T, float, double) {
        using test::check_limits;
        const design::ActuatorLimits     u{.lower = T{-0.75}, .upper = T{0.5}};
        const design::ActuatorRateLimits du{.lower = T{-7}, .upper = T{6}};
        const design::IntegralLimits     i{.lower = T{-0.25}, .upper = T{0.375}};
        const design::DisturbanceLimits  d{.lower = T{-3}, .upper = T{2}};
        using Loop = typename Law<kPiLoop, T>::Dense;
        const Loop loop{kPiLoop};
        check_limits(typename Law<kPid, T>::Dense{kPid}, u, du, i);
        check_limits(loop, i, u, du); // in any order
        check_limits(PController<T>{design::pid(design::Parallel{.Kp = T{2}}, static_cast<T>(0.01))}, du, u);
        check_limits(PRController<T>{design::pr({.Kp = T{1}, .Ki = T{20}, .frequency = T{50}}, static_cast<T>(1e-3))}, u, du, i);
        check_limits(typename Law<kSmc, T>::Dense{kSmc}, u, du);
        check_limits(typename Law<kStsmc, T>::Dense{kStsmc}, u, du);
        check_limits(typename Law<kLeadLag, T>::Dense{kLeadLag}, u, du);
        check_limits(typename Law<kEsc, T>::Dense{kEsc}, u, design::OptimumLimits{.lower = T{-0.5}, .upper = T{0.25}});
        check_limits(SwitchedController<Loop, Loop, Loop, T>{loop, loop, loop}, u, du);
        check_limits(typename Law<kCascaded, T>::Dense{kCascaded}, u, du, i);
        check_limits(SmithPredictor{damp::as<T>(kSmith)}, u, du, i);
        check_limits(typename Law<kSeries, T>::Dense{kSeries}, u, du);
        check_limits(typename Law<kSum, T>::Dense{kSum}, u, du);
        check_limits(typename Law<kPrefiltered, T>::Dense{kPrefiltered}, u, du, i);
        check_limits(InnovationDOB<T>{design::innovation_dob({.bandwidth = 700.0}, 1e-3)}, d);
        check_limits(DOB{design::dob(StateSpace{.A = Matrix{{T{-1}}}, .B = Matrix{{T{1}}}, .C = Matrix{{T{1}}}}, static_cast<T>(0.01), design::DOBSpec{.bandwidth = T{20}})}, d);
        check_limits(RLS<2, T>{design::rls<2>({.memory = 1.0, .p0 = 100.0}, 0.01)}, design::ParameterLimits{.lower = {T{-1}, T{0}}, .upper = {T{1}, T{9}}});
        check_limits(RelayAutotuner<T>{design::relay_test({.amplitude = 0.25}, 0.01, design::OperatingPoint{.x = {}, .u = {0.0}, .y = {1.0}})}, u);
        const design::FrequencyLimits band{.lower = T{46}, .upper = T{57}};
        check_limits(SOGIFLL{design::sogi_fll({.frequency = T{50}}, static_cast<T>(1e-3))}, band);
        check_limits(SinglePhasePLL<T>{design::pll({.frequency = T{50}, .omega_n = T{60}}, static_cast<T>(1e-4), design::SinglePhase{})}, band);
    }

    TEST_CASE("set_limits takes an option in the design's scalar, an end left out unbounded, on a float law (#701)") {
        PIController<float> pi{design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01, design::ActuatorLimits{.lower = -2.0, .upper = 2.0}).as<float>()};
        REQUIRE(pi.set_limits(design::ActuatorLimits{.upper = 0.75}, design::ActuatorRateLimits{.lower = -5, .upper = 5})); // double, and integers
        CHECK(pi.actuator_limits().upper[0] == 0.75f);
        CHECK(pi.actuator_limits().lower[0] == -damp::numeric_limits<float>::max());
        CHECK(pi.actuator_rate_limits().upper[0] == 5.0f);
        auto lim = pi.actuator_limits(); // one end moved, the unbounded one stays
        lim.upper = 0.5f;
        REQUIRE(pi.set_limits(lim));
        CHECK(pi.actuator_limits().lower[0] == -damp::numeric_limits<float>::max());
        CHECK(pi.step(10.0f, 0.0f) == doctest::Approx(0.05f)); // the move limit stayed: 5 per second over 10 ms
        CHECK_FALSE(pi.set_limits(design::ActuatorLimits{.lower = damp::test::runtime_nan<double>(), .upper = 1.0}));
    }

    TEST_CASE_TEMPLATE("a constexpr design's Law and its ::Tunable give its ::Dense's commands over a run", T, float, double) {
        const auto by_r_y = [](auto& l, int k) { return l.step(reference_at<T>(k), reading_at<T>(k)); };
        const auto by_e = [](auto& l, int k) { return l.step(static_cast<T>(std::sin(2.0 * kPi * k / 200.0))); };
        const auto seeking = [](auto& l, int) { // the ESC on its own objective, a peak at u = 0.6
            const T u = l.input();
            return l.step(-(u - static_cast<T>(0.6)) * (u - static_cast<T>(0.6)));
        };
        // A few ulps a tick, which a recursion near the unit circle (a resonance, a lag's slow pole,
        // an integrator) carries on: PR's bank and the Smith predictor's PI drift furthest, up to about
        // 2⁷ ulps of the command over the run, in float and in double, with fused multiply-adds or without.
        // ADRC closes its observer through its gain, a double pole at e^(−ω_c·Ts) = 0.99, which carries a
        // rounding for about 1/(ω_c·Ts)² = 10⁴ ticks: about 2¹¹ ulps in float under clang, 2¹⁰ in double.
        const double tol = 1024.0 * static_cast<double>(eps<T>());
        const double adrc_tol = 16.0 * tol;
        const int    n = 2000;
        const double pid = worst_of_three<kPid, T>(by_r_y, n);
        const double pid_raw = worst_of_three<kPidRaw, T>(by_r_y, n);
        const double ipd = worst_of_three<kIpd, T>(by_r_y, n);
        const double pi = worst_of_three<kPiLoop, T>(by_r_y, n);
        const double pointed = worst_of_three<kPidPoint, T>(by_r_y, n);
        const double slewed = worst_of_three<kPiSlewed, T>(by_r_y, n); // its move limit binds on the reference's swings
        const double pr = worst_of_three<kPr, T>(by_r_y, n);
        const double lead_lag = worst_of_three<kLeadLag, T>(by_r_y, n);
        const double pr_faded = worst_of_three<kPrFaded, T>(by_r_y, n);
        const double lead_lag_faded = worst_of_three<kLeadLagFaded, T>(by_r_y, n);
        const double repetitive = worst_of_three<kRepetitive, T>(by_e, n);
        const double smc = worst_of_three<kSmc, T>(by_r_y, n);
        const double stsmc = worst_of_three<kStsmc, T>(by_r_y, n);
        const double adrc = worst_of_three<kAdrc, T>(by_r_y, n);
        const double esc = worst_of_three<kEsc, T>(seeking, n);
        const double smith = worst_of_three<kSmith, T>(by_r_y, n);
        const double chain = worst_of_three<kChain, T>(by_r_y, n);
        const double chain_nested = worst_of_three<kChainNested, T>(by_r_y, n);
        CHECK(chain <= tol);
        CHECK(chain_nested <= tol);
        CHECK(pid <= tol);
        CHECK(pid_raw <= tol);
        CHECK(ipd <= tol);
        CHECK(pi <= tol);
        CHECK(pointed <= tol);
        CHECK(slewed <= tol);
        CHECK(pr <= tol);
        CHECK(lead_lag <= tol);
        CHECK(pr_faded <= tol);
        CHECK(lead_lag_faded <= tol);
        CHECK(repetitive <= tol);
        CHECK(smc <= tol);
        CHECK(stsmc <= tol);
        CHECK(adrc <= adrc_tol);
        CHECK(esc <= tol);
        CHECK(smith <= tol);
    }
}

// ---------------------------------------------------------------------------------------------
// The matrix families (#160): the LQ laws, the observers, the ESO and MPC. Law<kRes, T> holds the
// nonzeros of the design's matrices as constants of the type, every product masked by its zeros
// (detail::sparse_mul); ::Tunable holds the same nonzeros as members; ::Dense holds every entry. RAM is Law ≤ ::Tunable ≤ ::Dense. ::Tunable and ::Dense retune (an LQ law's
// set_gains(K) and set_gains(res), an observer's set_gains(M), refused on a Kalman design's, and
// set_gains(res), an ESO's set_gains(res), every SISO law's set_gains(res), an MPC's filter through its estimator), the Law never, and ::Tunable
// refuses a gain that needs a nonzero where the design has an exact 0. An observer's three
// spellings are the same for every kind of gain spec: a noise, poles, a gain given.
// ---------------------------------------------------------------------------------------------

namespace {

inline constexpr double kMts = 0.01;

/** @brief A mass on a spring, measured by its position. */
constexpr StateSpace<2, 1, 1, double, 2, 1> mass_spring() {
    StateSpace<2, 1, 1, double, 2, 1> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = -4.0;
    s.A(1, 1) = -0.4;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    return s;
}

/** @brief Two decoupled axes, each a double integrator: the issue's two-axis LQR, K = [[k00, k01, 0, 0], [0, 0, k12, k13]]. */
constexpr StateSpace<4, 2, 4, double> two_axes() {
    StateSpace<4, 2, 4, double> s{};
    s.A(0, 1) = 1.0;
    s.A(2, 3) = 1.0;
    s.B(1, 0) = 1.0;
    s.B(3, 1) = 2.0;
    s.C = Matrix<4, 4, double>::identity();
    return s;
}

inline constexpr auto   kSpring = *discretize(mass_spring(), kMts);
inline constexpr auto   kSpringDelayed = *discretize(mass_spring(), kMts, design::InputDelay{kMts}); // [x; u(k−1)]: the delay state's zeros
inline constexpr Matrix kQ3{{1e3, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
inline constexpr Matrix kQn{{1e-4, 0.0}, {0.0, 1e-2}};
inline constexpr Matrix kQAxes{{100.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 50.0, 0.0}, {0.0, 0.0, 0.0, 2.0}};
inline constexpr Matrix kRAxes{{0.1, 0.0}, {0.0, 0.2}};

inline constexpr auto kLqrAxes = design::state_feedback(two_axes(), 0.001, design::LQRCost{.Q = kQAxes, .R = kRAxes});
inline constexpr auto kLqrSpring = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::ActuatorLimits{.lower = {-5.0}, .upper = {5.0}});
inline constexpr auto kLqiSpring = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::IntegralAction{.Q = 1e2}, design::ActuatorLimits{.lower = {-5.0}, .upper = {5.0}});
inline constexpr auto kLqgSpring = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4});
inline constexpr auto kLqgiSpring = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::IntegralAction{.Q = 1e2});
inline constexpr auto kLqgDistSpring = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
inline constexpr auto kKalmanSpring = design::kalman(kSpringDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
inline constexpr auto kPlacedSpring = design::observer(kSpring, design::ObserverPoles{0.9, 0.92});
inline constexpr auto kGivenSpring = design::observer(kSpring, design::ObserverGain{.M = kPlacedSpring.M});
inline constexpr auto kEsoChain = design::eso<2>({.bandwidth = 50.0, .b0 = 2.0}, 1e-3);
inline constexpr auto kMpcDistSpring = design::mpc<12, 3>(kSpringDelayed, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});

/** @brief An LQ law that retunes its gain: it takes back the K it reports. */
template<typename L>
concept GainRetunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief An observer that retunes its innovation gain: it takes back the M it reports. */
template<typename L>
concept FilterRetunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief A runtime that installs a redesign of the same shape, @p R. */
template<typename L, typename R>
concept Redesignable = requires(L& l, const R& r) { l.set_gains(r); };

/** @brief An MPC whose filter retunes through its estimator. */
template<typename L>
concept FilterOfRetunable = requires(L& l) { l.estimator.set_gains(l.estimator.gains()); };

/** @brief The three spellings of @p Res's Law in float: Law no larger than ::Tunable, ::Tunable no larger than ::Dense. */
template<const auto& Res>
inline constexpr bool ram_within = (sizeof(Law<Res, float>) <= sizeof(typename Law<Res, float>::Tunable)) && (sizeof(typename Law<Res, float>::Tunable) <= sizeof(typename Law<Res, float>::Dense));

/** @brief The design's result type, as set_gains(res) takes it. */
template<const auto& Res>
using result_t = damp::remove_cvref_t<decltype(Res)>;

/** @brief An LQ design's Law: set_gains(K) and set_gains(res) on ::Tunable and ::Dense, neither on the Law. */
template<const auto& Res>
inline constexpr bool lq_retunes = GainRetunable<typename Law<Res, float>::Tunable> && GainRetunable<typename Law<Res, float>::Dense> && !GainRetunable<Law<Res, float>>
                                && Redesignable<typename Law<Res, float>::Tunable, result_t<Res>> && Redesignable<typename Law<Res, float>::Dense, result_t<Res>>
                                && !Redesignable<Law<Res, float>, result_t<Res>>;

/** @brief An observer design's Law: set_gains(M) and set_gains(res) on ::Tunable and ::Dense, neither on the Law. */
template<const auto& Res>
inline constexpr bool observer_retunes = FilterRetunable<typename Law<Res, float>::Tunable> && FilterRetunable<typename Law<Res, float>::Dense> && !FilterRetunable<Law<Res, float>>
                                      && Redesignable<typename Law<Res, float>::Tunable, result_t<Res>> && !Redesignable<Law<Res, float>, result_t<Res>>;

/** @brief A design whose Law installs a redesign with set_gains(res) (an ESO), on ::Tunable and ::Dense, not on the Law. */
template<const auto& Res>
inline constexpr bool redesign_retunes = Redesignable<typename Law<Res, float>::Tunable, result_t<Res>> && Redesignable<typename Law<Res, float>::Dense, result_t<Res>>
                                      && !Redesignable<Law<Res, float>, result_t<Res>>;

} // namespace

static_assert(ram_within<kLqrAxes> && ram_within<kLqrSpring> && ram_within<kLqiSpring> && ram_within<kLqgSpring> && ram_within<kLqgiSpring> && ram_within<kLqgDistSpring>);
static_assert(ram_within<kKalmanSpring> && ram_within<kPlacedSpring> && ram_within<kGivenSpring> && ram_within<kEsoChain> && ram_within<kMpcDistSpring>);
static_assert(lq_retunes<kLqrAxes> && lq_retunes<kLqrSpring> && lq_retunes<kLqiSpring> && lq_retunes<kLqgSpring> && lq_retunes<kLqgiSpring> && lq_retunes<kLqgDistSpring>);
static_assert(observer_retunes<kKalmanSpring> && observer_retunes<kPlacedSpring> && observer_retunes<kGivenSpring>);
static_assert(redesign_retunes<kEsoChain>);

// A law tests none of its arguments (docs/guide.md, "Tick"), so last_status() is on the laws that run on a filter,
// which refuses a reading that is not finite, and on a composite of one. tests/test_law_bad_reading.cpp runs them.
template<const auto& Res>
inline constexpr bool has_status = ReportsUpdateStatus<Law<Res, float>> && ReportsUpdateStatus<typename Law<Res, float>::Tunable> && ReportsUpdateStatus<typename Law<Res, float>::Dense>;
template<const auto& Res>
inline constexpr bool has_no_status = !ReportsUpdateStatus<Law<Res, float>> && !ReportsUpdateStatus<typename Law<Res, float>::Tunable> && !ReportsUpdateStatus<typename Law<Res, float>::Dense>;
static_assert(has_status<kLqgSpring> && has_status<kLqgiSpring> && has_status<kLqgDistSpring> && has_status<kAdrc>);
static_assert(has_no_status<kLqrSpring> && has_no_status<kLqiSpring>);
static_assert(has_no_status<kPid> && has_no_status<kPr> && has_no_status<kLeadLag> && has_no_status<kSmc> && has_no_status<kStsmc> && has_no_status<kEsc> && has_no_status<kRepetitive> && has_no_status<kSmith>);
static_assert(has_no_status<kPrefiltered> && has_no_status<kSeries> && has_no_status<kSum> && has_no_status<kForward> && has_no_status<kMapped> && has_no_status<kCascaded>);

// Every SISO law installs a redesign of its family (#558), on ::Tunable and ::Dense, not on the Law; tests/test_siso_redesign.cpp runs it.
static_assert(redesign_retunes<kPid> && redesign_retunes<kPidRaw> && redesign_retunes<kIpd> && redesign_retunes<kPiSlewed> && redesign_retunes<kPidPoint>);
static_assert(redesign_retunes<kPr> && redesign_retunes<kPrFaded> && redesign_retunes<kLeadLag> && redesign_retunes<kLeadLagFaded> && redesign_retunes<kRepetitive>);
static_assert(redesign_retunes<kSmc> && redesign_retunes<kStsmc> && redesign_retunes<kEsc> && redesign_retunes<kAdrc> && redesign_retunes<kAdrc1>);
static_assert(redesign_retunes<kChain> && redesign_retunes<kChainNested> && redesign_retunes<kScheduledPi::table>);
static_assert(!Redesignable<Law<kSmith, float>::Tunable, result_t<kSmith>> && Redesignable<primary_t<Law<kSmith, float>::Tunable>, damp::remove_cvref_t<decltype(kSmith.pid)>>); // through its primary
static_assert(FilterOfRetunable<Law<kMpcDistSpring, float>::Tunable> && FilterOfRetunable<Law<kMpcDistSpring, float>::Dense> && !FilterOfRetunable<Law<kMpcDistSpring, float>>);

// The issue's two-axis LQR: ::Tunable holds K's 4 nonzeros, ::Dense all 8, the Law none.
// The Law holds no limit its design leaves out either (#221), so it is at least those 4 smaller.
static_assert(sizeof(Law<kLqrAxes, float>::Dense) - sizeof(Law<kLqrAxes, float>::Tunable) >= 4 * sizeof(float));
static_assert(sizeof(decltype(damp::declval<Law<kLqrAxes, float>::Tunable&>().K)) == 4 * sizeof(float));
static_assert(std::is_empty_v<decltype(damp::declval<Law<kLqrAxes, float>&>().K)>);
// A delay state's zeros (its row of A and of M, B's and C's) take no room in the filter's store.
static_assert(sizeof(Law<kLqgSpring, float>::Tunable) < sizeof(Law<kLqgSpring, float>::Dense));
static_assert(sizeof(Law<kKalmanSpring, float>::Tunable) < sizeof(Law<kKalmanSpring, float>::Dense));
static_assert(sizeof(Law<kEsoChain, float>::Tunable) < sizeof(Law<kEsoChain, float>::Dense)); // the chain of integrators' zeros

// ---------------------------------------------------------------------------------------------
// A law with one input returns its command as a number (#376), as a SISO law does, in every
// family and every spelling: control and step return T, last_command() reads T, and back_calculate,
// track and u_ref take T. With more inputs the command is a ColVec<NU, T>.
// ---------------------------------------------------------------------------------------------

namespace {

inline constexpr auto kPolesSpring = design::state_feedback(kSpring, design::Poles{0.9, 0.92});
inline constexpr auto kGainSpring = design::state_feedback(kSpring, design::Gain{.K = kPolesSpring.K});
inline constexpr auto kMpcSpring = design::mpc<12, 3>(kSpring, design::MPCCost{.Qy = {}, .Rdu = 1.0}); // a regulator on the measured state
inline constexpr auto kFeedforwardSpring = design::state_feedforward(kSpring);

/** @brief A law that keeps its last command: last_command(). */
template<typename L>
concept KeepsCommand = requires(const L& held) { held.last_command(); };

/**
 * @brief A law that takes the input applied as a number, back_calculate(u_sat, u_ff), and reports
 *        it as one where it keeps it, last_command() (a law with no memory has none)
 */
template<typename L, typename T>
concept InputIsNumber = requires(L& l, T u) { l.back_calculate(u, u); } && (!KeepsCommand<L> || damp::is_same_v<decltype(damp::declval<const L&>().last_command()), T>);

/** @brief The command of @p L's step(args...), as a type. */
template<typename L, typename... Args>
using step_t = decltype(damp::declval<L&>().step(damp::declval<Args>()...));

/** @brief Each of the three spellings of @p Res's Law in float steps to a number on @p Args, and takes the input as one. */
template<const auto& Res, typename... Args>
inline constexpr bool single_input_on_contract = damp::is_same_v<step_t<Law<Res, float>, Args...>, float> && damp::is_same_v<step_t<typename Law<Res, float>::Tunable, Args...>, float>
                                              && damp::is_same_v<step_t<typename Law<Res, float>::Dense, Args...>, float> && InputIsNumber<Law<Res, float>, float>
                                              && InputIsNumber<typename Law<Res, float>::Tunable, float> && InputIsNumber<typename Law<Res, float>::Dense, float>;

using F2 = ColVec<2, float>;
using F3 = ColVec<3, float>;

} // namespace

static_assert(single_input_on_contract<kLqrSpring, F3>);                                                                                                                         // LQR: m the state
static_assert(single_input_on_contract<kLqiSpring, float, F3>);                                                                                                                  // LQI: r a number too
static_assert(single_input_on_contract<kLqgSpring, float>);                                                                                                                      // LQG: m the reading
static_assert(single_input_on_contract<kLqgiSpring, float, float>);                                                                                                              // LQGI
static_assert(single_input_on_contract<kLqgDistSpring, float, float>);                                                                                                           // LQG with a disturbance model
static_assert(single_input_on_contract<kMpcDistSpring, float, float>);                                                                                                           // MPC with a disturbance model
static_assert(single_input_on_contract<kMpcSpring, F2>);                                                                                                                         // MPC on the measured state
static_assert(KeepsCommand<Law<kLqiSpring, float>> && KeepsCommand<Law<kLqgSpring, float>> && KeepsCommand<Law<kMpcDistSpring, float>> && KeepsCommand<Law<kMpcSpring, float>>); // last_command() is checked where it is
static_assert(damp::is_same_v<step_t<Law<kPolesSpring, float>, F2>, float> && damp::is_same_v<step_t<Law<kGainSpring, float>, F2>, float>);                                      // Poles and Gain
static_assert(damp::is_same_v<step_t<Law<kLqrAxes, float>, ColVec<4, float>>, ColVec<2, float>>);                                                                                // two inputs: a ColVec
// Every form returns the same command: control, and the trajectory's forms with u_ref a number.
static_assert(damp::is_same_v<decltype(damp::declval<Law<kLqiSpring, float>&>().control(1.0f, F3{}, 0.5f)), float>);
static_assert(damp::is_same_v<decltype(damp::declval<Law<kMpcDistSpring, float>&>().step(1.0f, F3{}, 0.5f, 1.0f)), float>);
static_assert(requires(Law<kLqiSpring, float>& l) { l.track(0.5f, 1.0f, F3{}); });
static_assert(damp::is_same_v<decltype(damp::declval<Law<kMpcSpring, float>&>().input_target()), float>);
static_assert(damp::is_same_v<decltype(StateFeedforward{kFeedforwardSpring.as<float>()}.control(F2{}, F2{})), float>); // the model inverse's u*

namespace {

/**
 * @brief The largest difference over @p n ticks between the outputs of @p Res's three spellings in
 *        @p T: the ::Tunable's and the Law's, each against ::Dense's, relative to 1 + |its
 *        output|. @p tick maps a law and k to its output.
 */
template<const auto& Res, typename T, typename Tick>
constexpr double worst_of_three_matrices(Tick tick, int n) {
    Law<Res, T>                   constant;
    typename Law<Res, T>::Tunable law;
    typename Law<Res, T>::Dense   dense{damp::as<T>(Res)};
    double                        worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const double uc = static_cast<double>(tick(constant, k));
        const double ul = static_cast<double>(tick(law, k));
        const double ud = static_cast<double>(tick(dense, k));
        const double scale = 1.0 + damp::abs(ud);
        worst = std::max({worst, damp::abs(uc - ud) / scale, damp::abs(ul - ud) / scale});
    }
    return worst;
}

/** @brief A reading with some structure, inside every law's limits. */
template<typename T>
constexpr T matrix_reading(int k) {
    return static_cast<T>((0.5 * damp::sin(0.037 * k)) + (((k / 150) % 2 == 0) ? 0.3 : -0.2));
}

/** @brief A second signal: a reference, an input. */
template<typename T>
constexpr T matrix_second(int k) {
    return static_cast<T>((0.2 * damp::cos(0.021 * k)) + (((k / 90) % 2 == 0) ? 0.1 : -0.1));
}

// Every tick form of detail::TickForms (#270), on a law of each shape: no r and no d, r, a measured
// d, and both; on StateFeedback and on MPC.
inline constexpr Matrix kLoadSpring{{0.0}, {1e-3}};
inline constexpr auto   kFormsSf = design::state_feedback(kSpring, design::LQRCost{.Q = kQn * 1e4, .R = 1e-2});
inline constexpr auto   kFormsSfR = design::state_feedback(kSpring, design::LQRCost{.Q = kQn * 1e4, .R = 1e-2}, design::TrackedOutputs{});
inline constexpr auto   kFormsSfD = design::state_feedback(kSpring, design::LQRCost{.Q = kQn * 1e4, .R = 1e-2}, design::MeasuredDisturbance{kLoadSpring});
inline constexpr auto   kFormsSfRD = design::state_feedback(kSpring, design::LQRCost{.Q = kQn * 1e4, .R = 1e-2}, design::TrackedOutputs{}, design::MeasuredDisturbance{kLoadSpring});
inline constexpr auto   kFormsMpc = design::mpc<12, 3>(kSpring, design::MPCCost{.Qy = {}, .Rdu = 1.0});
inline constexpr auto   kFormsMpcR = design::mpc<12, 3>(kSpring, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::TrackedOutputs{});
inline constexpr auto   kFormsMpcD = design::mpc<12, 3>(kSpring, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::MeasuredDisturbance{kLoadSpring});
inline constexpr auto   kFormsMpcRD = design::mpc<12, 3>(kSpring, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::TrackedOutputs{}, design::MeasuredDisturbance{kLoadSpring});
static_assert(kFormsSf.success && kFormsSfR.success && kFormsSfD.success && kFormsSfRD.success);
static_assert(kFormsMpc.success && kFormsMpcR.success && kFormsMpcD.success && kFormsMpcRD.success);

/**
 * @brief The widest gap, relative to 1 + |u|, between two copies of a law ticked by a form and by
 *        the widest form it forwards to, the trajectory zero: @p forms(law, k, i) runs form i, its
 *        even i a form and i + 1 the widest one (0, 1 control; 2, 3 step; 4, 5 track, which
 *        returns 0). Track takes a step's place every 20 ticks.
 */
template<typename L, typename Forms>
constexpr double forms_gap(L a, L b, const Forms& forms, int n = 60) {
    double worst = 0.0;
    for (int k = 0; k < n; ++k) {
        if (k % 20 == 10) {
            static_cast<void>(forms(a, k, 4));
            static_cast<void>(forms(b, k, 5));
            continue;
        }
        for (const int i : {2, 0}) {
            const double ua = static_cast<double>(forms(a, k, i));
            const double ub = static_cast<double>(forms(b, k, i + 1));
            worst = std::max(worst, damp::abs(ua - ub) / (1.0 + damp::abs(ub)));
        }
    }
    return worst;
}

} // namespace

TEST_SUITE("Runtime contract") {
    TEST_CASE_TEMPLATE("every tick form of StateFeedback and MPC gives the widest form's command, the trajectory zero", T, float, double) {
        using C1 = ColVec<1, T>;
        using X = ColVec<2, T>;
        static constexpr X    x0{};
        static constexpr C1   u0{};
        static constexpr auto m = [](int k) { return X{matrix_reading<T>(k), matrix_second<T>(k)}; };
        static constexpr auto r = [](int k) { return matrix_second<T>(k + 11); };
        static constexpr auto d = [](int k) { return C1{matrix_reading<T>(k + 5)}; };
        static constexpr auto u = [](int k) { return static_cast<T>(0.5) * matrix_reading<T>(k); };

        static constexpr auto plain = [](auto& l, int k, int i) -> T {
            switch (i) {
                case 0: return l.control();
                case 1: return l.control(x0, u0);
                case 2: return l.step(m(k));
                case 3: return l.step(x0, u0, m(k));
                case 4: l.track(u(k), m(k)); return T{0};
                default: l.track(u(k), x0, u0, m(k)); return T{0};
            }
        };
        static constexpr auto held = [](auto& l, int k, int i) -> T {
            switch (i) {
                case 0: return l.control(r(k));
                case 1: return l.control(r(k), x0, u0);
                case 2: return l.step(r(k), m(k));
                case 3: return l.step(r(k), x0, u0, m(k));
                case 4: l.track(u(k), r(k), m(k)); return T{0};
                default: l.track(u(k), r(k), x0, u0, m(k)); return T{0};
            }
        };
        static constexpr auto loaded = [](auto& l, int k, int i) -> T {
            switch (i) {
                case 0: return l.control(d(k));
                case 1: return l.control(x0, u0, d(k));
                case 2: return l.step(d(k), m(k));
                case 3: return l.step(x0, u0, d(k), m(k));
                case 4: l.track(u(k), d(k), m(k)); return T{0};
                default: l.track(u(k), x0, u0, d(k), m(k)); return T{0};
            }
        };
        static constexpr auto both = [](auto& l, int k, int i) -> T {
            switch (i) {
                case 0: return l.control(r(k), d(k));
                case 1: return l.control(r(k), x0, u0, d(k));
                case 2: return l.step(r(k), d(k), m(k));
                case 3: return l.step(r(k), x0, u0, d(k), m(k));
                case 4: l.track(u(k), r(k), d(k), m(k)); return T{0};
                default: l.track(u(k), r(k), x0, u0, d(k), m(k)); return T{0};
            }
        };
        constexpr double tol = 64.0 * static_cast<double>(eps<T>());
        //! The first ticks of each form under constant evaluation, a track among them (k = 10).
        static_assert(forms_gap(Law<kFormsSf, T>{}, Law<kFormsSf, T>{}, plain, 12) <= tol);
        static_assert(forms_gap(typename Law<kFormsSfR, T>::Dense{damp::as<T>(kFormsSfR)}, typename Law<kFormsSfR, T>::Dense{damp::as<T>(kFormsSfR)}, held, 12) <= tol);
        static_assert(forms_gap(Law<kFormsSfD, T>{}, Law<kFormsSfD, T>{}, loaded, 12) <= tol);
        static_assert(forms_gap(typename Law<kFormsSfRD, T>::Tunable{}, typename Law<kFormsSfRD, T>::Tunable{}, both, 12) <= tol);
        static_assert(forms_gap(Law<kFormsMpc, T>{}, Law<kFormsMpc, T>{}, plain, 12) <= tol);
        static_assert(forms_gap(typename Law<kFormsMpcR, T>::Dense{damp::as<T>(kFormsMpcR)}, typename Law<kFormsMpcR, T>::Dense{damp::as<T>(kFormsMpcR)}, held, 12) <= tol);
        static_assert(forms_gap(Law<kFormsMpcD, T>{}, Law<kFormsMpcD, T>{}, loaded, 12) <= tol);
        static_assert(forms_gap(typename Law<kFormsMpcRD, T>::Tunable{}, typename Law<kFormsMpcRD, T>::Tunable{}, both, 12) <= tol);
        CHECK(forms_gap(Law<kFormsSf, T>{}, Law<kFormsSf, T>{}, plain) <= tol);
        CHECK(forms_gap(typename Law<kFormsSfR, T>::Dense{damp::as<T>(kFormsSfR)}, typename Law<kFormsSfR, T>::Dense{damp::as<T>(kFormsSfR)}, held) <= tol);
        CHECK(forms_gap(Law<kFormsSfD, T>{}, Law<kFormsSfD, T>{}, loaded) <= tol);
        CHECK(forms_gap(typename Law<kFormsSfRD, T>::Tunable{}, typename Law<kFormsSfRD, T>::Tunable{}, both) <= tol);
        CHECK(forms_gap(Law<kFormsMpc, T>{}, Law<kFormsMpc, T>{}, plain) <= tol);
        CHECK(forms_gap(typename Law<kFormsMpcR, T>::Dense{damp::as<T>(kFormsMpcR)}, typename Law<kFormsMpcR, T>::Dense{damp::as<T>(kFormsMpcR)}, held) <= tol);
        CHECK(forms_gap(Law<kFormsMpcD, T>{}, Law<kFormsMpcD, T>{}, loaded) <= tol);
        CHECK(forms_gap(typename Law<kFormsMpcRD, T>::Tunable{}, typename Law<kFormsMpcRD, T>::Tunable{}, both) <= tol);
    }

    TEST_CASE_TEMPLATE("the matrix families' Law and ::Tunable give their ::Dense's outputs over a run", T, float, double) {
        using C1 = ColVec<1, T>;
        static constexpr auto state_of = [](int k) { return ColVec<3, T>{matrix_reading<T>(k), matrix_second<T>(k), matrix_reading<T>(k - 1)}; };
        static constexpr auto lqr = [](auto& l, int k) { return l.step(state_of(k)); };
        static constexpr auto lqi = [](auto& l, int k) { return l.step(C1{matrix_second<T>(k)}, state_of(k)); };
        static constexpr auto lqg = [](auto& l, int k) { return l.step(C1{matrix_reading<T>(k)}); };
        static constexpr auto lqgi = [](auto& l, int k) { return l.step(C1{matrix_second<T>(k)}, C1{matrix_reading<T>(k)}); };
        static constexpr auto axes = [](auto& l, int k) { return l.step(ColVec<4, T>{matrix_reading<T>(k), matrix_second<T>(k), matrix_second<T>(k + 7), matrix_reading<T>(k + 3)})[1]; };
        static constexpr auto observe = [](auto& o, int k) {
            o.predict(C1{matrix_second<T>(k)});
            o.update(C1{matrix_reading<T>(k)});
            return o.state()[0] + o.state()[1];
        };
        static constexpr auto eso = [](auto& o, int k) { return o.step(C1{matrix_reading<T>(k)}, C1{matrix_second<T>(k)})[2]; };
        static constexpr auto mpc = [](auto& l, int k) { return l.step(C1{matrix_second<T>(k)}, C1{matrix_reading<T>(k)}); };
        // A few ulps a tick, which the filters' and the integrators' memory carries on.
        constexpr double tol = 4096.0 * static_cast<double>(eps<T>());
        //! The first ticks under constant evaluation, on each store.
        static_assert(worst_of_three_matrices<kLqrAxes, T>(axes, 3) <= tol);
        static_assert(worst_of_three_matrices<kLqrSpring, T>(lqr, 3) <= tol);
        static_assert(worst_of_three_matrices<kLqiSpring, T>(lqi, 3) <= tol);
        static_assert(worst_of_three_matrices<kLqgSpring, T>(lqg, 3) <= tol);
        static_assert(worst_of_three_matrices<kLqgiSpring, T>(lqgi, 3) <= tol);
        static_assert(worst_of_three_matrices<kLqgDistSpring, T>(lqgi, 3) <= tol);
        static_assert(worst_of_three_matrices<kKalmanSpring, T>(observe, 3) <= tol);
        static_assert(worst_of_three_matrices<kPlacedSpring, T>(observe, 3) <= tol);
        static_assert(worst_of_three_matrices<kGivenSpring, T>(observe, 3) <= tol);
        static_assert(worst_of_three_matrices<kEsoChain, T>(eso, 3) <= tol);
        static_assert(worst_of_three_matrices<kMpcDistSpring, T>(mpc, 3) <= tol);
        CHECK(worst_of_three_matrices<kLqrAxes, T>(axes, 2000) <= tol);
        CHECK(worst_of_three_matrices<kLqrSpring, T>(lqr, 2000) <= tol);
        CHECK(worst_of_three_matrices<kLqiSpring, T>(lqi, 2000) <= tol);
        CHECK(worst_of_three_matrices<kLqgSpring, T>(lqg, 2000) <= tol);
        CHECK(worst_of_three_matrices<kLqgiSpring, T>(lqgi, 2000) <= tol);
        CHECK(worst_of_three_matrices<kLqgDistSpring, T>(lqgi, 2000) <= tol);
        CHECK(worst_of_three_matrices<kKalmanSpring, T>(observe, 2000) <= tol);
        CHECK(worst_of_three_matrices<kPlacedSpring, T>(observe, 2000) <= tol);
        CHECK(worst_of_three_matrices<kGivenSpring, T>(observe, 2000) <= tol);
        CHECK(worst_of_three_matrices<kEsoChain, T>(eso, 2000) <= tol);
        CHECK(worst_of_three_matrices<kMpcDistSpring, T>(mpc, 400) <= tol);
    }

    TEST_CASE("an LQ Law's set_gains keeps the design's zeros: a nonzero outside them, a NaN and an unfit redesign are refused") {
        Law<kLqrAxes, float>::Tunable law;
        const Matrix<2, 4, float>     K = law.gains();
        CHECK(K(0, 2) == 0.0F);
        CHECK(law.set_gains(K * 1.5F)); // new weights on the decoupled axes keep the zeros
        CHECK(static_cast<double>(law.gains()(0, 0)) == doctest::Approx(1.5 * static_cast<double>(K(0, 0))));
        Matrix<2, 4, float> coupled = K;
        coupled(0, 2) = 0.5F; // a coupling the design does not have
        CHECK(!law.set_gains(coupled));
        Matrix<2, 4, float> nan = K;
        nan(1, 3) = damp::test::runtime_nan<float>();
        CHECK(!law.set_gains(nan));
        CHECK(static_cast<double>(law.gains()(0, 0)) == doctest::Approx(1.5 * static_cast<double>(K(0, 0)))); // nothing changed
        CHECK(static_cast<double>(law.gains()(1, 3)) == doctest::Approx(1.5 * static_cast<double>(K(1, 3))));

        // ::Dense takes the coupled gain: any structure fits.
        Law<kLqrAxes, float>::Dense dense{kLqrAxes.as<float>()};
        CHECK(dense.set_gains(coupled));
        CHECK(!dense.set_gains(nan));

        // A redesign of the same shape installs, its filter included; one with a nonzero off the mask is refused.
        Law<kLqgiSpring, double>::Tunable lqgi;
        const auto                        heavier = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3 * 10.0, .R = 1e-2}, design::KalmanNoise{.Q = kQn * 4.0, .R = 1e-4}, design::IntegralAction{.Q = 1e3});
        REQUIRE(heavier.success);
        CHECK(lqgi.set_gains(heavier));
        CHECK(lqgi.gains()(0, 0) == doctest::Approx(heavier.K(0, 0)));
        CHECK(lqgi.estimator.gains()(0, 0) == doctest::Approx(heavier.estimator.M(0, 0)));
        auto unfit = heavier;
        unfit.estimator.M(2, 0) = 0.1; // the delay state's row of M: no reading reaches it
        CHECK(!lqgi.set_gains(unfit));
        CHECK(lqgi.estimator.gains()(2, 0) == 0.0);
        auto failed = heavier;
        failed.success = false;
        CHECK(!lqgi.set_gains(failed));

        // The LQI's back-calculation map follows a new K.
        Law<kLqiSpring, double>::Tunable lqi;
        const auto                       K_lqi = lqi.gains();
        CHECK(lqi.set_gains(K_lqi * 2.0));
        CHECK(lqi.integral.unwind(0, 0) == doctest::Approx(kLqiSpring.integral.unwind(0, 0) / 2.0));
    }

    TEST_CASE("an observer's and an ESO's Law keep the design's zeros on a retune") {
        // A Kalman design's filter reports the NIS, whose S follows the gain: it takes a redesign, never a gain alone.
        Law<kKalmanSpring, float>::Tunable kf;
        const Matrix<3, 1, float>          M = kf.gains();
        CHECK(M(2, 0) == 0.0F); // the delay state's row
        CHECK(!kf.set_gains(M * 0.5F));
        const auto redesign = design::kalman(kSpringDelayed, design::KalmanNoise{.Q = kQn * 9.0, .R = 1e-4});
        auto       unfit_kf = redesign;
        unfit_kf.M(2, 0) = 0.25;
        CHECK(!kf.set_gains(unfit_kf));
        unfit_kf.M(2, 0) = 0.0;
        unfit_kf.M(0, 0) = damp::test::runtime_nan<double>();
        CHECK(!kf.set_gains(unfit_kf));
        CHECK(kf.gains() == M); // nothing changed
        CHECK(kf.set_gains(redesign));
        CHECK(static_cast<double>(kf.gains()(1, 0)) == doctest::Approx(redesign.M(1, 0)).epsilon(1e-6));
        CHECK(kf.valid());

        Law<kEsoChain, float>::Tunable eso;
        CHECK(eso.set_gains(design::eso<2>({.bandwidth = 80.0, .b0 = 3.0}, 1e-3))); // a new ω_o and b₀ keep the chain's zeros
        CHECK(eso.valid());
        auto unfit = design::eso<2>({.bandwidth = 80.0, .b0 = 3.0}, 1e-3);
        unfit.Phi(2, 0) = 1e-3;
        CHECK(!eso.set_gains(unfit));
        unfit = design::eso<2>({.bandwidth = 80.0, .b0 = 3.0}, 1e-3);
        unfit.L[0] = damp::test::runtime_nan<double>();
        CHECK(!eso.set_gains(unfit));

        // A placed filter's Law takes a gain given on the same model, and the other way round.
        Law<kPlacedSpring, float>::Tunable placed;
        CHECK(placed.set_gains(design::observer(kSpring, design::ObserverGain{.M = kPlacedSpring.M * 0.5})));
        CHECK(placed.valid());

        // An MPC's filter retunes through its estimator, within the same zeros.
        Law<kMpcDistSpring, float>::Tunable mpc;
        CHECK(mpc.estimator.set_gains(mpc.estimator.gains() * 0.5F));
        auto   unfit_filter = kMpcDistSpring.estimator;
        size_t zero = 16; // an entry of the filter's A that is exactly 0: the delay state's row
        for (size_t i = 0; i < 16; ++i) {
            zero = (zero == 16 && unfit_filter.sys.A(i / 4, i % 4) == 0.0) ? i : zero;
        }
        REQUIRE(zero < 16);
        unfit_filter.sys.A(zero / 4, zero % 4) = 0.5;
        CHECK(!mpc.estimator.set_gains(unfit_filter));
        CHECK(mpc.estimator.set_gains(kMpcDistSpring.estimator));
    }
}

// ---------------------------------------------------------------------------------------------
// The estimators' last_status() (#182): a fixed gain says what its last measurement update did, as
// the recursive filters do. A reading it cannot use (a NaN or ±Inf in it, or any reading on an
// observer that is not valid()) is refused, and the estimate stays where predict left it.
// ---------------------------------------------------------------------------------------------

namespace {

/** @brief An estimator whose limits on its parameters are read and set as the design's ParameterLimits. */
template<typename E>
concept MovesParameterLimits = requires(E& moved, const E& e) {
    { moved.set_limits(e.parameter_limits()) } -> damp::same_as<bool>;
};

/** @brief An estimator that says what its last measurement update did: taken, or refused. */
template<typename E>
concept ReportsLastUpdate = requires(const E& e) {
    { e.last_status() } -> damp::convertible_to<UpdateStatus>;
};

} // namespace

static_assert(ReportsLastUpdate<FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>> && ReportsLastUpdate<ESO<2, float>> && ReportsLastUpdate<KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>>);
// The parameter estimators (#199): an RLS and the first-order estimator on it say what their last
// update did, read and move their box with parameter_limits() and set_limits(opts...) and retune their memory with
// gains()/set_gains(), and say whether they run.
static_assert(ReportsLastUpdate<RLS<2, float>> && MovesParameterLimits<RLS<2, float>> && GainRetunable<RLS<2, float>> && ReportsValidity<RLS<2, float>>);
static_assert(ReportsLastUpdate<FirstOrderPlantEstimator<float>> && MovesParameterLimits<FirstOrderPlantEstimator<float>> && GainRetunable<FirstOrderPlantEstimator<float>>);
static_assert(ReportsLastUpdate<RLS<1, damp::complex<float>>> && !MovesParameterLimits<RLS<1, damp::complex<float>>>); // a complex estimate is not projected
static_assert(ReportsLastUpdate<ParameterDriftMonitor<float>> && GainRetunable<ParameterDriftMonitor<float>> && ReportsValidity<ParameterDriftMonitor<float>>);

// The contract's names only (#259): no gain() beside gains() meaning another number, an action
// governor's polyhedron its limits, and no get_ prefix.
static_assert(!NamesGain<InnovationDOB<float>> && requires(const InnovationDOB<float>& d) { d.innovation_weight(); });
static_assert(!NamesGain<FirstOrderPlantEstimator<float>> && requires(const FirstOrderPlantEstimator<float>& e) { e.steady_state_gain(); });
static_assert(!SetsBounds<ActionGovernor<2, 1, float>> && requires(ActionGovernor<2, 1, float>& g) {
    { g.set_limits(g.limits()) } -> damp::same_as<bool>;
});
static_assert(requires(const Delay<4, float>& d) {
    { d.delay_samples() } -> std::same_as<size_t>;
});
static_assert(ReportsLastUpdate<Law<kPlacedSpring, float>::Tunable> && ReportsLastUpdate<Law<kPlacedSpring, float>> && ReportsLastUpdate<Law<kPlacedSpring, float>::Dense>);
static_assert(ReportsLastUpdate<Law<kEsoChain, float>::Tunable> && ReportsLastUpdate<Law<kEsoChain, float>> && ReportsLastUpdate<Law<kEsoChain, float>::Dense>);
static_assert(ReportsLastUpdate<std::remove_cvref_t<decltype(damp::declval<Law<kLqgSpring, float>::Tunable&>().estimator)>>); // the filter an LQ law holds

TEST_SUITE("Runtime contract") {
    TEST_CASE_TEMPLATE("a fixed-gain observer and an ESO refuse a reading that is not finite, and say so", T, float, double) {
        using C1 = ColVec<1, T>;
        const T nan = damp::test::runtime_nan<T>();
        const T inf = damp::test::runtime_inf<T>();

        typename Law<kPlacedSpring, T>::Tunable observer;
        typename Law<kEsoChain, T>::Tunable     eso;
        for (int k = 0; k < 20; ++k) {
            observer.predict(C1{matrix_second<T>(k)});
            observer.update(C1{matrix_reading<T>(k)});
            (void)eso.step(C1{matrix_reading<T>(k)}, C1{matrix_second<T>(k)});
        }
        CHECK(observer.last_status() == UpdateStatus::ok);
        CHECK(eso.last_status() == UpdateStatus::ok);

        for (const T bad : {nan, inf}) {
            observer.update(C1{T{0}}); // a good reading first, so the refusal must write the status
            REQUIRE(observer.last_status() == UpdateStatus::ok);
            observer.predict(C1{T{0}});
            const auto predicted = observer.state();
            const auto innovation = observer.innovation();
            observer.update(C1{bad});
            CHECK(observer.last_status() == UpdateStatus::refused);
            CHECK((observer.state() - predicted).norm() == T{0}); // where predict left it
            CHECK((observer.innovation() - innovation).norm() == T{0});

            eso.predict(C1{T{0}});
            const T y_hat = eso.output();
            eso.update(C1{static_cast<T>(0.25)});
            REQUIRE(eso.last_status() == UpdateStatus::ok);
            CHECK(eso.innovation()[0] == static_cast<T>(0.25) - y_hat); // y − ŷ, kept
            eso.predict(C1{T{0}});
            const auto eso_predicted = eso.state();
            const auto eso_innovation = eso.innovation();
            eso.update(C1{bad});
            CHECK(eso.last_status() == UpdateStatus::refused);
            CHECK((eso.state() - eso_predicted).norm() == T{0});
            CHECK(eso.innovation()[0] == eso_innovation[0]);
        }

        // The next finite reading is taken; reset() forgets the status.
        observer.update(C1{T{0}});
        eso.update(C1{T{0}});
        CHECK(observer.last_status() == UpdateStatus::ok);
        CHECK(eso.last_status() == UpdateStatus::ok);
        observer.update(C1{nan});
        eso.update(C1{nan});
        observer.reset();
        eso.reset();
        CHECK(observer.last_status() == UpdateStatus::ok);
        CHECK(eso.last_status() == UpdateStatus::ok);
        CHECK(eso.innovation()[0] == T{0}); // reset clears it with the state

        // An observer that cannot run refuses every reading.
        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, T> inert{};
        CHECK_FALSE(inert.valid());
        inert.update(C1{T{1}});
        CHECK(inert.last_status() == UpdateStatus::refused);
        ESO<2, T> inert_eso{};
        CHECK_FALSE(inert_eso.valid());
        inert_eso.update(C1{T{1}});
        CHECK(inert_eso.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("an observer's finite test reads every entry of an innovation of many readings, and takes the largest finite ones", T, float, double) {
        //! detail::entries_finite: one test on the or of the entries' exponent carries, so a NaN or ±Inf
        //! in any entry refuses, at constant indices and in the loop past them, and ±max() does not.
        const T nan = damp::test::runtime_nan<T>();
        const T inf = damp::test::runtime_inf<T>();
        const T big = damp::numeric_limits<T>::max();
        CHECK(detail::entries_finite(ColVec<3, T>{big, -big, T{0}}));
        CHECK(detail::entries_finite(ColVec<3, T>{damp::numeric_limits<T>::denorm_min(), -damp::numeric_limits<T>::min(), T{-0.0}}));
        for (size_t i = 0; i < 3; ++i) {
            for (const T bad : {nan, inf, -inf}) {
                ColVec<3, T> v{T{1}, T{2}, T{3}};
                v(i) = bad;
                CHECK_FALSE(detail::entries_finite(v));
            }
        }
        ColVec<20, T> wide = Matrix<20, 1, T>::constant(big);
        CHECK(detail::entries_finite(wide));
        wide(19) = -inf;
        CHECK_FALSE(detail::entries_finite(wide));

        //! An observer of two readings refuses a reading with either one not finite, and leaves its estimate.
        const StateSpace<2, 1, 2, T> model{.A = Matrix<2, 2, T>{{T{1}, static_cast<T>(0.1)}, {T{0}, T{1}}}, .B = Matrix<2, 1, T>{{T{0}}, {static_cast<T>(0.1)}}, .C = Matrix<2, 2, T>::identity(), .Ts = static_cast<T>(0.1)};
        FixedGainObserver            observer{model, Matrix<2, 2, T>(Matrix<2, 2, T>::identity() * static_cast<T>(0.5))};
        REQUIRE(observer.valid());
        observer.update(ColVec<2, T>{T{1}, T{-1}});
        CHECK(observer.last_status() == UpdateStatus::ok);
        for (size_t i = 0; i < 2; ++i) {
            for (const T bad : {nan, inf}) {
                observer.predict(ColVec<1, T>{T{0}});
                const ColVec<2, T> predicted = observer.state();
                ColVec<2, T>       y{T{1}, T{-1}};
                y(i) = bad;
                observer.update(y);
                CHECK(observer.last_status() == UpdateStatus::refused);
                CHECK((observer.state() - predicted).norm() == T{0});
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// A law default-constructed has no design (#256): it is not valid() and its tick commands what a
// refused design's does (0; an MPC holds its input, an ESC û, both 0 from the start) until a
// design is assigned, as an estimator does. Its Law and ::Tunable carry the design in their type,
// so they are valid with no flag. A set_gains that installs everything the law runs on makes it
// valid: a PID's gains (its T_s 0, the measured tick's) and an LQR's K. One that installs part of
// it does not: K on an LQI or an LQG, whose integrators or filter are a design's, and the gains of
// a law whose T_s is a design's (PR, lead-lag, SMC, STSMC, ADRC, ESC), which set_gains refuses
// with no T_s. Each stays constant-initialized.
// ---------------------------------------------------------------------------------------------

namespace {

constinit PIDController<float>                  idle_pid;
constinit LQR<LqShape{.nx = 2, .nu = 1}, float> idle_lqr;
constinit Law<kLqgiSpring, float>::Dense        idle_lqgi;
constinit Law<kMpcDistSpring, float>::Dense     idle_mpc;
constinit CascadePI                             idle_cascade;
constinit Law<kSmith, float>::Dense             idle_smith;
constinit Law<kChainNested, float>::Dense       idle_chain;

/** @brief Whether a SISO law default-constructed, @p L, is not valid() and commands 0. */
template<typename L, typename T>
bool siso_idle() {
    L law{};
    return !law.valid() && law.step(T{1}, T{0}) == T{0};
}

/** @brief Whether every one of the SISO laws @p L in @p T, default-constructed, is not valid() and commands 0. */
template<typename T, typename... L>
bool all_siso_idle() {
    return (siso_idle<L, T>() && ...);
}

/** @brief Whether the Law and the ::Tunable of @p Res in @p T, default-constructed, run: their type carries the design. */
template<const auto& Res, typename T>
bool runs_from_its_type() {
    Law<Res, T>                   constant;
    typename Law<Res, T>::Tunable tunable;
    return constant.valid() && tunable.valid();
}

} // namespace

namespace {

inline constexpr auto kLqrSlewed = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::ActuatorRateLimits{.lower = {-50.0}, .upper = {50.0}});
inline constexpr auto kLqgAbout = design::state_feedback(kSpring, design::LQRCost{.Q = kQn * 1e4, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::TrackedOutputs{}, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.5}});
inline constexpr auto kLqiSlewed = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::IntegralAction{.Q = 1e2}, design::IntegralLimits{.lower = -2.0, .upper = 2.0}, design::ActuatorRateLimits{.lower = {-50.0}, .upper = {50.0}});
inline constexpr auto kLqgDistBoxed = design::state_feedback(kSpringDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});
inline constexpr auto kKalmanBoxed = design::kalman(kSpringDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});

/** @brief @p res as designed for twice its period, its filter's model with it. */
template<typename R>
constexpr R at_twice_the_period(R res) {
    if constexpr (requires { res.Ts; }) {
        res.Ts *= 2.0;
    } else {
        res.sys.Ts *= 2.0;
    }
    if constexpr (requires { res.estimator.sys.Ts; }) {
        res.estimator.sys.Ts *= 2.0;
    }
    return res;
}

/** @brief Whether every limit of @p a is @p b's: none on a runtime that reports none. */
template<typename L>
bool same_limits(const L& a, const L& b) {
    bool       same = true;
    const auto box = [&same](const auto& p, const auto& q) { same = same && p.lower == q.lower && p.upper == q.upper; };
    if constexpr (detail::Access::has_limits<L>) {
        const auto p = detail::Access::limits(a);
        const auto q = detail::Access::limits(b);
        if constexpr (requires { p.actuator; }) {
            box(p.actuator, q.actuator);
        }
        if constexpr (requires { p.actuator_rate; }) {
            box(p.actuator_rate, q.actuator_rate);
        }
        if constexpr (requires { p.integral; }) {
            box(p.integral, q.integral);
        }
        if constexpr (requires { p.disturbance; }) {
            box(p.disturbance, q.disturbance);
        }
    }
    return same;
}

/** @brief set_gains(res) on @p Res's runtime with no design, and of a design for another period on a running one, on its members and its nonzeros. */
template<const auto& Res, typename T>
void check_redesign_rule() {
    using Dense = Law<Res, T>::Dense;
    static_assert(Res.success);
    const Dense built{damp::as<T>(Res)};
    Dense       none{};
    REQUIRE_FALSE(none.valid());
    REQUIRE(none.set_gains(Res)); // in the design's scalar, double
    CHECK(none.valid());
    CHECK(none.sample_time() == built.sample_time());
    CHECK(none.sample_time() == detail::design_period<T>(Res));
    CHECK(same_limits(none, built));

    const auto refuses = [](auto law) {
        const auto before = law;
        CHECK_FALSE(law.set_gains(at_twice_the_period(Res)));
        CHECK(law.valid());
        CHECK(law.sample_time() == before.sample_time());
        CHECK(same_limits(law, before));
        if constexpr (requires { law.gains(); }) {
            const auto now = law.gains();
            const auto was = before.gains();
            CHECK(__builtin_memcmp(&now, &was, sizeof(now)) == 0);
        }
        CHECK(law.set_gains(Res)); // its own period's is taken
    };
    refuses(built);
    refuses(typename Law<Res, T>::Tunable{});
}

} // namespace

TEST_SUITE("Runtime contract") {
    TEST_CASE("a law default-constructed is constant-initialized and not valid()") {
        CHECK_FALSE(idle_pid.valid());
        CHECK_FALSE(idle_lqr.valid());
        CHECK_FALSE(idle_lqgi.valid());
        CHECK_FALSE(idle_mpc.valid());
        CHECK_FALSE(idle_cascade.valid());
        CHECK_FALSE(idle_smith.valid());
        CHECK_FALSE(idle_chain.valid());
        CHECK(idle_chain.step(1.0F, 0.0F) == 0.0F);
    }

    TEST_CASE_TEMPLATE("a law default-constructed has no design: not valid(), and its tick commands 0", T, float, double) {
        // Every SISO runtime, and each design's ::Dense.
        CHECK(all_siso_idle<T, PIDController<T>, PIController<T>, PDController<T>, PController<T>, PRController<T>, PRController<T, 3>, LeadLagController<T>, LeadLagController<T, 2>>());
        CHECK(all_siso_idle<T, SMCController<T>, STSMCController<T>, SmithPredictor<16, T>, SwitchedController<PIController<T>, PIController<T>, PIController<T>, T>>());
        CHECK(all_siso_idle<T, typename Law<kPid, T>::Dense, typename Law<kPiLoop, T>::Dense, typename Law<kPr, T>::Dense, typename Law<kLeadLag, T>::Dense, typename Law<kSmc, T>::Dense>());
        CHECK(all_siso_idle<T, typename Law<kStsmc, T>::Dense, typename Law<kAdrc, T>::Dense, typename Law<kAdrc1, T>::Dense, typename Law<kSmith, T>::Dense>());
        RepetitiveController<64, T>         repetitive{};
        typename Law<kRepetitive, T>::Dense repetitive_dense{};
        ExtremumSeekingController<T>        esc{};
        typename Law<kEsc, T>::Dense        esc_dense{};
        typename Law<kCascaded, T>::Dense   cascade{};
        CHECK_FALSE(repetitive.valid());
        CHECK_FALSE(repetitive_dense.valid());
        CHECK_FALSE(esc.valid());
        CHECK_FALSE(esc_dense.valid());
        CHECK_FALSE(cascade.valid());
        CHECK(repetitive.step(T{1}) == T{0});
        CHECK(repetitive_dense.step(T{1}) == T{0});
        CHECK(esc.step(T{1}) == T{0}); // holds û, 0 from the start
        CHECK(esc_dense.step(T{1}) == T{0});
        CHECK(cascade.step(T{1}, T{0}, T{0}) == T{0});

        // The matrix families' ::Dense: the LQ laws, MPC (which holds its input), the observers and the ESO.
        typename Law<kLqrAxes, T>::Dense       lqr;
        typename Law<kLqrSpring, T>::Dense     lqr_limited;
        typename Law<kLqiSpring, T>::Dense     lqi;
        typename Law<kLqgSpring, T>::Dense     lqg;
        typename Law<kLqgiSpring, T>::Dense    lqgi;
        typename Law<kLqgDistSpring, T>::Dense lqg_dist;
        typename Law<kMpcDistSpring, T>::Dense mpc;
        CHECK_FALSE(lqr.valid());
        CHECK_FALSE(lqr_limited.valid());
        CHECK_FALSE(lqi.valid());
        CHECK_FALSE(lqg.valid());
        CHECK_FALSE(lqgi.valid());
        CHECK_FALSE(lqg_dist.valid());
        CHECK_FALSE(mpc.valid());
        CHECK(lqr.step(ColVec<4, T>{T{1}, T{1}, T{1}, T{1}}).norm() == T{0});
        CHECK(lqr_limited.step(ColVec<3, T>{T{1}, T{1}, T{1}}) == T{0}); // one input: a number
        CHECK(lqi.step(T{1}, ColVec<3, T>{T{1}, T{1}, T{1}}) == T{0});
        CHECK(lqg.step(T{1}) == T{0});
        CHECK(lqgi.step(T{1}, T{1}) == T{0});
        CHECK(lqg_dist.step(T{1}, T{1}) == T{0});
        CHECK(mpc.step(T{1}, T{1}) == T{0});
        CHECK(mpc.last_qp_status() == QPStatus::Refused);
        CHECK_FALSE(typename Law<kKalmanSpring, T>::Dense{}.valid());
        CHECK_FALSE(typename Law<kPlacedSpring, T>::Dense{}.valid());
        CHECK_FALSE(typename Law<kEsoChain, T>::Dense{}.valid());

        // Law and ::Tunable: the design is the type's.
        CHECK(runs_from_its_type<kPid, T>());
        CHECK(runs_from_its_type<kPiLoop, T>());
        CHECK(runs_from_its_type<kPr, T>());
        CHECK(runs_from_its_type<kLeadLag, T>());
        CHECK(runs_from_its_type<kRepetitive, T>());
        CHECK(runs_from_its_type<kSmc, T>());
        CHECK(runs_from_its_type<kStsmc, T>());
        CHECK(runs_from_its_type<kAdrc, T>());
        CHECK(runs_from_its_type<kEsc, T>());
        CHECK(runs_from_its_type<kSmith, T>());
        CHECK(runs_from_its_type<kLqrAxes, T>());
        CHECK(runs_from_its_type<kLqiSpring, T>());
        CHECK(runs_from_its_type<kLqgSpring, T>());
        CHECK(runs_from_its_type<kLqgiSpring, T>());
        CHECK(runs_from_its_type<kLqgDistSpring, T>());
        CHECK(runs_from_its_type<kMpcDistSpring, T>());
    }

    TEST_CASE_TEMPLATE("last_command() is the command on every law that keeps it, and what back_calculate reported after it on an LQ law and an MPC (#590)", T, float, double) {
        const auto keeps = [](auto law, const auto& r, const auto& m, bool command_apart) {
            const T u = law.step(r, m);
            CHECK(u != T{0});
            CHECK(law.last_command() == u);
            law.back_calculate(u / T{2});
            CHECK(law.last_command() == (command_apart ? u : u / T{2}));
            const T next = law.step(r, m);
            CHECK(law.last_command() == next);
            law.track(static_cast<T>(0.25), r, m);
            CHECK(law.last_command() == static_cast<T>(0.25));
        };
        const ColVec<3, T> x{static_cast<T>(0.01), T{0}, T{0}};
        SUBCASE("LQI") { keeps(Law<kLqiSpring, T>{}, T{0}, x, false); }
        SUBCASE("LQG with a disturbance model") { keeps(typename Law<kLqgDistSpring, T>::Tunable{}, static_cast<T>(0.01), T{0}, false); }
        SUBCASE("MPC with a disturbance model") { keeps(Law<kMpcDistSpring, T>{}, static_cast<T>(0.01), T{0}, false); }
        SUBCASE("ADRC") { keeps(Law<kAdrc1, T>{}, static_cast<T>(0.01), T{0}, true); }
        SUBCASE("PID") { keeps(Law<kPidRaw, T>{}, static_cast<T>(0.01), T{0}, true); }
        SUBCASE("LQR with a move limit") {
            Law<kLqrSlewed, T> law;
            const T            u = law.step(x);
            CHECK(u != T{0});
            CHECK(law.last_command() == u);
            law.back_calculate(u / T{2});
            CHECK(law.last_command() == u / T{2});
        }
        SUBCASE("a switch of LQG laws about a point rests at its u") {
            using Lqg = Law<kLqgAbout, T>;
            SwitchedController<Lqg, Lqg, Lqg, T> sw{Lqg{}, Lqg{}, Lqg{}};
            CHECK(Lqg{}.last_command() == T{2});
            CHECK(sw.last_command() == T{2});
        }
    }

    TEST_CASE_TEMPLATE("set_gains(res) is one rule on every law and observer: with no design it starts on res, limits included, and a running one refuses another period (#716)", T, float, double) {
        SUBCASE("PID") { check_redesign_rule<kPidRaw, T>(); }
        SUBCASE("PI with a move limit") { check_redesign_rule<kPiSlewed, T>(); }
        SUBCASE("PR") { check_redesign_rule<kPrFaded, T>(); }
        SUBCASE("lead-lag") { check_redesign_rule<kLeadLag, T>(); }
        SUBCASE("SMC") { check_redesign_rule<kSmc, T>(); }
        SUBCASE("STSMC") { check_redesign_rule<kStsmc, T>(); }
        SUBCASE("ESC") { check_redesign_rule<kEsc, T>(); }
        SUBCASE("repetitive") { check_redesign_rule<kRepetitive, T>(); }
        SUBCASE("ADRC") { check_redesign_rule<kAdrc1, T>(); }
        SUBCASE("ADRC with a move limit") { check_redesign_rule<kAdrcSlewed, T>(); }
        SUBCASE("LQR") { check_redesign_rule<kLqrSpring, T>(); }
        SUBCASE("LQR with a move limit") { check_redesign_rule<kLqrSlewed, T>(); }
        SUBCASE("LQI") { check_redesign_rule<kLqiSpring, T>(); }
        SUBCASE("LQI with its integrators' limits and a move limit") { check_redesign_rule<kLqiSlewed, T>(); }
        SUBCASE("LQG") { check_redesign_rule<kLqgSpring, T>(); }
        SUBCASE("LQGI") { check_redesign_rule<kLqgiSpring, T>(); }
        SUBCASE("LQG with a disturbance model and its limits") { check_redesign_rule<kLqgDistBoxed, T>(); }
        SUBCASE("Kalman filter") { check_redesign_rule<kKalmanSpring, T>(); }
        SUBCASE("Kalman filter with a disturbance model and its limits") { check_redesign_rule<kKalmanBoxed, T>(); }
        SUBCASE("placed observer") { check_redesign_rule<kPlacedSpring, T>(); }
        SUBCASE("ESO") { check_redesign_rule<kEsoChain, T>(); }
        SUBCASE("DOB") { check_redesign_rule<kAugmentDob, T>(); }

        // An LQI built without a design commands inside its design's limits, as a PID does.
        typename Law<kLqiSpring, T>::Dense lqi;
        REQUIRE(lqi.set_gains(kLqiSpring));
        CHECK(damp::abs(lqi.step(T{1000}, ColVec<3, T>{})) == T{5});

        // An LQR running on a gain alone has no period: the first design it takes gives it one, and its limits stay.
        LQR lqr{damp::as<T>(kLqrSpring.K)};
        CHECK(lqr.sample_time() == T{0});
        REQUIRE(lqr.set_gains(kLqrSpring));
        CHECK(lqr.sample_time() == static_cast<T>(kLqrSpring.Ts));
        CHECK_FALSE(detail::bounds_anything(detail::Access::limits(lqr).actuator));
        CHECK_FALSE(lqr.set_gains(at_twice_the_period(kLqrSpring)));
    }

    TEST_CASE_TEMPLATE("a set_gains that installs the whole law makes it valid; one that installs part of it does not", T, float, double) {
        const T nan = damp::test::runtime_nan<T>();

        // A hand-written C PID's shape: gains at run time, ticked at a measured dt.
        PIDController<T> pid;
        REQUIRE(pid.set_gains({.Kp = T{2}, .Ki = T{5}, .Kd = static_cast<T>(0.1)}));
        CHECK(pid.valid());
        CHECK(pid.step(T{1}, T{0}, static_cast<T>(0.01)) > T{0});
        PIController<T> pi;
        REQUIRE(pi.set_gains({.Kp = T{2}, .Ki = T{5}}));
        CHECK(pi.valid());
        CHECK(pi.step(T{1}, T{0}, static_cast<T>(0.01)) > T{0});
        PController<T> p;
        CHECK_FALSE(p.set_gains({.Kp = T{2}, .Ki = T{5}})); // a gain its mode does not compute: refused, still idle
        CHECK_FALSE(p.valid());
        PIDController<T> refused;
        CHECK_FALSE(refused.set_gains({.Kp = nan}));
        CHECK_FALSE(refused.valid());
        CHECK(refused.step(T{1}, T{0}, static_cast<T>(0.01)) == T{0});
        refused = damp::as<T>(kPid); // assigned a design, it runs
        CHECK(refused.valid());

        // An LQR runs on K alone: set_gains(K) installs it, and a gain of its own builds one.
        const auto                       K = damp::as<T>(kLqrAxes.K);
        typename Law<kLqrAxes, T>::Dense lqr;
        REQUIRE(lqr.set_gains(K));
        CHECK(lqr.valid());
        CHECK(lqr.step(ColVec<4, T>{T{1}, T{0}, T{0}, T{0}}).norm() > T{0});
        typename Law<kLqrSpring, T>::Dense lqr_limited; // its ActuatorLimits are a design's: unbounded until set_limits
        REQUIRE(lqr_limited.set_gains(damp::as<T>(kLqrSpring.K)));
        CHECK(lqr_limited.valid());
        auto K_nan = K;
        K_nan(1, 3) = nan;
        typename Law<kLqrAxes, T>::Dense lqr_nan;
        CHECK_FALSE(lqr_nan.set_gains(K_nan));
        CHECK_FALSE(lqr_nan.valid());
        CHECK(LQR{K}.valid());
        CHECK_FALSE(LQR{K_nan}.valid());

        // K is part of an LQI (its integrators') and of an LQG (its filter's): a design installs the rest.
        typename Law<kLqiSpring, T>::Dense lqi;
        CHECK_FALSE(lqi.set_gains(damp::as<T>(kLqiSpring.K)));
        CHECK_FALSE(lqi.valid());
        CHECK(lqi.set_gains(kLqiSpring));
        CHECK(lqi.valid());
        CHECK(lqi.set_gains(damp::as<T>(kLqiSpring.K))); // and K after it
        typename Law<kLqgSpring, T>::Dense lqg;
        CHECK_FALSE(lqg.set_gains(damp::as<T>(kLqgSpring.K)));
        CHECK_FALSE(lqg.valid());
        lqg = typename Law<kLqgSpring, T>::Dense{damp::as<T>(kLqgSpring)};
        CHECK(lqg.valid());

        // A law whose T_s is a design's takes no gains without one.
        typename Law<kPr, T>::Dense      pr;
        typename Law<kLeadLag, T>::Dense lead_lag;
        typename Law<kSmc, T>::Dense     smc;
        typename Law<kStsmc, T>::Dense   stsmc;
        typename Law<kAdrc, T>::Dense    adrc;
        typename Law<kEsc, T>::Dense     esc;
        CHECK_FALSE(pr.set_gains(damp::as<T>(kPr).gains));
        CHECK_FALSE(lead_lag.set_gains(damp::as<T>(kLeadLag).gains));
        CHECK_FALSE(smc.set_gains(damp::as<T>(kSmc).gains));
        CHECK_FALSE(stsmc.set_gains(damp::as<T>(kStsmc).gains));
        CHECK_FALSE(adrc.set_gains(damp::as<T>(kAdrc).K)); // K is part of it, as of an LQG: a design installs the rest
        CHECK_FALSE(esc.set_gains(damp::as<T>(kEsc).gains));
        CHECK_FALSE(pr.valid());
        CHECK_FALSE(lead_lag.valid());
        CHECK_FALSE(smc.valid());
        CHECK_FALSE(stsmc.valid());
        CHECK_FALSE(adrc.valid());
        CHECK_FALSE(esc.valid());
        smc = damp::as<T>(kSmc);
        CHECK(smc.valid());
    }
}

// ---- the limits of the laws and the estimator that solve a QP ---------------------------
// An MPC's and an MHE's limit options hold more than a box (a list, a softness, the rows of a
// CoupledLimits), which is the design's: a getter returns it whole, and set_limits refuses another (#701).

namespace {

constexpr double     kQpTs = 0.05; // [s]
constexpr StateSpace kQpPlant{.A = Matrix{{-0.2, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0, 0.1}, {1.0, 0.5}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr double     kQpFar = 4096.0; // the operating point's states and inputs: a float holds 0.0005 there

/** An MPC with every kind of limit, about a point at @p op on each signal, or about none. */
template<typename... Point>
constexpr auto mpc_with_every_limit(double op, const Point&... point) {
    return design::mpc<8, 3>(
        kQpPlant, kQpTs, design::MPCCost{.Qy = diag(4.0, 1.0), .Rdu = diag(0.1, 0.1), .Ru = diag(0.01, 0.01)},
        design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(0.01, 0.01)}, design::OutputDisturbance{.walk = diag(0.1, 0.1)},
        design::ActuatorLimits{.lower = {op - 1.0, op - 1.0}, .upper = {op + 1.0, op + 1.0}}, design::ActuatorRateLimits{.lower = {-5.0, -7.0}, .upper = {5.0, 7.0}},
        design::OutputLimits{.outputs = {1, 0}, .lower = {op - 2.0, op - 3.0}, .upper = {op + 2.0, op + 3.0}, .softness = {.lower = {0.3, 0.7}, .upper = {0.3, 0.0}}},
        design::StateLimits{.states = {1}, .lower = op - 1.0, .upper = op + 1.0},
        design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}, {1.0, -1.0}}, .Edu = Matrix{{0.0, 0.0}, {0.1, 0.3}}, .lower = {(2.0 * op) - 1.7, -1.5}, .upper = {(2.0 * op) + 1.7, 1.5}},
        design::DisturbanceLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}, point...
    );
}
constexpr auto kQpEvery = mpc_with_every_limit(0.0);
constexpr auto kQpEveryFar = mpc_with_every_limit(kQpFar, design::OperatingPoint{.x = {kQpFar, kQpFar}, .u = {kQpFar, kQpFar}, .y = {kQpFar, kQpFar}});
constexpr auto kQpMhe = design::mhe<4>(
    kQpPlant, kQpTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(0.01, 0.01)}, design::OutputDisturbance{.walk = diag(0.1, 0.1)},
    design::StateLimits{.states = {1, 0}, .lower = {-1.0, -2.0}, .upper = {1.0, 2.0}, .softness = {.lower = {0.3, 1.0}, .upper = {0.3, 0.0}}},
    design::DisturbanceLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}
);
static_assert(kQpEvery.success && kQpEveryFar.success && kQpMhe.success);

/** The option @p limit with each end moved in by @p by. */
template<typename Option>
Option tightened(Option limit, double by) {
    using T = std::remove_cvref_t<decltype(limit.upper[0])>;
    for (size_t i = 0; i < detail::limit_entries<Option>; ++i) {
        limit.lower[i] += static_cast<T>(by);
        limit.upper[i] -= static_cast<T>(by);
    }
    return limit;
}

template<typename L>
concept ReadsRateLimits = requires(const L& law) { law.actuator_rate_limits(); };
template<typename L>
concept ReadsOutputLimits = requires(const L& law) { law.output_limits(); };
template<typename L>
concept ReadsStateLimits = requires(const L& law) { law.state_limits(); };
template<typename L>
concept ReadsCoupledLimits = requires(const L& law) { law.coupled_limits(); };

} // namespace

TEST_SUITE("set_limits on the QP laws") {
    TEST_CASE_TEMPLATE("An MPC takes each of its design's kinds, near and far from a point", T, float, double) {
        const auto check = [](const auto& law) {
            test::check_limits(
                law, tightened(law.actuator_limits(), 0.25), tightened(law.actuator_rate_limits(), 0.25), tightened(law.output_limits(), 0.25), tightened(law.state_limits(), 0.25),
                tightened(law.coupled_limits(), 0.25), tightened(law.disturbance_limits(), 0.25)
            );
            CHECK(law.sample_time() == static_cast<T>(kQpTs));
        };
        check(Law<kQpEvery, T>{});
        check(typename Law<kQpEvery, T>::Dense{damp::as<T>(kQpEvery)});
        check(Law<kQpEveryFar, T>{});
        check(typename Law<kQpEveryFar, T>::Dense{damp::as<T>(kQpEveryFar)});
        CHECK(typename Law<kQpEvery, T>::Dense{}.sample_time() == T{0});
    }

    TEST_CASE_TEMPLATE("Its limits set back as read leave the command as it was, far from the point too", T, float, double) {
        Law<kQpEveryFar, T> law;
        Law<kQpEveryFar, T> read_back;
        const ColVec<2, T>  y{static_cast<T>(kQpFar + 0.5), static_cast<T>(kQpFar - 0.25)};
        const ColVec<2, T>  r{static_cast<T>(kQpFar + 1.5), static_cast<T>(kQpFar)};
        for (int k = 0; k < 10; ++k) {
            REQUIRE(read_back.set_limits(read_back.actuator_limits(), read_back.output_limits(), read_back.state_limits(), read_back.coupled_limits()));
            CHECK(law.step(r, y) == read_back.step(r, y));
        }
    }

    TEST_CASE_TEMPLATE("Another list, softness, or row than an MPC's design has is refused, and nothing changes", T, float, double) {
        Law<kQpEvery, T> law;
        const auto       refused = [&](const auto& other) {
            const auto before = law.actuator_limits();
            const bool taken = law.set_limits(other) || law.set_limits(tightened(before, 0.25), other);
            return !taken && test::same_ends(law.actuator_limits(), before);
        };

        const auto y = law.output_limits();
        CHECK((y.outputs[0] == 1 && y.outputs[1] == 0));
        CHECK((y.softness.lower == ColVec{static_cast<T>(0.3), static_cast<T>(0.7)} && y.softness.upper(1) == T{0}));
        auto other_list = y;
        other_list.outputs[0] = 0;
        other_list.outputs[1] = 1;
        CHECK(refused(other_list));
        for (const T soft : {T{0}, T{1}, test::runtime_nan<T>()}) {
            auto other_softness = y;
            other_softness.softness.lower(1) = soft;
            CHECK(refused(other_softness));
        }

        auto x = law.state_limits();
        CHECK((x.states[0] == 1 && x.softness.lower(0) == T{1}));
        x.states[0] = 0;
        CHECK(refused(x));

        // The rows as the design call spells them: a matrix left out, or a number of the design's scalar.
        const Matrix Eu{{1.0, 1.0}, {1.0, -1.0}};
        const Matrix Edu{{0.0, 0.0}, {0.1, 0.3}};
        CHECK(law.set_limits(design::CoupledLimits{.Eu = Eu, .Edu = Edu, .lower = {-1.7, -1.5}, .upper = {1.5, 1.25}}));
        CHECK((law.coupled_limits().upper[0] == T{1.5} && law.coupled_limits().upper[1] == T{1.25}));
        CHECK(refused(design::CoupledLimits{.Eu = Eu, .lower = {-1.7, -1.5}, .upper = {1.5, 1.25}}));
        CHECK(refused(design::CoupledLimits{.Eu = Eu, .Edu = Edu, .Ey = Matrix{{0.0, 0.0}, {0.0, 0.5}}, .upper = {1.5, 1.25}}));
        CHECK(refused(design::CoupledLimits{.Eu = Eu, .Edu = Matrix{{0.0, 0.0}, {0.1, 0.301}}, .upper = {1.5, 1.25}}));
        CHECK(refused(design::CoupledLimits{.Eu = Eu, .Edu = Edu, .upper = {1.5, 1.25}, .softness = {}})); // the design's rows are hard
        auto rows = law.coupled_limits();
        rows.Eu(1, 0) = test::runtime_nan<T>();
        CHECK(refused(rows));
    }

    TEST_CASE_TEMPLATE("An MHE takes its two kinds, and refuses another list or softness", T, float, double) {
        const auto check = [](const auto& estimator) { test::check_limits(estimator, tightened(estimator.state_limits(), 0.25), tightened(estimator.disturbance_limits(), 0.25)); };
        check(Law<kQpMhe, T>{});
        check(typename Law<kQpMhe, T>::Dense{damp::as<T>(kQpMhe)});

        Law<kQpMhe, T> estimator;
        CHECK(estimator.sample_time() == static_cast<T>(kQpTs));
        auto x = estimator.state_limits();
        CHECK((x.states[0] == 1 && x.states[1] == 0 && x.softness.upper(1) == T{0}));
        x.softness.upper(1) = T{1};
        CHECK_FALSE(estimator.set_limits(x));
        x = estimator.state_limits();
        x.states[0] = 0;
        x.states[1] = 1;
        CHECK_FALSE(estimator.set_limits(x));
        CHECK(test::same_ends(estimator.state_limits(), Law<kQpMhe, T>{}.state_limits()));
    }

    TEST_CASE("What each spelling of a QP's Law has rows for, set_limits' question at compile time") {
        static constexpr auto kBare = design::mpc<8, 3>(kQpPlant, kQpTs, design::MPCCost{.Qy = {}, .Rdu = {}, .Ru = diag(0.01, 0.01)}, design::TrackedOutputs{});
        using Fixed = Law<kBare, float>;
        using Dense = Fixed::Dense;
        static_assert(!detail::limits_held<Fixed, design::ActuatorLimits<2>> && detail::limits_held<Dense, design::ActuatorLimits<2>>);
        static_assert(!detail::limits_held<Dense, design::ActuatorRateLimits<2>> && !detail::limits_held<Dense, design::OutputLimits<1>> && !detail::limits_held<Dense, design::StateLimits<1>>);
        static_assert(!detail::limits_held<Dense, design::CoupledLimits<1, Matrix<1, 2>>> && !detail::limits_held<Dense, design::DisturbanceLimits<>>);
        static_assert(!ReadsRateLimits<Dense> && !ReadsOutputLimits<Dense> && !ReadsStateLimits<Dense> && !ReadsCoupledLimits<Dense>);
        static_assert(ReadsRateLimits<Law<kQpEvery, float>> && ReadsOutputLimits<Law<kQpEvery, float>> && ReadsStateLimits<Law<kQpMhe, float>> && ReadsCoupledLimits<Law<kQpEvery, float>>);
        static_assert(!ShowsStorage<Dense> && !ShowsStorage<Law<kQpEvery, float>> && !ShowsStorage<Law<kQpMhe, float>>); // the storage is not the user's
        CHECK(Fixed{}.actuator_limits().upper[1] == damp::numeric_limits<float>::max());
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_contract.cpp
 * @brief The SISO runtime contract (#142) and the estimators' (#152), checked for every runtime at
 *        compile time
 *
 * Every SISO law holds its limits behind limits()/set_limits(), hands over with track(u, r, y),
 * reports its command with last_command() and whether it runs with valid(), and is built from its
 * design's result (concepts.hpp: SisoLaw). A law on the whole contract is listed under "Full
 * contract". What a law still lacks is listed under "Known gaps" as a static_assert that it lacks
 * it. A PR that closes a gap breaks that line, so it moves the law up rather than leave the list
 * stale, and a new law can't ship off the contract without saying so here.
 *
 * A `constexpr` design's Law<kRes, T>, its ::Constant and its ::Runtime are checked against each
 * other: what each holds, which retunes, and that they run the same law.
 *
 * Every estimator says whether it runs with valid() and what its last update did with
 * last_status(), and is built from its design (concepts.hpp: RecursiveEstimator for the recursive
 * filters), with its own list of gaps.
 */

#include <algorithm>
#include <cmath>

#include "damp/concepts.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/excitation.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/parameter_estimation.hpp"
#include "damp/estimation/rls.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/state_variable_filter.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

using PI = PIController<float>;
using CascadePI = Cascade<PI, PI, float>;
using SwitchedPI = SwitchedController<PI, PI, PI, float>;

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

} // namespace

// ---------------------------------------------------------------------------------------------
// Full contract
// ---------------------------------------------------------------------------------------------

static_assert(SisoLaw<PIDController<float>, float>);
static_assert(SisoLaw<PIDController<double>, double>);
static_assert(SisoLaw<PIController<float>, float>);
static_assert(SisoLaw<PDController<float>, float>);
static_assert(SisoLaw<PController<float>, float>);
static_assert(SisoLaw<SMCController<float>, float>);
static_assert(SisoLaw<SMCController<double>, double>);
static_assert(SisoLaw<STSMCController<float>, float>);
static_assert(SisoLaw<ADRCController<1, float>, float>);
static_assert(SisoLaw<ADRCController<2, float>, float>);
static_assert(SisoLaw<SmithPredictor<16, float>, float>);
static_assert(SisoLaw<SmithPredictor<16, float, SMCController<float>>, float>);
static_assert(SisoLaw<SwitchedPI, float>);

// Cascade: not a SisoController (step(r, y_outer, y_inner)); its contract is limits() (the inner law's), track(u, r, y_outer, y_inner), last_command() and valid().
static_assert(HoldsLimits<CascadePI> && CascadeTracking<CascadePI, float> && ReportsCommand<CascadePI, float> && ReportsValidity<CascadePI>);

// ExtremumSeekingController: an optimizer (step(J, valid)), not a SisoController; its contract is limits(), track(u), last_command() and valid().
static_assert(HoldsLimits<ESC> && OptimizerTracking<ESC, float> && ReportsCommand<ESC, float> && ReportsValidity<ESC>);
static_assert(!SisoController<ESC, float>);
static_assert(SisoLaw<PRController<float>, float> && ErrorTracking<PRController<float>, float>);
static_assert(SisoLaw<PRController<double, 3>, double>); // a bank, design::Harmonics
static_assert(SisoLaw<LeadLagController<float>, float> && ErrorTracking<LeadLagController<float>, float>);
static_assert(SisoLaw<LeadLagController<double, 2>, double>); // design::lead_lag's series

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
static_assert(damp::constructible_from<ADRCController<2, float>, design::ADRCResult<2, float>>);
static_assert(damp::constructible_from<ExtremumSeekingController<float>, design::ESCResult<float>>);
static_assert(damp::constructible_from<SmithPredictor<16, float>, design::SmithPredictorResult<float, 16>>);

// ---------------------------------------------------------------------------------------------
// A constexpr design's Law has three spellings (#160). Law<kRes, T>, the default, takes its
// structure from the design (PID's narrowest mode, the PR bank's resonators, the lead-lag sections,
// the repetitive buffer, the Smith delay states and its primary's mode) and holds its gains as
// members, so it retunes with set_gains where its Runtime does. ::Constant has the same structure
// with its gains constants of the type, and no set_gains. ::Runtime is the family's runtime, which
// any design of the same shape fits. RAM is ::Constant ≤ Law ≤ ::Runtime: every family's
// ::Constant has gains to drop, so it is strictly smaller, and the default Law is smaller than
// the Runtime where the structure leaves out a term (a PI, a Smith predictor's PI primary). The
// repetitive and Smith runtimes have no set_gains (a repetitive period is a buffer size; a Smith
// predictor retunes through its primary).
// ---------------------------------------------------------------------------------------------

namespace {

inline constexpr double kPi = 3.14159265358979323846;

inline constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01, design::DerivativeFilter{.Tf = 0.02});
inline constexpr auto kPiLoop = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::InputLimits{.lower = {-1.0}, .upper = {1.0}});
inline constexpr auto kPr = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = 2.0 * kPi * 50.0, .wc = 5.0}, 1e-4, design::Harmonics{{1, 5, 7}});
inline constexpr auto kLeadLag = design::lead_lag({.phase_max = 0.6, .wc = 20.0, .dc_gain_boost = 10.0}, 1e-3);
inline constexpr auto kRepetitive = design::repetitive_binomial<2>({.w0 = 2.0 * kPi * 50.0, .gain = 0.5}, 1e-4);
inline constexpr auto kSmc = design::smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, 0.01);
inline constexpr auto kStsmc = design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, 1e-3);
inline constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 2.0}, 1e-3);
inline constexpr auto kEsc = design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lp_omega = 2.0 * kPi * 8.0}, 1e-3);
inline constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, InputDelay<12>{1.05}, design::SIMC{.tau_c = 1.0});

/** @brief A law whose gains set_gains changes at run time: it takes back the gains it reports. */
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

/** @brief The Law of @p Res in float holds no more than its Runtime, and its ::Constant strictly less than it: the gains it drops. */
template<const auto& Res>
inline constexpr bool ram_ordered = (sizeof(typename Law<Res, float>::Constant) < sizeof(Law<Res, float>)) && (sizeof(Law<Res, float>) <= sizeof(typename Law<Res, float>::Runtime));

/** @brief The Law of @p Res in float retunes where its Runtime does, and its ::Constant never does. */
template<const auto& Res>
inline constexpr bool retunes_as_its_runtime = (Retunable<Law<Res, float>> == Retunable<typename Law<Res, float>::Runtime>) && !Retunable<typename Law<Res, float>::Constant>;

/** @brief The primary controller a Smith predictor @p S runs. */
template<typename S>
using primary_t = damp::remove_cvref_t<decltype(damp::declval<S&>().primary())>;

/** @brief Each of the three spellings of @p Res's Law in float is a SisoLaw. */
template<const auto& Res>
inline constexpr bool all_on_contract = SisoLaw<Law<Res, float>, float> && SisoLaw<typename Law<Res, float>::Constant, float> && SisoLaw<typename Law<Res, float>::Runtime, float>;

} // namespace

static_assert(ram_ordered<kPid> && retunes_as_its_runtime<kPid> && Retunable<Law<kPid, float>>);
static_assert(ram_ordered<kPiLoop> && retunes_as_its_runtime<kPiLoop> && Retunable<Law<kPiLoop, float>>);
static_assert(ram_ordered<kPr> && retunes_as_its_runtime<kPr> && Retunable<Law<kPr, float>>);
static_assert(ram_ordered<kLeadLag> && retunes_as_its_runtime<kLeadLag> && Retunable<Law<kLeadLag, float>>);
static_assert(ram_ordered<kSmc> && retunes_as_its_runtime<kSmc> && Retunable<Law<kSmc, float>>);
static_assert(ram_ordered<kStsmc> && retunes_as_its_runtime<kStsmc> && Retunable<Law<kStsmc, float>>);
static_assert(ram_ordered<kAdrc> && retunes_as_its_runtime<kAdrc> && Retunable<Law<kAdrc, float>>);
static_assert(ram_ordered<kEsc> && retunes_as_its_runtime<kEsc> && Retunable<Law<kEsc, float>>);
static_assert(ram_ordered<kRepetitive> && retunes_as_its_runtime<kRepetitive> && !Retunable<Law<kRepetitive, float>>);
static_assert(ram_ordered<kSmith> && retunes_as_its_runtime<kSmith> && !Retunable<Law<kSmith, float>>);
static_assert(Retunable<primary_t<Law<kSmith, float>>> && Retunable<primary_t<Law<kSmith, float>::Runtime>>);
static_assert(!Retunable<primary_t<Law<kSmith, float>::Constant>>); // the primary's gains are the type's too

// The structure is the design's: a PI's Law and a Smith predictor's with a PI primary hold no derivative.
static_assert(sizeof(Law<kPiLoop, float>) < sizeof(Law<kPiLoop, float>::Runtime));
static_assert(sizeof(Law<kSmith, float>) < sizeof(Law<kSmith, float>::Runtime));

// All three spellings are on the contract the Runtime is on.
static_assert(all_on_contract<kPid> && all_on_contract<kPiLoop> && all_on_contract<kPr> && all_on_contract<kLeadLag>);
static_assert(all_on_contract<kSmc> && all_on_contract<kStsmc> && all_on_contract<kAdrc> && all_on_contract<kSmith>);
static_assert(HoldsLimits<Law<kEsc, float>> && OptimizerTracking<Law<kEsc, float>, float> && ReportsCommand<Law<kEsc, float>, float> && ReportsValidity<Law<kEsc, float>>);
static_assert(HoldsLimits<Law<kEsc, float>::Constant> && OptimizerTracking<Law<kEsc, float>::Constant, float> && ReportsCommand<Law<kEsc, float>::Constant, float>);
static_assert(ErrorTracking<Law<kRepetitive, float>, float> && ReportsCommand<Law<kRepetitive, float>, float> && ReportsValidity<Law<kRepetitive, float>>);
static_assert(ErrorTracking<Law<kRepetitive, float>::Constant, float> && ReportsCommand<Law<kRepetitive, float>::Constant, float>);

// ---------------------------------------------------------------------------------------------
// Known gaps: none. A runtime that misses part of the contract is listed here, as a
// static_assert(!…) of what it lacks, until a PR closes it and moves the runtime up.
// ---------------------------------------------------------------------------------------------

// =============================================================================================
// The estimator side (#152). A recursive filter is a RecursiveEstimator (concepts.hpp):
// valid(), last_status(), state(), covariance(), predict(u), reset() and reset(x0, P0), its
// measurement update returning whether the reading was taken, and built from its design (or its
// model and the KalmanNoise the designs take). The other estimators are checked on the share of
// it their shape has, and every design they are built from carries success, status and as<U>().
// =============================================================================================

namespace {

struct Cart { // ẋ = [v, u]: the nonlinear filters' model
    [[nodiscard]] ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const { return ColVec<2, float>{x[1], u[0]}; }
};
struct CartPosition { // y = p
    [[nodiscard]] ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

using KF = KalmanFilter<2, 1, 1, float>;
using EKF = ExtendedKalmanFilter<Cart, float>;
using UKF = UnscentedKalmanFilter<Cart, float>;
using ESKF = ErrorStateKalmanFilter<6, float>;
using Attitude = ESKFOrientationFilter<float, 6>;
using Navigator = InsNavigator<float>;

/** @brief A measurement update through a Measurement h that says whether the reading was taken: update(h, y, R). */
template<typename E, typename H, size_t NY, typename T>
concept UpdatesThrough = requires(E e, const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R) {
    { e.update(h, y, R) } -> damp::convertible_to<bool>;
};

/** @brief A measurement update with a linear reading that says whether it was taken: update(y, C, R). */
template<typename E, size_t NX, size_t NY, typename T>
concept UpdatesLinear = requires(E e, const ColVec<NY, T>& y, const Matrix<NY, NX, T>& C, const Matrix<NY, NY, T>& R) {
    { e.update(y, C, R) } -> damp::convertible_to<bool>;
};

/** @brief An error-state update from an innovation through H that says whether it was taken: update_innovation(ν, H, R). */
template<typename E, size_t NX, size_t NY, typename T>
concept UpdatesInnovation = requires(E e, const ColVec<NY, T>& nu, const Matrix<NY, NX, T>& H, const Matrix<NY, NY, T>& R) {
    { e.update_innovation(nu, H, R) } -> damp::convertible_to<bool>;
};

/** @brief A design result as every design's: success, a DesignStatus that says why it failed, and as<U>(). */
template<typename R>
concept CarriesStatus = requires(const R& r) {
    { r.success } -> damp::convertible_to<bool>;
    { r.status } -> damp::convertible_to<design::DesignStatus>;
    r.template as<float>();
};

} // namespace

// ---------------------------------------------------------------------------------------------
// Full contract: the recursive filters
// ---------------------------------------------------------------------------------------------

static_assert(RecursiveEstimator<KF, 2, 1, float> && UpdatesLinear<KF, 2, 1, float>);
static_assert(damp::constructible_from<KF, design::KalmanResult<2, 1, 1, float, 2, 1>> && damp::constructible_from<KF, StateSpace<2, 1, 1, float, 2, 1>, design::KalmanNoise<2, 1, float>>);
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
static_assert(ReportsValidity<Attitude> && ReportsUpdateStatus<Attitude> && damp::constructible_from<Attitude, design::ESKFResult<6, 6, float>>);
static_assert(ReportsValidity<Navigator> && ReportsUpdateStatus<Navigator> && damp::constructible_from<Navigator, design::ESKFResult<kInsErrorDim, kInsMeasDim, float>>);

// ---------------------------------------------------------------------------------------------
// The fused-tick estimators (StateEstimator: step(y, u), state()), the parameter estimators and
// the disturbance observers, each built from its design and saying whether it runs.
// ---------------------------------------------------------------------------------------------

static_assert(StateEstimator<MHE<1, 1, 1, 4, float>, 1, 1, 1, float> && ReportsValidity<MHE<1, 1, 1, 4, float>> && ReportsUpdateStatus<MHE<1, 1, 1, 4, float>>);
static_assert(damp::constructible_from<MHE<1, 1, 1, 4, float>, design::MHEResult<1, 1, 1, 4, float>>);
static_assert(StateEstimator<FixedGainObserver<2, 1, 1, float>, 2, 1, 1, float> && ReportsValidity<FixedGainObserver<2, 1, 1, float>>);
static_assert(damp::constructible_from<FixedGainObserver<2, 1, 1, float>, design::KalmanResult<2, 1, 1, float>>);
static_assert(StateEstimator<ESO<2, float>, 3, 1, 1, float> && ReportsValidity<ESO<2, float>> && damp::constructible_from<ESO<2, float>, design::ESOResult<2, float>>);
static_assert(ReportsValidity<DOB<float>> && ReportsUpdateStatus<DOB<float>> && damp::constructible_from<DOB<float>, design::DOBResult<float>>);
static_assert(ReportsValidity<ClassicalDOB<1, 2, 1, 2, float>> && ReportsUpdateStatus<ClassicalDOB<1, 2, 1, 2, float>>);
static_assert(damp::constructible_from<ClassicalDOB<1, 2, 1, 2, float>, design::ClassicalDobResult<1, 2, 1, 2, float>>);
static_assert(ReportsValidity<RlsVector<2, float>> && ReportsUpdateStatus<RlsVector<2, float>> && damp::constructible_from<RlsVector<2, float>, design::RlsVectorResult<2, float>>);
static_assert(ReportsValidity<StateVariableFilter<2, float>> && ReportsUpdateStatus<StateVariableFilter<2, float>>);
static_assert(damp::constructible_from<StateVariableFilter<2, float>, design::StateVariableFilterResult<float>>);
static_assert(ParameterEstimator<FirstOrderPlantEstimator<float>, 2, float>);

// The orientation filters tuned by a gain or τ: built from their design (design::complementary,
// madgwick, mahony), valid() on whether it succeeded, last_status() on whether the step's readings
// could be used, reset(). No gain alone builds one.
static_assert(ReportsValidity<ComplementaryFilter<float>> && ReportsUpdateStatus<ComplementaryFilter<float>>);
static_assert(ReportsValidity<ComplementaryFilter<float, float>> && ReportsUpdateStatus<ComplementaryFilter<float, float>>);
static_assert(ReportsValidity<MadgwickFilter<float>> && ReportsUpdateStatus<MadgwickFilter<float>>);
static_assert(ReportsValidity<MahonyFilter<float>> && ReportsUpdateStatus<MahonyFilter<float>>);
static_assert(damp::constructible_from<ComplementaryFilter<float>, design::ComplementaryResult<double>> && damp::constructible_from<ComplementaryFilter<float, float>, design::ComplementaryResult<double>>);
static_assert(damp::constructible_from<MadgwickFilter<float>, design::MadgwickResult<double>> && damp::constructible_from<MahonyFilter<float>, design::MahonyResult<double>>);
static_assert(!damp::constructible_from<ComplementaryFilter<float>, float> && !damp::constructible_from<ComplementaryFilter<float, float>, float>);
static_assert(!damp::constructible_from<MadgwickFilter<float>, float> && !damp::constructible_from<MahonyFilter<float>, float, float>);

// Every estimator design carries success, its status and as<U>().
static_assert(CarriesStatus<design::KalmanResult<2, 1, 1, double>> && CarriesStatus<design::MHEResult<1, 1, 1, 4, double>> && CarriesStatus<design::ESOResult<2, double>>);
static_assert(CarriesStatus<design::ESKFResult<6, 3, double>> && CarriesStatus<design::ESKFResult<kInsErrorDim, kInsMeasDim, double>>);
static_assert(CarriesStatus<design::DOBResult<double>> && CarriesStatus<design::ClassicalDobResult<1, 2, 1, 2, double>>);
static_assert(CarriesStatus<design::RlsVectorResult<2, double>> && CarriesStatus<design::StateVariableFilterResult<double>>);
static_assert(CarriesStatus<design::ChirpResult<double>> && CarriesStatus<design::ImpulseResult<double>> && CarriesStatus<design::MultiSineResult<3, double>>);
static_assert(CarriesStatus<design::PRBSResult<double>> && CarriesStatus<design::RampResult<double>> && CarriesStatus<design::StepResult<double>>);
static_assert(CarriesStatus<design::StepTrainResult<double>> && CarriesStatus<design::SteppedSineResult<3, double>>);
static_assert(CarriesStatus<design::ComplementaryResult<double>> && CarriesStatus<design::MadgwickResult<double>> && CarriesStatus<design::MahonyResult<double>>);

// ---------------------------------------------------------------------------------------------
// Known gaps on the estimator side, each a static_assert(!…) of what the estimator lacks, until a
// PR closes it and moves the estimator up.
// ---------------------------------------------------------------------------------------------

// No last_status(): a fixed gain takes every reading, a NaN one included (#160 holds these runtimes).
static_assert(!ReportsUpdateStatus<FixedGainObserver<2, 1, 1, float>>);
static_assert(!ReportsUpdateStatus<ReducedOrderObserver<3, 1, float>>);
static_assert(!ReportsUpdateStatus<ESO<2, float>>);

namespace {

/**
 * @brief The largest difference over @p n ticks between the commands of @p Res's three spellings
 *        in @p T: the default Law's and ::Constant's, each against ::Runtime's, relative to
 *        1 + |its command|
 *
 * Each tick is evaluated into a local before it is compared: two inlined copies of one formula
 * may round apart under -ffast-math and fused multiply-adds, and a constant folds where a member
 * is loaded, so the three agree to a few ulps of the command, carried on by the law's memory,
 * never bit for bit.
 */
template<const auto& Res, typename T, typename Tick>
double worst_of_three(Tick tick, int n) {
    typename Law<Res, T>::Constant constant;
    Law<Res, T>                    law;
    typename Law<Res, T>::Runtime  runtime{Res};
    double                         worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const T      uc = tick(constant, k);
        const T      ul = tick(law, k);
        const T      ur = tick(runtime, k);
        const double scale = 1.0 + std::abs(static_cast<double>(ur));
        worst = std::max({worst, std::abs(static_cast<double>(uc) - static_cast<double>(ur)) / scale, std::abs(static_cast<double>(ul) - static_cast<double>(ur)) / scale});
    }
    return worst;
}

/** @brief A reference that keeps every law inside its limits and away from a steady state. */
template<typename T>
T reference_at(int k) {
    return static_cast<T>(0.5 * std::sin(0.05 * k));
}

/** @brief The reading paired with reference_at. */
template<typename T>
T reading_at(int k) {
    return static_cast<T>((0.3 * std::sin(0.031 * k)) + 0.1);
}

} // namespace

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
        CHECK_FALSE(kf.update(ColVec<1, float>{1.0F}, Matrix<1, 2, float>{{1.0F, 0.0F}}, 1.0F));
        CHECK_FALSE(ekf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F));
        CHECK_FALSE(ukf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F));
        CHECK_FALSE(eskf.update_innovation(ColVec<1, float>{1.0F}, Matrix<1, 6, float>{{1.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F}}, 1.0F));
        CHECK(kf.last_status() == UpdateStatus::refused);
        CHECK(ekf.last_status() == UpdateStatus::refused);
        CHECK(ukf.last_status() == UpdateStatus::refused);
        CHECK(eskf.last_status() == UpdateStatus::refused);

        // The same filters from a model and its noise run, and take the reading.
        EKF running_ekf{Cart{}, 0.01F, {.process = Matrix<2, 2, float>::identity()}};
        UKF running_ukf{Cart{}, 0.01F, {.process = Matrix<2, 2, float>::identity()}};
        REQUIRE(running_ekf.valid());
        REQUIRE(running_ukf.valid());
        running_ekf.predict(u);
        running_ukf.predict(u);
        CHECK(running_ekf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F));
        CHECK(running_ukf.update(CartPosition{}, ColVec<1, float>{1.0F}, 1.0F));
        CHECK(running_ekf.last_status() == UpdateStatus::ok);
        CHECK(running_ukf.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("an estimator handed a reading while not valid() reports refused, never the status it had") {
        //! ESKFOrientationFilter and InsNavigator skipped the update and kept the last one's status.
        const float       nan = damp::test::runtime_nan<float>();
        const Vec3<float> level{0.0F, 0.0F, 9.81F};
        const Vec3<float> north{0.0F, 1.0F, 0.0F};

        // Default-constructed: no design to run.
        ESKFOrientationFilter<float, 6> marg{};
        ESKFOrientationFilter<float, 3> imu{};
        Navigator                       nav{};
        marg.step(level, Vec3<float>{}, north, 0.01F);
        imu.step(level, Vec3<float>{}, 0.01F);
        CHECK_FALSE(nav.update_position(Vec3<float>{}));
        CHECK(marg.last_status() == UpdateStatus::refused);
        CHECK(imu.last_status() == UpdateStatus::refused);
        CHECK(nav.last_status() == UpdateStatus::refused);

        // Running with an update taken, then made invalid: the next reading is refused, not a stale ok.
        constexpr design::AttitudeNoise<double> noise{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3, .mag_std = 3.0};
        ESKFOrientationFilter<float, 6>         running{design::eskf_marg(noise)};
        running.step(level, Vec3<float>{}, north, 0.01F);
        REQUIRE(running.last_status() == UpdateStatus::ok);
        running.set_covariance(Matrix<6, 6, float>::identity() * nan);
        REQUIRE_FALSE(running.valid());
        running.step(level, Vec3<float>{}, north, 0.01F);
        CHECK(running.last_status() == UpdateStatus::refused);

        const auto ins = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2});
        Navigator  aided{ins, NavFrame::ENU};
        REQUIRE(aided.update_position(Vec3<float>{}));
        REQUIRE(aided.last_status() == UpdateStatus::ok);
        InsState<float> x0{};
        x0.q = Quaternion<float>::identity();
        aided.reset(x0, Matrix<kInsErrorDim, kInsErrorDim, float>::identity() * nan);
        REQUIRE_FALSE(aided.valid());
        CHECK_FALSE(aided.update_velocity(Vec3<float>{}, Matrix<3, 3, float>::identity()));
        CHECK(aided.last_status() == UpdateStatus::refused);

        // A navigator whose error filter runs but whose position R is not a covariance.
        Navigator bad_r{ErrorStateKalmanFilterConfig<kInsErrorDim, float>{.Qc = ins.Qc.as<float>(), .P0 = ins.P0.as<float>()}, Matrix<3, 3, float>::identity() * nan, NavFrame::ENU};
        REQUIRE(bad_r.filter().valid());
        REQUIRE_FALSE(bad_r.valid());
        CHECK_FALSE(bad_r.update_position(Vec3<float>{}));
        CHECK(bad_r.last_status() == UpdateStatus::refused);

        // The rest of the estimators #181 and #194 put on the contract, default-constructed.
        ComplementaryFilter<float>        comp{};
        ComplementaryFilter<float, float> scalar{};
        MadgwickFilter<float>             madgwick{};
        MahonyFilter<float>               mahony{};
        ClassicalDOB<1, 2, 1, 2, float>   cdob{};
        StateVariableFilter<2, float>     svf{};
        DOB<float>                        dob{};
        RlsVector<2, float>               rls{};
        comp.step(level, Vec3<float>{}, 0.01F);
        scalar.step(1.0F, 0.0F, 0.01F);
        madgwick.step(level, Vec3<float>{}, north, 0.01F);
        mahony.step(level, Vec3<float>{}, north, 0.01F);
        (void)cdob.step(1.0F, 0.5F);
        svf.step(ColVec<2, float>{1.0F, 1.0F});
        CHECK_FALSE(dob.update(0.0F, 1.0F));
        CHECK_FALSE(rls.update(ColVec<2, float>{1.0F, 1.0F}, 1.0F));
        for (const UpdateStatus status : {comp.last_status(), scalar.last_status(), madgwick.last_status(), mahony.last_status(), cdob.last_status(), svf.last_status(), dob.last_status(), rls.last_status()}) {
            CHECK(status == UpdateStatus::refused);
        }
    }

    TEST_CASE_TEMPLATE("ClassicalDOB, StateVariableFilter and DOB refuse a reading that is not finite, and say so", T, float, double) {
        const T nan = damp::test::runtime_nan<T>();
        const T inf = damp::test::runtime_inf<T>();

        // ClassicalDOB: the filters and d̂ hold through the refused sample, and the command is less the d̂ held.
        const auto dob_design = design::classical_dob(damp::array<double, 1>{0.1}, damp::array<double, 2>{1.0, -0.9}, damp::array<double, 1>{0.2}, damp::array<double, 2>{1.0, -0.8});
        REQUIRE(dob_design.success);
        ClassicalDOB<1, 2, 1, 2, T> cdob{dob_design.template as<T>()};
        for (int k = 0; k < 10; ++k) {
            (void)cdob.step(static_cast<T>(0.1 * k), static_cast<T>(0.5));
        }
        CHECK(cdob.last_status() == UpdateStatus::ok);
        for (const T bad : {nan, inf}) {
            const T d_hat = cdob.disturbance();
            CHECK(static_cast<double>(cdob.step(bad, static_cast<T>(0.5))) == doctest::Approx(static_cast<double>(static_cast<T>(0.5) - d_hat)).epsilon(4.0 * static_cast<double>(eps<T>())));
            CHECK(cdob.last_status() == UpdateStatus::refused);
            CHECK(cdob.disturbance() == d_hat);
        }
        (void)cdob.step(static_cast<T>(1.0), nan); // a NaN command is returned as it is, never held
        CHECK(cdob.last_status() == UpdateStatus::ok);
        CHECK(damp::isfinite(cdob.step(static_cast<T>(1.0), static_cast<T>(0.5))));
        cdob.reset();
        CHECK(cdob.last_status() == UpdateStatus::ok);
        ClassicalDOB<1, 2, 1, 2, T> inert{};
        CHECK(inert.step(T{1}, static_cast<T>(0.5)) == static_cast<T>(0.5));
        CHECK(inert.last_status() == UpdateStatus::refused);

        // StateVariableFilter: a sample with a NaN in any channel is refused whole, every channel held.
        StateVariableFilter<2, T> svf{design::state_variable_filter(2.0 * kPi * 20.0, 1e-3)};
        for (int k = 0; k < 10; ++k) {
            svf.step(ColVec<2, T>{static_cast<T>(k), static_cast<T>(2 * k)});
        }
        CHECK(svf.last_status() == UpdateStatus::ok);
        const FilteredSignal<T> first = svf[0];
        for (const T bad : {nan, inf}) {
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

        // DOB: an innovation that is not finite is refused, d̂ held.
        DOB<T> dob{design::dob(design::DOBConfig<double>{.gain = 0.5}).template as<T>()};
        REQUIRE(dob.update(T{0}, T{1}));
        const T held = dob.state().disturbance_hat;
        for (const T bad : {nan, inf}) {
            CHECK_FALSE(dob.update(T{0}, bad));
            CHECK_FALSE(dob.update(bad, T{0}));
            CHECK(dob.last_status() == UpdateStatus::refused);
            CHECK(dob.state().disturbance_hat == held);
        }
    }

    TEST_CASE("every SISO runtime is checked against the contract at compile time") {
        CHECK(SisoLaw<PIDController<float>, float>); // the static_asserts above are the test
    }

    TEST_CASE_TEMPLATE("a constexpr design's Law, its ::Constant and its ::Runtime give the same commands over a run", T, float, double) {
        const auto by_r_y = [](auto& l, int k) { return l.step(reference_at<T>(k), reading_at<T>(k)); };
        const auto by_e = [](auto& l, int k) { return l.step(static_cast<T>(std::sin(2.0 * kPi * k / 200.0))); };
        const auto seeking = [](auto& l, int) { // the ESC on its own objective, a peak at u = 0.6
            const T u = l.input();
            return l.step(-(u - static_cast<T>(0.6)) * (u - static_cast<T>(0.6)));
        };
        // A few ulps a tick, which a recursion near the unit circle (a resonance, a lag's slow pole,
        // an integrator) carries on: PR's bank and the Smith predictor's PI drift furthest, up to about
        // 2⁷ ulps of the command over the run, in float and in double, with fused multiply-adds or without.
        const double tol = 1024.0 * static_cast<double>(eps<T>());
        const int    n = 2000;
        const double pid = worst_of_three<kPid, T>(by_r_y, n);
        const double pi = worst_of_three<kPiLoop, T>(by_r_y, n);
        const double pr = worst_of_three<kPr, T>(by_r_y, n);
        const double lead_lag = worst_of_three<kLeadLag, T>(by_r_y, n);
        const double repetitive = worst_of_three<kRepetitive, T>(by_e, n);
        const double smc = worst_of_three<kSmc, T>(by_r_y, n);
        const double stsmc = worst_of_three<kStsmc, T>(by_r_y, n);
        const double adrc = worst_of_three<kAdrc, T>(by_r_y, n);
        const double esc = worst_of_three<kEsc, T>(seeking, n);
        const double smith = worst_of_three<kSmith, T>(by_r_y, n);
        CHECK(pid <= tol);
        CHECK(pi <= tol);
        CHECK(pr <= tol);
        CHECK(lead_lag <= tol);
        CHECK(repetitive <= tol);
        CHECK(smc <= tol);
        CHECK(stsmc <= tol);
        CHECK(adrc <= tol);
        CHECK(esc <= tol);
        CHECK(smith <= tol);
    }
}

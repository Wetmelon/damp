// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_refusals.cpp
 * @brief The conditions of the compile-time refusals (#108), each a named predicate its
 *        static_assert reads, checked here on every combination that decides it
 *
 * A static_assert is a hard error that no doctest case can observe, so each refusal's condition is
 * a predicate of its own, `option_set::unique`, `target_holdable`, `law_admissible`, and this suite
 * checks its logic. That the designs call them, and what their messages say, is the compile-fail
 * harness's (checks/refusals/, tools/refusal_check.sh): a case per kind of refusal.
 */

#include <cstddef>

#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/detail/mpc_design.hpp"
#include "damp/controllers/detail/placed_design.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/close_loop.hpp"
#include "damp/design/detail/siso_point.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/measurement_filter.hpp"
#include "damp/design/model_result.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/mhe_design.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/late_readings.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/fir.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/identification/rls.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "doctest.h"

namespace {

using damp::diag;
using damp::Matrix;
using namespace damp::design;
using damp::design::detail::option_set;

constexpr double                    kTs = 0.01;
constexpr damp::StateSpace<2, 1, 1> kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

// the options, as the braces of a call deduce them
using Limits = decltype(ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
using Tracked = decltype(TrackedOutputs{});
using TrackedFirst = decltype(TrackedOutputs{0});
using Noise = decltype(KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
using Placed = decltype(ObserverPoles{-20.0, -25.0});
using Filter = decltype(DerivativeFilter{.Tf = 0.01});
using Integral = decltype(IntegralAction{.Q = 1.0});
using IntegralFirst = decltype(IntegralAction{.Q = 1.0, .outputs = {0}});
using Disturbance = decltype(InputDisturbance{});
using DisturbanceSecond = decltype(InputDisturbance{.outputs = {1}});
using Measured = decltype(MeasuredDisturbance{.Bd = Matrix{{1.0}, {0.0}}});
using Set = decltype(InvariantSet<128>{});
using States = decltype(StateLimits{.states = {1}, .lower = {-2.0}, .upper = {2.0}});
using Delay = decltype(InputDelay<1>{0.01});

// a design's list: two kinds alone and a group of three
using Options = option_set<kind::ActuatorLimits, kind::TrackedOutputs, detail::one_of<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>>;

// the designs a Law is declared on: one that succeeded, in double and float, one that failed, a
// continuous one, and one made at start-up
constexpr auto kGood = state_feedback(kCart, kTs, LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
constexpr auto kGoodFloat = state_feedback(kCart.as<float>(), 0.01f, LQRCost{.Q = diag(10.0f, 1.0f), .R = 0.1f});
constexpr auto kFailed = state_feedback(kCart, kTs, LQRCost{.Q = diag(10.0, 1.0), .R = -0.1});
constexpr auto kPlans = mpc<8, 2>(kCart, 0.1, MPCCost{.Qy = {}, .Rdu = 0.1}, TrackedOutputs{});
constexpr auto kFreeMoves = mpc<20, 4>(kCart, 0.1, MPCCost{.Qy = {}, .Rdu = 1e-9}, TrackedOutputs{}); // a long horizon and moves that cost next to nothing: H holds what tells them apart past float's digits
constexpr auto kWindow = mhe<2>(kCart, 0.1, Noise{.Q = diag(0.1, 0.1), .R = 1e-4});

/// Two states of one pole under one noise: P∞ holds them equal past float's digits.
constexpr damp::StateSpace<2, 1, 1, double, 1, 1> kAlike{.A = {{0.9, 0.0}, {0.0, 0.9}}, .B = {{0.1}, {0.1}}, .C = {{1.0, 0.0}}, .G = {{1.0}, {1.0}}, .Ts = 0.1};
constexpr auto                                    kTwins = mhe<2>(kAlike, KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
constexpr auto                                    kContinuous = state_feedback(kCart, LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
const auto                                        kStartUp = state_feedback(kCart, kTs, LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});

} // namespace

TEST_SUITE("Refusals") {
    TEST_CASE("set_limits takes the options a law has a place for, each with an entry per channel (#701)") {
        static constexpr auto kSpeed = pid(Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, ActuatorLimits{.lower = -1.0, .upper = 1.0});
        using Speed = damp::Law<kSpeed, float>;
        using Rate = ActuatorRateLimits<1>;
        CHECK(damp::detail::limits_held<Speed::Tunable, Limits>);
        CHECK(!damp::detail::limits_held<Speed::Tunable, Rate>); // left out by the design
        CHECK(!damp::detail::limits_held<Speed::Tunable, Limits, IntegralLimits<1>>);
        CHECK(damp::detail::limits_held<Speed::Dense, Limits, Rate, IntegralLimits<1>>);
        CHECK(!damp::detail::limits_held<damp::PController<float>, IntegralLimits<1>>); // a P has no integral

        using Storage = damp::detail::CommandLimits<float>;
        CHECK(damp::detail::limits_fit<Storage, Limits, Rate>);
        CHECK(!damp::detail::limits_fit<Storage, ActuatorLimits<2>>);
        CHECK(!damp::detail::limits_fit<Storage, Limits, ActuatorRateLimits<2>>);
        CHECK(damp::detail::limits_fit<damp::detail::RLSLimits<2, float>, ParameterLimits<2>>);
        CHECK(!damp::detail::limits_fit<damp::detail::RLSLimits<2, float>, ParameterLimits<1>>);

        // An LQ law's: two inputs, an integrator, and no move limit or disturbance.
        using Lq = damp::detail::StateFeedbackLimits<damp::LQShape{.nx = 3, .nu = 2, .ni = 1}, float>;
        CHECK(damp::detail::limits_fit<Lq, ActuatorLimits<2>, IntegralLimits<2>, StateLimits<1, double, 3>>);
        CHECK(!damp::detail::limits_fit<Lq, IntegralLimits<1>>); // a range per input, not per integrator
        CHECK(!damp::detail::limits_fit<Lq, Limits>);
        CHECK(!damp::detail::limits_fit<Lq, StateLimits<2>>); // one state
        CHECK(!damp::detail::limits_fit<Lq, Rate>);
        CHECK(!damp::detail::limits_fit<Lq, DisturbanceLimits<1>>);
    }

    TEST_CASE("StateLimits: an LQ design needs one state and its outer terms, and an MPC and an MHE take none") {
        CHECK(damp::design::detail::one_state_limited<StateLimits<1, double, 2>>);
        CHECK(!damp::design::detail::one_state_limited<StateLimits<2, double, 1>>);
        CHECK(damp::design::detail::outer_terms_listed<StateLimits<1, double, 1>>);
        CHECK(!damp::design::detail::outer_terms_listed<StateLimits<1>>);
        CHECK(damp::design::detail::outer_terms_listed<ActuatorLimits<1>>); // another option is not its business
        CHECK(damp::detail::lists_outer<StateLimits<1, double, 2>>);
        CHECK(!damp::detail::lists_outer<StateLimits<1>>);
        CHECK(!damp::detail::lists_outer<StateLimits<1, double, 1>>); // an integer end, or a term: outer_given reads which
        CHECK(damp::detail::outer_given(StateLimits{.states = {1}, .outer = {0}}));
        CHECK(!damp::detail::outer_given(StateLimits{.states = {1}, .lower = {0}}));
    }

    TEST_CASE("an option pack: a number, an option of no listed kind, a kind twice, two of a group") {
        CHECK(Options::numberless<Limits, Tracked>);
        CHECK(!Options::numberless<Limits, bool>); // a bool where a count goes
        CHECK(!Options::numberless<int>);

        CHECK(Options::known<>);
        CHECK(Options::known<Limits, Tracked, Noise>);
        CHECK(!Options::known<Limits, Filter>);
        CHECK(!detail::mpc_options::known<decltype(Handover{})>); // refused with its own message
        CHECK(!detail::eso_options::known<Limits>);               // a design that takes none

        CHECK(detail::option_count<kind::ActuatorLimits, Limits, Tracked, Limits> == 2);
        CHECK(Options::unique<Limits, Tracked>);
        CHECK(!Options::unique<Limits, Tracked, Limits>);
        CHECK(!Options::unique<Noise, Noise>); // a group's kind given twice
        CHECK(detail::option_set<kind::DerivativeFilter>::unique<Filter>);
        CHECK(!detail::option_set<kind::DerivativeFilter>::unique<Filter, Filter>);

        CHECK(Options::apart<Noise, Limits>);
        CHECK(Options::apart<Placed>);
        CHECK(!Options::apart<Noise, Placed>);
        CHECK(!Options::apart<Limits, Placed, Tracked, Noise>);
        CHECK(Options::excludes<kind::KalmanNoise, kind::ObserverGain>);
        CHECK(!Options::excludes<kind::KalmanNoise, kind::KalmanNoise>);
        CHECK(!Options::excludes<kind::ActuatorLimits, kind::TrackedOutputs>);
    }

    TEST_CASE("a spec slot takes a spec of its kinds, and bare braces are none") {
        CHECK(detail::state_feedback_spec::takes<decltype(LQRCost{.Q = diag(1.0, 1.0), .R = 0.1})>);
        CHECK(detail::state_feedback_spec::takes<decltype(Poles{-2.0, -3.0})>);
        CHECK(!detail::state_feedback_spec::takes<detail::Unspelled>);
        CHECK(!detail::state_feedback_spec::takes<Noise>); // a filter goes among the options
        CHECK(detail::kalman_spec::takes<Noise>);
        CHECK(!detail::kalman_spec::takes<detail::Unspelled>);
        CHECK(!detail::mpc_spec::takes<detail::Unspelled>);

        // one BrysonWeights for both: an LQ gain weighs no move, and an MPC no state (#702)
        using OnStates = decltype(BrysonWeights{.x_max = {0.1, 0.5}, .u_max = {5.0}});
        using OnOutputs = decltype(BrysonWeights{.y_max = {0.1, 0.5}, .du_max = {5.0}});
        using OnInputs = decltype(BrysonWeights{.u_max = {5.0}});
        CHECK((detail::state_feedback_spec::takes<OnStates> && detail::state_feedback_spec::takes<OnOutputs> && detail::mpc_spec::takes<OnStates> && detail::mpc_spec::takes<OnOutputs>));
        CHECK((detail::bryson_weighs_states<OnStates> && !detail::bryson_weighs_moves<OnStates>));
        CHECK((!detail::bryson_weighs_states<OnOutputs> && detail::bryson_weighs_moves<OnOutputs>));
        CHECK((detail::bryson_weighs_one<OnStates> && detail::bryson_weighs_one<OnOutputs> && !detail::bryson_weighs_one<OnInputs> && !detail::bryson_weighs_one<BrysonWeights<>>));
        CHECK((detail::bryson_fits_inputs<OnStates, 1> && !detail::bryson_fits_inputs<OnStates, 2> && detail::bryson_fits_inputs<OnOutputs, 1> && !detail::bryson_fits_inputs<OnOutputs, 2>));
        CHECK(detail::bryson_fits_inputs<decltype(BrysonWeights{.y_max = {0.1}}), 3>); // both left out: no weight on any input
        CHECK(!detail::bryson_fits_inputs<decltype(BrysonWeights{.y_max = {0.1}, .u_max = {5.0, 1.0}, .du_max = {5.0}}), 2>);
    }

    TEST_CASE("Poles list one pole per state and integrator, a Gain is sized to the law's model") {
        using P2 = decltype(Poles{-2.0, -3.0});
        using P3 = decltype(Poles{-2.0, -3.0, -4.0});
        CHECK(detail::gain_spec_sized<P2, 2, 1, 0>);
        CHECK(!detail::gain_spec_sized<P3, 2, 1, 0>);
        CHECK(detail::gain_spec_sized<P3, 2, 1, 1>); // an integrator's pole
        CHECK(!detail::gain_spec_sized<P2, 2, 1, 1>);

        using K2 = decltype(Gain{.K = Matrix{{1.0, 2.0}}});
        using K3 = decltype(Gain{.K = Matrix{{1.0, 2.0, 3.0}}});
        CHECK(detail::gain_spec_sized<K2, 2, 1, 0>);
        CHECK(!detail::gain_spec_sized<K3, 2, 1, 0>);
        CHECK(detail::gain_spec_sized<K3, 2, 1, 0, Delay>); // a column per delay state
        CHECK(detail::gain_spec_sized<K3, 2, 1, 1>);        // and per integrator
    }

    TEST_CASE("ObserverPoles list one pole per plant and disturbance state") {
        using O1 = decltype(ObserverPoles{-20.0});
        using O3 = decltype(ObserverPoles{-20.0, -25.0, -30.0});
        using Plant = damp::StateSpace<2, 1, 1, double, 2>;
        CHECK(detail::filter_spec_sized<Placed, Plant>);
        CHECK(!detail::filter_spec_sized<O1, Plant>);
        CHECK(!detail::filter_spec_sized<O3, Plant>);
        CHECK(detail::filter_spec_sized<O3, Plant, Disturbance>); // the disturbance state's pole
    }

    TEST_CASE("the options on an LQ law's integrators need an IntegralAction beside them") {
        using Range = IntegralLimits<1>;
        using Unwind = AntiWindup<double>;
        using Weights = SetpointWeights<double>;
        using Lq = detail::state_feedback_options;
        CHECK(Lq::met<>);
        CHECK(Lq::met<ActuatorLimits<1>, Tracked>);
        CHECK(!Lq::met<Range>);
        CHECK(!Lq::met<Unwind, Tracked>);
        CHECK(!Lq::met<Weights, Disturbance, Noise>); // a disturbance model is no integrator of the law's
        CHECK(Lq::met<Range, Unwind, Weights, Integral>);
        CHECK(Lq::met<IntegralFirst, Unwind>);
        CHECK(!detail::pid_options::takes<kind::IntegralAction>); // a PID has an integral of its own: its lists need nothing
        CHECK(detail::pid_options::met<Range, Unwind, Weights>);
    }

    TEST_CASE("a target holds at most one output per input, and the offset-free shares fit it") {
        //! The outputs held: the tracked ones, every output without a list, every output of a
        //! regulator under a measured disturbance, and an LQI's integrated outputs.
        CHECK(detail::target_holdable<1, 2, 0>);
        CHECK(detail::target_holdable<1, 2, 0, TrackedFirst>);
        CHECK(!detail::target_holdable<1, 2, 0, Tracked>);
        CHECK(detail::target_holdable<2, 2, 0, Tracked>);
        CHECK(!detail::target_holdable<1, 2, 0, Measured>);
        CHECK(detail::target_holdable<1, 2, 1, IntegralFirst>);
        CHECK(!detail::target_holdable<1, 2, 2, Integral>);
        CHECK(!detail::target_holdable<1, 2, 0, Disturbance>); // a disturbance model on every output

        CHECK(detail::offset_shares_apart<Integral>);
        CHECK(detail::offset_shares_apart<Disturbance>);
        CHECK(!detail::offset_shares_apart<Integral, Disturbance>); // each would take every output
        CHECK(!detail::offset_shares_apart<IntegralFirst, Disturbance>);
        CHECK(detail::offset_shares_apart<IntegralFirst, DisturbanceSecond>);

        CHECK(detail::offset_shares_fit<2, 2, 1, Tracked, IntegralFirst, DisturbanceSecond>);
        CHECK(!detail::offset_shares_fit<2, 2, 1, TrackedFirst, IntegralFirst, DisturbanceSecond>);
        CHECK(detail::offset_shares_fit<2, 2, 0>); // nothing held
    }

    TEST_CASE("an MPC with integer inputs runs on its own solver, online") {
        using Whole = decltype(mpc<5, 1>(kCart, kTs, MPCCost{}, IntegerInputs{0}));
        using Real = decltype(mpc<5, 1>(kCart, kTs, MPCCost{}));
        CHECK(damp::detail::solves_integer_inputs<Whole::shape, damp::WarmStartActiveSetSolver>);
        CHECK(!damp::detail::solves_integer_inputs<Whole::shape, damp::ADMMSolver<>>);
        CHECK(damp::detail::solves_integer_inputs<Real::shape, damp::ADMMSolver<>>);
        CHECK(!detail::explicit_without_integer_inputs<Whole>);
        CHECK(detail::explicit_without_integer_inputs<Real>);
    }

    TEST_CASE("a prefilter takes a filter of one signal, or one for each reference, and a law with a reference") {
        using Section = BiquadResult<double>;
        using Pid = PIDResult<double>;
        CHECK(detail::prefilter_takes_filter<Section>);
        CHECK(detail::prefilter_takes_filter<FirstOrderSectionResult<float>>);
        CHECK(detail::prefilter_takes_filter<SecondOrderSectionsResult<2, double>>);
        CHECK(detail::prefilter_takes_filter<LowPassResult<3, double>>);
        CHECK(detail::prefilter_takes_filter<FIRResult<8, float>>);
        CHECK(!detail::prefilter_takes_filter<Pid>);

        CHECK(detail::prefilter_takes_law<Pid>);
        CHECK(detail::prefilter_takes_law<PrefilterResult<double, Pid, Section>>);
        CHECK(!detail::prefilter_takes_law<Section>);
        const damp::StateSpace axes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        const LQRCost          cost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)};
        CHECK(!detail::prefilter_takes_law<decltype(state_feedback(axes, 0.01, cost))>);                  // no reference
        CHECK(detail::prefilter_takes_law<decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{}))>); // two
        CHECK(detail::prefilter_takes_law<decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{{0}}))>);
        CHECK(detail::prefilter_takes_filter<PerChannelResult<Section, Through>>);
        CHECK(!detail::prefilter_takes_filter<PerChannelResult<DeadZone<double>, Through>>);
    }

    TEST_CASE("a law with several channels takes a per_channel with a part for each, of one kind") {
        using Section = BiquadResult<double>;
        using Curve = ActuatorCurve<3, double>;
        using Zone = DeadZone<double>;
        CHECK(detail::part_for_each<1, Section>);
        CHECK(detail::part_for_each<2, PerChannelResult<Section, Through>>);
        CHECK(!detail::part_for_each<2, Section>);
        CHECK(!detail::part_for_each<3, PerChannelResult<Section, Through>>);
        CHECK(!detail::part_for_each<1, PerChannelResult<Section, Through>>);

        CHECK(detail::channel_parts_agree<Section, FIRResult<8, float>, Through>);
        CHECK(detail::channel_parts_agree<Through, Curve, ActuatorCurve<5, float>>);
        CHECK(detail::channel_parts_agree<Through, Through>);
        CHECK(!detail::channel_parts_agree<Curve, Zone>);
        CHECK(!detail::channel_parts_agree<Through, Section, Zone>);
        CHECK(!detail::channel_parts_agree<Section, PIDResult<double>>);
        CHECK(detail::filters_channels<PerChannelResult<Through, Through>>);
        CHECK(!detail::filters_channels<PerChannelResult<Curve, Through>>);

        const damp::StateSpace axes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        const LQRCost          cost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)};
        using Two = decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{}));
        using Mpc = decltype(mpc<5, 1>(axes, 0.01, MPCCost{.Qy = diag(1.0, 1.0), .Rdu = diag(1.0, 1.0)}, TrackedOutputs{}));
        CHECK(detail::stage_commands<Two> == 2);
        CHECK(detail::stage_commands<Mpc> == 2);
        CHECK(detail::stage_commands<PrefilterResult<double, Two, PerChannelResult<Section, Section>>> == 2);
        CHECK(detail::stage_commands<SeriesResult<double, Two, PerChannelResult<Section, Section>>> == 2);
        CHECK(detail::stage_commands<ActuatorMapResult<double, Two, 0, 0>> == 0); // its commands are in the actuators' units
        CHECK(detail::stage_commands<PIDResult<double>> == 1);
        CHECK(detail::stage_commands<Section> == 0);

        CHECK(detail::feedforward_takes_law<Two>);
        CHECK(!detail::feedforward_takes_law<Mpc>);
        CHECK(!detail::feedforward_takes_law<decltype(state_feedback(axes, 0.01, cost))>); // no reference
        CHECK(!detail::sum_takes_law<Two>);                                                // a term pairs one command with one output
        CHECK(detail::feedforward_matrix<Matrix<2, 2, double>, 2, 2>);
        CHECK(!detail::feedforward_matrix<Matrix<2, 3, double>, 2, 2>);
        CHECK(!detail::feedforward_matrix<double, 2, 2>);
    }

    TEST_CASE("an augment takes a law with one command and one reference, and terms on the error or one observer, and a feedforward a gain or a filter") {
        const damp::StateSpace lag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        const auto             cost = LQRCost{.Q = Matrix{{1.0}}, .R = 1.0};
        const auto             at = OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
        using Pid = PIDResult<double>;
        using Dob = decltype(dob(lag, 0.01, DOBSpec{.bandwidth = 20.0}));
        using Rep = decltype(repetitive({.frequency = 5.0}, 0.01));
        using Pr = decltype(pr(PRSpec{.Kp = 0.0, .Ki = 1.0, .frequency = 5.0}, 0.01));
        CHECK(detail::sum_takes_law<Pid>);
        CHECK(detail::sum_takes_law<SumResult<double, Pid, Dob>>);
        CHECK(detail::sum_takes_law<decltype(state_feedback(lag, 0.01, cost, TrackedOutputs{}))>);
        CHECK(!detail::sum_takes_law<decltype(state_feedback(lag, 0.01, cost))>); // a regulator has no reference
        CHECK(!detail::sum_takes_law<Dob>);

        CHECK(detail::augment_takes_terms<Dob, Rep, Pr>);
        CHECK(detail::augment_takes_terms<Pr, Pr>);
        CHECK(!detail::augment_takes_terms<>);
        CHECK(!detail::augment_takes_terms<Dob, Dob>);
        CHECK(!detail::augment_takes_terms<Pid>);
        CHECK(!detail::augment_takes_terms<decltype(pr(PRSpec{.Kp = 0.0, .Ki = 1.0, .frequency = 5.0}, 0.01, at))>); // the law alone is about a point

        CHECK(detail::feedforward_takes<double>);
        CHECK(detail::feedforward_takes<int>);
        CHECK(detail::feedforward_takes<FIRResult<8, float>>);
        CHECK(!detail::feedforward_takes<Pid>);

        CHECK(detail::sum_point_known<Pid>);
        CHECK(detail::sum_point_known<decltype(pid(lag, 0.01, LoopShape{.crossover = 3.0}, at))>);
        CHECK(detail::sum_point_known<decltype(state_feedback(lag, 0.01, cost, TrackedOutputs{}))>);
        CHECK(!detail::sum_point_known<decltype(state_feedback(lag, 0.01, cost, IntegralAction{.Q = 1.0}, at))>); // it holds x and u alone
    }

    TEST_CASE("a series takes a law with one command, and a filter of one signal") {
        using Section = BiquadResult<double>;
        using Pid = PIDResult<double>;
        CHECK(detail::signal_filter_design<Section>);
        CHECK(detail::signal_filter_design<FIRResult<8, float>>);
        CHECK(!detail::signal_filter_design<Pid>);

        CHECK(detail::one_command<Pid>);
        CHECK(detail::one_command<PrefilterResult<double, Pid, Section>>);
        CHECK(detail::one_command<SeriesResult<double, Pid, Section>>);
        CHECK(!detail::one_command<Section>);
        CHECK(!detail::one_command<ActuatorMapResult<double, Pid, 0>>); // its command is in the actuator's unit: nothing goes after it
        CHECK(!detail::sum_takes_law<ActuatorMapResult<double, Pid, 5>>);
        CHECK(detail::has_actuator_map<ActuatorMapResult<double, Pid, 5>>);
        CHECK(detail::has_actuator_map<PrefilterResult<double, ActuatorMapResult<double, Pid, 0>, Section>>);
        CHECK(!detail::has_actuator_map<SeriesResult<double, Pid, Section>>);
        CHECK(!detail::has_actuator_map<Pid>);
        CHECK(detail::actuator_mapped<DeadZone<double>, ActuatorLimits<1, double>>);
        CHECK(detail::actuator_mapped<ActuatorCurve<3, double>>);
        CHECK(!detail::actuator_mapped<ActuatorLimits<1, double>>);
        CHECK(!detail::one_command<decltype(dob(damp::StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, 0.01, DOBSpec{.bandwidth = 20.0}))>); // step(y, u) is no law's
        const damp::StateSpace one{.A = Matrix{{-1.0, 0.0}, {1.0, -2.0}}, .B = Matrix{{1.0}, {0.0}}, .C = Matrix{{0.0, 1.0}}};
        const damp::StateSpace two{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}}};
        CHECK(detail::one_command<decltype(state_feedback(one, 0.01, LQRCost{.Q = diag(1.0, 1.0), .R = 1.0}))>); // a regulator too
        CHECK(!detail::one_command<decltype(state_feedback(two, 0.01, LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, TrackedOutputs{}))>);
    }

    TEST_CASE("a cascade takes two laws, the inner one with a reference per command of the outer one, and its options with the inner law's design alone") {
        const damp::StateSpace axes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        const damp::StateSpace lag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        const LQRCost          cost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)};
        const auto             at = OperatingPoint{.x = {2.0, 1.0}, .u = {2.0, 2.0}, .y = {2.0, 1.0}};
        const auto             pi = pid(Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01);
        using Pid = PIDResult<double>;
        using Regulator = decltype(state_feedback(axes, 0.01, cost));
        using Tracker = decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{}));
        using Loop = decltype(close_loop(lag, pi));
        using One = decltype(DrivenReferences{0});
        CHECK(detail::cascade_takes_outer<Pid>);
        CHECK(detail::cascade_takes_outer<Regulator>);
        CHECK(!detail::cascade_takes_outer<Loop>);                                                 // a plant
        CHECK(!detail::cascade_takes_outer<BiquadResult<double>>);                                 // a filter
        CHECK(!detail::cascade_takes_outer<decltype(repetitive({.frequency = 5.0}, 0.01))>);       // an add-on
        CHECK(!detail::cascade_takes_outer<decltype(dob(lag, 0.01, DOBSpec{.bandwidth = 20.0}))>); // an observer
        CHECK(detail::cascade_takes_inner<Pid>);
        CHECK(detail::cascade_takes_inner<Tracker>);
        CHECK(detail::cascade_takes_inner<Loop>);
        CHECK(detail::cascade_takes_inner<decltype(cascade(pi, pi))>);
        CHECK(!detail::cascade_takes_inner<Regulator>);
        CHECK(detail::cascade_options_apply<Pid, One>);
        CHECK(detail::cascade_options_apply<Loop>);
        CHECK(!detail::cascade_options_apply<Loop, InnerTicks>);
        CHECK(detail::cascade_options_apply<Loop, Separation>); // a closed loop has no ratio of its own
        CHECK(detail::separation_has_loops<Pid, InnerTicks>);
        CHECK(detail::separation_has_loops<Loop, Separation>);
        CHECK(!detail::separation_has_loops<Pid, Separation>);
        CHECK(!detail::separation_has_loops<decltype(cascade(pi, pi)), Separation>);
        CHECK(detail::separation_measures_outer<Pid, Loop, Separation>);
        CHECK(detail::separation_measures_outer<decltype(prefilter(pi, lowpass_1st({.cutoff = 1.0}, 0.01))), Loop>); // no ratio asked for
        CHECK(!detail::separation_measures_outer<decltype(prefilter(pi, lowpass_1st({.cutoff = 1.0}, 0.01))), Loop, Separation>);
        CHECK(!detail::separation_measures_outer<Tracker, Loop, Separation>); // of another plant: two commands
        CHECK(detail::cascade_commands_fit<Pid, Pid>);
        CHECK(detail::cascade_commands_fit<Regulator, Tracker>);
        CHECK(detail::cascade_commands_fit<Pid, Tracker, One>);
        CHECK(!detail::cascade_commands_fit<Pid, Tracker>);
        CHECK(!detail::cascade_commands_fit<Regulator, Pid>);
        CHECK(!detail::cascade_commands_fit<Regulator, Pid, decltype(DrivenReferences{0, 1})>); // the inner law has one
        using About = decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{}, at));
        CHECK(!detail::cascade_point_known<Regulator, About>);
        CHECK(detail::cascade_point_known<About, About>);
        CHECK(detail::cascade_point_known<Regulator, decltype(state_feedback(axes, 0.01, cost, TrackedOutputs{}, KalmanNoise{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, at))>); // it reads y itself
        CHECK(!detail::sum_takes_law<decltype(cascade(pi, pi))>);                                                                                                               // a term goes on one of its laws
    }

    TEST_CASE("a composite runs in one scalar: its laws run in it, and its sensors read it") {
        using damp::PIController;
        CHECK(damp::detail::laws_run_in<float, PIController<float>, PIController<float>>);
        CHECK(damp::detail::laws_run_in<double, PIController<double>>);
        CHECK(!damp::detail::laws_run_in<float, PIController<float>, PIController<double>>);
        CHECK(!damp::detail::laws_run_in<float, PIController<double>, PIController<double>>); // alike, but not in the T given
        CHECK(!damp::detail::laws_run_in<double, PIController<float>>);

        constexpr auto in_float = [](const damp::ColVec<2, float>& x, const damp::ColVec<1, float>& /*u*/) { return damp::ColVec{x[0]}; };
        constexpr auto in_double = [](const damp::ColVec<2, double>& x, const damp::ColVec<1, double>& /*u*/) { return damp::ColVec{x[0]}; };
        CHECK(damp::detail::readings_in<float, decltype(in_float)>);
        CHECK(damp::detail::readings_in<double, decltype(in_double)>);
        CHECK(!damp::detail::readings_in<float, decltype(in_float), decltype(in_double)>);
    }

    TEST_CASE("an InvariantSet needs NC = NP, no StateLimits, no CoupledLimits, and no IntegerInputs, and an MPC takes no Handover") {
        CHECK(detail::invariant_set_given<Set>);
        CHECK(!detail::invariant_set_given<DARECost>);
        CHECK(!detail::invariant_set_given<>);

        CHECK(detail::invariant_set_horizon<8, 8, Limits, Set>);
        CHECK(!detail::invariant_set_horizon<8, 3, Limits, Set>);
        CHECK(detail::invariant_set_horizon<8, 3, Limits>);
        CHECK(detail::invariant_set_horizon<8, 3, DARECost>);

        CHECK(detail::invariant_set_without_state_limits<Limits, Set>);
        CHECK(!detail::invariant_set_without_state_limits<Set, States>);
        CHECK(detail::invariant_set_without_state_limits<States>);

        CHECK(detail::invariant_set_without_coupled_limits<Limits, Set>);
        CHECK(!detail::invariant_set_without_coupled_limits<Set, CoupledLimits<1, double>>);
        CHECK(detail::invariant_set_without_coupled_limits<CoupledLimits<1, double>, DARECost>);

        CHECK(detail::invariant_set_without_integer_inputs<Limits, Set>);
        CHECK(!detail::invariant_set_without_integer_inputs<Set, IntegerInputs<1>>);
        CHECK(detail::invariant_set_without_integer_inputs<IntegerInputs<1>, DARECost>);

        CHECK(!detail::invariant_set_horizon<8, 3, Set, HoldSteps<3>>); // holds longer than 1 are fewer moves than periods

        CHECK(detail::mpc_without_handover<Limits, Set>);
        CHECK(!detail::mpc_without_handover<decltype(Handover{})>);

        CHECK(detail::terminal_cost_fits<1, decltype(TerminalCost{.Qy = 2.0})>);
        CHECK(!detail::terminal_cost_fits<1, decltype(TerminalCost{.Qy = diag(2.0, 2.0)})>);
    }

    TEST_CASE("a CoupledLimits reads a signal, and its matrices and ends are of the plant's sizes") {
        using Two = CoupledLimits<2, Matrix<2, 3>, Unset, Matrix<2, 1>>; // two limits on 3 inputs and an output
        CHECK(detail::coupled_limits_sized<3, 1, Limits, Two>);
        CHECK(!detail::coupled_limits_sized<2, 1, Two>);
        CHECK(!detail::coupled_limits_sized<3, 2, Two>);
        CHECK(!detail::coupled_limits_sized<3, 1, CoupledLimits<1, Matrix<2, 3>>>); // an end for one row of two
        CHECK(!detail::coupled_limits_sized<3, 1, CoupledLimits<1, Unset, double>>);
        CHECK(detail::coupled_limits_sized<1, 1, CoupledLimits<1, Unset, double>>); // a number: one limit on one input
        CHECK(!detail::coupled_limits_sized<1, 1, CoupledLimits<1, int>>);
        CHECK(detail::coupled_limits_sized<3, 1, Limits>);

        CHECK(detail::coupled_limits_read<Two>);
        CHECK(detail::coupled_limits_read<CoupledLimits<1, Unset, double>>);
        CHECK(!detail::coupled_limits_read<Limits, CoupledLimits<>>);
        CHECK(detail::coupled_limits_read<Limits>);
    }

    TEST_CASE("a table takes a SwitchHysteresis where its law switches designs, and no table is of explicit MPCs") {
        using Mpc = decltype(mpc<4, 2>(kCart, kTs, MPCCost{}));
        using Explicit = decltype(explicit_mpc<4, 8>(Mpc{}, ExplicitRange<2, 1, 0, 0>{}));
        using Pid = PIDResult<double>;
        CHECK(detail::schedulable_design<Mpc>);
        CHECK(detail::schedulable_design<Pid>);
        CHECK(!detail::schedulable_design<Explicit>);
        CHECK(detail::schedule_switches<Mpc, SwitchHysteresis>);
        CHECK(detail::schedule_switches<Pid>);
        CHECK(detail::schedule_switches<Mpc>);
        CHECK(!detail::schedule_switches<Pid, SwitchHysteresis>);
    }

    TEST_CASE("a HoldSteps gives a hold for each of the NC moves") {
        CHECK(detail::hold_steps_per_move<4, Limits, HoldSteps<4>>);
        CHECK(!detail::hold_steps_per_move<4, Limits, HoldSteps<3>>);
        CHECK(!detail::hold_steps_per_move<4, HoldSteps<10>>);
        CHECK(detail::hold_steps_per_move<4, Limits>);
    }

    TEST_CASE("a DisturbancePreview needs a MeasuredDisturbance, and a tick's preview of d the option") {
        using Measured = MeasuredDisturbance<2, 1>;
        CHECK(detail::mpc_options::met<Limits, DisturbancePreview, Measured>);
        CHECK(!detail::mpc_options::met<Limits, DisturbancePreview>);
        CHECK(detail::mpc_options::met<Limits, Measured>);

        constexpr Measured load{.Bd = Matrix{{0.0}, {0.5}}};
        using Ahead = decltype(mpc<5, 2>(kCart, kTs, MPCCost{}, load, DisturbancePreview{}));
        using Held = decltype(mpc<5, 2>(kCart, kTs, MPCCost{}, load));
        CHECK(damp::detail::takes_disturbance_preview<Ahead::shape>);
        CHECK(!damp::detail::takes_disturbance_preview<Held::shape>);
    }

    TEST_CASE("an explicit MPC's range is sized on its design") {
        using Res = decltype(mpc<5, 1>(kCart, kTs, MPCCost{})); // a regulator: θ = [x; u_prev]
        CHECK(detail::explicit_range_sized<ExplicitRange<2, 1>, Res>);
        CHECK(!detail::explicit_range_sized<ExplicitRange<3, 1>, Res>);
        CHECK(!detail::explicit_range_sized<ExplicitRange<2, 1, 0, 1>, Res>); // a regulator takes no reference
        CHECK(!detail::explicit_range_sized<MPCCost<>, Res>);
    }

    TEST_CASE("a Law is declared on a constexpr design that succeeded at a sample time, or on one made at start-up") {
        CHECK(kGood.success);
        CHECK(damp::detail::law_admissible<kGood>);
        CHECK(damp::detail::law_admissible<kGoodFloat>);
        CHECK(kFailed.status == DesignStatus::bad_weights);
        CHECK(!damp::detail::law_admissible<kFailed>);
        CHECK(kContinuous.success);
        CHECK(!damp::detail::law_admissible<kContinuous>); // no sample time to run at
        CHECK(!damp::detail::constant_design<kStartUp>);
        CHECK(damp::detail::law_admissible<kStartUp>); // its runtime checks it, at run time
    }

    TEST_CASE("a Law in another scalar is of a design that its .as<T>() still takes: an MPC's Hessian and an MHE's arrival weight factor there") {
        using damp::detail::converted_status;
        CHECK(converted_status<kGood, double>() == DesignStatus::ok); // nothing converted
        CHECK(converted_status<kGood, float>() == DesignStatus::ok);  // gains have nothing to factor
        CHECK(converted_status<kGoodFloat, double>() == DesignStatus::ok);
        CHECK(converted_status<kFailed, double>() == DesignStatus::bad_weights);
        CHECK(converted_status<kFailed, float>() == DesignStatus::bad_weights); // it keeps its own cause
        CHECK(converted_status<kPlans, float>() == DesignStatus::ok);
        CHECK(kFreeMoves.success);
        CHECK(converted_status<kFreeMoves, double>() == DesignStatus::ok);
        CHECK(converted_status<kFreeMoves, float>() == DesignStatus::singular);
        CHECK(converted_status<kWindow, float>() == DesignStatus::ok);
        CHECK(kTwins.success);
        CHECK(converted_status<kTwins, double>() == DesignStatus::ok);
        CHECK(converted_status<kTwins, float>() == DesignStatus::singular);
    }

    TEST_CASE("A single-loop law's point is the loop's: one y, one u or none, and no x where no plant has states") {
        CHECK(damp::detail::loop_point_fits<1, 1>);
        CHECK(damp::detail::loop_point_fits<0, 1>); // u left out is 0
        CHECK(!damp::detail::loop_point_fits<1, 0>);
        CHECK(!damp::detail::loop_point_fits<2, 1>);
        CHECK(!damp::detail::loop_point_fits<1, 2>);
        CHECK(detail::is_loop_point<OperatingPoint<0, 1, 1>>);
        CHECK(!detail::is_loop_point<OperatingPoint<1, 1, 1>>);
        CHECK(!detail::is_loop_point<OperatingPoint<0, 1, 0>>);
    }

    TEST_CASE("a covariance field with entries is required, one without is not") {
        CHECK(detail::omissible_field<Matrix<0, 0>>);
        CHECK(!detail::omissible_field<Matrix<1, 1>>);
        CHECK(!detail::omissible_field<Matrix<2, 2, float>>);
        const KalmanNoise<2, 0> no_readings{.Q = diag(0.1, 0.1)}; // an ExtendedKalmanFilter's: R has no entries
        CHECK(no_readings.Q(1, 1) == doctest::Approx(0.1));
    }

    TEST_CASE("a Require needs a loop to check: none on gains, a spec, or a design without a plant, and on an Ultimate with AMIGO alone") {
        CHECK(detail::asks_no_margins<>);
        CHECK(detail::asks_no_margins<Filter, Handover>);
        CHECK(!detail::asks_no_margins<Require>);
        CHECK(!detail::asks_no_margins<Handover, Require>);
        CHECK(detail::ultimate_require_fits<AMIGO, Require>);
        CHECK(detail::ultimate_require_fits<LoopShape<double>>);
        CHECK(!detail::ultimate_require_fits<LoopShape<double>, Require>);
    }

    TEST_CASE("a MeasurementFilter needs a loop to lag: none on gains, or a lead-lag's spec alone") {
        using Filtered = MeasurementFilter<LowPassResult<1>>;
        CHECK(detail::reads_unfiltered<>);
        CHECK(detail::reads_unfiltered<Handover, Require>);
        CHECK(!detail::reads_unfiltered<Filtered>);
        CHECK(!detail::reads_unfiltered<Handover, Filtered>);
    }

    TEST_CASE("a MeasurementFilter holds a linear filter of one reading: a design, or its model") {
        CHECK(detail::filters_reading<LowPassResult<1>>);
        CHECK(detail::filters_reading<LowPassResult<3, float>>);
        CHECK(detail::filters_reading<FirstOrderSectionResult<double>>);
        CHECK(detail::filters_reading<BiquadResult<double>>);
        CHECK(detail::filters_reading<SecondOrderSectionsResult<2, double>>);
        CHECK(detail::filters_reading<FIRResult<16>>);
        CHECK(detail::filters_reading<TransferFunctionResult<2, 2>>); // a filter design without Ts
        CHECK(detail::filters_reading<damp::TransferFunction<1, 2>>);
        CHECK(detail::filters_reading<damp::StateSpace<2, 1, 1>>);
        CHECK(!detail::filters_reading<damp::StateSpace<2, 1, 2>>);         // a quadrature generator: two outputs
        CHECK(!detail::filters_reading<StateSpaceResult<2, 1, 2>>);         // and its design
        CHECK(!detail::filters_reading<PIDResult<double>>);                 // a law: r and y in
        CHECK(!detail::filters_reading<ExactDifferentiatorResult<double>>); // not linear
        CHECK(!detail::filters_reading<double>);                            // a cutoff is no filter
    }

    TEST_CASE("a MeasurementFilter is in the loop that SIMC, AMIGO, and LoopShape tune on a model without it") {
        CHECK(detail::tunes_through_filter<SIMC<double>, FOPDT<double>>);
        CHECK(detail::tunes_through_filter<AMIGO, FOPDT<double>>);
        CHECK(detail::tunes_through_filter<LoopShape<double>, damp::StateSpace<1, 1, 1>>);
        CHECK(!detail::tunes_through_filter<AMIGO, Ultimate<double>>); // the relay test ran through it
        CHECK(!detail::tunes_through_filter<LoopShape<double>, Ultimate<double>>);
        CHECK(!detail::tunes_through_filter<LoopShape<double>, damp::array<damp::FRFPoint<double>, 3>>); // so did a measured response
        CHECK(!detail::tunes_through_filter<PolePlacement<double>, damp::StateSpace<1, 1, 1>>);
        CHECK(!detail::tunes_through_filter<Poles<2, double>, damp::StateSpace<1, 1, 1>>);
    }

    TEST_CASE("loop_margins takes a MeasurementFilter with a law that reads the plant's one output") {
        using Filtered = MeasurementFilter<LowPassResult<1>>;
        using Lqr = decltype(state_feedback(kCart, kTs, LQRCost{.Q = diag(1.0, 1.0), .R = 1.0}));
        CHECK(detail::filter_on_reading<PIDResult<double>, 1, Filtered>);
        CHECK(!detail::filter_on_reading<PIDResult<double>, 2, Filtered>);
        CHECK(!detail::filter_on_reading<Lqr, 1, Filtered>); // it reads the state
        CHECK(detail::filter_on_reading<Lqr, 1>);
    }

    TEST_CASE("close_loop on a SISO law about a point takes a plant that carries the point's states") {
        using Linearized = LinearizationResult<1, 1, 1, double, damp::Holds::point>;
        using Plain = damp::StateSpace<1, 1, 1>;
        using Lqr = decltype(state_feedback(kCart, kTs, LQRCost{.Q = diag(1.0, 1.0), .R = 1.0}, OperatingPoint{.x = damp::ColVec{1.0, 0.0}}));
        CHECK(detail::point_has_states<Linearized, SmithPredictorResult<double, 4, damp::Holds::point>>);
        CHECK(!detail::point_has_states<Plain, SmithPredictorResult<double, 4, damp::Holds::point>>); // #530
        CHECK(!detail::point_has_states<Plain, PIDResult<double, damp::Holds::point>>);
        CHECK(!detail::point_has_states<LinearizationResult<1, 1, 1, double>, PIDResult<double, damp::Holds::point>>); // about no point
        CHECK(detail::point_has_states<Plain, SmithPredictorResult<double, 4>>);
        CHECK(detail::point_has_states<Plain, PIDResult<double>>);
        CHECK(detail::law_has_point<Lqr>);
        CHECK(detail::point_has_states<damp::StateSpace<2, 1, 1>, Lqr>); // its own point holds the states
    }

    TEST_CASE("a sampled design's sample time is a number, right after its spec or its plant") {
        CHECK(detail::gives_sample_time<double>);
        CHECK(detail::gives_sample_time<float, Limits>);
        CHECK(detail::gives_sample_time<int>); // `pid(gains, 1)`: the call that takes Ts converts it
        CHECK(!detail::gives_sample_time<>);
        CHECK(!detail::gives_sample_time<Limits>);
        CHECK(!detail::gives_sample_time<Limits, double>);
        CHECK(!detail::gives_sample_time<detail::Unspelled>);

        CHECK(detail::pid_needs_ts<FOPDT<double>>);
        CHECK(detail::pid_needs_ts<Ultimate<float>>);
        CHECK(detail::pid_needs_ts<damp::array<damp::FRFPoint<float>, 3>>);
        CHECK(detail::pid_needs_ts<damp::TransferFunction<1, 2>>);
        CHECK(detail::pid_needs_ts<Parallel<double>>);
        CHECK(detail::pid_needs_ts<Standard<double>>);
        CHECK(!detail::pid_needs_ts<damp::StateSpace<2, 1, 1>>); // a discrete one gives its own
        CHECK(!detail::pid_needs_ts<double>);
    }

    TEST_CASE("an MPC's horizons and an MHE's window are given, 1 <= NC <= NP and NH >= 1") {
        CHECK(detail::mpc_horizons<10, 5>);
        CHECK(detail::mpc_horizons<1, 1>);
        CHECK(!detail::mpc_horizons<10, 0>);
        CHECK(!detail::mpc_horizons<0, 0>);
        CHECK(!detail::mpc_horizons<5, 6>);
        CHECK(detail::mhe_horizon<1>);
        CHECK(!detail::mhe_horizon<0>);
    }

    TEST_CASE("an MHE's InitialCovariance has one row per state of its model, its delay and disturbance states included") {
        constexpr damp::MHEShape kPlain{.nx = 2, .nu = 1, .ny = 1, .nh = 4};
        constexpr damp::MHEShape kDelayed{.nx = 2, .nu = 1, .ny = 1, .nh = 4, .nd = 1, .nid = 1};
        CHECK(detail::mhe_covariance_fits<kPlain, InitialCovariance<2>>);
        CHECK(!detail::mhe_covariance_fits<kPlain, InitialCovariance<1>>);
        CHECK(detail::mhe_covariance_fits<kDelayed, InitialCovariance<4>>);
        CHECK(!detail::mhe_covariance_fits<kDelayed, InitialCovariance<2>>);
    }

    TEST_CASE("a nonlinear filter's process noise is NX x NX in the model's scalar") {
        CHECK(damp::detail::process_noise_fits<Matrix<2, 2>, 2, double>);
        CHECK(damp::detail::process_noise_fits<double, 1, double>); // one state: a number
        CHECK(!damp::detail::process_noise_fits<Matrix<3, 3>, 2, double>);
        CHECK(!damp::detail::process_noise_fits<Matrix<2, 2>, 2, float>);
        CHECK(!damp::detail::process_noise_fits<double, 2, double>);
    }

    TEST_CASE("a filter built from its model takes options after its noise, and a start of the model's size") {
        using damp::detail::filter_options_named;
        using damp::detail::filter_start_fits;
        CHECK(filter_options_named<>);
        CHECK(filter_options_named<InitialEstimate<2>, InitialCovariance<2>, SigmaPoints<float>>);
        CHECK(!filter_options_named<damp::ColVec<2>>); // a start in its bare types
        CHECK(!filter_options_named<InitialEstimate<2>, damp::Matrix<2, 2>>);
        CHECK(!filter_options_named<double>);

        CHECK(filter_start_fits<2>);
        CHECK(filter_start_fits<2, SigmaPoints<double>>);
        CHECK(filter_start_fits<2, InitialCovariance<2, float>, InitialEstimate<2>>);
        CHECK(filter_start_fits<2, InitialEstimate<2, float, damp::ColVec<2, float>>>);
        CHECK(!filter_start_fits<2, InitialEstimate<1>>);
        CHECK(!filter_start_fits<2, InitialEstimate<2>, InitialCovariance<3>>);
    }

    TEST_CASE("a tool's path and an online axis take their limits as numbers, and need each") {
        using V = VelocityLimit<double>;
        using A = AccelerationLimit<float>;
        using D = DecelerationLimit<int>;
        using J = JerkLimit<double>;
        using V2 = VelocityLimit<damp::ColVec<2>>;
        CHECK(detail::jerk_limited<V, A, J>);
        CHECK(detail::jerk_limited<JointLimits<2>, J, D, A, V>);
        CHECK(!detail::jerk_limited<A, J, D>);
        CHECK(!detail::jerk_limited<V, J, D>); // a DecelerationLimit is not the AccelerationLimit too
        CHECK(!detail::jerk_limited<V, A>);
        CHECK(!detail::jerk_limited<>);

        CHECK(detail::number_limits<V, A, D, J, JointLimits<2>, PathSpeeds<>>); // the others are not the tool's
        CHECK(detail::number_limits<>);
        CHECK(!detail::number_limits<V2, A, J>);
        CHECK(!detail::number_limits<V, A, JerkLimit<damp::ColVec<1>>>);

        CHECK(detail::joints_limited<PathSpeeds<>, JointLimits<1>>);
        CHECK(!detail::joints_limited<V, A, J>);
        CHECK(!detail::joints_limited<>);
    }

    TEST_CASE("design::trajectory names the first thing that is wrong with a set of options its list takes together") {
        using enum detail::MoveFault;
        using detail::MoveCall;
        using P = StartBoundary<double>;
        using PV = StartBoundary<double, double>;
        using PVA = StartBoundary<double, double, double>;
        using Ref = StartBoundary<damp::TrajectoryState<float>>;
        using E = EndBoundary<double>;
        using EV = EndBoundary<double, Zero>;
        using EVA = EndBoundary<double, Zero, Zero>;
        using Two = damp::ColVec<2>;
        using V = VelocityLimit<double>;
        using A = AccelerationLimit<double>;
        using J = JerkLimit<double>;
        using S = SnapLimit<double>;
        using V2 = VelocityLimit<Two>;
        using A2 = AccelerationLimit<Two>;

        CHECK(MoveCall<P, E, V, A>::fault == none);
        CHECK(MoveCall<PVA, E, J, A, V>::fault == none);
        CHECK(MoveCall<PV, E, V, A, J, S>::fault == none);
        CHECK(MoveCall<Ref, E, V, A>::fault == none); // a state gives what the move holds
        CHECK(MoveCall<Ref, E, V, A, J, S>::fault == none);

        CHECK(detail::ends_first<P, E, V, A>);
        CHECK(!detail::ends_first<>);
        CHECK(!detail::ends_first<P>);
        CHECK(!detail::ends_first<P, V, A>);
        CHECK(!detail::ends_first<E, P, V, A>);
        CHECK(!detail::ends_first<P, V, E, A>);
        CHECK(MoveCall<StartBoundary<Two>, E, V, A>::fault == axes);
        CHECK(MoveCall<P, EndBoundary<Two>, V, A>::fault == axes);
        CHECK(MoveCall<StartBoundary<Two, damp::ColVec<3>>, EndBoundary<Two>, V, A>::fault == axes);
        CHECK(MoveCall<StartBoundary<Zero>, E, V, A>::fault == axes);
        CHECK(MoveCall<StartBoundary<const char*>, E, V, A>::fault == axes);
        CHECK(MoveCall<StartBoundary<damp::TrajectoryState<float>, double>, E, V, A>::fault == axes); // a state is alone
        CHECK(MoveCall<PV, EV, Waypoints<1, Two>, Times<2>>::fault == axes);

        CHECK(MoveCall<P, E>::fault == no_timing);

        CHECK(MoveCall<StartBoundary<Two>, EndBoundary<Two>, V2, A2>::fault == none);
        CHECK(MoveCall<StartBoundary<Two>, EndBoundary<Two>, V, A>::fault == none);
        CHECK(MoveCall<StartBoundary<Two>, EndBoundary<Two>, V, A2>::fault == limit_shapes);
        CHECK(MoveCall<P, E, V2, A2>::fault == limit_shapes); // one axis
        CHECK(MoveCall<StartBoundary<Two>, EndBoundary<Two>, VelocityLimit<damp::ColVec<3>>, AccelerationLimit<damp::ColVec<3>>>::fault == limit_shapes);

        CHECK(MoveCall<PVA, E, V, A>::fault == end_past_limits);
        CHECK(MoveCall<PVA, E, V, A, J, S>::fault == end_past_limits);
        CHECK(MoveCall<P, EndBoundary<double, double, double, double>, V, A, J>::fault == end_past_limits);

        CHECK(MoveCall<P, E, Times<1>>::fault == none);
        CHECK(MoveCall<PV, E, Times<1>>::fault == uneven_ends);
        CHECK(MoveCall<Ref, EVA, Times<1>>::fault == none);
        CHECK(MoveCall<Ref, EndBoundary<double, double, double, double, double>, Times<1>>::fault == order); // past what a state has
        CHECK(MoveCall<PV, EV, Times<2>>::fault == times_count);
        CHECK(MoveCall<PV, EV, Waypoints<3, double>, Times<4>>::fault == none);
        CHECK(MoveCall<P, E, Waypoints<3, double>, Times<4>>::fault == order);
        CHECK(MoveCall<PV, EV, Waypoints<3, double>, Times<5>>::fault == times_count); // with the start's
        CHECK(MoveCall<PV, EV, Waypoints<3, double>, Times<1>>::fault == times_count);
    }
}

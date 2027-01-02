// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_option_table.cpp
 * @brief Which design takes which option (#101), pinned at compile time
 *
 * Each design lists the kinds of option it takes in one place, `using fn_options =
 * option_set<…>;` in its header's design::detail, and checks its call against that list, whose
 * refusal names the kinds listed. This table pins every list: a new option a design takes, or a
 * new design, changes a line here, as it changes the option matrices of docs/design_calls.md,
 * which tools/option_table.py prints from the same lists (make checks they agree).
 *
 * A kind a design refuses with a message of its own (pid's rule, pid's and pr's IntegralAction, the LQ
 * weights, an MPC's Handover, an ESC's ActuatorRateLimits, a filter's gain spec among the options) is
 * not on its list.
 *
 * Kinds that exclude each other are a group on the list, `one_of<kind::A, kind::B>`: the design
 * takes each, and a call one of them at most. The groups are pinned here too, and the matrices
 * mark their rows. A kind that needs others is listed with them, `needs<kind::A, kind::B>`: the
 * needs are pinned as well, and the calls they refuse.
 *
 * The spec after the plant (and Ts) is pinned the same way (#343): each design's `using fn_spec =
 * spec_set<…>;`, whose refusal is the slot's message, and a spec in another scalar than the
 * plant's, converted as an option is.
 */

#include <type_traits>

#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/control_allocation.hpp"
#include "damp/controllers/nmpc.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/close_loop.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/trim.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/parameter_estimation.hpp"
#include "damp/identification/parameter_estimator.hpp"
#include "damp/identification/relay_autotune.hpp"
#include "damp/identification/rls.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/sampled_options.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/jerk_limited_axis.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_design.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp::design;

namespace {

/** @brief The design whose list is @p Set takes exactly the kinds @p Kinds, in any order. */
template<typename Set, typename... Kinds>
inline constexpr bool takes_exactly = Set::size == sizeof...(Kinds) && (Set::template takes<Kinds> && ...);

/** @brief The design whose list is @p Set takes the entry @p Entry of another list: its kind. */
template<typename Set, typename Entry>
inline constexpr bool takes_entry = Set::template takes<Entry>;

/** @brief A kind that needs others: the kind. What it needs is the design's own (needs_exactly). */
template<typename Set, typename Kind, typename... Needed>
inline constexpr bool takes_entry<Set, detail::needs<Kind, Needed...>> = Set::template takes<Kind>;

/** @brief A group's kinds, each, in one group of @p Set too. */
template<typename Set, typename First, typename... Rest>
inline constexpr bool takes_entry<Set, detail::one_of<First, Rest...>> = Set::template takes<First> && (Set::template excludes<First, Rest> && ...);

/** @brief The design whose list is @p Set takes every kind the list @p Of takes, its groups as groups. */
template<typename Set, typename Of>
inline constexpr bool takes_all = false;

/** @brief Of is an option_set. */
template<typename Set, typename... Kinds>
inline constexpr bool takes_all<Set, detail::option_set<Kinds...>> = (takes_entry<Set, Kinds> && ...);

/** @brief The kinds @p A and @p B, where the list @p Target excludes them and the list @p Law takes both, are excluded by @p Law too. */
template<typename Law, typename Target, typename A, typename... Bs>
inline constexpr bool excluded_alike = ((!Target::template excludes<A, Bs> || !Law::template takes<A> || !Law::template takes<Bs> || Law::template excludes<A, Bs>) && ...);

/** @brief Every two kinds of the entry @p Entry of the list @p Target that @p Law takes are excluded by @p Law too: a kind alone excludes none. */
template<typename Law, typename Target, typename Entry>
inline constexpr bool group_within = true;

/** @brief Entry is a group. */
template<typename Law, typename Target, typename... Kinds>
inline constexpr bool group_within<Law, Target, detail::one_of<Kinds...>> = (excluded_alike<Law, Target, Kinds, Kinds...> && ...);

/** @brief The list @p Target excludes no two kinds the list @p Law takes together: a call's pack that @p Law takes, @p Target takes. */
template<typename Law, typename Target>
inline constexpr bool groups_within = false;

/** @brief Target is an option_set. */
template<typename Law, typename... Entries>
inline constexpr bool groups_within<Law, detail::option_set<Entries...>> = (group_within<Law, detail::option_set<Entries...>, Entries> && ...);

/** @brief In the design whose list is @p Set, the kinds @p Kinds exclude each other, every pair: one group. */
template<typename Set, typename First, typename... Rest>
inline constexpr bool one_group = (Set::template excludes<First, Rest> && ...) && one_group<Set, Rest...>;

/** @brief One kind is a group with itself. */
template<typename Set, typename Last>
inline constexpr bool one_group<Set, Last> = Set::template takes<Last>;

/** @brief How many kinds with what they need, detail::needs<kind::A, kind::B, …>, the entry @p Entry holds: itself, or a group's. */
template<typename Entry>
inline constexpr size_t need_count = 0;
template<typename... Kinds>
inline constexpr size_t need_count<detail::needs<Kinds...>> = 1;
template<typename... Entries>
inline constexpr size_t need_count<detail::one_of<Entries...>> = (need_count<Entries> + ...);

/** @brief The entry @p Entry is @p Need, or a group that holds it. */
template<typename Need, typename Entry>
inline constexpr bool holds_need = std::is_same_v<Need, Entry>;
template<typename Need, typename... Entries>
inline constexpr bool holds_need<Need, detail::one_of<Entries...>> = (std::is_same_v<Need, Entries> || ...);

/** @brief @p Need is one of @p Entries, or in a group of theirs. */
template<typename Need, typename... Entries>
inline constexpr bool among = (holds_need<Need, Entries> || ...);

/** @brief The list @p Set, an option_set, has exactly the entries @p Needs among those that say what a kind needs. */
template<typename Set, typename... Needs>
inline constexpr bool needs_exactly = false;
template<typename... Entries, typename... Needs>
inline constexpr bool needs_exactly<detail::option_set<Entries...>, Needs...> = (size_t{0} + ... + need_count<Entries>) == sizeof...(Needs) && (among<Needs, Entries...> && ...);

/** @brief r is held by a target, with integrators, an estimated d, or each on its own outputs. */
template<typename Set>
inline constexpr bool shares_r = Set::template takes<kind::IntegralAction> && Set::template takes<kind::Disturbance> && !Set::template excludes<kind::IntegralAction, kind::Disturbance> && !Set::template excludes<kind::TrackedOutputs, kind::IntegralAction> && !Set::template excludes<kind::TrackedOutputs, kind::Disturbance>;

/** @brief One filter spec. */
template<typename Set>
inline constexpr bool one_filter = one_group<Set, kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>;

} // namespace

// ---------------------------------------------------------------------------------------------
// SISO laws
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::pid_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup, kind::InputDelay, kind::MeasurementFilter, kind::OperatingPoint, kind::Handover, kind::Require>);
static_assert(takes_exactly<detail::pr_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::AntiWindup, kind::Harmonics, kind::Handover, kind::OperatingPoint>);
static_assert(takes_exactly<detail::lead_lag_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::Handover, kind::InputDelay, kind::MeasurementFilter, kind::OperatingPoint, kind::Require>); // lead, lag, lead_lag: an InputDelay on a continuous plant, a MeasurementFilter and a Require on a plant
static_assert(takes_exactly<detail::repetitive_options, kind::RobustnessFilter>);                                                                                                                       // repetitive: its robustness filter; an add-on, clamped with its law
static_assert(takes_exactly<detail::smc_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::OperatingPoint>);
static_assert(takes_exactly<detail::stsmc_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::OperatingPoint>);
static_assert(takes_exactly<detail::series_options, kind::ActuatorLimits, kind::ActuatorRateLimits>);
static_assert(takes_exactly<detail::augment_options, kind::ActuatorLimits, kind::ActuatorRateLimits>);
static_assert(takes_exactly<detail::cascade_options, kind::DrivenReferences, kind::InnerTicks, kind::Separation>); // the first two with the inner law's own design, the last with its closed loop
static_assert(takes_exactly<detail::feedforward_options, kind::ActuatorLimits, kind::ActuatorRateLimits>);
static_assert(takes_exactly<detail::actuator_map_options, kind::ActuatorCurve, kind::DeadZone, kind::ActuatorLimits, kind::ActuatorRateLimits>);
static_assert(takes_exactly<
              detail::adrc_options,
              kind::InputDelay,
              kind::OutputDelay,
              kind::MeasuredDisturbance,
              kind::ActuatorLimits,
              kind::ActuatorRateLimits,
              kind::DisturbanceLimits,
              kind::Handover,
              kind::InitialEstimate,
              kind::OperatingPoint,
              kind::Require>);                                                                                                                                                                                                                                                      // design::state_feedback's on its chain, but the filter, the disturbance model, and the target, which it sets itself; a Require on the form with a plant alone, checked on the plant
static_assert(takes_exactly<detail::esc_options, kind::ActuatorLimits, kind::OptimumLimits>);                                                                                                                                                                                       // esc, esc_mppt: an ActuatorRateLimits is refused with its own message (the dither)
static_assert(takes_exactly<detail::smith_predictor_options, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::IntegralLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup, kind::MeasurementFilter, kind::OperatingPoint, kind::Handover, kind::Require>); // its primary's design::pid's, the InputDelay positional; a MeasurementFilter and a Require its own

// ---------------------------------------------------------------------------------------------
// LQ and MPC
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<
              detail::state_feedback_options,
              kind::InputDelay,
              kind::OutputDelay,
              kind::IntegralAction,
              kind::TrackedOutputs,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::KalmanNoise,
              kind::ObserverPoles,
              kind::ObserverGain,
              kind::ActuatorLimits,
              kind::ActuatorRateLimits,
              kind::IntegralLimits,
              kind::AntiWindup,
              kind::SetpointWeights,
              kind::DisturbanceLimits,
              kind::StateLimits,
              kind::Handover,
              kind::OperatingPoint,
              kind::InitialEstimate,
              kind::InnovationGate,
              kind::Require>);
// steady_state_target is the designs' detail, not a design: its list is named apart (no matrix in
// docs/design_calls.md), and a law's pack fits it.
static_assert(takes_exactly<
              detail::steady_state_target_kinds,
              kind::InputDelay,
              kind::OutputDelay,
              kind::IntegralAction, // an LQI's target holds its integrated outputs at 0 under a measured d
              kind::TrackedOutputs,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::KalmanNoise, // from here on, ignored: the law's pack fits its target
              kind::ObserverPoles,
              kind::ObserverGain,
              kind::ActuatorLimits,
              kind::ActuatorRateLimits,
              kind::IntegralLimits,
              kind::AntiWindup,
              kind::SetpointWeights,
              kind::DisturbanceLimits,
              kind::Handover,
              kind::OutputLimits,
              kind::StateLimits,
              kind::CoupledLimits,
              kind::Terminal,
              kind::SlackWeight,
              kind::QPIterations,
              kind::IntegerInputs,
              kind::HoldSteps,
              kind::DisturbancePreview,
              kind::OperatingPoint, // the point the model was linearized about: r in y's units
              kind::InitialEstimate,
              kind::InnovationGate,
              kind::Require>);
static_assert(takes_all<detail::steady_state_target_kinds, detail::state_feedback_options>); // the target takes a law's kinds and refuses what the law refuses
static_assert(takes_all<detail::steady_state_target_kinds, detail::mpc_options>);
static_assert(groups_within<detail::state_feedback_options, detail::steady_state_target_kinds>); // and refuses nothing more: a law's pack fits its target
static_assert(groups_within<detail::mpc_options, detail::steady_state_target_kinds>);
static_assert(shares_r<detail::state_feedback_options> && one_filter<detail::state_feedback_options>);
static_assert(shares_r<detail::steady_state_target_kinds> && one_filter<detail::steady_state_target_kinds>);
static_assert(!detail::mpc_options::excludes<kind::TrackedOutputs, kind::Disturbance> && one_filter<detail::mpc_options>); // no IntegralAction: an MPC tracks r through its target, a disturbance model beside it
static_assert(!detail::state_feedback_options::excludes<kind::IntegralAction, kind::KalmanNoise> && !detail::state_feedback_options::excludes<kind::ActuatorLimits, kind::ActuatorRateLimits>);
static_assert(!detail::state_feedback_options::excludes<kind::Disturbance, kind::MeasuredDisturbance>); // a measured d beside an estimated one
static_assert(takes_exactly<
              detail::mpc_options,
              kind::ActuatorLimits,
              kind::ActuatorRateLimits,
              kind::KalmanNoise,
              kind::ObserverPoles,
              kind::ObserverGain,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::TrackedOutputs,
              kind::OutputLimits,
              kind::StateLimits,
              kind::CoupledLimits,
              kind::DisturbanceLimits,
              kind::Terminal,
              kind::SlackWeight,
              kind::QPIterations,
              kind::IntegerInputs,
              kind::HoldSteps,
              kind::DisturbancePreview,
              kind::InputDelay,
              kind::OutputDelay,
              kind::OperatingPoint,
              kind::InitialEstimate,
              kind::InnovationGate,
              kind::Require>);

// ---------------------------------------------------------------------------------------------
// Schedules
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::schedule_options, kind::SwitchHysteresis>); // on a table whose law switches designs, an MPC's (schedule_switches)

// ---------------------------------------------------------------------------------------------
// Closed inner loops
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<
              detail::close_loop_options,
              kind::DrivenReferences,
              kind::InnerOutputs,
              kind::OuterOutputs,
              kind::InnerTicks,
              kind::InputDelay,
              kind::OutputDelay>);
static_assert(takes_exactly<detail::loop_margins_options, kind::InputDelay, kind::OutputDelay, kind::MeasurementFilter>); // the delays the law's design took, and its filter on the reading

// ---------------------------------------------------------------------------------------------
// Model inverses
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::state_feedforward_options, kind::InputDelay, kind::OperatingPoint>);
static_assert(takes_exactly<detail::output_inverse_options, kind::TrackedOutputs, kind::InputDelay, kind::OperatingPoint>); // the controlled outputs, the delayed plant and its point

static_assert(takes_exactly<detail::nmpc_options, kind::OperatingPoint, kind::ActuatorLimits, kind::ActuatorRateLimits, kind::StateLimits, kind::QPIterations, kind::RestTolerance>); // the point is not optional

static_assert(takes_exactly<detail::control_allocation_options, kind::ActuatorLimits, kind::AllocationCost, kind::QPIterations>); // the limits are not optional

// ---------------------------------------------------------------------------------------------
// Estimators
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::observer_options, kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::OperatingPoint, kind::DisturbanceLimits, kind::InitialEstimate, kind::InitialCovariance>);
static_assert(!detail::observer_options::excludes<kind::Disturbance, kind::MeasuredDisturbance>);                  // a group is a design's: the disturbance model alone here
static_assert(std::is_same_v<detail::kalman_options, detail::observer_options>);                                   // design::observer with a KalmanNoise
static_assert(takes_exactly<damp::detail::kalman_filter_options, kind::InitialEstimate, kind::InitialCovariance>); // the filters built from a model: where they start
static_assert(std::is_same_v<damp::detail::extended_kalman_filter_options, damp::detail::kalman_filter_options>);
static_assert(takes_exactly<damp::detail::unscented_kalman_filter_options, kind::InitialEstimate, kind::InitialCovariance, kind::SigmaPoints>);
static_assert(takes_exactly<damp::detail::error_state_kalman_filter_options, kind::InitialCovariance>); // its error state starts from 0
static_assert(takes_exactly<damp::detail::fixed_gain_observer_options, kind::InitialEstimate>);         // it holds no covariance
static_assert(takes_exactly<
              detail::mhe_options,
              kind::StateLimits,
              kind::DisturbanceLimits,
              kind::QPIterations,
              kind::InputDelay,
              kind::OutputDelay,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::ArrivalCost,
              kind::InnovationGate,
              kind::OperatingPoint,
              kind::InitialEstimate,
              kind::InitialCovariance>);
static_assert(takes_exactly<detail::eso_options>);
static_assert(takes_exactly<detail::innovation_dob_options, kind::DisturbanceLimits, kind::InnovationDeadband>);
static_assert(takes_exactly<detail::dob_options, kind::DisturbanceLimits>);
static_assert(takes_exactly<detail::encoder_tracker_options, kind::InitialEstimate, kind::InterpolatePosition>);
static_assert(takes_exactly<detail::relay_test_options, kind::ActuatorLimits, kind::OperatingPoint, kind::LimitCycle, kind::Timeout>);
static_assert(takes_exactly<detail::pll_options, kind::FrequencyLimits, kind::PLLInput>); // the band it tracks in, and SinglePhase, ThreePhase or PositiveSequence
static_assert(takes_exactly<detail::sogi_fll_options, kind::FrequencyLimits>);            // the band it tracks in
static_assert(takes_exactly<detail::exact_differentiator_options>);
static_assert(takes_exactly<detail::complementary_options, kind::ComplementaryEstimate, kind::ReferenceFrame>);
static_assert(takes_exactly<detail::madgwick_options, kind::ReferenceFrame>);
static_assert(takes_exactly<detail::mahony_options, kind::ReferenceFrame>);
static_assert(takes_exactly<detail::rls_options, kind::ParameterLimits, kind::InitialEstimate>);
static_assert(std::is_same_v<detail::first_order_plant_estimator_options, detail::rls_options>); // design::rls on θ = (a, b)
static_assert(takes_exactly<
              detail::parameter_estimator_options, kind::ParameterWalk, kind::ParameterLimits, kind::Disturbance, kind::DisturbanceLimits,
              kind::InitialEstimate, kind::InitialCovariance>);
static_assert(takes_exactly<detail::parameter_drift_monitor_options>);
static_assert(takes_exactly<detail::serial_arm_pose_options, kind::LinkAttitude, kind::LinkLevels, kind::IMUMounts>);
static_assert(takes_exactly<
              detail::trajectory_options, kind::Waypoints, kind::CornerRadius, kind::Times, kind::VelocityLimit, kind::AccelerationLimit, kind::DecelerationLimit,
              kind::JerkLimit, kind::SnapLimit>);
static_assert(takes_exactly<detail::cartesian_move_options, kind::VelocityLimit, kind::AccelerationLimit, kind::DecelerationLimit, kind::JerkLimit, kind::JointLimits>);
static_assert(takes_exactly<detail::topp_options, kind::JointLimits, kind::PathSpeeds>);
static_assert(takes_exactly<damp::detail::jerk_limited_axis_options, kind::VelocityLimit, kind::AccelerationLimit, kind::DecelerationLimit, kind::JerkLimit>);

// ---------------------------------------------------------------------------------------------
// Nonlinear models
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::linearize_options, kind::OperatingPoint, kind::JacobianStep, kind::RestTolerance>);
static_assert(takes_exactly<
              detail::trim_options,
              kind::OperatingPoint,
              kind::FixedStates,
              kind::FixedInputs,
              kind::TrackedOutputs,
              kind::StateDerivative,
              kind::JacobianStep,
              kind::RestTolerance>);

// ---------------------------------------------------------------------------------------------
// Sampled simulations
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::simulate_sampled_options, kind::InputDelay, kind::TickJitter, kind::LogStride, kind::OperatingPoint>); // and the multirate simulations

// ---------------------------------------------------------------------------------------------
// What an option needs beside it, needs<kind::A, kind::B, …>: the relations of each design's list,
// and the calls each refuses (met). A rule on a field or on the plant is a check of its own.
// ---------------------------------------------------------------------------------------------

static_assert(needs_exactly<
              detail::state_feedback_options,
              detail::needs<kind::Disturbance, detail::one_filter>,
              detail::needs<kind::OutputDelay, detail::one_filter>,
              detail::needs<kind::InitialEstimate, detail::one_filter>,
              detail::needs<kind::InnovationGate, kind::KalmanNoise>,
              detail::needs<kind::DisturbanceLimits, kind::Disturbance>,
              detail::needs<kind::IntegralLimits, kind::IntegralAction>,
              detail::needs<kind::AntiWindup, kind::IntegralAction>,
              detail::needs<kind::SetpointWeights, kind::IntegralAction>>);
static_assert(needs_exactly<
              detail::mpc_options,
              detail::needs<kind::Disturbance, detail::one_filter>,
              detail::needs<kind::OutputDelay, detail::one_filter>,
              detail::needs<kind::InitialEstimate, detail::one_filter>,
              detail::needs<kind::InnovationGate, kind::KalmanNoise>,
              detail::needs<kind::DisturbanceLimits, kind::Disturbance>,
              detail::needs<kind::DisturbancePreview, kind::MeasuredDisturbance>>);
static_assert(needs_exactly<detail::observer_options, detail::needs<kind::DisturbanceLimits, kind::Disturbance>>); // a filter itself: its late reading and its start need nothing
static_assert(needs_exactly<
              detail::mhe_options,
              detail::needs<kind::DisturbanceLimits, kind::Disturbance>,
              detail::needs<kind::InitialCovariance, kind::ArrivalCost>, // its arrival's covariance, which the steady-state one does not propagate
              detail::needs<kind::InnovationGate, kind::ArrivalCost>>);  // the same covariance, which grows past the steady-state one while readings are missing
static_assert(needs_exactly<
              detail::trajectory_options,
              detail::needs<kind::CornerRadius, kind::Waypoints, kind::VelocityLimit, kind::AccelerationLimit>, // a spline has no corners
              detail::needs<kind::VelocityLimit, kind::AccelerationLimit>,
              detail::needs<kind::AccelerationLimit, kind::VelocityLimit>,
              detail::needs<kind::DecelerationLimit, kind::VelocityLimit, kind::AccelerationLimit>,
              detail::needs<kind::JerkLimit, kind::VelocityLimit, kind::AccelerationLimit>,
              detail::needs<kind::SnapLimit, kind::JerkLimit>>);
static_assert(needs_exactly<detail::adrc_options> && needs_exactly<detail::dob_options>); // a DisturbanceLimits on an observer that always estimates one
static_assert(needs_exactly<detail::steady_state_target_kinds>);                          // a law's pack fits its target, whose list says nothing of what the law needs

namespace {

using Noise = KalmanNoise<2, 1>;
using Late = OutputDelay<1>;
using Load = decltype(InputDisturbance{});
using LoadLimits = DisturbanceLimits<1>;

// a kind that needs a kind and one of a group, one that is needed in turn, and one alone
using Needy = detail::option_set<
    kind::ActuatorLimits, detail::one_filter, detail::needs<kind::OutputDelay, kind::Handover, detail::one_filter>, detail::needs<kind::Handover, kind::OutputDelay>>;

} // namespace

static_assert(Needy::size == 6 && Needy::takes<kind::OutputDelay> && Needy::takes<kind::Handover>); // a need lists its kind, and not again what it needs
static_assert(Needy::known<Late, Handover> && !Needy::unique<Late, Late>);
static_assert(Needy::met<> && Needy::met<ActuatorLimits<1>> && Needy::met<Noise>); // the need of an option that is not given
static_assert(!Needy::met<Late> && !Needy::met<Late, Handover> && !Needy::met<Late, Noise> && !Needy::met<Handover, Noise>);
static_assert(Needy::met<Late, Handover, Noise> && Needy::met<ObserverPoles<2>, Handover, ActuatorLimits<1>, Late>); // any one of a group, in any order

static_assert(!detail::state_feedback_options::met<Load> && !detail::state_feedback_options::met<Late> && !detail::state_feedback_options::met<InitialEstimate<2>>);
static_assert(detail::state_feedback_options::met<Load, Late, InitialEstimate<2>, ObserverGain<2, 1>>);
static_assert(!detail::state_feedback_options::met<LoadLimits, Noise> && detail::state_feedback_options::met<LoadLimits, Load, Noise>);
static_assert(!detail::mpc_options::met<Load> && !detail::mpc_options::met<Late> && detail::mpc_options::met<Late, Load, LoadLimits, Noise>);
static_assert(!detail::kalman_options::met<LoadLimits> && detail::kalman_options::met<LoadLimits, Load> && detail::kalman_options::met<Late>);
static_assert(!detail::kalman_options::met<LoadLimits, detail::Absent>); // a disturbance model passed on as left out is none
static_assert(!detail::mhe_options::met<LoadLimits> && detail::mhe_options::met<LoadLimits, Load>);
static_assert(!detail::mhe_options::met<InnovationGate<double>> && detail::mhe_options::met<InnovationGate<double>, RecursiveArrival>);
static_assert(!detail::mhe_options::met<InitialCovariance<2>> && detail::mhe_options::met<InitialCovariance<2>, RecursiveArrival>);
static_assert(detail::kalman_options::met<InitialCovariance<2>>); // a recursive filter itself
static_assert(detail::trajectory_options::excludes<kind::Times, kind::VelocityLimit> && !detail::trajectory_options::excludes<kind::VelocityLimit, kind::AccelerationLimit>);
static_assert(!detail::trajectory_options::apart<VelocityLimit<>, Times<1>> && !detail::trajectory_options::apart<VelocityLimit<>, AccelerationLimit<>, Times<1>>);
static_assert(detail::trajectory_options::apart<AccelerationLimit<>, Times<1>> && !detail::trajectory_options::met<AccelerationLimit<>, Times<1>>); // every limit needs the VelocityLimit, so none goes with Times
static_assert(!detail::trajectory_options::unique<VelocityLimit<>, VelocityLimit<>> && !detail::trajectory_options::unique<Times<1>, Times<2>>);
static_assert(!detail::trajectory_options::met<VelocityLimit<>> && !detail::trajectory_options::met<AccelerationLimit<>, JerkLimit<>>);
static_assert(detail::trajectory_options::met<VelocityLimit<>, AccelerationLimit<>, DecelerationLimit<>>);
static_assert(!detail::trajectory_options::met<VelocityLimit<>, AccelerationLimit<>, SnapLimit<>> && detail::trajectory_options::met<VelocityLimit<>, AccelerationLimit<>, JerkLimit<>, SnapLimit<>>);
static_assert(detail::trajectory_options::met<Waypoints<1, double>, VelocityLimit<>, AccelerationLimit<>, CornerRadius<>> && detail::trajectory_options::met<Waypoints<1, double>, Times<2>>);
static_assert(!detail::trajectory_options::met<Waypoints<1, double>, Times<2>, CornerRadius<>> && !detail::trajectory_options::met<VelocityLimit<>, AccelerationLimit<>, CornerRadius<>>);

// ---------------------------------------------------------------------------------------------
// The refusal names the first option of no listed kind, and the kinds listed
// ---------------------------------------------------------------------------------------------

static_assert(detail::option_of_kinds<ActuatorLimits<1>, kind::ActuatorLimits, kind::Harmonics>);
static_assert(!detail::option_of_kinds<DerivativeFilter<double>, kind::ActuatorLimits, kind::Harmonics>);
static_assert(!detail::option_of_kinds<ActuatorLimits<1>>);                                                                              // a design that takes none
static_assert(detail::option_of_kinds<KalmanNoise<2, 1>, kind::ActuatorLimits, detail::one_of<kind::KalmanNoise, kind::ObserverPoles>>); // a group's kinds are listed
static_assert(std::is_same_v<detail::unlisted_t<detail::pr_options, ActuatorLimits<1>, AntiWindup<double>, DerivativeFilter<double>>, DerivativeFilter<double>>);
static_assert(std::is_same_v<detail::unlisted_t<detail::pr_options, ActuatorLimits<1>, Harmonics<2>>, void>);

// ---------------------------------------------------------------------------------------------
// The spec's slot, after the plant (and Ts): its kinds, spec_set<kind::...>, whose refusal names
// them; every spec of a listed kind taken, and bare braces (Unspelled), another slot's spec and an
// option refused. The spec is never an option.
// ---------------------------------------------------------------------------------------------

static_assert(std::is_same_v<detail::state_feedback_spec, detail::spec_set<kind::GainSpec, kind::BrysonWeights>>); // LQRCost, Poles, Gain, or BrysonWeights
static_assert(std::is_same_v<detail::observer_spec, detail::spec_set<kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>>);
static_assert(std::is_same_v<detail::kalman_spec, detail::spec_set<kind::KalmanNoise>>); // design::kalman and design::mhe
static_assert(std::is_same_v<detail::parameter_estimator_spec, detail::kalman_spec>);
static_assert(std::is_same_v<detail::mpc_spec, detail::spec_set<kind::MPCCost, kind::BrysonWeights>>);
static_assert(std::is_same_v<detail::explicit_mpc_spec, detail::spec_set<kind::ExplicitRange>>); // after the MPC design
static_assert(detail::explicit_mpc_spec::takes<ExplicitRange<2, 1>> && !detail::explicit_mpc_spec::takes<detail::Unspelled> && !detail::explicit_mpc_spec::takes<MPCCost<>>);
static_assert(std::is_same_v<detail::dob_spec, detail::spec_set<kind::DOBSpec>>);
static_assert(std::is_same_v<detail::lead_spec, detail::spec_set<kind::LeadSpec>> && std::is_same_v<detail::lag_spec, detail::spec_set<kind::LagSpec>> && std::is_same_v<detail::lead_lag_spec, detail::spec_set<kind::LeadLagSpec>>);
static_assert(detail::lead_spec::takes<LeadSpec<>> && detail::lag_spec::takes<LagSpec<>> && detail::lead_lag_spec::takes<LeadLagSpec<>>);
static_assert(!detail::lead_spec::takes<LagSpec<>> && !detail::lag_spec::takes<LeadLagSpec<>> && !detail::lead_lag_spec::takes<LeadSpec<>> && !detail::lead_spec::takes<detail::Unspelled>);
static_assert(!detail::lead_lag_options::takes<kind::LeadSpec> && !detail::lead_lag_options::takes<kind::LagSpec> && !detail::lead_lag_options::takes<kind::LeadLagSpec>);
static_assert(std::is_same_v<detail::adrc_spec, detail::spec_set<kind::ADRCSpec>> && std::is_same_v<detail::eso_spec, detail::spec_set<kind::ESOSpec>>); // on a plant
static_assert(detail::adrc_spec::takes<ADRCSpec<>> && detail::eso_spec::takes<ESOSpec<>> && !detail::adrc_spec::takes<ESOSpec<>> && !detail::eso_spec::takes<detail::Unspelled>);
static_assert(!detail::adrc_options::takes<kind::ADRCSpec> && !detail::eso_options::takes<kind::ESOSpec>);
static_assert(detail::state_feedback_spec::takes<LQRCost<2, 1>> && detail::state_feedback_spec::takes<BrysonWeights<2, 1>> && detail::state_feedback_spec::takes<Poles<2>> && detail::state_feedback_spec::takes<Gain<1, 2>>);
static_assert(std::is_same_v<detail::serial_arm_pose_spec, detail::spec_set<kind::ArmPoseNoise>>); // after the chain
static_assert(detail::serial_arm_pose_spec::takes<ArmPoseNoise<>> && !detail::serial_arm_pose_spec::takes<detail::Unspelled> && !detail::serial_arm_pose_spec::takes<LinkAttitude<>>);
static_assert(!detail::serial_arm_pose_options::takes<kind::ArmPoseNoise>);
static_assert(detail::observer_spec::takes<KalmanNoise<2, 1>> && detail::observer_spec::takes<ObserverPoles<2>> && detail::observer_spec::takes<ObserverGain<2, 1>>);
static_assert(detail::kalman_spec::takes<KalmanNoise<2, 1>> && detail::mpc_spec::takes<MPCCost<>> && detail::mpc_spec::takes<BrysonWeights<0, 1, double, 2>> && detail::dob_spec::takes<DOBSpec<>>);
static_assert(!detail::state_feedback_spec::takes<detail::Unspelled> && !detail::observer_spec::takes<detail::Unspelled> && !detail::kalman_spec::takes<detail::Unspelled>);
static_assert(!detail::mpc_spec::takes<detail::Unspelled> && !detail::dob_spec::takes<detail::Unspelled>);
static_assert(!detail::state_feedback_spec::takes<KalmanNoise<2, 1>> && !detail::state_feedback_spec::takes<MPCCost<>> && !detail::observer_spec::takes<LQRCost<2, 1>>);
static_assert(!detail::kalman_spec::takes<ObserverPoles<2>> && !detail::mpc_spec::takes<LQRCost<2, 1>>);
static_assert(!detail::state_feedback_options::takes<kind::GainSpec> && !detail::mpc_options::takes<kind::MPCCost>);
static_assert(!detail::state_feedback_options::takes<kind::BrysonWeights> && !detail::mpc_options::takes<kind::BrysonWeights>);
static_assert(!detail::dob_options::takes<kind::DOBSpec>);

namespace {

constexpr double kQ = 2.0; // a constant declared outside the templates below

/**
 * Every spec deduces in a function template on clang too, from a literal or a constant declared
 * outside it (llvm/llvm-project#114870), through its guides; MPCCost, which has none, names its
 * weights' types there.
 */
template<typename T>
constexpr bool specs_deduce_in_a_template() {
    constexpr LQRCost             lq{.Q = kQ, .R = 0.5};
    constexpr LQRCost             lone{.R = damp::diag(T{1}, T{2})};
    constexpr Poles               poles{T{-1}, T{-2}};
    constexpr JordanPoles         chained{.blocks = {JordanBlock{T{-1}, 2}, JordanBlock{T{-2}}}, .objective_weight = T{1}};
    constexpr Gain                gain{.K = kQ};
    constexpr KalmanNoise         noise{.Q = kQ, .R = 0.5};
    constexpr ObserverPoles       filter_poles{T{-1}};
    constexpr ObserverJordanPoles filter_chain{.blocks = {JordanBlock{T{-1}, 2}}};
    constexpr ObserverGain        filter_gain{.M = kQ};
    constexpr DOBSpec             q_filter{.bandwidth = T{200}};
    constexpr PLLSpec             loop{.frequency = T{50}, .omega_n = 60.0, .damping_ratio = 0.75};
    constexpr TerminalCost        terminal{.Qy = kQ};
    constexpr ArmPoseNoise        arm{.angle_walk = T{1}, .angle_std = 0.5};
    return std::is_same_v<decltype(lq), const LQRCost<1, 1>> && std::is_same_v<decltype(lone), const LQRCost<2, 2, T>> && std::is_same_v<decltype(poles), const Poles<2, T>>
        && std::is_same_v<decltype(chained), const JordanPoles<2, T>> && std::is_same_v<decltype(filter_chain), const ObserverJordanPoles<1, T>>
        && std::is_same_v<decltype(gain), const Gain<1, 1>> && std::is_same_v<decltype(noise), const KalmanNoise<1, 1>> && std::is_same_v<decltype(filter_poles), const ObserverPoles<1, T>>
        && std::is_same_v<decltype(filter_gain), const ObserverGain<1, 1>> && std::is_same_v<decltype(q_filter), const DOBSpec<T>> && std::is_same_v<decltype(loop), const PLLSpec<T>>
        && std::is_same_v<decltype(terminal), const TerminalCost<double>> && std::is_same_v<decltype(arm), const ArmPoseNoise<T>>;
}
static_assert(specs_deduce_in_a_template<float>() && specs_deduce_in_a_template<double>());

constexpr double                    kTs = 0.01;
constexpr damp::StateSpace<2, 1, 1> kPlant{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
constexpr damp::StateSpace<2, 1, 1> kPlantC{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr damp::StateSpace<1, 1, 1> kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};

} // namespace

TEST_SUITE("Design options") {
    TEST_CASE("every design's option list is pinned at compile time") {
        CHECK(detail::pid_options::takes<kind::AntiWindup>); // the static_asserts above are the test
    }

    TEST_CASE("a spec in another scalar is converted to the plant's, as an option is") {
        using damp::Matrix;
        using damp::test::within_ulps;
        //! Each spec in float, its values exact in float, designs as the same spec in double: the
        //! design converts it, as it converts an ActuatorLimits, an IntegralAction or an MPCCost's weight.
        const auto lq = state_feedback(kPlantC, kTs, LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.5});
        const auto lq_f = state_feedback(kPlantC, kTs, LQRCost{.Q = Matrix<2, 2, float>::identity(), .R = 0.5f});
        static_assert(std::is_same_v<decltype(lq), decltype(lq_f)>); // the plant's scalar
        REQUIRE(lq.success);
        CHECK(within_ulps(lq.K, lq_f.K, 64.0));
        const auto placed = state_feedback(kPlant, Poles{0.5, 0.75});
        const auto placed_f = state_feedback(kPlant, Poles{0.5f, 0.75f});
        static_assert(std::is_same_v<decltype(placed), decltype(placed_f)>);
        REQUIRE(placed.success);
        CHECK(within_ulps(placed.K, placed_f.K, 64.0));
        const auto given = state_feedback(kPlant, Gain{.K = Matrix{{1.0, 2.0}}});
        const auto given_f = state_feedback(kPlant, Gain{.K = Matrix{{1.0f, 2.0f}}});
        REQUIRE(given.success);
        CHECK(given.K == given_f.K);
        //! A noise, in the slot of observer, kalman and mhe, and among state_feedback's and mpc's options.
        const KalmanNoise noise{.Q = Matrix<2, 2>::identity(), .R = 0.0078125};
        const KalmanNoise noise_f{.Q = Matrix<2, 2, float>::identity(), .R = 0.0078125f};
        const auto        kf = kalman(kPlantC, kTs, noise);
        REQUIRE(kf.success);
        CHECK(within_ulps(kf.M, kalman(kPlantC, kTs, noise_f).M, 64.0));
        CHECK(within_ulps(kf.M, observer(kPlantC, kTs, noise_f).M, 64.0));
        CHECK(within_ulps(mhe<4>(kPlant, noise).hessian(), mhe<4>(kPlant, noise_f).hessian(), 64.0));
        CHECK(within_ulps(state_feedback(kPlantC, kTs, LQRCost{.Q = Matrix<2, 2>::identity(), .R = 0.5}, noise_f).estimator.M, kf.M, 64.0));
        const auto placed_filter = observer(kPlant, ObserverPoles{0.25, 0.5});
        REQUIRE(placed_filter.success);
        CHECK(within_ulps(placed_filter.M, observer(kPlant, ObserverPoles{0.25f, 0.5f}).M, 64.0));
        CHECK(observer(kPlant, ObserverGain{.M = Matrix{{0.5}, {1.0}}}).M == observer(kPlant, ObserverGain{.M = Matrix{{0.5f}, {1.0f}}}).M);
        //! An MPC's cost, a terminal cost and a noise among its options.
        const auto mpc_d = mpc<8, 3>(kPlant, MPCCost{.Qy = 2.0, .Rdu = 0.5}, TerminalCost{.Qy = 4.0}, noise);
        const auto mpc_f = mpc<8, 3>(kPlant, MPCCost{.Qy = 2.0f, .Rdu = 0.5f}, TerminalCost{.Qy = 4.0f}, noise_f);
        static_assert(std::is_same_v<decltype(mpc_d), decltype(mpc_f)>);
        REQUIRE(mpc_d.success);
        CHECK(within_ulps(mpc_d.mpc.H, mpc_f.mpc.H, 64.0));
        //! The single-scalar specs.
        const auto q_dob = dob<1>(kLag, 1e-3, DOBSpec{.bandwidth = 256.0});
        const auto q_dob_f = dob<1>(kLag, 1e-3, DOBSpec{.bandwidth = 256.0f});
        static_assert(std::is_same_v<decltype(q_dob), decltype(q_dob_f)>);
        REQUIRE(q_dob.success);
        CHECK(within_ulps(q_dob.q_step, q_dob_f.q_step, 64.0));
    }
}

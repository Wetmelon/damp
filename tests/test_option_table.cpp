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
 * weights, an MPC's Handover, an ESC's InputRateLimits, a filter's gain spec among the options) is
 * not on its list.
 *
 * Kinds that exclude each other are a group on the list, `one_of<kind::A, kind::B>`: the design
 * takes each, and a call one of them at most. The groups are pinned here too, and the matrices
 * mark their rows.
 */

#include <type_traits>

#include "damp/controllers/adrc.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/steady_state_target.hpp"
#include "damp/design/trim.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/parameter_estimation.hpp"
#include "damp/estimation/relay_autotune.hpp"
#include "damp/estimation/rls.hpp"
#include "damp/filters/pll.hpp"
#include "doctest.h"

using namespace damp::design;

namespace {

/** @brief The design whose list is @p Set takes exactly the kinds @p Kinds, in any order. */
template<typename Set, typename... Kinds>
inline constexpr bool takes_exactly = Set::size == sizeof...(Kinds) && (Set::template takes<Kinds> && ...);

/** @brief The design whose list is @p Set takes the entry @p Entry of another list: its kind. */
template<typename Set, typename Entry>
inline constexpr bool takes_entry = Set::template takes<Entry>;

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

/** @brief How r is held: integrators, a target or an estimated d. */
template<typename Set>
inline constexpr bool holds_r_one_way = one_group<Set, kind::IntegralAction, kind::TrackedOutputs, kind::Disturbance>;

/** @brief One filter spec. */
template<typename Set>
inline constexpr bool one_filter = one_group<Set, kind::KalmanNoise, kind::ObserverPoles, kind::ObserverGain>;

} // namespace

// ---------------------------------------------------------------------------------------------
// SISO laws
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::pid_options, kind::InputLimits, kind::InputRateLimits, kind::DerivativeFilter, kind::SetpointWeights, kind::AntiWindup>);
static_assert(takes_exactly<detail::pr_options, kind::InputLimits, kind::InputRateLimits, kind::AntiWindup, kind::Harmonics>);
static_assert(takes_exactly<detail::lead_lag_options, kind::InputLimits, kind::InputRateLimits>); // lead, lag, lead_lag, lead_lag_direct
static_assert(takes_exactly<detail::repetitive_options>);                                         // repetitive, repetitive_binomial: an add-on, clamped with its law
static_assert(takes_exactly<detail::smc_options, kind::InputLimits, kind::InputRateLimits>);
static_assert(takes_exactly<detail::stsmc_options, kind::InputLimits, kind::InputRateLimits>);
static_assert(takes_exactly<detail::adrc_options, kind::InputLimits, kind::InputRateLimits>);
static_assert(takes_exactly<detail::esc_options, kind::InputLimits, kind::OperatingPointLimits>); // esc, esc_mppt: an InputRateLimits is refused with its own message (the dither)
static_assert(std::is_same_v<detail::smith_predictor_options, detail::pid_options>);              // forwarded to its primary's design::pid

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
              kind::InputLimits,
              kind::InputRateLimits,
              kind::DisturbanceLimits,
              kind::DemandLimit,
              kind::Handover,
              kind::InnovationRecord,
              kind::OperatingPoint>);
static_assert(takes_exactly<
              detail::steady_state_target_options,
              kind::InputDelay,
              kind::OutputDelay,
              kind::IntegralAction, // an LQI's target holds its integrated outputs at 0 under a measured d
              kind::TrackedOutputs,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::KalmanNoise, // from here on, ignored: the law's pack fits its target
              kind::ObserverPoles,
              kind::ObserverGain,
              kind::InputLimits,
              kind::InputRateLimits,
              kind::DisturbanceLimits,
              kind::DemandLimit,
              kind::Handover,
              kind::OutputLimits,
              kind::StateLimits,
              kind::Terminal,
              kind::QPIterations,
              kind::InnovationRecord,
              kind::OperatingPoint>);                                                          // the point the model was linearized about: r in y's units
static_assert(takes_all<detail::steady_state_target_options, detail::state_feedback_options>); // the target takes a law's kinds and refuses what the law refuses
static_assert(takes_all<detail::steady_state_target_options, detail::mpc_options>);
static_assert(groups_within<detail::state_feedback_options, detail::steady_state_target_options>); // and refuses nothing more: a law's pack fits its target
static_assert(groups_within<detail::mpc_options, detail::steady_state_target_options>);
static_assert(holds_r_one_way<detail::state_feedback_options> && one_filter<detail::state_feedback_options>);
static_assert(holds_r_one_way<detail::steady_state_target_options> && one_filter<detail::steady_state_target_options>);
static_assert(one_group<detail::mpc_options, kind::TrackedOutputs, kind::Disturbance> && one_filter<detail::mpc_options>); // no IntegralAction: an MPC holds r with a target or a disturbance model
static_assert(!detail::state_feedback_options::excludes<kind::IntegralAction, kind::KalmanNoise> && !detail::state_feedback_options::excludes<kind::InputLimits, kind::InputRateLimits>);
static_assert(!detail::state_feedback_options::excludes<kind::Disturbance, kind::MeasuredDisturbance>); // a measured d beside an estimated one
static_assert(takes_exactly<
              detail::mpc_options,
              kind::InputLimits,
              kind::InputRateLimits,
              kind::KalmanNoise,
              kind::ObserverPoles,
              kind::ObserverGain,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::TrackedOutputs,
              kind::OutputLimits,
              kind::StateLimits,
              kind::DisturbanceLimits,
              kind::Terminal,
              kind::QPIterations,
              kind::InputDelay,
              kind::OutputDelay,
              kind::InnovationRecord>);

// ---------------------------------------------------------------------------------------------
// Model inverses
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::state_feedforward_options, kind::InputDelay>);
static_assert(takes_exactly<detail::output_inverse_options, kind::TrackedOutputs, kind::InputDelay>); // the controlled outputs, and the delayed plant

// ---------------------------------------------------------------------------------------------
// Estimators
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::observer_options, kind::InputDelay, kind::OutputDelay, kind::Disturbance, kind::MeasuredDisturbance, kind::InnovationRecord, kind::OperatingPoint>);
static_assert(!detail::observer_options::excludes<kind::Disturbance, kind::MeasuredDisturbance>); // a group is a design's: the disturbance model alone here
static_assert(std::is_same_v<detail::kalman_options, detail::observer_options>);                  // design::observer with a KalmanNoise
static_assert(takes_exactly<
              detail::mhe_options,
              kind::StateLimits,
              kind::QPIterations,
              kind::InputDelay,
              kind::OutputDelay,
              kind::Disturbance,
              kind::MeasuredDisturbance,
              kind::ArrivalCost>);
static_assert(takes_exactly<detail::eso_options>);
static_assert(takes_exactly<detail::dob_options, kind::DisturbanceLimits, kind::InnovationDeadband>);
static_assert(takes_exactly<detail::classical_dob_options, kind::DisturbanceLimits>);
static_assert(takes_exactly<detail::encoder_tracker_options, kind::InitialEstimate, kind::InterpolatePosition>);
static_assert(takes_exactly<detail::relay_test_options, kind::InputLimits, kind::OperatingPoint, kind::LimitCycle, kind::Timeout>);
static_assert(takes_exactly<detail::pll_options, kind::InputLimits>); // SinglePhasePLL, ThreePhasePLL, DsogiPll: the bound on the frequency offset
static_assert(takes_exactly<detail::rls_options, kind::ParameterLimits, kind::InitialEstimate>);
static_assert(std::is_same_v<detail::first_order_plant_estimator_options, detail::rls_options>); // design::rls on θ = (a, b)

// ---------------------------------------------------------------------------------------------
// Nonlinear models
// ---------------------------------------------------------------------------------------------

static_assert(takes_exactly<detail::linearize_options, kind::OperatingPoint, kind::JacobianStep>);
static_assert(takes_exactly<
              detail::trim_options,
              kind::OperatingPoint,
              kind::FixedStates,
              kind::FixedInputs,
              kind::TrackedOutputs,
              kind::StateDerivative,
              kind::JacobianStep>);

// ---------------------------------------------------------------------------------------------
// The refusal names the first option of no listed kind, and the kinds listed
// ---------------------------------------------------------------------------------------------

static_assert(detail::option_of_kinds<InputLimits<1>, kind::InputLimits, kind::Harmonics>);
static_assert(!detail::option_of_kinds<DerivativeFilter<double>, kind::InputLimits, kind::Harmonics>);
static_assert(!detail::option_of_kinds<InputLimits<1>>);                                                                              // a design that takes none
static_assert(detail::option_of_kinds<KalmanNoise<2, 1>, kind::InputLimits, detail::one_of<kind::KalmanNoise, kind::ObserverPoles>>); // a group's kinds are listed
static_assert(std::is_same_v<detail::unlisted_t<detail::pr_options, InputLimits<1>, AntiWindup<double>, DerivativeFilter<double>>, DerivativeFilter<double>>);
static_assert(std::is_same_v<detail::unlisted_t<detail::pr_options, InputLimits<1>, Harmonics<2>>, void>);

TEST_SUITE("Design options") {
    TEST_CASE("every design's option list is pinned at compile time") {
        CHECK(detail::pid_options::takes<kind::AntiWindup>); // the static_asserts above are the test
    }
}

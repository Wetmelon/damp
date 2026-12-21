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

#include "damp/controllers/detail/mpc_design.hpp"
#include "damp/controllers/detail/placed_design.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/law.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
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
constexpr auto kContinuous = state_feedback(kCart, LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
const auto     kStartUp = state_feedback(kCart, kTs, LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});

} // namespace

TEST_SUITE("Refusals") {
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
        CHECK(detail::filter_spec_sized<Placed, 2, 1, 1, 2>);
        CHECK(!detail::filter_spec_sized<O1, 2, 1, 1, 2>);
        CHECK(!detail::filter_spec_sized<O3, 2, 1, 1, 2>);
        CHECK(detail::filter_spec_sized<O3, 2, 1, 1, 2, Disturbance>); // the disturbance state's pole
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

    TEST_CASE("an InvariantSet needs NC = NP and no StateLimits, and an MPC takes no Handover") {
        CHECK(detail::invariant_set_given<Set>);
        CHECK(!detail::invariant_set_given<DareCost>);
        CHECK(!detail::invariant_set_given<>);

        CHECK(detail::invariant_set_horizon<8, 8, Limits, Set>);
        CHECK(!detail::invariant_set_horizon<8, 3, Limits, Set>);
        CHECK(detail::invariant_set_horizon<8, 3, Limits>);
        CHECK(detail::invariant_set_horizon<8, 3, DareCost>);

        CHECK(detail::invariant_set_without_state_limits<Limits, Set>);
        CHECK(!detail::invariant_set_without_state_limits<Set, States>);
        CHECK(detail::invariant_set_without_state_limits<States>);

        CHECK(detail::mpc_without_handover<Limits, Set>);
        CHECK(!detail::mpc_without_handover<decltype(Handover{})>);

        CHECK(detail::terminal_cost_fits<1, decltype(TerminalCost{.Qy = 2.0})>);
        CHECK(!detail::terminal_cost_fits<1, decltype(TerminalCost{.Qy = diag(2.0, 2.0)})>);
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
}

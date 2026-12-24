// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_kalman_estimator.cpp
 * @brief The shared core of the laws: the options by type, the disturbance models, design::kalman
 *        with a disturbance model, the FixedGainObserver running its gain, and SteadyStateTarget.
 *
 * The disturbance-augmented filter and the target are checked against the offset-free design they
 * compose into (design::state_feedback with a KalmanNoise and a disturbance model, an LQG): the same gains, maps and commands. A delayed plant is a
 * model, discretize(plant, Ts, design::InputDelay{θ}), designed on like any other: its delay state holds a
 * command already sent, so the filter puts no gain on it and
 * its plant part is the undelayed filter, and the target is the undelayed steady state with the
 * delay state holding the input that reaches the plant. The law's filter, run in deviations from the
 * target it is anchored on, is checked against the textbook offset-free law on the absolute state,
 * u = u_t − K(x̂ − x_t): the same estimates and commands.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/detail/disturbance_design.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/access.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "delay_state_form.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

/// Lightly damped mass-spring (ω = 2 rad/s, ζ = 0.1): position, speed; force in; position out; noise on both states.
constexpr StateSpace<2, 1, 1, double, 2, 1> mass_spring() {
    StateSpace<2, 1, 1, double, 2, 1> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = -4.0;
    s.A(1, 1) = -0.4;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    return s; // G = I, H = I by default
}

/// The mass-spring with a position and a speed sensor.
constexpr StateSpace<2, 1, 2, double, 2, 2> two_sensors() {
    StateSpace<2, 1, 2, double, 2, 2> s{};
    s.A = mass_spring().A;
    s.B = mass_spring().B;
    s.C(0, 0) = 1.0;
    s.C(1, 1) = 1.0;
    return s;
}

/// The discrete mass-spring with its process noise on the states (G = I), as the offset-free designs model it.
StateSpace<2, 1, 1, double, 2, 1> plant_d() {
    auto p = discretize(mass_spring(), kTs).value();
    p.G = Matrix<2, 2>::identity();
    return p;
}

const auto   kPlantD = plant_d();
const Matrix kQp{{1e-6, 0.0}, {0.0, 1e-4}};
const Matrix kRn{{1e-6}};
const double kQd = 1e-3; // d's walk
const Matrix kQ{{1e3, 0.0}, {0.0, 1.0}};
const Matrix kQ3{{1e3, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}}; // kQ on [x; v(k−1)], the delay state unweighted
const Matrix kR{{1e-2}};

template<typename A, typename B>
double gap(const A& a, const B& b) {
    return (a - b).norm() / std::max(1.0, b.norm());
}

/// Gap relative to the reference, whatever its size.
template<typename A, typename B>
double rel(const A& a, const B& b) {
    return (a - b).norm() / b.norm();
}

/// Leading N entries of a vector.
template<size_t N, size_t M>
ColVec<N> lead(const ColVec<M>& v) {
    ColVec<N> out{};
    for (size_t i = 0; i < N; ++i) {
        out(i) = v(i);
    }
    return out;
}

/// The rows of @p m on the plant of a delayed model [x; v(k−1)]: m, then NU zero rows for the delay state.
template<size_t NU, size_t NX, size_t NC>
Matrix<NX + NU, NC> padded(const Matrix<NX, NC>& m) {
    Matrix<NX + NU, NC> out{};
    mat::block<NX, NC>(out, 0, 0) = m;
    return out;
}

/**
 * The filter on a delayed model [x; v(k−1)] against the plain filter on the undelayed plant. The
 * delay state is loaded with the command and gets no process noise: it is known exactly, so its
 * covariance and gain are zero and the plant's part solves the undelayed Riccati equation.
 */
template<size_t NX, size_t NXD, size_t NU, size_t NY, size_t NW, size_t NV>
void check_delay_states_known(
    const StateSpace<NXD, NU, NY, double, NW, NV>& delayed,
    const StateSpace<NX, NU, NY, double, NW, NV>&  undelayed,
    const design::KalmanNoise<NW, NV>&             n
) {
    static_assert(NXD == NX + NU, "The delayed model is the plant, then one delay state per input.");
    const auto filt = design::kalman(delayed, n);
    const auto ref = design::kalman(undelayed, n);
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(filt)>, design::KalmanResult<ObserverShape{.nx = NXD, .nu = NU, .ny = NY, .nw = NW, .nv = NV}, double>>);
    REQUIRE(filt.success);
    REQUIRE(ref.success);
    const Matrix<NX, NY>  L_x = mat::block<NX, NY>(filt.M, 0, 0);
    const Matrix<NU, NY>  L_v = mat::block<NU, NY>(filt.M, NX, 0);
    const Matrix<NX, NX>  P_x = mat::block<NX, NX>(filt.P, 0, 0);
    const Matrix<NU, NXD> P_v = mat::block<NU, NXD>(filt.P, NX, 0);
    MESSAGE("L_x ", rel(L_x, ref.M), ", L_v ", L_v.norm() / ref.M.norm(), ", P_x ", rel(P_x, ref.P), ", P_v ", P_v.norm() / ref.P.norm());
    CHECK(rel(L_x, ref.M) < 1e-12);
    CHECK(L_v.norm() < 1e-12 * ref.M.norm());
    CHECK(rel(P_x, ref.P) < 1e-12);
    CHECK(P_v.norm() < 1e-12 * ref.P.norm());
}

} // namespace

TEST_SUITE("Design options by type") {
    using damp::design::detail::option_count;
    using damp::design::detail::option_t;
    using Disturbance = design::kind::Disturbance;
    using KalmanNoise = design::kind::KalmanNoise;
    using Noise = design::KalmanNoise<2, 1>;
    constexpr Noise kUnitNoise{.Q = Matrix<2, 2>::identity(), .R = 1.0};

    TEST_CASE("each kind found in any order, its default when absent, its sizes in its type") {
        static_assert(design::OptionOf<design::OutputDisturbance<2>, Disturbance> && design::OptionOf<const Noise&, KalmanNoise>);
        static_assert(!design::OptionOf<Noise, Disturbance> && !design::OptionOf<double, Disturbance>);
        //! The named concepts the designs check with.
        static_assert(design::DisturbanceModel<design::InputDisturbance<>> && !design::DisturbanceModel<design::detail::Absent>);
        static_assert(design::DisturbanceModelFor<design::CustomDisturbance<2, 1, 1>, 2, 1, double> && design::DisturbanceModelFor<design::CustomDisturbance<2, 0, 1>, 2, 1, double>);
        static_assert(!design::DisturbanceModelFor<design::CustomDisturbance<3, 1, 1>, 2, 1, double> && !design::DisturbanceModelFor<design::CustomDisturbance<2, 1, 1>, 2, 1, float>);
        static_assert(design::DisturbanceModelFor<design::OutputDisturbance<2>, 2, 1, double>);
        static_assert(design::detail::ListsOutputs<design::OutputDisturbance<2>> && !design::detail::ListsOutputs<design::OutputDisturbance<>>);
        static_assert(design::GainSpec<design::LQRCost<2>> && design::GainSpec<design::Poles<2>> && !design::GainSpec<Noise>);
        static_assert(design::FilterSpec<Noise> && design::FilterSpec<design::ObserverPoles<3>> && !design::FilterSpec<design::Poles<3>>);
        static_assert(design::detail::SquareWeight<double, 1> && design::detail::SquareWeight<Matrix<2, 2>, 2> && !design::detail::SquareWeight<double, 2> && !design::detail::SquareWeight<Matrix<2, 1>, 2>);
        static_assert(option_count<Disturbance, Noise, design::OutputDisturbance<2>> == 1);
        static_assert(option_count<KalmanNoise, design::OutputDisturbance<2>, Noise> == 1);
        static_assert(option_count<Disturbance, Noise> == 0);
        static_assert(std::is_same_v<option_t<Disturbance, design::detail::Absent, Noise, design::OutputDisturbance<2>>, design::OutputDisturbance<2>>);
        static_assert(std::is_same_v<option_t<Disturbance, design::detail::Absent, Noise>, design::detail::Absent>);

        constexpr auto dm = damp::design::detail::option<Disturbance>(design::detail::Absent{}, kUnitNoise, design::OutputDisturbance{{0, 3}});
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(dm)>, design::OutputDisturbance<2>>);
        static_assert(dm.outputs[1] == 3);
        constexpr auto none = damp::design::detail::option<Disturbance>(design::detail::Absent{}, kUnitNoise);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(none)>, design::detail::Absent>);
    }

    TEST_CASE("an unknown type or a kind given twice is refused; an InputDelay is an option of the sampled designs") {
        using TargetSet = design::detail::steady_state_target_kinds;
        static_assert(TargetSet::known<> && TargetSet::unique<>);
        static_assert(TargetSet::known<design::OutputDisturbance<>> && TargetSet::known<design::CustomDisturbance<2, 1, 1>>);
        static_assert(!TargetSet::known<design::OutputDisturbance<>, double>);
        static_assert(!TargetSet::unique<design::InputDisturbance<>, design::detail::Absent>);                                      // two disturbance models
        static_assert(TargetSet::known<Noise, design::InputDisturbance<>> && TargetSet::unique<Noise, design::InputDisturbance<>>); // the target takes the noise and ignores it
        static_assert(!TargetSet::unique<Noise, Noise>);
        static_assert(TargetSet::unique<Noise, design::ObserverPoles<2>> && !TargetSet::apart<Noise, design::ObserverPoles<2>>); // one filter, as the law's
        static_assert(TargetSet::apart<Noise, design::InputDisturbance<>, design::InputDelay<>> && TargetSet::apart<design::IntegralAction<double>, design::InputDisturbance<>>);
        //! The sampled target and kalman take the delay and the disturbance among their options, as every sampled design does.
        static_assert(TargetSet::known<design::InputDelay<>, design::InputDisturbance<>> && !TargetSet::unique<design::InputDelay<>, design::InputDelay<2>>);
        static_assert(design::detail::check_filter_options<design::InputDisturbance<>, design::InputDelay<>>()); // its noise is the argument after the plant, not an option (a static_assert with one)
        static_assert(design::detail::observer_options::known<design::InputDisturbance<>, design::InputDelay<>> && design::detail::filter_specs_in<Noise> == 1);
    }

    TEST_CASE("kalman's noise is the argument after the plant, a KalmanNoise sized to the plant and the options: observer's Kalman gain") {
        const auto kf = design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
        const auto via_observer = design::observer(mass_spring(), kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01});
        static_assert(std::is_same_v<decltype(kf), decltype(via_observer)>);
        REQUIRE(kf.success);
        CHECK(within_ulps(kf.M, via_observer.M, 64.0)); // two calls of one design: to rounding
        //! A disturbance model brings its own walk, the noise the same, and a delay sizes the model; the discrete form the same way.
        const auto offset_free = design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, design::InputDisturbance{.walk = 1.0});
        CHECK(offset_free.success);
        CHECK(design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}, design::InputDelay<2>{0.015}).success);
        CHECK(design::kalman(*discretize(mass_spring(), kTs), design::KalmanNoise{.Q = Matrix<2, 2>::identity(), .R = 0.01}).success);
        //! At compile time (each a static_assert, kalman_spec_of or kalman_with):
        //!   design::kalman(mass_spring(), kTs, {.Q = …, .R = …});                                       // bare braces: the noise names its type
        //!   design::kalman(mass_spring(), kTs, design::InputDelay<2>{0.015}, design::KalmanNoise{…});           // the noise after the plant and Ts
        //!   design::kalman(mass_spring(), kTs, design::KalmanNoise{.Q = Matrix<3, 3>::identity(), …}); // sized to the plant
        //!   design::kalman(mass_spring(), kTs);                                                         // no noise
        //!   design::kalman(mass_spring(), kTs, design::KalmanNoise{…}, design::KalmanNoise{…});         // the noise once
    }
}

namespace {
//! #344: KalmanNoise takes its sizes from .Q and .R, and a disturbance model its walk's from .walk,
//! beside its list of outputs. At namespace scope, in a function template and in a generic lambda:
//! inside a template clang deduces nothing from a designated field without a guide
//! (llvm/llvm-project#114870), and these have guides.
constexpr auto   kQn2 = diag(1e-4, 1e-2);
constexpr double kWalk1 = 0.25;

constexpr design::KalmanNoise kNoiseQR{.Q = kQn2, .R = 1e-3};
static_assert(damp::is_same_v<decltype(kNoiseQR), const design::KalmanNoise<2, 1>> && kNoiseQR.R(0, 0) == 1e-3);
constexpr design::KalmanNoise kNoiseQRf{.Q = 1e-2f, .R = diag(1e-3f, 2e-3f)};
static_assert(damp::is_same_v<decltype(kNoiseQRf), const design::KalmanNoise<1, 2, float>> && kNoiseQRf.R(1, 1) == 2e-3f);
constexpr design::InputDisturbance kLoad1{.walk = kWalk1};
static_assert(damp::is_same_v<decltype(kLoad1), const design::InputDisturbance<0, 1>> && kLoad1.walk(0, 0) == 0.25);
constexpr design::InputDisturbance kHeldLoad{.outputs = {1}, .walk = 10.0};
static_assert(damp::is_same_v<decltype(kHeldLoad), const design::InputDisturbance<1, 1>> && kHeldLoad.outputs[0] == 1);
static_assert(damp::is_same_v<decltype(design::OutputDisturbance{.walk = diag(1.0, 2.0)}), design::OutputDisturbance<0, 2>>);
static_assert(damp::is_same_v<decltype(design::OutputDisturbance{.outputs = {0, 2}, .walk = kQn2}), design::OutputDisturbance<2, 2>>);
static_assert(damp::is_same_v<decltype(design::PlantDisturbance{.walk = 1.0f}), design::PlantDisturbance<0, 1, float>>);
static_assert(damp::is_same_v<decltype(design::PlantDisturbance{{0}, 1.0}), design::PlantDisturbance<1, 1>>);
//! The lists alone deduce as they did, no walk given. test_lqi.cpp has them in one pair of braces.
static_assert(damp::is_same_v<decltype(design::InputDisturbance{{0, 2}}), design::InputDisturbance<2>> && damp::is_same_v<decltype(design::OutputDisturbance{{1}}), design::OutputDisturbance<1>>);
//! A CustomDisturbance: B_d, then C_d, the outputs and the walk, each or none; a scalar walk in any form.
constexpr Matrix<2, 1> kBd{{0.0}, {1.0}};
constexpr Matrix<1, 1> kCd{{0.5}};
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd}), design::CustomDisturbance<2, 0, 1>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd, .walk = kWalk1}), design::CustomDisturbance<2, 0, 1, 0, double, 1>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd, .Cd = kCd, .walk = 0.25}), design::CustomDisturbance<2, 1, 1, 0, double, 1>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd, .outputs = {0}, .walk = 0.25}), design::CustomDisturbance<2, 0, 1, 1, double, 1>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd, .Cd = kCd, .outputs = {0}, .walk = Matrix{{0.25}}}), design::CustomDisturbance<2, 1, 1, 1, double, 1>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd, .Cd = kCd, .outputs = {0}}), design::CustomDisturbance<2, 1, 1, 1>>);
//! Right after B_d, a square ND × ND matrix is the walk with two or more disturbances, any other shape C_d; with one, 1 × 1 is C_d (test_lqi.cpp).
constexpr Matrix<3, 2> kBd2{{1.0, 0.0}, {0.0, 1.0}, {0.0, 0.0}};
constexpr auto         kWalk2 = diag(0.1, 0.2);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd2, .walk = kWalk2}), design::CustomDisturbance<3, 0, 2, 0, double, 2>>);
static_assert(damp::is_same_v<decltype(design::CustomDisturbance{.Bd = kBd2, .Cd = Matrix<1, 2>{{0.5, 0.5}}}), design::CustomDisturbance<3, 1, 2>>);

template<typename T>
constexpr bool noise_and_walks_deduce_in_a_template() {
    constexpr design::KalmanNoise       outside{.Q = kQn2, .R = 1e-3};              // constants declared outside the template
    constexpr design::KalmanNoise       own{.Q = diag(T{1}, T{2}), .R = T{0.5}};    // the template's own scalar
    constexpr design::InputDisturbance  walked{.walk = kWalk1};                     // a constant declared outside
    constexpr design::OutputDisturbance held{.outputs = {0}, .walk = T{0.5}};       // a literal, beside a list
    constexpr design::PlantDisturbance  two{.walk = diag(T{1}, T{2})};              // a matrix computed in the template
    constexpr design::CustomDisturbance custom{.Bd = kBd, .Cd = kCd, .walk = 0.25}; // B_d and C_d declared outside
    constexpr design::CustomDisturbance loads{.Bd = kBd2, .walk = kWalk2};          // a matrix walk right after B_d, both declared outside
    return damp::is_same_v<decltype(outside), const design::KalmanNoise<2, 1>> && damp::is_same_v<decltype(own), const design::KalmanNoise<2, 1, T>>
        && damp::is_same_v<decltype(walked), const design::InputDisturbance<0, 1>> && damp::is_same_v<decltype(held), const design::OutputDisturbance<1, 1, T>>
        && damp::is_same_v<decltype(two), const design::PlantDisturbance<0, 2, T>> && damp::is_same_v<decltype(custom), const design::CustomDisturbance<2, 1, 1, 0, double, 1>>
        && damp::is_same_v<decltype(loads), const design::CustomDisturbance<3, 0, 2, 0, double, 2>>;
}
static_assert(noise_and_walks_deduce_in_a_template<float>() && noise_and_walks_deduce_in_a_template<double>());

constexpr auto kNoiseDeducesInALambda = [](auto zero) {
    using T = decltype(zero);
    constexpr design::KalmanNoise      noise{.Q = T{1}, .R = T{0.5}};
    constexpr design::InputDisturbance load{.outputs = {0}, .walk = T{2}};
    return damp::is_same_v<decltype(noise), const design::KalmanNoise<1, 1, T>> && damp::is_same_v<decltype(load), const design::InputDisturbance<1, 1, T>>;
};
static_assert(kNoiseDeducesInALambda(0.0f) && kNoiseDeducesInALambda(0.0));
} // namespace

TEST_SUITE("Disturbance models") {
    TEST_CASE("sizes: one per input, per output, per column of G, or the model's") {
        using design::detail::disturbance_states;
        using design::detail::outputs_listed;
        static_assert(disturbance_states<design::detail::Absent, 2, 3, 4> == 0);
        static_assert(disturbance_states<design::InputDisturbance<>, 2, 3, 4> == 2);
        static_assert(disturbance_states<design::OutputDisturbance<2>, 2, 3, 4> == 3);
        static_assert(outputs_listed<design::OutputDisturbance<2>> == 2);
        static_assert(disturbance_states<design::PlantDisturbance<>, 2, 3, 4> == 4);
        static_assert(disturbance_states<design::CustomDisturbance<5, 3, 1>, 2, 3, 4> == 1);
        static_assert(design::detail::disturbance_states_in<StateSpace<5, 2, 3, double, 4, 3>, design::KalmanNoise<4, 3>, design::OutputDisturbance<>> == 3);
        static_assert(design::detail::disturbance_states_in<StateSpace<5, 2, 3, double, 4, 3>, design::KalmanNoise<4, 3>> == 0);
    }

    TEST_CASE("the controlled outputs: the listed ones, checked, or all") {
        constexpr auto all = design::detail::selected_outputs<3>(damp::array<size_t, 0>{});
        static_assert(all && (*all)[0] == 0 && (*all)[2] == 2);
        constexpr auto two = design::detail::selected_outputs<3>(damp::array<size_t, 2>{{2, 0}});
        static_assert(two && (*two)[0] == 2 && (*two)[1] == 0);
        static_assert(!design::detail::selected_outputs<3>(damp::array<size_t, 1>{{3}}));    // out of range
        static_assert(!design::detail::selected_outputs<3>(damp::array<size_t, 2>{{1, 1}})); // twice
    }

    TEST_CASE("KalmanNoise is Q and R; the disturbance model carries d's walk, sized from it") {
        constexpr design::KalmanNoise plain{Matrix<2, 2>::identity(), Matrix{{0.1}}};
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(plain)>, design::KalmanNoise<2, 1>>);
        using design::detail::walk_fits;
        using design::detail::walk_states;
        static_assert(walk_states<design::InputDisturbance<>> == 0 && walk_states<design::detail::Absent> == 0 && walk_states<design::TrackedOutputs<1>> == 0);
        static_assert(walk_states<design::OutputDisturbance<2, 3>> == 3 && walk_states<design::CustomDisturbance<2, 1, 2, 0, double, 2>> == 2);
        static_assert(walk_fits<design::InputDisturbance<>, 2, double> && walk_fits<design::InputDisturbance<0, 2>, 2, double>);
        static_assert(!walk_fits<design::InputDisturbance<0, 1>, 2, double> && !walk_fits<design::InputDisturbance<0, 2, float>, 2, double>);
        //! A walk given where nothing reads it is checked for its size only; one where a Kalman filter reads it is required.
        static_assert(design::detail::check_disturbance<StateSpace<2, 1, 1>, design::detail::Walk::unread, design::InputDisturbance<>>());
        static_assert(design::detail::check_disturbance<StateSpace<2, 1, 1>, design::detail::Walk::read, design::InputDisturbance<0, 1>>());
        static_assert(design::detail::check_disturbance<StateSpace<2, 1, 1>, design::detail::Walk::read>()); // no disturbance model
    }
}

TEST_SUITE("design::kalman with a disturbance model") {
    TEST_CASE("no options is the plain filter; on a delayed plant the delay state is known: no gain on it, the plant's part the undelayed filter") {
        const design::KalmanNoise<2, 1> n{.Q = kQp, .R = kRn};
        const auto                      plain = design::kalman(kPlantD, n);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(plain)>, design::KalmanResult<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
        REQUIRE(plain.success);
        CHECK(within_ulps(design::kalman(mass_spring(), kTs, n).M, design::state_feedback(mass_spring(), kTs, design::LQRCost{.Q = kQ, .R = kR}, n).estimator.M, 64.0)); // two instantiations of one design: to rounding

        //! a whole sample on the discrete plant: x⁺ = A x + B v(k−1)
        check_delay_states_known<2>(discretize(kPlantD, kTs, design::InputDelay{kTs}).value(), kPlantD, n);

        //! a fraction of a period from the continuous plant: x⁺ = Φx + Γ₀v(k) + Γ₁v(k−1), the process noise on the plant's states
        auto part = discretize(mass_spring(), kTs, design::InputDelay{0.4 * kTs}).value();
        part.G = padded<1>(Matrix<2, 2>::identity());
        check_delay_states_known<2>(part, kPlantD, n);
    }

    TEST_CASE("an input disturbance is the filter and target of an LQG with a disturbance model") {
        const auto old = design::state_feedback(kPlantD, design::LQRCost{.Q = kQ, .R = kR}, design::KalmanNoise{kQp, kRn}, design::InputDisturbance{.walk = kQd});
        REQUIRE(old.success);
        const auto filt = design::kalman(kPlantD, design::KalmanNoise{.Q = kQp, .R = kRn}, design::InputDisturbance{.walk = kQd});
        const auto tg = design::detail::steady_state_target(kPlantD, design::InputDisturbance{});
        REQUIRE(filt.success);
        REQUIRE(tg.success);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(filt)>, design::KalmanResult<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double>>);
        CHECK(gap(filt.M, old.estimator.M) < 1e-12);
        CHECK(gap(filt.sys.A, old.estimator.sys.A) == 0.0);
        CHECK(gap(tg.target_d, old.target.target_d) < 1e-12);
        CHECK(gap(tg.target_y_ref, old.target.target_y_ref) < 1e-12);
    }

    TEST_CASE("on a delayed plant: the composed design's filter and target, the undelayed steady state with the delay state at the input") {
        // The mass-spring holds x = r with u = 4r − d under a load d at its input (ẍ = −4x − 0.4ẋ + u + d).
        // ZOH keeps that steady state and a delay moves none: the delay state holds what reaches the plant.
        const design::KalmanNoise<2, 1> nn{kQp, kRn};

        //! a whole sample; the load on the plant, undelayed: B_d = [B; 0], so the delay state stays exact
        const auto                      whole = discretize(kPlantD, kTs, design::InputDelay{kTs}).value();
        const design::CustomDisturbance load{.Bd = padded<1>(kPlantD.B), .walk = kQd};
        const auto                      old = design::state_feedback(whole, design::LQRCost{.Q = kQ3, .R = kR}, nn, load);
        REQUIRE(old.success);
        const auto filt = design::kalman(whole, nn, load);
        const auto tg = design::detail::steady_state_target(whole, load);
        REQUIRE(filt.success);
        REQUIRE(tg.success);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(filt)>, design::KalmanResult<ObserverShape{.nx = 4, .nu = 1, .ny = 1, .nw = 3, .nd = 1}, double>>); // [x; v(k−1); d]
        CHECK(gap(filt.M, old.estimator.M) < 1e-12);
        CHECK(gap(tg.target_d, old.target.target_d) < 1e-12);
        CHECK(gap(tg.target_y_ref, old.target.target_y_ref) < 1e-12);
        CHECK(std::abs(filt.M(2, 0)) < 1e-12 * filt.M.norm());                   // a command already sent: no gain on the delay state
        CHECK(gap(tg.target_y_ref, Matrix{{1.0}, {0.0}, {4.0}, {4.0}}) < 1e-12); // [x_t; v_t; u_t] per unit r
        CHECK(gap(tg.target_d, Matrix{{0.0}, {0.0}, {-1.0}, {-1.0}}) < 1e-12);   // u_t = −d, and the delay state holds it

        //! a fraction of a period from the continuous plant; d adds to the command, so it enters the delay state too: B_d = B = [Γ₀; I]
        auto part = discretize(mass_spring(), kTs, design::InputDelay{0.4 * kTs}).value();
        part.G = padded<1>(Matrix<2, 2>::identity());
        const auto old_c = design::state_feedback(part, design::LQRCost{.Q = kQ3, .R = kR}, nn, design::InputDisturbance{.walk = kQd});
        REQUIRE(old_c.success);
        const auto filt_c = design::kalman(part, nn, design::InputDisturbance{.walk = kQd});
        const auto tg_c = design::detail::steady_state_target(part, design::InputDisturbance{});
        REQUIRE(filt_c.success);
        REQUIRE(tg_c.success);
        CHECK(gap(filt_c.M, old_c.estimator.M) < 1e-12);
        CHECK(gap(tg_c.target_d, old_c.target.target_d) < 1e-12);
        CHECK(gap(tg_c.target_y_ref, old_c.target.target_y_ref) < 1e-12);
        CHECK(gap(tg_c.target_y_ref, Matrix{{1.0}, {0.0}, {4.0}, {4.0}}) < 1e-12);
        CHECK(gap(tg_c.target_d, Matrix{{0.0}, {0.0}, {0.0}, {-1.0}}) < 1e-12); // the delay state holds u_t + d = 4r
    }

    TEST_CASE("a non-finite CustomDisturbance::Bd is refused, on a continuous plant and on a discrete one") {
        //! It returned success with a NaN target_d: the target has no filter to refuse it.
        const design::CustomDisturbance bad{.Bd = Matrix<2, 1>{{0.0}, {runtime_nan()}}};
        const auto                      continuous = design::detail::steady_state_target(mass_spring(), kTs, bad);
        CHECK_FALSE(continuous.success);
        CHECK(continuous.status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(plant_d(), bad).status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(mass_spring(), kTs, design::CustomDisturbance{.Bd = mass_spring().B}).success);
        //! C_d left out (NY 0) is C_d zero on the plant's outputs: the same target.
        CHECK(within_ulps(design::detail::steady_state_target(mass_spring(), kTs, design::CustomDisturbance{.Bd = mass_spring().B}).target_d, design::detail::steady_state_target(mass_spring(), kTs, design::CustomDisturbance<2, 1, 1>{.Bd = mass_spring().B}).target_d, 64.0));
    }

    TEST_CASE("a non-finite CustomDisturbance B_d or C_d is refused with non_finite_model by every filter design, as by the target") {
        //! steady_state_target said one status; the filter designs said whatever the NaN met first.
        const double                    nan = runtime_nan(); // at run time, so the guard is not folded
        const design::CustomDisturbance bad_bd{.Bd = Matrix<2, 1>{{0.0}, {nan}}, .Cd = Matrix<1, 1>{{0.0}}, .walk = 0.1};
        const design::CustomDisturbance bad_cd{.Bd = Matrix<2, 1>{{0.0}, {1.0}}, .Cd = Matrix<1, 1>{{nan}}, .walk = 0.1};
        const design::KalmanNoise<2, 1> noise{.Q = Matrix<2, 2>::identity(), .R = 0.01};
        const design::LQRCost<2, 1>     w{.Q = Matrix<2, 2>::identity(), .R = Matrix<1, 1>{{1.0}}};
        for (const auto& bad : {bad_bd, bad_cd}) {
            CHECK(design::kalman(mass_spring(), kTs, noise, bad).status == design::DesignStatus::non_finite_model);
            CHECK(design::kalman(kPlantD, noise, bad).status == design::DesignStatus::non_finite_model);
            CHECK(design::observer(mass_spring(), kTs, design::ObserverPoles{-20.0, -25.0, -30.0}, bad).status == design::DesignStatus::non_finite_model);
            CHECK(design::observer(kPlantD, design::ObserverGain{.M = Matrix<3, 1>{{0.5}, {1.0}, {0.1}}}, bad).status == design::DesignStatus::non_finite_model);
            CHECK(design::state_feedback(mass_spring(), kTs, w, noise, bad).status == design::DesignStatus::non_finite_model);
            CHECK(design::detail::steady_state_target(mass_spring(), kTs, bad).status == design::DesignStatus::non_finite_model);
        }
    }

    TEST_CASE("a discrete plant with a non-finite entry is refused, as a continuous one is") {
        //! The discrete plant skipped discretize's check: a NaN A gave success with a finite target,
        //! a NaN B came back singular.
        const double nan = runtime_nan();
        auto         nan_a = plant_d();
        nan_a.A(0, 0) = nan;
        CHECK(design::detail::steady_state_target(nan_a, design::InputDisturbance{}).status == design::DesignStatus::non_finite_model);
        auto nan_b = plant_d();
        nan_b.B(1, 0) = nan;
        CHECK(design::detail::steady_state_target(nan_b, design::TrackedOutputs{}).status == design::DesignStatus::non_finite_model);
        auto nan_c = discretize(two_sensors(), kTs).value();
        nan_c.C(1, 1) = nan;
        CHECK(design::detail::steady_state_target(nan_c, design::TrackedOutputs{{1}}).status == design::DesignStatus::non_finite_model);
        CHECK(design::detail::steady_state_target(plant_d(), design::TrackedOutputs{}).success);
    }

    TEST_CASE("more outputs than inputs: the target holds the one listed, exactly") {
        //! Both outputs held, r = [1, 2], took the least squares, x₁ = x₂ = u = 1.5, which held
        //! neither; it no longer compiles. Listed, either output is held at its r.
        const StateSpace chain{.A = {{-1.0, 1.0}, {0.0, -1.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};
        for (const auto& tg : {design::detail::steady_state_target(chain, 0.1, design::TrackedOutputs{{0}}), design::detail::steady_state_target(chain, 0.1, design::TrackedOutputs{{1}})}) {
            REQUIRE(tg.success);
            const auto s = tg.target_y_ref * ColVec{2.0};
            CHECK(s(0) == doctest::Approx(2.0).epsilon(1e-12)); // x₁ = x₂ = u at every steady state
            CHECK(s(1) == doctest::Approx(2.0).epsilon(1e-12));
            CHECK(s(2) == doctest::Approx(2.0).epsilon(1e-12));
        }
    }

    TEST_CASE("an explicit model and the listed outputs") {
        auto sys = discretize(two_sensors(), kTs).value();
        sys.G = Matrix<2, 2>::identity(); // the process noise on the states
        const auto old = design::state_feedback(sys, design::LQRCost{.Q = kQ, .R = kR}, design::KalmanNoise{kQp, Matrix{{1e-6, 0.0}, {0.0, 1e-4}}}, design::CustomDisturbance{.Bd = sys.B, .outputs = {0}, .walk = kQd});
        REQUIRE(old.success);
        const design::CustomDisturbance dm{.Bd = sys.B, .outputs = {0}, .walk = kQd};
        const auto                      filt = design::kalman(sys, design::KalmanNoise{.Q = kQp, .R = Matrix{{1e-6, 0.0}, {0.0, 1e-4}}}, dm);
        const auto                      tg = design::detail::steady_state_target(sys, dm);
        REQUIRE(filt.success);
        REQUIRE(tg.success);
        CHECK(gap(filt.M, old.estimator.M) < 1e-12);
        CHECK(gap(tg.target_d, old.target.target_d) < 1e-12);
        CHECK(gap(tg.target_y_ref, old.target.target_y_ref) < 1e-12);

        //! a force through the plant's G that the sensor also reads through H: B_d = G, C_d = H
        StateSpace<2, 1, 1, double, 1, 1> g{.A = mass_spring().A, .B = mass_spring().B, .C = mass_spring().C};
        g.G = mass_spring().B;
        g.H = Matrix{{0.5}};
        const auto gd = discretize(g, kTs).value();
        const auto filt_g = design::kalman(gd, design::KalmanNoise{.Q = Matrix{{1e-4}}, .R = Matrix{{1e-6}}}, design::PlantDisturbance{.walk = kQd});
        REQUIRE(filt_g.success);
        CHECK(gap(filt_g.sys.A.block<2, 1>(0, 2), gd.G) == 0.0);
        CHECK(gap(filt_g.sys.C.block<1, 1>(0, 2), gd.H) == 0.0);
    }

    TEST_CASE("refusals: an undetectable augment, an output out of range, a continuous plant") {
        //! an output bias on an integrator: rank [A − I, 0; C, I] < NX + ND
        const StateSpace<1, 1, 1, double, 1, 1> integrator{.A = Matrix{{1.0}}, .B = Matrix<1, 1>{{kTs}}, .C = Matrix{{1.0}}, .Ts = kTs};
        const auto                              undetectable = design::kalman(integrator, design::KalmanNoise{.Q = Matrix{{1e-4}}, .R = Matrix{{1e-6}}}, design::OutputDisturbance{.walk = kQd});
        CHECK(undetectable.status == design::DesignStatus::not_detectable);
        CHECK(design::kalman(integrator, design::KalmanNoise{.Q = Matrix{{1e-4}}, .R = Matrix{{1e-6}}}, design::InputDisturbance{.walk = kQd}).success);

        CHECK(design::detail::steady_state_target(kPlantD, design::InputDisturbance{{1}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::kalman(mass_spring(), design::KalmanNoise{.Q = kQp, .R = kRn}, design::InputDisturbance{.walk = kQd}).status == design::DesignStatus::invalid_sample_time);
    }
}

TEST_SUITE("FixedGainObserver and SteadyStateTarget") {
    TEST_CASE("the disturbance model sets the noise's disturbance count, so the noise is a braced list") {
        const auto braced = design::kalman(kPlantD, design::KalmanNoise{.Q = kQp, .R = kRn}, design::InputDisturbance{.walk = kQd});
        const auto typed = design::kalman(kPlantD, design::KalmanNoise{.Q = kQp, .R = kRn}, design::InputDisturbance{.walk = kQd});
        REQUIRE(braced.success);
        CHECK(within_ulps(braced.M, typed.M, 64.0)); // two calls of one design: to rounding
    }

    TEST_CASE("no options: the plain filter, with the input it holds") {
        const auto        res = design::kalman(kPlantD, design::KalmanNoise{.Q = kQp, .R = kRn});
        FixedGainObserver est{res};
        static_assert(sizeof(KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>) > sizeof(est)); // no P, Q, R, G or H
        ColVec    x{0.1, 0.0};
        ColVec<2> ref{};
        ColVec<1> u_held{};
        for (int k = 0; k < 100; ++k) {
            const ColVec<1> u{0.2 * std::sin(0.1 * k)};
            const ColVec<1> y{(kPlantD.C * x)(0, 0)};
            est.update(y);
            ref = ref + res.M * (y - (kPlantD.C * ref + kPlantD.D * u_held)); // the textbook update, the feedthrough on the held input
            est.predict(u);
            ref = kPlantD.A * ref + kPlantD.B * u;
            u_held = u;
            x = kPlantD.A * x + kPlantD.B * u;
        }
        CHECK((est.state_estimate() - ref).norm() <= 1e-14); // not 0: -ffast-math may order the two sides differently
        CHECK((detail::Access::at_command(est) - ref).norm() <= 1e-14);
    }

    TEST_CASE("the deviation observer matches the absolute observer, and anchor shifts the deviation exactly") {
        const auto res = design::kalman(
            kPlantD, design::KalmanNoise{.Q = kQp, .R = kRn}, design::InputDisturbance{.walk = kQd}
        );
        REQUIRE(res.success);
        const detail::SteadyStateTarget target{design::detail::steady_state_target(kPlantD, design::InputDisturbance{})};

        FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double> dev{res};
        FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1}, double>          absf{res};                                                                                                                                                                            // the design on [x; d] as an absolute observer
        static_assert(std::is_same_v<decltype(FixedGainObserver{res}), FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double, detail::HeldObserver<detail::ObserverParts::box | detail::ObserverParts::whitener | detail::ObserverParts::anchor>>>); // with its box, its NIS, and its anchor
        ColVec x{0.05, 0.0};
        ColVec u{0.1};
        for (int k = 0; k < 40; ++k) {
            const ColVec<1> y{(kPlantD.C * x)(0, 0)};
            dev.predict(u);
            absf.predict(u);
            if (k == 16) {
                dev.update(y, u); // an explicit feedthrough input
                absf.update(y, u);
            } else {
                dev.update(y);
                absf.update(y, u);
            }
            CHECK((dev.state_estimate() - lead<2>(absf.state())).norm() < 1e-9);
            CHECK(std::abs(dev.disturbance_estimate() - absf.state()(2)) < 1e-9);
            CHECK((dev.gains() - absf.gains()).norm() == 0.0);
            if (k == 15) {
                const auto xhat = dev.state_estimate();
                const auto dhat = dev.disturbance_estimate();
                const auto p = target.equilibrium(ColVec{0.2}, dhat);
                dev.anchor(p.x, p.u);
                CHECK((dev.state_estimate() - xhat).norm() < 1e-12);
                CHECK(std::abs(dev.disturbance_estimate() - dhat) < 1e-12);
                CHECK((dev.anchor_state() - p.x).norm() == 0.0); // the anchor moved; the estimate did not
            }
            x = kPlantD.A * x + kPlantD.B * u;
            u = ColVec<1>{0.1 * std::sin(0.2 * k)};
        }
    }

    TEST_CASE("the estimator, the target and the gain run the offset-free law's commands, on a delayed plant") {
        const design::KalmanNoise<2, 1> nn{kQp, kRn};
        const auto                      whole = discretize(kPlantD, kTs, design::InputDelay{kTs}).value(); // [x; v(k−1)]
        const design::CustomDisturbance load{.Bd = padded<1>(kPlantD.B), .walk = kQd};                     // the load on the plant, undelayed
        const auto                      old = design::state_feedback(whole, design::LQRCost{.Q = kQ3, .R = kR}, nn, load);
        REQUIRE(old.success);
        LQG                       law{old};
        FixedGainObserver         est{design::kalman(whole, nn, load)};
        detail::SteadyStateTarget target{old.target}; // the target the law holds: its design's res.target
        static_assert(decltype(est)::NXE == 3);
        const Matrix<1, 3> K = old.K; // on the law's model [x; v(k−1)]

        //! the plant with the true delay: the command lands one period late
        ColVec<2>        x{};
        double           sent = 0.0;
        ColVec<1>        u_new{};
        double           worst = 0.0;
        double           scale = 0.0;
        constexpr int    n = 1500;
        constexpr double kForce = 0.5;
        for (int k = 0; k < n; ++k) {
            const ColVec<1> r{((k / 300) % 2 == 0) ? 0.3 : -0.2};
            const ColVec<1> y{(kPlantD.C * x)(0, 0)};
            const double    u_old = law.step(r, y);

            est.predict(u_new);
            est.update(y);
            target.anchor(est, r);
            u_new = est.anchor_input() - (K * lead<3>(detail::Access::at_command(est)));

            worst = std::max(worst, std::abs(u_old - u_new[0]));
            scale = std::max(scale, std::abs(u_old));
            const double force = (k > n / 3) ? kForce : 0.0;
            x = kPlantD.A * x + kPlantD.B * ColVec<1>{sent + force};
            sent = u_old;
        }
        MESSAGE("|Δu| / max |u| = ", worst / scale, ", |d̂ − load| = ", std::abs(est.disturbance_estimate() - kForce));
        CHECK(worst <= 1e-12 * scale);
        CHECK(std::abs(x[0] - 0.3) < 1e-3); // offset-free under the load
        CHECK(std::abs(est.disturbance_estimate() - law.disturbance_estimate()) < 1e-9);
        CHECK(std::abs(est.disturbance_estimate() - kForce) < 1e-3); // B_d = B: d̂ is the force
    }

    TEST_CASE("the target from r alone, and with a disturbance about a reference point") {
        const detail::SteadyStateTarget target{design::detail::steady_state_target(kPlantD, design::TrackedOutputs{})};
        const auto                      p = target.equilibrium(ColVec{0.3});
        CHECK(std::abs((kPlantD.C * p.x)(0, 0) - 0.3) < 1e-12);
        CHECK((kPlantD.A * p.x + kPlantD.B * p.u - p.x).norm() < 1e-12); // a steady state

        const detail::SteadyStateTarget with_d{design::detail::steady_state_target(kPlantD, design::InputDisturbance{})};
        const auto                      q = with_d.equilibrium(ColVec{0.3}, ColVec{0.1});
        CHECK((kPlantD.A * q.x + kPlantD.B * (q.u + ColVec{0.1}) - q.x).norm() < 1e-12); // the input cancels the load
        CHECK(std::abs((kPlantD.C * q.x)(0, 0) - 0.3) < 1e-12);
    }
}

namespace {

/// Two coupled masses with four readings: both positions read locally (rows 0, 1) and by the
/// motor encoders (rows 2, 3, with a little of the speed). Force on each mass.
constexpr StateSpace<4, 2, 4, double, 4, 4> four_readings() {
    StateSpace<4, 2, 4, double, 4, 4> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = -5.0;
    s.A(1, 1) = -0.4;
    s.A(1, 2) = 4.0;
    s.A(2, 3) = 1.0;
    s.A(3, 0) = 4.0;
    s.A(3, 2) = -6.0;
    s.A(3, 3) = -0.3;
    s.B(1, 0) = 1.0;
    s.B(3, 1) = 1.0;
    s.C(0, 0) = 1.0;
    s.C(1, 2) = 1.0;
    s.C(2, 0) = 1.0;
    s.C(2, 1) = 0.1;
    s.C(3, 2) = 1.0;
    s.C(3, 3) = 0.05;
    return s; // G = I, H = I by default
}

/**
 * The textbook offset-free law (test oracle): the steady-state gain on the absolute [x; d], the
 * target for r under d̂ about the reference point (x*, u*), and u = u_t + u* − K·(x̂ − x_t − x*).
 * An LQG with a disturbance model runs the same filter in deviations from that target instead, carrying the
 * reference point's motion between anchors; in exact arithmetic the two are one.
 */
template<size_t NXK, size_t NU, size_t NY, size_t NW, size_t NV, size_t ND, size_t NZ>
struct TextbookLaw {
    static constexpr size_t NX = NXK - ND;

    FixedGainObserver<ObserverShape{.nx = NXK, .nu = NU, .ny = NY}, double> kf;
    detail::SteadyStateTarget<NX, NU, ND, NZ, double>                       target;
    Matrix<NU, NX>                                                          K;

    TextbookLaw(const design::KalmanResult<ObserverShape{.nx = NXK, .nu = NU, .ny = NY, .nw = NW, .nv = NV, .nd = ND}, double>& kalman, const detail::SteadyStateTargetResult<NX, NU, ND, NZ, double>& tg, const Matrix<NU, NX>& K_)
        : kf(kalman), target(tg), K(K_) {}

    /// One tick: the filter on the input the plant held over the last period (and holds now), then the target and the gain.
    ColVec<NU> step(const ColVec<NU>& u_applied, const ColVec<NZ>& r, const ColVec<NX>& x_ref, const ColVec<NU>& u_ref, const ColVec<NY>& y) {
        kf.predict(u_applied);
        kf.update(y, u_applied);
        const auto p = target.equilibrium(r, disturbance_estimate());
        return ColVec<NU>(p.u + u_ref - (K * ColVec<NX>(state_estimate() - p.x - x_ref)));
    }

    ColVec<NX> state_estimate() const { return lead<NX>(kf.state()); }

    ColVec<ND> disturbance_estimate() const {
        ColVec<ND> d{};
        for (size_t i = 0; i < ND; ++i) {
            d(i) = kf.state()(NX + i);
        }
        return d;
    }
};

/// The textbook law of an offset-free design result: its filter, target and gain.
template<LqShape S, ObserverShape SK>
    requires(S == LqShape{.nx = S.nx, .nu = SK.nu, .ny = SK.ny, .nz = S.nz, .nd = SK.nd} && SK == ObserverShape{.nx = SK.nx, .nu = SK.nu, .ny = SK.ny, .nw = SK.nw, .nv = SK.nv, .nd = SK.nd})
auto textbook_law(const design::StateFeedbackResult<S, double, design::KalmanResult<SK, double>>& art) {
    static_assert(SK.nx == S.nx + SK.nd, "The filter's model is the law's, then the disturbance.");
    return TextbookLaw<SK.nx, SK.nu, SK.ny, SK.nw, SK.nv, SK.nd, S.nz>{art.estimator, art.target, art.K};
}

/// The worst gap over a run, relative to the largest value seen.
struct Gap {
    double worst = 0.0;
    double scale = 0.0;
    template<typename A, typename B>
    void add(const A& a, const B& b) {
        worst = std::max(worst, (a - b).norm());
        scale = std::max(scale, b.norm());
    }
    [[nodiscard]] double relative() const { return worst / std::max(scale, 1e-300); }
};

/// The true plant: a model run exactly, with a load at its inputs.
template<size_t N>
struct Truth {
    StateSpace<N, 2, 4, double, 4, 4> m{};
    ColVec<N>                         x{};
    ColVec<4>                         y(const ColVec<2>& u) const { return (m.C * x) + (m.D * u); }
    void                              step(const ColVec<2>& u, const ColVec<2>& load) { x = (m.A * x) + (m.B * ColVec<2>(u + load)); }
};

const Matrix<4, 4> kQn4 = Matrix<4, 4>::identity() * 1e-4;
const Matrix       kRn4{{1e-6, 0.0, 0.0, 0.0}, {0.0, 1e-6, 0.0, 0.0}, {0.0, 0.0, 1e-5, 0.0}, {0.0, 0.0, 0.0, 1e-5}};
const Matrix<2, 2> kQd2 = Matrix<2, 2>::identity() * 1e-2;
const Matrix       kQ4{{1e3, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1e3, 0.0}, {0.0, 0.0, 0.0, 0.0}};
const Matrix<6, 6> kQ6 = [] {
    Matrix<6, 6> q{}; // kQ4 on [x; v(k−1)], the delay states unweighted
    q.block<4, 4>(0, 0) = kQ4;
    return q;
}();
const Matrix<2, 2> kR2 = Matrix<2, 2>::identity() * 1e-3;

} // namespace

TEST_SUITE("FixedGainObserver: the anchored law against the textbook form") {
    TEST_CASE("an input delay and a load at both inputs: the textbook law's estimates and commands") {
        //! The corexy shape: the commands one period late, a load at both inputs; the model is the plant with its delay states
        auto plant = discretize(four_readings(), kTs).value();
        plant.G = Matrix<4, 4>::identity();
        const auto                      whole = discretize(plant, kTs, design::InputDelay{kTs}).value(); // [x; v(k−1)]
        const design::CustomDisturbance load_model{.Bd = padded<2>(plant.B), .outputs = {0, 1}, .walk = kQd2};
        const auto                      art = design::state_feedback(whole, design::LQRCost{.Q = kQ6, .R = kR2}, design::KalmanNoise{kQn4, kRn4}, load_model);
        REQUIRE(art.success);
        LQG law{art};
        static_assert(decltype(law.estimator)::NXE == 6 && decltype(law.disturbance_estimate())::rows() == 2);
        auto oracle = textbook_law(art);

        //! the truth: the delay-state form, built apart from discretize; the load enters with the command
        Truth<6>      t{test::delay_state_form<1>(four_readings(), kTs, kTs)};
        const ColVec  load{0.3, -0.2};
        ColVec<2>     u{};
        Gap           du;
        Gap           dx;
        Gap           dd;
        constexpr int n = 600;
        for (int k = 0; k < n; ++k) {
            const ColVec<2> r{((k / 150) % 2 == 0) ? 0.2 : -0.1, 0.05 * std::sin(0.02 * k)};
            const ColVec<4> y = t.y(u);
            const ColVec<2> u_law = law.step(r, y);
            const ColVec<2> u_book = oracle.step(u, r, ColVec<6>{}, ColVec<2>{}, y);

            du.add(u_law, u_book);
            dx.add(law.state_estimate(), oracle.state_estimate());
            dd.add(law.disturbance_estimate(), oracle.disturbance_estimate());
            u = u_law;
            t.step(u, (k > n / 3) ? load : ColVec<2>{});
        }
        MESSAGE("commands ", du.relative(), ", estimate (delay states included) ", dx.relative(), ", disturbance ", dd.relative(), ", |d̂ − load| ", (law.disturbance_estimate() - load).norm());
        CHECK(du.relative() < 1e-12);
        CHECK(dx.relative() < 1e-12);
        CHECK(dd.relative() < 1e-12);
        CHECK((law.disturbance_estimate() - load).norm() < 1e-3); // B_d = Γ on the plant: d̂ is the load
        CHECK(t.x.norm() < 1.0);                                  // the loop held
    }

    TEST_CASE("feedthrough, an input disturbance, no input delay, about a moving reference point") {
        //! The anchor drifts with the reference point, which is no trajectory of the model
        auto pc = four_readings();
        pc.D(2, 0) = 0.2;
        pc.D(0, 1) = 0.1;
        auto plant = discretize(pc, kTs).value();
        plant.G = Matrix<4, 4>::identity();
        const auto art = design::state_feedback(plant, design::LQRCost{.Q = kQ4, .R = kR2}, design::KalmanNoise{kQn4, kRn4}, design::InputDisturbance{.outputs = {0, 1}, .walk = kQd2});
        REQUIRE(art.success);
        LQG  law{art};
        auto oracle = textbook_law(art);

        Truth<4>      t{plant};
        ColVec<2>     u{};
        Gap           du;
        Gap           dx;
        constexpr int n = 400;
        for (int k = 0; k < n; ++k) {
            const double    s = 0.1 * std::sin(0.5 * k * kTs);
            const double    c = 0.05 * std::cos(0.5 * k * kTs);
            const ColVec<4> x_ref{s, c, -s, -c};
            const ColVec<2> u_ref{s, -2.0 * s};
            const ColVec<4> y = t.y(u);
            const ColVec<2> u_law = law.step({}, x_ref, u_ref, y);
            const ColVec<2> u_book = oracle.step(u, ColVec<2>{}, x_ref, u_ref, y);

            du.add(u_law, u_book);
            dx.add(law.state_estimate(), oracle.state_estimate());
            u = u_law;
            t.step(u, (k > n / 3) ? ColVec{0.2, 0.1} : ColVec<2>{});
        }
        MESSAGE("commands ", du.relative(), ", estimate ", dx.relative());
        CHECK(du.relative() < 1e-12);
        CHECK(dx.relative() < 1e-12);
        CHECK(t.x.norm() < 1.0); // the loop held
    }

    TEST_CASE("no disturbance, a fraction of a period of input delay: the delay state known, the plant's estimate the undelayed filter's") {
        constexpr double theta = 0.6 * kTs;
        auto             whole = discretize(four_readings(), kTs, design::InputDelay{theta}).value(); // [x; v(k−1)], the hold split at θ
        whole.G = padded<2>(Matrix<4, 4>::identity());                                                // the process noise on the plant's states
        const auto art = design::state_feedback(whole, design::LQRCost{.Q = kQ6, .R = kR2}, design::KalmanNoise{.Q = kQn4, .R = kRn4});
        REQUIRE(art.success);
        LQG law{art};

        //! The oracle: the plain filter on the undelayed plant, fed what the plant receives over each
        //! period, Γ₀u(k) + Γ₁u(k−1), with Γ₀, Γ₁ from the delay-state form (built apart from discretize)
        auto plant = discretize(four_readings(), kTs).value();
        plant.G = Matrix<4, 4>::identity();
        const auto plain = design::kalman(plant, design::KalmanNoise{.Q = kQn4, .R = kRn4});
        REQUIRE(plain.success);
        const auto         truth = test::delay_state_form<1>(four_readings(), kTs, theta);
        const Matrix<4, 2> gamma0 = truth.B.block<4, 2>(0, 0);
        const Matrix<4, 2> gamma1 = truth.A.block<4, 2>(0, 4);

        Truth<6>      t{truth, ColVec{0.1, 0.0, -0.1, 0.0, 0.0, 0.0}};
        ColVec<4>     x_book{};
        ColVec<2>     u{};        // u(k−1)
        ColVec<2>     u_before{}; // u(k−2)
        Gap           dx;
        Gap           dv;
        constexpr int n = 300;
        for (int k = 0; k < n; ++k) {
            const ColVec<4> y = t.y(u);
            const ColVec<2> u_law = law.step(y);
            x_book = (plain.sys.A * x_book) + (gamma0 * u) + (gamma1 * u_before);
            x_book = x_book + (plain.M * (y - (plain.sys.C * x_book)));

            const ColVec<6> est = law.state_estimate();
            dx.add(lead<4>(est), x_book);
            dv.add(ColVec<2>{est(4), est(5)}, u); // the delay state: the command sent last period
            u_before = u;
            u = u_law;
            t.step(u, ColVec<2>{});
        }
        MESSAGE("plant estimate ", dx.relative(), ", delay state ", dv.relative());
        CHECK(dx.relative() < 1e-12);
        CHECK(dv.relative() < 1e-12);
        CHECK(std::abs(t.x[0]) < 1e-3); // regulated
    }
}

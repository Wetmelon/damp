// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The limits of the LQ laws: the ActuatorLimits clamp the command control returns, an ActuatorRateLimits its
// move (a rate per second, times T_s a tick), the IntegralAction's limits the integral state. The oracle for each is the same design without limits, clamped outside the law and
// told with back_calculate: the two are one tick, on every runtime, so the integrators hold against
// the law's own clamp and a filter or the delay states move on the input that went out.

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;
constexpr double kLimit = 1.05; // just above the input that holds r = 1 (k·r = 1)

/// A mass on a spring and a damper: position, speed; force in; position out. Noise on both states and the reading.
constexpr StateSpace<2, 1, 1, double, 2, 1> plant() {
    return {
        .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0}},
        .G = Matrix<2, 2>::identity(),
        .H = Matrix<1, 1>::identity(),
    };
}

constexpr Matrix                     Q{{10.0, 0.0}, {0.0, 1.0}};
constexpr design::KalmanNoise<2, 1>  kNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = Matrix{{1e-4}}};
constexpr design::LQRCost<2, 1>      kFree{.Q = Q, .R = 1.0};
constexpr design::ActuatorLimits     kBound{.lower = {-kLimit}, .upper = {kLimit}};
constexpr design::IntegralAction     kIntegral{.Q = 80.0};
constexpr design::SetpointWeights    kIntegralAlone{.b = 0.0};                               // no feedforward, as the clamps are tested on what the integrators ask; on
constexpr double                     kStep = 0.002;                                          // a move limit that binds on a step of r, a tick: 0.2 a second
constexpr design::ActuatorRateLimits kRate{.lower = {-kStep / kTs}, .upper = {kStep / kTs}}; // per second

// The weights have no integrators to weight or limit, and no limits; the integral action carries its own.
template<typename C>
concept integral_fields = requires(C c) {
    c.Q_integral;
    c.integral;
};
template<typename C>
concept integral_action_fields = requires(C c) {
    c.Q;
    c.integral_max;
};
static_assert(!integral_fields<design::LQRCost<2, 1>> && !integral_action_fields<design::LQRCost<2, 1>>);
static_assert(integral_action_fields<design::IntegralAction<double>>);

/**
 * Run @p bounded (its design carries the ActuatorLimits) and @p clamped (the same design without, clamped
 * outside and told with back_calculate), each on its own copy of @p model from rest.
 * @return the largest gap between their commands, relative to the limit; @p saturated counts the
 *         ticks the bounded law sat on its limit, @p y_end its output at the end
 */
template<size_t NXM, typename T, typename A, typename B, typename Feed, typename Control>
T gap(const StateSpace<NXM, 1, 1, T>& model, A& bounded, B& clamped, Feed feed, Control control, int& saturated, T& y_end) {
    const T        lim = static_cast<T>(kLimit);
    ColVec<NXM, T> za{};
    ColVec<NXM, T> zb{};
    T              worst{0};
    saturated = 0;
    for (int k = 0; k < 1500; ++k) {
        feed(bounded, za);
        feed(clamped, zb);
        const ColVec<1, T> ua = control(bounded);
        const ColVec<1, T> ub{damp::clamp(control(clamped), -lim, lim)};
        clamped.back_calculate(ub);
        bounded.predict();
        clamped.predict();
        saturated += (damp::abs(ua(0)) >= lim) ? 1 : 0;
        worst = damp::max(worst, damp::abs(ua(0) - ub(0)));
        CHECK(damp::abs(ua(0)) <= lim);
        za = ColVec<NXM, T>((model.A * za) + (model.B * ua));
        zb = ColVec<NXM, T>((model.A * zb) + (model.B * ub));
    }
    y_end = (model.C * za)(0, 0);
    return worst / lim;
}

/**
 * Run @p rated (its design carries kRate) and @p outside (the same design without, its command's
 * move clamped outside and told with back_calculate), each on its own copy of @p model from rest,
 * toward r = 1.
 * @return the largest gap between their commands; @p bound counts the ticks the clamp bound, @p y_end
 *         the rated loop's output at the end
 */
template<size_t NXM, typename T, typename A, typename B, typename Feed>
T slew_gap(const StateSpace<NXM, 1, 1, T>& model, A& rated, B& outside, Feed feed, int& bound, T& y_end) {
    const T        step = static_cast<T>(kStep);
    ColVec<NXM, T> za{};
    ColVec<NXM, T> zb{};
    T              prev{0}; // the base of the first move: 0, as an MPC's held input
    T              last{0}; // the rated law's own
    T              worst{0};
    bound = 0;
    for (int k = 0; k < 3000; ++k) {
        feed(rated, za);
        feed(outside, zb);
        const ColVec<1, T> ua = rated.control(ColVec<1, T>{T{1}});
        const T            asked = outside.control(ColVec<1, T>{T{1}});
        const ColVec<1, T> ub{damp::clamp(asked, prev - step, prev + step)};
        outside.back_calculate(ub);
        rated.predict();
        outside.predict();
        bound += (ub(0) != asked) ? 1 : 0;
        CHECK(damp::abs(ua(0) - last) <= step + (T{4} * eps<T>() * (damp::abs(last) + step))); // never more than the limit from its last command, to the rounding of the sum
        last = ua(0);
        worst = damp::max(worst, damp::abs(ua(0) - ub(0)));
        prev = ub(0);
        za = ColVec<NXM, T>((model.A * za) + (model.B * ua));
        zb = ColVec<NXM, T>((model.A * zb) + (model.B * ub));
    }
    y_end = (model.C * za)(0, 0);
    return worst;
}

/// The LQI with kBound that takes the whole excess back each tick (back-calculation at T_t = Ts).
constexpr auto kTracked = design::state_feedback(plant(), kTs, kFree, kBound, design::IntegralAction{.Q = 80.0}, design::AntiWindup{.tracking_time = kTs});
static_assert(kTracked.success);

constexpr double kMax = damp::numeric_limits<double>::max(); // an unbounded end

/// Two first-order channels, each input on its own state, each state leaking into the other's: an integrator on each output, the first input alone limited (#393).
constexpr StateSpace<2, 2, 2> coupled() {
    return {.A = Matrix{{-1.0, 0.3}, {0.2, -1.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
}
constexpr design::LQRCost<2, 2>  kCoupledCost{.Q = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .R = Matrix{{0.1, 0.0}, {0.0, 0.1}}};
constexpr design::ActuatorLimits kFirstBound{.lower = {-1.0, -kMax}, .upper = {1.0, kMax}};
constexpr design::IntegralAction kCoupledIntegral{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}};
constexpr design::AntiWindup     kCoupledUnwind{.tracking_time = 0.05};
constexpr auto                   kCoupledHeld = design::state_feedback(coupled(), kTs, kCoupledCost, kFirstBound, kCoupledIntegral, kIntegralAlone);
constexpr auto                   kCoupledTracked = design::state_feedback(coupled(), kTs, kCoupledCost, kFirstBound, kCoupledIntegral, kIntegralAlone, kCoupledUnwind);
static_assert(kCoupledHeld.success && kCoupledTracked.success);
/// coupled() with each integrator paired with its own channel's input (#418): conditional integration, then back-calculation.
constexpr design::IntegralAction kCoupledPairing{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}, .paired_inputs = {0, 1}};
constexpr auto                   kCoupledPaired = design::state_feedback(coupled(), kTs, kCoupledCost, kFirstBound, kCoupledPairing, kIntegralAlone);
constexpr auto                   kCoupledPairedTracked = design::state_feedback(coupled(), kTs, kCoupledCost, kFirstBound, kCoupledPairing, kIntegralAlone, kCoupledUnwind);
static_assert(kCoupledPaired.success && kCoupledPairedTracked.success);

/// Three such channels, each leaking into the others: the first input on its box, the second on a move limit, the third free.
constexpr StateSpace<3, 3, 3> three_channels() {
    return {
        .A = Matrix{{-1.0, 0.2, 0.1}, {0.1, -1.0, 0.2}, {0.2, 0.1, -1.0}},
        .B = Matrix<3, 3>::identity(),
        .C = Matrix<3, 3>::identity(),
    };
}
constexpr double kMove = 0.5; // the second input's move a tick
constexpr auto   kThree = design::state_feedback(
    three_channels(), kTs, design::LQRCost<3, 3>{.Q = Matrix<3, 3>::identity(), .R = Matrix<3, 3>::identity() * 0.1}, design::IntegralAction{.Q = Matrix<3, 3>::identity() * 10.0}, design::SetpointWeights{.b = 0.0},
    design::ActuatorLimits{.lower = {-1.0, -kMax, -kMax}, .upper = {1.0, kMax, kMax}}, design::ActuatorRateLimits{.lower = {-kMax, -kMove / kTs, -kMax}, .upper = {kMax, kMove / kTs, kMax}}
);
static_assert(kThree.success);

/// One integrator on the position and two forces, the second at half the leverage (NI < NU): the first force limited.
constexpr StateSpace<2, 2, 1> two_forces() {
    return {.A = Matrix{{0.0, 1.0}, {-1.0, -0.5}}, .B = Matrix{{0.0, 0.0}, {1.0, 0.5}}, .C = Matrix{{1.0, 0.0}}};
}
constexpr auto kTwoForces = design::state_feedback(
    two_forces(), kTs, design::LQRCost<2, 2>{.Q = Q, .R = Matrix<2, 2>::identity()}, kIntegral, kIntegralAlone, design::ActuatorLimits{.lower = {-0.2, -kMax}, .upper = {0.2, kMax}}
);
static_assert(kTwoForces.success);

/// coupled() under a given gain whose integrators drive both inputs nearly alike, ∂u/∂ξ = ½·[1.001 0.999; 0.999 1.001] (cond 1000), and no state feedback: both inputs limited.
constexpr auto kNearlyAlike = design::state_feedback(
    coupled(), kTs, design::Gain{.K = Matrix{{0.0, 0.0, -0.5005, -0.4995}, {0.0, 0.0, -0.4995, -0.5005}}}, kCoupledIntegral, kIntegralAlone, design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}}
);
static_assert(kNearlyAlike.success);

/// ∂u/∂ξ of @p K, NI integrators after the plant's NX states: −K's last NI columns.
template<size_t NI, size_t NU, size_t NK, typename T>
Matrix<NU, NI, T> du_dxi_of(const Matrix<NU, NK, T>& K) {
    Matrix<NU, NI, T> J{};
    for (size_t j = 0; j < NU; ++j) {
        for (size_t i = 0; i < NI; ++i) {
            J(j, i) = -K(j, NK - NI + i);
        }
    }
    return J;
}

/**
 * One tick of @p law from ξ = @p xi at the state @p x toward @p r, with the clamps the law meets:
 * the push of the integrators' whole step on each input, p = ∂u/∂ξ·h·e, the excess of each input
 * (the applied less the asked) and the push the integrators' move made, ∂u/∂ξ·Δξ.
 */
template<typename T, size_t NI, size_t NU, size_t NX, typename Law>
damp::array<ColVec<NU, T>, 3> one_tick(Law& law, const Matrix<NU, NI, T>& J, const ColVec<NI, T>& xi, const ColVec<NX, T>& x, const ColVec<NI, T>& r) {
    law.integral.xi = xi;
    law.update(x);
    const ColVec<NU, T> u = law.control(r);
    const ColVec<NU, T> push = J * ColVec<NI, T>(law.integral.e * static_cast<T>(kTs));
    const ColVec<NU, T> excess = u - law.integral.asked;
    law.predict();
    return {push, excess, ColVec<NU, T>(J * ColVec<NI, T>(law.integral.xi - xi))};
}

/** @brief What conditional integration leaves of the push @p p on an input past its clamp by @p excess: p plus the excess, between 0 and p. */
template<typename T>
T push_left(T p, T excess) {
    return (p > T{0}) ? damp::clamp(p + excess, T{0}, p) : damp::clamp(p + excess, p, T{0});
}

/**
 * @brief The errors r − y of @p law on coupled(), sampled at kTs, from rest toward @p r, after 8000
 *        ticks; with @p late, r₁ is 0 until the first input has sat on its limit for 30 s.
 */
template<typename T, typename Law>
ColVec<2, T> coupled_errors(Law& law, const ColVec<2, T>& r, bool late) {
    const auto            d = discretize(coupled(), kTs).value();
    const Matrix<2, 2, T> A = damp::as<T>(d.A);
    const Matrix<2, 2, T> B = damp::as<T>(d.B);
    ColVec<2, T>          x{};
    for (int k = 0; k < 8000; ++k) {
        const ColVec<2, T> rk{r(0), (late && k < 3000) ? T{0} : r(1)};
        const ColVec<2, T> u = law.step(rk, x);
        x = ColVec<2, T>((A * x) + (B * u));
    }
    return ColVec<2, T>(r - x);
}

/// A few hundred ticks of a closed loop keep a rounding difference near its size: well under this.
template<typename T>
constexpr T tol = T{1024} * eps<T>();

template<typename T>
StateSpace<2, 1, 1, T> sampled() {
    const auto d = discretize(plant(), kTs).value();
    return {.A = damp::as<T>(d.A), .B = damp::as<T>(d.B), .C = damp::as<T>(d.C), .Ts = static_cast<T>(kTs)};
}

} // namespace

TEST_SUITE("LQ limits") {
    TEST_CASE_TEMPLATE("LQR: control returns the command clamped into its ActuatorLimits, and no limit is no clamp", T, float, double) {
        const auto free = design::state_feedback(plant(), kTs, kFree);
        const auto bound = design::state_feedback(plant(), kTs, kFree, kBound);
        REQUIRE(free.success);
        REQUIRE(bound.success);
        CHECK((bound.K - free.K).norm() <= 4.0 * eps<double>() * free.K.norm()); // a limit is the runtime's: the gain is the same
        LQR                law{damp::as<T>(bound)};
        LQR                open{damp::as<T>(free)};
        const ColVec<2, T> far{T{100}, T{-40}};
        const ColVec<2, T> near{static_cast<T>(0.01), T{0}};
        law.update(far);
        open.update(far);
        const T u_far = open.control();
        REQUIRE(damp::abs(u_far) > static_cast<T>(kLimit));
        CHECK(law.control() == ((u_far > T{0}) ? static_cast<T>(kLimit) : -static_cast<T>(kLimit)));
        law.update(near);
        open.update(near);
        const T u_near = open.control();
        CHECK(damp::abs(law.control() - u_near) <= T{4} * eps<T>() * damp::abs(u_near)); // inside the box: the law itself

        // A rail that moves is set at run time.
        auto lim = law.actuator_limits();
        CHECK(lim.upper[0] == static_cast<T>(kLimit));
        lim = {.lower = T{-5}, .upper = T{5}};
        REQUIRE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == T{5});
        law.update(far);
        CHECK(damp::abs(law.control()) == T{5});
    }

    TEST_CASE_TEMPLATE("LQI with ActuatorLimits is the law clamped outside with back_calculate: the integrator holds against its own clamp", T, float, double) {
        const auto bound = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone);
        const auto free = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone);
        REQUIRE(bound.success);
        LQI  bounded{damp::as<T>(bound)};
        LQI  clamped{damp::as<T>(free)};
        int  saturated = 0;
        T    y{0};
        auto feed = [](auto& law, const ColVec<2, T>& z) { law.update(z); };
        auto control = [](auto& law) { return law.control(ColVec<1, T>{T{1}}); };
        CHECK(gap(sampled<T>(), bounded, clamped, feed, control, saturated, y) <= tol<T>);
        CHECK(saturated > 10); // the step drives it onto the limit
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("LQI with an InputDelay: the delay states hold the clamped command", T, float, double) {
        const design::InputDelay<2> late{0.014};
        const auto                  bound = design::state_feedback(plant(), kTs, kFree, kBound, late, kIntegral, kIntegralAlone);
        const auto                  free = design::state_feedback(plant(), kTs, kFree, late, kIntegral, kIntegralAlone);
        REQUIRE(bound.success);
        const auto       d = discretize(plant(), kTs, late).value();
        const StateSpace model{.A = damp::as<T>(d.A), .B = damp::as<T>(d.B), .C = damp::as<T>(d.C), .Ts = static_cast<T>(kTs)};
        LQI              bounded{damp::as<T>(bound)};
        LQI              clamped{damp::as<T>(free)};
        int              saturated = 0;
        T                y{0};
        auto             feed = [](auto& law, const ColVec<4, T>& z) { law.update(ColVec<2, T>{z(0), z(1)}); };
        auto             control = [](auto& law) { return law.control(ColVec<1, T>{T{1}}); };
        CHECK(gap(model, bounded, clamped, feed, control, saturated, y) <= tol<T>);
        CHECK(saturated > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE_TEMPLATE("LQGI and an LQG with a disturbance model, with ActuatorLimits: the filter predicts with the clamped command", T, float, double) {
        auto feed = [](auto& law, const ColVec<2, T>& z) { law.update(ColVec<1, T>{z(0)}); };
        auto control = [](auto& law) { return law.control(ColVec<1, T>{T{1}}); };
        int  saturated = 0;
        T    y{0};

        const auto bound = design::state_feedback(plant(), kTs, kFree, kBound, kNoise, kIntegral, kIntegralAlone);
        const auto free = design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone);
        REQUIRE(bound.success);
        LQGI bounded{damp::as<T>(bound)};
        LQGI clamped{damp::as<T>(free)};
        CHECK(gap(sampled<T>(), bounded, clamped, feed, control, saturated, y) <= tol<T>);
        CHECK(saturated > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));

        const design::KalmanNoise<2, 1> noise{.Q = kNoise.Q, .R = kNoise.R};
        const auto                      of_bound = design::state_feedback(plant(), kTs, kFree, kBound, noise, design::InputDisturbance{.walk = 1.0});
        const auto                      of_free = design::state_feedback(plant(), kTs, kFree, noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(of_bound.success);
        LQG of_bounded{damp::as<T>(of_bound)};
        LQG of_clamped{damp::as<T>(of_free)};
        CHECK(gap(sampled<T>(), of_bounded, of_clamped, feed, control, saturated, y) <= tol<T>);
        CHECK(saturated > 0);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));

        const auto lqg_bound = design::state_feedback(plant(), kTs, kFree, kBound, kNoise);
        REQUIRE(lqg_bound.success);
        LQG regulator{damp::as<T>(lqg_bound)};
        regulator.update(ColVec<1, T>{T{100}});
        const T u = regulator.control();
        CHECK(damp::abs(u) == static_cast<T>(kLimit));
        CHECK(regulator.last_command() == u); // what predict moves the filter on

        // The LQG is its halves: the regulator's gain and limits, the filter's gain.
        CHECK(lqg_bound.limits.actuator.upper(0) == kLimit);
        CHECK(within_ulps(lqg_bound.K, design::state_feedback(plant(), kTs, kFree, kBound).K, 64.0)); // two instantiations of one design: to rounding
        CHECK(within_ulps(lqg_bound.estimator.M, design::kalman(plant(), kTs, kNoise).M, 64.0));
    }

    TEST_CASE_TEMPLATE("IntegralLimits hold the integrator at the hand formula, ξ = s/|K_ξ| for a share s of u, and move at run time", T, float, double) {
        const auto   free = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone);
        const double J = -free.K(0, 2); // ∂u/∂ξ > 0: the bounds on ξ this test gave, −0.02 and 0.05, are a share of J times them
        REQUIRE(J > 0.0);
        const auto res = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone, design::IntegralLimits{.lower = -0.02 * J, .upper = 0.05 * J});
        REQUIRE(res.success);
        CHECK(res.K == free.K); // the gain is the same with or without them
        LQI        law{damp::as<T>(res)};
        const auto hold = [&](T r) { // the plant held at rest: a constant error
            for (int k = 0; k < 2000; ++k) {
                law.update(ColVec<2, T>{});
                static_cast<void>(law.control(ColVec<1, T>{r}));
                law.predict();
            }
            return law.integral.xi(0);
        };
        CHECK(within_ulps(hold(T{1}), static_cast<T>(0.05), 4.0));
        CHECK(within_ulps(hold(T{-1}), static_cast<T>(-0.02), 4.0));
        auto lim = law.integral_limits();
        lim.lower = static_cast<T>(-0.5 * J);
        REQUIRE(law.set_limits(lim));
        CHECK(within_ulps(hold(T{-1}), static_cast<T>(-0.5), 4.0));
    }

    TEST_CASE_TEMPLATE("the disturbance limit clamps an LQG's disturbance estimate, and moves at run time", T, float, double) {
        const design::KalmanNoise<2, 1> noise{.Q = kNoise.Q, .R = kNoise.R};
        const auto                      res = design::state_feedback(plant(), kTs, kFree, noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(res.success);
        LQG          law{damp::as<T>(res)};
        const auto   model = sampled<T>();
        const T      load = static_cast<T>(0.5); // on the input, the plant held at r = 0 against it
        ColVec<2, T> x{};
        const auto   hold = [&]() {
            T worst{0};
            for (int k = 0; k < 3000; ++k) {
                law.update(ColVec<1, T>((model.C * x)));
                const ColVec<1, T> u = law.control(ColVec<1, T>{});
                law.predict();
                x = ColVec<2, T>((model.A * x) + (model.B * ColVec<1, T>(u + ColVec<1, T>{load})));
                worst = damp::max(worst, damp::abs(law.disturbance_estimate()));
            }
            return worst;
        };
        auto lim = law.disturbance_limits();
        lim = {.lower = static_cast<T>(-0.2), .upper = static_cast<T>(0.2)};
        REQUIRE(law.set_limits(lim));
        CHECK(hold() <= static_cast<T>(0.2));
        CHECK(law.disturbance_estimate() == static_cast<T>(0.2));
        lim.upper = T{1};
        REQUIRE(law.set_limits(lim));
        static_cast<void>(hold());
        CHECK(static_cast<double>(law.disturbance_estimate()) == doctest::Approx(0.5).epsilon(1e-3));
        CHECK(static_cast<double>((model.C * x)(0, 0)) == doctest::Approx(0.0).epsilon(1e-3)); // offset-free again
    }

    TEST_CASE_TEMPLATE("a StateLimits is the outer terms' demand clamped outside with back_calculate", T, float, double) {
        // Read as a cascade on the speed: position and the integral ask for a speed, at most 0.3. The
        // oracle is the same law with the clamp outside it, as a hand-written cascade limit would be.
        // A mass on a damper: no input holds it anywhere, so the demand is 0 at rest (with a spring the
        // outer terms would carry its force).
        constexpr StateSpace mass{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        const auto           res = design::state_feedback(mass, kTs, kFree, kIntegral, kIntegralAlone);
        REQUIRE(res.success);
        LQI     bounded{damp::as<T>(res)};
        LQI     clamped{damp::as<T>(res)};
        const T lim = static_cast<T>(0.3);
        REQUIRE(bounded.set_limits(design::StateLimits{.states = {1}, .outer = {0, 2}, .lower = -lim, .upper = lim})); // the position and the integrator
        const auto&        K = clamped.K;                                                                              // [p, v, ξ]
        const auto         d = discretize(mass, kTs).value();
        const auto         model = StateSpace{.A = damp::as<T>(d.A), .B = damp::as<T>(d.B), .C = damp::as<T>(d.C), .Ts = static_cast<T>(kTs)};
        const ColVec<1, T> r{T{5}};
        ColVec<2, T>       xa{};
        ColVec<2, T>       xb{};
        T                  worst{0};
        T                  worst_free_demand{0};
        int                limited = 0;
        for (int k = 0; k < 3000; ++k) {
            bounded.update(xa);
            clamped.update(xb);
            const T ua = bounded.control(r);
            T       ub = clamped.control(r);
            const T outer = -((K(0, 0) * (xb(0) - T{0})) + (K(0, 2) * clamped.integral.xi(0)));
            const T asked = outer / K(0, 1);
            worst_free_demand = damp::max(worst_free_demand, damp::abs(asked));
            if (damp::abs(asked) > lim) {
                ub += (K(0, 1) * damp::clamp(asked, -lim, lim)) - outer;
                ++limited;
            }
            clamped.back_calculate(ColVec<1, T>{ub});
            bounded.predict();
            clamped.predict();
            worst = damp::max(worst, damp::abs(ua - ub));
            xa = ColVec<2, T>((model.A * xa) + (model.B * ColVec<1, T>{ua}));
            xb = ColVec<2, T>((model.A * xb) + (model.B * ColVec<1, T>{ub}));
        }
        CHECK(limited > 100);
        CHECK(worst_free_demand > lim); // the limit bound: without it the outer terms ask for more
        CHECK(worst <= T{64} * tol<T> * T{5});
        CHECK(static_cast<double>(xa(0)) == doctest::Approx(5.0).epsilon(1e-3)); // the integrator held, then settled
        // An LQG with a disturbance model: the same on the deviation from its target, d̂ standing in for the integral.
        const design::KalmanNoise<2, 1> noise{.Q = kNoise.Q, .R = kNoise.R};
        constexpr StateSpace            noisy{.A = mass.A, .B = mass.B, .C = mass.C, .G = Matrix<2, 2>::identity(), .H = Matrix<1, 1>::identity()};
        const auto                      of = design::state_feedback(noisy, kTs, kFree, noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(of.success);
        LQG of_bounded{damp::as<T>(of)};
        LQG of_clamped{damp::as<T>(of)};
        REQUIRE(of_bounded.set_limits(design::StateLimits{.states = {1}, .outer = {0}, .lower = -lim, .upper = lim}));
        const auto& Kf = of_clamped.K;
        xa = ColVec<2, T>{};
        xb = ColVec<2, T>{};
        worst = T{0};
        limited = 0;
        for (int k = 0; k < 3000; ++k) {
            of_bounded.update(ColVec<1, T>(model.C * xa));
            of_clamped.update(ColVec<1, T>(model.C * xb));
            const T ua = of_bounded.control(r);
            T       ub = of_clamped.control(r);
            const T outer = -(Kf(0, 0) * (of_clamped.state_estimate()(0) - r(0))); // the target holds the position at r
            const T asked = outer / Kf(0, 1);
            if (damp::abs(asked) > lim) {
                ub += (Kf(0, 1) * damp::clamp(asked, -lim, lim)) - outer;
                ++limited;
            }
            of_clamped.back_calculate(ColVec<1, T>{ub});
            of_bounded.predict();
            of_clamped.predict();
            worst = damp::max(worst, damp::abs(ua - ub));
            xa = ColVec<2, T>((model.A * xa) + (model.B * ColVec<1, T>{ua}));
            xb = ColVec<2, T>((model.A * xb) + (model.B * ColVec<1, T>{ub}));
        }
        CHECK(limited > 50);
        CHECK(worst <= T{64} * tol<T> * T{5});
        CHECK(static_cast<double>(xa(0)) == doctest::Approx(5.0).epsilon(1e-3));

        LQI off{damp::as<T>(res)}; // the demand limit off again: the plain law
        REQUIRE(bounded.set_limits(design::StateLimits{.states = {1}}));
        bounded.reset();
        off.update(ColVec<2, T>{T{-3}, T{0}});
        bounded.update(ColVec<2, T>{T{-3}, T{0}});
        CHECK(within_ulps(bounded.control(r), off.control(r), T{8}, T{1})); // two inlined copies of the tick: to rounding
    }

    TEST_CASE("a StateLimits among the options: a constexpr design's Law holds it in no storage, and a bad one is refused") {
        static constexpr StateSpace          kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        static constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0, 2}, .lower = -0.3, .upper = 0.3};                                                                // the position and the integrator ask for the speed
        static constexpr auto                kBounded = design::state_feedback(kMass, kTs, kFree, kSpeed, design::IntegralAction{.Q = 80.0}, design::SetpointWeights{.b = 0.0}); // no feedforward held: its one float would fill padding the sizes below compare
        static constexpr auto                kPlain = design::state_feedback(kMass, kTs, kFree, design::IntegralAction{.Q = 80.0}, design::SetpointWeights{.b = 0.0});
        static_assert(kBounded.success);
        static_assert(sizeof(Law<kBounded, float>) == sizeof(Law<kPlain, float>)); // a constant of the type
        //! ::Tunable holds one only where its design gives it: the limit, and the gain on its state and that
        //! gain's reciprocal, k_s and 1/k_s per input, formed where the gain or the limit is set.
        static_assert(sizeof(Law<kPlain, float>::Tunable) + sizeof(detail::DemandTerms<3, float>) + (2 * sizeof(float)) <= sizeof(Law<kBounded, float>::Tunable));
        Law<kBounded, float>::Tunable constant{};
        LQI                           held{kBounded.as<float>()};
        CHECK(held.state_limits().states[0] == 1);
        CHECK(detail::Access::limits(constant).demand.same(detail::Access::limits(held).demand)); // the constant
        for (int k = 0; k < 50; ++k) {
            const ColVec<2, float> x{-4.0f + (0.01f * static_cast<float>(k)), 0.0f};
            CHECK(within_ulps(constant.step(ColVec{1.0f}, x), held.step(ColVec{1.0f}, x), 64.0f, 1.0f)); // two laws, one formula: to rounding, which the integrator carries
        }

        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {2}, .outer = {0}}, design::IntegralAction{.Q = 80.0}).status == design::DesignStatus::invalid_parameter); // not a plant state
        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {1}, .outer = {1}}, design::IntegralAction{.Q = 80.0}).status == design::DesignStatus::invalid_parameter); // asks of itself
        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {1}, .outer = {0}, .lower = 1.0, .upper = -1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {1}, .outer = {2}}).status == design::DesignStatus::invalid_parameter);                                       // the integrator, on a law without one
        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {1}, .outer = {0, 0}}, design::IntegralAction{.Q = 80.0}).status == design::DesignStatus::invalid_parameter); // listed twice
        CHECK(design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {static_cast<size_t>(-1)}, .outer = {0}}).status == design::DesignStatus::invalid_parameter);                 // no state
        const auto lqr = design::state_feedback(kMass, kTs, kFree, design::StateLimits{.states = {1}, .outer = {0}, .lower = -0.3, .upper = 0.3});
        REQUIRE(lqr.success);
        CHECK(LQR{lqr}.state_limits().states[0] == 1); // the plain regulator's result carries it too
    }

    TEST_CASE("a constexpr design's Law carries the limits, in float") {
        static constexpr auto kLqi = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {-1.05}, .upper = {1.05}}, design::IntegralAction{.Q = 80.0}, design::IntegralLimits{.lower = -0.5, .upper = 0.5});
        static constexpr auto kLqr = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {-1.05}, .upper = {1.05}});
        static_assert(kLqi.success && kLqr.success);
        Law<kLqi, float>::Tunable lqi;
        Law<kLqr, float>::Tunable lqr;
        CHECK(lqi.actuator_limits().upper[0] == 1.05f);
        CHECK(lqi.integral_limits().lower[0] == -0.5f);
        CHECK(lqr.actuator_limits().lower[0] == -1.05f);
        lqr.update(ColVec{100.0f, 0.0f});
        CHECK(lqr.control() == -1.05f);

        // No limit given: unbounded in float too (an end at double's max is float's, not an overflow).
        static constexpr auto      kOpen = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::IntegralAction{.Q = 80.0});
        Law<kOpen, float>::Tunable open;
        CHECK(open.actuator_limits().upper[0] == damp::numeric_limits<float>::max());
        CHECK(open.integral_limits().lower[0] == -damp::numeric_limits<float>::max());
    }

    TEST_CASE("refusals: a lower limit above its upper one") {
        CHECK(design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::IntegralAction{.Q = 80.0}, design::IntegralLimits{.lower = 1.0, .upper = -1.0}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}, kNoise).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("ActuatorLimits is the LQ design and law LQRLimits gave, through the config too") {
        //! The gains recorded with LQRLimits{.u_lim = {-kLimit, kLimit}} before ActuatorLimits replaced it,
        //! and the LQI's commands on a step that drives it onto the limit, recorded again when its
        //! integrator came to take the part of its step the clamp leaves (#362): at tick 50 it rests on
        //! the limit, where the whole-step hold had it 0.6 % under it.
        const auto lqr = design::state_feedback(plant(), kTs, kFree, kBound);
        REQUIRE(lqr.success);
        CHECK(lqr.K(0, 0) == doctest::Approx(2.2848741073255541).epsilon(1e-12));
        CHECK(lqr.K(0, 1) == doctest::Approx(1.9137912936610608).epsilon(1e-12));
        CHECK(lqr.limits.actuator.lower(0) == -kLimit);
        CHECK(lqr.limits.actuator.upper(0) == kLimit);

        const auto lqi = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone);
        REQUIRE(lqi.success);
        CHECK(lqi.K(0, 0) == doctest::Approx(8.2223504663959446).epsilon(1e-12));
        CHECK(lqi.K(0, 1) == doctest::Approx(3.6893318033860898).epsilon(1e-12));
        CHECK(lqi.K(0, 2) == doctest::Approx(-8.7792408363330239).epsilon(1e-12));
        //! The commands at ticks 0, 5, 50, 150 and 299, then the output at the end.
        const auto run = [](const auto& res) {
            const auto             d = discretize(plant(), kTs).value();
            LQI                    law{res};
            ColVec<2>              z{};
            damp::array<double, 6> out{};
            size_t                 next = 0;
            for (int k = 0; k < 300; ++k) {
                law.update(z);
                const ColVec<1> u = law.control(ColVec{1.0});
                law.predict();
                if (k == 0 || k == 5 || k == 50 || k == 150 || k == 299) {
                    out[next++] = u(0);
                }
                z = ColVec<2>((d.A * z) + (d.B * u));
            }
            out[next] = z(0);
            return out;
        };
        const auto got = run(lqi);
        CHECK(got[0] == 0.0);
        CHECK(got[1] == doctest::Approx(0.40694881271785843).epsilon(1e-9));
        CHECK(got[2] == kLimit);
        CHECK(got[3] == doctest::Approx(0.53595288655569195).epsilon(1e-9));
        CHECK(got[4] == doctest::Approx(0.9280213901649752).epsilon(1e-9));
        CHECK(got[5] == doctest::Approx(1.0222305234331388).epsilon(1e-9));
    }

    TEST_CASE("an LQR with an ActuatorRateLimits is the same LQR followed by a slew clamp and back_calculate") {
        const auto rated = design::state_feedback(plant(), kTs, kFree, kBound, kRate);
        const auto plain = design::state_feedback(plant(), kTs, kFree, kBound);
        REQUIRE(rated.success);
        static_assert(std::is_same_v<decltype(rated.limits.actuator_rate), Bounds<1>> && std::is_same_v<decltype(plain.limits.actuator_rate), Bounds<0>>);
        CHECK((rated.K - plain.K).norm() <= 4.0 * eps<double>() * plain.K.norm()); // the gain is the same
        CHECK(rated.limits.actuator_rate.upper(0) == kStep / kTs);                 // per second, as given
        const auto d = discretize(plant(), kTs).value();
        //! @p pass: the share of the command a stage after the law lets through, reported to the
        //! rated law with back_calculate when @p report (else its base is its last command).
        const auto run = [&](bool report, double pass) {
            LQR       law{rated};
            LQR       outside{plain};
            ColVec    za{3.0, -1.0};
            ColVec<2> zb = za;
            double    prev = 0.0; // the base of the first move, as an MPC's held input
            double    worst = 0.0;
            int       bound = 0;
            for (int k = 0; k < 4000; ++k) {
                law.update(za);
                outside.update(zb);
                const double ua = law.control();
                const double asked = outside.control();
                const double ub = damp::clamp(asked, prev - kStep, prev + kStep); // the slew clamp, by hand
                bound += (ub != asked) ? 1 : 0;
                worst = damp::max(worst, damp::abs(ua - ub));
                CHECK(damp::abs(ua - prev) <= kStep + 1e-12); // never more than the limit from the input applied last tick
                prev = pass * ub;                             // what went out
                if (report) {
                    law.back_calculate(ColVec<1>{prev});
                }
                outside.back_calculate(ColVec<1>{prev});
                za = (d.A * za) + (d.B * ColVec<1>{prev});
                zb = (d.A * zb) + (d.B * ColVec<1>{prev});
            }
            CHECK(bound > 10); // the far start drives the move onto its limit
            CHECK(worst <= 1e-12);
            return za;
        };
        CHECK(run(false, 1.0).norm() <= 1e-6); // the regulator settles
        CHECK(run(true, 0.9).norm() <= 1e-6);
    }

    TEST_CASE("an LQ law clamps its move into the ActuatorLimits as well; where the boxes do not meet, the ActuatorLimits win") {
        constexpr double step = 0.1; // a tick: 10 a second
        LQR              law{design::state_feedback(plant(), kTs, kFree, kBound, design::ActuatorRateLimits{.lower = {-step / kTs}, .upper = {step / kTs}})};
        law.update(ColVec{-100.0, 0.0});
        double prev = 0.0;
        for (int k = 0; k < 20; ++k) { // up by a step a tick until the actuator box stops it
            const double u = law.control();
            CHECK(u == doctest::Approx(damp::min(prev + step, kLimit)).epsilon(1e-15));
            prev = u;
        }
        CHECK(prev == kLimit);
        auto lim = law.actuator_limits();
        lim = {.lower = -0.5, .upper = 0.5}; // u_prev = 1.05 now lies outside the actuator box
        REQUIRE(law.set_limits(lim));
        CHECK(law.control() == 0.5); // [0.95, 1.15] and [−0.5, 0.5] do not meet: the actuator box's nearest end
        law.update(ColVec{100.0, 0.0});
        CHECK(law.control() == doctest::Approx(0.5 - step).epsilon(1e-15)); // then a move from there

        //! After reset() the next move is from 0, as an MPC's.
        law.reset();
        CHECK(law.control() == doctest::Approx(-step).epsilon(1e-15));
    }

    TEST_CASE_TEMPLATE("an LQ law's memory holds against its rate clamp as against one outside it: LQI, delayed LQI, LQGI, LQG with a disturbance model", T, float, double) {
        //! The rated law and the free one clamped outside with back_calculate are one tick: the
        //! integrators compare the input applied with the one asked, a filter and the delay states
        //! move on the clamped command.
        const auto measured = [](auto& law, const ColVec<2, T>& z) { law.update(z); };
        const auto read = [](auto& law, const auto& z) { law.update(ColVec<1, T>{z(0)}); };
        int        bound = 0;
        T          y{0};

        LQI lqi{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kRate, kIntegral, kIntegralAlone))};
        LQI lqi_out{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone))};
        CHECK(slew_gap(sampled<T>(), lqi, lqi_out, measured, bound, y) <= tol<T>);
        CHECK(bound > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3)); // the integrator held: no windup left to unwind

        const design::InputDelay<2> late{0.014};
        const auto                  dl = discretize(plant(), kTs, late).value();
        const StateSpace            delayed{.A = damp::as<T>(dl.A), .B = damp::as<T>(dl.B), .C = damp::as<T>(dl.C), .Ts = static_cast<T>(kTs)};
        LQI                         lqi_late{damp::as<T>(design::state_feedback(plant(), kTs, kFree, late, kRate, kIntegral, kIntegralAlone))};
        LQI                         lqi_late_out{damp::as<T>(design::state_feedback(plant(), kTs, kFree, late, kIntegral, kIntegralAlone))};
        const auto                  plant_state = [](auto& law, const ColVec<4, T>& z) { law.update(ColVec<2, T>{z(0), z(1)}); };
        CHECK(slew_gap(delayed, lqi_late, lqi_late_out, plant_state, bound, y) <= tol<T>);
        CHECK(bound > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));

        LQGI lqgi{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kRate, kNoise, kIntegral, kIntegralAlone))};
        LQGI lqgi_out{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone))};
        CHECK(slew_gap(sampled<T>(), lqgi, lqgi_out, read, bound, y) <= tol<T>);
        CHECK(bound > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));

        LQG of{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kRate, kNoise, design::InputDisturbance{.walk = 1.0}))};
        LQG of_out{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kNoise, design::InputDisturbance{.walk = 1.0}))};
        CHECK(slew_gap(sampled<T>(), of, of_out, read, bound, y) <= tol<T>);
        CHECK(bound > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("an LQ law has a rate limit only with the option, and set_limits moves it or refuses a bad one") {
        LQR rated{design::state_feedback(plant(), kTs, kFree, kRate)};
        LQR plain{design::state_feedback(plant(), kTs, kFree)};
        static_assert(std::is_same_v<decltype(rated.actuator_rate_limits()), design::ActuatorRateLimits<1>> && !detail::limits_held<decltype(plain), design::ActuatorRateLimits<>>);
        auto lim = rated.actuator_rate_limits();
        CHECK(lim.lower[0] == -kStep / kTs);
        lim = {.lower = -25.0, .upper = 50.0}; // per second: −0.25 and 0.5 a tick
        REQUIRE(rated.set_limits(lim));
        CHECK(rated.actuator_rate_limits().upper[0] == 50.0); // read back as set
        rated.update(ColVec{-100.0, 0.0});
        CHECK(within_ulps(rated.control(), 0.5));
        rated.update(ColVec{100.0, 0.0});
        CHECK(within_ulps(rated.control(), 0.25));
        const double nan = runtime_nan();
        for (const design::ActuatorRateLimits<>& bad : {design::ActuatorRateLimits{.lower = 0.1, .upper = -0.1}, design::ActuatorRateLimits{.lower = nan}, design::ActuatorRateLimits{.upper = nan}}) {
            CHECK_FALSE(rated.set_limits(bad));
            CHECK(rated.actuator_rate_limits().upper[0] == 50.0); // nothing changed
        }
    }

    TEST_CASE("an LQ design refuses an ActuatorRateLimits that is not a box (invalid_parameter) and ships no limits") {
        const double                         nan = runtime_nan();
        constexpr design::ActuatorRateLimits inverted{.lower = {0.1}, .upper = {-0.1}};
        const auto                           refused = [](const auto& res) { return !res.success && res.status == design::DesignStatus::invalid_parameter; };
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, kBound, inverted)));                                        // LQR
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, inverted, kIntegral, kIntegralAlone)));                     // LQI
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, inverted, kNoise)));                                        // LQG
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, inverted, kNoise, kIntegral, kIntegralAlone)));             // LQGI
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, inverted, kNoise, design::InputDisturbance{.walk = 1.0}))); // an LQG with a disturbance model
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, inverted, design::InputDelay<2>{0.014})));                  // on the delayed plant
        CHECK(refused(design::state_feedback(discretize(plant(), kTs).value(), kFree, inverted)));                            // a discrete plant
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, design::ActuatorRateLimits{.upper = {nan}})));
        CHECK(refused(design::state_feedback(plant(), kTs, kFree, design::ActuatorRateLimits{.lower = {nan}})));
        const auto none = design::state_feedback(plant(), kTs, kFree, kBound, inverted);
        CHECK(none.limits.actuator.upper(0) == damp::numeric_limits<double>::max()); // a refused design ships no limits
        CHECK(none.limits.actuator_rate.upper(0) == damp::numeric_limits<double>::max());

        //! Unbounded, it changes no command: the law of the ActuatorLimits alone.
        LQR spelled{design::state_feedback(plant(), kTs, kFree, kBound, design::ActuatorRateLimits<1>{})};
        LQR alone{design::state_feedback(plant(), kTs, kFree, kBound)};
        for (const ColVec<2>& x : {ColVec{3.0, -1.0}, ColVec{0.01, 0.0}}) {
            spelled.update(x);
            alone.update(x);
            CHECK(within_ulps(spelled.control(), alone.control(), 64.0, 1.0)); // two instantiations of one design: to rounding
        }
    }

    TEST_CASE("a constexpr design's Law with an ActuatorRateLimits is the runtime's law, its Law's move limit the type's, and set_limits moves a Law's") {
        static constexpr auto                      kRes = design::state_feedback(plant(), kTs, kFree, kBound, kRate, kIntegral, kIntegralAlone);
        static constinit Law<kRes, float>::Tunable at_start{};
        Law<kRes, float>                           constant{};
        LQI                                        held{kRes.as<float>()};
        CHECK(at_start.actuator_rate_limits().upper[0] == static_cast<float>(kStep / kTs));
        static_assert(ReadsLimits<Law<kRes, float>> && !HoldsLimits<Law<kRes, float>>); // the type's, as its gains are
        CHECK(constant.actuator_rate_limits().upper[0] == static_cast<float>(kStep / kTs));
        for (int k = 0; k < 50; ++k) {
            const ColVec<2, float> x{-4.0f + (0.01f * static_cast<float>(k)), 0.0f};
            CHECK(within_ulps(constant.step(ColVec{1.0f}, x), held.step(ColVec{1.0f}, x), 64.0f, 1.0f)); // two laws, one formula: to rounding, which the integrator carries
        }
        Law<kRes, float>::Tunable law{};
        LQI                       fresh{kRes.as<float>()};
        auto                      lim = law.actuator_rate_limits();
        lim = {.lower = -1.0f, .upper = 1.0f}; // 0.01 a tick
        REQUIRE(law.set_limits(lim));
        REQUIRE(fresh.set_limits(lim));
        for (int k = 0; k < 50; ++k) {
            const ColVec x{-4.0f, 0.0f};
            const float  u = law.step(1.0f, x);
            CHECK(within_ulps(u, fresh.step(1.0f, x), 64.0f, 1.0f));
            CHECK(damp::abs(u) <= (0.01f * static_cast<float>(k + 1)) * 1.0001f); // from 0, at most 0.01 a tick
        }
    }

    TEST_CASE("a refused design ships no limits") {
        //! The refused result kept the inverted box, and a runtime built from it at run time took
        //! it with K = 0: control() returned a limit, not 0.
        const double nan = runtime_nan();
        const auto   lqr = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}});
        REQUIRE_FALSE(lqr.success);
        CHECK(lqr.limits.actuator.lower(0) == -damp::numeric_limits<double>::max());
        CHECK(lqr.limits.actuator.upper(0) == damp::numeric_limits<double>::max());
        LQR law{lqr};
        law.update(ColVec{1.0, 1.0});
        CHECK(law.control() == 0.0);
        CHECK_FALSE(law.valid());
        CHECK(LQR{design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0})}.valid());

        const auto lqi = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {nan}, .upper = {1.0}}, design::IntegralAction{.Q = 80.0}, design::IntegralLimits{.lower = -0.1, .upper = 0.1});
        CHECK(lqi.status == design::DesignStatus::invalid_parameter);
        CHECK(lqi.limits.actuator.upper(0) == damp::numeric_limits<double>::max());
        CHECK(lqi.limits.integral.upper(0) == damp::numeric_limits<double>::max());

        //! An LQG is refused as the LQR is.
        const auto lqg = design::state_feedback(plant(), kTs, design::LQRCost{.Q = Q, .R = 1.0}, design::ActuatorLimits{.lower = {1.0}, .upper = {-1.0}}, kNoise);
        CHECK(lqg.status == design::DesignStatus::invalid_parameter);
        CHECK(lqg.limits.actuator.upper(0) == damp::numeric_limits<double>::max());
    }

    TEST_CASE_TEMPLATE("an integrator limit narrowed while the integrator is held pulls it in", T, float, double) {
        //! The integrators' limit was applied only when the integrator advanced: held against the actuator limits, it kept
        //! a value outside a limit set since.
        const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone);
        REQUIRE(res.success);
        LQI        law{damp::as<T>(res)};
        const auto tick = [&] {
            law.update(ColVec<2, T>{});
            const T u = law.control(ColVec<1, T>{T{1}}); // ξ asks for more than the actuator limits allow, by more than a step
            law.predict();
            return u;
        };
        law.integral.xi(0) = T{0.5};
        CHECK(tick() == static_cast<T>(kLimit));
        CHECK(law.integral.xi(0) == T{0.5}); // held against the clamp
        auto lim = law.integral_limits();
        lim.upper = T{0.25} * -law.gains()(0, 2); // ξ = 0.25 as a share of u, −K_ξ·ξ
        REQUIRE(law.set_limits(lim));
        CHECK(tick() == static_cast<T>(kLimit));
        CHECK(within_ulps(law.integral.xi(0), T{0.25}, T{4}));
    }

    TEST_CASE_TEMPLATE("tracking_time: back-calculation takes min(Ts/T_t, 1) of the excess back through (du/dxi)+", T, float, double) {
        //! The integrators could only hold against a clamp; a tracking time unwinds them, as it does on a PID.
        for (const double tt : {4.0 * kTs, kTs, 0.5 * kTs}) { // a share of 1/4, the whole excess, and one capped at it
            const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone, design::AntiWindup{.tracking_time = tt});
            REQUIRE(res.success);
            LQI     law{damp::as<T>(res)};
            const T du_dxi = -law.gains()(0, 2);
            CHECK(law.tracking_time() == static_cast<T>(tt));
            CHECK(static_cast<double>(law.integral.unwind(0, 0) * du_dxi) == doctest::Approx(1.0).epsilon(1e-5));
            law.integral.xi(0) = T{3} * static_cast<T>(kLimit) / du_dxi; // asks three times the limit
            law.update(ColVec<2, T>{});
            const T u = law.control(ColVec<1, T>{T{5}});
            REQUIRE(u == static_cast<T>(kLimit));
            const T xi = law.integral.xi(0);
            const T e = law.integral.e(0);
            const T asked = law.integral.asked(0);
            law.predict();
            const T share = damp::min(static_cast<T>(kTs / tt), T{1});
            const T expect = (xi + (static_cast<T>(kTs) * e)) + (share * ((u - asked) / du_dxi));
            CHECK(damp::abs(law.integral.xi(0) - expect) <= T{16} * eps<T>() * (damp::abs(xi) + damp::abs(expect) + static_cast<T>(kTs) * damp::abs(e)));
        }
    }

    TEST_CASE_TEMPLATE("tracking_time: a second predict before the next control does not take the excess back again: at T_t = Ts the command at ξ stays on the limit (#403)", T, float, double) {
        //! The excess was the last command's, asked at the ξ before the first predict moved it: a
        //! second predict took it back again, and at T_t = Ts put the command as far under the
        //! limit as it had been over it, less the limit.
        const T    du_dxi = static_cast<T>(-kTracked.K(0, 2));
        const T    lim = static_cast<T>(kLimit);
        const auto check = [&](auto& law) {
            law.integral.xi(0) = T{3} * lim / du_dxi; // asks three times the limit
            law.update(ColVec<2, T>{});
            REQUIRE(law.control(ColVec<1, T>{T{0}}) == lim); // at r = 0 and x = 0: no error, so no step
            const T tol = static_cast<T>(1e-4) * lim;        // (∂u/∂ξ)⁺·∂u/∂ξ is 1 to the SVD's accuracy
            law.predict();
            CHECK(damp::abs((du_dxi * law.integral.xi(0)) - lim) <= tol); // the whole excess taken back: on the limit
            law.predict();
            CHECK(damp::abs((du_dxi * law.integral.xi(0)) - lim) <= tol); // and nothing more: was −lim
        };
        LQI tracked{damp::as<T>(kTracked)};
        check(tracked);
        Law<kTracked, T> constant;
        check(constant);
    }

    TEST_CASE_TEMPLATE("tracking_time: the law's own clamp and one reported with back_calculate are one tick", T, float, double) {
        const design::AntiWindup unwind{.tracking_time = 0.05};
        const auto               bound = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone, unwind);
        const auto               free = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone, unwind);
        REQUIRE(bound.success);
        REQUIRE(free.success);
        LQI  bounded{damp::as<T>(bound)};
        LQI  clamped{damp::as<T>(free)};
        int  saturated = 0;
        T    y{0};
        auto feed = [](auto& law, const ColVec<2, T>& z) { law.update(z); };
        auto control = [](auto& law) { return law.control(ColVec<1, T>{T{1}}); };
        CHECK(gap(sampled<T>(), bounded, clamped, feed, control, saturated, y) <= tol<T>);
        CHECK(saturated > 10);
        CHECK(static_cast<double>(y) == doctest::Approx(1.0).epsilon(1e-3));
    }

    TEST_CASE("tracking_time 0 holds: noise that grazes the clamp leaves the law at r, where back-calculation takes it from one side") {
        //! 0.3.0 unwound the integrators by default, the whole excess each tick. Near its limit with
        //! noise on the reading, the law took every excursion that reached the clamp back from its
        //! integrator and none from below, and settled short of r by many times holding's offset.
        const auto model = sampled<double>();
        const auto offset = [&model](double tracking_time) {
            const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone, design::AntiWindup{.tracking_time = tracking_time});
            CHECK(res.success);
            LQI           law{res.as<float>()};
            ColVec<2>     x{};
            unsigned      seed = 12345U;
            double        sum = 0.0;
            constexpr int kTicks = 6000;
            constexpr int kTail = 3000;
            for (int k = 0; k < kTicks; ++k) {
                seed = (seed * 1664525U) + 1013904223U;                                               // a fixed sequence: the same on every host
                const double noise = 0.0346 * ((static_cast<double>(seed >> 8U) / 16777216.0) - 0.5); // uniform, σ ≈ 0.01
                law.update(ColVec<2, float>{static_cast<float>(x(0) + noise), static_cast<float>(x(1))});
                const float u = law.control(ColVec{1.0f});
                law.predict();
                x = (model.A * x) + (model.B * ColVec<1>{static_cast<double>(u)});
                if (k >= kTicks - kTail) {
                    sum += x(0) - 1.0;
                }
            }
            return sum / kTail;
        };
        const double held = offset(0.0);
        const double tracked = offset(kTs);
        CHECK(damp::abs(held) < 0.015);                    // about 0.006
        CHECK(damp::abs(tracked) > 4.0 * damp::abs(held)); // about 0.05
    }

    TEST_CASE_TEMPLATE("tracking_time 0: the integrators take the part of their step the clamp's excess leaves, none against it and no more than it", T, float, double) {
        const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone);
        REQUIRE(res.success);
        LQI        law{damp::as<T>(res)};
        const T    du_dxi = -law.gains()(0, 2);
        const T    h = static_cast<T>(kTs);
        const auto tick = [&](T xi, T r) {
            law.integral.xi(0) = xi;
            law.update(ColVec<2, T>{});
            const T u = law.control(ColVec<1, T>{r});
            const T excess_in_xi = (u - law.integral.asked(0)) / du_dxi;
            const T step = h * law.integral.e(0);
            law.predict();
            return damp::array<T, 3>{law.integral.xi(0) - xi, step, excess_in_xi};
        };
        const T at_limit = static_cast<T>(kLimit) / du_dxi; // ξ that asks for the limit at rest, r = 0
        //! Past the limit by half a step: the integrator takes the other half.
        const T    r = T{1};
        const T    half = T{0.5} * h * r;
        const auto part = tick(at_limit + half, r);
        CHECK(part[2] < T{0});
        CHECK(damp::abs(part[0] - (part[1] + part[2])) <= T{16} * eps<T>() * (damp::abs(at_limit) + part[1]));
        CHECK(part[0] > T{0});
        CHECK(part[0] < part[1]);
        //! Past it by more than the step: it holds, exactly.
        CHECK(tick(T{2} * at_limit, r)[0] == T{0});
        //! A step away from the clamp: the whole of it.
        const auto away = tick(T{2} * at_limit, -r);
        CHECK(damp::abs(away[0] - away[1]) <= T{4} * eps<T>() * at_limit); // the step, to the rounding of ξ + step − ξ
        //! Inside the limit: the whole step, the excess an exact 0, the step to rounding: (∂u/∂ξ)⁺·∂u/∂ξ·h·e.
        const auto inside = tick(T{0}, r);
        CHECK(inside[2] == T{0});
        CHECK(within_ulps(inside[0], inside[1], T{4}));
    }

    TEST_CASE_TEMPLATE("tracking_time 0: an LQI and an LQGI on their ActuatorLimits rest on the limit over the rise, the command never hunting across it", T, float, double) {
        //! The example's law (examples/control/lqi): a 1 m step asks 2.8 N of a 1.2 N actuator. An
        //! integrator that held its whole step while the last command was clamped, and took the next
        //! whole step after one that was not, put the command under the limit and back every few
        //! ticks, 50 reversals over the rise and dips to 13% under the limit (#362).
        constexpr double                 kMax = 1.2;
        constexpr design::ActuatorLimits kForce{.lower = {-kMax}, .upper = {kMax}};
        constexpr design::LQRCost<2, 1>  kFast{.Q = Q, .R = 0.1};
        const auto                       model = sampled<T>();
        const T                          lim = static_cast<T>(kMax);
        const auto                       rise = [&](auto& law, auto feed) {
            ColVec<2, T> x{};
            T            prev{0};
            T            last_move{0};
            int          reversals = 0;
            int          landings = 0;
            int          on_limit = 0;
            bool         was_on = false;
            for (int k = 0; k < 300; ++k) {
                feed(law, x);
                const T u = law.control(ColVec<1, T>{T{1}});
                law.predict();
                const bool on = damp::abs(u) == lim;
                landings += (on && !was_on) ? 1 : 0;
                on_limit += on ? 1 : 0;
                was_on = on;
                const T move = u - prev;
                if (k < 80) { // the rise: the issue's window, 0.8 s
                    reversals += (move * last_move < T{0}) ? 1 : 0;
                    last_move = (move != T{0}) ? move : last_move;
                }
                prev = u;
                x = ColVec<2, T>((model.A * x) + (model.B * ColVec<1, T>{u}));
            }
            CHECK(reversals == 0);
            CHECK(landings == 1);
            CHECK(on_limit > 50); // about 70 ticks
            CHECK(damp::abs((model.C * x)(0, 0) - T{1}) < static_cast<T>(0.02));
        };
        const auto lqi = design::state_feedback(plant(), kTs, kFast, kForce, kIntegral, kIntegralAlone);
        const auto lqgi = design::state_feedback(plant(), kTs, kFast, kForce, kNoise, kIntegral, kIntegralAlone);
        REQUIRE(lqi.success);
        REQUIRE(lqgi.success);
        LQI  measured{damp::as<T>(lqi)};
        LQGI filtered{damp::as<T>(lqgi)};
        rise(measured, [](auto& l, const ColVec<2, T>& x) { l.update(x); });
        rise(filtered, [&model](auto& l, const ColVec<2, T>& x) { l.update(ColVec<1, T>(model.C * x)); });
    }

    TEST_CASE_TEMPLATE("tracking_time 0, one input and one integrator: each step is h·e + ε·(∂u/∂ξ)⁺ clipped between 0 and h·e, over a rise on the limit, as before #393", T, float, double) {
        //! The clip moved into the input's space; with one input and one integrator it is the clip
        //! in ξ to rounding, and a held step is still 0 exactly.
        const auto res = design::state_feedback(plant(), kTs, design::LQRCost<2, 1>{.Q = Q, .R = 0.1}, design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}, kIntegral, kIntegralAlone);
        REQUIRE(res.success);
        LQI          law{damp::as<T>(res)};
        const auto   model = sampled<T>();
        const T      h = static_cast<T>(kTs);
        ColVec<2, T> x{};
        int          clamped = 0;
        for (int k = 0; k < 300; ++k) {
            law.update(x);
            const T u = law.control(ColVec<1, T>{T{1}});
            const T xi = law.integral.xi(0);
            const T step = h * law.integral.e(0);
            const T w = law.integral.unwind(0, 0) * (u - law.integral.asked(0));
            const T up = damp::max(step, T{0});
            const T expect = damp::max(step - up, damp::min(up, step + w));
            law.predict();
            clamped += (w != T{0}) ? 1 : 0;
            if (expect == T{0}) {
                CHECK(law.integral.xi(0) == xi); // held: exactly
            } else {
                CHECK(within_ulps(law.integral.xi(0) - xi, expect, T{8}, damp::abs(xi)));
            }
            x = ColVec<2, T>((model.A * x) + (model.B * ColVec<1, T>{u}));
        }
        CHECK(clamped > 50); // resting on the limit over the rise, a part of each step taken
    }

    TEST_CASE_TEMPLATE("tracking_time 0, two inputs and two integrators: an input held on its limit leaves the free channel back-calculation's steady error, the gain's own coupling (#393)", T, float, double) {
        //! The excess on the held input, taken back through (∂u/∂ξ)⁺ and clipped per integrator,
        //! took from the other integrator's step: the channel whose input is free kept a steady
        //! error that depended on how the law got there: −0.144 here with r₁ stepped in after the
        //! first input saturated, −0.030 from rest, where back-calculation's is −0.036 either way.
        //! Clipped per input, the free input takes its whole push, so at a steady state its push
        //! (∂u/∂ξ·e)₁ is 0: e₁ = −(J₁₀/J₁₁)·e₀, the gain's cross-coupling of the held channel's
        //! error, as under back-calculation.
        const Matrix<2, 2, T> J = du_dxi_of<2>(damp::as<T>(kCoupledHeld.K));
        for (const double r1 : {-2.0, -0.5}) {
            const ColVec<2, T> r{T{5}, static_cast<T>(r1)}; // r₀ out of the first input's reach
            for (const bool late : {false, true}) {
                LQI                held{damp::as<T>(kCoupledHeld)};
                LQI                tracked{damp::as<T>(kCoupledTracked)};
                const ColVec<2, T> e = coupled_errors(held, r, late);
                const ColVec<2, T> e_tracked = coupled_errors(tracked, r, late);
                CHECK(e(0) > T{1});                                                                              // the held channel short of r
                CHECK(damp::abs(e(1) + ((J(1, 0) / J(1, 1)) * e(0))) <= static_cast<T>(1e-4) * damp::abs(e(0))); // was 4 times that with r₁ stepped in late
                CHECK(damp::abs(e(1) - e_tracked(1)) <= static_cast<T>(1e-4) * damp::abs(e(0)));
            }
        }
    }

    TEST_CASE_TEMPLATE("IntegralAction::paired_inputs: with the first input held on its limit and its reference out of reach, the free channel settles with no error, under either anti-windup and on every store (#418)", T, float, double) {
        //! Each integrator holds against its own input's clamp alone, so the second, whose input is
        //! free, takes its whole step: at a steady state its own error is 0, where without the
        //! pairing the free channel keeps e₁ = −(J₁₀/J₁₁)·e₀.
        const Matrix<2, 2, T> J = du_dxi_of<2>(damp::as<T>(kCoupledHeld.K));
        for (const double r1 : {-2.0, -0.5}) {
            const ColVec<2, T> r{T{5}, static_cast<T>(r1)}; // r₀ out of the first input's reach
            for (const bool late : {false, true}) {
                LQI                    paired{damp::as<T>(kCoupledPaired)};
                LQI                    tracked{damp::as<T>(kCoupledPairedTracked)};
                Law<kCoupledPaired, T> constant{};
                LQI                    unpaired{damp::as<T>(kCoupledHeld)};
                const ColVec<2, T>     e = coupled_errors(paired, r, late);
                const ColVec<2, T>     e_tracked = coupled_errors(tracked, r, late);
                const ColVec<2, T>     e_constant = coupled_errors(constant, r, late);
                const ColVec<2, T>     e_unpaired = coupled_errors(unpaired, r, late);
                const T                coupling = damp::abs((J(1, 0) / J(1, 1)) * e_unpaired(0)); // the unpaired law's steady error
                CHECK(e(0) > T{1});                                                               // the held channel short of r
                CHECK(e_tracked(0) > T{1});
                CHECK(damp::abs(e_unpaired(1)) > static_cast<T>(0.01));
                CHECK(damp::abs(e(1)) <= static_cast<T>(1e-3) * coupling);
                CHECK(damp::abs(e_tracked(1)) <= static_cast<T>(1e-3) * coupling);
                CHECK(damp::abs(e_constant(1) - e(1)) <= static_cast<T>(1e-3) * coupling);
            }
        }
    }

    TEST_CASE_TEMPLATE("IntegralAction::paired_inputs: set_gains(K) keeps the pairing on the new gain, and a gain that leaves an integrator no move of its input is refused (#418)", T, float, double) {
        LQI law{damp::as<T>(kCoupledPaired)};
        CHECK(law.set_gains(damp::as<T>(kCoupledHeld.K))); // the same K: the same pairing
        const ColVec<2, T> e = coupled_errors(law, ColVec<2, T>{T{5}, T{-2}}, true);
        CHECK(e(0) > T{1});
        CHECK(damp::abs(e(1)) <= static_cast<T>(1e-4));
        Matrix<2, 4, T> cut = damp::as<T>(kCoupledHeld.K);
        cut(1, 3) = T{0}; // integrator 1 no longer moves input 1
        CHECK(!law.set_gains(cut));
        CHECK(law.gains() == damp::as<T>(kCoupledHeld.K)); // nothing changed
    }

    TEST_CASE("IntegralAction::paired_inputs: an input out of range or paired twice, or one its integrator does not move, is refused with bad_index_lists (#418, #545)") {
        constexpr auto range = design::state_feedback(coupled(), kTs, kCoupledCost, design::IntegralAction{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}, .paired_inputs = {0, 2}});
        constexpr auto twice = design::state_feedback(coupled(), kTs, kCoupledCost, design::IntegralAction{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}, .paired_inputs = {1, 1}});
        constexpr auto unmoved = design::state_feedback(
            coupled(), kTs, design::Gain{.K = Matrix{{0.0, 0.0, -1.0, -0.5}, {0.0, 0.0, 0.0, -1.0}}}, design::IntegralAction{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}, .paired_inputs = {1, 0}}
        );
        constexpr auto crossed = design::state_feedback(
            coupled(), kTs, design::Gain{.K = Matrix{{0.0, 0.0, -1.0, -0.5}, {0.0, 0.0, 0.0, -1.0}}}, design::IntegralAction{.Q = Matrix{{10.0, 0.0}, {0.0, 10.0}}, .paired_inputs = {0, 1}}
        );
        static_assert(!range.success && range.status == design::DesignStatus::bad_index_lists);
        static_assert(!twice.success && twice.status == design::DesignStatus::bad_index_lists);
        static_assert(!unmoved.success && unmoved.status == design::DesignStatus::bad_index_lists); // integrator 0 does not move input 1
        static_assert(crossed.success);
        constexpr auto tracked = design::state_feedback(coupled(), kTs, kCoupledCost, design::TrackedOutputs{{0, 1}}, kFirstBound, kCoupledPairing, kIntegralAlone); // the outputs from the TrackedOutputs, the pairing kept
        static_assert(tracked.success && tracked.integral.paired == kCoupledPaired.integral.paired && detail::holds_any(tracked.integral.paired));
    }

    TEST_CASE("IntegralAction::paired_inputs: a design without it pays nothing for it, and on a constexpr design's Law the pairing is constants of the type (#418)") {
        static_assert(sizeof(Law<kCoupledPaired, float>) == sizeof(Law<kCoupledHeld, float>));
        static_assert(sizeof(Law<kCoupledHeld, float>::Tunable) < sizeof(Law<kCoupledPaired, float>::Tunable)); // the pairing's two gains, members
        static_assert(!detail::holds_any(kCoupledHeld.integral.paired));
    }

    TEST_CASE_TEMPLATE("tracking_time 0, one integrator and two inputs: with the first force on its limit the second takes the integrator's whole push, and y reaches r (#393)", T, float, double) {
        //! (∂u/∂ξ)⁺ maps the held force's excess onto the one integrator, which held its whole
        //! step and left y short of r, though the second force was free to close the gap.
        LQI                law{damp::as<T>(kTwoForces)};
        const auto         d = discretize(two_forces(), kTs).value();
        ColVec<2, T>       x{};
        const ColVec<1, T> r{T{1}}; // a force of 1 holds it: the first can give 0.2
        for (int k = 0; k < 6000; ++k) {
            const ColVec<2, T> u = law.step(r, x);
            CHECK(damp::abs(u(0)) <= static_cast<T>(0.2));
            x = ColVec<2, T>((damp::as<T>(d.A) * x) + (damp::as<T>(d.B) * u));
        }
        CHECK(damp::abs(x(0) - T{1}) <= static_cast<T>(1e-3)); // was 0.65 short, held
    }

    TEST_CASE_TEMPLATE("tracking_time 0, three inputs: one on its box, one on its move limit, one free, in one tick: each keeps the push its own excess leaves, the free one all of it (#393)", T, float, double) {
        const Matrix<3, 3, T> J = du_dxi_of<3>(damp::as<T>(kThree.K));
        LQI                   law{damp::as<T>(kThree)};
        //! ξ asking u = (1.01, 2, 0.3) at x = 0: the first input past its box by less than a step's
        //! push, the second past its move (0.5 from the last input, 0) by more, the third free.
        const ColVec<3, T> xi(mat::solve(J, ColVec<3, T>{static_cast<T>(1.01), T{2}, static_cast<T>(0.3)}).value());
        const auto         tick = one_tick(law, J, xi, ColVec<3, T>{}, ColVec<3, T>{T{1}, T{1}, T{1}});
        const auto&        push = tick[0];
        const auto&        excess = tick[1];
        const auto&        moved = tick[2];
        REQUIRE(push(0) > T{0});
        REQUIRE(push(1) > T{0});
        CHECK(excess(0) < T{0});
        CHECK(excess(0) > -push(0));                                       // past its box by part of the push
        CHECK(within_ulps(excess(1), static_cast<T>(kMove) - T{2}, T{8})); // relative to its move box, not to the actuator box
        CHECK(excess(1) < -push(1));                                       // past its move by more than the push
        CHECK(excess(2) == T{0});
        const T scale = T{4} * J.norm() * xi.norm(); // the rounding of ξ + Δξ − ξ, through ∂u/∂ξ
        for (size_t j = 0; j < 3; ++j) {
            CHECK(within_ulps(moved(j), push_left(push(j), excess(j)), T{64}, scale));
        }
        CHECK(damp::abs(moved(1)) <= T{64} * eps<T>() * scale); // held whole
        CHECK(within_ulps(moved(2), push(2), T{64}, scale));    // the free input's whole push
    }

    TEST_CASE_TEMPLATE("tracking_time 0, a gain whose integrators drive the inputs alike (∂u/∂ξ of rank 1): no clamp, the whole step; a clamp, the step less a move only the inputs see (#393)", T, float, double) {
        typename Law<kCoupledHeld, T>::Dense law{damp::as<T>(kCoupledHeld)};
        Matrix<2, 4, T>                      K = law.gains();
        K(0, 3) = K(0, 2); // both integrators on both inputs alike: ∂u/∂ξ = j·[1 1; 1 1], (1, −1) its null space
        K(1, 2) = K(0, 2);
        K(1, 3) = K(0, 2);
        REQUIRE(law.set_gains(K));
        const Matrix<2, 2, T> J = du_dxi_of<2>(K);
        const T               j = J(0, 0);
        REQUIRE(j > T{0});
        const T h = static_cast<T>(kTs);
        //! N = I − J⁺·J, the projector on (1, −1), the direction no input sees.
        CHECK(within_ulps(Matrix<2, 2, T>(law.integral.unseen), Matrix<2, 2, T>{{T{0.5}, T{-0.5}}, {T{-0.5}, T{0.5}}}, T{8}));
        //! ::Tunable holds N on its design's structure: none, the design's ∂u/∂ξ of full rank, so
        //! a K that drops the rank is refused, nothing changed.
        typename Law<kCoupledHeld, T>::Tunable tunable;
        CHECK_FALSE(tunable.set_gains(K));
        CHECK(tunable.gains() == damp::as<T>(kCoupledHeld.K));
        //! Inside the limit: the whole step, J⁺·J·h·e + N·h·e, to rounding.
        law.integral.xi = ColVec<2, T>{};
        law.update(ColVec<2, T>{});
        static_cast<void>(law.control(ColVec<2, T>{static_cast<T>(0.2), static_cast<T>(-0.1)}));
        const ColVec<2, T> step = law.integral.e * h;
        law.predict();
        CHECK(within_ulps(law.integral.xi(0), step(0), T{8}, step.norm()));
        CHECK(within_ulps(law.integral.xi(1), step(1), T{8}, step.norm()));
        //! The first input past its box by more than the push (the second is free, but moves with
        //! it): the integrators' difference, which no input sees, takes its whole step, and their
        //! sum gives up the cut through (∂u/∂ξ)⁺, the least-squares share, half the held push.
        const ColVec<2, T> xi{T{1} / j, T{1} / j}; // asks u = 2 of both
        const auto         tick = one_tick(law, J, xi, ColVec<2, T>{}, ColVec<2, T>{T{1}, static_cast<T>(-0.5)});
        const auto&        push = tick[0];
        const auto&        excess = tick[1];
        const auto&        moved = tick[2];
        REQUIRE(push(0) > T{0});
        REQUIRE(excess(0) < -push(0));
        CHECK(excess(1) == T{0});
        const ColVec<2, T> dxi = law.integral.xi - xi;
        const T            scale = T{4} * damp::abs(xi(0));
        CHECK(within_ulps(dxi(0) - dxi(1), h * static_cast<T>(1.5), T{64}, scale)); // h·(e₀ − e₁)
        CHECK(within_ulps(moved(0), T{0.5} * push(0), T{64}, j * scale));           // p + J·J⁺·cut, the cut −p on the first input
        CHECK(within_ulps(moved(1), moved(0), T{64}, j * scale));                   // the inputs move alike
    }

    TEST_CASE_TEMPLATE("tracking_time 0, every input held for 20000 ticks on an ill-conditioned ∂u/∂ξ (cond 1000): ξ does not move, the Law and ::Dense (#393)", T, float, double) {
        //! With every input held, Δξ = h·e + (∂u/∂ξ)⁺·c with c = −∂u/∂ξ·h·e is 0 in exact arithmetic
        //! only: rounded, about cond(∂u/∂ξ)·ε·|h·e| a tick, the same every tick while r stays out of
        //! reach. ξ drifted along the direction the inputs barely see, 0.014 here in float and 3e-11
        //! in double over the 20000 ticks, while the command sat on both limits.
        const auto check = [](auto& law) {
            const ColVec<2, T> xi{T{3}, T{3}}; // asks u = (3, 3): past both limits by more than a step's push
            const ColVec<2, T> r{T{5}, T{-3}}; // out of reach, and not along the direction the inputs see best
            law.integral.xi = xi;
            int off_limit = 0;
            for (int k = 0; k < 20000; ++k) {
                law.update(ColVec<2, T>{});
                const ColVec<2, T> u = law.control(r);
                off_limit += (u(0) != T{1} || u(1) != T{1}) ? 1 : 0;
                law.predict();
            }
            CHECK(off_limit == 0);
            CHECK(law.integral.xi(0) == xi(0)); // held exactly, as with one input and one integrator
            CHECK(law.integral.xi(1) == xi(1));
        };
        Law<kNearlyAlike, T> constant;
        check(constant);
        typename Law<kNearlyAlike, T>::Dense dense{damp::as<T>(kNearlyAlike)};
        check(dense);
        //! N, 0 exactly at full column rank, costs the Law and its ::Tunable nothing; ::Dense holds it.
        static_assert(kNearlyAlike.integral.unseen == Matrix<2, 2>{});
        static_assert(std::is_empty_v<decltype(constant.integral.unseen)>);
        static_assert(std::is_empty_v<decltype(typename Law<kNearlyAlike, T>::Tunable{}.integral.unseen)>);
        static_assert(!std::is_empty_v<decltype(dense.integral.unseen)>);
        static_assert(!std::is_empty_v<decltype(LQI{damp::as<T>(kTracked)}.integral.unseen)>); // one input and one integrator: N on ::Dense too, a 1 × 1
    }

    TEST_CASE("tracking_time: refused when negative or not finite, carried by LQGI and by a constexpr design's Law") {
        CHECK(design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone).tracking_time == 0.0); // the default: the integrators hold, as tracking_time = 0 on a PID
        for (const double bad : {-0.1, runtime_nan(), runtime_inf()}) {
            CHECK(design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, design::AntiWindup{.tracking_time = bad}).status == design::DesignStatus::invalid_parameter);
        }

        //! An LQGI design dropped the integrators' limits when they moved out of the integral action: the filter's path did not copy it.
        const auto lqgi = design::state_feedback(
            plant(), kTs, kFree, kBound, kNoise, kIntegral, kIntegralAlone, design::IntegralLimits{.lower = -0.3, .upper = 0.3}, design::AntiWindup{.tracking_time = 0.05}
        );
        REQUIRE(lqgi.success);
        CHECK(lqgi.limits.integral.upper(0) == 0.3);
        CHECK(lqgi.tracking_time == 0.05);
        const LQGI law{lqgi.as<float>()};
        CHECK(law.integral_limits().lower[0] == -0.3f);
        CHECK(law.tracking_time() == 0.05f);
        CHECK(law.integral.unwind(0, 0) != 0.0f);

        static constexpr auto kRes = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, design::AntiWindup{.tracking_time = 0.05});
        static_assert(kRes.success);
        const Law<kRes, float>::Tunable constant;
        const LQI                       held{kRes.as<float>()};
        CHECK(constant.tracking_time() == 0.05f);
        CHECK(constant.integral.unwind(0, 0) == held.integral.unwind(0, 0));
    }

    TEST_CASE("tracking_time at run time: set_gains(res) installs a redesign's and refuses one negative or not finite, nothing changed") {
        //! It was a public member, documented as refused when negative or not finite, and nothing checked one set at run time.
        const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone, design::AntiWindup{.tracking_time = 0.05});
        REQUIRE(res.success);
        LQI law{res};
        CHECK(law.tracking_time() == 0.05);
        auto retuned = res;
        retuned.tracking_time = 0.2;
        REQUIRE(law.set_gains(retuned));
        CHECK(law.tracking_time() == 0.2);
        for (const double bad : {-0.1, runtime_nan(), runtime_inf()}) {
            auto edited = res;
            edited.tracking_time = bad;
            CHECK_FALSE(law.set_gains(edited));
            CHECK(law.tracking_time() == 0.2);
            const LQI built{edited};
            CHECK_FALSE(built.valid()); // a result edited by hand: the law does not run it
        }
        CHECK(law.set_gains(res.K)); // a retuned K keeps the tracking time
        CHECK(law.tracking_time() == 0.2);
    }

    TEST_CASE_TEMPLATE("set_limits takes the design's options on every LQ law, about a point far from 0 too, and a getter gives each back (#701)", T, float, double) {
        using test::check_limits;
        const design::ActuatorLimits     u{.lower = T{-0.75}, .upper = T{0.5}};
        const design::ActuatorRateLimits du{.lower = T{-7}, .upper = T{6}};
        const design::IntegralLimits     xi{.lower = T{-0.25}, .upper = T{0.375}};
        const design::DisturbanceLimits  d{.lower = T{-3}, .upper = T{2}};
        const auto                       demand_of = [](const auto& law, T lower, T upper) { // the law's own option, on a demand of its own
            auto o = law.state_limits();
            o.states[0] = 1;
            o.outer[0] = 0;
            o.lower = lower;
            o.upper = upper;
            return o;
        };
        constexpr design::InputDisturbance load{.walk = 1.0};
        LQR                                lqr{damp::as<T>(design::state_feedback(plant(), kTs, kFree))};
        check_limits(lqr, u, demand_of(lqr, T{-0.5}, T{0.25}));
        LQI lqi{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kBound, kRate, kIntegral, kIntegralAlone))};
        check_limits(lqi, xi, demand_of(lqi, T{-0.5}, T{0.25}), du, u); // in any order
        LQG lqg{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kRate, kNoise, load))};
        check_limits(lqg, u, du, d, demand_of(lqg, T{-0.5}, T{0.25}));
        LQGI lqgi{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone))};
        check_limits(lqgi, u, xi, demand_of(lqgi, T{-0.5}, T{0.25}));

        // About a point the limits are absolute: one that is left out, or put back, stays to the bit.
        constexpr design::OperatingPoint far{.x = {4096.1, 4096.3}, .u = {4096.7}, .y = {4096.1}};
        LQGI                             at_far{damp::as<T>(design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone, far, design::ActuatorLimits{.lower = 4095.3, .upper = 4097.9}))};
        check_limits(at_far, design::ActuatorLimits{.lower = static_cast<T>(4095.9), .upper = static_cast<T>(4097.1)}, xi, demand_of(at_far, static_cast<T>(4096.2), static_cast<T>(4096.6)));

        // One kind on a law with none of the others, and what each law has a place for.
        static_assert(!detail::limits_held<decltype(lqr), design::IntegralLimits<>> && !detail::limits_held<decltype(lqr), design::DisturbanceLimits<>> && !detail::limits_held<decltype(lqr), design::ActuatorRateLimits<>>);
        static_assert(!detail::limits_held<decltype(lqgi), design::DisturbanceLimits<>> && detail::limits_held<decltype(lqgi), design::ActuatorLimits<>, design::IntegralLimits<>, design::StateLimits<1>>);
    }

    TEST_CASE("state_limits() gives the limit back as it was given, its list padded, and set_limits puts it back or turns it off (#701)") {
        LQI        law{design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone, design::StateLimits{.states = {1}, .outer = {2, 0}, .lower = -0.3})};
        const auto given = law.state_limits();
        static_assert(std::is_same_v<decltype(given), const design::StateLimits<1, double, 3>>);
        CHECK(given.states[0] == 1);
        CHECK(given.outer[0] == 0); // in order
        CHECK(given.outer[1] == 2);
        CHECK(given.outer[2] == static_cast<size_t>(-1)); // no term
        CHECK(given.lower(0) == -0.3);
        CHECK(given.upper(0) == damp::numeric_limits<double>::max());
        const auto held = detail::Access::limits(law).demand;
        REQUIRE(law.set_limits(given));
        CHECK(detail::Access::limits(law).demand.same(held));

        REQUIRE(law.set_limits(design::StateLimits{.states = {1}})); // off
        const auto off = law.state_limits();
        CHECK(off.states[0] == static_cast<size_t>(-1));
        CHECK(off.outer[0] == static_cast<size_t>(-1));
        REQUIRE(law.set_limits(off)); // off, from the getter
        CHECK(law.state_limits().states[0] == static_cast<size_t>(-1));
        REQUIRE(law.set_limits(given)); // and on again
        CHECK(detail::Access::limits(law).demand.same(held));
    }

    TEST_CASE("set_limits refuses a box whose lower end is above its upper one, or a demand limit the law cannot hold, and changes nothing") {
        //! The limits were public members, and nothing checked one set at run time: an inverted actuator limit
        //! clamped every command to its upper end.
        const auto res = design::state_feedback(plant(), kTs, kFree, kBound, kIntegral, kIntegralAlone);
        REQUIRE(res.success);
        LQI                          law{res};
        const auto                   before = detail::Access::limits(law);
        const design::ActuatorLimits inverted{.lower = 1.0, .upper = -1.0};
        const auto                   refused = [&](const auto&... lim) {
            const bool taken = law.set_limits(lim...);
            const auto now = detail::Access::limits(law);
            return !taken && now.actuator.lower(0) == before.actuator.lower(0) && now.actuator.upper(0) == before.actuator.upper(0)
                && now.integral.lower(0) == before.integral.lower(0) && now.integral.upper(0) == before.integral.upper(0)
                && now.demand.same(before.demand);
        };
        CHECK(refused(inverted, design::IntegralLimits{.lower = -0.1, .upper = 0.1})); // a good limit beside it is not taken either
        CHECK(refused(design::IntegralLimits{.lower = 1.0, .upper = -1.0}));
        CHECK(refused(design::StateLimits{.states = {2}, .outer = {0}}));                                                    // the integrator: not a plant state
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {1}}));                                                    // asks of itself
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {3}}));                                                    // past the terms
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {0, 0}}));                                                 // listed twice
        CHECK(refused(design::StateLimits{.states = {static_cast<size_t>(-1)}, .outer = {0}, .lower = -1.0, .upper = 1.0})); // no state
        CHECK(refused(design::StateLimits{.states = {1}, .lower = -1.0, .upper = 1.0}));                                     // ends and no outer term: not the limit off
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {static_cast<size_t>(-1)}, .upper = 1.0}));                // the same, written out
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {0}, .upper = 1.0, .softness = {.upper = {0.5}}}));        // a softness: an MPC's
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {0, static_cast<size_t>(-1), 2}}));                        // a gap in its list
        CHECK(refused(design::StateLimits{.states = {1}, .outer = {0}, .lower = 1.0, .upper = -1.0}));
        CHECK(refused(design::ActuatorLimits{.lower = -0.5, .upper = 0.5}, design::StateLimits{.states = {2}, .outer = {0}}));
        law.update(ColVec{100.0, 0.0});
        CHECK(law.control(ColVec{0.0}) == -kLimit); // the design's box, still

        //! Every LQ law refuses one, and an LQG with a disturbance model an inverted disturbance limit too.
        const auto inverted_refused = [&](auto runtime) {
            const auto u = runtime.actuator_limits();
            return !runtime.set_limits(inverted) && runtime.actuator_limits().lower[0] == u.lower[0] && runtime.actuator_limits().upper[0] == u.upper[0];
        };
        CHECK(inverted_refused(LQR{design::state_feedback(plant(), kTs, kFree, kBound)}));
        CHECK(inverted_refused(LQG{design::state_feedback(plant(), kTs, kFree, kBound, kNoise)}));
        CHECK(inverted_refused(LQGI{design::state_feedback(plant(), kTs, kFree, kBound, kNoise, kIntegral, kIntegralAlone)}));
        LQG of{design::state_feedback(plant(), kTs, kFree, kBound, kNoise, design::InputDisturbance{.walk = 1.0})};
        CHECK(inverted_refused(of));
        CHECK_FALSE(of.set_limits(design::DisturbanceLimits{.lower = 1.0, .upper = -1.0}));
        CHECK(of.disturbance_limits().upper[0] == damp::numeric_limits<double>::max());
        CHECK(of.set_limits(design::DisturbanceLimits{.lower = -0.2, .upper = 0.2}));
        CHECK(of.disturbance_limits().upper[0] == 0.2);
    }

    TEST_CASE("a constexpr design's Law sets its limits as the runtime does, within its structure; its Law's are the type's, its demand limit among them") {
        static constexpr StateSpace          kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
        static constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0, 2}, .lower = -0.3, .upper = 0.3};
        static constexpr auto                kRes = design::state_feedback(kMass, kTs, kFree, kBound, kSpeed, design::IntegralAction{.Q = 80.0});
        static_assert(kRes.success);
        static constinit Law<kRes, float>::Tunable at_start{}; // its limits taken in the constructor, constant-evaluated
        Law<kRes, float>::Tunable                  law{};
        Law<kRes, float>                           constant{};
        LQI                                        held{kRes.as<float>()};
        CHECK(at_start.actuator_limits().upper[0] == static_cast<float>(kLimit));
        CHECK(at_start.integral_limits().upper[0] == damp::numeric_limits<float>::max());
        //! Law's limits are the type's, as its gains are: it reports the design's, demand limit and all.
        static_assert(ReadsLimits<Law<kRes, float>> && !HoldsLimits<Law<kRes, float>>);
        CHECK(detail::Access::limits(constant).demand.same(detail::Access::limits(held).demand));
        CHECK(constant.state_limits().states[0] == 1);
        CHECK(constant.actuator_limits().upper[0] == static_cast<float>(kLimit));
        const design::ActuatorLimits lim{.lower = -0.5f, .upper = 0.5f};
        //! The design gives no IntegralAction::limits: its Law holds none and reads them back unbounded, and
        //! one added does not compile; the runtime with members takes them.
        const design::IntegralLimits integral{.lower = -0.2f, .upper = 0.2f};
        static_assert(!detail::limits_held<Law<kRes, float>::Tunable, design::IntegralLimits<>> && detail::limits_held<decltype(held), design::IntegralLimits<>>);
        CHECK(law.actuator_limits().upper[0] == static_cast<float>(kLimit));
        CHECK(held.set_limits(integral));
        CHECK(held.actuator_limits().upper[0] == static_cast<float>(kLimit)); // the kind left out stays
        REQUIRE(held.set_limits(lim, design::IntegralLimits<>{}));
        REQUIRE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == 0.5f);
        CHECK(law.integral_limits().lower[0] == -damp::numeric_limits<float>::max());
        for (int k = 0; k < 50; ++k) {
            const ColVec<2, float> x{-4.0f + (0.01f * static_cast<float>(k)), 0.0f};
            const float            u = law.step(1.0f, x);
            CHECK(within_ulps(u, held.step(1.0f, x), 64.0f, 1.0f));
            CHECK(damp::abs(u) <= 0.5f);
        }

        //! The design gives a demand limit, so its Law holds one: another, or none, is taken as the runtime takes it.
        const design::ActuatorLimits less{.lower = -0.1f, .upper = 0.1f};
        const design::StateLimits    other{.states = {1}, .outer = {0}, .lower = -0.3f, .upper = 0.3f};
        CHECK(law.set_limits(less, other));
        CHECK(detail::Access::limits(law).demand.same(detail::DemandTerms<3, float>(other)));
        CHECK(law.set_limits(design::StateLimits{.states = {1}}));
        CHECK(law.state_limits().states[0] == static_cast<size_t>(-1));
        CHECK(law.actuator_limits().upper[0] == 0.1f);
        CHECK(held.set_limits(less, design::StateLimits{.states = {1}}));
        CHECK(held.state_limits().states[0] == static_cast<size_t>(-1));
    }

    TEST_CASE("an ActuatorRateLimits costs an LQ law its box and the move's, and the base of the move where it keeps no record") {
        //! With the option a law holds the box (NU ends a side) and the
        //! move a tick at the law's period, a second box formed where the limit is set, so no
        //! tick converts the rate (#219). An LQR, which keeps no record of its command, holds the base
        //! of its next move too; the others read it from the record they keep for their integrators,
        //! filter or delay states, and keep the feedforward in it for the move (the integrators take a
        //! feedforward into what they compare with, and keep none). On Law the boxes are the type's: it
        //! holds that one scalar alone. Relations,
        //! not sizes, so a change to every law's members leaves them be (#274).
        static constexpr auto kLqr = design::state_feedback(plant(), kTs, kFree);
        static constexpr auto kLqi = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone);
        static constexpr auto kLqg = design::state_feedback(plant(), kTs, kFree, kNoise);
        static constexpr auto kLqgi = design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone);
        static constexpr auto kLqgDist = design::state_feedback(plant(), kTs, kFree, kNoise, design::InputDisturbance{.walk = 1.0});
        static constexpr auto kLqrRate = design::state_feedback(plant(), kTs, kFree, kRate);
        static constexpr auto kLqiRate = design::state_feedback(plant(), kTs, kFree, kIntegral, kIntegralAlone, kRate);
        static constexpr auto kLqgRate = design::state_feedback(plant(), kTs, kFree, kNoise, kRate);
        static constexpr auto kLqgiRate = design::state_feedback(plant(), kTs, kFree, kNoise, kIntegral, kIntegralAlone, kRate);
        static constexpr auto kLqgDistRate = design::state_feedback(plant(), kTs, kFree, kNoise, design::InputDisturbance{.walk = 1.0}, kRate);
        static_assert(std::is_same_v<decltype(LQR{kLqr}), LQR<LqShape{.nx = 2, .nu = 1}, double>>);          // without: the type it was
        constexpr size_t kBoxes = 4;                                                                         // the box and the move's box, for one input: the law has its period either way
        static_assert(sizeof(LQR{kLqrRate}) == sizeof(LQR{kLqr}) + ((kBoxes + 1) * sizeof(double)));         // and the base of the move
        static_assert(sizeof(LQI{kLqiRate}) == sizeof(LQI{kLqi}) + ((kBoxes + 1) * sizeof(double)));         // and the feedforward
        static_assert(sizeof(LQG{kLqgRate}) == sizeof(LQG{kLqg}) + ((kBoxes + 1) * sizeof(double)));         // and the feedforward
        static_assert(sizeof(LQGI{kLqgiRate}) == sizeof(LQGI{kLqgi}) + ((kBoxes + 1) * sizeof(double)));     // and the feedforward
        static_assert(sizeof(LQG{kLqgDistRate}) == sizeof(LQG{kLqgDist}) + ((kBoxes + 1) * sizeof(double))); // and the feedforward
        static_assert(sizeof(Law<kLqrRate, float>) <= sizeof(Law<kLqr, float>) + (2 * sizeof(float)));       // the base of the move, and saturated()'s flag
        static_assert(sizeof(Law<kLqiRate, float>) <= sizeof(Law<kLqi, float>) + (2 * sizeof(float)));       // the feedforward, and the flag
        static_assert(sizeof(Law<kLqgRate, float>) == sizeof(Law<kLqg, float>) + sizeof(float));             // the feedforward
        static_assert(sizeof(Law<kLqgiRate, float>) == sizeof(Law<kLqgi, float>) + sizeof(float));
        static_assert(sizeof(Law<kLqgDistRate, float>) == sizeof(Law<kLqgDist, float>) + sizeof(float));
    }

    TEST_CASE("an LQ law's limits and an MPC's are read and set the same way, and both bind from the next tick") {
        constexpr StateSpace double_integrator{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
        design::MPCCost      w{.Qy = {}, .Rdu = 0.05};
        const auto           lq = design::state_feedback(double_integrator, design::LQRCost{.Q = Matrix<2, 2>::identity(), .R = {0.01}});
        const auto           mpc = design::mpc<20, 8>(double_integrator, w); // a regulator, as the LQR is: control()
        REQUIRE(lq.success);
        REQUIRE(mpc.success);
        LQR          lqr{lq};
        MPC          law{mpc};
        const ColVec far{-1.0, 0.0};
        lqr.update(far);
        law.update(far);
        REQUIRE(lqr.control() > 0.1);
        REQUIRE(law.control() > 0.1);

        REQUIRE(lqr.set_limits(design::ActuatorLimits{.lower = -0.1, .upper = 0.1}));
        REQUIRE(law.set_limits(design::ActuatorLimits{.lower = -0.1, .upper = 0.1}));
        CHECK(lqr.control() == 0.1);
        CHECK(law.control() == doctest::Approx(0.1).epsilon(1e-12));
        CHECK(law.last_qp_status() == QPStatus::Success);

        CHECK_FALSE(lqr.set_limits(design::ActuatorLimits{.lower = 0.1, .upper = -0.1}));
        CHECK_FALSE(law.set_limits(design::ActuatorLimits{.lower = 0.1, .upper = -0.1}));
        CHECK(lqr.actuator_limits().upper[0] == 0.1);
        CHECK(law.actuator_limits().upper[0] == 0.1);
    }
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A design about an operating point (#336): the linearization as the plant, or an OperatingPoint
// option, and a law in absolute units. Each law is checked against the hand-offset law it
// replaces, the same design without the point ticked on x − x_op, y − y_op and r − y_op with
// u_op added to its command and its limits shifted by u_op, to a few ulps.
//
// The rule these tests hold every runtime to (AGENTS.md, "Operating point"): what a caller passes
// in or reads out is absolute, the deviation is inside. So the estimators' state() and step() are
// checked as estimates, set_operating_point with the plant's point, and a StateLimits with its
// ends as values of the state.

#include <type_traits>
#include <utility>

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/access.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

// A cart on a slope: a double integrator, its point the one a slope's pull of 2 holds at x = 0.5.
constexpr StateSpace             kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}}; // y off C·x: a sensor with its own offset
constexpr double                 kLow = -1.0;
constexpr double                 kHigh = 3.0;
constexpr design::LQRCost        kWeights{.Q = Matrix{{4.0, 0.0}, {0.0, 0.5}}, .R = 0.2};

constexpr auto kLqr = design::state_feedback(kCart, kTs, kWeights, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto kLqrHand = design::state_feedback(kCart, kTs, kWeights, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr auto kLqrZero = design::state_feedback(kCart, kTs, kWeights, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}});
constexpr auto kLqrNone = design::state_feedback(kCart, kTs, kWeights, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}});

constexpr auto kLqi = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto kLqiHand = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});

constexpr design::KalmanNoise kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr auto                kLqg = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                kLqgHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr auto                kLqgDist = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                kLqgDistHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});

static_assert(kLqr.success && kLqrHand.success && kLqrZero.success && kLqi.success && kLqiHand.success && kLqg.success && kLqgHand.success && kLqgDist.success && kLqgDistHand.success);

// The input two thirds of a period late, two delay states per input, on the measured state.
constexpr design::InputDelay<2> kDelay{0.015};
constexpr auto                  kLqrDelay = design::state_feedback(kCart, kTs, kWeights, kDelay, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                  kLqrDelayHand = design::state_feedback(kCart, kTs, kWeights, kDelay, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr auto                  kLqiDelay = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, kDelay, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                  kLqiDelayHand = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, kDelay, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
static_assert(kLqrDelay.success && kLqrDelayHand.success && kLqiDelay.success && kLqiDelayHand.success);

// The filter, the target and the regulators that compose by hand what the laws above hold.
constexpr design::InputDisturbance    kLoad{.walk = 1e-2};
constexpr auto                        kKfAbout = design::kalman(kCart, kTs, kNoise, kLoad, kPoint);
constexpr auto                        kKfPlain = design::kalman(kCart, kTs, kNoise, kLoad);
constexpr auto                        kTgAbout = design::detail::steady_state_target(kCart, kTs, kLoad, kPoint);
constexpr auto                        kTgPlain = design::detail::steady_state_target(kCart, kTs, kLoad);
constexpr auto                        kKfP = design::kalman(kCart, kTs, kNoise, kPoint);
constexpr auto                        kKf = design::kalman(kCart, kTs, kNoise);
constexpr auto                        kLqgReg = design::state_feedback(kCart, kTs, kWeights, kNoise, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                        kLqgRegHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {1.0}}};
constexpr auto                        kLqrPush = design::state_feedback(kCart, kTs, kWeights, kPush, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kPoint);
constexpr auto                        kLqrPushHand = design::state_feedback(kCart, kTs, kWeights, kPush, design::ActuatorLimits{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}});
static_assert(kKfAbout.success && kKfPlain.success && kTgAbout.success && kTgPlain.success && kKfP.success && kKf.success && kLqgReg.success && kLqgRegHand.success && kLqrPush.success && kLqrPushHand.success);

// A point far from 0 against the loop's resolution in float: x_op = 4096, where a float resolves 4.9e-4.
// A motor driving a load through a shaft: the current, the motor's speed, the shaft's torque and the load's
// speed, which r is. Its steady state moves every state and the voltage with r, and only the speeds by r itself.
constexpr StateSpace kServo{
    .A = Matrix{{-200.0, -20.0, 0.0, 0.0}, {100.0, -1.0, -500.0, 0.0}, {0.0, 40.0, 0.0, -40.0}, {0.0, 0.0, 100.0, -2.0}},
    .B = Matrix{{400.0}, {0.0}, {0.0}, {0.0}},
    .C = Matrix{{0.0, 0.0, 0.0, 1.0}},
};
constexpr design::LQRCost        kServoCost{.Q = Matrix{{0.1, 0.0, 0.0, 0.0}, {0.0, 0.1, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 10.0}}, .R = 1.0};
constexpr design::OperatingPoint kServoFar{.x = {4096.0, 4096.0, 4096.0, 4096.0}, .u = {2.0}, .y = {4096.0}};
constexpr design::StateLimits    kServoDemand{.states = {0}, .outer = {2, 3, 4}, .lower = -0.5, .upper = 0.5};         // a deviation's
constexpr design::StateLimits    kServoDemandFar{.states = {0}, .outer = {2, 3, 4}, .lower = 4095.5, .upper = 4096.5}; // the same, absolute
constexpr auto                   kServoLqrFar = design::state_feedback(kServo, kTs, kServoCost, design::TrackedOutputs{}, kServoFar);
constexpr auto                   kServoLqrHand = design::state_feedback(kServo, kTs, kServoCost, design::TrackedOutputs{});
constexpr auto                   kServoLqiFar = design::state_feedback(kServo, kTs, kServoCost, design::IntegralAction{.Q = 50.0}, kServoDemandFar, kServoFar);
constexpr auto                   kServoLqiHand = design::state_feedback(kServo, kTs, kServoCost, design::IntegralAction{.Q = 50.0}, kServoDemand);

// The same servo's regulators under a load torque measured: the steady state under it moves the current, the shaft's torque and the voltage.
constexpr design::MeasuredDisturbance kServoPush{.Bd = Matrix{{0.0}, {0.0}, {0.0}, {1.0}}};
constexpr design::KalmanNoise         kServoNoise{.Q = Matrix<4, 4>::identity() * 1e-2, .R = 1e-4};
constexpr auto                        kServoPushLqrFar = design::state_feedback(kServo, kTs, kServoCost, kServoPush, kServoFar);
constexpr auto                        kServoPushLqrHand = design::state_feedback(kServo, kTs, kServoCost, kServoPush);
constexpr auto                        kServoPushLqgFar = design::state_feedback(kServo, kTs, kServoCost, kServoNoise, kServoPush, kServoFar);
constexpr auto                        kServoPushLqgHand = design::state_feedback(kServo, kTs, kServoCost, kServoNoise, kServoPush);
static_assert(kServoPushLqrFar.success && kServoPushLqrHand.success && kServoPushLqgFar.success && kServoPushLqgHand.success);

constexpr design::OperatingPoint kFar{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr auto                   kLqgFar = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, kFar);
constexpr auto                   kLqgFarHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}});
constexpr auto                   kLqgRegFar = design::state_feedback(kCart, kTs, kWeights, kNoise, kFar);
constexpr auto                   kLqgRegFarHand = design::state_feedback(kCart, kTs, kWeights, kNoise);
constexpr auto                   kLqgDistFar = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, kFar);
constexpr auto                   kLqgDistFarHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2});
constexpr auto                   kLqgiFar = design::state_feedback(kCart, kTs, kWeights, kNoise, design::IntegralAction{.Q = 20.0}, kFar);
constexpr auto                   kLqgiFarHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::IntegralAction{.Q = 20.0});
constexpr auto                   kKfFar = design::kalman(kCart, kTs, kNoise, kFar);
constexpr auto                   kLqrDelayFar = design::state_feedback(kCart, kTs, kWeights, kDelay, kFar);
constexpr auto                   kLqrDelayFarHand = design::state_feedback(kCart, kTs, kWeights, kDelay);
constexpr auto                   kLqgDelayFar = design::state_feedback(kCart, kTs, kWeights, kNoise, kDelay, kFar);
constexpr auto                   kLqgDelayFarHand = design::state_feedback(kCart, kTs, kWeights, kNoise, kDelay);
constexpr auto                   kLqrPushDelayFar = design::state_feedback(kCart, kTs, kWeights, kPush, kDelay, kFar); // its target moves with d: the trajectory comes less the point first
constexpr auto                   kLqrPushDelayFarHand = design::state_feedback(kCart, kTs, kWeights, kPush, kDelay);
static_assert(kLqrDelayFar.success && kLqrDelayFarHand.success && kLqgDelayFar.success && kLqgDelayFarHand.success && kLqrPushDelayFar.success && kLqrPushDelayFarHand.success);
static_assert(kLqgFar.success && kLqgFarHand.success && kLqgRegFar.success && kLqgRegFarHand.success && kLqgDistFar.success && kLqgDistFarHand.success && kLqgiFar.success && kLqgiFarHand.success && kKfFar.success);

// Two carts, each input pushing a little on the other's, the first on a spring that its input holds: both positions
// tracked, the first integrated, the second held offset-free by the disturbance model (#567).
constexpr StateSpace kCarts{
    .A = Matrix{{0.0, 1.0, 0.0, 0.0}, {-0.25, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.0, 0.0, 0.0, 0.0}},
    .B = Matrix{{0.0, 0.0}, {1.0, 0.0}, {0.0, 0.0}, {0.25, 1.0}},
    .C = Matrix{{1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}},
};
constexpr design::LQRCost          kCartsCost{.Q = diag(4.0, 0.5, 4.0, 0.5), .R = diag(0.2, 0.2)};
constexpr design::KalmanNoise      kCartsNoise{.Q = diag(1e-4, 1e-2, 1e-4, 1e-2), .R = diag(1e-4, 1e-4)};
constexpr design::TrackedOutputs   kCartsTracked{0, 1};
constexpr design::IntegralAction   kCartsIntegral{.Q = 20.0, .outputs = {0}};
constexpr design::InputDisturbance kCartsLoad{.outputs = {1}, .walk = diag(1e-2, 1e-2)};
constexpr design::OperatingPoint   kCartsFar{.x = {4096.0, 0.0, 4096.0, 0.0}, .u = {2.0, 1.0}, .y = {4096.0, 4096.0}};
constexpr auto                     kLqgiDistFar = design::state_feedback(kCarts, kTs, kCartsCost, kCartsNoise, kCartsTracked, kCartsIntegral, kCartsLoad, kCartsFar);
constexpr auto                     kLqgiDistFarHand = design::state_feedback(kCarts, kTs, kCartsCost, kCartsNoise, kCartsTracked, kCartsIntegral, kCartsLoad);
static_assert(kLqgiDistFar.success && kLqgiDistFarHand.success);

// An InitialEstimate is absolute, as reset(x0) takes it: about kFar the hand-offset design's is its offset.
constexpr design::InitialCovariance kStartP0{.P0 = Matrix{{0.5, 0.1}, {0.1, 0.25}}};
constexpr auto                      kLqgDistFarStart = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, kFar, design::InitialEstimate{4096.25, -0.5});
constexpr auto                      kLqgDistFarStartHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::InitialEstimate{0.25, -0.5});
constexpr auto                      kKfFarStart = design::kalman(kCart, kTs, kNoise, kFar, design::InitialEstimate{4096.25, -0.5}, kStartP0);
static_assert(kLqgDistFarStart.success && kLqgDistFarStartHand.success && kKfFarStart.success);
static_assert(kKfFarStart.x0(0) == 0.25 && kKfFarStart.x0(1) == -0.5); // the design holds the offset from the point, formed once

// The cart read through a gear, y = 0.3·x, at the far point: y_op is off the float grid, and the target for a
// reference on y's grid is off x's, where kCart's (x_t = r) falls on it. A disturbance model's anchor is that target.
constexpr StateSpace             kGeared{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{0.3, 0.0}}};
constexpr design::OperatingPoint kFarGeared{.x = {4096.0, 0.0}, .u = {2.0}, .y = {0.3 * 4096.0}};
constexpr auto                   kLqgDistGeared = design::state_feedback(kGeared, kTs, kWeights, kNoise, kLoad, kFarGeared);
constexpr auto                   kLqgDistGearedHand = design::state_feedback(kGeared, kTs, kWeights, kNoise, kLoad);
constexpr auto                   kLqgPushGeared = design::state_feedback(kGeared, kTs, kWeights, kNoise, kLoad, kPush, kFarGeared);
constexpr auto                   kLqgPushGearedHand = design::state_feedback(kGeared, kTs, kWeights, kNoise, kLoad, kPush);
static_assert(kLqgDistGeared.success && kLqgDistGearedHand.success && kLqgPushGeared.success && kLqgPushGearedHand.success);

// A speed asked of the cart: the point at v_op = 0.3, and what the position asks of the speed held to 0.1 … 0.5, in the speed's own units.
constexpr design::OperatingPoint kMoving{.x = {0.5, 0.3}, .u = {2.0}, .y = {0.7}};
constexpr design::OperatingPoint kSlower{.x = {0.5, 0.1}, .u = {2.0}, .y = {0.7}};
constexpr auto                   kLqrSpeed = design::state_feedback(kCart, kTs, kWeights, design::StateLimits{.states = {1}, .outer = {0}, .lower = 0.1, .upper = 0.5}, kMoving);
constexpr auto                   kLqrSpeedHand = design::state_feedback(kCart, kTs, kWeights, design::StateLimits{.states = {1}, .outer = {0}, .lower = -0.2, .upper = 0.2}); // the same box, as a deviation from v_op
constexpr auto                   kLqrMoving = design::state_feedback(kCart, kTs, kWeights, kMoving);
constexpr auto                   kLqgSpeed = design::state_feedback(kCart, kTs, kWeights, kNoise, design::StateLimits{.states = {1}, .outer = {0}, .lower = 0.1, .upper = 0.5}, kMoving);
constexpr auto                   kLqgSpeedHand = design::state_feedback(kCart, kTs, kWeights, kNoise, design::StateLimits{.states = {1}, .outer = {0}, .lower = -0.2, .upper = 0.2});
static_assert(kLqrSpeed.success && kLqrSpeedHand.success && kLqrMoving.success && kLqgSpeed.success && kLqgSpeedHand.success);

// A filter whose model holds more than the plant: two delay states of the input, then a reading one period late.
constexpr design::OperatingPoint kOther{.x = {-0.25, 0.0}, .u = {-0.5}, .y = {-0.1}};
constexpr auto                   kKfLate = design::kalman(kCart, kTs, kNoise, kDelay, design::OutputDelay<1>{kTs}, kPoint);
constexpr auto                   kKfLateThere = design::kalman(kCart, kTs, kNoise, kDelay, design::OutputDelay<1>{kTs}, kOther);
constexpr auto                   kKfLatePlain = design::kalman(kCart, kTs, kNoise, kDelay, design::OutputDelay<1>{kTs});
constexpr auto                   kLqgPush = design::state_feedback(kCart, kTs, kWeights, kNoise, kPush, kPoint);
static_assert(kKfLate.success && kKfLateThere.success && kKfLatePlain.success && kLqgPush.success);

// A sampled cart whose reading takes half the input (D ≠ 0), at rest at its point: y_op = C·x_op + D·u_op.
constexpr StateSpace             kFed{.A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.0}, {kTs}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.5}}, .Ts = kTs};
constexpr design::OperatingPoint kFedPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {1.5}};
constexpr auto                   kLqiFed = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0}, kFedPoint);
constexpr auto                   kLqgiFed = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0}, kNoise, kFedPoint);
static_assert(kLqiFed.success && kLqgiFed.success);

// The same cart far from 0, y_op = x_op + D·u_op, and the laws on its deviations by hand.
constexpr design::OperatingPoint kFedFar{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4097.0}};
constexpr auto                   kLqiFedFar = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0}, kFedFar);
constexpr auto                   kLqiFedFarHand = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0});
constexpr auto                   kLqgiFedFar = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0}, kNoise, kFedFar);
constexpr auto                   kLqgiFedFarHand = design::state_feedback(kFed, kWeights, design::IntegralAction{.Q = 20.0}, kNoise);
static_assert(kLqiFedFar.success && kLqiFedFarHand.success && kLqgiFedFar.success && kLqgiFedFarHand.success);

// The model the loops below run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x = kPoint.x.as<T>();
    ColVec<1, T> u = kPoint.u.as<T>();
    ColVec<1, T> y = kPoint.y.as<T>();
};

/** @brief The plant's next deviation from the point under the absolute input @p u. */
template<typename T>
ColVec<2, T> next(const ColVec<2, T>& dx, const ColVec<1, T>& u, const Point<T>& p) {
    return ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec<1, T>(u - p.u)));
}

/** @brief A measured-state law about the point against the hand-offset one, ticked through a step that saturates. */
template<typename T, typename Law, typename Hand>
void check_measured(Law& law, Hand& hand) {
    const Point<T> p{};
    ColVec<2, T>   dx{static_cast<T>(0.4), T{0}};
    for (int k = 0; k < 300; ++k) {
        const ColVec<2, T> x = dx + p.x;
        const ColVec<1, T> u = law.step(x);
        const ColVec<1, T> u_hand = hand.step(dx) + p.u(0);
        CHECK(within_ulps(u(0), u_hand(0), T{16}, damp::abs(p.u(0))));
        CHECK(u(0) >= static_cast<T>(kLow));
        CHECK(u(0) <= static_cast<T>(kHigh));
        dx = next(dx, u, p);
    }
}

/** @brief An LQI about the point against the hand-offset one: r in y's units, a clamp it winds against, and a clamp after the law reported with back_calculate. */
template<typename T, typename Law, typename Hand>
void check_integral(Law& law, Hand& hand) {
    const Point<T>     p{};
    ColVec<2, T>       dx{};
    const ColVec<1, T> r{static_cast<T>(2.2)}; // far: the command rides its limit
    const ColVec<1, T> rail{static_cast<T>(2.5)};
    for (int k = 0; k < 400; ++k) {
        const ColVec<2, T> x = dx + p.x;
        const ColVec<1, T> u = law.step(r, x);
        const ColVec<1, T> u_hand = hand.step(ColVec<1, T>(r - p.y), dx) + p.u(0);
        CHECK(within_ulps(u(0), u_hand(0), T{64}, damp::abs(p.u(0))));
        const ColVec<1, T> applied{damp::min(u(0), rail(0))}; // an actuator's own clamp, after the law
        law.back_calculate(applied);
        hand.back_calculate(ColVec<1, T>(applied - p.u));
        dx = next(dx, applied, p);
    }
    CHECK(within_ulps(law.integral.xi(0), hand.integral.xi(0), T{64}, T{1}));
}

/** @brief A law on a filter about the point against the hand-offset one: absolute readings and r. */
template<typename T, typename Law, typename Hand>
void check_filtered(Law& law, Hand& hand) {
    const Point<T>     p{};
    ColVec<2, T>       dx{static_cast<T>(-0.3), T{0}};
    const ColVec<1, T> r{static_cast<T>(1.0)};
    for (int k = 0; k < 300; ++k) {
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        const ColVec<1, T> u = law.step(r, ColVec<1, T>(dy + p.y));
        const ColVec<1, T> u_hand = hand.step(ColVec<1, T>(r - p.y), dy) + p.u(0);
        CHECK(within_ulps(u(0), u_hand(0), T{64}, damp::abs(p.u(0))));
        dx = next(dx, u, p);
    }
    CHECK(within_ulps(law.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{64}, T{1}));
}

/** @brief Whether @p L takes set_operating_point. */
template<typename L>
concept moves_point = requires(L law) { law.set_operating_point(kPoint); };

/** @brief An LQG regulator about the point and the hand-offset one, each about a planned trajectory in absolute units: the hand law's is less the point. */
template<typename T, typename Law, typename Hand>
void check_trajectory(Law& law, Hand& hand) {
    const Point<T> p{};
    ColVec<2, T>   dx{static_cast<T>(-0.2), T{0}};
    for (int k = 0; k < 200; ++k) {
        const T            s = static_cast<T>(0.002) * static_cast<T>(k);
        const ColVec<2, T> x_ref{static_cast<T>(0.5) + s, static_cast<T>(0.2)}; // absolute
        const ColVec<1, T> u_ref{static_cast<T>(2.1)};
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        const ColVec<1, T> u = law.step(x_ref, u_ref, ColVec<1, T>(dy + p.y));
        const ColVec<1, T> u_hand = hand.step(ColVec<2, T>(x_ref - p.x), ColVec<1, T>(u_ref - p.u), dy) + p.u(0);
        CHECK(within_ulps(u(0), u_hand(0), T{64}, damp::abs(p.u(0))));
        dx = next(dx, u, p);
    }
}

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through, so no arithmetic of the test's folds into the law's. */
inline float handed_over(float v) {
    volatile float held = v;
    return held;
}

/**
 * @brief A law on a filter about the far point against the hand-offset one, both given the same
 *        float reading: @p tick ticks the law about the point on the absolute reading, @p hand_tick
 *        the hand law on its deviation, which y − y_op gives exactly.
 *
 * The reading is handed over as a sensor's is: a test that forms y_op + δy where the compiler sees
 * it gives fast-math the δy back for free, and shows a precision no firmware gets.
 */
template<typename Law, typename Hand, typename Tick, typename HandTick>
void check_far(Law& law, Hand& hand, const Tick& tick, const HandTick& hand_tick, const design::OperatingPoint<2, 1, 1, double>& point = kFar, float gear = 1.0f) {
    const float      y_op = static_cast<float>(point.y(0));
    const float      u_op = static_cast<float>(point.u(0));
    ColVec<2, float> dx{-0.3f, 0.0f};
    for (int k = 0; k < 300; ++k) {
        const float y = handed_over((gear * dx(0)) + y_op); // the reading y = gear·x, as the sensor rounds it
        const float u = tick(law, y, k);
        const float u_hand = hand_tick(hand, handed_over(y - y_op), k) + u_op;
        CHECK(within_ulps(u, u_hand, 64.0f, u_op)); // 1e5 ulps off where the estimate went to absolute units and back, or fast-math regrouped y − y_op with C·x̂
        dx = ColVec<2, float>((kModel.A.as<float>() * dx) + (kModel.B.as<float>() * ColVec{u - u_op}));
    }
}

/** @brief check_far on the Law, ::Tunable, and ::Dense of the design @p Res against the hand design @p Hand. */
template<const auto& Res, const auto& Hand, typename Tick, typename HandTick>
void check_far_stores(const Tick& tick, const HandTick& hand_tick) {
    {
        Law<Res, float>  law;
        Law<Hand, float> hand;
        check_far(law, hand, tick, hand_tick);
    }
    {
        typename Law<Res, float>::Tunable  law;
        typename Law<Hand, float>::Tunable hand;
        check_far(law, hand, tick, hand_tick);
    }
    {
        typename Law<Res, float>::Dense  law{damp::as<float>(Res)};
        typename Law<Hand, float>::Dense hand{damp::as<float>(Hand)};
        check_far(law, hand, tick, hand_tick);
    }
}

/** @brief Each entry of @p v handed over. */
template<size_t N>
ColVec<N, float> handed_over(ColVec<N, float> v) {
    for (size_t i = 0; i < N; ++i) {
        v(i) = handed_over(v(i));
    }
    return v;
}

/**
 * @brief A law on a filter about the far point @p start whose point moves at run time, by @p move
 *        every 50 ticks, as a law that follows far travel re-centres it, against the hand-offset law
 *        about @p start that never moves: the readings and r, @p dr from the point, handed over, and
 *        @p load on the input of @p plant, sampled
 *
 * @p move takes the point from one rest point to another. Each move leaves the estimate absolute
 * and where it was, d̂ (it has no point) and the integrators untouched, and the command the one
 * about @p start, so no move bumps it. The outputs then settle at r under the load.
 */
template<typename Law, typename Hand, size_t NX, size_t NU, size_t NY>
void check_moving_point(
    Law& law, Hand& hand, const StateSpace<NX, NU, NY>& plant, const design::OperatingPoint<NX, NU, NY, double>& start, const design::OperatingPoint<NX, NU, NY, double>& move, const ColVec<NY, float>& dr,
    const ColVec<NU, float>& load
) {
    const Matrix<NX, NX, float> A = damp::as<float>(plant.A);
    const Matrix<NX, NU, float> B = damp::as<float>(plant.B);
    const Matrix<NY, NX, float> C = damp::as<float>(plant.C);
    const ColVec<NU, float>     u_far = damp::as<float>(start.u);
    const ColVec<NY, float>     y_far = damp::as<float>(start.y);
    const float                 u_scale = u_far(0);
    auto                        point = start;
    ColVec<NX, float>           dx{};
    dx(0) = -0.3f;
    for (int k = 0; k < 400; ++k) {
        if (k % 50 == 49) {
            const Law before = law;
            point = {.x = ColVec<NX>(point.x + move.x), .u = ColVec<NU>(point.u + move.u), .y = ColVec<NY>(point.y + move.y)};
            REQUIRE(law.set_operating_point(damp::as<float>(point)));
            CHECK(within_ulps(law.state_estimate(), before.state_estimate(), 1.0f)); // absolute and continuous: the stored deviation moved by the point's change, exactly
            if constexpr (requires { law.disturbance_estimate(); }) {
                CHECK(law.disturbance_estimate() == before.disturbance_estimate()); // d̂ has no point: not touched
            }
            if constexpr (requires { law.integral.xi(0); }) {
                CHECK(law.integral.xi(0) == before.integral.xi(0)); // nor has ξ
            }
        }
        const ColVec<NY, float> r = handed_over(ColVec<NY, float>(y_far + dr));
        const ColVec<NY, float> y = handed_over(ColVec<NY, float>((C * dx) + y_far));
        const ColVec<NU, float> u{law.step(r, y)};
        const ColVec<NU, float> u_hand = ColVec<NU, float>{hand.step(handed_over(ColVec<NY, float>(r - y_far)), handed_over(ColVec<NY, float>(y - y_far)))} + u_far;
        // The moved law is the law about the far point, no bump at a move: after one the two hold their deviations at
        // different magnitudes, so their rounding parts, to 2.5e-5 on the cart; a move formed absolute and taken back was 1.8e-3.
        CHECK(within_ulps(u, u_hand, 256.0f, u_scale));
        hand.back_calculate(handed_over(ColVec<NU, float>(u - u_far))); // the input the plant took: the compensator alone would amplify the two laws' rounding apart
        dx = ColVec<NX, float>((A * dx) + (B * ColVec<NU, float>(u - u_far + load)));
    }
    CHECK(point.x(0) == start.x(0) + (8.0 * move.x(0)));
    CHECK((ColVec<NY, float>(C * dx) - dr).norm() < 0.05f);
}

/**
 * @brief An LQI (@p Filtered false: on the measured state) or LQGI on kFed about kFedFar against
 *        the hand-offset one, given the same float readings and r, handed over, and the hand law
 *        the input the plant took: every fifth tick misses its control, so the plant runs a second
 *        period on the same input and both laws predict twice (#403).
 */
template<bool Filtered, typename Law, typename Hand>
void check_far_fed(Law& law, Hand& hand) {
    const float               u_op = static_cast<float>(kFedFar.u(0));
    const float               y_op = static_cast<float>(kFedFar.y(0));
    const float               x_op = static_cast<float>(kFedFar.x(0));
    const Matrix<2, 2, float> A = kFed.A.as<float>();
    const Matrix<2, 1, float> B = kFed.B.as<float>();
    ColVec<2, float>          dx{-0.3f, 0.0f};
    float                     du = 0.0f; // the input held over the last period, less u_op
    for (int k = 0; k < 300; ++k) {
        const float r = handed_over(y_op + 0.25f);
        float       u = 0.0f;
        float       u_hand = 0.0f;
        if constexpr (Filtered) {
            const float y = handed_over(dx(0) + (0.5f * du) + y_op); // the reading carries the input held over the period before it
            u = law.step(r, ColVec{y});
            u_hand = hand.step(handed_over(r - y_op), ColVec{handed_over(y - y_op)}) + u_op;
        } else {
            const ColVec<2, float> x{handed_over(dx(0) + x_op), handed_over(dx(1))};
            u = law.step(r, x);
            u_hand = hand.step(handed_over(r - y_op), ColVec{handed_over(x(0) - x_op), x(1)}) + u_op;
        }
        CHECK(within_ulps(u, u_hand, 64.0f, u_op));
        du = u - u_op;
        hand.back_calculate(ColVec{handed_over(du)}); // the input the plant took: an LQG's compensator alone can be unstable, and would amplify the two laws' rounding apart
        dx = ColVec<2, float>((A * dx) + (B * ColVec{du}));
        if (k % 5 == 4) { // a missed control: a second period on the same input, and a second predict
            law.predict();
            hand.predict();
            dx = ColVec<2, float>((A * dx) + (B * ColVec{du}));
        }
    }
    CHECK(within_ulps(law.integral.xi(0), hand.integral.xi(0), 64.0f, 1.0f));
}

/**
 * @brief A filter about the far point against the same filter on deviations by hand, both given
 *        the same float reading and input, handed over as a sensor's and an actuator's are: the
 *        deviation each stores agrees to a few ulps, and the estimate read out is that deviation
 *        plus the point, at x_op's resolution.
 *
 * A recursive filter also takes a second sensor's absolute reading with a C of its own.
 */
template<typename About, typename Plain>
void check_far_filter(About& about, Plain& plain) {
    const float               y_op = static_cast<float>(kFar.y(0));
    const float               u_op = static_cast<float>(kFar.u(0));
    const ColVec<2, float>    x_op = kFar.x.as<float>();
    const Matrix<1, 2, float> C2{{1.0f, 0.0f}}; // a second sensor on the position
    const Matrix<1, 1, float> R2{{1e-3f}};
    ColVec<2, float>          dx{-0.3f, 0.0f};
    for (int k = 0; k < 300; ++k) {
        const float u = handed_over(u_op + (0.1f * static_cast<float>(k % 5))); // the input applied, as the actuator reports it
        dx = ColVec<2, float>((kModel.A.as<float>() * dx) + (kModel.B.as<float>() * ColVec{u - u_op}));
        const float            y = handed_over((kModel.C.as<float>() * dx)(0) + y_op); // the reading, as the sensor rounds it
        const ColVec<2, float> x = about.step(ColVec{y}, ColVec{u});
        plain.step(ColVec{handed_over(y - y_op)}, ColVec{handed_over(u - u_op)});
        CHECK(within_ulps(x, ColVec<2, float>(plain.state() + x_op), 4.0f)); // step returns the estimate: the point added back, at x_op's resolution
        if constexpr (requires { about.covariance(); }) {
            if (k % 3 == 0) {
                const float y2 = handed_over(dx(0) + x_op(0));
                about.update(ColVec{y2}, C2, R2);
                plain.update(ColVec{handed_over(y2 - x_op(0))}, C2, R2);
                CHECK(about.last_status() == plain.last_status());
            }
        }
        CHECK(within_ulps(detail::Access::at_command(about), plain.state(), 64.0f, 1.0f)); // 5e3 ulps off where fast-math regrouped y − y_op with C·x̂, 2e2 where a second reading took x̂ to absolute units and back
        CHECK(within_ulps(about.state(), ColVec<2, float>(plain.state() + x_op), 4.0f));
    }
}

/**
 * @brief An estimator about kPoint at rest there: step() and state() are the point, the stored
 *        deviation 0, and set_state() takes the estimate in the same units.
 */
template<typename T, typename Estimator>
void check_estimate_at_rest(Estimator& est) {
    const Point<T> p{};
    for (int k = 0; k < 20; ++k) {
        const ColVec<2, T> x = est.step(p.y, p.u);
        CHECK(within_ulps(x, p.x, T{8}, T{1}));
        CHECK(within_ulps(est.state(), p.x, T{8}, T{1}));
        CHECK(within_ulps(detail::Access::at_command(est), ColVec<2, T>{}, T{8}, T{1})); // the deviation, inside
    }
    const ColVec<2, T> clamped{static_cast<T>(0.6), static_cast<T>(0.1)};
    CHECK(est.set_state(clamped));
    CHECK(within_ulps(est.state(), clamped, T{8}, T{1}));
    CHECK(within_ulps(est.state_estimate(), clamped, T{8}, T{1}));
    CHECK(within_ulps(detail::Access::at_command(est), ColVec<2, T>(clamped - p.x), T{8}, T{1}));
}

/**
 * @brief A law about @p p whose demand limit is absolute, ticked by @p tick, against the
 *        hand-offset law whose limit is the same box less x_op, ticked by @p hand_tick on the
 *        deviation: from 2 behind, where the position asks for more speed than the limit lets it.
 */
template<typename T, typename Law, typename Hand, typename Tick, typename HandTick>
void check_demand(Law& law, Hand& hand, const design::OperatingPoint<2, 1, 1, T>& p, const Tick& tick, const HandTick& hand_tick) {
    ColVec<2, T> dx{static_cast<T>(-2.0), T{0}};
    for (int k = 0; k < 300; ++k) {
        const T u = tick(law, ColVec<2, T>(dx + p.x));
        const T u_hand = hand_tick(hand, dx) + p.u(0);
        CHECK(within_ulps(u, u_hand, T{64}, T{8}));
        dx = ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec{u - p.u(0)}));
    }
}

/** @brief An LQI or LQGI about kFedPoint, at rest there with r = y_op: nothing moves, from the first tick and after reset(). */
template<typename T, typename Law, typename Reading>
void check_at_rest(Law& law, const Reading& reading) {
    const T u_op = static_cast<T>(kFedPoint.u(0));
    const T r = static_cast<T>(kFedPoint.y(0));
    for (int pass = 0; pass < 2; ++pass) {
        for (int k = 0; k < 4; ++k) {
            CHECK(within_ulps(law.step(r, reading), u_op, T{8}, u_op));
            CHECK(damp::abs(law.integral.xi(0)) <= T{8} * eps<T>()); // the first predict integrated −Ts·Ci·D·u_op
            if (k % 2 == 1) {
                law.predict(); // the ISR's trailing predict: the next step's is a second with no control between, which integrated −Ts·Ci·D·u_op (#403)
                CHECK(damp::abs(law.integral.xi(0)) <= T{8} * eps<T>());
            }
        }
        law.reset();
    }
}

/** @brief A recursive filter about the point and the one on deviations: absolute input, reading and estimate, and a second sensor's absolute reading. */
template<typename T, typename About, typename Plain>
void check_recursive(About& about, Plain& plain) {
    const Point<T>        p{};
    const Matrix<1, 2, T> C2{{T{1}, T{0}}}; // a second sensor on the position, absolute
    const Matrix<1, 1, T> R2{{static_cast<T>(1e-3)}};
    ColVec<2, T>          dx{static_cast<T>(0.3), T{0}};
    for (int k = 0; k < 60; ++k) {
        const ColVec<1, T> du{static_cast<T>(0.1) * static_cast<T>(k % 5)};
        about.predict(ColVec<1, T>(du + p.u));
        plain.predict(du);
        dx = ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * du));
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        about.update(ColVec<1, T>(dy + p.y));
        plain.update(dy);
        CHECK(about.last_status() == plain.last_status());
        if (k % 3 == 0) {
            const ColVec<1, T> x0{dx(0) + p.x(0)};
            about.update(x0, C2, R2);
            plain.update(ColVec<1, T>(x0 - ColVec<1, T>{p.x(0)}), C2, R2);
            CHECK(about.last_status() == plain.last_status());
        }
        if (k % 4 == 1) {
            const Matrix<1, 1, T> D2{{static_cast<T>(0.5)}}; // a sensor that reads half the input as well
            const ColVec<1, T>    fed{dx(0) + (D2(0, 0) * du(0))};
            about.update(ColVec{fed(0) + p.x(0) + (D2(0, 0) * p.u(0))}, C2, D2, R2); // absolute: C·x + D·u
            plain.update(fed, C2, D2, R2);
            CHECK(about.last_status() == plain.last_status());
        }
        CHECK(within_ulps(about.state_estimate(), ColVec<2, T>(plain.state_estimate() + p.x), T{64}, T{1}));
        CHECK(within_ulps(about.covariance(), plain.covariance(), T{64}));
    }
}

/** @brief An observer about the point whose output reads the input, read before its first predict: the input held is the point's, its deviation 0. */
template<typename T, typename About, typename Plain>
void check_first_reading(About& about, Plain& plain) {
    const Point<T>     p{};
    const ColVec<1, T> dy{static_cast<T>(0.05)};
    for (int pass = 0; pass < 2; ++pass) {
        about.update(ColVec<1, T>(dy + p.y));
        plain.update(dy);
        CHECK(within_ulps(about.state_estimate(), ColVec<2, T>(plain.state_estimate() + p.x), T{32}, T{1}));
        CHECK(about.reset(ColVec<2, T>(p.x))); // the estimate at the point, the input held the point's
        CHECK(plain.reset(ColVec<2, T>{}));
    }
}

} // namespace

TEST_SUITE("Operating point designs") {
    TEST_CASE("An LQR about a point is the hand-offset LQR, its limits absolute: the Law, ::Tunable and ::Dense, float and double") {
        {
            Law<kLqr, float>     law;
            Law<kLqrHand, float> hand;
            check_measured<float>(law, hand);
        }
        {
            Law<kLqr, double>::Tunable     law;
            Law<kLqrHand, double>::Tunable hand;
            check_measured<double>(law, hand);
        }
        {
            Law<kLqr, float>::Dense     law{kLqr.as<float>()};
            Law<kLqrHand, float>::Dense hand{kLqrHand.as<float>()};
            check_measured<float>(law, hand);
            CHECK(law.actuator_limits().lower[0] == static_cast<float>(kLow)); // absolute, as the design gave them
            CHECK(law.actuator_limits().upper[0] == static_cast<float>(kHigh));
        }
    }

    TEST_CASE("An LQI about a point is the hand-offset LQI: r in y's units, anti-windup on the absolute clamp and on one reported") {
        {
            Law<kLqi, float>     law;
            Law<kLqiHand, float> hand;
            check_integral<float>(law, hand);
        }
        {
            Law<kLqi, double>::Dense     law{kLqi};
            Law<kLqiHand, double>::Dense hand{kLqiHand};
            check_integral<double>(law, hand);
        }
    }

    TEST_CASE("An LQG and an LQG with a disturbance model about a point are the hand-offset laws: absolute readings, an absolute estimate") {
        {
            Law<kLqg, float>     law;
            Law<kLqgHand, float> hand;
            check_filtered<float>(law, hand);
        }
        {
            Law<kLqg, double>::Tunable     law;
            Law<kLqgHand, double>::Tunable hand;
            check_filtered<double>(law, hand);
        }
        {
            Law<kLqgDist, float>     law;
            Law<kLqgDistHand, float> hand;
            check_filtered<float>(law, hand);
        }
        {
            Law<kLqgDist, double>::Dense     law{kLqgDist};
            Law<kLqgDistHand, double>::Dense hand{kLqgDistHand};
            check_filtered<double>(law, hand);
        }
    }

    TEST_CASE("A zero point is no point: the same commands, and on a Law no RAM") {
        Law<kLqrZero, float> zero;
        Law<kLqrNone, float> none;
        for (int k = -20; k <= 20; ++k) {
            const ColVec<2, float> x{0.1f * static_cast<float>(k), -0.05f * static_cast<float>(k)};
            CHECK(within_ulps(zero.step(x), none.step(x), 4.0f));
        }
        static_assert(sizeof(Law<kLqrZero, float>) == sizeof(Law<kLqrNone, float>));
        static_assert(sizeof(Law<kLqr, float>) == sizeof(Law<kLqrNone, float>)); // a point on a Law: constants of the type
        static_assert(sizeof(Law<kLqg, float>) == sizeof(Law<kLqgHand, float>));
        static_assert(sizeof(Law<kLqr, float>::Dense) > sizeof(Law<kLqrNone, float>::Dense)); // ::Dense holds it as members
        static_assert(!moves_point<Law<kLqr, float>>);                                        // nothing moves a Law's constants
        static_assert(!moves_point<Law<kLqrNone, float>::Dense>);                             // no point, nothing to move
        static_assert(moves_point<Law<kLqr, float>::Tunable> && moves_point<Law<kLqr, float>::Dense>);
    }

    TEST_CASE("set_operating_point moves the point, the gains and the limits kept: the law designed at the new point") {
        static constexpr auto      kThere = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kOther);
        Law<kLqi, double>::Dense   moved{kLqi};
        Law<kThere, double>::Dense there{kThere};
        Law<kLqi, double>::Tunable tunable;
        const auto                 limits = moved.actuator_limits();
        CHECK(moved.set_operating_point(kOther));
        CHECK(tunable.set_operating_point(kOther));
        CHECK(moved.operating_point().x(0) == kOther.x(0)); // the plant's point, read back
        CHECK(tunable.operating_point().u(0) == kOther.u(0));
        CHECK(Law<kThere, double>{}.operating_point().x(0) == kOther.x(0)); // a constant of the type
        CHECK(moved.actuator_limits().lower[0] == limits.lower[0]);
        CHECK(moved.actuator_limits().upper[0] == limits.upper[0]);
        for (int k = 0; k < 50; ++k) {
            const ColVec<2> x{-0.25 + (0.01 * k), 0.02};
            const double    u = there.step(ColVec{0.3}, x);
            CHECK(within_ulps(moved.step(ColVec{0.3}, x), u, 16.0, 1.0));
            CHECK(within_ulps(tunable.step(ColVec{0.3}, x), u, 16.0, 1.0));
        }

        Law<kLqg, float>::Dense filtered{kLqg.as<float>()};
        filtered.update(ColVec{0.7f});
        const auto estimate = filtered.state_estimate();
        CHECK(filtered.set_operating_point(kOther.as<float>()));
        CHECK(within_ulps(filtered.state_estimate(), estimate, 8.0f, 1.0f)); // the estimate stays where it is
        CHECK(filtered.operating_point().x(0) == kOther.as<float>().x(0));
        CHECK(filtered.operating_point().y(0) == kOther.as<float>().y(0)); // a filter holds the point's y too

        Law<kLqr, float>::Dense held{kLqr.as<float>()};
        CHECK(held.set_operating_point(design::OperatingPoint{.x = {0.5f, 0.0f}, .u = {2.0f}})); // no y: an LQR on its state reads none
    }

    TEST_CASE("A point that is not finite is refused: by the design, and by set_operating_point with nothing changed") {
        const double                 nan = runtime_nan();
        const design::OperatingPoint bad{.x = {nan, 0.0}, .u = {2.0}};
        CHECK(design::state_feedback(kCart, kTs, kWeights, bad).status == design::DesignStatus::invalid_parameter);
        CHECK(design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0}, bad).status == design::DesignStatus::invalid_parameter);
        CHECK(design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, bad).status == design::DesignStatus::invalid_parameter);

        Law<kLqr, float>::Dense law{kLqr.as<float>()};
        const float             before = law.step(ColVec{0.6f, 0.0f});
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {runtime_nan<float>(), 0.0f}, .u = {2.0f}}));
        CHECK(law.step(ColVec{0.6f, 0.0f}) == before);
    }

    TEST_CASE("The linearization as the plant is the StateSpace with its point as an option; a failed one is refused") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; }; // the slope's pull of 2
        static constexpr auto lin = design::linearize(f, [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; }, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        static constexpr auto from_lin = design::state_feedback(lin, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}});
        static_assert(from_lin.success);
        CHECK(within_ulps(from_lin.K, kLqi.K, 1e9)); // the Jacobians are central differences
        CHECK(within_ulps(from_lin.operating_point.y, kPoint.y, 8.0));
        Law<from_lin, double> a;
        Law<kLqi, double>     b;
        for (int k = 0; k < 20; ++k) {
            const ColVec<2> x{0.5 + (0.02 * k), 0.0};
            CHECK(within_ulps(a.step(ColVec{0.8}, x), b.step(ColVec{0.8}, x), 1e9, 1.0));
        }

        const double nan = runtime_nan();
        const auto   failed = design::linearize(f, design::OperatingPoint{.x = {nan, 0.0}, .u = {2.0}});
        REQUIRE_FALSE(failed.success);
        const auto refused = design::state_feedback(failed, kTs, kWeights);
        CHECK_FALSE(refused.success);
        CHECK(refused.status == failed.status);
        CHECK(design::kalman(failed, kTs, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}}).status == failed.status);
        StateFeedback dense{refused};
        CHECK_FALSE(dense.valid());
    }

    TEST_CASE("A linearization without a point is about none: a design on it is the plain design, and ::Tunable and ::Dense hold no point (#396)") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - (2.0 * damp::sin(x(0)))}; };
        static constexpr auto h = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0)}; };
        static constexpr auto origin = design::linearize(f, h);
        static constexpr auto named = design::linearize(f, h, design::OperatingPoint{}); // the origin, named: about it
        static_assert(!origin.about_point && named.about_point && origin.at_rest() && origin.reads_zero());

        static constexpr design::ActuatorLimits kLimits{.lower = {kLow}, .upper = {kHigh}};
        static constexpr auto                   on_origin = design::state_feedback(origin, kTs, kWeights, kNoise, kLimits);
        static constexpr auto                   on_plant = design::state_feedback(origin.to_state_space(), kTs, kWeights, kNoise, kLimits);
        static constexpr auto                   on_named = design::state_feedback(named, kTs, kWeights, kNoise, kLimits);
        static_assert(on_origin.success && on_named.success);
        static_assert(std::is_same_v<decltype(on_origin), decltype(on_plant)>); // the plain design on the Jacobians
        static_assert(std::is_same_v<Law<on_origin, float>::Dense, Law<on_plant, float>::Dense>);
        static_assert(sizeof(Law<on_origin, float>::Tunable) == sizeof(Law<on_plant, float>::Tunable));
        static_assert(sizeof(Law<on_origin, float>::Tunable) < sizeof(Law<on_named, float>::Tunable)); // a point named is held, zero or not
        static_assert(sizeof(Law<on_origin, float>::Dense) < sizeof(Law<on_named, float>::Dense));
        static_assert(sizeof(Law<on_origin, float>) == sizeof(Law<on_named, float>)); // constants of the type: a zero point costs the Law nothing either way
        static_assert(std::is_same_v<decltype(design::kalman(origin, kTs, kNoise)), decltype(design::kalman(origin.to_state_space(), kTs, kNoise))>);

        // A reading with an offset at the origin, which a law about no point would take for a
        // deviation: refused without a point, and subtracted about OperatingPoint{}
        static constexpr auto biased = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; };
        const auto            unnamed = design::linearize(f, biased);
        CHECK(unnamed.success);
        CHECK_FALSE(unnamed.reads_zero());
        CHECK(design::state_feedback(unnamed, kTs, kWeights).status == design::DesignStatus::output_offset);
        CHECK(design::kalman(unnamed, kTs, kNoise).status == design::DesignStatus::output_offset);
        const auto about = design::state_feedback(design::linearize(f, biased, design::OperatingPoint{}), kTs, kWeights);
        CHECK(about.success);
        CHECK(about.operating_point.y(0) == 0.2);

        // An origin where the model moves is refused as a point is
        static constexpr auto pulled = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; };
        CHECK(design::state_feedback(design::linearize(pulled, h), kTs, kWeights).status == design::DesignStatus::not_at_rest);
    }

    TEST_CASE("An observer about a point takes absolute readings and inputs, and its estimate is absolute") {
        static constexpr auto kAbout = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0}, kPoint);
        static constexpr auto kPlain = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0});
        Law<kAbout, float>    about;
        Law<kPlain, float>    plain;
        const Point<float>    p{};
        for (int k = 0; k < 50; ++k) {
            const ColVec<1, float> du{0.1f * static_cast<float>(k % 7)};
            const ColVec<1, float> dy{0.01f * static_cast<float>(k)};
            about.predict(du + p.u);
            plain.predict(du);
            about.update(dy + p.y);
            plain.update(dy);
            CHECK(within_ulps(about.state_estimate(), plain.state_estimate() + p.x, 32.0f, 1.0f));
        }
        static_assert(sizeof(Law<kAbout, float>) == sizeof(Law<kPlain, float>));
    }

    TEST_CASE("steady_state_target about a point: r in y's units, the target absolute") {
        constexpr auto kAbout = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, kPoint);
        constexpr auto kPlain = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}});
        static_assert(kAbout.success);
        const detail::SteadyStateTarget about{kAbout};
        const detail::SteadyStateTarget plain{kPlain};
        const auto                      p = about.equilibrium(ColVec{1.2});
        const auto                      q = plain.equilibrium(ColVec{1.2 - 0.7});
        CHECK(within_ulps(p.x, q.x + kPoint.x, 8.0, 1.0));
        CHECK(within_ulps(p.u, q.u + kPoint.u, 8.0, 1.0));
    }

    TEST_CASE("A measured state's input delay states start at the point's u, and again after reset(): the Law, ::Tunable and ::Dense") {
        {
            Law<kLqrDelay, float>     law;
            Law<kLqrDelayHand, float> hand;
            check_measured<float>(law, hand);
            law.reset();
            hand.reset();
            check_measured<float>(law, hand);
            CHECK(law.step(ColVec<2, float>(Point<float>{}.x)) != 0.0f);
        }
        {
            Law<kLqrDelay, double>::Tunable     law;
            Law<kLqrDelayHand, double>::Tunable hand;
            check_measured<double>(law, hand);
            law.reset();
            hand.reset();
            check_measured<double>(law, hand);
        }
        {
            Law<kLqiDelay, float>::Dense     law{kLqiDelay.as<float>()};
            Law<kLqiDelayHand, float>::Dense hand{kLqiDelayHand.as<float>()};
            check_integral<float>(law, hand);
            law.reset();
            hand.reset();
            check_integral<float>(law, hand);
        }
        {
            Law<kLqiDelay, double>     law;
            Law<kLqiDelayHand, double> hand;
            check_integral<double>(law, hand);
        }
        Law<kLqrDelay, double> at_rest;
        for (int k = 0; k < 4; ++k) {
            CHECK(at_rest.step(kPoint.x) == doctest::Approx(2.0).epsilon(1e-12)); // at the point from the first tick: u_op
        }
    }

    TEST_CASE("A target and an observer composed by hand about a point: the anchor absolute, the command of an LQG with a disturbance model, float and double") {
        const auto run = []<typename T>(T /*scalar*/) {
            FixedGainObserver                about{kKfAbout.as<T>()};
            FixedGainObserver                plain{kKfPlain.as<T>()};
            const detail::SteadyStateTarget  tg_about{kTgAbout.as<T>()};
            const detail::SteadyStateTarget  tg_plain{kTgPlain.as<T>()};
            typename Law<kLqgDist, T>::Dense law{kLqgDist.as<T>()};
            const Point<T>                   p{};
            const auto                       K = kLqgDist.K.as<T>();
            const ColVec<1, T>               r{static_cast<T>(1.0)};
            const auto                       clamp = [](T u) { return damp::min(damp::max(u, static_cast<T>(kLow)), static_cast<T>(kHigh)); };
            ColVec<2, T>                     dx{static_cast<T>(-0.3), T{0}};
            ColVec<1, T>                     u_prev = p.u;
            for (int k = 0; k < 200; ++k) {
                const ColVec<1, T> dy = kModel.C.as<T>() * dx;
                about.predict(u_prev);
                plain.predict(ColVec<1, T>(u_prev - p.u));
                about.update(ColVec<1, T>(dy + p.y));
                plain.update(dy);
                tg_about.anchor(about, r);
                tg_plain.anchor(plain, ColVec<1, T>(r - p.y));
                CHECK(within_ulps(about.anchor_input(), ColVec<1, T>(plain.anchor_input() + p.u), T{64}, T{1}));
                CHECK(within_ulps(about.anchor_state(), ColVec<2, T>(plain.anchor_state() + p.x), T{64}, T{1}));
                CHECK(within_ulps(about.disturbance_estimate(), plain.disturbance_estimate(), T{64}, T{1}));
                const ColVec<2, T> x_dev = detail::leading<2>(detail::Access::at_command(about));
                const T            u = clamp(about.anchor_input()(0) - (K * x_dev)(0));
                const T            u_plain = clamp(plain.anchor_input()(0) + p.u(0) - (K * detail::leading<2>(detail::Access::at_command(plain)))(0));
                const T            u_law = law.step(r, ColVec<1, T>(dy + p.y));
                CHECK(within_ulps(u, u_plain, T{64}, damp::abs(p.u(0))));
                CHECK(within_ulps(u_law, u, T{64}, damp::abs(p.u(0))));
                u_prev = ColVec<1, T>{u};
                dx = next(dx, u_prev, p);
            }
            const auto at_law = law.target.equilibrium(r, law.disturbance_estimate());
            const auto at_design = tg_about.equilibrium(r, law.disturbance_estimate());
            CHECK(within_ulps(at_law.x, at_design.x, T{8}, T{1})); // the law's target is design::detail::steady_state_target's
            CHECK(within_ulps(at_law.u, at_design.u, T{8}, T{1}));
        };
        run(0.0f);
        run(0.0);
    }

    TEST_CASE("A law's target is design::detail::steady_state_target's on the same plant and point: absolute, with delay states") {
        static constexpr auto kLate = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, kDelay, design::OutputDelay<1>{kTs}, kPoint);
        static constexpr auto kTarget = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, kDelay, design::OutputDelay<1>{kTs}, kPoint);
        static constexpr auto kPlain = design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, kDelay, design::OutputDelay<1>{kTs});
        static_assert(kLate.success && kTarget.success && kPlain.success);
        CHECK(within_ulps(kLate.target.offset, kTarget.offset, 8.0, 1.0));
        CHECK(within_ulps(kLqg.target.offset, design::detail::steady_state_target(kCart, kTs, design::TrackedOutputs{{0}}, kPoint).offset, 8.0, 1.0));

        const detail::SteadyStateTarget about{kTarget};
        const detail::SteadyStateTarget plain{kPlain};
        const auto                      p = about.equilibrium(ColVec{1.2});
        const auto                      q = plain.equilibrium(ColVec{1.2 - 0.7});
        CHECK(within_ulps(p.x, q.x + ColVec{0.5, 0.0, 2.0, 2.0, 0.7}, 8.0, 1.0)); // x_op, then u_op in the input's delay states and y_op in the late reading's
        CHECK(within_ulps(p.u, q.u + kPoint.u, 8.0, 1.0));
        CHECK(p.x(2) == doctest::Approx(p.u(0)));
        CHECK(p.x(3) == doctest::Approx(p.u(0)));
        CHECK(p.x(4) == doctest::Approx(1.2)); // the late reading holds y at r: absolute

        Law<kLate, float>::Dense law{kLate.as<float>()};
        Law<kLate, float>        constant;
        const auto               from_law = law.target.equilibrium(ColVec{1.2f});
        CHECK(within_ulps(from_law.x, p.x.as<float>(), 8.0f, 1.0f));
        CHECK(within_ulps(constant.target.equilibrium(ColVec{1.2f}).u, p.u.as<float>(), 8.0f, 1.0f));
    }

    TEST_CASE("Without r the planned trajectory is absolute; with r, x_ref and u_ref are a difference from the target") {
        {
            Law<kLqgReg, float>     law;
            Law<kLqgRegHand, float> hand;
            check_trajectory<float>(law, hand);
        }
        {
            Law<kLqgReg, double>::Dense     law{kLqgReg};
            Law<kLqgRegHand, double>::Dense hand{kLqgRegHand};
            check_trajectory<double>(law, hand);
        }
        {
            Law<kLqr, float>       law;
            Law<kLqrHand, float>   hand;
            const Point<float>     p{};
            const ColVec<2, float> x{0.6f, -0.1f};
            law.update(x);
            hand.update(x - p.x);
            CHECK(within_ulps(law.control(), hand.control() + p.u(0), 16.0f, 2.0f)); // regulated to the point
            const ColVec<2, float> x_ref{0.55f, 0.05f};
            const ColVec<1, float> u_ref{1.9f};
            CHECK(within_ulps(law.control(x_ref, u_ref), hand.control(x_ref - p.x, u_ref - p.u) + p.u(0), 16.0f, 2.0f));
            CHECK(within_ulps(law.control(x_ref, u_ref), (u_ref - (kLqr.K.as<float>() * (x - x_ref)))(0), 16.0f, 2.0f)); // the law about the trajectory, no point in it
        }
        {
            Law<kLqrDelay, double>     law;
            Law<kLqrDelayHand, double> hand;
            const Point<double>        p{};
            for (int k = 0; k < 50; ++k) {
                const ColVec<2> x{0.5 + (0.004 * k), 0.1};
                const ColVec<2> x_ref{0.5 + (0.003 * k), 0.08};
                const ColVec<1> u_ref{2.0 + (0.01 * k)};
                CHECK(within_ulps(law.step(x_ref, u_ref, x), hand.step(x_ref - p.x, u_ref - p.u, x - p.x) + 2.0, 16.0, 2.0)); // the delay states about u*, absolute
                const ColVec<4> late{x_ref(0), x_ref(1), 1.8, 2.3};                                                           // the inputs on their way, absolute
                CHECK(within_ulps(law.control(late, u_ref), hand.control(ColVec{late(0) - p.x(0), late(1) - p.x(1), late(2) - p.u(0), late(3) - p.u(0)}, u_ref - p.u) + 2.0, 16.0, 2.0));
            }
        }
        {
            Law<kLqrPush, float>::Tunable     law;
            Law<kLqrPushHand, float>::Tunable hand;
            const Point<float>                p{};
            for (int k = 0; k < 50; ++k) {
                const ColVec<2, float> x{0.5f + (0.004f * static_cast<float>(k)), 0.1f};
                const ColVec<1, float> d{0.3f};
                const ColVec<2, float> x_ref{0.45f, 0.0f};
                const ColVec<1, float> u_ref{2.2f};
                CHECK(within_ulps(law.step(d, x), hand.step(d, x - p.x) + p.u(0), 16.0f, 2.0f)); // the steady state under d, absolute
                CHECK(within_ulps(law.step(x_ref, u_ref, d, x), hand.step(x_ref - p.x, u_ref - p.u, d, x - p.x) + p.u(0), 16.0f, 2.0f));
            }
        }
        {
            Law<kLqg, double>     law;
            Law<kLqgHand, double> hand;
            const Point<double>   p{};
            ColVec<2>             dx{0.1, 0.0};
            for (int k = 0; k < 100; ++k) {
                const ColVec<1> r{0.9};
                const ColVec<2> dx_ref{0.02, 0.0}; // a difference from the target
                const ColVec<1> du_ref{0.05};
                const ColVec<1> dy = kModel.C * dx;
                const ColVec<1> u = law.step(r, dx_ref, du_ref, dy + p.y);
                CHECK(within_ulps(u(0), hand.step(r - p.y, dx_ref, du_ref, dy) + 2.0, 64.0, 2.0));
                dx = next(dx, u, p);
            }
        }
    }

    TEST_CASE("The recursive Kalman filter about a point: Law<kRes, T>::Recursive and KalmanFilter kf{res}, absolute units") {
        static_assert(std::is_same_v<decltype(KalmanFilter{kKfP}), KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nxp = 2, .nup = 1}, double>>); // the type names the plant the point is of
        static_assert(std::is_same_v<decltype(KalmanFilter{kKf}), KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);                      // no point: the type it was
        {
            KalmanFilter about{kKfP};
            KalmanFilter plain{kKf};
            check_recursive<double>(about, plain);
            const auto estimate = about.state_estimate();
            CHECK(about.set_operating_point(design::OperatingPoint{.x = {-0.25, 0.0}, .u = {-0.5}, .y = {-0.1}}));
            CHECK(within_ulps(about.state_estimate(), estimate, 8.0, 1.0)); // the estimate stays where it is
            CHECK_FALSE(about.set_operating_point(design::OperatingPoint{.x = {runtime_nan(), 0.0}, .u = {-0.5}, .y = {-0.1}}));
            CHECK(about.reset(ColVec{0.4, 0.1}, Matrix<2, 2>::identity()));
            CHECK(within_ulps(about.state_estimate(), ColVec{0.4, 0.1}, 8.0, 1.0)); // reset(x0) absolute
        }
        {
            Law<kKfP, float>::Recursive about;
            Law<kKf, float>::Recursive  plain;
            check_recursive<float>(about, plain);
        }
        {
            KalmanFilter about{kKfP.as<float>()};
            KalmanFilter plain{kKf.as<float>()};
            check_recursive<float>(about, plain);
        }
        {
            Law<kKfP, double>::Tunable::Recursive about;
            Law<kKf, double>::Tunable::Recursive  plain;
            check_recursive<double>(about, plain);
        }
    }

    TEST_CASE("An observer whose output reads the input holds the point's u before its first predict, and after reset") {
        static constexpr StateSpace kCartD{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}, .D = Matrix{{0.5}}};
        static constexpr auto       kAbout = design::observer(kCartD, kTs, design::ObserverPoles{-20.0, -25.0}, kPoint);
        static constexpr auto       kPlain = design::observer(kCartD, kTs, design::ObserverPoles{-20.0, -25.0});
        {
            Law<kAbout, float> about;
            Law<kPlain, float> plain;
            check_first_reading<float>(about, plain);
        }
        {
            Law<kAbout, double>::Tunable about;
            Law<kPlain, double>::Tunable plain;
            check_first_reading<double>(about, plain);
        }
        {
            FixedGainObserver about{kAbout.as<float>()};
            FixedGainObserver plain{kPlain.as<float>()};
            check_first_reading<float>(about, plain);
        }
    }

    TEST_CASE("set_gains(res) installs a redesign at a new point: its target and its filter's point, as the law designed there") {
        static constexpr auto kLqgThere = design::state_feedback(kCart, kTs, kWeights, kNoise, design::TrackedOutputs{{0}}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kOther);
        static constexpr auto kLqgDistThere = design::state_feedback(kCart, kTs, kWeights, kNoise, kLoad, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kOther);
        static constexpr auto kLqiThere = design::state_feedback(kCart, kTs, kWeights, design::IntegralAction{.Q = 20.0}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {kLow}, .upper = {kHigh}}, kOther);
        const auto            tick_both = [](auto& moved, auto& there, double r) {
            moved.reset();
            there.reset();
            CHECK(moved.estimator.reset(kOther.x));
            CHECK(there.estimator.reset(kOther.x));
            ColVec<2> dx{0.1, 0.0};
            for (int k = 0; k < 100; ++k) {
                const ColVec<1> y{(kModel.C * dx)(0) + kOther.y(0)};
                const double    u = there.step(ColVec{r}, y);
                CHECK(within_ulps(moved.step(ColVec{r}, y), u, 64.0, 1.0));
                dx = ColVec<2>((kModel.A * dx) + (kModel.B * ColVec{u - kOther.u(0)}));
            }
            if constexpr (requires { there.disturbance_estimate(); }) {
                CHECK(within_ulps(moved.target.equilibrium(ColVec{r}, moved.disturbance_estimate()).x, there.target.equilibrium(ColVec{r}, there.disturbance_estimate()).x, 64.0, 1.0));
            } else {
                CHECK(within_ulps(moved.target.equilibrium(ColVec{r}).x, there.target.equilibrium(ColVec{r}).x, 64.0, 1.0));
            }
        };
        {
            Law<kLqg, double>::Dense      moved{kLqg};
            Law<kLqgThere, double>::Dense there{kLqgThere};
            CHECK(moved.set_gains(kLqgThere));
            tick_both(moved, there, 0.4);
        }
        {
            Law<kLqg, double>::Tunable      moved;
            Law<kLqgThere, double>::Tunable there;
            CHECK(moved.set_gains(kLqgThere));
            tick_both(moved, there, 0.4);
        }
        {
            Law<kLqgDist, double>::Dense      moved{kLqgDist};
            Law<kLqgDistThere, double>::Dense there{kLqgDistThere};
            CHECK(moved.set_gains(kLqgDistThere));
            tick_both(moved, there, 0.4);
        }
        {
            Law<kLqg, double>::Dense      moved{kLqg}; // the same gains: set_operating_point alone moves the target with the point
            Law<kLqgThere, double>::Dense there{kLqgThere};
            CHECK(moved.set_operating_point(kOther));
            CHECK(within_ulps(moved.target.equilibrium(ColVec{0.4}).x, there.target.equilibrium(ColVec{0.4}).x, 16.0, 1.0));
            CHECK(within_ulps(moved.target.equilibrium(ColVec{0.4}).u, there.target.equilibrium(ColVec{0.4}).u, 16.0, 1.0));
            tick_both(moved, there, 0.4);
        }
        {
            Law<kLqgDist, float>::Tunable      moved;
            Law<kLqgDistThere, float>::Tunable there;
            CHECK(moved.set_operating_point(kOther.as<float>()));
            const auto at = there.target.equilibrium(ColVec{0.4f}, ColVec{0.1f});
            CHECK(within_ulps(moved.target.equilibrium(ColVec{0.4f}, ColVec{0.1f}).x, at.x, 16.0f, 1.0f));
            CHECK(within_ulps(moved.target.equilibrium(ColVec{0.4f}, ColVec{0.1f}).u, at.u, 16.0f, 1.0f));
        }
        {
            Law<kLqi, double>::Dense      moved{kLqi};
            Law<kLqiThere, double>::Dense there{kLqiThere};
            CHECK(moved.set_gains(kLqiThere));
            for (int k = 0; k < 50; ++k) {
                const ColVec<2> x{-0.25 + (0.01 * k), 0.02};
                CHECK(within_ulps(moved.step(ColVec{0.3}, x), there.step(ColVec{0.3}, x), 16.0, 1.0));
            }
        }
    }

    TEST_CASE("A law about a point starts at the point: its command before any update is u_op, and again after reset() with delay states") {
        Law<kLqr, float> law;
        CHECK(within_ulps(law.control(), 2.0f, 4.0f, 2.0f)); // the measured state held was 0, absolute: K·x_op off
        Law<kLqr, double>::Dense dense{kLqr};
        CHECK(within_ulps(dense.control(), 2.0, 4.0, 2.0));
        Law<kLqrDelay, double>::Tunable delayed;
        CHECK(within_ulps(delayed.control(), 2.0, 4.0, 2.0));
        delayed.update(ColVec{0.6, 0.0});
        delayed.reset(); // with delay states reset() forgets the measured state too: to the point, as the hand law's to 0
        CHECK(within_ulps(delayed.control(), 2.0, 4.0, 2.0));
    }

    TEST_CASE("A law or a filter with no design that set_gains(res) makes valid starts at the design's point, as the constructor does") {
        Law<kLqr, double>::Dense later; // no design yet: not valid
        REQUIRE_FALSE(later.valid());
        REQUIRE(later.set_gains(kLqr));
        CHECK(within_ulps(later.control(), 2.0, 4.0, 2.0)); // its measured state at x_op, not 0
        Law<kLqgReg, float>::Dense filtered;
        REQUIRE(filtered.set_gains(kLqgReg.as<float>()));
        CHECK(within_ulps(filtered.estimator.state_estimate(), kPoint.x.as<float>(), 4.0f, 1.0f)); // the filter at the point
        CHECK(within_ulps(filtered.last_command(), 2.0f, 4.0f, 2.0f));                             // the held input u_op
        CHECK(within_ulps(filtered.control(), 2.0f, 4.0f, 2.0f));
        //! A law that was valid keeps its memory through a redesign at the same point.
        Law<kLqr, double>::Dense running{kLqr};
        running.update(ColVec{0.7, 0.0});
        const double u = running.control();
        REQUIRE(running.set_gains(kLqr));
        CHECK(running.control() == doctest::Approx(u));
    }

    TEST_CASE("A target holds r at the point only where it anchors a filter on a disturbance: a measured d alone keeps none") {
        using Measured = std::remove_cvref_t<decltype(std::declval<Law<kLqrPush, float>::Dense&>().target)>;
        using Anchored = std::remove_cvref_t<decltype(std::declval<Law<kLqgDist, float>::Dense&>().target)>;
        static_assert(!Measured::kReference && std::is_empty_v<Measured::Reference>);
        static_assert(Anchored::kReference);
        static_assert(sizeof(Measured::Reference) <= 1);
    }

    TEST_CASE_TEMPLATE("An LQI or LQGI whose integrated output reads the input holds still at its point: the Law and ::Dense", T, float, double) {
        const ColVec<2, T> x = kFedPoint.x.as<T>();
        const ColVec<1, T> y = kFedPoint.y.as<T>();
        Law<kLqiFed, T>    lqi;
        check_at_rest<T>(lqi, x);
        typename Law<kLqiFed, T>::Dense lqi_dense{kLqiFed.as<T>()};
        check_at_rest<T>(lqi_dense, x);
        Law<kLqgiFed, T> lqgi;
        check_at_rest<T>(lqgi, y);
        typename Law<kLqgiFed, T>::Dense lqgi_dense{kLqgiFed.as<T>()};
        check_at_rest<T>(lqgi_dense, y);
    }

    TEST_CASE("The whole delayed model's trajectory is absolute, its delay states too: far from 0 in float, the hand-offset law's (#235)") {
        // x* and the inputs on their way, as a feedforward about the point gives them.
        const auto ref = [](int k) {
            const float s = 0.01f * static_cast<float>(k % 40);
            return ColVec<4, float>{handed_over(4096.0f + s), handed_over(0.25f), handed_over(2.0f + s), handed_over(1.9f + s)};
        };
        const auto ref_hand = [&](int k) {
            const auto x = ref(k);
            return ColVec<4, float>{handed_over(x(0) - 4096.0f), x(1), handed_over(x(2) - 2.0f), handed_over(x(3) - 2.0f)};
        };
        const auto u_ref = [](int k) { return handed_over(2.1f + (0.01f * static_cast<float>(k % 40))); };
        const auto on_state = [&](auto& l, float y, int k) { return l.step(ref(k), u_ref(k), ColVec{y, 0.0f}); };
        const auto on_state_hand = [&](auto& l, float dy, int k) { return l.step(ref_hand(k), handed_over(u_ref(k) - 2.0f), ColVec{dy, 0.0f}); };
        const auto filtered = [&](auto& l, float y, int k) { return l.step(ref(k), u_ref(k), ColVec{y}); };
        const auto filtered_hand = [&](auto& l, float dy, int k) { return l.step(ref_hand(k), handed_over(u_ref(k) - 2.0f), ColVec{dy}); };
        const auto pushed = [&](auto& l, float y, int k) { return l.step(ref(k), u_ref(k), 0.3f, ColVec{y, 0.0f}); };
        const auto pushed_hand = [&](auto& l, float dy, int k) { return l.step(ref_hand(k), handed_over(u_ref(k) - 2.0f), 0.3f, ColVec{dy, 0.0f}); };
        check_far_stores<kLqrDelayFar, kLqrDelayFarHand>(on_state, on_state_hand);
        check_far_stores<kLqgDelayFar, kLqgDelayFarHand>(filtered, filtered_hand);
        check_far_stores<kLqrPushDelayFar, kLqrPushDelayFarHand>(pushed, pushed_hand);
    }

    TEST_CASE("An LQI or LQGI whose integrated output reads the input, far from 0 in float, a missed control among its ticks: the hand-offset law's, the Law and ::Dense (#403)") {
        {
            Law<kLqiFedFar, float>     law;
            Law<kLqiFedFarHand, float> hand;
            check_far_fed<false>(law, hand);
        }
        {
            Law<kLqiFedFar, float>::Dense     law{kLqiFedFar.as<float>()};
            Law<kLqiFedFarHand, float>::Dense hand{kLqiFedFarHand.as<float>()};
            check_far_fed<false>(law, hand);
        }
        {
            Law<kLqgiFedFar, float>     law;
            Law<kLqgiFedFarHand, float> hand;
            check_far_fed<true>(law, hand);
        }
        {
            Law<kLqgiFedFar, float>::Dense     law{kLqgiFedFar.as<float>()};
            Law<kLqgiFedFarHand, float>::Dense hand{kLqgiFedFarHand.as<float>()};
            check_far_fed<true>(law, hand);
        }
    }

    TEST_CASE("detail::formed keeps a difference from the point before the small term, under fast-math: (y − y_op) − c, never y − (y_op + c)") {
        //! The contract every law about a point rests on, on its own (AGENTS.md, "Operating points").
        //! In float y_op = 4096 resolves 4.9e-4: y − (y_op + c) would round c away, and (y − y_op)
        //! is exact (Sterbenz), so the formed difference less c is the float of 0.25 − c exactly.
        //! The runner builds at -O3 -ffast-math (and again for x86-64-v3), where g++ may regroup.
        const float y_op = handed_over(4096.0f);
        const float y = handed_over(4096.25f);
        const float c = handed_over(3.0e-5f);
        const float exact = 0.25f - 3.0e-5f;
        CHECK(detail::formed(y - y_op) - c == exact);
        const ColVec<2, float> ys{y, y};
        const ColVec<2, float> ops{y_op, y_op};
        const ColVec<2, float> d = detail::formed(ys - ops);
        CHECK(d(0) - c == exact);
        CHECK(d(1) - c == exact);
        static_assert(detail::formed(2.5) == 2.5); // constant-evaluated: no fence, the value itself
    }

    TEST_CASE("A point moved at run time in a series of steps far from 0 keeps the estimate absolute and continuous, d̂ untouched, and the command unbumped: an LQG with a disturbance model, an LQGI, and an LQGI with one, float, ::Dense and ::Tunable") {
        const auto cart = [](auto& law, auto& hand) {
            constexpr design::OperatingPoint move{.x = {0.5, 0.0}, .u = {0.0}, .y = {0.5}};
            check_moving_point(law, hand, kModel, kFar, move, ColVec{0.75f}, ColVec{0.3f});
        };
        {
            Law<kLqgDistFar, float>::Dense     law{kLqgDistFar.as<float>()};
            Law<kLqgDistFarHand, float>::Dense hand{kLqgDistFarHand.as<float>()};
            cart(law, hand);
        }
        {
            Law<kLqgDistFar, float>::Tunable     law;
            Law<kLqgDistFarHand, float>::Tunable hand;
            cart(law, hand);
        }
        {
            Law<kLqgiFar, float>::Dense     law{kLqgiFar.as<float>()};
            Law<kLqgiFarHand, float>::Dense hand{kLqgiFarHand.as<float>()};
            cart(law, hand);
        }
        //! With both, on the two carts: the first output integrated, the second offset-free through d̂ (#567). The first
        //! cart's spring takes 0.125 more input per move, so the point's u moves too.
        const auto carts = [](auto& law, auto& hand) {
            constexpr auto                   model = *discretize(kCarts, kTs);
            constexpr design::OperatingPoint move{.x = {0.5, 0.0, -0.25, 0.0}, .u = {0.125, -0.03125}, .y = {0.5, -0.25}};
            check_moving_point(law, hand, model, kCartsFar, move, ColVec{0.75f, -0.5f}, ColVec{0.3f, -0.2f});
        };
        {
            Law<kLqgiDistFar, float>::Dense     law{kLqgiDistFar.as<float>()};
            Law<kLqgiDistFarHand, float>::Dense hand{kLqgiDistFarHand.as<float>()};
            carts(law, hand);
        }
        {
            Law<kLqgiDistFar, float>::Tunable     law;
            Law<kLqgiDistFarHand, float>::Tunable hand;
            carts(law, hand);
        }
    }

    TEST_CASE("A filter's estimate stays a deviation at a point far from 0, under fast-math too: every law on a filter in float") {
        const auto tracked = [](auto& l, float y, int) { return l.step(handed_over(4096.5f), ColVec{y}); };
        const auto tracked_hand = [](auto& l, float dy, int) { return l.step(handed_over(0.5f), ColVec{dy}); };
        const auto regulated = [](auto& l, float y, int) { return l.step(ColVec{y}); };
        {
            Law<kLqgRegFar, float>::Dense     law{kLqgRegFar.as<float>()};
            Law<kLqgRegFarHand, float>::Dense hand{kLqgRegFarHand.as<float>()};
            check_far(law, hand, regulated, regulated);
        }
        {
            Law<kLqgDistFar, float>     law;
            Law<kLqgDistFarHand, float> hand;
            check_far(law, hand, tracked, tracked_hand);
        }
        {
            Law<kLqgDistFar, float>::Dense     law{kLqgDistFar.as<float>()};
            Law<kLqgDistFarHand, float>::Dense hand{kLqgDistFarHand.as<float>()};
            check_far(law, hand, tracked, tracked_hand);
        }
        {
            Law<kLqgiFar, float>::Dense     law{kLqgiFar.as<float>()};
            Law<kLqgiFarHand, float>::Dense hand{kLqgiFarHand.as<float>()};
            check_far(law, hand, tracked, tracked_hand);
        }
        {
            Law<kLqgFar, float>     law;
            Law<kLqgFarHand, float> hand;
            check_far(law, hand, tracked, tracked_hand);
        }
        {
            Law<kLqgFar, float>::Tunable     law;
            Law<kLqgFarHand, float>::Tunable hand;
            check_far(law, hand, tracked, tracked_hand);
        }
        {
            Law<kLqgFar, float>::Dense     law{kLqgFar.as<float>()};
            Law<kLqgFarHand, float>::Dense hand{kLqgFarHand.as<float>()};
            check_far(law, hand, tracked, tracked_hand);
        }
        Law<kLqgRegFar, float>     law;
        Law<kLqgRegFarHand, float> hand;
        check_far(
            law, hand, [](auto& l, float y, int k) { return l.step(ColVec{handed_over(4096.0f + (0.25f * static_cast<float>(k % 3))), 0.25f}, ColVec{2.125f}, ColVec{y}); },
            [](auto& l, float dy, int k) { return l.step(ColVec{handed_over(0.25f * static_cast<float>(k % 3)), 0.25f}, ColVec{0.125f}, ColVec{dy}); }
        );
    }

    TEST_CASE("An InitialEstimate about a point far from 0 is absolute: the law starts at x̂₀, reset() returns there, and the commands are the hand-offset law's, float") {
        const auto             tracked = [](auto& l, float y, int) { return l.step(handed_over(4096.5f), ColVec{y}); };
        const auto             tracked_hand = [](auto& l, float dy, int) { return l.step(handed_over(0.5f), ColVec{dy}); };
        const ColVec<2, float> x0{4096.25f, -0.5f};
        const ColVec<2, float> x_op = kFar.x.as<float>();
        const auto             check = [&](auto& law, auto& hand) {
            CHECK(within_ulps(law.state_estimate(), x0, 4.0f, 4096.0f));
            CHECK(within_ulps(law.state_estimate(), ColVec<2, float>(hand.state_estimate() + x_op), 4.0f, 4096.0f));
            check_far(law, hand, tracked, tracked_hand);
            CHECK(!within_ulps(law.state_estimate(), x0, 4.0f, 4096.0f)); // the updates moved it
            law.reset();
            hand.reset();
            CHECK(within_ulps(law.state_estimate(), x0, 4.0f, 4096.0f));
            CHECK(within_ulps(law.disturbance_estimate(), 0.0f, 4.0f, 1.0f));
            check_far(law, hand, tracked, tracked_hand); // from the start again, the same commands
        };
        {
            Law<kLqgDistFarStart, float>     law;
            Law<kLqgDistFarStartHand, float> hand;
            check(law, hand);
        }
        {
            Law<kLqgDistFarStart, float>::Tunable     law;
            Law<kLqgDistFarStartHand, float>::Tunable hand;
            check(law, hand);
        }
        {
            Law<kLqgDistFarStart, float>::Dense     law{kLqgDistFarStart.as<float>()};
            Law<kLqgDistFarStartHand, float>::Dense hand{kLqgDistFarStartHand.as<float>()};
            check(law, hand);
        }
        // The recursive filter, on constants and on members: x̂₀ and P₀ at the start and after reset(), bit for bit.
        const auto recursive = [&](auto& kf, const auto& fresh) {
            CHECK(within_ulps(kf.state(), x0, 4.0f, 4096.0f));
            CHECK(within_ulps(kf.covariance(), kStartP0.P0.as<float>(), 8.0f, 1.0f));
            for (int k = 0; k < 50; ++k) {
                kf.predict(ColVec{handed_over(2.0f)});
                kf.update(ColVec{handed_over(4096.0f + (0.01f * static_cast<float>(k)))});
            }
            CHECK(!within_ulps(kf.covariance(), kStartP0.P0.as<float>(), 8.0f, 1.0f));
            kf.reset();
            CHECK(kf.state() == fresh.state());
            CHECK(kf.covariance_factor() == fresh.covariance_factor());
        };
        {
            Law<kKfFarStart, float>::Recursive kf;
            const decltype(kf)                 fresh;
            recursive(kf, fresh);
        }
        {
            KalmanFilter       kf{kKfFarStart.as<float>()};
            const decltype(kf) fresh{kKfFarStart.as<float>()};
            recursive(kf, fresh);
        }
        // An entry that is not finite is refused, about a point or not.
        const double nan = runtime_nan();
        CHECK(design::state_feedback(kCart, kTs, kWeights, kNoise, kFar, design::InitialEstimate{{4096.0, nan}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedback(kCart, kTs, kWeights, kNoise, design::InputDisturbance{.walk = 1e-2}, design::InitialEstimate{{0.0, 0.0, nan}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE("set_operating_point leaves an InitialEstimate's start where it is: reset() returns to x̂₀, absolute, on a filter that holds it as members (#555)") {
        const ColVec<2, double>          x0{4096.25, -0.5};
        constexpr design::OperatingPoint kMoved{.x = {4000.0, 0.0}, .u = {1.5}, .y = {4000.0}};
        const auto                       check = [&](auto& f) {
            CHECK(f.set_operating_point(kMoved));
            f.reset();
            CHECK(within_ulps(f.state_estimate(), x0, 4.0, 4096.0));
        };
        Law<kLqgDistFarStart, double>::Tunable tunable;
        check(tunable.estimator);
        Law<kLqgDistFarStart, double>::Dense dense{kLqgDistFarStart};
        check(dense.estimator);
        FixedGainObserver observer{design::kalman(kCart, kTs, kNoise, kFar, design::InitialEstimate{4096.25, -0.5})};
        check(observer);
        KalmanFilter kf{kKfFarStart};
        CHECK(kf.set_operating_point(kMoved));
        kf.reset();
        CHECK(within_ulps(kf.state(), x0, 4.0, 4096.0));
        // Without an InitialEstimate the filter starts from the point, wherever it is now.
        FixedGainObserver at_point{design::kalman(kCart, kTs, kNoise, kFar)};
        CHECK(at_point.set_operating_point(kMoved));
        at_point.reset();
        CHECK(within_ulps(at_point.state_estimate(), kMoved.x, 4.0, 4096.0));
    }

    TEST_CASE("A target folded into a gain on r is the move from a point far from 0, under fast-math too: an LQR and an LQI with a StateLimits, float, the Law and ::Dense (#391)") {
        const auto check = [](auto& law, auto& hand) {
            const ColVec<4, float> x_op = kServoFar.x.as<float>();
            const float            u_op = static_cast<float>(kServoFar.u(0));
            for (int k = 0; k < 300; ++k) {
                const float            wave = damp::sin(0.21f * static_cast<float>(k));
                const float            r = handed_over(4096.0f + (0.3f * static_cast<float>((k / 40) % 3)));
                const ColVec<4, float> x{handed_over(4096.0f + (0.4f * wave)), handed_over(4096.0f + (0.3f * damp::cos(0.17f * static_cast<float>(k)))), handed_over(4096.0f - (0.05f * wave)), handed_over(4096.0f + (0.2f * wave))};
                ColVec<4, float>       dx{};
                for (size_t i = 0; i < 4; ++i) {
                    dx(i) = handed_over(x(i) - x_op(i));
                }
                const float u = law.step(r, x);
                const float u_hand = hand.step(handed_over(r - 4096.0f), dx) + u_op;
                CHECK(within_ulps(u, u_hand, 16.0f, 4.0f)); // an ulp of x_op, 4.9e-4, times K would be 1e3 of these
            }
        };
        {
            Law<kServoLqrFar, float>  law;
            Law<kServoLqrHand, float> hand;
            check(law, hand);
        }
        {
            Law<kServoLqrFar, float>::Dense  law{kServoLqrFar.as<float>()};
            Law<kServoLqrHand, float>::Dense hand{kServoLqrHand.as<float>()};
            check(law, hand);
        }
        {
            Law<kServoLqiFar, float>  law;
            Law<kServoLqiHand, float> hand;
            check(law, hand);
        }
        Law<kServoLqiFar, float>::Dense  law{kServoLqiFar.as<float>()};
        Law<kServoLqiHand, float>::Dense hand{kServoLqiHand.as<float>()};
        check(law, hand);
    }

    TEST_CASE("A planned trajectory under a measured disturbance at a point far from 0: the target's move under d meets it as a deviation, a regulator on a filter and on the state, float, the Law and ::Dense (#494)") {
        const ColVec<4, float> x_op = kServoFar.x.as<float>();
        const float            u_op = static_cast<float>(kServoFar.u(0));
        const auto             run = [&](auto& law, auto& hand, const auto& reading, const auto& deviation) {
            for (int k = 0; k < 300; ++k) {
                const float            wave = damp::sin(0.21f * static_cast<float>(k));
                const ColVec<1, float> d{handed_over(0.37f * static_cast<float>((k / 40) % 3))};
                ColVec<4, float>       x{};
                ColVec<4, float>       dx{};
                ColVec<4, float>       x_ref{};
                ColVec<4, float>       dx_ref{};
                for (size_t i = 0; i < 4; ++i) {
                    x(i) = handed_over(4096.0f + (0.1f * wave * static_cast<float>(i + 1)));
                    dx(i) = handed_over(x(i) - x_op(i));
                    x_ref(i) = handed_over(4096.0f + (0.25f * static_cast<float>(k % 3)));
                    dx_ref(i) = handed_over(x_ref(i) - x_op(i));
                }
                const ColVec<1, float> u_ref{handed_over(2.125f)};
                const float            u = law.step(x_ref, u_ref, d, reading(x));
                const float            u_hand = hand.step(dx_ref, ColVec{handed_over(u_ref(0) - u_op)}, d, deviation(dx)) + u_op;
                CHECK(within_ulps(u, u_hand, 64.0f, 4.0f));
            }
        };
        const auto state = [](const ColVec<4, float>& x) { return x; };
        const auto speed = [](const ColVec<4, float>& x) { return ColVec{x(3)}; };
        {
            Law<kServoPushLqgFar, float>  law;
            Law<kServoPushLqgHand, float> hand;
            run(law, hand, speed, speed);
        }
        {
            Law<kServoPushLqgFar, float>::Dense  law{kServoPushLqgFar.as<float>()};
            Law<kServoPushLqgHand, float>::Dense hand{kServoPushLqgHand.as<float>()};
            run(law, hand, speed, speed);
        }
        {
            Law<kServoPushLqrFar, float>  law;
            Law<kServoPushLqrHand, float> hand;
            run(law, hand, state, state);
        }
        Law<kServoPushLqrFar, float>::Dense  law{kServoPushLqrFar.as<float>()};
        Law<kServoPushLqrHand, float>::Dense hand{kServoPushLqrHand.as<float>()};
        run(law, hand, state, state);
    }

    TEST_CASE("A disturbance model's anchor at a point far from 0 is the target's move from the point: a target off the state's float grid, each spelling in float") {
        // y = 0.3·x: the target for r is x_t = r/0.3. Formed absolute, target_y_ref·r + offset, it rounds at x_op's resolution, 2.4e-4,
        // and K multiplies the filter's deviation from it: 4000 ulps of u_op off on these weights, at any optimization level.
        const float y_op = static_cast<float>(kFarGeared.y(0));
        const float r = handed_over(y_op + 0.075f);
        const float r_hand = handed_over(r - y_op);
        const auto  held = [&](auto& l, float y, int) { return l.step(r, ColVec{y}); };
        const auto  held_hand = [&](auto& l, float dy, int) { return l.step(r_hand, ColVec{dy}); };
        // A planned trajectory beside r is a difference from the target: the same for both laws
        const auto fed = [&](auto& l, float y, int k) { return l.step(r, ColVec{0.01f * static_cast<float>(k % 3), 0.02f}, 0.125f, ColVec{y}); };
        const auto fed_hand = [&](auto& l, float dy, int k) { return l.step(r_hand, ColVec{0.01f * static_cast<float>(k % 3), 0.02f}, 0.125f, ColVec{dy}); };
        const auto pushed = [&](auto& l, float y, int k) { return l.step(r, ColVec{handed_over(0.1f * static_cast<float>((k / 50) % 2))}, ColVec{y}); };
        const auto pushed_hand = [&](auto& l, float dy, int k) { return l.step(r_hand, ColVec{handed_over(0.1f * static_cast<float>((k / 50) % 2))}, ColVec{dy}); };
        {
            Law<kLqgDistGeared, float>     law;
            Law<kLqgDistGearedHand, float> hand;
            check_far(law, hand, held, held_hand, kFarGeared, 0.3f);
        }
        {
            Law<kLqgDistGeared, float>::Tunable     law;
            Law<kLqgDistGearedHand, float>::Tunable hand;
            check_far(law, hand, held, held_hand, kFarGeared, 0.3f);
        }
        {
            Law<kLqgDistGeared, float>::Dense     law{kLqgDistGeared.as<float>()};
            Law<kLqgDistGearedHand, float>::Dense hand{kLqgDistGearedHand.as<float>()};
            check_far(law, hand, held, held_hand, kFarGeared, 0.3f);
        }
        {
            Law<kLqgDistGeared, float>     law;
            Law<kLqgDistGearedHand, float> hand;
            check_far(law, hand, fed, fed_hand, kFarGeared, 0.3f);
        }
        {
            Law<kLqgPushGeared, float>     law;
            Law<kLqgPushGearedHand, float> hand;
            check_far(law, hand, pushed, pushed_hand, kFarGeared, 0.3f);
        }
        {
            Law<kLqgPushGeared, float>::Dense     law{kLqgPushGeared.as<float>()};
            Law<kLqgPushGearedHand, float>::Dense hand{kLqgPushGearedHand.as<float>()};
            check_far(law, hand, pushed, pushed_hand, kFarGeared, 0.3f);
        }

        // The same law composed by hand from the design's filter and target: anchor(estimator, r) takes r absolute,
        // and u = u_a − K·(the stored deviation) is the hand composition's on deviations, its u_a plus u_op.
        FixedGainObserver               about{kLqgDistGeared.estimator.as<float>()};
        FixedGainObserver               plain{kLqgDistGearedHand.estimator.as<float>()};
        const detail::SteadyStateTarget tg_about{kLqgDistGeared.target.as<float>()};
        const detail::SteadyStateTarget tg_plain{kLqgDistGearedHand.target.as<float>()};
        const auto                      K = kLqgDistGeared.K.as<float>();
        float                           u_about = static_cast<float>(kFarGeared.u(0)); // the input applied before the first tick: the point's
        float                           u_plain = 0.0f;
        const auto                      composed = [&K](const auto& target, float& u_prev, float reference) {
            return [&K, &target, &u_prev, reference](auto& filter, float y, int) {
                filter.predict(ColVec{u_prev});
                filter.update(ColVec{y});
                target.anchor(filter, ColVec{reference});
                u_prev = filter.anchor_input()(0) - (K * detail::leading<2>(detail::Access::at_command(filter)))(0);
                return u_prev;
            };
        };
        check_far(about, plain, composed(tg_about, u_about, r), composed(tg_plain, u_plain, r_hand), kFarGeared, 0.3f);
        CHECK(within_ulps(about.anchor_state()(0), plain.anchor_state()(0) + static_cast<float>(kFarGeared.x(0)), 2.0f)); // read out absolute: the point added, at x_op's resolution
    }

    TEST_CASE("A filter alone stays a deviation at a point far from 0, under fast-math too: the observer and the recursive Kalman filter in float, on each store") {
        {
            FixedGainObserver about{kKfFar.as<float>()};
            FixedGainObserver plain{kKf.as<float>()};
            check_far_filter(about, plain);
        }
        {
            Law<kKfFar, float> about;
            Law<kKf, float>    plain;
            check_far_filter(about, plain);
        }
        {
            Law<kKfFar, float>::Tunable about;
            Law<kKf, float>::Tunable    plain;
            check_far_filter(about, plain);
        }
        {
            KalmanFilter about{kKfFar.as<float>()};
            KalmanFilter plain{kKf.as<float>()};
            check_far_filter(about, plain);
        }
        {
            Law<kKfFar, float>::Recursive about;
            Law<kKf, float>::Recursive    plain;
            check_far_filter(about, plain);
        }
    }

    TEST_CASE_TEMPLATE("An estimator's state() and step() are the estimate, absolute about a point: the observer and the recursive filter, on each store", T, float, double) {
        {
            FixedGainObserver est{kKfP.as<T>()};
            check_estimate_at_rest<T>(est);
            static_assert(std::is_same_v<decltype(est.step(ColVec<1, T>{}, ColVec<1, T>{})), ColVec<2, T>>); // a deviation inside: the estimate is formed on the call
            static_assert(std::is_same_v<decltype(est.state()), ColVec<2, T>>);
            static_assert(std::is_same_v<decltype(detail::Access::at_command(est)), const ColVec<2, T>&>); // the stored deviation, in place
            static_assert(StateEstimator<decltype(est), 2, 1, 1, T>);
        }
        {
            Law<kKfP, T> est;
            check_estimate_at_rest<T>(est);
        }
        {
            typename Law<kKfP, T>::Tunable est;
            check_estimate_at_rest<T>(est);
        }
        {
            KalmanFilter est{kKfP.as<T>()};
            check_estimate_at_rest<T>(est);
            static_assert(std::is_same_v<decltype(est.step(ColVec<1, T>{}, ColVec<1, T>{})), ColVec<2, T>>);
            static_assert(StateEstimator<decltype(est), 2, 1, 1, T>);
        }
        {
            typename Law<kKfP, T>::Recursive est;
            check_estimate_at_rest<T>(est);
        }
        // Without a point and without a disturbance model the estimate is what the filter stores: by const reference, as it was.
        FixedGainObserver plain{kKf.as<T>()};
        KalmanFilter      recursive{kKf.as<T>()};
        static_assert(std::is_same_v<decltype(plain.step(ColVec<1, T>{}, ColVec<1, T>{})), const ColVec<2, T>&>);
        static_assert(std::is_same_v<decltype(plain.state()), const ColVec<2, T>&>);
        static_assert(std::is_same_v<decltype(recursive.step(ColVec<1, T>{}, ColVec<1, T>{})), const ColVec<2, T>&>);
        static_assert(std::is_same_v<decltype(recursive.state()), const ColVec<2, T>&>);
        CHECK(&plain.state() == &detail::Access::at_command(plain));

        // With a disturbance model state() is [x̂; d̂], the anchor and the point added: it does not move when the anchor does.
        FixedGainObserver               anchored{kKfAbout.as<T>()};
        const detail::SteadyStateTarget target{kTgAbout.as<T>()};
        const Point<T>                  p{};
        static_assert(std::is_same_v<decltype(anchored.state()), ColVec<3, T>>);
        CHECK(within_ulps(anchored.state(), ColVec{p.x(0), p.x(1), T{0}}, T{8}, T{1})); // at the point before any reading
        for (int k = 0; k < 30; ++k) {
            const ColVec<3, T> x = anchored.step(ColVec{p.y(0) + static_cast<T>(0.2)}, p.u);
            CHECK(within_ulps(x, detail::stacked(anchored.state_estimate(), ColVec{anchored.disturbance_estimate()}), T{8}, T{1}));
            target.anchor(anchored, ColVec{static_cast<T>(1.0)});
            CHECK(within_ulps(anchored.state(), x, T{64}, T{1})); // the anchor moved, the estimate did not
        }
        CHECK(anchored.set_state(ColVec{static_cast<T>(0.6), static_cast<T>(0.1), static_cast<T>(-0.4)}));
        CHECK(within_ulps(anchored.state_estimate(), ColVec{static_cast<T>(0.6), static_cast<T>(0.1)}, T{64}, T{1}));
        CHECK(within_ulps(anchored.disturbance_estimate(), static_cast<T>(-0.4), T{64}, T{1}));
        CHECK(anchored.set_state(1, T{0}));
        CHECK(anchored.set_state(2, static_cast<T>(0.25)));
        CHECK(within_ulps(anchored.state(), ColVec{static_cast<T>(0.6), T{0}, static_cast<T>(0.25)}, T{64}, T{1}));
    }

    TEST_CASE_TEMPLATE("set_operating_point takes the plant's point on a filter whose model holds delay states: the observer and the recursive filter", T, float, double) {
        const auto check = [](auto& moved, auto& there) {
            const auto estimate = moved.state_estimate();
            CHECK(moved.set_operating_point(kOther.as<T>()));                                                     // the plant's: two states and one input, on a model of five and one
            CHECK(within_ulps(moved.state_estimate(), estimate, T{8}, T{1}));                                     // the estimate stays where it is
            static_assert(std::is_same_v<decltype(moved.operating_point()), design::OperatingPoint<2, 1, 1, T>>); // the plant's point, on a model of five states
            CHECK(within_ulps(moved.operating_point().x, damp::as<T>(kOther.x), T{0}));                           // read out as it was given: the plant's x, with no delay state in it
            CHECK(within_ulps(moved.operating_point().u, damp::as<T>(kOther.u), T{0}));
            CHECK(within_ulps(moved.operating_point().y, damp::as<T>(kOther.y), T{0}));
            CHECK(within_ulps(moved.operating_point().x, there.operating_point().x, T{0}));
            const auto before = moved.operating_point();
            CHECK_FALSE(moved.set_operating_point(design::OperatingPoint{.x = {runtime_nan<T>(), T{0}}, .u = {T{0}}, .y = {T{0}}}));
            CHECK(within_ulps(moved.operating_point().x, before.x, T{0}));                                          // refused: nothing changed
            CHECK(moved.set_operating_point(design::OperatingPoint{.x = {}, .u = {}, .y = {static_cast<T>(0.2)}})); // x and u left out: 0
            CHECK(within_ulps(moved.operating_point().x, ColVec{T{0}, T{0}}, T{0}));
            CHECK(within_ulps(moved.operating_point().y, ColVec{static_cast<T>(0.2)}, T{0}));
            CHECK(moved.set_operating_point(there.operating_point())); // as operating_point() returns it: on the model u_op is in the delay states and y_op in the late reading's, which the ticks below read
            CHECK(within_ulps(moved.operating_point().x, there.operating_point().x, T{0}));
            CHECK(moved.reset(there.state()));
            for (int k = 0; k < 40; ++k) {
                const ColVec<1, T> y{static_cast<T>(-0.1) + (static_cast<T>(0.01) * static_cast<T>(k))};
                const ColVec<1, T> u{static_cast<T>(-0.5) + (static_cast<T>(0.1) * static_cast<T>(k % 4))};
                CHECK(within_ulps(ColVec<5, T>(moved.step(y, u)), ColVec<5, T>(there.step(y, u)), T{64}, T{1})); // the filter designed there
            }
        };
        {
            FixedGainObserver moved{kKfLate.as<T>()};
            FixedGainObserver there{kKfLateThere.as<T>()};
            check(moved, there);
        }
        {
            typename Law<kKfLate, T>::Tunable      moved;
            typename Law<kKfLateThere, T>::Tunable there;
            check(moved, there);
        }
        // The recursive filter: its covariance stays too.
        KalmanFilter moved{kKfLate.as<T>()};
        KalmanFilter there{kKfLateThere.as<T>()};
        CHECK(moved.set_operating_point(kOther.as<T>()));
        CHECK(within_ulps(moved.operating_point().x, there.operating_point().x, T{0}));
        CHECK(within_ulps(moved.operating_point().x, damp::as<T>(kOther.x), T{0})); // the plant's, on the recursive filter too
        CHECK(moved.reset(there.state(), there.covariance()));                      // reset(x0, P0) absolute, as state() reports it
        for (int k = 0; k < 40; ++k) {
            const ColVec<1, T> y{static_cast<T>(-0.1) + (static_cast<T>(0.01) * static_cast<T>(k))};
            const ColVec<1, T> u{static_cast<T>(-0.5) + (static_cast<T>(0.1) * static_cast<T>(k % 4))};
            CHECK(within_ulps(moved.step(y, u), there.step(y, u), T{64}, T{1}));
        }
        static_assert(!moves_point<Law<kKfLate, T>>);                     // nothing moves a Law's constants
        static_assert(!moves_point<typename Law<kKfLate, T>::Recursive>); // nor its recursive filter's
        static_assert(!moves_point<decltype(FixedGainObserver{kKf})>);

        // A law passes its filter the plant's point too: the filter's model takes a measured disturbance after u, and its point is the plant's one input.
        typename Law<kLqgPush, T>::Dense law{damp::as<T>(kLqgPush)};
        CHECK(law.set_operating_point(kOther.as<T>()));
        CHECK(within_ulps(law.estimator.operating_point().u, ColVec{static_cast<T>(-0.5)}, T{0}));
        CHECK(law.estimator.set_operating_point(kPoint.as<T>())); // and the filter itself, given the plant's
        CHECK(within_ulps(law.estimator.operating_point().u, ColVec{static_cast<T>(2.0)}, T{0}));
    }

    TEST_CASE_TEMPLATE("A StateLimits about a point is in the state's own units: the Law, ::Tunable and ::Dense, on a measured state and through a filter", T, float, double) {
        const auto p = kMoving.as<T>();
        const auto measured = [](auto& l, const ColVec<2, T>& x) { return l.step(x); };
        const auto filtered = [](auto& l, const ColVec<2, T>& x) { return l.step(ColVec{x(0) + static_cast<T>(0.2)}); }; // y = C·x, and y_op is C·x_op + 0.2
        const auto filtered_hand = [](auto& l, const ColVec<2, T>& dx) { return l.step(ColVec{dx(0)}); };
        {
            Law<kLqrSpeed, T>     law;
            Law<kLqrSpeedHand, T> hand;
            check_demand<T>(law, hand, p, measured, measured);
            static_assert(sizeof(Law<kLqrSpeed, T>) == sizeof(Law<kLqrSpeedHand, T>)); // the box less the point: a constant of the type
            CHECK(law.state_limits().lower(0) == static_cast<T>(0.1));                 // absolute, as the design gave it
            CHECK(law.state_limits().upper(0) == static_cast<T>(0.5));
        }
        {
            Law<kLqgSpeed, T>     law;
            Law<kLqgSpeedHand, T> hand;
            check_demand<T>(law, hand, p, filtered, filtered_hand);
        }
        {
            typename Law<kLqgSpeed, T>::Dense     law{damp::as<T>(kLqgSpeed)};
            typename Law<kLqgSpeedHand, T>::Dense hand{damp::as<T>(kLqgSpeedHand)};
            check_demand<T>(law, hand, p, filtered, filtered_hand);
            CHECK(law.state_limits().upper(0) == static_cast<T>(0.5));
        }
        const auto moved = [&](auto& law, auto& hand) {
            check_demand<T>(law, hand, p, measured, measured);
            CHECK(law.state_limits().lower(0) == static_cast<T>(0.1));
            CHECK(law.state_limits().upper(0) == static_cast<T>(0.5));

            // set_limits takes the limit as state_limits() reports it: absolute.
            const design::StateLimits wider{.states = {1}, .outer = {0}, .lower = T{0}, .upper = static_cast<T>(0.6)};
            design::StateLimits       wider_hand{.states = {1}, .outer = {0}, .lower = static_cast<T>(-0.3), .upper = static_cast<T>(0.3)};
            CHECK(law.set_limits(wider));
            CHECK(hand.set_limits(wider_hand));
            check_demand<T>(law, hand, p, measured, measured);
            CHECK(law.state_limits().upper(0) == static_cast<T>(0.6));

            // set_operating_point keeps it absolute: the same ends, about the new point.
            CHECK(law.set_operating_point(kSlower.as<T>()));
            wider_hand = design::StateLimits{.states = {1}, .outer = {0}, .lower = static_cast<T>(-0.1), .upper = static_cast<T>(0.5)};
            CHECK(hand.set_limits(wider_hand));
            check_demand<T>(law, hand, kSlower.as<T>(), measured, measured);
            CHECK(law.state_limits().lower(0) == T{0});
            CHECK(law.state_limits().upper(0) == static_cast<T>(0.6));
        };
        {
            typename Law<kLqrSpeed, T>::Dense     law{damp::as<T>(kLqrSpeed)};
            typename Law<kLqrSpeedHand, T>::Dense hand{damp::as<T>(kLqrSpeedHand)};
            moved(law, hand);
        }
        {
            typename Law<kLqrSpeed, T>::Tunable     law;
            typename Law<kLqrSpeedHand, T>::Tunable hand;
            moved(law, hand);
        }
        // The limit binds on this run: without it the first command is another.
        Law<kLqrSpeed, T>  limited;
        Law<kLqrMoving, T> free;
        const ColVec<2, T> behind{p.x(0) - T{2}, p.x(1)};
        CHECK(damp::abs(limited.step(behind) - free.step(behind)) > T{1});
    }

    TEST_CASE("A design without a point pays nothing for it: no storage, and the type it was") {
        static_assert(sizeof(Law<kLqgDist, float>) == sizeof(Law<kLqgDistHand, float>)); // the target's offset and the filter's point: constants of the type
        static_assert(sizeof(Law<kLqrDelay, float>) == sizeof(Law<kLqrDelayHand, float>));
        static_assert(sizeof(Law<kLqgHand, float>::Dense) < sizeof(Law<kLqg, float>::Dense)); // ::Dense holds the point as members only where the design took one
        static_assert(sizeof(Law<kLqgDistHand, float>::Dense) < sizeof(Law<kLqgDist, float>::Dense));
        static_assert(sizeof(decltype(detail::SteadyStateTarget{kTgPlain})) < sizeof(decltype(detail::SteadyStateTarget{kTgAbout})));
        static_assert(sizeof(decltype(FixedGainObserver{kKfPlain})) < sizeof(decltype(FixedGainObserver{kKfAbout})));
        static_assert(sizeof(decltype(KalmanFilter{kKf})) < sizeof(decltype(KalmanFilter{kKfP})));
        static_assert(sizeof(Law<kKfP, float>::Recursive) == sizeof(Law<kKf, float>::Recursive));
        static_assert(sizeof(Law<kKfLate, float>) == sizeof(Law<kKfLatePlain, float>));                                                                                                                                                                           // the point, and the plant it is of: constants of the type
        static_assert(sizeof(Law<kKfLate, float>::Tunable) < sizeof(decltype(FixedGainObserver{kKfLate.as<float>()})));                                                                                                                                           // ::Tunable holds the point's columns, the plant it is of a constant
        static_assert(sizeof(Law<kLqrSpeedHand, float>::Dense) < sizeof(Law<kLqrSpeed, float>::Dense));                                                                                                                                                           // the demand box less the point: held only about one
        static_assert(std::is_same_v<decltype(FixedGainObserver{kKf}), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double, detail::HeldObserver<detail::ObserverParts::box | detail::ObserverParts::anchor | detail::ObserverParts::whitener>>>); // no point: the type it was, a Kalman design's with its NIS
        static_assert(std::is_same_v<decltype(kTgPlain), const detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(kLqgDistHand.target)>, detail::SteadyStateTargetResult<2, 1, 1, 1, double>>);
        CHECK(kLqgDistHand.target.success);
    }
}

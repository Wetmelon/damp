// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The MPC, the MHE and the model inverses about an operating point (#336): the linearization as the
// plant, or an OperatingPoint option, and a runtime in absolute units. Each is checked against the
// same design on the deviations by hand, its limits less the point, ticked on x − x_op, y − y_op and
// r − y_op with the point added back to what it reports, to a few ulps.

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/design/trim.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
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

constexpr double kTs = 0.05;

// A cart on a slope: a double integrator, its point the one a slope's pull of 2 holds at x = 0.5,
// read by a sensor with its own offset (y off C·x). kMoved is another point of the same model: the
// cart 0.3 further up where the slope pulls by 2.4, the reading 0.3 more.
constexpr StateSpace             kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kPoint{.x = {0.5, 0.0}, .u = {2.0}, .y = {0.7}};
constexpr design::OperatingPoint kMoved{.x = {0.8, 0.0}, .u = {2.4}, .y = {1.0}};
constexpr double                 kLow = 0.5;
constexpr double                 kHigh = 3.5;
constexpr design::MPCCost        kCost{.Qy = 10.0, .Rdu = 0.5, .Ru = 0.05};

// The limits about the point, and by hand on the deviations: u, its rate, the output and the position.
constexpr design::InputLimits     kInput{.lower = {kLow}, .upper = {kHigh}};
constexpr design::InputLimits     kInputHand{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}};
constexpr design::InputRateLimits kRate{.lower = {-20.0}, .upper = {20.0}};
constexpr design::OutputLimits    kOutput{.outputs = {0}, .lower = {0.2}, .upper = {1.6}};
constexpr design::OutputLimits    kOutputHand{.outputs = {0}, .lower = {0.2 - 0.7}, .upper = {1.6 - 0.7}};
constexpr design::StateLimits     kState{.states = {0}, .lower = {0.1}, .upper = {1.5}};
constexpr design::StateLimits     kStateHand{.states = {0}, .lower = {0.1 - 0.5}, .upper = {1.5 - 0.5}};

constexpr auto kMpc = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kPoint);
constexpr auto kMpcHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, kRate, kOutputHand, kStateHand);
constexpr auto kMpcMoved = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState, kMoved);
static_assert(kMpc.success && kMpcHand.success && kMpcMoved.success);

constexpr design::KalmanNoise      kNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr design::InputDisturbance kLoad{.walk = 1e-2};
constexpr auto                     kOffsetFree = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kOutput, kPoint);
constexpr auto                     kOffsetFreeHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInputHand, kOutputHand);
constexpr auto                     kOffsetFreeMoved = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kOutput, kMoved);
static_assert(kOffsetFree.success && kOffsetFreeHand.success && kOffsetFreeMoved.success);

// A filter and no disturbance model: the regulator, and with a target.
constexpr auto kFiltered = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInput, kPoint);
constexpr auto kFilteredHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInputHand);
constexpr auto kFilteredTracked = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInput, kPoint);
constexpr auto kFilteredTrackedHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInputHand);
static_assert(kFiltered.success && kFilteredHand.success && kFilteredTracked.success && kFilteredTrackedHand.success);

constexpr auto kRegulator = design::mpc<12, 4>(kCart, kTs, kCost, kInput, kPoint);
constexpr auto kRegulatorHand = design::mpc<12, 4>(kCart, kTs, kCost, kInputHand);
constexpr auto kDelayed = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, design::InputDelay<2>{0.08}, kPoint);
constexpr auto kDelayedHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, design::InputDelay<2>{0.08});
static_assert(kRegulator.success && kRegulatorHand.success && kDelayed.success && kDelayedHand.success);

// The MHE: a hard floor under the position, absolute 0.3, by hand 0.3 − 0.5.
constexpr design::StateLimits kFloor{.states = {0}, .lower = {0.3}, .lower_ecr = {0.0}};
constexpr design::StateLimits kFloorHand{.states = {0}, .lower = {0.3 - 0.5}, .lower_ecr = {0.0}};
constexpr auto                kMhe = design::mhe<6>(kCart, kTs, kNoise, kFloor, kPoint);
constexpr auto                kMheHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand);
constexpr auto                kMheLoad = design::mhe<6>(kCart, kTs, kNoise, kFloor, kLoad, kPoint);
constexpr auto                kMheLoadHand = design::mhe<6>(kCart, kTs, kNoise, kFloorHand, kLoad);
static_assert(kMhe.success && kMheHand.success && kMheLoad.success && kMheLoadHand.success);

// The inverses, on a lag that the stable inverse takes (the sampled double integrator's zero at −1
// it refuses): 1/((s + 1)(s + 2)), held at x = 0.4 by u = 0.8.
constexpr StateSpace             kLag{.A = Matrix{{0.0, 1.0}, {-2.0, -3.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::OperatingPoint kHeld{.x = {0.4, 0.0}, .u = {0.8}, .y = {0.45}};
constexpr design::OperatingPoint kHeldMoved{.x = {0.6, 0.0}, .u = {1.2}, .y = {0.65}};
constexpr auto                   kForward = design::state_feedforward(kLag, kTs, kHeld);
constexpr auto                   kForwardHand = design::state_feedforward(kLag, kTs);
constexpr auto                   kForwardMoved = design::state_feedforward(kLag, kTs, kHeldMoved);
constexpr auto                   kInverse = design::output_inverse<4>(kLag, kTs, kHeld);
constexpr auto                   kInverseHand = design::output_inverse<4>(kLag, kTs);
constexpr auto                   kInverseMoved = design::output_inverse<4>(kLag, kTs, kHeldMoved);
static_assert(kForward.success && kForwardHand.success && kForwardMoved.success && kInverse.success && kInverseHand.success && kInverseMoved.success);
constexpr auto kForwardDelayed = design::state_feedforward(kLag, kTs, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kForwardDelayedMoved = design::state_feedforward(kLag, kTs, design::InputDelay<2>{0.08}, kHeldMoved);
constexpr auto kInverseDelayed = design::output_inverse<4>(kLag, kTs, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kInverseDelayedMoved = design::output_inverse<4>(kLag, kTs, design::InputDelay<2>{0.08}, kHeldMoved);
static_assert(kForwardDelayed.success && kForwardDelayedMoved.success && kInverseDelayed.success && kInverseDelayedMoved.success);

// The MHE on the lag at those two points, which differ in x, u and y and are both steady states of
// its model (u = 2x): the estimator moved from one to the other is the one designed there.
constexpr auto kMheLag = design::mhe<6>(kLag, kTs, kNoise, kFloor, kHeld);
constexpr auto kMheLagMoved = design::mhe<6>(kLag, kTs, kNoise, kFloor, kHeldMoved);
constexpr auto kMheLagDelayed = design::mhe<6>(kLag, kTs, kNoise, kFloor, design::InputDelay<2>{0.08}, kHeld);
constexpr auto kMheLagDelayedMoved = design::mhe<6>(kLag, kTs, kNoise, kFloor, design::InputDelay<2>{0.08}, kHeldMoved);
static_assert(kMheLag.success && kMheLagMoved.success && kMheLagDelayed.success && kMheLagDelayedMoved.success);

// A point far from 0 against the loop's resolution in float: x_op = 4096, where a float resolves
// 4.9e-4. kGeared reads 0.3·x, so its target's map of r is not 1 and neither its y_op nor its
// target for a reference on the float grid lies on x's grid.
constexpr design::OperatingPoint      kFar{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr StateSpace                  kGeared{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{0.3, 0.0}}};
constexpr design::OperatingPoint      kFarGeared{.x = {4096.0, 0.0}, .u = {2.0}, .y = {0.3 * 4096.0}};
constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {0.5}}};
constexpr auto                        kFarMeasured = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kFar);
constexpr auto                        kFarMeasuredHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand);
constexpr auto                        kFarFiltered = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInput, kFar);
constexpr auto                        kFarRegulator = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInput, kFar);
constexpr auto                        kFarFree = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kFar);
constexpr auto                        kFarFreeHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInputHand);
constexpr auto                        kFarDelayed = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInput, design::InputDelay<2>{0.08}, kFar);
constexpr auto                        kFarDelayedHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, design::TrackedOutputs{}, kInputHand, design::InputDelay<2>{0.08});
constexpr auto                        kFarPushed = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kPush, kInput, kFar);
constexpr auto                        kFarPushedHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kPush, kInputHand);
constexpr auto                        kFarGearedFree = design::mpc<12, 4>(kGeared, kTs, kCost, kNoise, kLoad, kInput, kFarGeared);
constexpr auto                        kFarGearedFreeHand = design::mpc<12, 4>(kGeared, kTs, kCost, kNoise, kLoad, kInputHand);
static_assert(kFarMeasured.success && kFarMeasuredHand.success && kFarFiltered.success && kFarRegulator.success && kFarFree.success && kFarFreeHand.success);
static_assert(kFarDelayed.success && kFarDelayedHand.success && kFarPushed.success && kFarPushedHand.success && kFarGearedFree.success && kFarGearedFreeHand.success);

// The MHE there, with an InputDelay: the delay states are the inputs applied. Its floor is 0.25
// under the point, on the float grid at 4096: a limit is given absolute, and one off that grid is
// another limit in float than its hand one less the point.
constexpr design::StateLimits kFarFloor{.states = {0}, .lower = {4096.0 - 0.25}, .lower_ecr = {0.0}};
constexpr design::StateLimits kFarFloorHand{.states = {0}, .lower = {-0.25}, .lower_ecr = {0.0}};
constexpr auto                kMheFar = design::mhe<6>(kCart, kTs, kNoise, kFarFloor, design::InputDelay<2>{0.08}, kFar);
constexpr auto                kMheFarHand = design::mhe<6>(kCart, kTs, kNoise, kFarFloorHand, design::InputDelay<2>{0.08});
static_assert(kMheFar.success && kMheFarHand.success);

// The inverses there: the lag as a mass on a spring anchored at 4096, held against a pull of 2.
constexpr design::OperatingPoint kFarHeld{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr auto                   kFarForward = design::state_feedforward(kLag, kTs, kFarHeld);
constexpr auto                   kFarInverse = design::output_inverse<4>(kLag, kTs, kFarHeld);
static_assert(kFarForward.success && kFarInverse.success);

// The model the loops run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point @p op's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x;
    ColVec<1, T> u;
    ColVec<1, T> y;

    template<typename P>
    explicit Point(const P& op) : x(op.x.template as<T>()), u(op.u.template as<T>()), y(op.y.template as<T>()) {}
};

/** @brief The cart's next deviation from the point under the absolute input @p u, and a push @p push on it. */
template<typename T>
ColVec<2, T> next(const ColVec<2, T>& dx, T u, const Point<T>& p, T push = T{0}) {
    return ColVec<2, T>((kModel.A.as<T>() * dx) + (kModel.B.as<T>() * ColVec<1, T>{u - p.u(0) + push}));
}

/** @brief A measured-state MPC about the point against the one on deviations by hand: r in y's units, steps that ride the limits. */
template<typename T, typename Law, typename Hand>
void check_measured(Law& law, Hand& hand, int ticks = 160) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(-0.3), T{0}};
    for (int k = 0; k < ticks; ++k) {
        const T r = (k < 80) ? static_cast<T>(1.4) : static_cast<T>(0.4); // up to near the output's ceiling, then down
        const T u = law.step(r, ColVec<2, T>(dx + p.x));
        const T u_hand = hand.step(r - p.y(0), dx) + p.u(0);
        CHECK(within_ulps(u, u_hand, T{512}, static_cast<T>(kHigh)));
        CHECK(u >= static_cast<T>(kLow));
        CHECK(u <= static_cast<T>(kHigh));
        CHECK(law.last_status() == hand.last_status());
        dx = next(dx, u, p);
    }
    CHECK(within_ulps(law.applied(), hand.applied() + p.u(0), T{512}, static_cast<T>(kHigh)));
}

/** @brief An offset-free MPC about the point against the hand one: absolute readings and r, a load it learns, an absolute estimate. */
template<typename T, typename Law, typename Hand>
void check_offset_free(Law& law, Hand& hand) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(0.2), T{0}};
    const T        r = static_cast<T>(1.1);
    for (int k = 0; k < 200; ++k) {
        const ColVec<1, T> dy = kModel.C.as<T>() * dx;
        const T            u = law.step(r, ColVec<1, T>(dy + p.y));
        const T            u_hand = hand.step(r - p.y(0), dy) + p.u(0);
        CHECK(within_ulps(u, u_hand, T{1024}, static_cast<T>(kHigh)));
        dx = next(dx, u, p, static_cast<T>(-0.3)); // a load the model does not know
    }
    CHECK(within_ulps(law.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{1024}, T{1}));
    CHECK(within_ulps(law.disturbance_estimate(), hand.disturbance_estimate(), T{1024}, T{1}));
    CHECK(damp::abs((dx(0) + p.y(0)) - r) < static_cast<T>(1e-2)); // offset-free: the reading at r despite the load
}

/** @brief Two MPCs fed the same absolute data, to a few ulps of the input's range. */
template<typename T, typename A, typename B, typename Read>
void check_alike(A& a, B& b, const Point<T>& p, Read read, int ticks = 120) {
    ColVec<2, T> dx{static_cast<T>(-0.25), T{0}};
    for (int k = 0; k < ticks; ++k) {
        const T u = a.step(static_cast<T>(1.3), read(dx, p));
        const T v = b.step(static_cast<T>(1.3), read(dx, p));
        CHECK(within_ulps(u, v, T{1024}, static_cast<T>(kHigh)));
        dx = next(dx, u, p);
    }
}

/** @brief An MHE about the point against the hand one: absolute readings and inputs, an absolute estimate held off its floor. */
template<typename T, typename About, typename Hand>
void check_mhe(About& about, Hand& hand) {
    const Point<T> p{kPoint};
    ColVec<2, T>   dx{static_cast<T>(-0.15), static_cast<T>(-0.4)}; // heading for the floor
    for (int k = 0; k < 60; ++k) {
        const T            u = p.u(0) + static_cast<T>(0.5) * static_cast<T>((k / 10) % 2);
        const ColVec<1, T> noise{static_cast<T>(0.01) * static_cast<T>((k * 7) % 5 - 2)};
        dx = next(dx, u, p);
        const ColVec<1, T> dy = ColVec<1, T>(kModel.C.as<T>() * dx) + noise;
        about.step(ColVec<1, T>(dy + p.y), ColVec<1, T>{u});
        hand.step(dy, ColVec<1, T>{u - p.u(0)});
        CHECK(about.last_status() == hand.last_status());
        CHECK(within_ulps(about.state_estimate(), ColVec<2, T>(hand.state_estimate() + p.x), T{1024}, T{1}));
        CHECK(about.state()(0) >= static_cast<T>(0.3) - static_cast<T>(1e-5)); // the floor, absolute
    }
    CHECK(within_ulps(about.window_state(0), ColVec<2, T>(hand.window_state(0) + p.x), T{1024}, T{1}));
}

/** @brief @p v as a sensor or a setpoint hands it over: read back from memory the compiler cannot see through, so no arithmetic of the test's folds into the law's. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/**
 * @brief An MPC about the far point @p point against the hand one, both given the same measurement
 *        in @p T: @p tick ticks the law about the point on the absolute measurement (the state with
 *        @p Measured, else the reading @p gear·x), @p hand_tick the hand law on its deviation, which
 *        the subtraction gives exactly.
 *
 * Every state, reading and reference is handed over as a sensor's is: a test that forms y_op + δy
 * where the compiler sees it gives fast-math the δy back for free, and shows a precision no
 * firmware gets. The commands agree to 16 ε of the command and u_op, 48 ulps of a command near
 * u_op: the QP's solve carries its gradient's last bits through the factor of H, 2 ulps as
 * measured, where an estimate, a target or a trajectory rounded at x_op's resolution left 140 to
 * 1100 in float (and an LQ law's gain 1e5).
 */
template<bool Measured, typename T, typename Law, typename Hand, typename Tick, typename HandTick, typename P>
void check_far(Law& law, Hand& hand, const Tick& tick, const HandTick& hand_tick, const P& point, T gear = T{1}) {
    const Point<T> p{point};
    ColVec<2, T>   dx{static_cast<T>(0.02), T{0}};
    for (int k = 0; k < 200; ++k) {
        T u{};
        T u_hand{};
        if constexpr (Measured) {
            const ColVec<2, T> x{handed_over(dx(0) + p.x(0)), dx(1)};
            u = tick(law, x, k);
            u_hand = hand_tick(hand, ColVec<2, T>{handed_over(x(0) - p.x(0)), dx(1)}, k) + p.u(0);
        } else {
            const T y = handed_over((gear * dx(0)) + p.y(0)); // the reading, as the sensor rounds it
            u = tick(law, ColVec<1, T>{y}, k);
            u_hand = hand_tick(hand, ColVec<1, T>{handed_over(y - p.y(0))}, k) + p.u(0);
        }
        CHECK(within_ulps(u, u_hand, T{16}, p.u(0)));
        dx = next(dx, u, p, static_cast<T>(0.05) * static_cast<T>((k / 50) % 2)); // a push that comes and goes
    }
}

/** @brief check_far on each spelling of the `constexpr` design @p kRes against the hand design @p kHand: the Law, ::Tunable and ::Dense. */
template<const auto& kRes, const auto& kHand, bool Measured, typename T, typename Tick, typename HandTick, typename P>
void check_far_spellings(const Tick& tick, const HandTick& hand_tick, const P& point, T gear = T{1}) {
    {
        Law<kRes, T>  law;
        Law<kHand, T> hand;
        check_far<Measured, T>(law, hand, tick, hand_tick, point, gear);
    }
    {
        typename Law<kRes, T>::Tunable  law;
        typename Law<kHand, T>::Tunable hand;
        check_far<Measured, T>(law, hand, tick, hand_tick, point, gear);
    }
    {
        typename Law<kRes, T>::Dense  law{kRes.template as<T>()};
        typename Law<kHand, T>::Dense hand{kHand.template as<T>()};
        check_far<Measured, T>(law, hand, tick, hand_tick, point, gear);
    }
}

/** @brief Whether @p L takes set_operating_point. */
template<typename L>
concept moves_point = requires(L law) { law.set_operating_point(kPoint); };

} // namespace

TEST_SUITE("Operating point: MPC, MHE and the model inverses") {
    TEST_CASE("An MPC about a point is the one on deviations by hand, its limits absolute: the Law and ::Dense, float and double") {
        {
            Law<kMpc, float>     law;
            Law<kMpcHand, float> hand;
            check_measured<float>(law, hand);
        }
        {
            Law<kMpc, double>::Dense     law{kMpc.as<double>()};
            Law<kMpcHand, double>::Dense hand{kMpcHand.as<double>()};
            check_measured<double>(law, hand);
            CHECK(law.limits().input.lower(0) == kLow); // absolute, as the design gave them
            CHECK(law.limits().output.upper(0) == 1.6);
            CHECK(law.limits().state.lower(0) == 0.1);
            CHECK(kMpc.limits.input.upper(0) == kHigh);
            CHECK(within_ulps(kMpc.mpc.b_bound, kMpcHand.mpc.b_bound, 4.0, 1.0)); // the QP's rows: the limits less the point
            CHECK(within_ulps(law.operating_point().y, kPoint.y, 1.0));
        }
    }

    TEST_CASE("set_limits takes absolute limits about a point: the hand MPC with them less the point") {
        Law<kMpc, float>::Dense     law{kMpc.as<float>()};
        Law<kMpcHand, float>::Dense hand{kMpcHand.as<float>()};
        auto                        lim = law.limits();
        auto                        lim_hand = hand.limits();
        lim.output.upper(0) = 1.2f;
        lim_hand.output.upper(0) = 1.2f - 0.7f;
        lim.input.upper(0) = 3.0f;
        lim_hand.input.upper(0) = 1.0f;
        REQUIRE(law.set_limits(lim));
        REQUIRE(hand.set_limits(lim_hand));
        CHECK(law.limits().output.upper(0) == 1.2f);
        check_measured<float>(law, hand);
    }

    TEST_CASE("An offset-free MPC about a point: the filter's absolute readings and estimate, its d̂ learning the load") {
        {
            Law<kOffsetFree, float>     law;
            Law<kOffsetFreeHand, float> hand;
            check_offset_free<float>(law, hand);
        }
        {
            Law<kOffsetFree, double>::Tunable     law;
            Law<kOffsetFreeHand, double>::Tunable hand;
            check_offset_free<double>(law, hand);
        }
        {
            Law<kOffsetFree, float>::Dense     law{kOffsetFree.as<float>()};
            Law<kOffsetFreeHand, float>::Dense hand{kOffsetFreeHand.as<float>()};
            check_offset_free<float>(law, hand);
        }
    }

    TEST_CASE_TEMPLATE("An MPC on a filter with no disturbance model about a point: the estimate read absolute, with a target or without", T, float, double) {
        const Point<T> p{kPoint};
        {
            Law<kFiltered, T>     law;
            Law<kFilteredHand, T> hand;
            ColVec<2, T>          dx{static_cast<T>(0.1), T{0}};
            for (int k = 0; k < 60; ++k) {
                const ColVec<1, T> dy = kModel.C.as<T>() * dx;
                const T            u = law.step(ColVec<1, T>(dy + p.y));
                CHECK(within_ulps(u, hand.step(dy) + p.u(0), T{512}, static_cast<T>(kHigh))); // the estimate's deviation read as absolute: x_op off twice
                dx = next(dx, u, p);
            }
        }
        typename Law<kFilteredTracked, T>::Dense     law{kFilteredTracked.as<T>()};
        typename Law<kFilteredTrackedHand, T>::Dense hand{kFilteredTrackedHand.as<T>()};
        ColVec<2, T>                                 dx{static_cast<T>(-0.2), T{0}};
        for (int k = 0; k < 60; ++k) {
            const ColVec<1, T> dy = kModel.C.as<T>() * dx;
            const T            u = law.step(static_cast<T>(1.1), ColVec<1, T>(dy + p.y));
            CHECK(within_ulps(u, hand.step(static_cast<T>(1.1) - p.y(0), dy) + p.u(0), T{512}, static_cast<T>(kHigh)));
            dx = next(dx, u, p);
        }
    }

    TEST_CASE("reset() about a point keeps the measured state, as without one: the held input returns to u_op") {
        Law<kRegulator, double>     law;
        Law<kRegulatorHand, double> hand;
        const Point<double>         p{kPoint};
        const ColVec<2>             dx{0.2, 0.0};
        law.update(ColVec<2>(dx + p.x));
        hand.update(dx);
        law.reset();
        hand.reset();
        CHECK(within_ulps(law.control(), hand.control() + p.u(0), 512.0, kHigh)); // reset() put x_op in the state's place
        CHECK(law.applied() != doctest::Approx(p.u(0)));                          // a command off u_op: the state was kept
    }

    TEST_CASE("A regulator about a point takes the planned trajectory absolute, and holds the point without one") {
        Law<kRegulator, double>     law;
        Law<kRegulatorHand, double> hand;
        const Point<double>         p{kPoint};
        ColVec<2>                   dx{0.2, 0.0};
        for (int k = 0; k < 120; ++k) {
            const ColVec<2> x = dx + p.x;
            const double    s = 0.004 * k;
            const ColVec<2> x_ref{0.5 + s, 0.08}; // absolute
            const ColVec<1> u_ref{2.0};
            const double    u = (k < 60) ? law.step(x) : law.step(x_ref, u_ref, x);
            const double    u_hand = ((k < 60) ? hand.step(dx) : hand.step(x_ref - p.x, u_ref - p.u, dx)) + p.u(0);
            CHECK(within_ulps(u, u_hand, 512.0, kHigh));
            dx = next(dx, u, p);
        }
    }

    TEST_CASE("An MPC with an InputDelay about a point: the delay states at u_op from the start and after reset()") {
        for (int pass = 0; pass < 2; ++pass) {
            Law<kDelayed, double>     law;
            Law<kDelayedHand, double> hand;
            if (pass == 1) {
                check_measured<double>(law, hand, 20);
                law.reset();
                hand.reset();
                CHECK(law.applied() == 2.0); // the point's u: the deviation law's 0
            }
            check_measured<double>(law, hand);
        }
    }

    TEST_CASE("set_operating_point moves an MPC's point: the law designed at the new point, its limits kept") {
        const Point<double> p{kMoved};
        const auto          state = [](const ColVec<2>& dx, const Point<double>& q) { return dx + q.x; };
        const auto          reading = [](const ColVec<2>& dx, const Point<double>& q) { return (kModel.C * dx) + q.y; };
        {
            Law<kMpc, double>::Dense moved{kMpc.as<double>()};
            REQUIRE(moved.set_operating_point(kMoved));
            CHECK(moved.applied() == kPoint.u(0)); // the held input is absolute, and stays
            Law<kMpcMoved, double>::Dense there{kMpcMoved.as<double>()};
            there.back_calculate(kPoint.u(0)); // the law designed there starts from its own u_op: both from the same input applied
            check_alike<double>(moved, there, p, state);
            CHECK(moved.limits().input.lower(0) == kLow);
        }
        {
            Law<kOffsetFree, double>::Tunable moved;
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, double>::Tunable there;
            moved.estimator.reset(kMoved.x); // the filter's estimate stayed at the old point's: both from the same absolute state
            there.estimator.reset(kMoved.x);
            there.back_calculate(kPoint.u(0));
            check_alike<double>(moved, there, p, reading);
        }
        {
            Law<kOffsetFree, float>::Dense moved{kOffsetFree.as<float>()};
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, float>::Dense there{kOffsetFreeMoved.as<float>()};
            moved.estimator.reset(kMoved.x.as<float>());
            there.estimator.reset(kMoved.x.as<float>());
            there.back_calculate(static_cast<float>(kPoint.u(0)));
            check_alike<float>(moved, there, Point<float>{kMoved}, [](const ColVec<2, float>& dx, const Point<float>& q) { return (kModel.C.as<float>() * dx) + q.y; });
        }
        {
            // A field left out is 0, as on the LQ laws, and a regulator on the measured state with no OutputLimits reads no y.
            Law<kRegulator, double> x_only;
            Law<kRegulator, double> spelled;
            REQUIRE(x_only.set_operating_point(design::OperatingPoint{.x = {0.8, 0.0}}));
            REQUIRE(spelled.set_operating_point(design::OperatingPoint{.x = {0.8, 0.0}, .u = {0.0}, .y = {0.0}}));
            CHECK(x_only.operating_point().u(0) == 0.0);
            const ColVec<2> x{0.9, 0.1};
            CHECK(x_only.step(x) == spelled.step(x));
            Law<kRegulator, double> u_only;
            REQUIRE(u_only.set_operating_point(design::OperatingPoint{.x = {}, .u = {2.4}}));
            CHECK(u_only.operating_point().x(0) == 0.0);
            CHECK(u_only.operating_point().u(0) == 2.4);
        }
        static_assert(moves_point<Law<kMpc, float>>);         // the measured state's Law: its QP and point are members
        static_assert(!moves_point<Law<kOffsetFree, float>>); // its filter's point is a constant of the type
        static_assert(moves_point<Law<kOffsetFree, float>::Tunable>);
        static_assert(!moves_point<Law<kMpcHand, float>>); // no point to move

        Law<kMpc, double>::Dense law{kMpc.as<double>()};
        CHECK_FALSE(law.set_operating_point(design::OperatingPoint{.x = {runtime_nan(), 0.0}, .u = {2.0}, .y = {0.7}}));
        CHECK(law.operating_point().x(0) == 0.5); // nothing changed
    }

    TEST_CASE("An MHE about a point is the one on deviations by hand: absolute readings, inputs and estimate, its floor absolute") {
        {
            Law<kMhe, float>     about;
            Law<kMheHand, float> hand;
            check_mhe<float>(about, hand);
        }
        {
            MHE about{kMhe};
            MHE hand{kMheHand};
            check_mhe<double>(about, hand);
            CHECK(about.limits().state.lower(0) == 0.3);
            auto lim = about.limits();
            auto lim_hand = hand.limits();
            lim.state.lower(0) = 0.35;
            lim_hand.state.lower(0) = 0.35 - 0.5;
            REQUIRE(about.set_limits(lim));
            REQUIRE(hand.set_limits(lim_hand));
            check_mhe<double>(about, hand);
            about.reset();
            hand.reset();
            CHECK(within_ulps(about.state(), hand.state() + kPoint.x, 1.0, 1.0)); // the point, the deviation window's 0
            about.reset(ColVec{0.6, 0.1});
            hand.reset(ColVec{0.1, 0.1});
            check_mhe<double>(about, hand);
        }
        {
            Law<kMheLoad, double>     about;
            Law<kMheLoadHand, double> hand;
            const Point<double>       p{kPoint};
            ColVec<2>                 dx{};
            for (int k = 0; k < 40; ++k) {
                dx = next(dx, 2.1, p, -0.2);
                const ColVec<1> dy = kModel.C * dx;
                about.step(dy + p.y, ColVec{2.1});
                hand.step(dy, ColVec{0.1});
                CHECK(within_ulps(about.state_estimate(), hand.state_estimate() + p.x, 1024.0, 1.0));
                CHECK(within_ulps(about.disturbance_estimate(), hand.disturbance_estimate(), 1024.0, 1.0)); // d has no point
            }
        }
    }

    TEST_CASE("set_operating_point moves an MHE's point and keeps its window absolute: the estimator designed at the new point") {
        // Both points are steady states of the model, so the two estimators are one on the same absolute data, whatever
        // the data: the readings, the inputs (the delay states with them), the arrival prior and the floor all move.
        const auto check_moved = [](auto moved, auto there, const auto& x0, int at) {
            moved.reset(x0); // the same prior, absolute
            there.reset(x0);
            for (int k = 0; k < 60; ++k) {
                if (k == at) {
                    REQUIRE(moved.set_operating_point(kHeldMoved));
                    CHECK(moved.operating_point().u(0) == kHeldMoved.u(0));
                }
                const ColVec<1> u{1.0 + (0.3 * ((k / 7) % 2))};
                const ColVec<1> y{0.5 + (0.02 * (k % 5)) - (0.004 * k)}; // down to the floor at 0.3
                moved.step(y, u);
                there.step(y, u);
                CHECK(moved.last_status() == there.last_status());
                CHECK(within_ulps(moved.state(), there.state(), 1024.0, 1.0));
            }
        };
        for (int at = 0; at < 30; at += 29) {
            check_moved(MHE{kMheLag}, MHE{kMheLagMoved}, ColVec{0.6, 0.0}, at);
            check_moved(MHE{kMheLagDelayed}, MHE{kMheLagDelayedMoved}, ColVec{0.6, 0.0, 1.1, 0.9}, at);
        }
        MHE about{kMhe};
        CHECK_FALSE(about.set_operating_point(design::OperatingPoint{.x = {0.5, 0.0}, .u = {runtime_nan()}, .y = {0.7}}));
        CHECK(about.operating_point().u(0) == 2.0);

        // x and u left out are 0, as on the LQ laws and the MPC; the readings are about y_op, which is given.
        MHE left_out{kMhe};
        MHE spelled{kMhe};
        REQUIRE(left_out.set_operating_point(design::OperatingPoint{.x = {}, .u = {}, .y = {1.0}}));
        REQUIRE(spelled.set_operating_point(design::OperatingPoint{.x = {0.0, 0.0}, .u = {0.0}, .y = {1.0}}));
        CHECK(left_out.operating_point().x(0) == 0.0);
        CHECK(left_out.operating_point().u(0) == 0.0);
        CHECK(left_out.step(ColVec{1.1}, ColVec{0.2}) == spelled.step(ColVec{1.1}, ColVec{0.2}));
    }

    TEST_CASE_TEMPLATE("An MPC at a point far from 0 is the hand one to the rounding of its command: no state, target or reference rounded at the point's size", T, float, double) {
        const T    y_op = static_cast<T>(kFar.y(0));
        const T    r = handed_over(y_op + static_cast<T>(0.25));
        const T    r_hand = handed_over(r - y_op);
        const auto regulated = [](auto& l, const auto& m, int) { return l.step(m); };
        const auto held = [&](auto& l, const auto& m, int) { return l.step(r, m); };
        const auto held_hand = [&](auto& l, const auto& m, int) { return l.step(r_hand, m); };
        const auto ramp = [&](int k, size_t j) { return handed_over(y_op + (static_cast<T>(0.01) * static_cast<T>((k + static_cast<int>(j)) % 40))); };
        const auto previewed = [&](auto& l, const auto& m, int k) {
            typename std::remove_cvref_t<decltype(l)>::Preview ahead{};
            for (size_t j = 0; j < ahead.size(); ++j) {
                ahead[j] = ColVec<1, T>{ramp(k, j)};
            }
            return l.step(ahead, m);
        };
        const auto previewed_hand = [&](auto& l, const auto& m, int k) {
            typename std::remove_cvref_t<decltype(l)>::Preview ahead{};
            for (size_t j = 0; j < ahead.size(); ++j) {
                ahead[j] = ColVec<1, T>{handed_over(ramp(k, j) - y_op)};
            }
            return l.step(ahead, m);
        };
        // A planned trajectory beside r is a difference from the target, the same for both laws.
        const auto fed = [&](auto& l, const auto& m, int k) {
            return l.step(r, ColVec<2, T>{static_cast<T>(0.01) * static_cast<T>(k % 3), static_cast<T>(0.02)}, ColVec<1, T>{static_cast<T>(0.125)}, m);
        };
        const auto fed_hand = [&](auto& l, const auto& m, int k) {
            return l.step(r_hand, ColVec<2, T>{static_cast<T>(0.01) * static_cast<T>(k % 3), static_cast<T>(0.02)}, ColVec<1, T>{static_cast<T>(0.125)}, m);
        };
        // A regulator's is absolute: the hand law's comes less the point.
        const T    x_op = static_cast<T>(kFar.x(0));
        const T    u_op = static_cast<T>(kFar.u(0));
        const auto planned = [&](int k) { return handed_over(x_op + (static_cast<T>(0.25) * static_cast<T>(k % 3))); };
        const auto followed = [&](auto& l, const auto& m, int k) { return l.step(ColVec<2, T>{planned(k), static_cast<T>(0.25)}, ColVec<1, T>{handed_over(u_op + static_cast<T>(0.125))}, m); };
        const auto followed_hand = [&](auto& l, const auto& m, int k) {
            return l.step(ColVec<2, T>{handed_over(planned(k) - x_op), static_cast<T>(0.25)}, ColVec<1, T>{handed_over(handed_over(u_op + static_cast<T>(0.125)) - u_op)}, m);
        };
        const auto steered = [&](auto& l, const auto& m, int k) {
            if (k == 0) {
                l.set_input_target(handed_over(u_op + static_cast<T>(0.3)));
            }
            return l.step(r, m);
        };
        const auto steered_hand = [&](auto& l, const auto& m, int k) {
            if (k == 0) {
                l.set_input_target(handed_over(handed_over(u_op + static_cast<T>(0.3)) - u_op));
            }
            return l.step(r_hand, m);
        };
        const auto pushed = [&](auto& l, const auto& m, int k) { return l.step(r, ColVec<1, T>{handed_over(static_cast<T>(0.1) * static_cast<T>((k / 30) % 2))}, m); };
        const auto pushed_hand = [&](auto& l, const auto& m, int k) { return l.step(r_hand, ColVec<1, T>{handed_over(static_cast<T>(0.1) * static_cast<T>((k / 30) % 2))}, m); };

        SUBCASE("on the measured state: a target, a Preview, a trajectory beside r, an input target") {
            check_far_spellings<kFarMeasured, kFarMeasuredHand, true, T>(held, held_hand, kFar);
            check_far_spellings<kFarMeasured, kFarMeasuredHand, true, T>(previewed, previewed_hand, kFar);
            check_far_spellings<kFarMeasured, kFarMeasuredHand, true, T>(fed, fed_hand, kFar);
            check_far_spellings<kFarMeasured, kFarMeasuredHand, true, T>(steered, steered_hand, kFar);
        }
        SUBCASE("through a filter: the estimate never goes to absolute units and back") {
            check_far_spellings<kFarRegulator, kFilteredHand, false, T>(regulated, regulated, kFar);
            check_far_spellings<kFarRegulator, kFilteredHand, false, T>(followed, followed_hand, kFar);
            check_far_spellings<kFarFiltered, kFilteredTrackedHand, false, T>(held, held_hand, kFar);
            check_far_spellings<kFarFiltered, kFilteredTrackedHand, false, T>(previewed, previewed_hand, kFar);
            check_far_spellings<kFarFiltered, kFilteredTrackedHand, false, T>(fed, fed_hand, kFar);
            check_far_spellings<kFarFiltered, kFilteredTrackedHand, false, T>(steered, steered_hand, kFar);
            check_far_spellings<kFarDelayed, kFarDelayedHand, false, T>(held, held_hand, kFar);
        }
        SUBCASE("with a disturbance model: the target is its move from the point, and the filter's anchor rides with it") {
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(held, held_hand, kFar);
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(previewed, previewed_hand, kFar);
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(fed, fed_hand, kFar);
            check_far_spellings<kFarPushed, kFarPushedHand, false, T>(pushed, pushed_hand, kFar);
        }
        SUBCASE("a reading geared 0.3 to the state: a target off the state's grid") {
            const T    geared_op = static_cast<T>(kFarGeared.y(0));
            const T    geared_r = handed_over(geared_op + static_cast<T>(0.075));
            const T    geared_hand = handed_over(geared_r - geared_op);
            const auto geared = [&](auto& l, const auto& m, int) { return l.step(geared_r, m); };
            const auto geared_by_hand = [&](auto& l, const auto& m, int) { return l.step(geared_hand, m); };
            check_far_spellings<kFarGearedFree, kFarGearedFreeHand, false, T>(geared, geared_by_hand, kFarGeared, static_cast<T>(0.3));
        }
    }

    TEST_CASE_TEMPLATE("An MHE at a point far from 0 keeps its window in deviations: the estimate off the point is the hand one's", T, float, double) {
        const Point<T> p{kFar};
        for (int pass = 0; pass < 2; ++pass) {
            Law<kMheFar, T>     about;
            Law<kMheFarHand, T> hand;
            if (pass == 1) {
                ColVec<4, T> x0 = about.state(); // the point: reset(x0) takes the seed less it
                ColVec<4, T> x0_hand = hand.state();
                x0(0) = handed_over(p.x(0) + static_cast<T>(0.125));
                x0_hand(0) = handed_over(x0(0) - p.x(0));
                about.reset(x0);
                hand.reset(x0_hand);
            }
            ColVec<2, T> dx{static_cast<T>(0.1), static_cast<T>(-0.4)}; // heading for the floor
            for (int k = 0; k < 200; ++k) {
                const T push = static_cast<T>(0.5) * static_cast<T>(((k / 10) % 2 == 0) ? 1 : -1);
                const T u = handed_over(p.u(0) + push + (static_cast<T>(1e-3) * static_cast<T>(k % 7)));
                dx = next(dx, u, p);
                const T y = handed_over(dx(0) + p.y(0) + (static_cast<T>(0.01) * static_cast<T>((k * 7) % 5 - 2)));
                about.step(ColVec<1, T>{y}, ColVec<1, T>{u});
                hand.step(ColVec<1, T>{handed_over(y - p.y(0))}, ColVec<1, T>{handed_over(u - p.u(0))});
                CHECK(about.last_status() == hand.last_status());
                CHECK(within_ulps(about.state()(0), hand.state()(0) + p.x(0), T{1})); // the position: the point added once, an ulp of x_op
                // The velocity, whose point is 0, is what the window holds: to the rounding of the window's positions, where
                // fast-math regrouping u − u_op with the window's terms left 140 ε.
                CHECK(within_ulps(about.state()(1), hand.state()(1), T{16}, T{1} + damp::abs(hand.state()(0))));
                CHECK(within_ulps(about.state()(2), hand.state()(2) + p.u(0), T{2})); // the delay states: the inputs applied
                CHECK(about.state()(0) >= p.x(0) - static_cast<T>(0.25));             // the floor, absolute
            }
        }
    }

    TEST_CASE_TEMPLATE("The model inverses at a point far from 0: the maps run on the deviation, and the point is added once", T, float, double) {
        const Point<T> p{kFarHeld};
        const auto     forward = [&](auto& about, auto& hand) {
            for (int k = 0; k < 100; ++k) {
                const ColVec<2, T> x{handed_over(p.x(0) + static_cast<T>(0.05) + (static_cast<T>(0.01) * static_cast<T>(k))), static_cast<T>(0.2)};
                const ColVec<2, T> x_next{handed_over(p.x(0) + static_cast<T>(0.06) + (static_cast<T>(0.01) * static_cast<T>(k))), static_cast<T>(0.2)};
                const T            u = about.control(x, x_next);
                const T            u_hand = hand.control(ColVec<2, T>{handed_over(x(0) - p.x(0)), x(1)}, ColVec<2, T>{handed_over(x_next(0) - p.x(0)), x_next(1)}) + p.u(0);
                CHECK(within_ulps(u, u_hand, T{8}, p.u(0))); // 3000 ulps of u_op off where B⁺(A − I) multiplied x* and x_op apart
            }
        };
        {
            Law<kFarForward, T>  about;
            Law<kForwardHand, T> hand;
            forward(about, hand);
        }
        {
            typename Law<kFarForward, T>::Tunable  about;
            typename Law<kForwardHand, T>::Tunable hand;
            forward(about, hand);
        }
        {
            StateFeedforward about{kFarForward.template as<T>()};
            StateFeedforward hand{kForwardHand.template as<T>()};
            forward(about, hand);
        }

        const auto inverse = [&](auto& about, auto& hand) {
            using Preview = typename std::remove_cvref_t<decltype(about)>::Preview;
            for (int k = 0; k < 100; ++k) {
                Preview ahead{};
                Preview ahead_hand{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    const T y = handed_over(p.y(0) + static_cast<T>(0.05) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j))));
                    ahead[j] = ColVec<1, T>{y};
                    ahead_hand[j] = ColVec<1, T>{handed_over(y - p.y(0))};
                }
                const auto q = about.step(ahead);
                const auto q_hand = hand.step(ahead_hand);
                CHECK(within_ulps(q.x(0), q_hand.x(0) + p.x(0), T{1}));          // the point added once: an ulp of x_op
                CHECK(within_ulps(q.x(1), q_hand.x(1), T{16}, T{1}));            // its point is 0
                CHECK(within_ulps(q.u(0), q_hand.u(0) + p.u(0), T{16}, p.u(0))); // 3700 ulps of u_op off where U_h multiplied y* and y_op apart
            }
        };
        {
            Law<kFarInverse, T>  about;
            Law<kInverseHand, T> hand;
            inverse(about, hand);
        }
        {
            typename Law<kFarInverse, T>::Tunable  about;
            typename Law<kInverseHand, T>::Tunable hand;
            inverse(about, hand);
        }
        {
            OutputInverse about{kFarInverse.template as<T>()};
            OutputInverse hand{kInverseHand.template as<T>()};
            inverse(about, hand);
        }
    }

    TEST_CASE("The model inverses about a point: x*, u* and y* absolute, the Law, ::Tunable and ::Dense, float and double") {
        const auto check_forward = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            const Point<T> p{kHeld};
            for (int k = 0; k < 20; ++k) {
                const T            s = static_cast<T>(0.01) * static_cast<T>(k);
                const ColVec<2, T> x{static_cast<T>(0.45) + s, static_cast<T>(0.2)};
                const ColVec<2, T> x_next{static_cast<T>(0.46) + s, static_cast<T>(0.2)};
                const T            u = about.control(x, x_next);
                const T            u_hand = hand.control(ColVec<2, T>(x - p.x), ColVec<2, T>(x_next - p.x)) + p.u(0);
                CHECK(within_ulps(u, u_hand, T{64}, T{1}));
            }
            const ColVec<2, T> at = p.x;
            CHECK(within_ulps(T(about.control(at, at)), p.u(0), T{16}, T{1})); // held at the point: its input
        };
        {
            Law<kForward, float>     about;
            Law<kForwardHand, float> hand;
            check_forward(about, hand, 1.0f);
        }
        {
            Law<kForward, double>::Tunable     about;
            Law<kForwardHand, double>::Tunable hand;
            check_forward(about, hand, 1.0);
        }
        {
            StateFeedforward about{kForward.as<float>()};
            StateFeedforward hand{kForwardHand.as<float>()};
            check_forward(about, hand, 1.0f);
        }

        const auto check_inverse = [](auto& about, auto& hand, auto one) {
            using T = decltype(one);
            using Preview = typename std::remove_cvref_t<decltype(about)>::Preview;
            const Point<T> p{kHeld};
            for (int k = 0; k < 30; ++k) {
                Preview ahead{};
                Preview ahead_hand{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    const T y = static_cast<T>(0.45) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j)));
                    ahead[j] = ColVec<1, T>{y};
                    ahead_hand[j] = ColVec<1, T>{y - p.y(0)};
                }
                const auto q = about.step(ahead);
                const auto q_hand = hand.step(ahead_hand);
                CHECK(within_ulps(q.x, ColVec<2, T>(q_hand.x + p.x), T{256}, T{16})); // u* runs to 10: its terms' size
                CHECK(within_ulps(q.u, ColVec<1, T>(q_hand.u + p.u), T{256}, T{16}));
            }
            about.reset();
            hand.reset();
            Preview rest{};
            for (auto& r : rest) {
                r = p.y;
            }
            const auto q = about.step(rest);
            CHECK(within_ulps(q.x, p.x, T{64}, T{1})); // at rest at y_op: the point
            CHECK(within_ulps(q.u, p.u, T{64}, T{1}));
        };
        {
            Law<kInverse, float>     about;
            Law<kInverseHand, float> hand;
            check_inverse(about, hand, 1.0f);
        }
        {
            Law<kInverse, double>::Tunable     about;
            Law<kInverseHand, double>::Tunable hand;
            check_inverse(about, hand, 1.0);
        }
        {
            OutputInverse about{kInverse.as<double>()};
            OutputInverse hand{kInverseHand.as<double>()};
            check_inverse(about, hand, 1.0);
        }
    }

    TEST_CASE("set_gains(res) installs an inverse's redesign at a new point, its offset with it") {
        StateFeedforward ff{kForward};
        REQUIRE(ff.set_gains(kForwardMoved));
        CHECK(within_ulps(ff.control(kHeldMoved.x, kHeldMoved.x), kHeldMoved.u(0), 16.0, 1.0));
        OutputInverse inverse{kInverse};
        REQUIRE(inverse.set_gains(kInverseMoved));
        typename decltype(inverse)::Preview rest{};
        for (auto& r : rest) {
            r = kHeldMoved.y;
        }
        const auto q = inverse.step(rest);
        CHECK(within_ulps(q.x, kHeldMoved.x, 64.0, 1.0));
        CHECK(within_ulps(q.u, kHeldMoved.u, 64.0, 1.0));
    }

    TEST_CASE_TEMPLATE("set_operating_point moves an inverse's point: the inverse designed at the new point, its maps kept", T, float, double) {
        //! The point is the plant's, the delay states at u_op placed by the runtime; the Law, whose
        //! point is a constant of the type, and an inverse about no point have none.
        static_assert(!requires(Law<kForward, T> l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kInverse, T> l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kForwardHand, T>::Dense l) { l.set_operating_point(kHeldMoved); });
        static_assert(!requires(Law<kInverseHand, T>::Dense l) { l.set_operating_point(kHeldMoved); });

        const auto forward = [](auto moved, const auto& designed) {
            using X = ColVec<std::remove_cvref_t<decltype(designed.B_pinv)>::cols(), T>;
            REQUIRE(moved.set_operating_point(kHeldMoved));
            StateFeedforward at{designed.template as<T>()};
            for (int k = 0; k < 10; ++k) {
                X x{};
                X x_next{};
                x(0) = static_cast<T>(0.5) + (static_cast<T>(0.01) * static_cast<T>(k));
                x_next(0) = x(0) + static_cast<T>(0.01);
                CHECK(within_ulps(T(moved.control(x, x_next)), T(at.control(x, x_next)), T{16}, T{1}));
            }
            const auto             before = moved;
            design::OperatingPoint bad = kHeldMoved;
            bad.u(0) = damp::test::runtime_nan<double>();
            CHECK_FALSE(moved.set_operating_point(bad)); // refused, nothing changed
            const X at_point{};
            CHECK(T(moved.control(at_point, at_point)) == T(before.control(at_point, at_point)));
        };
        forward(StateFeedforward{kForward.template as<T>()}, kForwardMoved);
        forward(typename Law<kForward, T>::Tunable{}, kForwardMoved);
        forward(StateFeedforward{kForwardDelayed.template as<T>()}, kForwardDelayedMoved);

        const auto inverse = [](auto moved, const auto& designed) {
            using Inverse = std::remove_cvref_t<decltype(moved)>;
            REQUIRE(moved.set_operating_point(kHeldMoved));
            OutputInverse at{designed.template as<T>()};
            for (int k = 0; k < 10; ++k) {
                typename Inverse::Preview ahead{};
                for (size_t j = 0; j < ahead.size(); ++j) {
                    ahead[j] = ColVec<1, T>{static_cast<T>(0.6) + (static_cast<T>(0.01) * static_cast<T>(k + static_cast<int>(j)))};
                }
                const auto q = moved.step(ahead);
                const auto q_at = at.step(ahead);
                CHECK(within_ulps(q.x, q_at.x, T{64}, T{1}));
                CHECK(within_ulps(q.u, q_at.u, T{64}, T{1}));
            }
            design::OperatingPoint bad = kHeldMoved;
            bad.y(0) = damp::test::runtime_inf<double>();
            CHECK_FALSE(moved.set_operating_point(bad));
            CHECK(moved.point.y(0) == static_cast<T>(kHeldMoved.y(0))); // nothing changed
        };
        inverse(OutputInverse{kInverse.template as<T>()}, kInverseMoved);
        inverse(typename Law<kInverse, T>::Tunable{}, kInverseMoved);
        inverse(OutputInverse{kInverseDelayed.template as<T>()}, kInverseDelayedMoved);

        //! .x and .u left out are 0: the feedforward about u_op alone is the one designed there.
        static constexpr design::OperatingPoint kInputOnly{.x = {}, .u = {1.2}};
        StateFeedforward                        ff{kForward.template as<T>()};
        REQUIRE(ff.set_operating_point(kInputOnly));
        StateFeedforward   ff_at{design::state_feedforward(kLag, kTs, kInputOnly).template as<T>()};
        const ColVec<2, T> x{static_cast<T>(0.3), T{0}};
        CHECK(within_ulps(T(ff.control(x, x)), T(ff_at.control(x, x)), T{16}, T{1}));
    }

    TEST_CASE("The linearization as the plant is the StateSpace with its point as an option; a failed one is refused") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; }; // the slope's pull of 2
        static constexpr auto h = [](const ColVec<2>& x, const ColVec<1>& /*u*/) { return ColVec{x(0) + 0.2}; };
        static constexpr auto lin = design::linearize(f, h, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        const auto            mpc = design::mpc<12, 4>(lin, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kOutput, kState);
        const auto            mhe = design::mhe<6>(lin, kTs, kNoise, kFloor);
        const auto            ff = design::state_feedforward(lin, kTs);
        const auto            inv = design::output_inverse<4>(lin, kTs);
        REQUIRE(mpc.success);
        REQUIRE(mhe.success);
        REQUIRE(ff.success);
        CHECK(inv.status == design::DesignStatus::singular); // the sampled double integrator's zero at −1, as on the StateSpace
        CHECK(within_ulps(mpc.operating_point.y, kPoint.y, 8.0));
        CHECK(within_ulps(mhe.operating_point.x, kPoint.x, 8.0));
        MPC a{mpc};
        MPC b{kMpc};
        for (int k = 0; k < 20; ++k) {
            const ColVec<2> x{0.4 + (0.02 * k), 0.0};
            CHECK(within_ulps(a.step(1.2, x), b.step(1.2, x), 1e9, 1.0)); // the Jacobians are central differences
        }

        const double nan = runtime_nan();
        const auto   failed = design::linearize(f, h, design::OperatingPoint{.x = {nan, 0.0}, .u = {2.0}});
        REQUIRE_FALSE(failed.success);
        CHECK(design::mpc<12, 4>(failed, kTs, kCost, design::TrackedOutputs{}).status == failed.status);
        CHECK(design::mhe<6>(failed, kTs, kNoise).status == failed.status);
        CHECK(design::state_feedforward(failed, kTs).status == failed.status);
        CHECK(design::output_inverse<4>(failed, kTs).status == failed.status);
        CHECK(design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::mhe<6>(kCart, kTs, kNoise, design::OperatingPoint{.x = {0.5, 0.0}, .u = {nan}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::state_feedforward(kLag, kTs, design::OperatingPoint{.x = {nan, 0.0}}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::output_inverse<4>(kLag, kTs, design::OperatingPoint{.x = {0.4, 0.0}, .u = {0.8}, .y = {nan}}).status == design::DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("A linearization that is not at rest is refused by every design about its point; the one a trim found is taken", T, float, double) {
        using Status = design::DesignStatus;
        const T               ts = static_cast<T>(kTs);
        const auto            f = [](const ColVec<2, T>& x, const ColVec<1, T>& u) { return ColVec<2, T>{x(1), u(0) - T{2}}; }; // the slope's pull of 2
        const auto            h = [](const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) { return ColVec<1, T>{x(0) + static_cast<T>(0.2)}; };
        const design::LQRCost cost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};

        // Half a unit more than the pull: the cart accelerates there. The linearization succeeds and keeps it.
        const auto pushed = design::linearize(f, h, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}, .u = {static_cast<T>(2.5)}});
        REQUIRE(pushed.success);
        CHECK(pushed.drift(0) == T{0});
        CHECK(pushed.drift(1) == static_cast<T>(0.5));
        CHECK_FALSE(pushed.at_rest());
        CHECK(design::state_feedback(pushed, ts, cost).status == Status::not_at_rest);
        CHECK(design::state_feedback(pushed, ts, cost, kNoise, design::TrackedOutputs{}).status == Status::not_at_rest);
        CHECK(design::observer(pushed, ts, design::ObserverPoles{0.5, 0.6}).status == Status::not_at_rest);
        CHECK(design::kalman(pushed, ts, kNoise).status == Status::not_at_rest);
        CHECK(design::mpc<12, 4>(pushed, ts, kCost, design::TrackedOutputs{}).status == Status::not_at_rest);
        CHECK(design::mhe<6>(pushed, ts, kNoise).status == Status::not_at_rest);
        CHECK(design::state_feedforward(pushed, ts).status == Status::not_at_rest);
        CHECK(design::output_inverse<4>(pushed, ts).status == Status::not_at_rest);

        // The same Jacobians as a StateSpace with the point as an option are the caller's statement that the model is the
        // deviation's about it: there is no model to ask, and the design is taken.
        CHECK(design::state_feedback(pushed.to_state_space(), ts, cost, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}}).success);
        CHECK(design::mpc<12, 4>(pushed.to_state_space(), ts, kCost, design::TrackedOutputs{}, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}}).success);

        // The trim from that guess finds the input that holds the cart, and every design takes the linearization there.
        const auto held = design::trim(f, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}, .u = {static_cast<T>(2.5)}}, design::FixedStates{0});
        REQUIRE(held.success);
        const auto rest = design::linearize(f, h, held.operating_point);
        REQUIRE(rest.success);
        CHECK(rest.at_rest());
        CHECK(design::state_feedback(rest, ts, cost).success);
        CHECK(design::observer(rest, ts, design::ObserverPoles{0.5, 0.6}).success);
        CHECK(design::kalman(rest, ts, kNoise).success);
        CHECK(design::mpc<12, 4>(rest, ts, kCost, design::TrackedOutputs{}).success);
        CHECK(design::mhe<6>(rest, ts, kNoise).success);
        CHECK(design::state_feedforward(rest, ts).success);
        CHECK(design::output_inverse<4>(rest, ts).status == Status::singular); // its own refusal: the sampled double integrator's zero at −1

        // A trim with a StateDerivative is not at rest on purpose (the cart gathering speed at 0.5 a second), and the designs refuse it.
        const auto gathering = design::trim(f, design::OperatingPoint{.x = {static_cast<T>(0.5), T{0}}}, design::FixedStates{0}, design::StateDerivative{T{0}, static_cast<T>(0.5)});
        REQUIRE(gathering.success);
        const auto moving = design::linearize(f, h, gathering.operating_point);
        REQUIRE(moving.success);
        CHECK(design::state_feedback(moving, ts, cost).status == Status::not_at_rest);
        CHECK(design::mpc<12, 4>(moving, ts, kCost, design::TrackedOutputs{}).status == Status::not_at_rest);
    }

    TEST_CASE("A `constexpr` design on a linearization that is not at rest carries the status, which its Law's declaration would name") {
        static constexpr auto f = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0) - 2.0}; };
        static constexpr auto pushed = design::linearize(f, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.5}});
        static_assert(pushed.success && !pushed.at_rest());
        static_assert(design::state_feedforward(pushed, kTs).status == design::DesignStatus::not_at_rest);
        static_assert(design::state_feedback(pushed, kTs, design::LQRCost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0}).status == design::DesignStatus::not_at_rest);
        static constexpr auto at_rest = design::linearize(f, design::OperatingPoint{.x = {0.5, 0.0}, .u = {2.0}});
        static_assert(at_rest.at_rest() && design::state_feedforward(at_rest, kTs).success);
        CHECK(pushed.drift(1) == 0.5);
    }

    TEST_CASE("A design without a point pays nothing for it: no storage, and the type it was") {
        static_assert(!decltype(kMpcHand)::kPoint && !decltype(kMheHand)::kPoint && !decltype(kForwardHand)::kPoint && !decltype(kInverseHand)::kPoint);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(kMpcHand.target)>, design::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(sizeof(Law<kMpcHand, float>) < sizeof(Law<kMpc, float>)); // the MPC holds its point as members, as its QP
        static_assert(sizeof(Law<kOffsetFreeHand, float>::Dense) < sizeof(Law<kOffsetFree, float>::Dense));
        static_assert(sizeof(Law<kMheHand, float>) < sizeof(Law<kMhe, float>));
        static_assert(sizeof(Law<kForward, float>) == sizeof(Law<kForwardHand, float>)); // the inverses' points: constants of the type
        static_assert(sizeof(Law<kInverse, float>) == sizeof(Law<kInverseHand, float>));
        static_assert(sizeof(Law<kForwardHand, float>::Dense) < sizeof(Law<kForward, float>::Dense));
        static_assert(sizeof(Law<kInverseHand, float>::Dense) < sizeof(Law<kInverse, float>::Dense));
        CHECK(kMpcHand.success);
    }
}

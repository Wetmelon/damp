// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)


// MPC about an operating point (#336): the linearization as the plant, or an OperatingPoint
// option, and a runtime in absolute units. Checked against the same design on deviations by hand.
// MHE and the model inverses live in test_operating_point_mhe.cpp and test_operating_point_inverse.cpp.

#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/detail/steady_state_target.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/state_limits.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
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
constexpr design::ActuatorLimits     kInput{.lower = {kLow}, .upper = {kHigh}};
constexpr design::ActuatorLimits     kInputHand{.lower = {kLow - 2.0}, .upper = {kHigh - 2.0}};
constexpr design::ActuatorRateLimits kRate{.lower = {-20.0}, .upper = {20.0}};
constexpr design::OutputLimits       kOutput{.outputs = {0}, .lower = {0.2}, .upper = {1.6}};
constexpr design::OutputLimits       kOutputHand{.outputs = {0}, .lower = {0.2 - 0.7}, .upper = {1.6 - 0.7}};
constexpr design::StateLimits        kState{.states = {0}, .lower = {0.1}, .upper = {1.5}};
constexpr design::StateLimits        kStateHand{.states = {0}, .lower = {0.1 - 0.5}, .upper = {1.5 - 0.5}};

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

// The same, its filter started away from the point: x̂₀ absolute about it, its offset by hand (#555).
constexpr auto kOffsetFreeStart = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kOutput, kPoint, design::InitialEstimate{0.75, -0.125});
constexpr auto kOffsetFreeStartHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInputHand, kOutputHand, design::InitialEstimate{0.25, -0.125});
static_assert(kOffsetFreeStart.success && kOffsetFreeStartHand.success);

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

// A point far from 0 against the loop's resolution in float: x_op = 4096, where a float resolves
// 4.9e-4. kGeared reads 0.3·x, so its target's map of r is not 1 and neither its y_op nor its
// target for a reference on the float grid lies on x's grid.
constexpr design::OperatingPoint      kFar{.x = {4096.0, 0.0}, .u = {2.0}, .y = {4096.0}};
constexpr StateSpace                  kGeared{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{0.3, 0.0}}};
constexpr design::OperatingPoint      kFarGeared{.x = {4096.0, 0.0}, .u = {2.0}, .y = {0.3 * 4096.0}};
constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {0.5}}};
constexpr design::OutputLimits        kSoft{.outputs = {0}, .upper = {4096.5}}; // 0.5 past kFar's, on every sample
constexpr design::OutputLimits        kSoftHand{.outputs = {0}, .upper = {0.5}};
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
constexpr auto                        kFarPushedAhead = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kPush, design::DisturbancePreview{}, kSoft, kInput, kFar);
constexpr auto                        kFarPushedAheadHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kPush, design::DisturbancePreview{}, kSoftHand, kInputHand);
constexpr auto                        kFarGearedFree = design::mpc<12, 4>(kGeared, kTs, kCost, kNoise, kLoad, kInput, kFarGeared);
constexpr auto                        kFarGearedFreeHand = design::mpc<12, 4>(kGeared, kTs, kCost, kNoise, kLoad, kInputHand);
constexpr auto                        kFarLate = design::mpc<12, 4>(kCart, kTs, kCost, kInput, design::InputDelay<2>{0.08}, kFar);
constexpr auto                        kFarLateHand = design::mpc<12, 4>(kCart, kTs, kCost, kInputHand, design::InputDelay<2>{0.08});
constexpr auto                        kFarLateFiltered = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInput, design::InputDelay<2>{0.08}, kFar);
constexpr auto                        kFarLateFilteredHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kInputHand, design::InputDelay<2>{0.08});
static_assert(kFarLate.success && kFarLateHand.success && kFarLateFiltered.success && kFarLateFilteredHand.success);
static_assert(kFarMeasured.success && kFarMeasuredHand.success && kFarFiltered.success && kFarRegulator.success && kFarFree.success && kFarFreeHand.success);
static_assert(kFarDelayed.success && kFarDelayedHand.success && kFarPushed.success && kFarPushedHand.success && kFarGearedFree.success && kFarGearedFreeHand.success);

// Limits that couple the input, its rate and the reading, absolute about the point; by hand less what the
// rows read there, 2 + 0.7 at kPoint and 4098 at kFar (ends that a float holds, so both round alike).
constexpr design::CoupledLimits kCoupled{.Eu = Matrix{{1.0}, {1.0}}, .Edu = Matrix{{0.0}, {0.05}}, .Ey = Matrix{{1.0}, {0.0}}, .lower = {1.5, 0.75}, .upper = {4.5, 3.25}};
constexpr design::CoupledLimits kCoupledHand{.Eu = kCoupled.Eu, .Edu = kCoupled.Edu, .Ey = kCoupled.Ey, .lower = {1.5 - 2.7, 0.75 - 2.0}, .upper = {4.5 - 2.7, 3.25 - 2.0}};
constexpr design::CoupledLimits kFarCoupled{.Eu = kCoupled.Eu, .Edu = kCoupled.Edu, .Ey = kCoupled.Ey, .lower = {4097.0, 1.0}, .upper = {4098.0625, 2.5}};
constexpr design::CoupledLimits kFarCoupledHand{.Eu = kCoupled.Eu, .Edu = kCoupled.Edu, .Ey = kCoupled.Ey, .lower = {-1.0, -1.0}, .upper = {0.0625, 0.5}};
constexpr auto                  kMpcCoupled = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kCoupled, kPoint);
constexpr auto                  kMpcCoupledHand = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInputHand, kRate, kCoupledHand);
constexpr auto                  kMpcCoupledMoved = design::mpc<12, 4>(kCart, kTs, kCost, design::TrackedOutputs{}, kInput, kRate, kCoupled, kMoved);
constexpr auto                  kFarFreeCoupled = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInput, kFarCoupled, kFar);
constexpr auto                  kFarFreeCoupledHand = design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kInputHand, kFarCoupledHand);
static_assert(kMpcCoupled.success && kMpcCoupledHand.success && kMpcCoupledMoved.success && kFarFreeCoupled.success && kFarFreeCoupledHand.success);

// The model the loops run on, in deviations from the point.
constexpr auto kModel = *discretize(kCart, kTs);

/** @brief The point @p op's x, u and y in the scalar @p T. */
template<typename T>
struct Point {
    ColVec<2, T> x;
    ColVec<1, T> u;
    ColVec<1, T> y;

    template<typename P>
    explicit Point(const P& op) : x(damp::as<T>(op.x)), u(damp::as<T>(op.u)), y(damp::as<T>(op.y)) {}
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
        CHECK(law.last_qp_status() == hand.last_qp_status());
        dx = next(dx, u, p);
    }
    CHECK(within_ulps(law.last_command(), hand.last_command() + p.u(0), T{512}, static_cast<T>(kHigh)));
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
            u_hand = hand_tick(hand, ColVec{handed_over(x(0) - p.x(0)), dx(1)}, k) + p.u(0);
        } else {
            const T y = handed_over((gear * dx(0)) + p.y(0)); // the reading, as the sensor rounds it
            u = tick(law, ColVec{y}, k);
            u_hand = hand_tick(hand, ColVec{handed_over(y - p.y(0))}, k) + p.u(0);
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
        typename Law<kRes, T>::Dense  law{damp::as<T>(kRes)};
        typename Law<kHand, T>::Dense hand{damp::as<T>(kHand)};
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
            CHECK(law.actuator_limits().lower[0] == kLow); // absolute, as the design gave them
            CHECK(law.output_limits().upper[0] == 1.6);
            CHECK(law.state_limits().lower[0] == 0.1);
            CHECK(kMpc.limits.actuator.upper(0) == kHigh);
            CHECK(within_ulps(kMpc.mpc.b_bound.lower, kMpcHand.mpc.b_bound.lower, 4.0, 1.0)); // the QP's rows: the limits less the point
            CHECK(within_ulps(kMpc.mpc.b_bound.upper, kMpcHand.mpc.b_bound.upper, 4.0, 1.0));
            CHECK(within_ulps(law.operating_point().y, kPoint.y, 1.0));
        }
    }

    TEST_CASE("set_limits takes absolute limits about a point: the hand MPC with them less the point") {
        Law<kMpc, float>::Dense     law{kMpc.as<float>()};
        Law<kMpcHand, float>::Dense hand{kMpcHand.as<float>()};
        auto                        output = law.output_limits();
        auto                        output_hand = hand.output_limits();
        auto                        input = law.actuator_limits();
        auto                        input_hand = hand.actuator_limits();
        output.upper(0) = 1.2f;
        output_hand.upper(0) = 1.2f - 0.7f;
        input.upper[0] = 3.0f;
        input_hand.upper[0] = 1.0f;
        REQUIRE(law.set_limits(output, input));
        REQUIRE(hand.set_limits(output_hand, input_hand));
        CHECK(law.output_limits().upper[0] == 1.2f);
        check_measured<float>(law, hand);
    }

    TEST_CASE("CoupledLimits about a point are absolute, moves apart: the hand MPC's less the point, through set_limits and set_operating_point") {
        {
            Law<kMpcCoupled, float>     law;
            Law<kMpcCoupledHand, float> hand;
            check_measured<float>(law, hand);
        }
        Law<kMpcCoupled, double>::Dense     law{kMpcCoupled.as<double>()};
        Law<kMpcCoupledHand, double>::Dense hand{kMpcCoupledHand.as<double>()};
        CHECK((law.coupled_limits().upper[0] == 4.5 && law.coupled_limits().upper[1] == 3.25));
        check_measured<double>(law, hand);
        auto lim = law.coupled_limits();
        auto lim_hand = hand.coupled_limits();
        lim.upper[0] = 3.5;
        lim_hand.upper[0] = 3.5 - 2.7;
        REQUIRE(law.set_limits(lim));
        REQUIRE(hand.set_limits(lim_hand));
        CHECK(law.coupled_limits().upper[0] == 3.5);
        check_measured<double>(law, hand);

        Law<kMpcCoupled, double>::Dense moved{kMpcCoupled.as<double>()};
        REQUIRE(moved.set_operating_point(kMoved));
        Law<kMpcCoupledMoved, double>::Dense there{kMpcCoupledMoved.as<double>()};
        there.back_calculate(kPoint.u(0));
        check_alike<double>(moved, there, Point<double>{kMoved}, [](const ColVec<2>& dx, const Point<double>& q) { return dx + q.x; });
        CHECK((moved.coupled_limits().lower[0] == 1.5 && moved.coupled_limits().lower[1] == 0.75));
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

    TEST_CASE("An offset-free MPC about a point starts its filter at the absolute InitialEstimate, and reset() returns there: the hand MPC from its offset") {
        const auto check = [](auto& law, auto& hand, auto scalar) {
            using T = decltype(scalar);
            const ColVec<2, T> x0{static_cast<T>(0.75), static_cast<T>(-0.125)};
            CHECK(within_ulps(law.state_estimate(), x0, T{4}, T{1}));
            check_offset_free<T>(law, hand);
            law.reset();
            hand.reset();
            CHECK(within_ulps(law.state_estimate(), x0, T{4}, T{1}));
            CHECK(within_ulps(law.disturbance_estimate(), T{0}, T{4}, T{1}));
            check_offset_free<T>(law, hand); // from the start again, the hand MPC's commands
        };
        {
            Law<kOffsetFreeStart, float>     law;
            Law<kOffsetFreeStartHand, float> hand;
            check(law, hand, 0.0f);
        }
        {
            Law<kOffsetFreeStart, double>::Tunable     law;
            Law<kOffsetFreeStartHand, double>::Tunable hand;
            check(law, hand, 0.0);
        }
        {
            Law<kOffsetFreeStart, double>::Dense     law{kOffsetFreeStart};
            Law<kOffsetFreeStartHand, double>::Dense hand{kOffsetFreeStartHand};
            check(law, hand, 0.0);
        }
        CHECK(design::mpc<12, 4>(kCart, kTs, kCost, kNoise, kLoad, kPoint, design::InitialEstimate{{runtime_nan(), 0.0}}).status == design::DesignStatus::invalid_parameter);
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
        law.update(dx + p.x);
        hand.update(dx);
        law.reset();
        hand.reset();
        CHECK(within_ulps(law.control(), hand.control() + p.u(0), 512.0, kHigh)); // reset() put x_op in the state's place
        CHECK(law.last_command() != doctest::Approx(p.u(0)));                     // a command off u_op: the state was kept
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
                CHECK(law.last_command() == 2.0); // the point's u: the deviation law's 0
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
            CHECK(moved.last_command() == kPoint.u(0)); // the held input is absolute, and stays
            Law<kMpcMoved, double>::Dense there{kMpcMoved.as<double>()};
            there.back_calculate(kPoint.u(0)); // the law designed there starts from its own u_op: both from the same input applied
            check_alike<double>(moved, there, p, state);
            CHECK(moved.actuator_limits().lower[0] == kLow);
        }
        {
            Law<kOffsetFree, double>::Tunable moved;
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, double>::Tunable there;
            CHECK(moved.estimator.reset(kMoved.x)); // the filter's estimate stayed at the old point's: both from the same absolute state
            CHECK(there.estimator.reset(kMoved.x));
            there.back_calculate(kPoint.u(0));
            check_alike<double>(moved, there, p, reading);
        }
        {
            Law<kOffsetFree, float>::Dense moved{kOffsetFree.as<float>()};
            REQUIRE(moved.set_operating_point(kMoved));
            Law<kOffsetFreeMoved, float>::Dense there{kOffsetFreeMoved.as<float>()};
            CHECK(moved.estimator.reset(kMoved.x.as<float>()));
            CHECK(there.estimator.reset(kMoved.x.as<float>()));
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
                ahead[j] = ColVec{ramp(k, j)};
            }
            return l.step(ahead, m);
        };
        const auto previewed_hand = [&](auto& l, const auto& m, int k) {
            typename std::remove_cvref_t<decltype(l)>::Preview ahead{};
            for (size_t j = 0; j < ahead.size(); ++j) {
                ahead[j] = ColVec{handed_over(ramp(k, j) - y_op)};
            }
            return l.step(ahead, m);
        };
        // A planned trajectory beside r is a difference from the target, the same for both laws.
        const auto fed = [&](auto& l, const auto& m, int k) {
            return l.step(r, ColVec{static_cast<T>(0.01) * static_cast<T>(k % 3), static_cast<T>(0.02)}, ColVec{static_cast<T>(0.125)}, m);
        };
        const auto fed_hand = [&](auto& l, const auto& m, int k) {
            return l.step(r_hand, ColVec{static_cast<T>(0.01) * static_cast<T>(k % 3), static_cast<T>(0.02)}, ColVec{static_cast<T>(0.125)}, m);
        };
        // A regulator's is absolute: the hand law's comes less the point.
        const T    x_op = static_cast<T>(kFar.x(0));
        const T    u_op = static_cast<T>(kFar.u(0));
        const auto planned = [&](int k) { return handed_over(x_op + (static_cast<T>(0.25) * static_cast<T>(k % 3))); };
        const auto followed = [&](auto& l, const auto& m, int k) { return l.step(ColVec{planned(k), static_cast<T>(0.25)}, ColVec{handed_over(u_op + static_cast<T>(0.125))}, m); };
        const auto followed_hand = [&](auto& l, const auto& m, int k) {
            return l.step(ColVec{handed_over(planned(k) - x_op), static_cast<T>(0.25)}, ColVec{handed_over(handed_over(u_op + static_cast<T>(0.125)) - u_op)}, m);
        };
        const auto steered = [&](auto& l, const auto& m, int k) {
            if (k == 0) {
                CHECK(l.set_input_target(handed_over(u_op + static_cast<T>(0.3))));
            }
            return l.step(r, m);
        };
        const auto steered_hand = [&](auto& l, const auto& m, int k) {
            if (k == 0) {
                CHECK(l.set_input_target(handed_over(handed_over(u_op + static_cast<T>(0.3)) - u_op)));
            }
            return l.step(r_hand, m);
        };
        const auto pushed = [&](auto& l, const auto& m, int k) { return l.step(r, ColVec{handed_over(static_cast<T>(0.1) * static_cast<T>((k / 30) % 2))}, m); };
        const auto pushed_hand = [&](auto& l, const auto& m, int k) { return l.step(r_hand, ColVec{handed_over(static_cast<T>(0.1) * static_cast<T>((k / 30) % 2))}, m); };

        // The same push ahead over the horizon: a disturbance has no point, so both laws take it as it is.
        const auto ahead_of = [](auto& l, int k) {
            typename std::remove_cvref_t<decltype(l)>::MeasuredPreview d{};
            for (size_t j = 0; j < d.size(); ++j) {
                d[j] = ColVec{handed_over(static_cast<T>(0.1) * static_cast<T>(((k + static_cast<int>(j)) / 30) % 2))};
            }
            return d;
        };
        const auto pushed_ahead = [&](auto& l, const auto& m, int k) { return l.step(r, ahead_of(l, k), m); };
        const auto pushed_ahead_hand = [&](auto& l, const auto& m, int k) { return l.step(r_hand, ahead_of(l, k), m); };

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
        SUBCASE("a trajectory on the whole delayed model: absolute, its delay states too (#235)") {
            const auto late = [&](int k) {
                const T s = static_cast<T>(0.05) * static_cast<T>(k % 3);
                return ColVec<4, T>{planned(k), static_cast<T>(0.25), handed_over(u_op + s), handed_over((u_op - s) - static_cast<T>(0.1))};
            };
            const auto late_hand = [&](int k) {
                const auto x = late(k);
                return ColVec<4, T>{handed_over(x(0) - x_op), x(1), handed_over(x(2) - u_op), handed_over(x(3) - u_op)};
            };
            const T    u_ref = handed_over(u_op + static_cast<T>(0.125));
            const auto on_model = [&](auto& l, const auto& m, int k) { return l.step(late(k), u_ref, m); };
            const auto on_model_hand = [&](auto& l, const auto& m, int k) { return l.step(late_hand(k), handed_over(u_ref - u_op), m); };
            check_far_spellings<kFarLate, kFarLateHand, true, T>(on_model, on_model_hand, kFar);
            check_far_spellings<kFarLateFiltered, kFarLateFilteredHand, false, T>(on_model, on_model_hand, kFar);
        }
        SUBCASE("with a disturbance model: the target is its move from the point, and the filter's anchor rides with it") {
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(held, held_hand, kFar);
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(previewed, previewed_hand, kFar);
            check_far_spellings<kFarFree, kFarFreeHand, false, T>(fed, fed_hand, kFar);
            check_far_spellings<kFarPushed, kFarPushedHand, false, T>(pushed, pushed_hand, kFar);
            check_far_spellings<kFarPushedAhead, kFarPushedAheadHand, false, T>(pushed_ahead, pushed_ahead_hand, kFar);
            check_far_spellings<kFarFreeCoupled, kFarFreeCoupledHand, false, T>(held, held_hand, kFar);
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

    TEST_CASE("An MPC design without a point pays nothing for it: no storage, and the type it was") {
        static_assert(!decltype(kMpcHand)::kPoint);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(kMpcHand.target)>, detail::SteadyStateTargetResult<2, 1, 0, 1, double>>);
        static_assert(sizeof(Law<kMpcHand, float>) < sizeof(Law<kMpc, float>)); // an MPC on the measured state holds its point as members, which set_operating_point moves
        static_assert(sizeof(Law<kOffsetFreeHand, float>::Dense) < sizeof(Law<kOffsetFree, float>::Dense));
        CHECK(kMpcHand.success);
    }
}

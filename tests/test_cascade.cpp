// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "damp/backend.hpp"
#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/explicit_mpc.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/state_feedback_runtime.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/close_loop.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/separation.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/access.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::design::DesignStatus;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 1e-3;

// ---- one axis: a voltage, a current, a speed, and a position --------------------------------

constexpr StateSpace kAxis{
    .A = Matrix{{-100.0, -5.0, 0.0}, {50.0, -0.5, 0.0}, {0.0, 1.0, 0.0}},
    .B = Matrix{{100.0}, {0.0}, {0.0}},
    .C = Matrix{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}},
};
constexpr StateSpace kMotorAxis{.A = Matrix{{-100.0, -5.0}, {50.0, -0.5}}, .B = Matrix{{100.0}, {0.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}}; // without the position, which the speed loop leaves out
constexpr StateSpace kWinding{.A = Matrix{{-100.0}}, .B = Matrix{{100.0}}, .C = Matrix{{1.0}}};
constexpr auto       kVolts = design::ActuatorLimits{.lower = -0.75, .upper = 0.75};

constexpr auto kCurrent = design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 300.0}, kVolts);
constexpr auto kCurrentLoop = design::close_loop(kAxis, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1, 2}, design::InnerTicks{5});
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 0.4, .Ki = 2.0}, 5.0 * kTs, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
constexpr auto kDrive = design::cascade(kSpeed, kCurrentLoop);
constexpr auto kDrivePlain = design::cascade(kSpeed, kCurrent, design::InnerTicks{5}, design::DrivenReferences{0});
static_assert(kCurrentLoop && kDrive && kDrivePlain);
static_assert(kDrive.inner_ticks == 5 && kDrive.Ts == kTs && kDrive.references[0] == 0);

/** @brief The cascade of two SISO laws wired by hand: the ticks, the held command, and the outer law told where the inner loop is. */
template<typename Outer, typename Inner, typename T>
struct ByHand {
    Outer outer{};
    Inner inner{};
    int   ticks{1};
    T     limit{};
    T     r{};
    T     held{};
    bool  cut{false};
    int   k{0};
    T     step(T ref, T y_outer, T y_inner) {
        if (k % ticks == 0) {
            held = cut ? held : r;
            cut = false;
            r = outer.step(ref, y_outer);
        }
        ++k;
        const T u = inner.step(r, y_inner);
        if (!cut && damp::abs(u) >= limit) {
            cut = true;
            outer.back_calculate(damp::clamp(y_inner, damp::min(held, r), damp::max(held, r)));
        }
        return u;
    }
};

// ---- two axes: the voltages, the currents, and the speeds ------------------------------------

/** @brief Two axes, x = [i₀, i₁, ω₀, ω₁], their windings coupled by @p c. */
constexpr auto axes(double c) {
    return StateSpace{
        .A = Matrix{{-20.0, 20.0 * c, -2.0, 0.0}, {20.0 * c, -20.0, 0.0, -2.0}, {10.0, 0.0, -0.2, 0.0}, {0.0, 10.0, 0.0, -0.2}},
        .B = Matrix{{20.0, 20.0 * c}, {20.0 * c, 20.0}, {0.0, 0.0}, {0.0, 0.0}},
        .C = Matrix{{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}},
    };
}
constexpr auto windings(double c) {
    return StateSpace{.A = Matrix{{-20.0, 20.0 * c}, {20.0 * c, -20.0}}, .B = Matrix{{20.0, 20.0 * c}, {20.0 * c, 20.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
}
constexpr auto kTwoVolts = design::ActuatorLimits{.lower = {-10.0, -10.0}, .upper = {10.0, 10.0}};
constexpr auto kReadings = design::KalmanNoise{.Q = diag(10.0, 10.0), .R = diag(1e-4, 1e-4)};
constexpr auto kIntegral = design::IntegralAction{.integral_max = ColVec{0.01, 0.01}};

/** @brief The currents of both axes on their readings: an LQGI. */
constexpr auto currents(double c) {
    return design::state_feedback(windings(c), kTs, design::BrysonWeights{.x_max = {1.0, 1.0}, .u_max = {1.0, 1.0}}, kIntegral, kReadings, kTwoVolts);
}

constexpr auto kSpeedIntegral = design::IntegralAction{.integral_max = ColVec{0.3, 0.3}}; // not in the template, where clang does not deduce it

/** @brief The speeds of both axes on the closed current loops @p loop, on their readings: an LQGI at @p tracking_time. */
template<typename Loop>
constexpr auto speeds(const Loop& loop, double tracking_time) {
    constexpr size_t NX = decltype(loop.loop.A)::rows();
    Matrix<NX, NX>   Q = 1e-6 * Matrix<NX, NX>::identity();
    Q(2, 2) = 1.0;
    Q(3, 3) = 1.0;
    return design::state_feedback(
        loop, design::LQRCost{.Q = Q, .R = diag(1.0, 1.0)}, kSpeedIntegral,
        design::KalmanNoise{.Q = Matrix<NX, NX>(1e-2 * Matrix<NX, NX>::identity()), .R = diag(1e-3, 1e-3)}, design::AntiWindup{.tracking_time = tracking_time}
    );
}

constexpr auto kCurrents = currents(0.0);
constexpr auto kCurrentsLoop = design::close_loop(axes(0.0), kCurrents, design::InnerOutputs{0, 1}, design::OuterOutputs{2, 3}, design::InnerTicks{5});
constexpr auto kSpeeds = speeds(kCurrentsLoop, 0.05);
constexpr auto kAxes = design::cascade(kSpeeds, kCurrentsLoop);
static_assert(kCurrentsLoop && kSpeeds && kAxes);

/** @brief The second speed's settling time and integral of absolute error, its reference stepped at 1 s with the first axis at its voltage limit. */
struct Second {
    double settled{0.0};
    double error{0.0};
};

/** @brief The cascade @p law on two axes coupled by @p c for 6 s: the first speed's reference takes its voltage to the limit. */
template<typename L>
Second second_axis(L law, double c) {
    const auto   held = *discretize(axes(c), kTs);
    ColVec<4>    x{};
    Second       out{};
    int          clamped = 0;
    const double r1 = 5.0;
    for (int k = 0; k < 6000; ++k) {
        const double t = k * kTs;
        const ColVec r{100.0, (t < 1.0) ? 0.0 : r1};
        const ColVec u = law.step(r, ColVec{x(2), x(3)}, ColVec{x(0), x(1)});
        clamped += (damp::abs(u(0)) >= 10.0) ? 1 : 0;
        x = held.A * x + held.B * u;
        out.error += damp::abs(r(1) - x(3)) * kTs;
        if (t >= 1.0 && damp::abs(r1 - x(3)) > 0.02 * r1) {
            out.settled = t - 1.0;
        }
    }
    CHECK(clamped > 5000); // the first axis is at its limit for most of it
    return out;
}

// ---- an inner law on the measured state, an MPC, and a third loop ----------------------------

constexpr auto kAxisCost = design::LQRCost{.Q = diag(1.0, 1.0, 1e-3, 1e-3), .R = diag(1.0, 1.0)};
/** @brief The currents of both axes on their measured state, the speeds in it: an LQI. */
constexpr auto kStateCurrents = design::state_feedback(axes(0.3), kTs, kAxisCost, design::IntegralAction{.integral_max = ColVec{0.02, 0.02}, .outputs = {1, 0}}, kTwoVolts);
constexpr auto kStateLoop = design::close_loop(axes(0.3), kStateCurrents, design::OuterOutputs{2, 3}, design::DrivenReferences{1, 0}, design::InnerTicks{5});
constexpr auto kStateAxes = design::cascade(speeds(kStateLoop, 0.0), kStateLoop);

constexpr auto kPredictive = design::mpc<10, 3>(kWinding, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 1e-3}, design::KalmanNoise{.Q = 10.0, .R = 1e-4}, design::InputDisturbance{.walk = 1.0}, kVolts);

constexpr auto kPosition = design::pid(design::Parallel{.Kp = 4.0, .Ki = 1.0}, 10.0 * kTs);
constexpr auto kServo = design::cascade(kPosition, kDrive, design::InnerTicks{10});
constexpr auto kSpeedLoop = design::close_loop(kCurrentLoop, kSpeed, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{2});
constexpr auto kServoOfLoops = design::cascade(kPosition, kSpeedLoop);
static_assert(kStateCurrents && kStateLoop && kStateAxes && kPredictive && kServo && kSpeedLoop && kServoOfLoops);

// ---- an inner law with a limit inside it, its command within its own ---------------------------

constexpr auto kPush = design::ActuatorLimits{.lower = -20.0, .upper = 20.0};

/** @brief The speed on the measured state, the current that the speed and the integral ask for within 1: an LQI. */
constexpr auto kLimitedLqi = design::state_feedback(
    kMotorAxis, kTs, design::BrysonWeights{.x_max = {1.0, 1.0}, .u_max = {5.0}}, design::IntegralAction{.integral_max = 0.05, .outputs = {1}},
    design::StateLimits{.states = {0}, .outer = {1, 2}, .lower = -1.0, .upper = 1.0}, kPush
);
/** @brief The speed on the readings, the current of the plan within 1: an MPC. */
constexpr auto kLimitedMpc = design::mpc<20, 4>(
    kMotorAxis, kTs, design::MPCCost{.Qy = diag(1e-3, 1.0), .Rdu = 1e-2}, design::KalmanNoise{.Q = diag(10.0, 10.0), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.walk = 1.0},
    design::TrackedOutputs{1}, kPush, design::OutputLimits{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}}
);
constexpr auto kPositionPi = design::pid(design::Parallel{.Kp = 4.0, .Ki = 2.0}, 10.0 * kTs);
constexpr auto kOnLimitedLqi = design::cascade(kPositionPi, kLimitedLqi, design::InnerTicks{10});
constexpr auto kOnLimitedMpc = design::cascade(kPositionPi, kLimitedMpc, design::InnerTicks{10});
static_assert(kLimitedLqi && kLimitedMpc && kOnLimitedLqi && kOnLimitedMpc);

/** @brief The axis's position under a cascade: its peak, the largest voltage, and the outer integral at the end of the time the rotor was held. */
struct Positioned {
    double wound{0.0};
    double voltage{0.0};
    double peak{0.0};
    double end{0.0};
};

/** @brief The position's reference at @p r for 12 s, the rotor held for the first @p held of them [ticks]. */
template<typename T, typename L>
Positioned positioned(L law, double r, int held) {
    const auto h = *discretize(kAxis, kTs);
    ColVec<3>  x{};
    Positioned out{};
    for (int k = 0; k < 12000; ++k) {
        const double u = static_cast<double>(law.step(static_cast<T>(r), static_cast<T>(x(2)), ColVec{static_cast<T>(x(0)), static_cast<T>(x(1))}));
        out.voltage = damp::max(out.voltage, damp::abs(u));
        x = h.A * x + h.B * ColVec{u};
        if (k < held) {
            x(1) = 0.0;
            x(2) = 0.0;
            out.wound = static_cast<double>(law.outer().i_term());
        }
        out.peak = damp::max(out.peak, x(2));
    }
    out.end = x(2);
    return out;
}

/** @brief The laws' record of a cascade, beside them: 3 vectors of the references driven, the command, the count, and two flags. */
template<typename T, size_t ND, size_t NU>
struct Record {
    ColVec<ND, T> r[3];
    ColVec<NU, T> u;
    size_t        tick;
    bool          cut[2];
};

} // namespace

TEST_SUITE("Cascade") {
    TEST_CASE_TEMPLATE("SISO in SISO, it is the two laws wired by hand, tick by tick", T, float, double) {
        Law<kDrive, T>                              drive;
        typename Law<kDrive, T>::Tunable            tunable;
        typename Law<kDrivePlain, T>::Dense         dense{damp::as<T>(kDrivePlain)};
        ByHand<Law<kSpeed, T>, Law<kCurrent, T>, T> hand{.ticks = 5, .limit = static_cast<T>(0.75)};
        const auto                                  held = *discretize(kAxis, kTs);
        ColVec<3>                                   x{};
        int                                         clamped = 0;
        CHECK(drive.valid());
        CHECK(drive.inner_ticks() == 5);
        CHECK(drive.sample_time() == static_cast<T>(kTs));
        for (int k = 0; k < 4000; ++k) {
            const T r = (k < 1500) ? T{3} : T{-1};
            const T w = static_cast<T>(x(1));
            const T i = static_cast<T>(x(0));
            const T u = drive.step(r, w, i);
            const T v = hand.step(r, w, i);
            CHECK(within_ulps(u, v, T{64}, T{2}));
            CHECK(within_ulps(tunable.step(r, w, i), v, T{64}, T{2}));
            CHECK(within_ulps(dense.step(r, w, i), v, T{64}, T{2}));
            CHECK(drive.last_command() == u);
            CHECK(damp::abs(u) <= static_cast<T>(0.75));
            clamped += (damp::abs(u) == static_cast<T>(0.75)) ? 1 : 0;
            x = held.A * x + held.B * ColVec{static_cast<double>(v)};
        }
        CHECK(clamped > 20);                                                     // the voltage was on its limit,
        CHECK(static_cast<double>(x(1)) == doctest::Approx(-1.0).epsilon(1e-3)); // and the speed got there
    }

    TEST_CASE("the outer law runs on one tick in N, and the inner law on every one, on the command held in between") {
        static constexpr auto kP2 = design::pid(design::Parallel{.Kp = 2.0}, 4.0 * kTs);
        static constexpr auto kP1 = design::pid(design::Parallel{.Kp = 1.0}, kTs);
        static constexpr auto kRes = design::cascade(kP2, kP1, design::InnerTicks{4});
        Law<kRes, double>     law;
        CHECK(law.inner_ticks() == 4);
        for (int k = 0; k < 12; ++k) {
            const double y = 0.1 * k;
            CHECK(within_ulps(law.step(1.0, y, 0.25), (2.0 * (1.0 - (0.1 * (k - (k % 4))))) - 0.25));
        }
        static_cast<void>(law.step(1.0, 7.0, 0.0));
        CHECK(within_ulps(law.step(1.0, 9.0, 0.0), -12.0)); // not the outer law's tick
        law.reset();                                        // the next step is
        CHECK(within_ulps(law.step(1.0, 0.5, 0.0), 1.0));

        static constexpr auto kEvery = design::cascade(design::pid(design::Parallel{.Kp = 2.0}, kTs), kP1);
        Law<kEvery, double>   every;
        static_cast<void>(every.step(1.0, 0.25, 0.0));
        CHECK(within_ulps(every.step(1.0, 0.5, 0.0), 1.0));
    }

    TEST_CASE_TEMPLATE("two inputs and two outputs in each law: it is the laws wired by hand, and both speeds get there", T, float, double) {
        static_assert(damp::is_same_v<typename Law<kAxes, T>::Command, ColVec<2, T>>);
        Law<kAxes, T>                 law;
        typename Law<kAxes, T>::Dense dense{damp::as<T>(kAxes)};
        Law<kSpeeds, T>               outer;
        Law<kCurrents, T>             inner;
        ColVec<2, T>                  r_inner{};
        const auto                    held = *discretize(axes(0.0), kTs);
        ColVec<4>                     x{};
        const ColVec<2, T>            r{T{1}, T{-2}};
        for (int k = 0; k < 6000; ++k) {
            const ColVec<2, T> w{static_cast<T>(x(2)), static_cast<T>(x(3))};
            const ColVec<2, T> i{static_cast<T>(x(0)), static_cast<T>(x(1))};
            if (k % 5 == 0) {
                r_inner = outer.step(r, w);
            }
            const ColVec<2, T> v = inner.step(r_inner, i);
            CHECK(within_ulps(law.step(r, w, i), v, T{256}, T{1}));
            CHECK(within_ulps(dense.step(r, w, i), v, T{1024}, T{1}));
            x = held.A * x + held.B * ColVec{static_cast<double>(v(0)), static_cast<double>(v(1))};
        }
        CHECK(x(2) == doctest::Approx(1.0).epsilon(1e-3));
        CHECK(x(3) == doctest::Approx(-2.0).epsilon(1e-3));
    }

    TEST_CASE("one input on its limit: the outer channel of the other still gets to its reference") {
        // With every channel told that its command was held at the last one no input was clamped at, the second speed
        // never settles, at an integral of the error of 5.6; with neither told, it is 0.73, 3.0, and 22 at these couplings.
        const Second apart = second_axis(Law<kAxes, double>{}, 0.0);
        CHECK(apart.settled < 0.6);
        CHECK(apart.error < 0.7);

        for (const double c : {0.05, 0.3}) {
            const auto inner = currents(c);
            const auto loop = design::close_loop(axes(c), inner, design::InnerOutputs{0, 1}, design::OuterOutputs{2, 3}, design::InnerTicks{5});
            const auto res = design::cascade(speeds(loop, 0.05), loop);
            REQUIRE(res.success);
            const Second coupled = second_axis(Cascade{res}, c);
            CHECK(coupled.error < ((c < 0.1) ? 0.9 : 2.2));
        }
    }

    // ---- the laws it takes --------------------------------------------------------------

    TEST_CASE_TEMPLATE("an inner reference the outer law does not drive stays the tick's own", T, float, double) {
        static constexpr auto kOne = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
        static constexpr auto kSecond = design::cascade(kOne, kCurrents, design::DrivenReferences{1});
        static_assert(kSecond);
        Law<kSecond, T>   law;
        Law<kOne, T>      outer;
        Law<kCurrents, T> inner;
        const auto        held = *discretize(axes(0.0), kTs);
        ColVec<4>         x{};
        for (int k = 0; k < 8000; ++k) {
            const T            w = static_cast<T>(x(3));
            const ColVec<2, T> i{static_cast<T>(x(0)), static_cast<T>(x(1))};
            const ColVec<2, T> v = law.step(T{2}, static_cast<T>(0.75), w, i); // the second speed's reference, then the first current's
            CHECK(within_ulps(v, inner.step(ColVec<2, T>{static_cast<T>(0.75), outer.step(T{2}, w)}, i), T{256}, T{1}));
            x = held.A * x + held.B * ColVec{static_cast<double>(v(0)), static_cast<double>(v(1))};
        }
        CHECK(x(0) == doctest::Approx(0.75).epsilon(2e-3));
        CHECK(x(3) == doctest::Approx(2.0).epsilon(2e-3));
    }

    TEST_CASE("an inner LQI measures the state, its references in the order its design lists") {
        Law<kStateAxes, double> law;
        const auto              held = *discretize(axes(0.3), kTs);
        ColVec<4>               x{};
        const ColVec            r{2.0, -1.0};
        for (int k = 0; k < 8000; ++k) {
            x = held.A * x + held.B * law.step(r, ColVec{x(2), x(3)}, x);
        }
        CHECK(x(2) == doctest::Approx(2.0).epsilon(1e-3));
        CHECK(x(3) == doctest::Approx(-1.0).epsilon(1e-3));
        // on its limits, the outer law is told of the currents in its own order
        for (int k = 0; k < 400; ++k) {
            x = held.A * x + held.B * law.step(ColVec{300.0, -1.0}, ColVec{x(2), x(3)}, x);
        }
        CHECK(law.outer().last_command()(0) == doctest::Approx(x(0)).epsilon(0.05));
        CHECK(damp::abs(law.outer().last_command()(1) - x(1)) < 0.2 * damp::abs(x(0)));
    }

    TEST_CASE_TEMPLATE("an inner MPC: it is the two laws wired by hand, at the limit too", T, float, double) {
        static constexpr auto                          kRes = design::cascade(kSpeed, kPredictive, design::InnerTicks{5});
        Law<kRes, T>                                   law;
        ByHand<Law<kSpeed, T>, Law<kPredictive, T>, T> hand{.ticks = 5, .limit = static_cast<T>(0.75)};
        const auto                                     held = *discretize(kAxis, kTs);
        ColVec<3>                                      x{};
        int                                            clamped = 0;
        for (int k = 0; k < 2000; ++k) {
            const T u = law.step(T{3}, static_cast<T>(x(1)), static_cast<T>(x(0)));
            CHECK(within_ulps(u, hand.step(T{3}, static_cast<T>(x(1)), static_cast<T>(x(0))), T{4096}, T{1}));
            clamped += (damp::abs(u) >= static_cast<T>(0.7499)) ? 1 : 0;
            x = held.A * x + held.B * ColVec{static_cast<double>(u)};
        }
        CHECK(clamped > 20);
        CHECK(x(1) == doctest::Approx(3.0).epsilon(5e-3));
    }

    TEST_CASE_TEMPLATE("three loops, nested or on the closed loop of a closed loop: the same law, each measurement in its place", T, float, double) {
        static_assert(kServo.inner_ticks == 10 && kServoOfLoops.inner_ticks == 10);
        Law<kServo, T>        law;
        Law<kServoOfLoops, T> of_loops;
        Law<kPosition, T>     position;
        Law<kDrive, T>        drive;
        const auto            held = *discretize(kAxis, kTs);
        ColVec<3>             x{};
        T                     w_ref{};
        for (int k = 0; k < 12000; ++k) {
            const T i = static_cast<T>(x(0));
            const T w = static_cast<T>(x(1));
            const T p = static_cast<T>(x(2));
            const T r = static_cast<T>(0.1); // in the laws' limits
            if (k % 10 == 0) {
                w_ref = position.step(r, p);
            }
            const T u = law.step(r, p, w, i);
            const T by_hand = drive.step(w_ref, w, i);
            const T on_loops = of_loops.step(r, p, w, i);
            if (k < 3000) { // no feedback holds the others to the plant: three integrators in a row add the rounding up, as the cube of the time (#841)
                CHECK(within_ulps(u, by_hand, T{1024}, T{1}));
                CHECK(within_ulps(on_loops, u, T{1024}, T{1}));
            }
            x = held.A * x + held.B * ColVec{static_cast<double>(u)};
        }
        CHECK(x(2) == doctest::Approx(0.1).epsilon(1e-2));
    }

    TEST_CASE("three loops: the outermost law holds while the middle one is on its own limit") {
        // The speed law's command is at its limit of 1 and the voltage within its own: the position's integral would run on.
        static constexpr auto kSlow = design::cascade(kSpeed, design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 300.0}), design::InnerTicks{5}); // no limit on the voltage
        static constexpr auto kRes = design::cascade(kPosition, kSlow, design::InnerTicks{10});
        Law<kRes, double>     law;
        for (int k = 0; k < 2000; ++k) {
            static_cast<void>(law.step(100.0, 0.0, 0.0, 1.0));
        }
        CHECK(law.inner().outer().last_command() == 1.0);
        CHECK(law.outer().i_term() == 0.0); // 2000 at 1 a second for 2 s unheld
        // behind a filter on the inner cascade's reference, the same
        static constexpr auto  kSmoothed = design::cascade(kPosition, design::prefilter(kSlow, design::lowpass_1st({.cutoff = 100.0}, kTs)), design::InnerTicks{10});
        Law<kSmoothed, double> smoothed;
        for (int k = 0; k < 2000; ++k) {
            static_cast<void>(smoothed.step(100.0, 0.0, 0.0, 1.0));
        }
        CHECK(damp::abs(smoothed.outer().i_term()) <= 1.0); // the first tick's, before the filter's output got there
    }

    TEST_CASE("an outer law with a measured disturbance, a regulator, and an extremum seeker: each one's own arguments") {
        static constexpr auto       kOpen = design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 300.0}); // no limit: nothing is told of one
        static constexpr StateSpace kLoad{.A = Matrix{{-0.5}}, .B = Matrix{{50.0}}, .C = Matrix{{1.0}}};
        static constexpr auto       kCost = design::LQRCost{.Q = 1.0, .R = 10.0};
        static constexpr auto       kFed = design::state_feedback(kLoad, kTs, kCost, design::IntegralAction{.integral_max = 1.0}, design::MeasuredDisturbance{.Bd = Matrix{{-1.0}}});
        static constexpr auto       kWithLoad = design::cascade(kFed, kOpen);
        Law<kWithLoad, double>      with_load;
        Law<kFed, double>           fed;
        Law<kOpen, double>          a;
        static constexpr auto       kHold = design::state_feedback(kLoad, kTs, kCost);
        static constexpr auto       kStill = design::cascade(kHold, kOpen);
        Law<kStill, double>         still;
        Law<kHold, double>          hold;
        Law<kOpen, double>          b;
        static constexpr auto       kSeek = design::esc({.dither_amplitude = 0.05, .dither_omega = 250.0, .gain = 60.0, .lowpass_omega = 50.0}, kTs);
        static constexpr auto       kSought = design::cascade(kSeek, kOpen);
        Law<kSought, double>        sought;
        Law<kSeek, double>          seek;
        Law<kOpen, double>          c;
        for (int k = 0; k < 100; ++k) {
            const double w = 0.2 * damp::sin(0.1 * k);
            const double i = 0.1 * damp::sin(0.07 * k);
            const double d = (k < 50) ? 0.0 : 0.4;
            CHECK(within_ulps(with_load.step(0.1, d, w, i), a.step(fed.step(0.1, d, ColVec{w}), i), 64.0, 1.0));
            CHECK(within_ulps(still.step(ColVec{w}, i), b.step(hold.step(ColVec{w}), i), 64.0, 1.0));
            CHECK(within_ulps(sought.step(w, i), c.step(seek.step(w), i), 64.0, 1.0));
        }
        with_load.track(0.1, 0.1, 0.4, 0.2, 0.05);
        still.track(0.1, ColVec{0.2}, 0.05);
        sought.track(0.1, 0.2, 0.05);
        CHECK(with_load.last_command() == 0.1);
        CHECK(with_load.step(0.1, 0.4, 0.2, 0.05) == doctest::Approx(0.1).epsilon(0.02)); // an LQI integrates its error over the period first
    }

    TEST_CASE("other laws on either side: an ADRC, a Smith predictor, an explicit MPC, a table, and a law with a term") {
        static constexpr auto kAdrc = design::adrc(kWinding, kTs, design::ADRCSpec{.bandwidth = 200.0, .observer_bandwidth = 400.0}, kVolts);
        static constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.01}, kTs, design::InputDelay<4>{2.0 * kTs});
        static constexpr auto kOnline = design::mpc<10, 1>(kWinding, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 1e-3}, kVolts, design::TrackedOutputs{});
        static constexpr auto kExplicit = design::explicit_mpc<8, 8>(kOnline, design::ExplicitRange{.state = Bounds{.lower = ColVec{-5.0}, .upper = ColVec{5.0}}, .input = Bounds{.lower = ColVec{-0.75}, .upper = ColVec{0.75}}, .reference = Bounds{.lower = ColVec{-5.0}, .upper = ColVec{5.0}}});
        static constexpr auto kTable = design::schedule({0.0, 1.0}, [](double p) { return design::state_feedback(windings(0.0), kTs, design::LQRCost{.Q = diag(1.0 + p, 1.0), .R = diag(1.0, 1.0)}, design::IntegralAction{.integral_max = ColVec{0.01, 0.01}}, kTwoVolts); });
        static constexpr auto kFed = design::feedforward(kCurrent, 0.5);
        static constexpr auto kOnAdrc = design::cascade(kSpeed, kAdrc, design::InnerTicks{5});
        static constexpr auto kOnSmith = design::cascade(kSpeed, kSmith, design::InnerTicks{5});
        static constexpr auto kOnExplicit = design::cascade(kSpeed, kExplicit, design::InnerTicks{5});
        static constexpr auto kOnTable = design::cascade(design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs), kTable, design::DrivenReferences{0});
        static constexpr auto kOnSum = design::cascade(kSpeed, kFed, design::InnerTicks{5});
        static_assert(kOnAdrc && kOnSmith && kOnExplicit && kOnTable && kOnSum);
        const auto settles = [](size_t which, auto law) {
            CAPTURE(which);
            const auto held = *discretize(kAxis, kTs);
            ColVec<3>  x{};
            for (int k = 0; k < 6000; ++k) {
                x = held.A * x + held.B * ColVec{law.step(1.0, x(1), x(0))};
            }
            CHECK(x(1) == doctest::Approx(1.0).epsilon(5e-3));
        };
        settles(0, Law<kOnAdrc, double>{});
        settles(1, Law<kOnSmith, double>{});
        settles(2, Law<kOnExplicit, double>{});
        settles(3, Law<kOnSum, double>{});
        settles(4, Law<kDrive, double>{});
        Law<kOnTable, double> on_table;
        CHECK(on_table.inner().set_schedule(0.5));
        CHECK(damp::isfinite(on_table.step(1.0, 0.25, 0.0, ColVec{0.0, 0.0})(0)));
    }

    // ---- the contract -------------------------------------------------------------------

    TEST_CASE("the inner command on its limit, a clamp after the cascade, and its move limit hold the outer integral, once in the outer tick") {
        static constexpr auto kPi = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01);
        static constexpr auto kClamped = design::cascade(kPi, design::pid(design::Parallel{.Kp = 2.0}, 0.01, design::ActuatorLimits{.lower = -1.0, .upper = 1.0}));
        static constexpr auto kFree = design::cascade(kPi, design::pid(design::Parallel{.Kp = 2.0}, 0.01));
        static constexpr auto kSlewed = design::cascade(kPi, design::pid(design::Parallel{.Kp = 10.0}, 0.01, design::ActuatorRateLimits{.lower = -1.0, .upper = 1.0}));
        Law<kClamped, double> clamped;
        Law<kFree, double>    told;
        Law<kFree, double>    untold;
        Law<kSlewed, double>  slewed;
        for (int k = 0; k < 100; ++k) {
            CHECK(clamped.step(5.0, 0.0, 0.0) == 1.0);
            told.back_calculate(damp::min(told.step(5.0, 0.0, 0.0), 1.0));
            static_cast<void>(untold.step(5.0, 0.0, 0.0));
            CHECK(within_ulps(slewed.step(1.0, 0.0, 0.0), 0.01 * (k + 1), 64.0, 1.0));
        }
        CHECK(clamped.outer().i_term() == 0.0); // 50 unheld
        CHECK(told.outer().i_term() == 0.0);
        CHECK(untold.outer().i_term() > 40.0);
        CHECK(damp::abs(slewed.outer().i_term()) <= 256.0 * eps<double>());
        CHECK(clamped.actuator_limits().upper[0] == 1.0);
        CHECK(slewed.actuator_rate_limits().upper[0] == 1.0);
        static_cast<void>(clamped.step(0.4, 0.0, 0.5)); // the inner loop follows again: the integral moves
        CHECK(clamped.outer().i_term() > 0.0);

        //! With a tracking time the outer law unwinds by min(h/T_t, 1) of the excess: once for its tick, not at each of the inner ones.
        static constexpr auto  kTracking = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.04, design::AntiWindup{.tracking_time = 0.05});
        static constexpr auto  kOnce = design::cascade(kTracking, design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = -1.0, .upper = 1.0}), design::InnerTicks{4});
        Law<kOnce, double>     once;
        Law<kTracking, double> alone;
        for (int k = 0; k < 8; ++k) {
            CHECK(once.step(5.0, 0.0, 0.0) == 1.0);
        }
        for (int k = 0; k < 2; ++k) {
            static_cast<void>(alone.step(5.0, 0.0));
            alone.back_calculate(0.0);
        }
        CHECK(alone.i_term() != 0.0);
        CHECK(within_ulps(once.outer().i_term(), alone.i_term(), 64.0));
    }

    TEST_CASE_TEMPLATE("an inner law on a limit inside it, its command within its own, holds the outer integral: an LQI's StateLimits, an MPC's OutputLimits", T, float, double) {
        // The rotor is held for 5 s, the current at its limit of 1: the outer integral runs to 10 where the outer law is not told, and the position to 3.1 on the LQI and 3.3 on the MPC.
        const auto check = []<typename L>(const L& law) {
            const Positioned stalled = positioned<T>(law, 1.0, 5000);
            CHECK(stalled.voltage < 10.0); // the command's own limits are 20
            CHECK(stalled.wound < 0.1);
            CHECK(stalled.peak < 1.15);
            CHECK(stalled.end == doctest::Approx(1.0).epsilon(0.01));
            // A long move, on the limit while it speeds up: untold, 1.42 of it at the peak on the LQI, and 1.50 on the MPC.
            CHECK(positioned<T>(law, 20.0, 0).peak < 1.15 * 20.0);
        };
        check(Law<kOnLimitedLqi, T>{});
        check(Law<kOnLimitedMpc, T>{});
        check(typename Law<kOnLimitedLqi, T>::Dense{kOnLimitedLqi});
        check(typename Law<kOnLimitedMpc, T>::Dense{kOnLimitedMpc});
        // behind a filter on the inner law's reference, the same
        static constexpr auto kSmoothed = design::cascade(kPositionPi, design::prefilter(kLimitedLqi, design::lowpass_1st({.cutoff = 100.0}, kTs)), design::InnerTicks{10});
        CHECK(positioned<T>(Law<kSmoothed, T>{}, 1.0, 5000).wound < 0.1);
    }

    TEST_CASE("a coupled limit of an inner MPC's plan holds the outer integral, and a law says whether a limit inside it did") {
        static constexpr auto kBudget = design::mpc<10, 3>(
            kWinding, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 1e-3}, design::KalmanNoise{.Q = 10.0, .R = 1e-4}, design::InputDisturbance{.walk = 1.0}, kVolts,
            design::CoupledLimits{.Eu = Matrix{{1.0}}, .lower = {-0.5}, .upper = {0.5}}
        );
        static constexpr auto kRes = design::cascade(kSpeed, kBudget, design::InnerTicks{5});
        static_assert(kRes);
        Law<kRes, double> law;
        double            u = 0.0;
        for (int k = 0; k < 2000; ++k) {
            u = law.step(1.0, 0.0, 0.0);
        }
        CHECK(u < 0.6);                    // within kVolts, 0.75
        CHECK(law.outer().i_term() < 0.1); // 4 untold

        using detail::Access;
        static_assert(Access::has_reference_cut<Law<kLimitedLqi, float>> && Access::has_reference_cut<Law<kLimitedMpc, float>>);
        static_assert(!Access::has_reference_cut<Law<kStateCurrents, float>>); // no limit inside it: no code
        static_assert(!Access::has_reference_cut<Law<kPredictive, float>>);
        Law<kLimitedLqi, double> lqi;
        static_cast<void>(lqi.step(0.05, ColVec<2>{}));
        CHECK_FALSE(Access::reference_cut(lqi));
        static_cast<void>(lqi.step(5.0, ColVec{0.0, -2.0}));
        CHECK(Access::reference_cut(lqi));
        CHECK(damp::abs(lqi.last_command()) < 19.0);
    }

    TEST_CASE("track, then step returns u, the driven references where their outputs are") {
        static constexpr auto kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, 0.01);
        static constexpr auto kInner = design::pid(design::Parallel{.Kp = 3.0, .Ki = 20.0}, 0.01, design::ActuatorLimits{.lower = -4.0, .upper = 4.0});
        static constexpr auto kRes = design::cascade(kOuter, kInner);
        Law<kRes, double>     law;
        for (int k = 0; k < 30; ++k) {
            static_cast<void>(law.step(1.0, 0.0, 0.0));
        }
        for (int k = 0; k < 30; ++k) {
            law.track(1.25, 2.0, 0.6, 0.3); // an operator holds the actuator at 1.25
        }
        CHECK(law.last_command() == 1.25);
        CHECK(within_ulps(law.step(2.0, 0.6, 0.3), 1.25, 64.0));
        CHECK(within_ulps(law.outer().last_command(), 0.3, 64.0));
        law.track(9.0, 2.0, 0.6, 0.3); // past the inner law's limit: it lands on it
        CHECK(within_ulps(law.step(2.0, 0.6, 0.3), 4.0, 64.0));

        // two axes, the inner law on the measured state: an operator holds the voltages, the axes settle, and the law takes over
        Law<kStateAxes, double> both;
        const auto              held = *discretize(axes(0.3), kTs);
        ColVec<4>               x{};
        const ColVec            u{1.0, -0.5};
        for (int k = 0; k < 20000; ++k) {
            both.track(u, ColVec{x(2), x(3)}, ColVec{x(2), x(3)}, x); // the speeds' references follow them too
            x = held.A * x + held.B * u;
        }
        const ColVec first = both.step(ColVec{x(2), x(3)}, ColVec{x(2), x(3)}, x);
        CHECK(damp::abs(first(0) - u(0)) < 1e-3);
        CHECK(damp::abs(first(1) - u(1)) < 1e-3);
        CHECK(damp::abs(both.outer().last_command()(0) - x(0)) < 1e-3); // the driven references, in the outer law's order
        CHECK(damp::abs(both.outer().last_command()(1) - x(1)) < 1e-3);
    }

    TEST_CASE("a reading the inner law's filter refuses, at a tick on the limit, costs that reading alone") {
        Law<kAxes, double> law;
        const auto         held = *discretize(axes(0.0), kTs);
        ColVec<4>          x{};
        for (int k = 0; k < 6000; ++k) {
            const ColVec r{(k < 1000) ? 100.0 : 1.0, 0.5};
            const ColVec i = (k == 200 || k == 201) ? ColVec{test::runtime_nan(), x(1)} : ColVec{x(0), x(1)};
            const ColVec u = law.step(r, ColVec{x(2), x(3)}, i);
            CHECK(damp::isfinite(u(0)));
            CHECK(damp::isfinite(u(1)));
            if (k == 200) {
                CHECK(law.last_status() == UpdateStatus::refused);
            }
            x = held.A * x + held.B * u;
        }
        CHECK(x(2) == doctest::Approx(1.0).epsilon(1e-2));
        CHECK(x(3) == doctest::Approx(0.5).epsilon(1e-2));
    }

    TEST_CASE("an outer MPC on the closed inner loop, and designs with a Require") {
        static constexpr auto kModel = design::close_loop(kMotorAxis, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{5});
        static constexpr auto kProcess = 1e-2 * decltype(kModel.loop.A)::identity();
        static constexpr auto kPlan = design::mpc<20, 2>(kModel, design::MPCCost{.Qy = 1.0, .Rdu = 1.0}, design::KalmanNoise{.Q = kProcess, .R = 1e-4}, design::InputDisturbance{.walk = 1.0}, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
        static constexpr auto kRes = design::cascade(kPlan, kModel);
        static_assert(kModel && kPlan && kRes);
        Law<kRes, double> law;
        const auto        held = *discretize(kAxis, kTs);
        ColVec<3>         x{};
        for (int k = 0; k < 4000; ++k) {
            x = held.A * x + held.B * ColVec{law.step(2.0, x(1), x(0))};
        }
        CHECK(x(1) == doctest::Approx(2.0).epsilon(5e-3));

        static constexpr auto kChecked = design::pid(kModel, design::LoopShape{.crossover = 20.0, .mode = PIDMode::PI}, design::Require{.phase_margin = 30.0});
        static constexpr auto kInnerChecked = design::pid(kWinding, kTs, design::PolePlacement{.omega_n = 300.0}, design::Require{.phase_margin = 30.0});
        static constexpr auto kBoth = design::cascade(kChecked, kInnerChecked, design::InnerTicks{5});
        static_assert(kChecked && kInnerChecked && kBoth);
        Law<kBoth, float> both;
        CHECK(damp::isfinite(both.step(1.0F, 0.0F, 0.0F)));
    }

    TEST_CASE("limits, valid(), and a redesign: the inner law's, both laws', and all or nothing") {
        using Tunable = Law<kDrive, double>::Tunable;
        Tunable law;
        CHECK(law.valid());
        auto lim = law.actuator_limits();
        CHECK(lim.upper[0] == 0.75);
        lim = {.lower = -0.5, .upper = 0.5};
        REQUIRE(law.set_limits(lim));
        CHECK(law.inner().actuator_limits().upper[0] == 0.5);
        CHECK(law.outer().actuator_limits().upper[0] == 1.0); // its own
        lim.upper = test::runtime_nan();
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == 0.5);

        const auto slower = design::cascade(design::pid(design::Parallel{.Kp = 0.2, .Ki = 1.0}, 5.0 * kTs), design::pid(design::Parallel{.Kp = 1.0, .Ki = 50.0}, kTs), design::InnerTicks{5});
        REQUIRE(slower.success);
        CHECK(law.set_gains(slower));
        CHECK(law.outer().gains().Kp == 0.2);
        CHECK(law.actuator_limits().upper[0] == 0.5); // the limits stay
        const auto other = design::cascade(design::pid(design::Parallel{.Kp = 0.1, .Ki = 1.0}, 4.0 * kTs), design::pid(design::Parallel{.Kp = 9.0, .Ki = 50.0}, kTs), design::InnerTicks{4});
        REQUIRE(other.success);
        CHECK_FALSE(law.set_gains(other)); // the outer law runs at its own period: neither law changed
        CHECK(law.inner().gains().Kp == 1.0);
        CHECK(law.inner_ticks() == 5);

        // a design made at start-up
        const auto                 made = design::cascade(kSpeed, kCurrent, design::InnerTicks{5});
        Law<kDrive, double>::Dense dense{made};
        Cascade                    deduced{made};
        static_assert(damp::is_same_v<decltype(deduced), Law<kDrive, double>::Dense>);
        Law<kDrive, double> constant;
        for (int k = 0; k < 200; ++k) {
            const double w = 0.3 * damp::sin(0.02 * k);
            const double u = constant.step(1.0, w, 0.1);
            CHECK(within_ulps(dense.step(1.0, w, 0.1), u, 64.0, 1.0));
            CHECK(within_ulps(deduced.step(1.0, w, 0.1), u, 64.0, 1.0));
        }
        Law<kDrive, double>::Dense empty;
        CHECK_FALSE(empty.valid());
        CHECK(empty.step(1.0, 0.0, 0.0) == 0.0);
        CHECK(empty.set_gains(made));
        CHECK(empty.valid());
        const auto failed = design::cascade(kSpeed, kCurrent);
        Cascade    refused{failed};
        CHECK_FALSE(refused.valid());
        CHECK(refused.step(1.0, 0.0, 0.0) == 0.0);
        CHECK_FALSE(dense.set_gains(failed));
        CHECK(dense.valid());
    }

    TEST_CASE("it ticks under constant evaluation") {
        static_assert([] {
            constexpr auto outer = design::pid(design::Parallel{.Kp = 2.0}, 0.01);
            constexpr auto inner = design::pid(design::Parallel{.Kp = 3.0}, 0.01);
            Cascade        law{design::cascade(outer, inner)};
            double         u = law.step(1.0, 0.0, 0.0); // the outer command 2, u = 6
            law.back_calculate(1.0);
            law.track(1.0, 1.0, 0.0, 0.0);
            u += law.step(1.0, 0.5, 0.25); // 1, u = 3·0.75
            return damp::abs(u - 8.25) < 1e-12;
        }());
        static_assert([] {
            Law<kAxes, float> law;
            const ColVec      u = law.step(ColVec{1.0F, 0.0F}, ColVec{0.0F, 0.0F}, ColVec{0.0F, 0.0F});
            law.track(u, ColVec{1.0F, 0.0F}, ColVec{0.0F, 0.0F}, ColVec{0.0F, 0.0F});
            return u(0) > 0.0F && damp::abs(u(1)) < 1e-6F;
        }());
    }

    TEST_CASE("it is a law's design: a prefilter, a filter on its command, and an actuator's map go around it") {
        static constexpr auto kSmooth = design::prefilter(kDrive, design::lowpass_1st({.cutoff = 5.0}, kTs));
        static constexpr auto kNotched = design::series(kDrive, design::notch({.center = 60.0, .Q = 1.0}, kTs), design::ActuatorLimits{.lower = -0.5, .upper = 0.5});
        static constexpr auto kValve = design::actuator_map(kDrive, design::DeadZone{.lower = -0.1, .upper = 0.1}, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
        static_assert(kSmooth && kNotched && kValve);
        const auto settles = [](auto law, double dead) {
            const auto held = *discretize(kAxis, kTs);
            ColVec<3>  x{};
            for (int k = 0; k < 8000; ++k) {
                const double u = law.step(1.0, x(1), x(0));
                x = held.A * x + held.B * ColVec{damp::copysign(damp::max(damp::abs(u) - dead, 0.0), u)};
            }
            CHECK(x(1) == doctest::Approx(1.0).epsilon(5e-3));
        };
        settles(Law<kSmooth, double>{}, 0.0);
        settles(Law<kNotched, double>{}, 0.0);
        settles(Law<kValve, double>{}, 0.1);
    }

    TEST_CASE("the record costs what it holds, and the design's Law no gains, list, or count") {
        static_assert(sizeof(Law<kDrive, float>) <= sizeof(Law<kSpeed, float>) + sizeof(Law<kCurrent, float>) + sizeof(Record<float, 1, 1>));
        static_assert(sizeof(Law<kAxes, float>) <= sizeof(Law<kSpeeds, float>) + sizeof(Law<kCurrents, float>) + sizeof(Record<float, 2, 2>));
        static_assert(sizeof(Law<kDrive, float>) < sizeof(Law<kDrive, float>::Tunable) && sizeof(Law<kDrive, float>::Tunable) < sizeof(Law<kDrive, float>::Dense));
    }
}

// ---------------------------------------------------------------------------------------------
// The design's checks
// ---------------------------------------------------------------------------------------------

TEST_SUITE("design::cascade") {
    TEST_CASE("it refuses the first failure: a law's, the closed loop's, a list, a count, and the periods") {
        constexpr auto kOuterAt = [](double Ts) { return design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, Ts); };
        CHECK(design::cascade(kOuterAt(-1.0), kCurrent).status == DesignStatus::invalid_sample_time);
        CHECK(design::cascade(kSpeed, currents(0.0), design::DrivenReferences{2}, design::InnerTicks{5}).status == DesignStatus::bad_index_lists);
        CHECK(design::cascade(kSpeed, kCurrent).status == DesignStatus::invalid_sample_time); // 5 times slower, with no InnerTicks
        CHECK(design::cascade(kSpeed, kCurrent, design::InnerTicks{4}).status == DesignStatus::invalid_sample_time);
        CHECK(design::cascade(kSpeed, kCurrent, design::InnerTicks{0}).status == DesignStatus::invalid_parameter);
        CHECK(design::cascade(kOuterAt(5.0 * kTs), kCurrentLoop).success);
        CHECK(design::cascade(kOuterAt(4.0 * kTs), kCurrentLoop).status == DesignStatus::invalid_sample_time);
        // the middle law of three reads its reference on one tick in 5: at one in 12 it would read the outermost's late
        CHECK(design::cascade(kOuterAt(12.0 * kTs), kDrive, design::InnerTicks{12}).status == DesignStatus::invalid_sample_time);
        CHECK(design::cascade(kOuterAt(15.0 * kTs), kDrive, design::InnerTicks{15}).success);

        // a closed loop that failed: the inner law is fine, and the loop is not stable
        const auto wrong = design::close_loop(kWinding, design::pid(design::Parallel{.Kp = -50.0, .Ki = -100.0}, kTs));
        REQUIRE(wrong.status == DesignStatus::not_stabilizable);
        CHECK(design::cascade(kOuterAt(kTs), wrong).status == DesignStatus::not_stabilizable);
    }

    TEST_CASE("a Separation refuses an inner loop that is not that many times faster, and carries the ratio of loop_margins' bandwidths") {
        // both PIs alone on what they run on: the current's reading of the axis, and the closed current loop
        constexpr auto        kModel = design::close_loop(kMotorAxis, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{5});
        constexpr auto        kSeen = StateSpace{.A = kMotorAxis.A, .B = kMotorAxis.B, .C = Matrix{{1.0, 0.0}}};
        constexpr auto        kInnerMargins = design::loop_margins(kSeen, kCurrent);
        constexpr auto        kOuterMargins = design::loop_margins(kModel, kSpeed);
        static constexpr auto kMet = design::cascade(kSpeed, kModel, design::Separation{.min_ratio = 5});
        static_assert(kModel && kInnerMargins && kOuterMargins && kMet);
        CHECK(kMet.inner_bandwidth == doctest::Approx(kInnerMargins.bandwidth).epsilon(1e-9));
        CHECK(kMet.outer_bandwidth == doctest::Approx(kOuterMargins.bandwidth).epsilon(1e-9));
        CHECK(kMet.separation == doctest::Approx(kInnerMargins.bandwidth / kOuterMargins.bandwidth).epsilon(1e-9));

        // exactly at the ratio it is met, and just past it missed, the ratio found carried all the same
        constexpr auto kAtRatio = design::cascade(kSpeed, kModel, design::Separation{.min_ratio = kMet.separation});
        constexpr auto kMissed = design::cascade(kSpeed, kModel, design::Separation{.min_ratio = kMet.separation * (1.0 + 1e-15)});
        static_assert(kAtRatio);
        static_assert(!kMissed && kMissed.status == DesignStatus::margins_not_met && kMissed.separation == kMet.separation);
        const auto missed = design::cascade(kSpeed, kModel, design::Separation{.min_ratio = 2.0 * kMet.separation});
        CHECK(missed.status == DesignStatus::margins_not_met);
        CHECK(!Cascade{missed}.valid());

        // the Law is the cascade's without it, and so is every other spelling
        static constexpr auto kBare = design::cascade(kSpeed, kModel);
        static_assert(sizeof(Law<kMet, float>) == sizeof(Law<kBare, float>) && sizeof(Law<kMet, float>::Dense) == sizeof(Law<kBare, float>::Dense));
        static_assert(damp::is_same_v<decltype(kMet.as<float>()), decltype(kBare.as<float>())>);
        static_assert(damp::is_same_v<decltype(Cascade{kMet}), decltype(Cascade{kBare})>);
        Law<kMet, float>  law;
        Law<kBare, float> bare;
        for (int k = 0; k < 20; ++k) {
            const float y = 0.01F * static_cast<float>(k);
            CHECK(law.step(1.0F, y, y) == bare.step(1.0F, y, y));
        }
    }

    TEST_CASE("a Separation's own refusals come after the laws' and the loop's, and a loop without a bandwidth has the ratio 0") {
        constexpr design::Separation kAsked{.min_ratio = 5};
        constexpr auto               kModel = design::close_loop(kMotorAxis, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{5});
        const auto                   failed = design::close_loop(kWinding, design::pid(kWinding, kTs, design::PolePlacement{.omega_n = -1.0}));
        REQUIRE(!failed.inner.success);
        const auto refused = design::cascade(design::pid(design::Parallel{.Kp = 1.0}, kTs), failed, kAsked);
        CHECK(refused.status == failed.inner.status);
        CHECK(refused.separation == 0.0);
        CHECK(design::cascade(design::pid(design::Parallel{.Kp = 1.0}, kTs), kModel, kAsked).status == DesignStatus::invalid_sample_time);
        for (const double ratio : {0.0, -1.0, damp::test::runtime_nan()}) {
            CHECK(design::cascade(kSpeed, kModel, design::Separation{.min_ratio = ratio}).status == DesignStatus::invalid_parameter);
        }
        // an outer law that does not hold the closed loop
        CHECK(design::cascade(design::pid(design::Parallel{.Kp = -5.0, .Ki = -50.0}, 5.0 * kTs), kModel, kAsked).status == DesignStatus::not_stabilizable);
        // one whose gain at 0 Hz is under 0.41: |S| starts above 1/√2
        const auto weak = design::cascade(design::pid(design::Parallel{.Kp = 0.001}, 5.0 * kTs), kModel, kAsked);
        CHECK(weak.status == DesignStatus::margins_not_met);
        CHECK(weak.outer_bandwidth == 0.0);
        CHECK(weak.separation == 0.0);
    }

    TEST_CASE("a Separation on several inputs: the slowest inner command that a driven reference reaches, over the fastest outer command") {
        const auto met = design::cascade(kSpeeds, kCurrentsLoop, design::Separation{.min_ratio = 1}); // past the tests' budget for constant evaluation
        const auto outer = design::loop_margins(kCurrentsLoop, kSpeeds);
        REQUIRE(outer.success);
        CHECK(met.outer_bandwidth == doctest::Approx(damp::max(outer.channel[0].bandwidth, outer.channel[1].bandwidth)).epsilon(1e-9));
        CHECK(met.separation == doctest::Approx(met.inner_bandwidth / met.outer_bandwidth));

        // two decoupled currents, the second 20 times cheaper to move: driving the first alone, the second is not asked about
        const auto uneven = design::state_feedback(windings(0.0), kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1e-3)}, design::IntegralAction{.Q = diag(1.0, 1.0)}, kReadings, kTwoVolts);
        REQUIRE(uneven.success);
        const auto one = design::pid(design::Parallel{.Kp = 0.05, .Ki = 0.1}, 5.0 * kTs);
        const auto at = [&](size_t k) {
            return design::cascade(one, design::close_loop(axes(0.0), uneven, design::InnerOutputs{0, 1}, design::OuterOutputs{2 + k}, design::DrivenReferences{k}, design::InnerTicks{5}), design::Separation{.min_ratio = 1});
        };
        const auto seen = StateSpace{.A = axes(0.0).A, .B = axes(0.0).B, .C = Matrix{{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}}};
        const auto inner = design::loop_margins(seen, uneven);
        const auto slow = at(0);
        const auto fast = at(1);
        REQUIRE(inner.success);
        CHECK(inner.channel[1].bandwidth > 3.0 * inner.channel[0].bandwidth);
        CHECK(slow.inner_bandwidth == doctest::Approx(inner.channel[0].bandwidth).epsilon(1e-9));
        CHECK(fast.inner_bandwidth == doctest::Approx(inner.channel[1].bandwidth).epsilon(1e-9));
    }

    TEST_CASE("a Separation on other laws: an inner LQI on its state, an outer LQGI, three loops, and in float") {
        CHECK(design::cascade(speeds(kStateLoop, 0.0), kStateLoop, design::Separation{.min_ratio = 1}).separation > 1.0);
        // three loops: each design::cascade checks its own pair
        const auto outermost = design::cascade(kPosition, kSpeedLoop, design::Separation{.min_ratio = 1});
        CHECK(outermost.outer_bandwidth == doctest::Approx(design::loop_margins(StateSpace{.A = kSpeedLoop.loop.A, .B = kSpeedLoop.loop.B, .C = kSpeedLoop.loop.C, .Ts = kSpeedLoop.loop.Ts}, kPosition).bandwidth).epsilon(1e-9));
        const auto in_float = design::cascade(kPosition.as<float>(), kSpeedLoop.as<float>(), design::Separation{.min_ratio = 1});
        CHECK(in_float.separation == doctest::Approx(outermost.separation).epsilon(1e-2));
        CHECK(design::cascade(kPosition, kSpeedLoop.as<float>(), design::Separation{.min_ratio = 1}).separation == doctest::Approx(outermost.separation).epsilon(1e-2));
    }

    TEST_CASE("it refuses an inner output that the measured state does not give, and a table whose state maps differ") {
        const StateSpace through{.A = Matrix{{-100.0}}, .B = Matrix{{100.0}}, .C = Matrix{{1.0}}, .D = Matrix{{0.1}}};
        const auto       outer = design::pid(design::Parallel{.Kp = 1.0}, kTs);
        const auto       cost = design::LQRCost{.Q = 1.0, .R = 1.0};
        CHECK(design::cascade(outer, design::state_feedback(through, kTs, cost, design::TrackedOutputs{})).status == DesignStatus::invalid_parameter);
        CHECK(design::cascade(outer, design::state_feedback(through, kTs, cost, design::TrackedOutputs{}, design::KalmanNoise{.Q = 1.0, .R = 1.0})).success); // it reads the output itself

        const auto table = [&](double slope) {
            return design::schedule({0.0, 1.0}, [&](double p) { return design::state_feedback(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0 + (slope * p)}}}, kTs, cost, design::TrackedOutputs{}); });
        };
        REQUIRE(table(0.5).success);
        CHECK(design::cascade(outer, table(0.0)).success);
        CHECK(design::cascade(outer, table(0.5)).status == DesignStatus::not_schedulable);
    }

    TEST_CASE("it takes the inner law, the driven references, and the ticks from the closed loop, and a scalar from the inner law") {
        static_assert(damp::is_same_v<decltype(kDrive), decltype(kDrivePlain)>);
        CHECK(kStateAxes.references == damp::array<size_t, 2>{1, 0});
        CHECK(kStateAxes.inner_ticks == 5);
        const auto single = kDrive.as<float>();
        CHECK(single.success);
        static_assert(damp::is_same_v<decltype(single.Ts), float>);
        CHECK(design::cascade(kSpeed.as<float>(), kCurrent.as<float>(), design::InnerTicks{5}).success); // both in float
    }
}

// ---------------------------------------------------------------------------------------------
// About an operating point: every argument and the command absolute, against the same design without
// one on the deviations, at a point far from 0.
// ---------------------------------------------------------------------------------------------

namespace {

constexpr double kFar = 4096.0;
constexpr double kFarU = 512.0;
constexpr double kFarI = 3072.0; // the outputs there, which no C gives
constexpr double kFarW = 7168.0;

constexpr auto kMotorCost = design::LQRCost{.Q = diag(1.0, 1e-3), .R = 0.1};
constexpr auto kCurrentHeld = design::IntegralAction{.integral_max = 0.02, .outputs = {0}};
constexpr auto kMotorNoise = design::KalmanNoise{.Q = diag(1.0, 1.0), .R = diag(1e-3, 1e-3)};
constexpr auto kFarPoint = design::OperatingPoint{.x = {kFar, 2.0 * kFar}, .u = {kFarU}, .y = {kFarI, kFarW}}; // a nonlinear plant's: y there is not C·x
constexpr auto kFarVolts = design::ActuatorLimits{.lower = kFarU - 0.75, .upper = kFarU + 0.75};

template<typename... Point>
constexpr auto state_drive(const design::ActuatorLimits<1, double>& volts, const Point&... point) {
    const auto inner = design::state_feedback(kMotorAxis, kTs, kMotorCost, kCurrentHeld, volts, point...);
    const auto loop = design::close_loop(kMotorAxis, inner, design::OuterOutputs{1}, design::InnerTicks{5});
    return design::cascade(design::pid(loop, design::LoopShape{.crossover = 20.0, .mode = PIDMode::PI}, design::AntiWindup{.tracking_time = 0.1}), loop);
}
template<typename... Point>
constexpr auto filter_drive(const design::ActuatorLimits<1, double>& volts, const Point&... point) {
    const auto inner = design::state_feedback(kMotorAxis, kTs, kMotorCost, kCurrentHeld, kMotorNoise, volts, point...);
    const auto loop = design::close_loop(kMotorAxis, inner, design::OuterOutputs{1}, design::InnerTicks{5});
    return design::cascade(design::pid(loop, design::LoopShape{.crossover = 20.0, .mode = PIDMode::PI}, design::AntiWindup{.tracking_time = 0.1}), loop);
}

constexpr auto kStateFar = state_drive(kFarVolts, kFarPoint);
constexpr auto kStateNear = state_drive(kVolts);
constexpr auto kFilterFar = filter_drive(kFarVolts, kFarPoint);
constexpr auto kFilterNear = filter_drive(kVolts);
static_assert(kStateFar && kStateNear && kFilterFar && kFilterNear);

/** @brief A value handed over at run time, as a sensor's or an operator's is. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/** @brief The worst difference of the cascade @p far about the point, whose inner law's measurement is @p at there, and @p near on the deviations, in ulps of the point; the voltage on its limit for part of it. */
template<typename T, typename Far, typename Near>
double ulps_apart(Far far, Near near, const ColVec<2>& at) {
    double worst = 0.0;
    int    clamped = 0;
    for (int k = 0; k < 600; ++k) {
        const T      dr = (k % 300 < 150) ? T{8} : T{-0.25};
        const T      di = static_cast<T>(k % 32) / T{64}; // exact at the point's resolution, in float too
        const T      dw = static_cast<T>(k % 16) / T{16};
        const T      i = handed_over(static_cast<T>(at(0)) + di);
        const T      w = handed_over(static_cast<T>(at(1)) + dw);
        const T      y = handed_over(static_cast<T>(kFarW) + dw);
        const T      r = handed_over(static_cast<T>(kFarW) + dr);
        const double about = static_cast<double>(far.step(r, y, ColVec<2, T>{i, w})) - kFarU;
        const double alone = static_cast<double>(near.step(dr, dw, ColVec<2, T>{di, dw}));
        clamped += (damp::abs(alone) >= 0.75) ? 1 : 0;
        worst = damp::max(worst, damp::abs(about - alone));
    }
    CHECK(clamped > 20);
    CHECK(clamped < 580);
    return worst / (2.0 * kFar * static_cast<double>(eps<T>()));
}

} // namespace

TEST_SUITE("Cascade") {
    TEST_CASE_TEMPLATE("about a far point it is the cascade on the deviations, to a few ulps of the point", T, float, double) {
        const ColVec state{kFar, 2.0 * kFar};
        const ColVec readings{kFarI, kFarW};
        CHECK(ulps_apart<T>(Law<kStateFar, T>{}, Law<kStateNear, T>{}, state) <= 16.0);
        CHECK(ulps_apart<T>(typename Law<kStateFar, T>::Dense{damp::as<T>(kStateFar)}, Law<kStateNear, T>{}, state) <= 16.0);
        CHECK(ulps_apart<T>(Law<kFilterFar, T>{}, Law<kFilterNear, T>{}, readings) <= 16.0);
        CHECK(ulps_apart<T>(typename Law<kFilterFar, T>::Tunable{}, Law<kFilterNear, T>{}, readings) <= 16.0);
    }

    TEST_CASE("it rests at the point's u, tracks about it, and moves with its laws' points") {
        Law<kStateFar, double>::Dense law{kStateFar};
        CHECK(law.last_command() == kFarU);
        CHECK(law.operating_point().u(0) == kFarU);
        const ColVec at{kFar, 2.0 * kFar};
        for (int k = 0; k < 20; ++k) {
            CHECK(law.step(kFarW, kFarW, at) == doctest::Approx(kFarU).epsilon(1e-9));
        }
        for (int k = 0; k < 10; ++k) {
            law.track(kFarU + 0.5, kFarW + 1.0, kFarW + 0.5, ColVec{kFar + 0.25, (2.0 * kFar) + 0.5});
        }
        CHECK(law.step(kFarW + 1.0, kFarW + 0.5, ColVec{kFar + 0.25, (2.0 * kFar) + 0.5}) == doctest::Approx(kFarU + 0.5).epsilon(1e-9));
        CHECK(law.outer().last_command() == doctest::Approx(kFarI + 0.25).epsilon(1e-9)); // the current's own value there, and its move

        // the inner law's point, then the outer's: the same cascade about it
        CHECK(law.inner().set_operating_point(design::OperatingPoint{.x = {8.0, 16.0}, .u = {1.0}, .y = {8.0, 16.0}}));
        CHECK(law.outer().set_operating_point(design::OperatingPoint{.x = {}, .u = {8.0}, .y = {16.0}}));
        CHECK(law.set_limits(design::ActuatorLimits{.lower = 0.0, .upper = 2.0}));
        law.reset();
        for (int k = 0; k < 10; ++k) {
            law.track(1.5, 17.0, 16.5, ColVec{8.25, 16.5});
        }
        CHECK(law.outer().last_command() == doctest::Approx(8.25).epsilon(1e-9));
        CHECK(law.step(17.0, 16.5, ColVec{8.25, 16.5}) == doctest::Approx(1.5).epsilon(1e-9));

        // two SISO laws about a point: at rest on its limit, the inner command stays there
        const design::OperatingPoint op{.x = {20.0}, .u = {20.0}, .y = {20.0}};
        const StateSpace             fast{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
        const StateSpace             slow{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        const auto                   inner = design::pid(fast, kTs, design::PolePlacement{.omega_n = 100.0}, op, design::ActuatorLimits{.lower = -40.0, .upper = 20.0});
        const auto                   outer = design::pid(slow, kTs, design::PolePlacement{.omega_n = 10.0}, op, design::AntiWindup{.tracking_time = 0.01});
        Cascade                      siso{design::cascade(outer, inner)};
        REQUIRE(siso.valid());
        for (int run = 0; run < 2; ++run) {
            CHECK(siso.last_command() == 20.0);
            for (int k = 0; k < 5; ++k) {
                CHECK(siso.step(20.0, 20.0, 20.0) == doctest::Approx(20.0));
            }
            siso.reset();
        }
        // designed about points that do not meet
        const design::OperatingPoint off{.x = {20.0}, .u = {21.0}, .y = {21.0}};
        CHECK(design::cascade(design::pid(slow, kTs, design::PolePlacement{.omega_n = 10.0}, off), inner).status == DesignStatus::invalid_parameter);
    }
}

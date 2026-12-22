// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file gantry_crane_controller.hpp
 * @brief Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target
 *
 *   gantry_crane_controller.hpp  — this file (the crane, the planned path, the LQR and the MPC over the cable's length)
 *   gantry_crane_sketch.cpp      — the firmware loop of the MPC: the target, the encoders, and the cable's angle in, the drive's speed out
 *   gantry_crane_sil.cpp         — host SIL: both beside an S-curve and an input shaper, in still air and in a gust
 *   gantry_crane_derivation.md   — the model, the path, and the bands the SIL checks
 */

#pragma once

#include "damp/control.hpp"
#include "damp/trajectory/trajectory_design.hpp"

namespace damp::examples_gantry_crane {

// The crane
inline constexpr double kGravity = 9.81;  // [m/s²]
inline constexpr double kDamping = 0.01;  // the swing's damping ratio
inline constexpr double kDriveLag = 0.1;  // [s], the trolley drive's speed loop
inline constexpr double kTrackEnd = 8.12; // [m], as far as the trolley should go
inline constexpr double kAngleMax = 0.08; // [rad], the most the cable should lean in still air
inline constexpr double kTs = 0.1;        // [s]
inline constexpr double kSpeedMax = 1.0;  // [m/s], the drive's speed
inline constexpr double kAccelMax = 0.5;  // [m/s²], and its ramp

inline constexpr design::ActuatorLimits     kSpeed{.lower = {-kSpeedMax}, .upper = {kSpeedMax}};
inline constexpr design::ActuatorRateLimits kRamp{.lower = {-kAccelMax}, .upper = {kAccelMax}};

/**
 * @brief The crane at a cable length [m]
 *
 * x = [the trolley's position and speed, the cable's angle from vertical and its rate], u = the speed
 * the drive is given, and y = [the trolley's position, the load's].
 */
[[nodiscard]] constexpr auto crane_at(double cable) {
    const double w = damp::sqrt(kGravity / cable);
    return StateSpace{
        .A = Matrix{
            {0.0, 1.0, 0.0, 0.0},
            {0.0, -1.0 / kDriveLag, 0.0, 0.0},
            {0.0, 0.0, 0.0, 1.0},
            {0.0, 1.0 / (kDriveLag * cable), -w * w, -2.0 * kDamping * w},
        },
        .B = Matrix{{0.0}, {1.0 / kDriveLag}, {0.0}, {-1.0 / (kDriveLag * cable)}},
        .C = Matrix{{1.0, 0.0, 0.0, 0.0}, {1.0, 0.0, cable, 0.0}},
    };
}

/** @brief The laws' reading, [the trolley's position, the load's], from the trolley's encoder [m], the cable's angle [rad], and the hoist's encoder [m]. */
[[nodiscard]] constexpr ColVec<2, float> crane_reading(float trolley, float angle, float cable) {
    return ColVec{trolley, trolley + (cable * damp::sin(angle))};
}

// ---- The laws ------------------------------------------------------------------------------

// Each design is a constant of its own, which keeps the sketch inside clang's default constexpr budget.
inline constexpr double kCables[] = {3.5, 5.0, 7.0}; // [m]

/// The design of @p at for a cable length of kCables
template<const auto& Short, const auto& Middle, const auto& Long>
[[nodiscard]] constexpr auto design_at(double cable) {
    return (cable <= kCables[0]) ? Short : ((cable <= kCables[1]) ? Middle : Long);
}

/// The filter both laws read the crane through: 1 mm on the trolley, and 1 cm on the load
template<size_t I>
inline constexpr auto kFilter = design::kalman(crane_at(kCables[I]), kTs, design::KalmanNoise{.Q = diag(1e-6, 1e-4, 1e-8, 1e-4), .R = diag(1e-6, 1e-4)});

/** @brief The LQR that holds the load on a planned path: a weight on the load's position, one on the trolley's, and one on the swing. */
[[nodiscard]] constexpr auto path_lqr(double cable, const Matrix<4, 2>& M) {
    const Matrix<4, 1> load{{1.0}, {0.0}, {cable}, {0.0}};
    return design::state_feedback(
        crane_at(cable), kTs, design::LQRCost{.Q = (load * load.transpose()) + diag(0.05, 0.0, 0.0, 0.5 * cable), .R = 1.0},
        kSpeed, kRamp, design::ObserverGain{.M = M}
    );
}

/**
 * @brief The MPC that brings the load to a target: 2.4 s ahead in 8 moves, inside the drive's limits, the track, and the cable's angle
 *
 * It plans at a fixed cable length. Hoisting makes a swing grow, so it plans to a fifth less than the angle allowed.
 */
[[nodiscard]] constexpr auto target_mpc(double cable, const Matrix<4, 2>& M) {
    constexpr double lean = 0.8 * kAngleMax;
    return design::mpc<24, 8>(
        crane_at(cable), kTs, design::MPCCost{.Qy = diag(0.0, 1.0), .Rdu = 0.05},
        design::HoldSteps{1, 1, 2, 2, 3, 4, 5, 6}, design::TrackedOutputs{{1}}, kSpeed, kRamp,
        design::StateLimits{.states = {0, 2}, .lower = {-0.3, -lean}, .upper = {kTrackEnd, lean}, .softness = {.lower = {0.01, 0.01}, .upper = {0.01, 0.01}}},
        design::ObserverGain{.M = M}
    );
}

template<size_t I>
inline constexpr auto kPathLqr = path_lqr(kCables[I], kFilter<I>.M);
template<size_t I>
inline constexpr auto kTargetMpc = target_mpc(kCables[I], kFilter<I>.M);

/// The LQR over the cable's length, its gains interpolated
inline constexpr auto kPathTable = design::schedule({kCables[0], kCables[1], kCables[2]}, design_at<kPathLqr<0>, kPathLqr<1>, kPathLqr<2>>);
/// The MPC over the cable's length, the nearest design's
inline constexpr auto kTargetTable = design::schedule({kCables[0], kCables[1], kCables[2]}, design_at<kTargetMpc<0>, kTargetMpc<1>, kTargetMpc<2>>, design::SwitchHysteresis{.margin = 0.1});

// ---- The planned path ----------------------------------------------------------------------

/** @brief Where the crane is on its planned path. */
template<typename T>
struct CranePoint {
    ColVec<4, T> x{};      ///< The state, in crane_at()'s order
    T            u{0};     ///< [m/s], the drive's speed
    T            cable{0}; ///< [m]
};

/**
 * @brief A move of the load that leaves no swing, while the hoist changes the cable's length
 *
 * The load's path is planned, and not the trolley's: it speeds up, cruises, and slows down, with its
 * position continuous up to the fourth derivative. The cable's angle, the trolley's motion, and the drive's speed
 * follow from the path's derivatives and the cable's length (gantry_crane_derivation.md).
 */
template<typename T = double>
struct LoadMove {
    design::PolyTrajectoryResult<9, T> rise{};    ///< To the cruise's speed
    design::PolyTrajectoryResult<9, T> fall{};    ///< And from it to rest
    design::PolyTrajectoryResult<7, T> hoist{};   ///< The cable's length
    T                                  cruise{0}; ///< [s], how long the cruise lasts

    /** @brief The load's position and its derivatives at @p t. */
    [[nodiscard]] constexpr trajectory::Jet<5, T> load(T t) const {
        const T into = t - rise.duration;
        if (into >= T{0} && into < cruise) {
            return {{rise.end_position + (rise.end_velocity * into), rise.end_velocity}};
        }
        return (into < T{0}) ? trajectory::eval_jet<5>(rise, t) : trajectory::eval_jet<5>(fall, into - cruise);
    }

    /** @brief The crane at @p t, with the drive's speed for a tick that holds it from then on. */
    [[nodiscard]] constexpr CranePoint<T> at(T t) const {
        constexpr T per_g = static_cast<T>(1.0 / kGravity);
        // The trolley is ahead of the load by L·z̈/g
        const auto trolley = [&](T s) {
            const auto z = load(s);
            const auto L = trajectory::eval_jet<3>(hoist, s);
            const T    v = z[1] + (((L[0] * z[3]) + (L[1] * z[2])) * per_g);
            const T    a = z[2] + (((L[0] * z[4]) + (T{2} * L[1] * z[3]) + (L[2] * z[2])) * per_g);
            return ColVec{v, a};
        };
        const auto z = load(t);
        const T    cable = trajectory::eval_jet<1>(hoist, t)[0];
        const auto held = trolley(t + static_cast<T>(0.5 * kTs)); // the middle of the period
        return {
            .x = ColVec{z[0] + (cable * z[2] * per_g), trolley(t)[0], -z[2] * per_g, -z[3] * per_g},
            .u = held[0] + (static_cast<T>(kDriveLag) * held[1]),
            .cable = cable,
        };
    }

    /** @brief Converts the move to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr LoadMove<U> as() const {
        return {.rise = damp::as<U>(rise), .fall = damp::as<U>(fall), .hoist = damp::as<U>(hoist), .cruise = static_cast<U>(cruise)};
    }
};

/** @brief Plans the load's move over @p distance [m] at a cruise speed [m/s] it takes @p ramp seconds to reach, the cable going from @p from to @p to [m]. */
[[nodiscard]] constexpr LoadMove<> plan_load_move(double distance, double speed, double ramp, double from, double to) {
    const double covered = 0.5 * speed * ramp; // by the rise, as by the fall
    const double cruise = (distance - (2.0 * covered)) / speed;
    return {
        .rise = design::trajectory(design::StartBoundary{0.0, 0.0, 0.0, 0.0, 0.0}, design::EndBoundary{covered, speed, 0.0, 0.0, 0.0}, design::Duration{ramp}),
        .fall = design::trajectory(design::StartBoundary{distance - covered, speed, 0.0, 0.0, 0.0}, design::EndBoundary{distance, 0.0, 0.0, 0.0, 0.0}, design::Duration{ramp}),
        .hoist = design::trajectory(design::StartBoundary{from, 0.0, 0.0, 0.0}, design::EndBoundary{to, 0.0, 0.0, 0.0}, design::Duration{cruise + ramp}),
        .cruise = cruise,
    };
}

/// 8 m across, a little below the drive's speed to leave the LQR some, while the cable goes from 7 m to 4 m
inline constexpr double     kDistance = 8.0; // [m]
inline constexpr LoadMove<> kMove = plan_load_move(kDistance, 0.9, 4.0, 7.0, 4.0);
static_assert(kMove.rise.success && kMove.fall.success && kMove.hoist.success && kMove.cruise > 0.0);

} // namespace damp::examples_gantry_crane

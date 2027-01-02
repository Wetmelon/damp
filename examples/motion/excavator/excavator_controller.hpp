// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file excavator_controller.hpp
 * @brief Mini excavator — its arm's pose from an IMU on each link, and its two sticks to the speeds of its cylinders, as the firmware deploys them
 *
 *   excavator_controller.hpp  — this file (the machine, its cylinders' geometry, the pose filter, the sticks, the tick)
 *   excavator_sketch.cpp      — the firmware loop: sticks, IMUs, and the swing's encoder in, four speeds out
 *   excavator_sil.cpp         — host SIL: a scripted dig and its 3D animation, or with --live the same machine driven from a browser
 *   excavator_derivation.md   — the geometry, what corrects the gyros, and how a cylinder comes to rest at its end
 *
 * No cylinder has a sensor. The filter's joints give the strokes, and the strokes slow each cylinder before its end.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/trajectory/jerk_limited_axis.hpp"

namespace damp::examples_excavator {

inline constexpr float kTs = 0.004F; // [s]

// What moves: the swing in rad, and the three links, which the cylinders move in m
enum : size_t { swing,
                boom,
                dipper,
                bucket };

template<typename T = float>
using Joints = damp::array<T, 4>; // an angle each [rad]
template<typename T = float>
using Strokes = ColVec<3, T>; // the boom's, the dipper's, and the bucket's cylinder, from pin to pin [m]
using Imus = damp::array<IMUSample<float>, 5>;

// ---- The machine, a 3.5 t mini excavator ---------------------------------------------------

/// Its links [m]. The swing turns without an end, and the arm works in the plane that the swing turns.
inline constexpr kinematics::DHChain<4> kChain{.joints = {{
                                                   {.a = 0.45, .alpha = damp::numbers::pi_v<double> / 2.0, .d = 0.95}, // the boom's foot, ahead of the swing's axis
                                                   {.a = 2.55, .lower = -0.76, .upper = 1.15},
                                                   {.a = 1.45, .lower = -2.45, .upper = -0.45},
                                                   {.a = 0.82, .lower = -2.25, .upper = 0.45}, // to the bucket's teeth
                                               }}};

/** @brief A point of the arm's plane [m]: x along a link, and y to its outer side. */
template<typename T = double>
using Pin = ColVec<2, T>;

// The cylinders' pins, each from the joint that its cylinder turns
inline constexpr Pin<> kBoomBase{0.22, -0.30};   // on the house, from the boom's foot
inline constexpr Pin<> kBoomRod{1.12, 0.24};     // on the boom, from its foot
inline constexpr Pin<> kDipperBase{-1.10, 0.66}; // on the boom, from the dipper's pin
inline constexpr Pin<> kDipperRod{-0.30, 0.24};  // on the dipper, from its pin: behind it

// The bucket's cylinder pushes a rocker on the dipper, and a link from the rocker's end turns the bucket: a four-bar
inline constexpr Pin<>  kBucketBase{-1.17, 0.25}; // on the dipper, from the bucket's pin
inline constexpr Pin<>  kRocker{-0.21, 0.0};      // on the dipper, from the bucket's pin
inline constexpr Pin<>  kEar{-0.02, 0.205};       // on the bucket, from its pin
inline constexpr double kRockerLength = 0.42;
inline constexpr double kLinkLength = 0.355;

// ---- From strokes to joints, and back ------------------------------------------------------

template<typename T>
[[nodiscard]] constexpr T bearing(const Pin<T>& p) { return damp::atan2(p[1], p[0]); }

/** @brief A pin of a link, about the joint that turns the link by @p angle. */
template<typename T>
[[nodiscard]] constexpr Pin<T> turned(const Pin<T>& p, T angle) {
    const auto [s, c] = damp::sincos(angle);
    return {(c * p[0]) - (s * p[1]), (s * p[0]) + (c * p[1])};
}

/** @brief The corner of a triangle between its sides @p a and @p b, from the side @p c across it. */
template<typename T>
[[nodiscard]] constexpr T corner(T a, T b, T c) { return damp::acos(damp::clamp(((a * a) + (b * b) - (c * c)) / (T{2} * a * b), T{-1}, T{1})); }

/** @brief The end of the rocker, from the bucket's pin in the dipper's axes, with the bucket at @p q. */
template<typename T>
[[nodiscard]] constexpr Pin<T> rocker_end(T q) {
    constexpr T  rocker = static_cast<T>(kRockerLength);
    const auto   foot = damp::as<T>(kRocker);
    const Pin<T> across = turned(damp::as<T>(kEar), q) - foot;
    return foot + turned(Pin<T>{rocker, T{0}}, bearing(across) + corner(rocker, across.norm(), static_cast<T>(kLinkLength)));
}

/** @brief The cylinders' strokes with the joints at @p q. */
template<typename T>
[[nodiscard]] constexpr Strokes<T> strokes_at(const Joints<T>& q) {
    return {
        (turned(damp::as<T>(kBoomRod), q[boom]) - damp::as<T>(kBoomBase)).norm(),
        (turned(damp::as<T>(kDipperRod), q[dipper]) - damp::as<T>(kDipperBase)).norm(),
        (rocker_end(q[bucket]) - damp::as<T>(kBucketBase)).norm(),
    };
}

/** @brief The joints with the swing at @p angle and the cylinders at @p strokes: a triangle for the boom, one for the dipper, and two for the bucket. */
template<typename T>
[[nodiscard]] constexpr Joints<T> joints_at(T angle, const Strokes<T>& strokes) {
    const auto   at_joint = [](const Pin<>& base, const Pin<>& rod, T stroke) { return corner(static_cast<T>(base.norm()), static_cast<T>(rod.norm()), stroke); };
    const auto   to = [](const Pin<>& p) { return static_cast<T>(bearing(p)); };
    constexpr T  rocker = static_cast<T>(kRockerLength);
    const auto   foot = damp::as<T>(kRocker);
    const Pin<T> back = damp::as<T>(kBucketBase) - foot;
    const Pin<T> end = foot + turned(Pin<T>{rocker, T{0}}, bearing(back) - corner(back.norm(), rocker, strokes[2]));
    return {
        angle,
        damp::wrap_pi(to(kBoomBase) + at_joint(kBoomBase, kBoomRod, strokes[0]) - to(kBoomRod)),
        damp::wrap_pi(to(kDipperBase) - at_joint(kDipperBase, kDipperRod, strokes[1]) - to(kDipperRod)),
        damp::wrap_pi(bearing(end) - corner(end.norm(), static_cast<T>(kEar.norm()), static_cast<T>(kLinkLength)) - to(kEar)),
    };
}

/// The strokes' ends, which are the joints' [m]: the boom's cylinder extends to raise it, and the other two to bring the bucket in
template<typename T = float>
inline constexpr Bounds<3, T> kEnds{
    .lower = damp::as<T>(strokes_at(Joints<double>{0.0, kChain.joints[boom].lower, kChain.joints[dipper].upper, kChain.joints[bucket].upper})),
    .upper = damp::as<T>(strokes_at(Joints<double>{0.0, kChain.joints[boom].upper, kChain.joints[dipper].lower, kChain.joints[bucket].lower}))
};

// ---- The pose filter -----------------------------------------------------------------------

/// The arm may start anywhere. Its walk is for what the gyros' biases turn a joint by, a few mrad/s.
inline constexpr auto kPose = design::serial_arm_pose(kChain, design::ArmPoseNoise{.angle_walk = 0.01, .initial_angle_std = 0.5, .angle_std = 0.001});
static_assert(kPose.success);

/// An accelerometer as a level [rad²], with the noise of the rates that its motion is taken from. A joint follows it in under a second.
inline constexpr float kLevelVariance = 0.1F * 0.1F;
inline constexpr float kGravity = 9.81F; // [m/s²]

// ---- The sticks ----------------------------------------------------------------------------

/** @brief The operator's two sticks, each in [-1, 1] with right and forward positive. */
struct Sticks {
    float left_x{0.0F};
    float left_y{0.0F};
    float right_x{0.0F};
    float right_y{0.0F};
};

/** @brief Which stick's forward and back move the boom: the right one in the ISO pattern, and the left one in the SAE pattern. The other moves the dipper. */
enum class StickPattern { iso,
                          sae };

using Speeds = damp::array<float, 4>; // the swing's [rad/s], and each cylinder's [m/s], positive as it extends

/// The speeds follow the sticks at 15 rad/s
inline constexpr trajectory::AxisGains<float> kFollow{.bandwidth = 15.0F, .min_deceleration = 0.1F};

constexpr trajectory::JerkLimitedAxis<float> swing_axis() { return {kTs, kFollow, design::VelocityLimit{0.9F}, design::AccelerationLimit{1.0F}, design::JerkLimit{6.0F}}; }
constexpr trajectory::JerkLimitedAxis<float> cylinder_axis(float fastest) { return {kTs, kFollow, design::VelocityLimit{fastest}, design::AccelerationLimit{0.8F}, design::JerkLimit{8.0F}}; }

/// A cylinder goes no faster than this times the stroke it has left [1/s], so it comes to rest at its end. It does not run past it where this is a quarter
/// of 1/T or less, with T the lag from a speed asked for to the cylinder's: kFollow's 1/15 s, and the 0.05 s of the valves.
inline constexpr float kCushion = 2.0F;

/** @brief A stick's reading as a share of full speed: a dead zone at the center, then a soft curve. One that is not finite is centered. */
[[nodiscard]] constexpr float shape_stick(float reading) {
    const float held = damp::isfinite(reading) ? damp::clamp(reading, -1.0F, 1.0F) : 0.0F;
    return expo(scaled_deadband(held, 0.08F), 0.4F);
}

// ---- The tick ------------------------------------------------------------------------------

/** @brief The machine's firmware: the arm's pose, and the speeds that the sticks ask for. */
class Excavator {
public:
    /**
     * @brief Runs one tick.
     *
     * @param sticks  What the operator asks for
     * @param pattern Which stick moves the boom
     * @param imus    One sample from the undercarriage, the house, and each link, in the axes of the chain's frames
     * @param encoder The swing's angle [rad]
     * @return The speeds for the valves to give
     */
    constexpr Speeds step(const Sticks& sticks, StickPattern pattern, const Imus& imus, float encoder) {
        estimate(imus, encoder);
        return drive(sticks, pattern);
    }

    /** @brief Returns the pose filter. */
    [[nodiscard]] constexpr const auto& pose() const { return pose_; }
    /** @brief Returns the axes that the speeds go through: the swing's, and each cylinder's. */
    [[nodiscard]] constexpr const auto& axes() const { return axes_; }

private:
    /** @brief The gyros turn the joints, and the accelerometers, as levels, keep them from drifting. */
    constexpr void estimate(const Imus& imus, float encoder) {
        pose_.predict(imus, kTs);
        pose_.update_joint(swing, encoder);

        // What the accelerometers should read, on an arm at the estimate that moves as the gyros say
        const Joints<> q = pose_.state();
        const Joints<> rates = pose_.joint_rates();
        Joints<>       last{};
        Joints<>       before{};
        for (size_t j = 0; j < 4; ++j) {
            last[j] = q[j] - (kTs * rates[j]);
            before[j] = last[j] - (kTs * rates_[j]);
        }
        rates_ = rates;
        const auto expected = kinematics::synthetic_arm_imus(pose_.arm(), before, last, q, kTs);

        // Where one reads an angle away from that in the arm's plane, its link is off by that angle. The sine of it does:
        // an atan2 would make a steady error of the gyros' noise, which the differences above magnify.
        const auto off = [&](size_t link) {
            const auto& a = imus[link].accel;
            const auto& e = expected[link].accel;
            return ((a[0] * e[1]) - (a[1] * e[0])) / (kGravity * kGravity);
        };
        float below = off(1); // the house: a slope that the machine stands on leans every link alike, and drops out
        for (size_t j = boom; j <= bucket; ++j) {
            const float link = off(j + 1);
            pose_.update_joint(j, q[j] + link - below, kLevelVariance);
            below = link;
        }
    }

    [[nodiscard]] constexpr Speeds drive(const Sticks& sticks, StickPattern pattern) {
        // A stick pulled back or to the left extends its cylinder: the boom goes up, the dipper comes in, and the bucket curls
        const bool    iso = pattern == StickPattern::iso;
        const Speeds  asked{-sticks.left_x, iso ? -sticks.right_y : -sticks.left_y, iso ? -sticks.left_y : -sticks.right_y, -sticks.right_x};
        const Strokes strokes = strokes_at(pose_.state());
        Speeds        out{};
        for (size_t j = 0; j < 4; ++j) {
            float target = axes_[j].velocity_limit().max * shape_stick(asked[j]);
            if (j != swing) {
                const size_t i = j - boom;
                const float  to_extend = damp::max(kEnds<>.upper[i] - strokes[i], 0.0F);
                const float  to_retract = damp::max(strokes[i] - kEnds<>.lower[i], 0.0F);
                target = damp::clamp(target, -kCushion * to_retract, kCushion * to_extend);
            }
            out[j] = axes_[j].step(target);
        }
        return out;
    }

    kinematics::SerialArmPoseFilter<4, float>          pose_{kPose.as<float>()};
    Joints<>                                           rates_{}; // of the tick before
    damp::array<trajectory::JerkLimitedAxis<float>, 4> axes_{swing_axis(), cylinder_axis(0.16F), cylinder_axis(0.22F), cylinder_axis(0.26F)};
};

} // namespace damp::examples_excavator

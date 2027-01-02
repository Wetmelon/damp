// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file six_axis_arm_controller.hpp
 * @brief Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them
 *
 *   six_axis_arm_controller.hpp  — this file (the arm, its dynamics, the seam, the four moves, the law, the arm's tick)
 *   six_axis_arm_sketch.cpp      — the firmware loop: six encoders in, six torques out
 *   six_axis_arm_sil.cpp         — host SIL: the torch on its seam with a payload the model does not know, and its 3D animation
 *   six_axis_arm_derivation.md   — the seam, the dynamics, and what each move and the law are for
 *
 * The moves and the law are designed at start-up: the arm's inverse kinematics iterates, and the law has 18 states.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/trajectory/cartesian_move.hpp"
#include "damp/trajectory/topp.hpp"
#include "damp/trajectory/trajectory_design.hpp"

namespace damp::examples_six_axis_arm {

inline constexpr double kTs = 1e-3; // [s]

template<typename T = double>
using Joints = damp::array<T, 6>;
using Plan = Joints<TrajectoryState<float>>; // what the joints should do at a tick

// ---- The arm -------------------------------------------------------------------------------

/// Its links [m]. The tool is the welding torch, to the end of its wire.
inline constexpr auto kLinks = design::arm_spherical_wrist(kinematics::SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.6, .forearm = 0.55, .tool = 0.2});

template<typename T = double>
inline constexpr kinematics::SerialArm kArm{kLinks.as<T>()};

/** @brief A link's mass and where it is, and the motor that turns it. */
struct Link {
    double       mass{0};    ///< [kg]
    Vec3<double> center{};   ///< [m], in the frame of the joint after it
    double       inertia{0}; ///< [kg·m²] about its center, the same about every axis
    double       rotor{0};   ///< [kg·m²], the motor's rotor through its gear
};
using Links = damp::array<Link, 6>;

inline constexpr Links kModel{{
    {.mass = 8.0, .center = {0.0, -0.1, 0.0}, .inertia = 0.05, .rotor = 2.0},
    {.mass = 10.0, .center = {-0.3, 0.0, 0.0}, .inertia = 0.25, .rotor = 2.0},
    {.mass = 4.0, .center = {0.0, 0.0, 0.05}, .inertia = 0.02, .rotor = 1.0},
    {.mass = 4.0, .center = {0.0, 0.25, 0.0}, .inertia = 0.05, .rotor = 0.2},
    {.mass = 1.2, .center = {0.0, 0.0, 0.03}, .inertia = 0.003, .rotor = 0.2},
    {.mass = 1.5, .center = {0.0, 0.0, -0.1}, .inertia = 0.004, .rotor = 0.1},
}};

/// A 20-bit encoder's count [rad]
inline constexpr double kCount = 2.0 * damp::numbers::pi_v<double> / static_cast<double>(1U << 20U);

/**
 * @brief The torques a motion needs, by Newton and Euler: the links' accelerations from the base out, then their moments about each joint
 *
 * @param links   The masses
 * @param q       The joints' angles [rad]
 * @param dq      Their rates [rad/s]
 * @param ddq     Their accelerations [rad/s²]
 * @param gravity [m/s²]
 */
template<typename T>
[[nodiscard]] constexpr Joints<T> torques(const Links& links, const Joints<T>& q, const Joints<T>& dq, const Joints<T>& ddq, T gravity) {
    const auto      frame = kArm<T>.frames(q);
    Joints<Vec3<T>> axis{};
    Joints<Vec3<T>> center{};
    Joints<Vec3<T>> force{};                   // that moves each link
    Joints<Vec3<T>> couple{};                  // and that turns it
    Vec3<T>         turn{};                    // the link's angular velocity
    Vec3<T>         spin{};                    // its angular acceleration
    Vec3<T>         rise{T{0}, T{0}, gravity}; // its origin's acceleration: gravity is a base that accelerates upward
    for (size_t i = 0; i < 6; ++i) {
        axis[i] = frame[i].orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});
        spin = spin + (axis[i] * ddq[i]) + turn.cross(axis[i] * dq[i]);
        turn = turn + (axis[i] * dq[i]);
        const auto of_point = [&](const Vec3<T>& p) { // on the link
            const Vec3<T> arm = p - frame[i].translation;
            return rise + spin.cross(arm) + turn.cross(turn.cross(arm));
        };
        center[i] = frame[i + 1].transform_point(damp::as<T>(links[i].center));
        force[i] = of_point(center[i]) * static_cast<T>(links[i].mass);
        couple[i] = spin * static_cast<T>(links[i].inertia);
        rise = of_point(frame[i + 1].translation);
    }
    Joints<T> out{};
    for (size_t j = 0; j < 6; ++j) {
        Vec3<T> moment{};
        for (size_t i = j; i < 6; ++i) {
            const Vec3<T> arm = center[i] - frame[j].translation;
            moment = moment + arm.cross(force[i]) + couple[i];
        }
        out[j] = moment.dot(axis[j]) + (static_cast<T>(links[j].rotor) * ddq[j]);
    }
    return out;
}

/** @brief The arm's inertia at @p q, as its motors feel it [kg·m²]: each joint's acceleration takes a torque on the others too. */
[[nodiscard]] constexpr Matrix<6, 6> inertia(const Links& links, const Joints<>& q) {
    Matrix<6, 6> M{};
    for (size_t j = 0; j < 6; ++j) {
        Joints<> one{};
        one[j] = 1.0;
        const Joints<> column = torques(links, q, {}, one, 0.0);
        for (size_t i = 0; i < 6; ++i) {
            M(i, j) = column[i];
        }
    }
    return M;
}

// ---- The seam ------------------------------------------------------------------------------

inline constexpr double       kPipe = 0.12;          // [m], the radius of the standing pipe
inline constexpr double       kBranch = 0.08;        // [m], and of its branch, which points at the arm
inline constexpr Vec3<double> kAxes{0.8, 0.0, 0.35}; // [m], where the two pipes' axes cross
inline constexpr double       kLean = 0.4;           // [rad], the torch's, off the standing pipe and out of the corner

/// Once round the branch [m]
inline constexpr double kSeam = 2.0 * damp::numbers::pi_v<double> * kBranch;

/** @brief The torch on the seam, at a distance @p s round the branch from its top [m]: the end of its wire in the corner, and the torch leaning out of it. */
[[nodiscard]] constexpr Pose<double> torch(double s) {
    const auto [sine, cosine] = damp::sincos(s / kBranch);
    const double       y = kBranch * sine;
    const double       depth = damp::sqrt((kPipe * kPipe) - (y * y));
    const Vec3<double> off_branch{0.0, sine, cosine};
    const Vec3<double> off_pipe{-depth / kPipe, y / kPipe, 0.0};
    const Vec3<double> out = (off_branch * damp::sin(kLean)) + (off_pipe * damp::cos(kLean));
    // The torch lies along this line and points back down it. It gets there from level by the shortest turn, so a lap does not wind up the wrist.
    const Vec3<double>       back = out / out.norm();
    const double             half = damp::sqrt(0.5 * (1.0 - back[0]));
    const double             level = damp::sqrt(0.5);
    const Quaternion<double> turn{half, 0.0, 0.5 * back[2] / half, -0.5 * back[1] / half};
    return {.orientation = turn * Quaternion<double>{0.0, level, 0.0, level}, .translation = Translation3<double>(kAxes + Vec3<double>{-depth, y, kBranch * cosine})};
}

// ---- The moves -----------------------------------------------------------------------------

inline constexpr Joints<> kHome{-0.9, 3.1, -0.9, 0.0, 1.0, 0.0};  // [rad], beside the pipes, where the way to the seam is clear
inline constexpr Joints<> kAtSeam{0.0, 2.6, -0.3, 0.0, 1.2, 0.0}; // amid the seam's own, where its inverse kinematics starts

inline constexpr double kWeldSpeed = 0.04; // [m/s], of the torch round the branch

/** @brief The joints that hold the torch somewhere. */
[[nodiscard]] constexpr auto joints_at(const Pose<double>& p) { return kArm<>.inverse(p, kAtSeam); }
static_assert(joints_at(torch(0.0)), "the arm reaches the seam");

/// What a move may ask of each joint
inline constexpr design::JointLimits kJoints{.velocity = {2.5, 2.5, 3.0, 5.0, 5.0, 6.0}, .acceleration = {12.0, 12.0, 15.0, 40.0, 40.0, 60.0}};

/** @brief A value of each joint, as a vector. */
[[nodiscard]] constexpr ColVec<6> each(const auto& of) {
    ColVec<6> out{};
    for (size_t j = 0; j < 6; ++j) {
        out[j] = of(j);
    }
    return out;
}

/** @brief From one set of angles to another: the joints start and arrive together, wherever that takes the torch. */
[[nodiscard]] constexpr auto plan_joint_move(const Joints<>& from, const Joints<>& to) {
    return design::trajectory(
        design::StartBoundary{ColVec<6>{from}}, design::EndBoundary{ColVec<6>{to}}, design::VelocityLimit{each([](size_t j) { return kJoints.velocity[j]; })},
        design::AccelerationLimit{each([](size_t j) { return kJoints.acceleration[j]; })}, design::JerkLimit{ColVec{100.0, 100.0, 150.0, 400.0, 400.0, 600.0}}
    );
}

/** @brief Round the seam at the weld's speed, which the joints may slow. */
[[nodiscard]] constexpr auto plan_weld() {
    return design::cartesian_move<128>(
        torch, joints_at, kSeam, design::VelocityLimit{kWeldSpeed}, design::AccelerationLimit{0.2}, design::JerkLimit{4.0}, kJoints
    );
}

/** @brief Round it again in the least time that the joints allow, to scan the weld. */
[[nodiscard]] constexpr auto plan_scan() { return design::topp<128>(torch, joints_at, kSeam, kJoints); }

// ---- The law -------------------------------------------------------------------------------

inline constexpr Joints<> kTorqueMax{350.0, 350.0, 180.0, 40.0, 40.0, 20.0}; // [N·m], each motor's, through its gear

/**
 * @brief One LQG for the six joints, on how far each is off its plan
 *
 * Its model is the arm's inertia in the middle of the seam, with what each joint's torque does to the others. The filter also
 * estimates the torque that the arm's own model gets wrong at each joint, such as friction and a heavier torch. The law may add
 * 30 % of what each motor has, and the moves are planned to need less than the rest.
 */
[[nodiscard]] constexpr auto arm_law() {
    const StateSpace plant{
        .A = vcat(hcat(Matrix<6, 6>{}, Matrix<6, 6>::identity()), Matrix<6, 12>{}),
        .B = vcat(Matrix<6, 6>{}, *mat::solve(inertia(kModel, kAtSeam), Matrix<6, 6>::identity())),
        .C = hcat(Matrix<6, 6>::identity(), Matrix<6, 6>{}),
    };
    constexpr double r = kCount * kCount / 12.0;
    return design::state_feedback(
        plant, kTs, design::BrysonWeights{.y_max = {1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3}, .u_max = {105.0, 105.0, 54.0, 12.0, 12.0, 6.0}},
        design::KalmanNoise{.Q = diag(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0), .R = diag(r, r, r, r, r, r)},
        design::InputDisturbance{.walk = diag(1e4, 1e4, 2.5e3, 100.0, 100.0, 25.0)},
        design::ActuatorLimits{.lower = {-105.0, -105.0, -54.0, -12.0, -12.0, -6.0}, .upper = {105.0, 105.0, 54.0, 12.0, 12.0, 6.0}}
    );
}

// ---- The arm's tick ------------------------------------------------------------------------

/** @brief The moves of the job, in their order. */
enum class Stage : uint8_t {
    approach, ///< From home to the seam
    weld,     ///< Round it
    scan,     ///< And again
    retreat,  ///< Home
};

/** @brief The job, one move after the other, and the law that keeps the arm on it. */
struct Welder {
    using JointMove = runtime_t<decltype(plan_joint_move(kHome, kHome)), float>;

    JointMove                               approach{};
    runtime_t<decltype(plan_weld()), float> weld{};
    runtime_t<decltype(plan_scan()), float> scan{};
    JointMove                               retreat{};
    runtime_t<decltype(arm_law()), float>   law{};

    /** @brief Plans the moves and designs the law, once at start-up. False when one of them failed: then the arm must stay on its brakes. */
    [[nodiscard]] constexpr bool begin() {
        const auto start = joints_at(torch(0.0)); // and the lap's end
        law = damp::as<float>(arm_law());
        return start && law.valid() && approach.set_profile(damp::as<float>(plan_joint_move(kHome, start.values)))
            && weld.set_profile(damp::as<float>(plan_weld())) && scan.set_profile(damp::as<float>(plan_scan()))
            && retreat.set_profile(damp::as<float>(plan_joint_move(start.values, kHome)));
    }

    /** @brief Which move plays. */
    [[nodiscard]] constexpr Stage stage() const {
        if (!approach.done()) {
            return Stage::approach;
        }
        if (!weld.done()) {
            return Stage::weld;
        }
        return scan.done() ? Stage::retreat : Stage::scan;
    }

    /** @brief Whether the arm is home again. */
    [[nodiscard]] constexpr bool done() const { return retreat.done(); }

    /** @brief Moves the plan on by a tick, and returns where each joint should be then. */
    constexpr Plan next() {
        constexpr float dt = static_cast<float>(kTs);
        switch (stage()) {
            case Stage::approach: return approach.step(dt);
            case Stage::weld: return weld.step(dt);
            case Stage::scan: return scan.step(dt);
            case Stage::retreat: break;
        }
        return retreat.step(dt);
    }

    /** @brief One tick: the torques [N·m] that keep the arm on @p to, from its encoders [rad]. The model's for the motion, and the law's for what the model gets wrong. */
    constexpr ColVec<6, float> step(const Plan& to, const ColVec<6, float>& encoders) {
        Joints<float>    q{};
        Joints<float>    dq{};
        Joints<float>    ddq{};
        ColVec<6, float> off{};
        for (size_t j = 0; j < 6; ++j) {
            q[j] = to[j].position;
            dq[j] = to[j].velocity;
            ddq[j] = to[j].acceleration;
            off[j] = encoders[j] - q[j];
        }
        return ColVec<6, float>{torques(kModel, q, dq, ddq, 9.81F)} + law.step(ColVec<6, float>{}, off);
    }
};

} // namespace damp::examples_six_axis_arm

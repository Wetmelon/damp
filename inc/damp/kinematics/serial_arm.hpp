// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file serial_arm.hpp
 * @brief Solves the kinematics of a serial arm of any number of joints: `design::serial_arm`, `SerialArm`.
 *
 * An arm is a DHChain, a table of standard Denavit–Hartenberg parameters with a row per joint, each revolute or
 * prismatic. design::serial_arm takes your table, design::arm_spherical_wrist builds a six-axis arm's from its link
 * lengths, and design::scara_arm (scara.hpp) a SCARA's. SerialArm then gives the tool's pose, the Jacobian, and a
 * numerical inverse.
 *
 * The transform of joint i is Rot_z(θ)·Trans_z(d)·Trans_x(a)·Rot_x(α), with θ = q + theta_offset on a revolute joint,
 * and q added to d on a prismatic one.
 *
 * An arm of fewer than six joints cannot hold a whole pose: TaskAxes picks the coordinates its inverse controls. An arm
 * of more than six, such as one on a rail, has a choice of solutions: a Posture says which one it takes. The limits on speed
 * and acceleration are the trajectories', not the arm's.
 *
 * The free functions recover joint angles from the links' orientations. To estimate them from IMUs, use
 * serial_arm_pose.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/detail/shared.hpp"
#include "damp/kinematics/detail/spare_joints.hpp"
#include "damp/kinematics/pose.hpp"     // Pose, Translation3, Vec3, Quaternion
#include "damp/kinematics/posture.hpp"  // IWYU pragma: export (what inverse and follow take for an arm with spare joints)
#include "damp/kinematics/solution.hpp" // IWYU pragma: export (what inverse returns)
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp" // mat::qr
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp" // mat::solve
#include "damp/toolbox/bounds.hpp"

namespace damp::kinematics {

/** @brief Selects whether a joint turns or slides. */
enum class JointType : uint8_t {
    revolute,  ///< Turns about the joint's z axis: q adds to θ
    prismatic, ///< Slides along the joint's z axis: q adds to d
};

/**
 * @brief Describes one joint by its standard (distal) DH parameters and limits.
 *
 * Revolute by default; set @ref type to @ref JointType::prismatic for a sliding
 * joint (then the joint variable extends `d` instead of `θ`, and `[lower, upper]`
 * are stroke limits rather than angle limits). Mixing the two builds, e.g., a
 * SCARA (RRPR) — see kinematics/scara.hpp. A joint with `lower == upper` is locked there.
 *
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct DHJoint {
    T         a{T{0}};                        ///< Link length a, along x
    T         alpha{T{0}};                    ///< Link twist α, about x [rad]
    T         d{T{0}};                        ///< Link offset d, along z
    T         theta_offset{T{0}};             ///< Added to the angle of a revolute joint [rad]
    T         lower{-damp::numbers::pi_v<T>}; ///< Lower limit, an angle [rad] or a stroke
    T         upper{damp::numbers::pi_v<T>};  ///< Upper limit, an angle [rad] or a stroke
    JointType type{JointType::revolute};      ///< Whether it turns or slides

    /** @brief Returns true when all parameters are finite and upper ≥ lower. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::isfinite(a) && damp::isfinite(alpha) && damp::isfinite(d)
            && damp::isfinite(theta_offset) && damp::isfinite(lower) && damp::isfinite(upper)
            && (upper >= lower);
    }

    /**
     * @brief Returns true for a revolute joint whose range is exactly one turn (the default), which turns on through ±π.
     */
    [[nodiscard]] constexpr bool continuous() const {
        const T turn = T{2} * damp::numbers::pi_v<T>;
        return type == JointType::revolute && damp::abs((upper - lower) - turn) <= T{4} * eps<T>() * turn;
    }

    /** @brief Returns q in the joint's range: wrapped into it where the joint is continuous(), clamped to it otherwise. */
    [[nodiscard]] constexpr T hold(T q) const {
        if (!continuous()) {
            return damp::clamp(q, lower, upper);
        }
        return ((q < lower) || (q > upper)) ? damp::wrap(q, lower, lower + (T{2} * damp::numbers::pi_v<T>)) : q;
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr DHJoint<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters.
 * @tparam N Number of joints (N ≥ 1), each revolute or prismatic
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct DHChain {
    static_assert(N >= 1, "DHChain needs at least one joint");
    damp::array<DHJoint<T>, N> joints{}; ///< The joints, base first

    /** @brief Returns true when every joint in the chain is valid. */
    [[nodiscard]] constexpr bool valid() const {
        for (size_t i = 0; i < N; ++i) {
            if (!joints[i].valid()) {
                return false;
            }
        }
        return true;
    }

    /** @brief Returns the chain's length scale, Σ |aᵢ| + |dᵢ|, plus the largest stroke of each prismatic joint. */
    [[nodiscard]] constexpr T reach() const {
        T r{};
        for (const auto& j : joints) {
            r += damp::abs(j.a) + damp::abs(j.d);
            if (j.type == JointType::prismatic) {
                r += damp::max(damp::abs(j.lower), damp::abs(j.upper));
            }
        }
        return r;
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr DHChain<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Mounts an arm on the end of another chain, such as a second robot on the first one's flange.
 *
 * The result is one arm of all their joints, those of @p on first, with its base and its tool those of the two ends.
 *
 * @param on  The chain that carries the arm. The arm's base frame is its last frame
 * @param arm The arm that it carries
 * @return The chain of both, for design::serial_arm.
 */
template<size_t N, size_t M, typename T>
[[nodiscard]] constexpr DHChain<N + M, T> mount(const DHChain<N, T>& on, const DHChain<M, T>& arm) {
    DHChain<N + M, T> out{};
    for (size_t i = 0; i < N; ++i) {
        out.joints[i] = on.joints[i];
    }
    for (size_t i = 0; i < M; ++i) {
        out.joints[N + i] = arm.joints[i];
    }
    return out;
}

/**
 * @brief Mounts an arm on one more joint: a rail that carries it, or a turntable.
 *
 * A joint slides or turns along the z axis of the frame before it, so an arm on a rail has a base frame whose z axis is along the
 * rail, and targets are given in that frame. An `alpha` of −π/2 then stands the arm up on the frame's y axis:
 *
 * @code
 * // A six-axis arm on a 4 m rail: seven joints
 * constexpr kinematics::DHJoint kRail{.alpha = -damp::numbers::pi_v<double> / 2, .lower = -2.0, .upper = 2.0, .type = kinematics::JointType::prismatic};
 * constexpr kinematics::SerialArm arm{design::serial_arm(kinematics::mount(kRail, kSixAxis.chain))};
 * @endcode
 *
 * @param on  The joint that carries the arm
 * @param arm The arm that it carries
 * @return The chain of both, for design::serial_arm.
 */
template<size_t M, typename T>
[[nodiscard]] constexpr DHChain<M + 1, T> mount(const DHJoint<T>& on, const DHChain<M, T>& arm) {
    DHChain<1, T> carrier{};
    carrier.joints[0] = on;
    return mount(carrier, arm);
}

/**
 * @brief Describes the links of a 6R elbow arm with a spherical wrist, for design::arm_spherical_wrist.
 * @tparam T Scalar type
 */
template<typename T = double>
struct SphericalWristGeometry {
    T base_height{};                       ///< Height of the shoulder above the base (d₁)
    T upper_arm{};                         ///< Shoulder to elbow (a₂), > 0
    T forearm{};                           ///< Elbow to wrist (d₄), > 0
    T tool{};                              ///< Wrist to tool flange along the approach axis (d₆)
    T joint_limit{damp::numbers::pi_v<T>}; ///< Every joint's limit, ± [rad]
};

/**
 * @brief Selects which of the target pose's six coordinates an inverse controls: the position, and the rotation about each axis.
 *
 * All six by default. An arm with fewer joints takes the ones it can hold: position() for three,
 * position_yaw() for a SCARA.
 */
struct TaskAxes {
    bool x{true};  ///< Position along x
    bool y{true};  ///< Position along y
    bool z{true};  ///< Position along z
    bool rx{true}; ///< Rotation about x
    bool ry{true}; ///< Rotation about y
    bool rz{true}; ///< Rotation about z (yaw)

    /** @brief Returns all six coordinates. */
    [[nodiscard]] static constexpr TaskAxes all() { return {}; }
    /** @brief Returns the position alone. */
    [[nodiscard]] static constexpr TaskAxes position() { return {.rx = false, .ry = false, .rz = false}; }
    /** @brief Returns the position and the yaw about z. */
    [[nodiscard]] static constexpr TaskAxes position_yaw() { return {.rx = false, .ry = false}; }
};

/**
 * @brief Sets how SerialArm::inverse iterates.
 * @tparam T Scalar type
 */
template<typename T = double>
struct IKSpec {
    size_t iterations{100};               ///< The most steps it takes
    T      damping{static_cast<T>(0.05)}; ///< λ, ≥ 0: larger is slower, and holds closer to a singularity
    T      tolerance{};                   ///< Residual that ends it, ≥ 0: 0 takes 64·ε·max(1, reach), T's precision at the arm's scale (DHChain::reach; radians count as 1)
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Holds a serial arm's checked chain, for SerialArm.
 * @tparam N Number of joints (N ≥ 1)
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] SerialArmResult {
    kinematics::DHChain<N, T> chain{};                             ///< The arm
    bool                      success{false};                      ///< status == DesignStatus::ok
    DesignStatus              status{DesignStatus::not_converged}; ///< ok, or invalid_parameter for a chain that is not valid

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts to another scalar type. */
    template<typename U>
    constexpr SerialArmResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design

namespace damp::kinematics {

template<size_t N, typename T>
class ArmFollower;

/**
 * @brief Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints.
 *
 * @code
 * constexpr auto kArm = design::arm_spherical_wrist(
 *     kinematics::SphericalWristGeometry{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1});
 * constexpr kinematics::SerialArm arm{kArm};
 *
 * const Pose<double> tool = arm.forward(q);
 * if (const auto next = arm.inverse(target, q)) { drive(next.values); } // from the joints now, so on their branch
 * @endcode
 *
 * `forward` and `jacobian` are in closed form. `inverse` iterates from its seed, on a fixed budget, and its status says
 * whether it arrived. For an inverse you have in closed form, with its several branches, select_nearest keeps to one.
 *
 * @tparam N Number of joints (N ≥ 1)
 * @tparam T Scalar type
 *
 * @see "A Kinematic Notation for Lower-Pair Mechanisms Based on Matrices" (Denavit & Hartenberg, 1955)
 * @see "Introduction to Robotics: Mechanics and Control" (Craig, 2005), 3rd ed.
 * @see "Manipulator Inverse Kinematic Solutions Based on Vector Formulations and Damped Least-Squares Methods" (Wampler, 1986)
 * @see "Introduction to Inverse Kinematics with Jacobian Transpose, Pseudoinverse and Damped Least Squares Methods" (Buss, 2004), limiting the step
 * @see "Manipulability of Robotic Mechanisms" (Yoshikawa, 1985)
 */
template<size_t N, typename T = float>
class SerialArm {
    static_assert(N >= 1, "SerialArm needs at least one joint");

public:
    using Frames = damp::array<Pose<T>, N + 1>; ///< The pose of every DH frame, the base first

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs an arm with no chain, which is not valid(). */
    constexpr SerialArm() = default;

    /** @brief Constructs it from its design. A failed one does not compile when constant-evaluated, and is not valid() at run time. */
    constexpr explicit SerialArm(const design::SerialArmResult<N, T>& result)
        : chain_(result.chain), reach_(result.chain.reach()), valid_(detail::design_runs(result.success, result.status, result.chain.valid())) {
        for (size_t i = 0; i < N; ++i) {
            at_zero_[i] = pose_at_zero(chain_.joints[i]);
        }
    }

    /** @brief Returns true when the arm was built from a successful design. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the DH chain. */
    [[nodiscard]] constexpr const DHChain<N, T>& chain() const { return chain_; }

    /** @brief Returns the joints' limits, in the order of the joints. */
    [[nodiscard]] constexpr Bounds<N, T> limits() const {
        Bounds<N, T> out{};
        for (size_t i = 0; i < N; ++i) {
            out.lower[i] = chain_.joints[i].lower;
            out.upper[i] = chain_.joints[i].upper;
        }
        return out;
    }

    // ---- kinematics ---------------------------------------------------------------------

    /** @brief Returns the tool's pose at the given joint values (the identity for an arm that is not valid()). */
    [[nodiscard]] constexpr Pose<T> forward(const damp::array<T, N>& q) const { return frames(q)[N]; }

    /**
     * @brief Returns the pose of every DH frame, {0}…{N}, in the base frame.
     *
     * `frames(q)[k]` is `T⁰ₖ = A₁·…·Aₖ` (frame `{0}` is the base identity, frame
     * `{N}` the end-effector). Shared by @ref forward and @ref jacobian. An arm that is not
     * valid() has every frame at its base.
     */
    [[nodiscard]] constexpr Frames frames(const damp::array<T, N>& q) const {
        Frames f{};
        if (!valid_) {
            return f;
        }
        for (size_t i = 0; i < N; ++i) {
            f[i + 1] = f[i] * joint_pose(i, q[i]);
        }
        return f;
    }

    /**
     * @brief Returns the 6×N Jacobian in the base frame: joint rates to the tool's linear and angular velocity.
     *
     * Maps joint rates to the end-effector twist `[v; ω] = J·q̇`. For a revolute
     * joint `j` the column is `[ z_j × (o_N − o_j) ; z_j ]`; for a prismatic joint
     * it is `[ z_j ; 0 ]` (pure translation along the axis), with `z_j` the joint
     * axis and `o_j` the frame origin of `{j}` (both in base coords).
     */
    constexpr Matrix<6, N, T> jacobian(const damp::array<T, N>& q) const {
        return jacobian_from_frames(frames(q));
    }

    /**
     * @brief Returns joint values that put the tool at a pose, by damped least squares from a seed.
     *
     * Iterates `Δq = Jᵀ(JJᵀ + λ²I)⁻¹·e` from @p seed toward @p target, where `e`
     * is the error in the task axes controlled (translation + orientation rotation vector).
     * A step that would turn a joint by more than π/4 is scaled back to that, whole: the
     * linearization holds no further, and from a far seed a full step throws a joint onto its
     * limit, where it stays. The seed and every step are held to the joint limits, a joint whose
     * range is one whole turn (DHJoint::continuous) goes on through ±π, and a locked one is left
     * out of the step. The iteration budget is fixed. The values are within the limits, so the angle of a
     * joint that goes on through ±π steps by a whole turn there, which design::topp and design::cartesian_move refuse: give them follow().
     *
     * @param target   Desired end-effector pose.
     * @param seed     Joint values to start from, such as the current ones; they fix the branch.
     * @param axes     Which of the pose's coordinates to control (default: all six).
     * @param settings Iterations, damping, and tolerance.
     * @return The joint values, and in `residual` the norm of the error in @p axes. `not_converged`:
     *         the iterations ran out (a target out of reach among them) or a step was singular, with
     *         the best values found. `invalid`: the arm is not valid(), an input is not finite, or a
     *         setting is negative.
     */
    [[nodiscard]] constexpr JointSolution<N, T> inverse(const Pose<T>& target, const damp::array<T, N>& seed, const TaskAxes& axes = {}, const IKSpec<T>& settings = {}) const {
        return solve(detail::pose_finite(target), seed, settings, [&](const Frames& f) { return step_to(target, axes, f); });
    }

    /**
     * @brief Returns the joint values nearest a posture, of all those that put the tool at a pose.
     *
     * It is for an arm with more joints than the task needs, and the Posture says where the spare ones belong. The joints' limits are
     * part of the solve: where one joint is at its end, the others take over. For a given pose the answer is the same from any seed
     * on the same branch, so a path that comes back to a point comes back to the same joints.
     *
     * Near a limit, a joint stops and the others speed up at once, so the joints' path has a corner there. design::topp and
     * design::cartesian_move then need more points for it, or a heavier weight on that joint, which keeps it off its limit.
     *
     * @param target   Desired end-effector pose.
     * @param seed     Joint values to start from, such as the current ones; they fix the branch.
     * @param posture  The joint values to stay near, and each joint's weight.
     * @param axes     Which of the pose's coordinates to control (default: all six).
     * @param settings Iterations, damping, and tolerance, which is also the least move toward the posture that ends it, in rad or as a share of the reach.
     * @return The joint values, as the inverse without a posture gives them. `not_converged` with a `residual` inside the
     *         tolerance: the tool is at the target, and the joints were still on their way to the posture. `invalid` also names
     *         a Posture that is not valid().
     *
     * @par Algorithm
     * Sequential quadratic programming, each step two small QPs. The first is the damped least-squares step toward the target inside
     * the joints' limits. The second goes as near to the posture as it can with the same motion of the tool:
     * @f[
     *   \min_{\Delta q} \sum_i w_i (q_i + \Delta q_i - q_{ref,i})^2
     *   \quad\text{s.t.}\quad J\,\Delta q = J\,\Delta q_1,\quad q_{lower} \le q + \Delta q \le q_{upper} .
     * @f]
     * The share of the second that a step takes comes from the last two (Barzilai and Borwein), as a whole one may go too far where
     * the arm's motion curves. It converges to a local minimum: another elbow may be nearer the posture, and the seed picks the elbow.
     *
     * @see "A general framework for managing multiple tasks in highly redundant robotic systems" (Siciliano & Slotine, 1991)
     * @see "Hierarchical quadratic programming: Fast online humanoid-robot motion generation" (Escande, Mansard & Wieber, 2014), limits in every level
     */
    [[nodiscard]] constexpr JointSolution<N, T> inverse(
        const Pose<T>& target, const damp::array<T, N>& seed, const Posture<N, T>& posture, const TaskAxes& axes = {}, const IKSpec<T>& settings = {}
    ) const {
        return solve_near(posture, detail::pose_finite(target), seed, settings, [&](const Frames& f) { return step_to(target, axes, f); });
    }

    /**
     * @brief Returns joint values that put the tool's end at a point with the tool pointing along a direction, its turn about that direction left free.
     *
     * It iterates as the inverse of a Pose does. Of the turns about the tool that answer it, it takes one near the seed's, so a
     * joint whose axis is the tool's stays where it was.
     *
     * @param target   Where the tool's end is to be, and the way that the tool is to point.
     * @param seed     Joint values to start from, such as the current ones; they fix the branch and the turn.
     * @param settings Iterations, damping, and tolerance.
     * @return The joint values, and in `residual` the norm of the position's error and the angle [rad] between the two
     *         directions. The statuses are those of the inverse of a Pose. `invalid` also names a direction of length 0.
     */
    [[nodiscard]] constexpr JointSolution<N, T> inverse(const ToolAim<T>& target, const damp::array<T, N>& seed, const IKSpec<T>& settings = {}) const {
        return solve(aim_usable(target), seed, settings, [&](const Frames& f) { return step_to(target, f); });
    }

    /**
     * @brief Returns the joint values nearest a posture, of all those that put the tool's end at a point with the tool pointing along a direction.
     *
     * The tool's turn about itself is one more spare joint here, so a six-axis arm has a choice too, and the Posture settles it: it
     * can keep the wrist away from its limits, for example.
     *
     * @param target   Where the tool's end is to be, and the way that the tool is to point.
     * @param seed     Joint values to start from, such as the current ones; they fix the branch.
     * @param posture  The joint values to stay near, and each joint's weight.
     * @param settings Iterations, damping, and tolerance, as for a Pose with a posture.
     * @return The joint values, with the statuses of the inverse of a Pose with a posture. `invalid` also names a direction of length 0.
     */
    [[nodiscard]] constexpr JointSolution<N, T> inverse(const ToolAim<T>& target, const damp::array<T, N>& seed, const Posture<N, T>& posture, const IKSpec<T>& settings = {}) const {
        return solve_near(posture, aim_usable(target), seed, settings, [&](const Frames& f) { return step_to(target, f); });
    }

    /**
     * @brief Returns an inverse kinematics for a path planner, which starts each solve from the last answer.
     *
     * @code
     * const auto move = design::topp<64>(path, arm.follow(q_now), path.length(), kJoints);
     * @endcode
     *
     * @param start Joint values to start from, such as the current ones; they fix the branch.
     * @return An ArmFollower, for design::cartesian_move and design::topp.
     */
    [[nodiscard]] constexpr ArmFollower<N, T> follow(const damp::array<T, N>& start) const { return ArmFollower<N, T>(*this, start); }

    /**
     * @brief Returns an inverse kinematics for a path planner that keeps the spare joints near a posture.
     *
     * @code
     * const auto move = design::topp<64>(path, arm.follow(q_now, kAtWork), path.length(), kJoints);
     * @endcode
     *
     * @param start   Joint values to start from, such as the current ones; they fix the branch. The path's first point is solved near the posture, not near them.
     * @param posture The joint values to stay near, and each joint's weight.
     * @return An ArmFollower, for design::cartesian_move and design::topp.
     */
    [[nodiscard]] constexpr ArmFollower<N, T> follow(const damp::array<T, N>& start, const Posture<N, T>& posture) const { return ArmFollower<N, T>(*this, start, posture); }

    // ---- singularities ------------------------------------------------------------------

    /**
     * @brief Returns the manipulability w (Yoshikawa), which falls to 0 at a singularity.
     *
     * `w = √det(JJᵀ)` (6×6) when the arm can span the full task space (`N ≥ 6`),
     * else `√det(JᵀJ)` (N×N). Drops to zero at a kinematic singularity or on non-finite inputs.
     * Formed as the product of the diagonal of a QR's R, not from JJᵀ, whose squared
     * condition number would leave √ε at a singularity (3·10⁻⁴ in float).
     */
    [[nodiscard]] constexpr T manipulability(const damp::array<T, N>& q) const {
        if (!valid_ || !detail::all_finite(q)) {
            return T{0};
        }
        return volume(jacobian(q));
    }

    /**
     * @brief Returns true when the arm is at or near a singularity, or q is not finite.
     *
     * Tests the manipulability of the Jacobian with its translation rows divided by the arm's
     * reach (DHChain::reach) where they are lengths, in the revolute joints' columns (a prismatic
     * joint's is a direction), so @p threshold is unitless: an arm in mm and the same arm in m
     * answer alike.
     */
    [[nodiscard]] constexpr bool near_singular(const damp::array<T, N>& q, T threshold = static_cast<T>(1e-4)) const {
        if (!damp::isfinite(threshold) || !valid_ || !detail::all_finite(q)) {
            return true;
        }
        Matrix<6, N, T> J = jacobian(q);
        if (damp::finite_positive(reach_)) {
            for (size_t j = 0; j < N; ++j) {
                if (chain_.joints[j].type != JointType::revolute) {
                    continue;
                }
                for (size_t i = 0; i < 3; ++i) {
                    J(i, j) /= reach_;
                }
            }
        }
        return volume(J) < threshold;
    }

private:
    /** @brief One step of an inverse: the task's error, the Jacobian to it, and which of its rows are left free, where both are 0. */
    struct Step {
        ColVec<6, T>         error{};
        Matrix<6, N, T>      jacobian{};
        damp::array<bool, 6> free{};
    };

    /** @brief The Step toward a pose, in the coordinates @p axes, from the frames @p f. */
    [[nodiscard]] constexpr Step step_to(const Pose<T>& target, const TaskAxes& axes, const Frames& f) const {
        const damp::array<bool, 6> controlled{axes.x, axes.y, axes.z, axes.rx, axes.ry, axes.rz};
        Step                       step{.error = task_error(target, f[N], controlled), .jacobian = step_jacobian(f, controlled)};
        for (size_t i = 0; i < 6; ++i) {
            step.free[i] = !controlled[i];
        }
        return step;
    }

    /** @brief Whether a ToolAim can be read: finite, with a direction. */
    [[nodiscard]] static constexpr bool aim_usable(const ToolAim<T>& target) { return detail::all_finite(target.point) && damp::finite_positive(target.direction.norm()); }

    /**
     * @brief The Step toward a point and a direction, from the frames @p f.
     *
     * Its rotations are in the tool's own frame, where the turn about the tool is the last row, and 0. In the base frame the three rows
     * would depend on one another instead, and the rounding of that stops a QP that holds them.
     */
    [[nodiscard]] constexpr Step step_to(const ToolAim<T>& target, const Frames& f) const {
        const Vec3<T> asked = target.direction / target.direction.norm();
        const Vec3<T> points = f[N].orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});
        const auto    to_tool = f[N].orientation.conjugate();
        const Vec3<T> apart = target.point - static_cast<const Vec3<T>&>(f[N].translation);
        const Vec3<T> turn = to_tool.rotate(turn_between(points, asked, f[N]));

        Step step{.error = {apart[0], apart[1], apart[2], turn[0], turn[1], T{0}}, .jacobian = step_jacobian(f, {true, true, true, true, true, true})};
        for (size_t j = 0; j < N; ++j) {
            const Vec3<T> w = to_tool.rotate(Vec3<T>{step.jacobian(3, j), step.jacobian(4, j), step.jacobian(5, j)});
            step.jacobian(3, j) = w[0];
            step.jacobian(4, j) = w[1];
            step.jacobian(5, j) = T{0};
        }
        step.free[5] = true;
        return step;
    }

    /** @brief Whether an inverse can start: the arm is valid(), and it is given a target, a seed, and settings that can be read. */
    [[nodiscard]] constexpr bool can_solve(bool usable, const damp::array<T, N>& seed, const IKSpec<T>& settings) const {
        return valid_ && usable && detail::all_finite(seed) && damp::finite_non_negative(settings.damping) && damp::isfinite(settings.damping * settings.damping)
            && damp::finite_non_negative(settings.tolerance);
    }

    /** @brief The joints of @p seed held to their limits. */
    [[nodiscard]] constexpr damp::array<T, N> held(damp::array<T, N> seed) const {
        for (size_t i = 0; i < N; ++i) {
            seed[i] = chain_.joints[i].hold(seed[i]);
        }
        return seed;
    }

    /** @brief The unit of joint @p j in a SpareProblem: 1 rad, or the arm's reach. */
    [[nodiscard]] constexpr T unit(size_t j) const { return (chain_.joints[j].type == JointType::prismatic && reach_ > T{0}) ? reach_ : T{1}; }

    /** @brief The linearized problem of a @p step at the joints @p q, its lengths as shares of the reach: an arm in mm and the same arm in m step alike. */
    [[nodiscard]] constexpr detail::SpareProblem<N, T> spare_problem(const Step& step, const damp::array<T, N>& q, const Posture<N, T>& posture) const {
        detail::SpareProblem<N, T> p{.error = step.error};
        const T                    length = (reach_ > T{0}) ? reach_ : T{1};
        for (size_t i = 0; i < 3; ++i) {
            p.error[i] /= length;
        }
        for (size_t j = 0; j < N; ++j) {
            const DHJoint<T>& joint = chain_.joints[j];
            const T           one = unit(j);
            for (size_t i = 0; i < 6; ++i) {
                p.jacobian(i, j) = step.jacobian(i, j) * ((i < 3) ? one / length : one);
            }
            const T away = q[j] - posture.joints[j];
            p.away[j] = (joint.continuous() ? damp::wrap_pi(away) : away) / one;
            p.weights[j] = posture.weights[j] * one * one;
            if (!joint.continuous()) { // which has no end
                p.room.lower[j] = (joint.lower - q[j]) / one;
                p.room.upper[j] = (joint.upper - q[j]) / one;
            }
        }
        return p;
    }

    /** @brief The joint values nearest @p posture that meet the target of @p step_at, from @p seed: the steps of detail::spare_step until neither part moves the joints. */
    template<typename StepAt>
    [[nodiscard]] constexpr JointSolution<N, T> solve_near(
        const Posture<N, T>& posture, bool usable, const damp::array<T, N>& seed, const IKSpec<T>& settings, const StepAt& step_at
    ) const {
        JointSolution<N, T> out{.values = seed};
        if (!can_solve(usable, seed, settings) || !posture.valid()) {
            return out;
        }
        out.status = SolutionStatus::not_converged;
        const T scale = damp::max(T{1}, reach_);
        const T tol = (settings.tolerance > T{0}) ? settings.tolerance : T{64} * eps<T>() * scale;
        const T lam2 = damp::max(settings.damping * settings.damping, damp::sqrt(eps<T>())); // the spare joints leave JᵀJ singular

        damp::array<T, N>          q = held(seed);
        detail::PostureShare<N, T> share{};
        for (size_t it = 0;; ++it) {
            const Step step = step_at(frames(q));
            const T    residual = step.error.norm();
            if (it == 0 || (damp::isfinite(residual) && (residual <= tol || residual < out.residual))) { // at the target, the last is the nearest
                out.values = q;
                out.residual = residual;
            }
            if (!damp::isfinite(residual) || it == settings.iterations) {
                return out;
            }
            const auto problem = spare_problem(step, q, posture);
            const auto next = detail::spare_step(problem, lam2);
            if (!detail::all_finite(next.to_target) || !detail::all_finite(next.to_posture)) {
                return out;
            }
            if (next.solved && residual <= tol && next.to_posture.norm() * scale <= tol) {
                out.status = SolutionStatus::ok;
                return out;
            }
            const T            part = share.of(problem, next);
            const ColVec<N, T> move = next.to_target + (next.to_posture * part);
            T                  largest{};
            for (size_t j = 0; j < N; ++j) {
                largest = damp::max(largest, damp::abs(move[j]));
            }
            const T whole = kMaxTurn / damp::max(largest, kMaxTurn);
            for (size_t j = 0; j < N; ++j) {
                q[j] = chain_.joints[j].hold(q[j] + (whole * move[j] * unit(j)));
            }
            share.keep(next, whole * part);
        }
    }

    /** @brief Damped least squares from @p seed, on the Step that @p step_at gives at the arm's frames; @p usable is false for a target that cannot be read. */
    template<typename StepAt>
    [[nodiscard]] constexpr JointSolution<N, T> solve(bool usable, const damp::array<T, N>& seed, const IKSpec<T>& settings, const StepAt& step_at) const {
        JointSolution<N, T> out{.values = seed};
        const T             lam2 = settings.damping * settings.damping;
        if (!can_solve(usable, seed, settings)) {
            return out;
        }
        out.status = SolutionStatus::not_converged;
        const T tol = (settings.tolerance > T{0}) ? settings.tolerance : T{64} * eps<T>() * damp::max(T{1}, reach_);

        damp::array<T, N> q = held(seed);
        for (size_t it = 0;; ++it) {
            const Step step = step_at(frames(q));
            const T    residual = step.error.norm();
            if (it == 0 || (damp::isfinite(residual) && residual < out.residual)) { // a step may go uphill: keep the best
                out.values = q;
                out.residual = residual;
            }
            if (damp::isfinite(residual) && residual <= tol) {
                out.status = SolutionStatus::ok;
                return out;
            }
            if (!damp::isfinite(residual) || it == settings.iterations) {
                return out;
            }

            // y = (JJᵀ + λ²I)⁻¹ e   (6×6 solve), then Δq = Jᵀ y. What is left free is 0 = 0 there, solvable with no damping too.
            Matrix<6, 6, T> A = step.jacobian * step.jacobian.transpose();
            for (size_t i = 0; i < 6; ++i) {
                A(i, i) += step.free[i] ? T{1} : lam2;
            }
            const auto y = mat::solve(A, step.error);
            if (!y) {
                return out; // singular: no damping, at a singularity
            }
            const Matrix<N, 1, T> dq = step.jacobian.transpose() * y.value();
            T                     turn{};
            for (size_t i = 0; i < N; ++i) {
                if (!damp::isfinite(dq(i, 0))) {
                    return out;
                }
                if (chain_.joints[i].type == JointType::revolute) {
                    turn = damp::max(turn, damp::abs(dq(i, 0)));
                }
            }
            const T scale = kMaxTurn / damp::max(turn, kMaxTurn);
            for (size_t i = 0; i < N; ++i) {
                q[i] = chain_.joints[i].hold(q[i] + (scale * dq(i, 0)));
            }
        }
    }

    /** @brief The rotation vector of the shortest turn from @p from to @p to, both of norm 1. Where they are opposite it is half a turn about the x axis of @p tool, whose z axis @p from is. */
    [[nodiscard]] static constexpr Vec3<T> turn_between(const Vec3<T>& from, const Vec3<T>& to, const Pose<T>& tool) {
        const Vec3<T> axis = from.cross(to);
        const T       sine = axis.norm();
        const T       cosine = from.dot(to);
        if (sine > eps<T>()) {
            return axis * (damp::atan2(sine, cosine) / sine);
        }
        return (cosine < T{0}) ? Vec3<T>(tool.orientation.rotate(Vec3<T>{damp::numbers::pi_v<T>, T{0}, T{0}})) : axis;
    }

    /** @brief √det(JJᵀ) for N ≥ 6, √det(JᵀJ) below: the product of J's singular values, as |∏ Rᵢᵢ| of a QR of J or Jᵀ. */
    [[nodiscard]] static constexpr T volume(const Matrix<6, N, T>& J) {
        const auto r = [&J] {
            if constexpr (N >= 6) {
                return mat::qr(Matrix<N, 6, T>(J.transpose())).R;
            } else {
                return mat::qr(J).R;
            }
        }();
        T w{1};
        for (size_t i = 0; i < damp::min(N, size_t{6}); ++i) {
            w *= r(i, i);
        }
        return damp::isfinite(w) ? w : T{0};
    }

    /** @brief The standard-DH transform `Aᵢ` at joint value 0: Rot_z(θ_offset)·Trans_z(d)·Trans_x(a)·Rot_x(α). */
    [[nodiscard]] static constexpr Pose<T> pose_at_zero(const DHJoint<T>& j) {
        const auto [st, ct] = damp::sincos(j.theta_offset * T{0.5}); // θ/2, which gives θ's by the double angle
        const auto [sa, ca] = damp::sincos(j.alpha * T{0.5});
        return Pose<T>{
            .orientation = Quaternion<T>{ct, T{0}, T{0}, st} * Quaternion<T>{ca, sa, T{0}, T{0}},
            .translation = Translation3<T>(j.a * ((ct * ct) - (st * st)), j.a * (T{2} * st * ct), j.d),
        };
    }

    /** @brief Joint @p i's transform `Aᵢ` at value @p q: the one at 0, turned about z by @p q (revolute) or moved along z (prismatic). */
    [[nodiscard]] constexpr Pose<T> joint_pose(size_t i, T q) const {
        Pose<T> p = at_zero_[i];
        if (chain_.joints[i].type != JointType::revolute) {
            p.translation[2] += q;
            return p;
        }
        const auto [sh, ch] = damp::sincos(q * T{0.5});
        const T    c = (ch * ch) - (sh * sh);
        const T    s = T{2} * sh * ch;
        const auto r = p.orientation;
        const auto t = p.translation;
        // (ch, 0, 0, sh) ⊗ r, the zeros left out.
        p.orientation = Quaternion<T>{(ch * r.w()) - (sh * r.z()), (ch * r.x()) - (sh * r.y()), (ch * r.y()) + (sh * r.x()), (ch * r.z()) + (sh * r.w())};
        p.translation = Translation3<T>((c * t[0]) - (s * t[1]), (s * t[0]) + (c * t[1]), t[2]);
        return p;
    }

    constexpr Matrix<6, N, T> jacobian_from_frames(const Frames& f) const {
        Matrix<6, N, T> J{};
        const Vec3<T>   on = static_cast<const Vec3<T>&>(f[N].translation);
        const Vec3<T>   zhat{T{0}, T{0}, T{1}};
        for (size_t j = 0; j < N; ++j) {
            const Vec3<T> zj = f[j].orientation.rotate(zhat);
            if (chain_.joints[j].type == JointType::revolute) {
                const Vec3<T> oj = static_cast<const Vec3<T>&>(f[j].translation);
                const Vec3<T> jv = zj.cross(on - oj);
                J(0, j) = jv[0];
                J(1, j) = jv[1];
                J(2, j) = jv[2];
                J(3, j) = zj[0];
                J(4, j) = zj[1];
                J(5, j) = zj[2];
            } else { // prismatic: pure translation along the joint axis
                J(0, j) = zj[0];
                J(1, j) = zj[1];
                J(2, j) = zj[2];
            }
        }
        return J;
    }

    /** @brief The Jacobian an inverse's step solves on: 0 in the rows not @p controlled and in a locked joint's column. */
    constexpr Matrix<6, N, T> step_jacobian(const Frames& f, const damp::array<bool, 6>& controlled) const {
        Matrix<6, N, T> J = jacobian_from_frames(f);
        for (size_t j = 0; j < N; ++j) {
            const bool moves = chain_.joints[j].upper > chain_.joints[j].lower;
            for (size_t i = 0; i < 6; ++i) {
                J(i, j) = (moves && controlled[i]) ? J(i, j) : T{0};
            }
        }
        return J;
    }

    /** @brief The task error `[Δp ; rotvec(R_target·R_currentᵀ)]` (base frame), 0 in the rows not @p controlled. */
    static constexpr ColVec<6, T> task_error(const Pose<T>& target, const Pose<T>& current, const damp::array<bool, 6>& controlled) {
        const Vec3<T> dp = static_cast<const Vec3<T>&>(target.translation) - static_cast<const Vec3<T>&>(current.translation);
        const Vec3<T> w = (target.orientation * current.orientation.conjugate()).log();
        ColVec<6, T>  e{};
        for (size_t i = 0; i < 3; ++i) {
            e[i] = controlled[i] ? dp[i] : T{0};
            e[i + 3] = controlled[i + 3] ? w[i] : T{0};
        }
        return e;
    }

    static constexpr T kMaxTurn = damp::numbers::pi_v<T> / T{4}; ///< The most one inverse() iteration turns a joint [rad]

    DHChain<N, T>           chain_{};
    damp::array<Pose<T>, N> at_zero_{};    ///< Each joint's transform at joint value 0
    T                       reach_{};      ///< DHChain::reach
    bool                    valid_{false}; ///< From a successful design
};

/**
 * @brief Solves an arm's inverse kinematics along a path, each point from the last answer, for design::cartesian_move and design::topp.
 *
 * SerialArm::follow makes one. It takes each point of the path as a Pose or as a ToolAim, and stays on the branch that it
 * starts on. The angle of a joint whose range is one whole turn goes on through ±π, where SerialArm::inverse steps back by a
 * turn: past there it is outside the joint's limits by whole turns, as a commanded angle that goes on has to be.
 *
 * A planner asks for the points in their order, and back again, so that it is never far from the last answer.
 *
 * @tparam N Number of joints
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
class ArmFollower {
public:
    /** @brief Constructs it from the arm, which it copies, and the joint values to start from. */
    constexpr ArmFollower(const SerialArm<N, T>& arm, const damp::array<T, N>& start) : arm_(arm), last_(start) {}

    /** @brief Constructs it from the arm, the joint values to start from, and the posture that its spare joints stay near. */
    constexpr ArmFollower(const SerialArm<N, T>& arm, const damp::array<T, N>& start, const Posture<N, T>& posture) : arm_(arm), last_(start), posture_(posture) {}

    /** @brief Returns the joint values for the next point, a Pose or a ToolAim. A point that is not solved leaves the last answer where it was. */
    template<typename Target>
    [[nodiscard]] constexpr JointSolution<N, T> operator()(const Target& target) const {
        return posture_ ? (*this)(target, *posture_) : kept(arm_.inverse(target, last_));
    }

    /**
     * @brief Returns the joint values for the next point near a posture of its own, which may move along the path.
     *
     * It is for a joint that should travel evenly while the others follow the path's shape, such as a heavy rail under a light arm:
     *
     * @code
     * struct Station { kinematics::ToolAim<double> aim; double rail; };
     * const auto stations = [&](double s) { return Station{.aim = bead(s), .rail = s / bead.length() * 3.0 - 1.5}; };
     * const auto joints_at = [ik = arm.follow(q_now)](const Station& at) { return ik(at.aim, {.joints = {at.rail, 0.0, 0.6, …}, .weights = kWeights}); };
     * const auto move = design::topp<256>(stations, joints_at, bead.length(), kJoints);
     * @endcode
     */
    template<typename Target>
    [[nodiscard]] constexpr JointSolution<N, T> operator()(const Target& target, const Posture<N, T>& posture) const { return kept(arm_.inverse(target, last_, posture)); }

    /** @brief Returns the last answer: the joint values at the last point solved, or those it started from. */
    [[nodiscard]] constexpr const damp::array<T, N>& last() const { return last_; }

private:
    /** @brief The answer @p out with its continuous joints' angles the nearest to the last ones, which it replaces where it is solved. */
    [[nodiscard]] constexpr JointSolution<N, T> kept(JointSolution<N, T> out) const {
        if (out) {
            for (size_t j = 0; j < N; ++j) {
                if (arm_.chain().joints[j].continuous()) {
                    out.values[j] = last_[j] + damp::wrap_pi(out.values[j] - last_[j]);
                }
            }
            last_ = out.values;
        }
        return out;
    }

    SerialArm<N, T>               arm_;
    mutable damp::array<T, N>     last_;      // a planner takes its inverse kinematics as const
    damp::optional<Posture<N, T>> posture_{}; // none: each answer is the one nearest the last
};

/** @brief Names a SerialArm with six joints, a 6R industrial arm. */
template<typename T = double>
using SerialArm6 = SerialArm<6, T>;

/**
 * @brief Picks, of several joint sets that reach one target, the one nearest a reference.
 *
 * For an arm whose inverse you have in closed form, with its several branches: the index, among
 * the first @p count sets, of the least sum of squared joint differences to @p reference, so a
 * path stays on one branch. A revolute joint's difference is wrapped to [−π, π); a prismatic
 * joint's is its stroke's, as it is. Returns `count` (an invalid index) when `count == 0`.
 *
 * @param chain     The arm, for its joints' types
 * @param solutions The joint sets
 * @param count     How many of them are filled
 * @param reference The joint values to stay near, such as the last ones
 *
 * @tparam M Candidate array capacity
 * @tparam N Number of joints
 * @tparam T Scalar type
 */
template<size_t M, size_t N, typename T>
[[nodiscard]] constexpr size_t select_nearest(const DHChain<N, T>& chain, const damp::array<damp::array<T, N>, M>& solutions, size_t count, const damp::array<T, N>& reference) {
    size_t best = count;
    T      best_d = T{0};
    for (size_t s = 0; s < count && s < M; ++s) {
        T d{};
        for (size_t i = 0; i < N; ++i) {
            const T apart = solutions[s][i] - reference[i];
            const T diff = (chain.joints[i].type == JointType::revolute) ? damp::wrap_pi(apart) : apart;
            d += diff * diff;
        }
        if (best == count || d < best_d) {
            best = s;
            best_d = d;
        }
    }
    return best;
}

// ---- joint angles from the links' orientations ----------------------------------------------

/**
 * @brief Returns the signed angle of a revolute joint about a known axis, from the orientations of its two links.
 *
 * Relative rotation of the child in the parent body frame:
 * @f$ q_{\mathrm{rel}} = q_{\mathrm{parent}}^{-1} \otimes q_{\mathrm{child}} @f$.
 * The rotation vector is projected onto @p joint_axis_parent. Pure motion about
 * that axis recovers the joint angle; residual components (free strapdown drift)
 * are discarded — the open-loop form of a revolute joint constraint.
 *
 * @param q_parent          parent link orientation (body → world)
 * @param q_child           child link orientation (body → world)
 * @param joint_axis_parent unit joint axis in the parent body frame
 * @return signed angle [rad] in [−π, π)
 */
template<typename T = double>
[[nodiscard]] constexpr T revolute_angle_about_axis(
    const Quaternion<T>& q_parent,
    const Quaternion<T>& q_child,
    const Vec3<T>&       joint_axis_parent
) {
    const Quaternion<T> q_rel = (q_parent.conjugate() * q_child).normalized();
    const Vec3<T>       r = q_rel.log();
    return damp::wrap_pi(
        r[0] * joint_axis_parent[0] + r[1] * joint_axis_parent[1] + r[2] * joint_axis_parent[2]
    );
}

/**
 * @brief Returns the revolute joint angles from the orientations of the DH frames {0,…,N}.
 *
 * @p frame_q[k] is the body→world orientation of frame @f$\{k\}@f$ (after joints
 * @f$0\ldots k-1@f$). Between frames the standard-DH rotation is
 * @f$ R_z(q_j + \theta_{\mathrm{off},j})\,R_x(\alpha_j) @f$: the twist @f$ R_x(\alpha_j) @f$
 * is removed from the relative rotation of @p frame_q[j+1] w.r.t. @p frame_q[j], the
 * angle about z is taken from what remains (its twist about z, so drift about other
 * axes is discarded), and @f$ \theta_{\mathrm{off},j} @f$ is subtracted, giving the
 * joint variable SerialArm::forward takes. Prismatic joints are left at @c 0 (supply
 * stroke from a length sensor separately).
 *
 * @param chain   geometry (joint types)
 * @param frame_q orientations of frames 0…N
 */
template<size_t N, typename T = double>
[[nodiscard]] constexpr damp::array<T, N> joint_angles_from_frame_orientations(
    const DHChain<N, T>&                     chain,
    const damp::array<Quaternion<T>, N + 1>& frame_q
) {
    damp::array<T, N> q{};
    for (size_t j = 0; j < N; ++j) {
        const DHJoint<T>& joint = chain.joints[j];
        if (joint.type != JointType::revolute) {
            continue; // prismatic: attitude does not observe stroke — leave 0
        }
        // q_rel = Rz(θ)·Rx(α), so q_rel ⊗ Rx(−α) = Rz(θ), whose angle is 2·atan2(z, w).
        const Quaternion<T> q_rel = (frame_q[j].conjugate() * frame_q[j + 1]).normalized();
        const auto [sa, ca] = damp::sincos(joint.alpha * T{0.5});
        const Quaternion<T> q_z = q_rel * Quaternion<T>{ca, -sa, T{0}, T{0}};
        q[j] = damp::wrap_pi((T{2} * damp::atan2(q_z.z(), q_z.w())) - joint.theta_offset);
    }
    return q;
}

/**
 * @brief Returns the orientations of the DH frames {0,…,N} at the given joint values.
 *
 * They are what ideal orientation sensors on the links would read, for a simulation.
 */
template<size_t N, typename T = double>
[[nodiscard]] constexpr damp::array<Quaternion<T>, N + 1> frame_orientations(
    const SerialArm<N, T>&   arm,
    const damp::array<T, N>& q
) {
    const auto                        f = arm.frames(q);
    damp::array<Quaternion<T>, N + 1> out{};
    for (size_t k = 0; k <= N; ++k) {
        out[k] = f[k].orientation;
    }
    return out;
}

/**
 * @brief Returns true when a 6R chain has a spherical wrist, the last three joints revolute with axes that meet in a point (Pieper).
 *
 * @param chain The arm's geometry
 * @param tol   Length taken as zero; 0 (default) takes 64·ε of the chain's reach
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool is_spherical_wrist(const DHChain<N, T>& chain, T tol = T{0}) {
    if constexpr (N != 6) {
        return false;
    } else {
        if (!chain.valid() || !damp::finite_non_negative(tol)) {
            return false;
        }
        for (size_t j = 3; j < 6; ++j) {
            if (chain.joints[j].type != JointType::revolute) {
                return false;
            }
        }
        const T zero = damp::max(tol, T{64} * eps<T>() * chain.reach());
        return damp::abs(chain.joints[3].a) <= zero && damp::abs(chain.joints[4].a) <= zero
            && damp::abs(chain.joints[5].a) <= zero && damp::abs(chain.joints[4].d) <= zero;
    }
}

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Designs the arm from its Denavit–Hartenberg table.
 *
 * Designs a serial arm of any number of joints, revolute or prismatic, from a row of Denavit–Hartenberg parameters
 * and limits for each.
 *
 * @code
 * // Two links in a plane: a row per joint, base first
 * constexpr kinematics::DHChain<2> kLinks{.joints = {{{.a = 0.4, .lower = -2.0, .upper = 2.0}, {.a = 0.3}}}};
 * constexpr kinematics::SerialArm arm{design::serial_arm(kLinks)};
 * @endcode
 *
 * @param chain The arm's joints, base first, and their limits
 * @return The arm, a @ref SerialArmResult for a kinematics::SerialArm to run.
 *
 * @par Errors
 * - `invalid_parameter`: a parameter that is not finite, or a joint's lower limit above its upper one.
 */
template<size_t N, typename T = double>
constexpr SerialArmResult<N, T> serial_arm(const kinematics::DHChain<N, T>& chain) {
    SerialArmResult<N, T> result{};
    result.chain = chain;
    return detail::set_status(result, chain.valid() ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @brief Designs the arm from its four lengths.
 *
 * Designs a six-axis elbow arm with a spherical wrist from its link lengths, as a chain for SerialArm to run.
 *
 * The base turns about the vertical, the shoulder and the elbow bend in a plane, and the last three axes, roll,
 * pitch, and roll, meet at the wrist.
 *
 * @param geometry The link lengths and the joints' limit
 * @return The arm, a @ref SerialArmResult for a kinematics::SerialArm to run.
 *
 * @par Errors
 * - `invalid_parameter`: an upper arm or a forearm that is not positive, or a value that is not finite.
 */
template<typename T>
constexpr SerialArmResult<6, T> arm_spherical_wrist(const kinematics::SphericalWristGeometry<T>& geometry) {
    if (!damp::finite_positive(geometry.upper_arm) || !damp::finite_positive(geometry.forearm)) {
        return detail::refused<SerialArmResult<6, T>>(DesignStatus::invalid_parameter);
    }
    const T                   h = damp::numbers::pi_v<T> / T{2};
    const T                   q = geometry.joint_limit;
    kinematics::DHChain<6, T> chain{};
    //          a            alpha   d            θ_off  lower upper
    chain.joints[0] = {T{0}, h, geometry.base_height, T{0}, -q, q}; // base yaw
    chain.joints[1] = {geometry.upper_arm, T{0}, T{0}, -h, -q, q};  // shoulder
    chain.joints[2] = {T{0}, h, T{0}, T{0}, -q, q};                 // elbow
    chain.joints[3] = {T{0}, -h, geometry.forearm, T{0}, -q, q};    // wrist roll
    chain.joints[4] = {T{0}, h, T{0}, T{0}, -q, q};                 // wrist pitch
    chain.joints[5] = {T{0}, T{0}, geometry.tool, T{0}, -q, q};     // wrist roll/flange
    return serial_arm(chain);
}

} // namespace damp::design

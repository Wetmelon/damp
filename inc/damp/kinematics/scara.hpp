// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file scara.hpp
 * @brief Describes the two SCARA arms: the series one, an articulated arm for SerialArm, and the parallel one, a five-bar linkage.
 *
 * Two ways to build a SCARA:
 *
 * - Series SCARA (RRPR). A shoulder + elbow (two parallel vertical revolute
 *   axes giving planar X/Y reach), a vertical prismatic Z, and a revolute
 *   wrist. design::scara_arm fills a 4-joint DhChain from a ScaraGeometry and returns a
 *   design::SerialArmResult you drop straight into SerialArm — forward
 *   kinematics, the geometric Jacobian, and damped-least-squares IK all come for
 *   free. The natural 4-DOF task is position + yaw (TaskAxes::position_yaw).
 *
 * - Parallel SCARA (five-bar). Two base-mounted motors drive a closed planar
 *   five-bar linkage whose distal links meet at the end-effector — a 2-DOF
 *   translational parallel mechanism (the parallel cousin of the delta). FiveBar,
 *   from design::five_bar, gives closed-form inverse (a circle intersection per arm),
 *   closed-form forward (intersect the two distal circles), the 2×2 velocity Jacobian,
 *   and a singularity test.
 *
 * All allocation-free and constexpr-constructible; pull via
 * @c motion_pack.hpp.
 *
 * @see kinematics/serial_arm.hpp (the RRPR backbone, prismatic joints).
 * @see "Parallel Robots" (Merlet, 2006), 2nd ed., Springer (five-bar / planar parallel manipulators and their singularities).
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/serial_arm.hpp" // IWYU pragma: export (SerialArm, which deploys scara_arm)
#include "damp/kinematics/solution.hpp"   // IWYU pragma: export (what inverse and forward return)
#include "damp/math/math.hpp"             // damp::sincos, atan2, sqrt, abs, isfinite
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::kinematics {

/**
 * @brief Describes the links of a series SCARA, for design::scara_arm.
 * @tparam T Scalar type
 */
template<typename T = double>
struct ScaraGeometry {
    T link1{};                             ///< Shoulder link length (a₁), > 0
    T link2{};                             ///< Elbow link length (a₂), > 0
    T base_height{};                       ///< Height of the arm's plane above the base (d₁)
    T z_stroke{};                          ///< Travel of the vertical axis, > 0: it raises the tool from base_height
    T tool{};                              ///< Fixed tool offset along +z (d₄)
    T joint_limit{damp::numbers::pi_v<T>}; ///< The revolute joints' limit, ± [rad]
};

// ---- Parallel SCARA: planar five-bar ---------------------------------------

/**
 * @brief Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits.
 *
 * The two motor pivots sit on the x-axis at `(±base_separation/2, 0)`; each drives
 * a proximal link of length @ref proximal, and the two distal links of length
 * @ref distal meet at the end-effector. The end-effector works in the `y > 0`
 * half-plane by default.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct FiveBarGeometry {
    T            base_separation{}; ///< distance between the two motor pivots
    T            proximal{};        ///< driven (proximal) link length, both arms
    T            distal{};          ///< distal link length, both arms
    Bounds<2, T> limits{};          ///< the motors' angles {left, right}, from +x [rad]; none by default

    /** @brief Returns true when all three lengths are finite and positive and the limits are a box. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(base_separation) && damp::finite_positive(proximal) && damp::finite_positive(distal) && limits.valid();
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr FiveBarGeometry<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief Selects which way an arm's elbow bends, seen with the end-effector above the motors (y > 0). */
enum class Elbow : uint8_t {
    Out, ///< Away from the other arm
    In,  ///< Towards the other arm
};

/** @brief Selects the branch of a five-bar's inverse, each arm's elbow, both outwards by default. */
struct FiveBarElbows {
    Elbow left{Elbow::Out};  ///< The left arm's
    Elbow right{Elbow::Out}; ///< The right arm's
};

/** @brief Selects the branch of a five-bar's forward map: on which side of its elbows the end-effector is, seen with the left elbow on the left. */
enum class Assembly : uint8_t {
    Up,   ///< Above the line through the elbows
    Down, ///< Below it
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Holds a checked five-bar linkage, for FiveBar.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] FiveBarResult {
    kinematics::FiveBarGeometry<T> geometry{};                          ///< the linkage
    bool                           success{false};                      ///< status == DesignStatus::ok
    DesignStatus                   status{DesignStatus::not_converged}; ///< ok, or invalid_parameter

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr FiveBarResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design

namespace damp::kinematics {

/**
 * @brief Maps a five-bar linkage's two motor angles to its end-effector, and back.
 *
 * Closed-form both directions. Each has two branches per intersection: FiveBarElbows
 * picks each arm's elbow side in @ref inverse, Assembly which of the two distal-circle
 * intersections is the end-effector in @ref forward. The defaults give the common
 * "elbows-out, end-effector-up" working mode.
 *
 * @code
 * constexpr kinematics::FiveBar bar{design::five_bar(
 *     kinematics::FiveBarGeometry{.base_separation = 0.2, .proximal = 0.15, .distal = 0.2})};
 * if (const auto motors = bar.inverse({0.02, 0.22})) { drive(motors.values); }
 * @endcode
 *
 * @tparam T Scalar type
 */
template<typename T = float>
class FiveBar {
public:
    /** @brief Constructs a linkage with no geometry, which is not valid(). */
    constexpr FiveBar() = default;

    /** @brief Constructs it from its design. A failed one does not compile when constant-evaluated, and is not valid() at run time. */
    constexpr explicit FiveBar(const design::FiveBarResult<T>& design)
        : g_(design.geometry), valid_(detail::design_runs(design.success, design.status, design.geometry.valid())) {}

    /** @brief Returns true when the linkage was built from a successful design. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the geometry. */
    [[nodiscard]] constexpr const FiveBarGeometry<T>& geometry() const { return g_; }

    /** @brief Returns the motors' limits {left, right} [rad]. */
    [[nodiscard]] constexpr const Bounds<2, T>& limits() const { return g_.limits; }

    /** @brief Returns the left motor's pivot. */
    [[nodiscard]] constexpr Vec2<T> base_left() const { return Vec2<T>{g_.base_separation / T{-2}, T{0}}; }
    /** @brief Returns the right motor's pivot. */
    [[nodiscard]] constexpr Vec2<T> base_right() const { return Vec2<T>{g_.base_separation / T{2}, T{0}}; }

    /**
     * @brief Returns the two motor angles {left, right} [rad] that put the end-effector at a point.
     *
     * Each arm independently intersects its proximal circle (radius `proximal`,
     * centred at the motor) with the distal circle (radius `distal`, centred at the
     * target). An angle is in [−π, π], or, for a motor with both limits, the one within
     * half a turn of their middle.
     *
     * @param p      End-effector position
     * @param elbows Each arm's elbow side
     * @return The angles. `out_of_reach`: an arm does not reach @p p. `outside_limits`: an angle is
     *         outside its motor's limits. `invalid`: not valid(), or @p p is not finite.
     */
    [[nodiscard]] constexpr JointSolution<2, T> inverse(const Vec2<T>& p, const FiveBarElbows& elbows = {}) const {
        if (!valid_ || !damp::isfinite(p[0]) || !damp::isfinite(p[1])) {
            return {};
        }
        const Vec2<T> pl = base_left();
        const Vec2<T> pr = base_right();
        const auto    left = circles_meet(pl, g_.proximal, p, g_.distal, elbows.left == Elbow::Out);
        const auto    right = circles_meet(pr, g_.proximal, p, g_.distal, elbows.right != Elbow::Out);
        if (!left || !right) {
            return {.status = SolutionStatus::out_of_reach};
        }
        const Vec2<T> angles{
            near_limits(damp::atan2(left.values[1] - pl[1], left.values[0] - pl[0]), 0),
            near_limits(damp::atan2(right.values[1] - pr[1], right.values[0] - pr[0]), 1),
        };
        return {.values = {angles[0], angles[1]}, .status = g_.limits.contains(angles) ? SolutionStatus::ok : SolutionStatus::outside_limits};
    }

    /**
     * @brief Returns the end-effector's position at the two motor angles {left, right} [rad].
     *
     * Places the elbows from the proximal links, then intersects the two distal
     * circles (both radius `distal`).
     *
     * @param angles   Motor angles, limits not read
     * @param assembly Which of the two intersections
     * @return The end-effector. `out_of_reach`: the linkage does not close. `invalid`: not
     *         valid(), or an angle is not finite.
     */
    [[nodiscard]] constexpr Solution<Vec2<T>, T> forward(const damp::array<T, 2>& angles, Assembly assembly = Assembly::Up) const {
        return linkage(angles, assembly).tool;
    }

    /**
     * @brief Returns the Jacobian J at two motor angles: the end-effector's velocity is J·θ̇.
     *
     * From the loop constraints `‖P − Eᵢ‖ = distal`: `A·Ṗ = B·θ̇` with rows of `A`
     * the distal-link directions `(P − Eᵢ)ᵀ` and `B` diagonal, so `J = A⁻¹B`. A
     * near-singular `A` (aligned distal links) is the parallel singularity: the
     * result is then ill-conditioned, or zero where |det A| is rounding, and
     * @ref near_singular reports it. Zero where the linkage does not close, too.
     */
    [[nodiscard]] constexpr Matrix<2, 2, T> jacobian(const damp::array<T, 2>& angles, Assembly assembly = Assembly::Up) const {
        Matrix<2, 2, T> J{};
        const Linkage   at = linkage(angles, assembly);
        const T         det = at.det();
        if (!at.tool || !(damp::abs(det) > T{64} * eps<T>() * g_.distal * g_.distal)) {
            return J;
        }
        // Bᵢᵢ = (P−Eᵢ)·(Eᵢ's velocity per θ̇ᵢ), the proximal link turned a quarter turn.
        const T inv = T{1} / det;
        const T b1 = inv * ((at.left.distal[1] * at.left.proximal[0]) - (at.left.distal[0] * at.left.proximal[1]));
        const T b2 = inv * ((at.right.distal[1] * at.right.proximal[0]) - (at.right.distal[0] * at.right.proximal[1]));
        // J = A⁻¹·B, with A⁻¹ = (1/det)·[[d2y, −d1y], [−d2x, d1x]].
        J(0, 0) = at.right.distal[1] * b1;
        J(0, 1) = -at.left.distal[1] * b2;
        J(1, 0) = -at.right.distal[0] * b1;
        J(1, 1) = at.left.distal[0] * b2;
        return J;
    }

    /**
     * @brief Returns true near a parallel singularity, where the distal links align, or where the linkage does not close.
     *
     * Tests the sine of the angle between the two distal links, |det A| / distal², against
     * @p threshold, so it does not depend on the length unit.
     *
     * @param angles    Motor angles {left, right} [rad]
     * @param assembly  Which of the two intersections, as in forward and jacobian
     * @param threshold On the sine (default √ε)
     */
    [[nodiscard]] constexpr bool near_singular(const damp::array<T, 2>& angles, Assembly assembly = Assembly::Up, T threshold = damp::sqrt(damp::eps<T>())) const {
        const Linkage at = linkage(angles, assembly);
        return !damp::isfinite(threshold) || !at.tool || damp::abs(at.det()) < threshold * g_.distal * g_.distal;
    }

private:
    /** @brief One arm's two links as vectors: pivot → elbow, and elbow → end-effector. */
    struct Arm {
        Vec2<T> proximal{}; ///< Elbow less pivot
        Vec2<T> distal{};   ///< End-effector less elbow
    };

    /** @brief The linkage at some motor angles. */
    struct Linkage {
        Solution<Vec2<T>, T> tool{}; ///< The end-effector, and whether the linkage closes
        Arm                  left{};
        Arm                  right{};

        /** @brief Cross product of the distal links: 0 where they are aligned. */
        [[nodiscard]] constexpr T det() const { return (left.distal[0] * right.distal[1]) - (left.distal[1] * right.distal[0]); }
    };

    [[nodiscard]] constexpr Linkage linkage(const damp::array<T, 2>& angles, Assembly assembly) const {
        Linkage out{};
        if (!valid_ || !damp::isfinite(angles[0]) || !damp::isfinite(angles[1])) {
            return out;
        }
        const auto [s1, c1] = damp::sincos(angles[0]);
        const auto [s2, c2] = damp::sincos(angles[1]);
        out.left.proximal = Vec2<T>{g_.proximal * c1, g_.proximal * s1};
        out.right.proximal = Vec2<T>{g_.proximal * c2, g_.proximal * s2};
        const Vec2<T> e1 = base_left() + out.left.proximal;
        const Vec2<T> e2 = base_right() + out.right.proximal;
        out.tool = circles_meet(e1, g_.distal, e2, g_.distal, assembly == Assembly::Up);
        if (out.tool) {
            out.left.distal = out.tool.values - e1;
            out.right.distal = out.tool.values - e2;
        }
        return out;
    }

    /** @brief @p angle, in [−π, π], as the same angle within half a turn of the middle of motor @p i's limits where it has both. */
    [[nodiscard]] constexpr T near_limits(T angle, size_t i) const {
        constexpr T unbounded = damp::numeric_limits<T>::max() / T{4};
        const T     lo = g_.limits.lower[i];
        const T     hi = g_.limits.upper[i];
        if (lo <= -unbounded || hi >= unbounded) {
            return angle;
        }
        const T middle = lo + ((hi - lo) / T{2});
        return middle + damp::wrap_pi(angle - middle);
    }

    /** @brief The point at @p ra from @p a and @p rb from @p b, on the left of the line from a to b or on its right; out_of_reach where there is none. */
    [[nodiscard]] static constexpr Solution<Vec2<T>, T> circles_meet(const Vec2<T>& a, T ra, const Vec2<T>& b, T rb, bool on_left) {
        const T dx = b[0] - a[0];
        const T dy = b[1] - a[1];
        const T dist2 = (dx * dx) + (dy * dy);
        const T dist = damp::sqrt(dist2);
        if (!damp::finite_positive(dist) || dist > ra + rb || dist < damp::abs(ra - rb)) {
            return {.status = SolutionStatus::out_of_reach};
        }
        const T inv = T{1} / dist;
        const T ux = dx * inv;
        const T uy = dy * inv;
        const T along = ((ra * ra) - (rb * rb) + dist2) * (T{0.5} * inv);
        const T h = damp::sqrt(damp::max((ra * ra) - (along * along), T{0}));
        const T across = on_left ? h : -h;
        return {.values = Vec2<T>{a[0] + (along * ux) - (across * uy), a[1] + (along * uy) + (across * ux)}, .status = SolutionStatus::ok};
    }

    FiveBarGeometry<T> g_{};
    bool               valid_{false}; ///< From a successful design
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Designs a five-bar linkage from its geometry, checked for FiveBar to run.
 * @param geometry The linkage and its motors' limits
 * @return FiveBarResult
 *
 * @par Errors
 * - `invalid_parameter`: a length that is not finite and positive, limits that are not a box, or
 *   motors so far apart that no point is in reach of both arms.
 */
template<typename T>
[[nodiscard]] constexpr FiveBarResult<T> five_bar(const kinematics::FiveBarGeometry<T>& geometry) {
    FiveBarResult<T> result{};
    result.geometry = geometry;
    const bool closes = geometry.valid() && geometry.base_separation < T{2} * (geometry.proximal + geometry.distal);
    return detail::set_status(result, closes ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @brief Designs a series SCARA (RRPR) as a chain of four joints, for SerialArm to run.
 *
 * Designs a series SCARA (RRPR) from its link lengths, as a chain of four joints for SerialArm to run.
 *
 * Two parallel vertical revolute axes (planar X/Y reach), a vertical prismatic Z with a stroke of
 * `[0, z_stroke]`, and a revolute wrist. Solve its inverse on TaskAxes::position_yaw.
 *
 * @code
 * constexpr kinematics::SerialArm arm{design::scara_arm(
 *     kinematics::ScaraGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15})};
 * @endcode
 *
 * @param g The links, the stroke, and the revolute joints' limit
 * @return SerialArmResult for SerialArm
 *
 * @par Errors
 * - `invalid_parameter`: a link or a stroke that is not positive, or a value that is not finite.
 */
template<typename T>
[[nodiscard]] constexpr SerialArmResult<4, T> scara_arm(const kinematics::ScaraGeometry<T>& g) {
    if (!damp::finite_positive(g.link1) || !damp::finite_positive(g.link2) || !damp::finite_positive(g.z_stroke)) {
        return detail::refused<SerialArmResult<4, T>>(DesignStatus::invalid_parameter);
    }
    kinematics::DhChain<4, T> c{};
    //                a       alpha  d            θ_off  lower         upper        type
    c.joints[0] = {g.link1, T{0}, g.base_height, T{0}, -g.joint_limit, g.joint_limit, kinematics::JointType::Revolute};
    c.joints[1] = {g.link2, T{0}, T{0}, T{0}, -g.joint_limit, g.joint_limit, kinematics::JointType::Revolute};
    c.joints[2] = {T{0}, T{0}, T{0}, T{0}, T{0}, g.z_stroke, kinematics::JointType::Prismatic};
    c.joints[3] = {T{0}, T{0}, g.tool, T{0}, -g.joint_limit, g.joint_limit, kinematics::JointType::Revolute};
    return serial_arm(c);
}

} // namespace damp::design

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file delta.hpp
 * @brief Solves the two delta robots: `RotaryDelta`, driven by three servos, and `LinearDelta`, by three carriages.
 *
 * Three arms hold the platform level at a point below the base. Both maps are in closed form, and either may
 * have no solution. The platform is below the base (z < 0) on a rotary delta, and below the carriages on a linear one.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/detail/shared.hpp"
#include "damp/kinematics/solution.hpp" // IWYU pragma: export (what inverse and forward return)
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::detail {

/** @brief How much farther out a rotary delta's base joints are than its platform's: the difference of two triangles' inradii, from their sides. */
template<typename T>
[[nodiscard]] constexpr T delta_inset(T base_side, T effector_side) {
    return (base_side - effector_side) * (damp::numbers::inv_sqrt3_v<T> / T{2});
}

} // namespace damp::detail

namespace damp::design::detail {
using ::damp::detail::delta_inset;
} // namespace damp::design::detail

namespace damp::kinematics {

namespace detail {

using ::damp::detail::delta_inset;

/** @brief Horizontal unit vector of arm @p i of a delta: −90°, 30°, 150°. A linear delta's towers stand opposite. */
template<typename T>
[[nodiscard]] constexpr Vec2<T> delta_arm(size_t i) {
    constexpr T c30 = damp::numbers::sqrt3_v<T> / T{2};
    if (i == 0) {
        return Vec2<T>{T{0}, T{-1}};
    }
    return Vec2<T>{(i == 1) ? c30 : -c30, T{0.5}};
}

} // namespace detail

/**
 * @brief Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct RotaryDeltaGeometry {
    T            base_side{};     ///< Side of the triangle whose sides hold the servo axes, > 0
    T            effector_side{}; ///< The same triangle's side on the platform, > 0
    T            upper_arm{};     ///< Servo axis to elbow, > 0
    T            forearm{};       ///< Elbow to platform, > 0
    Bounds<1, T> limits{};        ///< Every servo's angle, from the horizontal, positive down [rad] (default none)

    /** @brief Returns true when all four lengths are finite and positive and the limits are a box. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(base_side) && damp::finite_positive(effector_side)
            && damp::finite_positive(upper_arm) && damp::finite_positive(forearm) && limits.valid();
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr RotaryDeltaGeometry<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Holds a checked rotary delta, for RotaryDelta.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] RotaryDeltaResult {
    kinematics::RotaryDeltaGeometry<T> geometry{};                          ///< The robot
    bool                               success{false};                      ///< status == DesignStatus::ok
    DesignStatus                       status{DesignStatus::not_converged}; ///< ok, or invalid_parameter

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr RotaryDeltaResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design

namespace damp::kinematics {

/**
 * @brief Maps a rotary delta's three servo angles to its platform's position, and back.
 *
 * A servo's angle is from the horizontal, positive down, and the platform is below the base (z < 0). The arms point
 * along −90°, 30°, and 150° in the plane of the base. Of an arm's two solutions the inverse returns the one with
 * the elbow outward, and of the forward map's two points it returns the lower.
 *
 * @tparam T Scalar type
 *
 * @par Algorithm
 * In the inverse, the elbow of arm i is at @f$ (R_b + r_f\cos\theta)\,u_i - r_f\sin\theta\,\hat z @f$, with
 * @f$ R_b = f/(2\sqrt3) @f$ the base triangle's inradius and @f$ u_i @f$ the arm's direction. The length of the
 * forearm to the platform's joint gives one equation @f$ p\cos\theta - h\sin\theta = K @f$ per arm. In the
 * forward map the platform is on three spheres about the shifted elbows.
 *
 * @see "Conception d'un robot parallèle rapide à 4 degrés de liberté" (Clavel, 1991), EPFL PhD thesis
 * @see "The Delta Parallel Robot: Kinematics Solutions" (Williams, 2016), three-sphere intersection
 */
template<typename T = float>
class RotaryDelta {
public:
    /** @brief Constructs a robot with no geometry, which is not valid(). */
    constexpr RotaryDelta() = default;

    /** @brief Constructs it from its design. A failed one does not compile when constant-evaluated, and is not valid() at run time. */
    constexpr explicit RotaryDelta(const design::RotaryDeltaResult<T>& design)
        : g_(design.geometry), inset_(detail::delta_inset(design.geometry.base_side, design.geometry.effector_side)), valid_(detail::design_runs(design.success, design.status, design.geometry.valid())) {}

    /** @brief Returns true when the robot was built from a successful design. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the geometry. */
    [[nodiscard]] constexpr const RotaryDeltaGeometry<T>& geometry() const { return g_; }

    /** @brief Returns every servo's limits [rad]. */
    [[nodiscard]] constexpr const Bounds<1, T>& limits() const { return g_.limits; }

    /**
     * @brief Returns the three servo angles [rad] that put the platform at a point.
     * @return The angles. `out_of_reach`: an arm does not reach @p p. `outside_limits`: an angle is
     *         outside its servo's limits. `invalid`: not valid(), or @p p is not finite.
     */
    [[nodiscard]] constexpr JointSolution<3, T> inverse(const Vec3<T>& p) const {
        if (!valid_ || !detail::all_finite(p)) {
            return {};
        }
        JointSolution<3, T> out{.status = SolutionStatus::ok};
        for (size_t i = 0; i < 3; ++i) {
            const damp::optional<T> angle = arm_angle(i, p);
            if (!angle) {
                return {.status = SolutionStatus::out_of_reach};
            }
            out.values[i] = angle.value();
            out.status = g_.limits.contains(angle.value()) ? out.status : SolutionStatus::outside_limits;
        }
        return out;
    }

    /**
     * @brief Returns the platform's position at three servo angles [rad].
     * @return The position. `out_of_reach`: the forearms do not meet, or meet in more than two
     *         points. `invalid`: not valid(), or an angle is not finite. The limits are not read.
     */
    [[nodiscard]] constexpr Solution<Vec3<T>, T> forward(const damp::array<T, 3>& angles) const {
        if (!valid_ || !detail::all_finite(angles)) {
            return {};
        }
        damp::array<Vec3<T>, 3> c{};
        for (size_t i = 0; i < 3; ++i) {
            const auto u = detail::delta_arm<T>(i);
            const auto [sin_a, cos_a] = damp::sincos(angles[i]);
            const T radial = inset_ + (g_.upper_arm * cos_a);
            c[i] = Vec3<T>{radial * u[0], radial * u[1], -g_.upper_arm * sin_a};
        }
        // Frame of the three centres: ex along C₁C₂, ey in their plane, ez normal. Centres closer to
        // coincident or collinear than rounding leave no plane to mirror in.
        const T       rounding = T{64} * eps<T>() * (g_.upper_arm + damp::abs(inset_));
        const Vec3<T> d21 = c[1] - c[0];
        const Vec3<T> d31 = c[2] - c[0];
        const T       d = d21.norm();
        if (!(d > rounding)) {
            return {.status = SolutionStatus::out_of_reach}; // coincident centres
        }
        const Vec3<T> ex = d21 / d;
        const T       i_x = dot(ex, d31);
        const Vec3<T> ey_raw = d31 - (ex * i_x);
        const T       j_y = ey_raw.norm();
        if (!(j_y > rounding)) {
            return {.status = SolutionStatus::out_of_reach}; // collinear centres
        }
        const Vec3<T> ey = ey_raw / j_y;
        const Vec3<T> ez = ex.cross(ey);
        // Equal radii: the meeting points sit at x = d/2, y from the third sphere.
        const T px = d / T{2};
        const T py = ((i_x * i_x) + (j_y * j_y) - (i_x * d)) / (T{2} * j_y);
        const T pz2 = (g_.forearm * g_.forearm) - (px * px) - (py * py);
        if (!damp::finite_non_negative(pz2)) {
            return {.status = SolutionStatus::out_of_reach}; // the spheres do not meet
        }
        const Vec3<T> mid = c[0] + (ex * px) + (ey * py);
        const Vec3<T> off = ez * damp::sqrt(pz2);
        const Vec3<T> p = (off[2] > T{0}) ? Vec3<T>(mid - off) : Vec3<T>(mid + off); // the lower point
        return {.values = p, .status = SolutionStatus::ok};
    }

private:
    /** @brief Servo angle of arm @p i for platform center @p at; none when out of reach. */
    [[nodiscard]] constexpr damp::optional<T> arm_angle(size_t i, const Vec3<T>& at) const {
        const auto u = detail::delta_arm<T>(i);
        const T    p = (at[0] * u[0]) + (at[1] * u[1]) - inset_; // along the arm, from the base joint
        const T    q = (at[1] * u[0]) - (at[0] * u[1]);          // across the arm's plane
        const T    h = at[2];
        const T    K = ((p * p) + (q * q) + (h * h) + (g_.upper_arm * g_.upper_arm) - (g_.forearm * g_.forearm)) / (T{2} * g_.upper_arm);
        const T    rho2 = (p * p) + (h * h);
        const T    slack2 = rho2 - (K * K);
        if (!damp::finite_positive(rho2) || !damp::finite_non_negative(slack2)) {
            return damp::nullopt;
        }
        // p cos θ − h sin θ = ρ cos(θ + ψ), ψ = atan2(h, p): θ = −ψ ± φ, φ = atan2(√slack², K).
        // The elbow's reach along the arm, r_f cos θ, is larger for −ψ + φ when h ≥ 0.
        const T psi = damp::atan2(h, p);
        const T phi = damp::atan2(damp::sqrt(slack2), K);
        return damp::wrap_pi((h >= T{0}) ? (phi - psi) : (-psi - phi));
    }

    RotaryDeltaGeometry<T> g_{};
    T                      inset_{};      ///< R_b − R_e, the base joints' inradius less the platform joints'
    bool                   valid_{false}; ///< From a successful design
};

/**
 * @brief Describes a linear delta: its towers, its platform, its rods, and the carriages' limits.
 * @tparam T Scalar type
 */
template<typename T = double>
struct LinearDeltaGeometry {
    T            base_radius{};     ///< Radius of the circle of the towers, > 0
    T            effector_radius{}; ///< Radius of the circle of the platform's joints, ≥ 0
    T            rod_length{};      ///< Carriage to platform, > 0
    Bounds<1, T> limits{};          ///< Every carriage's height (default none)

    /** @brief Returns true when base_radius and rod_length are positive, effector_radius is not negative, all are finite, and the limits are a box. */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(base_radius) && damp::finite_non_negative(effector_radius)
            && damp::finite_positive(rod_length) && limits.valid();
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr LinearDeltaGeometry<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Holds a checked linear delta, for LinearDelta.
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] LinearDeltaResult {
    kinematics::LinearDeltaGeometry<T> geometry{};                          ///< The robot
    bool                               success{false};                      ///< status == DesignStatus::ok
    DesignStatus                       status{DesignStatus::not_converged}; ///< ok, or invalid_parameter

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr LinearDeltaResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design

namespace damp::kinematics {

/**
 * @brief Maps a linear delta's three carriage heights to its platform's position, and back.
 * @tparam T Scalar type
 */
template<typename T = float>
class LinearDelta {
public:
    /** @brief Constructs a robot with no geometry, which is not valid(). */
    constexpr LinearDelta() = default;

    /** @brief Constructs it from its design. A failed one does not compile when constant-evaluated, and is not valid() at run time. */
    constexpr explicit LinearDelta(const design::LinearDeltaResult<T>& design)
        : g_(design.geometry), radius_(design.geometry.base_radius - design.geometry.effector_radius), valid_(detail::design_runs(design.success, design.status, design.geometry.valid())) {}

    /** @brief Returns true when the robot was built from a successful design. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the geometry. */
    [[nodiscard]] constexpr const LinearDeltaGeometry<T>& geometry() const { return g_; }

    /** @brief Returns every carriage's limits. */
    [[nodiscard]] constexpr const Bounds<1, T>& limits() const { return g_.limits; }

    /**
     * @brief Returns the three carriage heights that put the platform at a point.
     * @return The heights. `out_of_reach`: a rod does not reach @p p. `outside_limits`: a height is
     *         outside its carriage's limits. `invalid`: not valid(), or @p p is not finite.
     */
    [[nodiscard]] constexpr JointSolution<3, T> inverse(const Vec3<T>& p) const {
        if (!valid_ || !detail::all_finite(p)) {
            return {};
        }
        JointSolution<3, T> out{.status = SolutionStatus::ok};
        for (size_t i = 0; i < 3; ++i) {
            const Vec2<T> at = tower(i);
            const T       dx = p[0] - at[0];
            const T       dy = p[1] - at[1];
            const T       rem = (g_.rod_length * g_.rod_length) - ((dx * dx) + (dy * dy));
            if (!damp::finite_non_negative(rem)) {
                return {.status = SolutionStatus::out_of_reach};
            }
            out.values[i] = p[2] + damp::sqrt(rem); // carriage above the joint
            out.status = g_.limits.contains(out.values[i]) ? out.status : SolutionStatus::outside_limits;
        }
        return out;
    }

    /**
     * @brief Returns the platform's position at three carriage heights, below the carriages.
     * @return The position. `out_of_reach`: the rods do not meet. `invalid`: not valid(), or a height
     *         is not finite. The limits are not read.
     */
    [[nodiscard]] constexpr Solution<Vec3<T>, T> forward(const damp::array<T, 3>& heights) const {
        if (!valid_ || !detail::all_finite(heights)) {
            return {};
        }
        // Virtual sphere centers (carriage shifted in by the effector radius), their heights from the
        // first carriage's: squares of the heights as given would cancel in the quadratic.
        damp::array<Vec3<T>, 3> center{};
        for (size_t i = 0; i < 3; ++i) {
            const Vec2<T> at = tower(i);
            center[i] = Vec3<T>{at[0], at[1], heights[i] - heights[0]};
        }
        auto out = trilaterate(center[0], center[1], center[2], g_.rod_length);
        out.values[2] += out ? heights[0] : T{0};
        return out;
    }

private:
    /** @brief Tower @p i, shifted in by the effector radius: 90°, 210°, 330°. */
    [[nodiscard]] constexpr Vec2<T> tower(size_t i) const { return detail::delta_arm<T>(i) * -radius_; }

    // Intersect three equal-radius spheres; pick the lower-z solution.
    [[nodiscard]] static constexpr Solution<Vec3<T>, T> trilaterate(const Vec3<T>& s0, const Vec3<T>& s1, const Vec3<T>& s2, T L) {
        // Pairwise subtraction -> two planes: P·(sj-s0) = (|sj|²-|s0|²)/2.
        const T dx1 = s1[0] - s0[0];
        const T dy1 = s1[1] - s0[1];
        const T dz1 = s1[2] - s0[2];

        const T dx2 = s2[0] - s0[0];
        const T dy2 = s2[1] - s0[1];
        const T dz2 = s2[2] - s0[2];

        const T n0 = (s0[0] * s0[0]) + (s0[1] * s0[1]) + (s0[2] * s0[2]);
        const T n1 = (s1[0] * s1[0]) + (s1[1] * s1[1]) + (s1[2] * s1[2]);
        const T n2 = (s2[0] * s2[0]) + (s2[1] * s2[1]) + (s2[2] * s2[2]);

        const T k1 = (n1 - n0) / T{2};
        const T k2 = (n2 - n0) / T{2};
        const T det = (dx1 * dy2) - (dy1 * dx2);
        if (!damp::finite_positive(det)) {
            return {.status = SolutionStatus::out_of_reach}; // equal radii: the virtual towers coincide (det = (3√3/2)·rv², a sum of like signs)
        }

        // Solve x, y as affine functions of z: x = px + qx·z, y = py + qy·z.
        const T px = ((dy2 * k1) - (dy1 * k2)) / det;
        const T qx = ((dy1 * dz2) - (dy2 * dz1)) / det;

        const T py = ((dx1 * k2) - (dx2 * k1)) / det;
        const T qy = ((dx2 * dz1) - (dx1 * dz2)) / det;

        // Substitute into sphere 0: A·z² + B·z + C = 0.
        const T ex = px - s0[0];
        const T ey = py - s0[1];

        const T A = (qx * qx) + (qy * qy) + T{1};
        const T B = T{2} * (((ex * qx) + (ey * qy)) - s0[2]);
        const T C = ((ex * ex) + (ey * ey) + (s0[2] * s0[2])) - (L * L);

        const T disc = (B * B) - (T{4} * A * C);
        if (!damp::finite_positive(A) || !damp::finite_non_negative(disc)) {
            return {.status = SolutionStatus::out_of_reach};
        }

        const T z = -(B + damp::sqrt(disc)) / (T{2} * A); // lower root
        return {.values = Vec3<T>{px + (qx * z), py + (qy * z), z}, .status = SolutionStatus::ok};
    }

    LinearDeltaGeometry<T> g_{};
    T                      radius_{};     ///< Tower radius less the effector's
    bool                   valid_{false}; ///< From a successful design
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Designs the robot from its geometry.
 *
 * Designs a rotary delta, three arms driven by servos, checked to have points that all three reach.
 *
 * @code
 * constexpr kinematics::RotaryDelta robot{design::rotary_delta(kinematics::RotaryDeltaGeometry{
 *     .base_side = 200.0, .effector_side = 80.0, .upper_arm = 80.0, .forearm = 280.0, .limits = {.lower = -0.5, .upper = 1.6}})};
 * if (const auto servos = robot.inverse({10.0, 0.0, -250.0})) { drive(servos.values); }
 * @endcode
 *
 * @param geometry The robot and its servos' limits
 * @return The robot, a @ref RotaryDeltaResult for a kinematics::RotaryDelta to run.
 *
 * @par Errors
 * - `invalid_parameter`: a length that is not finite and positive, limits that are not a box, or
 *   arms so short that no point is in reach of all three.
 */
template<typename T>
[[nodiscard]] constexpr RotaryDeltaResult<T> rotary_delta(const kinematics::RotaryDeltaGeometry<T>& geometry) {
    RotaryDeltaResult<T> result{};
    result.geometry = geometry;
    // The platform's center is in reach of three arms 120° apart only where the axis is.
    const bool closes = geometry.valid() && damp::abs(detail::delta_inset(geometry.base_side, geometry.effector_side)) < geometry.upper_arm + geometry.forearm;
    return detail::set_status(result, closes ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @brief Designs the robot from its geometry.
 *
 * Designs a linear delta, three rods on vertical carriages, checked to have points that all three reach.
 *
 * @code
 * constexpr kinematics::LinearDelta robot{design::linear_delta(kinematics::LinearDeltaGeometry{
 *     .base_radius = 120.0, .effector_radius = 30.0, .rod_length = 250.0, .limits = {.lower = 0.0, .upper = 600.0}})};
 * @endcode
 *
 * @param geometry The robot and its carriages' limits
 * @return The robot, a @ref LinearDeltaResult for a kinematics::LinearDelta to run.
 *
 * @par Errors
 * - `invalid_parameter`: a length that is not finite and positive (effector_radius may be 0), limits
 *   that are not a box, equal base and effector radii, whose rods are parallel and hold no position,
 *   or rods so short that no point is in reach of all three.
 */
template<typename T>
[[nodiscard]] constexpr LinearDeltaResult<T> linear_delta(const kinematics::LinearDeltaGeometry<T>& geometry) {
    LinearDeltaResult<T> result{};
    result.geometry = geometry;
    const T    radius = damp::abs(geometry.base_radius - geometry.effector_radius);
    const bool closes = geometry.valid() && radius > T{64} * eps<T>() * geometry.base_radius && radius < geometry.rod_length;
    return detail::set_status(result, closes ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

} // namespace damp::design

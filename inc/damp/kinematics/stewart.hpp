// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file stewart.hpp
 * @brief Solves the kinematics of a Gough–Stewart platform: six legs to a pose, and back.
 *
 * Closed-form inverse and iterative forward kinematics for the six-leg
 * parallel manipulator behind motion-cueing rigs (flight/driving simulators),
 * hexapod fixtures, and precision pointing/isolation stages. Given a desired
 * platform pose the inverse map yields the six actuator lengths the controllers
 * drive; it is the geometric layer that turns a 6-DOF motion-cueing trajectory
 * into per-leg setpoints.
 *
 * Fits the three-tier pattern: a constexpr design::stewart stage
 * validates the geometry and precomputes the fixed base/platform anchor tables,
 * and an allocation-free StewartPlatform runtime evaluates the per-tick
 * kinematics. Embeddable via @c motion_pack.hpp.
 *
 * Inverse (closed-form, the hot path). With pose `(t ∈ ℝ³, R ∈ SO(3))` the
 * length of leg `i` is `Lᵢ = ‖ t + R·pᵢ − bᵢ ‖`, where `bᵢ` is the fixed base
 * anchor and `pᵢ` the platform anchor in the moving frame. The unit leg vector
 * `ûᵢ = (t + R·pᵢ − bᵢ)/Lᵢ` feeds the actuator Jacobian.
 *
 * Forward (iterative). No closed form exists for the general Gough–Stewart
 * platform; pose is recovered from six measured leg lengths by Newton–Raphson on
 * the 6×6 actuator Jacobian `J` (rows `ûᵢᵀ·[I, −[R·pᵢ]ₓ]`), reusing
 * mat::solve, warm-started from the previous solved pose.
 *
 * @see "A Platform with Six Degrees of Freedom" (Stewart, 1965), Proc. IMechE,
 *      https://doi.org/10.1243/PIME_PROC_1965_180_029_02
 * @see "Parallel Robots" (Merlet, 2006), 2nd ed., Springer (forward kinematics, singularity analysis).
 * @see "The Stewart Platform Manipulator: A Review" (Dasgupta & Mruthyunjaya, 2000), Mech. Mach. Theory 35(1),
 *      https://doi.org/10.1016/S0094-114X(99)00006-3
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/pose.hpp"     // Pose, Translation3, Vec3
#include "damp/kinematics/solution.hpp" // IWYU pragma: export (what inverse and forward return)
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"        // damp::sin, cos, sqrt, abs, isfinite
#include "damp/matrix/functions.hpp" // mat::det
#include "damp/matrix/matrix.hpp"    // Matrix, Mat3
#include "damp/matrix/solve.hpp"     // mat::solve
#include "damp/toolbox/bounds.hpp"

namespace damp::kinematics {

/** @brief Gives the number of legs of a Gough–Stewart platform. */
inline constexpr size_t kStewartLegs = 6;

/**
 * @brief Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits.
 *
 * `base[i]` is expressed in the fixed (world) frame; `platform[i]` in the moving
 * platform frame. Every leg's installed length must stay within @ref limits.
 * `home_height` is the platform-origin z at the neutral pose, used
 * by design::stewart to check the home pose is reachable.
 *
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct StewartGeometry {
    damp::array<Vec3<T>, kStewartLegs> base{};     ///< fixed base anchors bᵢ (world frame)
    damp::array<Vec3<T>, kStewartLegs> platform{}; ///< platform anchors pᵢ (moving frame)

    Bounds<1, T> limits{};      ///< a leg's shortest and longest installed length, ≥ 0: yours to give
    T            home_height{}; ///< platform-origin z at the neutral pose

    /** @brief Returns true when the geometry is finite, the limits run from 0 up with some travel, and no two anchors coincide. */
    [[nodiscard]] constexpr bool valid() const {
        if (!limits.valid() || limits.lower[0] < T{0} || !(limits.upper[0] > limits.lower[0]) || !damp::isfinite(home_height)) {
            return false;
        }
        for (size_t i = 0; i < kStewartLegs; ++i) {
            if (!detail::all_finite(base[i]) || !detail::all_finite(platform[i])) {
                return false;
            }
        }
        // Anchors must not be coincident within a ring (degenerate geometry).
        for (size_t i = 0; i < kStewartLegs; ++i) {
            for (size_t j = i + 1; j < kStewartLegs; ++j) {
                if (!damp::finite_positive((base[i] - base[j]).norm())) {
                    return false;
                }
                if (!damp::finite_positive((platform[i] - platform[j]).norm())) {
                    return false;
                }
            }
        }
        return true;
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr StewartGeometry<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Describes the common symmetric hexagonal rig, for design::stewart_symmetric.
 *
 * Six base anchors on one circle and six platform anchors on another, each in three pairs
 * 120° apart whose two anchors straddle the pair's direction by ± the half-angle.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct SymmetricStewartGeometry {
    T            base_radius{};         ///< Base anchor circle's radius, > 0
    T            platform_radius{};     ///< Platform anchor circle's radius, > 0
    T            base_half_angle{};     ///< Half the angle between the anchors of a base pair [rad]
    T            platform_half_angle{}; ///< Half the angle between the anchors of a platform pair [rad]
    T            home_height{};         ///< Platform-origin z at the neutral pose
    Bounds<1, T> limits{};              ///< A leg's shortest and longest installed length, ≥ 0: yours to give
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Holds a checked Stewart platform, for StewartPlatform.
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct [[nodiscard]] StewartResult {
    kinematics::StewartGeometry<T> geometry{};                          ///< the validated rig geometry
    bool                           success{false};                      ///< status == DesignStatus::ok
    DesignStatus                   status{DesignStatus::not_converged}; ///< ok; invalid_parameter (geometry, home outside the legs' limits) or singular (home Jacobian)

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr StewartResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::design

namespace damp::kinematics {

/**
 * @brief Maps a Stewart platform's pose to its six leg lengths, and back.
 *
 * Built from its design, design::stewart or design::stewart_symmetric.
 * `inverse(pose)` runs every control tick; `forward(lengths, guess)` is the
 * optional feedback path when leg encoders are present. Allocation-free and
 * constexpr-constructible.
 *
 * Example:
 * @code
 * constexpr auto kRig = design::stewart_symmetric(kinematics::SymmetricStewartGeometry{
 *     .base_radius = 1.0, .platform_radius = 0.5, .base_half_angle = 0.25, .platform_half_angle = 0.55,
 *     .home_height = 1.2, .limits = {.lower = 0.8, .upper = 1.8}});
 * constexpr kinematics::StewartPlatform rig{kRig};
 *
 * const auto legs = rig.inverse({.translation = {0.05, 0.0, 1.25}});
 * if (legs) { drive(legs.values); }
 * @endcode
 *
 * @tparam T Scalar type (floating point)
 */
template<typename T = float>
class StewartPlatform {
public:
    /** @brief Constructs a platform with no geometry, which is not valid(). */
    constexpr StewartPlatform() = default;

    /** @brief Constructs it from its design. A failed one does not compile when constant-evaluated, and is not valid() at run time. */
    constexpr explicit StewartPlatform(const design::StewartResult<T>& design)
        : g_(design.geometry), valid_(detail::design_runs(design.success, design.status, design.geometry.valid())) {}

    /** @brief Returns true when the platform was built from a successful design. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns the geometry. */
    [[nodiscard]] constexpr const StewartGeometry<T>& geometry() const { return g_; }

    /** @brief Returns every leg's shortest and longest installed length. */
    [[nodiscard]] constexpr const Bounds<1, T>& limits() const { return g_.limits; }

    /**
     * @brief Returns the six leg lengths at a pose.
     * @return The lengths. `outside_limits`: a leg is shorter or longer than its limits.
     *         `invalid`: not valid(), or @p pose is not finite.
     */
    [[nodiscard]] constexpr JointSolution<kStewartLegs, T> inverse(const Pose<T>& pose) const {
        if (!valid_ || !detail::pose_finite(pose)) {
            return {};
        }
        const Legs legs = legs_at(pose);
        bool       inside = true;
        for (const T length : legs.length) {
            inside = inside && damp::isfinite(length) && g_.limits.contains(length);
        }
        return {.values = legs.length, .status = inside ? SolutionStatus::ok : SolutionStatus::outside_limits};
    }

    /**
     * @brief Returns the Jacobian at a pose: the platform's velocity to the legs' rates.
     *
     * Maps a spatial platform twist `[v; ω]` (world frame) to leg-length rates
     * `L̇ = J·[v; ω]`. The first three columns of each row are `ûᵢ`; the last
     * three are `(R·pᵢ) × ûᵢ`. Used by @ref forward and for singularity checks.
     * Zero for a platform that is not valid().
     */
    [[nodiscard]] constexpr Matrix<kStewartLegs, kStewartLegs, T> jacobian(const Pose<T>& pose) const {
        if (!valid_) {
            return {};
        }
        return jacobian_of(legs_at(pose));
    }

    /**
     * @brief Returns the pose at six measured leg lengths, by Newton's method from a seed.
     *
     * Solves `L(pose) = lengths` from a seed pose (the previous solved pose in a
     * real loop), on a fixed iteration budget.
     *
     * @param lengths   Measured leg lengths, limits not read.
     * @param guess     Seed pose (warm start).
     * @param iters     Maximum Newton iterations.
     * @param tolerance Convergence tolerance on `‖L(pose) − lengths‖`, ≥ 0; 0 (default) takes
     *                  64·ε times the longest leg, the precision of T at the rig's scale. With a
     *                  non-singular Jacobian the residual converges quadratically to
     *                  machine precision in a handful of iterations.
     * @return The pose, and in `residual` the length error it leaves. `not_converged`: the
     *         iterations ran out or the Jacobian was singular, with the best pose found.
     *         `invalid`: not valid(), or an input is not finite.
     */
    [[nodiscard]] constexpr Solution<Pose<T>, T> forward(const damp::array<T, kStewartLegs>& lengths, const Pose<T>& guess, size_t iters = 30, T tolerance = T{0}) const {
        Solution<Pose<T>, T> out{.values = guess};
        if (!valid_ || !detail::pose_finite(guess) || !detail::all_finite(lengths) || !damp::finite_non_negative(tolerance)) {
            return out;
        }
        out.status = SolutionStatus::not_converged;
        const T tol = (tolerance > T{0}) ? tolerance : T{64} * eps<T>() * g_.limits.upper[0];

        Pose<T> pose = guess;
        for (size_t it = 0;; ++it) {
            // Length residual e = L(pose) − L_measured.
            const Legs              legs = legs_at(pose);
            ColVec<kStewartLegs, T> e{};
            for (size_t i = 0; i < kStewartLegs; ++i) {
                e[i] = legs.length[i] - lengths[i];
            }
            const T residual = e.norm();
            if (it == 0 || (damp::isfinite(residual) && residual < out.residual)) { // a Newton step may go uphill: keep the best
                out.values = pose;
                out.residual = residual;
            }
            if (damp::isfinite(residual) && residual <= tol) {
                out.status = SolutionStatus::ok;
                return out;
            }
            if (!damp::isfinite(residual) || it == iters) {
                return out;
            }

            // Newton step: J·δ = e, twist −δ = [v; ω] (world frame).
            const auto step = mat::solve(jacobian_of(legs), e);
            if (!step || !detail::all_finite(step.value())) {
                return out; // singular Jacobian
            }
            const auto& d = step.value();
            apply_twist(pose, Vec3<T>{-d(0, 0), -d(1, 0), -d(2, 0)}, Vec3<T>{-d(3, 0), -d(4, 0), -d(5, 0)});
        }
    }

private:
    /** @brief The six legs at one pose, for the lengths and the Jacobian alike. */
    struct Legs {
        damp::array<Vec3<T>, kStewartLegs> arm{};    ///< R·pᵢ
        damp::array<Vec3<T>, kStewartLegs> leg{};    ///< t + R·pᵢ − bᵢ
        damp::array<T, kStewartLegs>       length{}; ///< Its norm
    };

    [[nodiscard]] constexpr Legs legs_at(const Pose<T>& pose) const {
        Legs out{};
        for (size_t i = 0; i < kStewartLegs; ++i) {
            out.arm[i] = pose.orientation.rotate(g_.platform[i]);
            out.leg[i] = static_cast<const Vec3<T>&>(pose.translation) + out.arm[i] - g_.base[i];
            out.length[i] = out.leg[i].norm();
        }
        return out;
    }

    /** @brief The actuator Jacobian on @p legs; a leg of no length has no direction, and a row of 0. */
    [[nodiscard]] static constexpr Matrix<kStewartLegs, kStewartLegs, T> jacobian_of(const Legs& legs) {
        Matrix<kStewartLegs, kStewartLegs, T> J{};
        for (size_t i = 0; i < kStewartLegs; ++i) {
            if (!damp::finite_positive(legs.length[i])) {
                continue;
            }
            const Vec3<T> along = legs.leg[i] / legs.length[i];
            const Vec3<T> turning = legs.arm[i].cross(along);
            for (size_t c = 0; c < 3; ++c) {
                J(i, c) = along[c];
                J(i, c + 3) = turning[c];
            }
        }
        return J;
    }

    /**
     * @brief Apply a spatial twist increment (world-frame translation @p v + rotation
     * vector @p w) to @p pose.
     */
    static constexpr void apply_twist(Pose<T>& pose, const Vec3<T>& v, const Vec3<T>& w) {
        pose.translation = Translation3<T>(static_cast<const Vec3<T>&>(pose.translation) + v);
        const T angle = w.norm();
        if (damp::finite_positive(angle)) {
            // Build the incremental quaternion exp(½·w) from the rotation vector
            // directly — no optional to unwrap, no separate axis normalization, and
            // exact for the small steps Newton takes near convergence.
            const T half = angle * T{0.5};
            const auto [s_half, c_half] = damp::sincos(half);
            const T             s = s_half / angle; // → ½ as angle → 0
            const Quaternion<T> dq{c_half, s * w[0], s * w[1], s * w[2]};
            // World-frame (spatial) rotation pre-multiplies the orientation.
            pose.orientation = (dq * pose.orientation).normalized();
        }
    }

    StewartGeometry<T> g_{};
    bool               valid_{false}; ///< From a successful design
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Designs a Stewart platform from its geometry, with a home pose inside the legs' limits and not singular.
 *
 * Designs a Stewart platform (a hexapod) from its twelve anchors, checked to stand at its home pose.
 *
 * Checks structural validity (ordered limits, non-degenerate anchors) and
 * that the neutral pose `(t = [0, 0, home_height], R = I)` places every leg
 * inside its limits. The actuator Jacobian at home, its angular columns
 * scaled by the platform radius rₚ = maxᵢ ‖pᵢ‖ so every entry is unitless, must have
 * |det J| above 64·ε times the product of its row norms (Hadamard's bound): a
 * platform hexagon that is a scaled copy of the base with matching vertex order
 * is singular at every pose and is refused.
 *
 * @tparam T Scalar type
 * @param geometry The rig geometry.
 * @return StewartResult for StewartPlatform
 *
 * @par Errors
 * - `invalid_parameter`: a geometry that is not valid(), or a leg outside its limits at home.
 * - `singular`: a home pose the legs do not hold.
 */
template<typename T = double>
[[nodiscard]] constexpr StewartResult<T> stewart(const kinematics::StewartGeometry<T>& geometry) {
    StewartResult<T> cfg{};
    cfg.geometry = geometry;
    if (!geometry.valid()) {
        return detail::set_status(cfg, DesignStatus::invalid_parameter);
    }

    // The runtime's own kinematics at home, on the geometry as it is.
    const kinematics::StewartPlatform<T> rig(detail::set_status(cfg, DesignStatus::ok));
    Pose<T>                              home;
    home.translation = Translation3<T>(T{0}, T{0}, geometry.home_height);
    if (!rig.inverse(home)) {
        return detail::set_status(cfg, DesignStatus::invalid_parameter);
    }

    // Home Jacobian, unitless: angular columns times 1/rₚ.
    T r_p{};
    for (const auto& p : geometry.platform) {
        r_p = damp::max(r_p, p.norm());
    }
    if (!damp::finite_positive(r_p)) {
        return detail::set_status(cfg, DesignStatus::singular);
    }
    auto J = rig.jacobian(home);
    T    hadamard = T{1};
    for (size_t i = 0; i < kinematics::kStewartLegs; ++i) {
        T row2{};
        for (size_t c = 0; c < kinematics::kStewartLegs; ++c) {
            if (c >= 3) {
                J(i, c) /= r_p;
            }
            row2 += J(i, c) * J(i, c);
        }
        hadamard *= damp::sqrt(row2);
    }
    const T    det_j = mat::det(J);
    const bool singular = !damp::isfinite(det_j) || !damp::isfinite(hadamard)
                       || !(damp::abs(det_j) > T{64} * eps<T>() * hadamard);
    return detail::set_status(cfg, singular ? DesignStatus::singular : DesignStatus::ok);
}

/**
 * @brief Designs the common symmetric hexagonal rig from two radii and two half-angles.
 *
 * Designs a Stewart platform of the common symmetric hexagonal kind, its anchors placed from two radii and
 * two half-angles.
 *
 * The base pairs are centred on 0°/120°/240° and the platform pairs on 60°/180°/300°.
 * The two legs of a base pair go to the two platform pairs beside it, one each way
 * round, to the anchor on their side (the classic 6-6 rig): leg 2k from
 * 120°·k − β to 120°·k − 60° + α, leg 2k+1 from 120°·k + β to 120°·k + 60° − α, with β
 * and α the base and platform half-angles. Every leg has the same length at home, and
 * equal half-angles are a sound rig.
 *
 * Half-angles that add up to 60°, or to 60° and a multiple of 180°, are singular and
 * refused: the platform is then a scaled copy of the base, leg for leg. The home
 * Jacobian's determinant times the six leg lengths goes as
 * @f$ \sin^3(\alpha + \beta - 60^\circ) @f$, so keep the sum well away from it: from 30°
 * to 50° that falls 24 times.
 *
 * @tparam T Scalar type
 * @param g The two circles, the half-angles, the home height, and the legs' limits
 * @return StewartResult for StewartPlatform
 *
 * @par Errors
 * - `invalid_parameter`: a radius that is not positive, a value that is not finite, two anchors at
 *   one place, or a leg outside its limits at home.
 * - `singular`: half-angles that add up to 60°.
 */
template<typename T>
[[nodiscard]] constexpr StewartResult<T> stewart_symmetric(const kinematics::SymmetricStewartGeometry<T>& g) {
    if (!damp::finite_positive(g.base_radius) || !damp::finite_positive(g.platform_radius)
        || !damp::isfinite(g.base_half_angle) || !damp::isfinite(g.platform_half_angle)) {
        return detail::refused<StewartResult<T>>(DesignStatus::invalid_parameter);
    }
    kinematics::StewartGeometry<T> rig{};
    rig.limits = g.limits;
    rig.home_height = g.home_height;

    const T third = T{2} * damp::numbers::pi_v<T> / T{3}; // 120°
    const T sixty = damp::numbers::pi_v<T> / T{3};        // platform rotation

    for (size_t k = 0; k < 3; ++k) {
        const T cb = static_cast<T>(k) * third; // base pair centre
        // Each leg goes to the nearer platform pair, at cb ∓ 60°, and to its near anchor.
        for (size_t side = 0; side < 2; ++side) {
            const T turn = (side == 0) ? T{-1} : T{1};
            const auto [s_b, c_b] = damp::sincos(cb + (turn * g.base_half_angle));
            const auto [s_p, c_p] = damp::sincos(cb + (turn * (sixty - g.platform_half_angle)));
            rig.base[(2 * k) + side] = Vec3<T>{g.base_radius * c_b, g.base_radius * s_b, T{0}};
            rig.platform[(2 * k) + side] = Vec3<T>{g.platform_radius * c_p, g.platform_radius * s_p, T{0}};
        }
    }

    return stewart(rig);
}

} // namespace damp::design

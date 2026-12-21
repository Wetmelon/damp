// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cam.hpp
 * @brief Follows a leader axis through a cam table or a gear ratio.
 *
 * Industrial motion coupling (PLCopen TC2 Part 5 style): a follower axis tracks a
 * function of a leader *position* (real or virtual), not of time. Packaging,
 * flying shear, indexing, and press transfer use this primitive after
 * point-to-point moves.
 *
 * Pipeline:
 * @code
 *   leader θ, θ̇, θ̈  →  CamFollower  →  follower q, q̇, q̈  →  Cascade / outer law FF
 * @endcode
 *
 * The cam table is a design::SplineResult over one cycle of leader
 * parameter, its first knot to its last, usually synthesized with design::periodic_spline
 * so derivatives wrap C² (cubic) or C⁴ (quintic) across the cycle boundary.
 * Evaluation uses true modulo (leaders may run backward).
 *
 * Electronic gearing is the linear special case @f$ q = r\cdot \theta + \phi @f$.
 *
 * The rise laws (cycloidal_rise, modified_sine_rise, …) are closed forms evaluated at one u,
 * not design solvers; design::sample_rise_law samples one into knots. Polynomial rest–rest coeffs also come from
 * design::poly_rise (unit-parameter BVP); sample into knots, then
 * design::periodic_spline + design::cam_profile for a table cam.
 *
 * Example: a closed rise–return table (gearing, an open map, is ElectronicGear)
 * @code
 * #include "damp/trajectory/cam.hpp"
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * constexpr damp::array<double, 5> th_knots{0.0, 0.25, 0.5, 0.75, 1.0};
 * constexpr damp::array<double, 5> q_vals{0.0, 0.5, 1.0, 0.5, 0.0}; // p₀ = p_end
 * constexpr auto cam = design::cam_profile(design::periodic_cubic_spline(th_knots, q_vals));
 * static_assert(cam.success);
 * CamFollower follower{cam};
 * auto out = follower.follow(0.5, 1.0, 0.0); // q = 1 at the top of the rise
 * @endcode
 *
 * @see design::periodic_spline
 * @see "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009)
 * @see Biagiotti & Melchiorri, "Trajectory Planning…", Springer 2008, §7
 * @see PLCopen TC2 Part 5 — Homing and Camming
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/spline.hpp"           // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a follower position as a function of the leader over one cycle.
 *
 * Holds a spline over leader knots (typically @ref periodic_spline); the cycle L is the
 * spline's span, from its first knot, which need not be 0: a table in degrees may run from 90 to 450. A dwell is a run of equal knot values.
 * @ref eval returns the derivatives with respect to the leader parameter,
 * @f$ f, f', f'' @f$ and @f$ f^{(3)} @f$, as a Jet.
 *
 * @tparam NPts  Waypoints on the cycle (≥ 2; closed cams use p₀ = p_end)
 * @tparam Order 3 (cubic) or 5 (quintic)
 * @tparam T     Scalar type
 */
template<size_t NPts, size_t Order, typename T = double>
struct [[nodiscard]] CamProfileResult {
    static_assert(NPts >= 2, "CamProfileResult needs at least two knots");
    static_assert(Order == 3 || Order == 5, "CamProfileResult Order is 3 or 5");

    SplineResult<NPts, Order, T> spline{};                            ///< Follower vs leader-parameter spline
    T                            cycle{T{0}};                         ///< Leader cycle length L = spline span (> 0)
    bool                         success{false};                      ///< status == DesignStatus::ok
    DesignStatus                 status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the follower position and its first three derivatives in the leader, wrapped into the cycle; a failed design holds its first knot. */
    [[nodiscard]] constexpr trajectory::Jet<4, T> eval(T theta) const {
        const T first = spline.start_time();
        const T x = first + damp::wrap(theta - first, T{0}, cycle);
        return spline.template eval_jet<4>((x < spline.end_time()) ? x : first); // a sum that rounds to the end is the next cycle's start
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr CamProfileResult<NPts, Order, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a cam table from a spline, whose span is the cycle.
 *
 * @param sp Spline over leader parameter (prefer @ref periodic_spline)
 * @return The cam table, a @ref CamProfileResult for a CamFollower to run.
 *
 * @par Errors
 * A failed spline's status, as it is. The cam then holds the spline's first knot.
 */
template<size_t NPts, size_t Order, typename T>
[[nodiscard]] constexpr CamProfileResult<NPts, Order, T> cam_profile(const SplineResult<NPts, Order, T>& sp) {
    CamProfileResult<NPts, Order, T> cam{};
    cam.spline = sp;
    cam.cycle = sp.duration;
    detail::set_status(cam, sp.status);
    return cam;
}

/** @brief Holds a rise law sampled into the knots of a cam table (`design::sample_rise_law`). */
template<size_t NPts, typename T = double>
struct RiseSamples {
    damp::array<T, NPts> leader{};   ///< Leader position at each knot
    damp::array<T, NPts> follower{}; ///< Follower position there
};

/**
 * @brief Samples a rise law onto the knots of a spline, for a cam table.
 *
 * Samples a rise law into the knots of a spline, to build a cam table from the standard rises.
 *
 * Fills leader-parameter knots and follower positions for a single rise of height
 * @p h, then the caller can compose multi-segment cams or close a cycle with dwells.
 *
 * @tparam NPts Number of knots
 * @tparam Law  Callable (T u, T h) -> trajectory::Jet, u in [0, 1] (a rise law, trajectory::cycloidal_rise)
 * @return      @ref RiseSamples, which a spline takes; all zero, which a spline refuses, for a
 *              rise length that is not positive and finite
 */
template<size_t NPts, typename T, typename Law>
[[nodiscard]] constexpr RiseSamples<NPts, T> sample_rise_law(
    Law law, T rise_length, T h = T{1}
) {
    RiseSamples<NPts, T> out{};
    if (!damp::finite_positive(rise_length) || NPts < 2) {
        return out;
    }
    for (size_t i = 0; i < NPts; ++i) {
        const T u = static_cast<T>(i) / static_cast<T>(NPts - 1);
        out.leader[i] = u * rise_length;
        out.follower[i] = law(u, h).position();
    }
    return out;
}

} // namespace damp::design

namespace damp::trajectory {

/**
 * @brief Follows a leader at a fixed ratio and phase, q = r·θ + φ (PLCopen MC_GearIn).
 *
 * Optional follower affine: @f$ q_{\mathrm{out}} = k_q\cdot q + o_q @f$.
 */
template<typename T = double>
struct ElectronicGear {
    T ratio{T{1}};           ///< Leader→follower slope r
    T phase{T{0}};           ///< Additive phase φ on leader side: r·θ + φ
    T follower_scale{T{1}};  ///< Post-scale k_q
    T follower_offset{T{0}}; ///< Post-offset o_q

    /** @brief Returns the follower position and its derivatives in the leader. */
    [[nodiscard]] constexpr Jet<4, T> eval(T theta) const {
        Jet<4, T> f{};
        f[0] = (follower_scale * ((ratio * theta) + phase)) + follower_offset;
        f[1] = follower_scale * ratio; // df/dθ
        return f;
    }

    /**
     * @brief Returns the follower's command from the leader's position, velocity, and acceleration.
     *
     * @f$ q = k_q(r\theta + \varphi) + o_q,\ \dot q = k_q r\dot\theta,\ \ddot q = k_q r\ddot\theta @f$.
     *
     * @param theta     Leader position θ
     * @param theta_vel Leader velocity θ̇
     * @param theta_acc Leader acceleration θ̈ (default 0)
     * @return Follower position / velocity / acceleration (jerk 0)
     */
    [[nodiscard]] constexpr TrajectoryState<T> follow(T theta, T theta_vel, T theta_acc = T{0}) const {
        const Jet<4, T> f = eval(theta);
        return {.position = f[0], .velocity = f[1] * theta_vel, .acceleration = f[1] * theta_acc};
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr ElectronicGear<damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

// -----------------------------------------------------------------------------
// Classic unit rise motion laws (Norton / Biagiotti) — u ∈ [0, 1] → s ∈ [0, h]
// Derivatives below are d/du, d²/du², d³/du³ (parameter derivatives).
// -----------------------------------------------------------------------------

/**
 * @brief Returns a cycloidal rise of height h at the leader fraction u, from 0 to 1.
 *
 * @f$ s = h\bigl(u - \sin(2\pi u)/(2\pi)\bigr),\quad
 *     s' = h\bigl(1 - \cos(2\pi u)\bigr),\quad
 *     s'' = 2\pi h\sin(2\pi u) @f$
 *
 * Outside [0,1]: clamps to endpoints with zero derivatives.
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> cycloidal_rise(T u, T h = T{1}) {
    Jet<4, T> out{};
    if (u <= T{0}) {
        return out;
    }
    if (u >= T{1}) {
        out[0] = h;
        return out;
    }
    // One sincos of θ = 2πu (dominant cost); reuse for s, s', s''.
    constexpr T two_pi = T{2} * damp::numbers::pi_v<T>;
    const auto [s, c] = damp::sincos(two_pi * u);
    out[0] = h * (u - s / two_pi);
    out[1] = h * (T{1} - c);
    out[2] = h * two_pi * s;
    out[3] = h * two_pi * two_pi * c;
    return out;
}

/**
 * @brief Returns a cubic rise, whose acceleration jumps where it meets a dwell.
 *
 * @f$ s/h = 3u^2 - 2u^3,\quad s'/h = 6u(1-u),\quad s''/h = 6(1-2u) @f$
 *
 * Lowest-order rest–rest poly. Prefer @ref quintic_rise when C² into dwells matters.
 * Coefficient form: design::poly_rise with Order 3.
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> cubic_rise(T u, T h = T{1}) {
    Jet<4, T> s{};
    if (u <= T{0}) {
        return s;
    }
    if (u >= T{1}) {
        s[0] = h;
        return s;
    }
    const T u2 = u * u;
    const T um = T{1} - u;
    s[0] = h * (u2 * (T{3} - T{2} * u));
    s[1] = h * (T{6} * u * um);
    s[2] = h * (T{6} * (T{1} - T{2} * u));
    s[3] = T{-12} * h;
    return s;
}

/**
 * @brief Returns a quintic rise, whose acceleration is 0 at its ends.
 *
 * @f$ s/h = 10u^3 - 15u^4 + 6u^5 @f$
 *
 * Same polynomial as the classic industrial “3-4-5” cam law and the Flash–Hogan
 * minimum-jerk rest–rest move. Evaluated with shared @f$ u^2,(1-u)^2 @f$ factors.
 *
 * @note Industry synonym: 3-4-5 polynomial.
 * @see design::poly_rise with Order 5 for the coefficient vector (same BVP).
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> quintic_rise(T u, T h = T{1}) {
    Jet<4, T> s{};
    if (u <= T{0}) {
        return s;
    }
    if (u >= T{1}) {
        s[0] = h;
        return s;
    }
    // s/h  = u³ (6u² − 15u + 10)
    // s'/h = 30 u² (1−u)²
    // s''/h = 60 u (1−u)(1−2u)
    // s'''/h = 60 (1 − 6u(1−u))
    const T u2 = u * u;
    const T um = T{1} - u;
    const T horner = ((T{6} * u - T{15}) * u) + T{10};
    s[0] = h * (u2 * u * horner);
    s[1] = h * (T{30} * u2 * (um * um));
    s[2] = h * (T{60} * u * um * (T{1} - T{2} * u));
    s[3] = h * (T{60} * (T{1} - T{6} * u * um));
    return s;
}

/**
 * @brief Returns a septic rise, whose acceleration and jerk are 0 at its ends.
 *
 * @f$ s/h = 35u^4 - 84u^5 + 70u^6 - 20u^7 @f$
 *
 * Factored form for joint @f$ s,s',s'' @f$:
 * @f$ s'/h = 140 u^3 (1-u)^3 @f$, @f$ s''/h = 420 u^2 (1-u)^2 (1-2u) @f$,
 * @f$ s'''/h = 840 w (1-5w) @f$ with @f$ w = u(1-u) @f$.
 *
 * @note Industry synonym: 4-5-6-7 polynomial. Degree 9 would be @c nonic_rise.
 * @see design::poly_rise with Order 7 for the coefficient vector (same BVP).
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> septic_rise(T u, T h = T{1}) {
    Jet<4, T> s{};
    if (u <= T{0}) {
        return s;
    }
    if (u >= T{1}) {
        s[0] = h;
        return s;
    }
    // s/h = u⁴ · Horner(−20, 70, −84, 35)
    const T u2 = u * u;
    const T u3 = u2 * u;
    const T u4 = u2 * u2;
    const T um = T{1} - u;
    const T um2 = um * um;
    const T horner = ((((T{-20} * u) + T{70}) * u) - T{84}) * u + T{35};
    s[0] = h * (u4 * horner);
    s[1] = h * (T{140} * u3 * (um2 * um));
    s[2] = h * (T{420} * u2 * um2 * (T{1} - T{2} * u));
    s[3] = h * (T{840} * u * um * (T{1} - T{5} * u * um));
    return s;
}

/**
 * @brief Returns a modified-sine rise, which has a low peak velocity and torque (Norton).
 *
 * Piecewise over @f$ u\in[0,1/8],[1/8,7/8],[7/8,1] @f$ with continuous velocity.
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> modified_sine_rise(T u, T h = T{1}) {
    Jet<4, T> out{};
    if (u <= T{0}) {
        return out;
    }
    if (u >= T{1}) {
        out[0] = h;
        return out;
    }
    constexpr T pi = damp::numbers::pi_v<T>;
    // Standard modified sine (normalized stroke 1):
    //   0 ≤ β ≤ 1/8:   s = (h/(4+π)) (πu − (1/4)sin(4πu))
    //   1/8 ≤ β ≤ 7/8: s = (h/(4+π)) (2 + πu − (9/4)sin((4πu+π)/3))
    //   7/8 ≤ β ≤ 1:   s = (h/(4+π)) (4 + πu − (1/4)sin(4πu))
    const T den = T{4} + pi;
    const T k = h / den;
    if (u < T{1} / T{8}) {
        const auto [s, c] = damp::sincos(T{4} * pi * u);
        out[0] = k * (pi * u - (T{1} / T{4}) * s);
        out[1] = k * (pi - pi * c);
        out[2] = k * (T{4} * pi * pi * s);
        out[3] = k * (T{16} * pi * pi * pi * c);
    } else if (u < T{7} / T{8}) {
        const auto [s, c] = damp::sincos((T{4} * pi * u + pi) / T{3});
        out[0] = k * (T{2} + pi * u - (T{9} / T{4}) * s);
        out[1] = k * (pi - T{3} * pi * c);
        out[2] = k * (T{4} * pi * pi * s);
        out[3] = k * (T{16} * pi * pi * pi / T{3} * c);
    } else {
        const auto [s, c] = damp::sincos(T{4} * pi * u);
        out[0] = k * (T{4} + pi * u - (T{1} / T{4}) * s);
        out[1] = k * (pi - pi * c);
        out[2] = k * (T{4} * pi * pi * s);
        out[3] = k * (T{16} * pi * pi * pi * c);
    }
    return out;
}

/**
 * @brief Returns a modified-trapezoid rise, which has the lowest peak acceleration of the standard rises.
 *
 * Norton's normalized law over five zones of the unit rise, with peak acceleration
 * @f$ C = 8\pi/(\pi + 2)\,h \approx 4.888\,h @f$:
 * @f[
 *   s''(u) = \begin{cases}
 *     C \sin 4\pi u & u \in [0, \tfrac18] \\
 *     C & u \in [\tfrac18, \tfrac38] \\
 *     C \cos 4\pi (u - \tfrac38) & u \in [\tfrac38, \tfrac58] \\
 *     -C & u \in [\tfrac58, \tfrac78] \\
 *     -C \sin 4\pi (1 - u) & u \in [\tfrac78, 1]
 *   \end{cases}
 * @f]
 * Position, velocity, and acceleration are continuous; jerk is finite. The second
 * half mirrors the first: @f$ s(u) = h - s(1 - u) @f$.
 *
 * @see "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009), §3.9
 */
template<typename T>
[[nodiscard]] constexpr Jet<4, T> modified_trapezoid_rise(T u, T h = T{1}) {
    Jet<4, T> out{};
    if (u <= T{0}) {
        return out;
    }
    if (u >= T{1}) {
        out[0] = h;
        return out;
    }
    constexpr T pi = damp::numbers::pi_v<T>;
    const T     w = T{4} * pi;                   // transition frequency 4π
    const T     C = h * T{8} * pi / (pi + T{2}); // peak acceleration
    const bool  mirror = u > T{1} / T{2};
    const T     x = mirror ? (T{1} - u) : u; // first half, x ∈ (0, ½]
    // Zone ends of the first half: (s₁, v₁) at x = 1/8, (s₂, v₂) at x = 3/8.
    const T v1 = C / w;
    const T s1 = (C / w) * ((T{1} / T{8}) - (T{1} / w));
    const T v2 = v1 + (C / T{4});
    const T s2 = s1 + (v1 / T{4}) + (C / T{32});
    T       s{};
    T       v{};
    T       a{};
    T       j{};
    if (x < T{1} / T{8}) {
        const auto [sn, cs] = damp::sincos(w * x);
        s = (C / w) * (x - (sn / w));
        v = (C / w) * (T{1} - cs);
        a = C * sn;
        j = C * w * cs;
    } else if (x < T{3} / T{8}) {
        const T tau = x - (T{1} / T{8});
        s = s1 + (v1 * tau) + (static_cast<T>(0.5) * C * tau * tau);
        v = v1 + (C * tau);
        a = C;
    } else {
        const T tau = x - (T{3} / T{8});
        const auto [sn, cs] = damp::sincos(w * tau);
        s = s2 + (v2 * tau) + ((C / (w * w)) * (T{1} - cs));
        v = v2 + ((C / w) * sn);
        a = C * cs;
        j = -C * w * sn;
    }
    out[0] = mirror ? (h - s) : s;
    out[1] = v;
    out[2] = mirror ? -a : a;
    out[3] = j;
    return out;
}

/**
 * @ingroup trajectory
 * @brief Follows a leader through a cam table.
 *
 * Applies leader phase/scale and follower offset/scale, then the chain rule so the
 * returned TrajectoryState is in time (follower position and its time
 * derivatives for feedforward):
 * @f[
 *   q = k_q f(\alpha \theta + \phi) + o_q,\quad
 *   \dot q = k_q f' \alpha \dot\theta,\quad
 *   \ddot q = k_q\bigl(f''(\alpha\dot\theta)^2 + f'\alpha\ddot\theta\bigr).
 * @f]
 *
 * @tparam NPts  Cam knots
 * @tparam Order Spline order
 * @tparam T     Scalar type
 */
template<size_t NPts, size_t Order, typename T = float>
class CamFollower {
public:
    constexpr CamFollower() = default;

    /** @brief Constructs a follower of a cam table. A failed one does not compile under constant evaluation; at run time the follower holds its first knot. */
    constexpr explicit CamFollower(const design::CamProfileResult<NPts, Order, T>& cam) : cam_(cam) {
        (void)detail::design_runs(cam.success, cam.status);
    }

    /** @brief Sets the leader's phase φ and scale α, α·θ + φ: false, with nothing changed, where either is not finite. */
    [[nodiscard]] constexpr bool set_leader_map(T scale, T phase) {
        if (!damp::isfinite(scale) || !damp::isfinite(phase)) {
            return false;
        }
        leader_scale_ = scale;
        leader_phase_ = phase;
        return true;
    }

    /** @brief Sets the follower's gain k and offset o, k·q + o: false, with nothing changed, where either is not finite. */
    [[nodiscard]] constexpr bool set_follower_map(T scale, T offset) {
        if (!damp::isfinite(scale) || !damp::isfinite(offset)) {
            return false;
        }
        follower_scale_ = scale;
        follower_offset_ = offset;
        return true;
    }

    /**
     * @brief Returns the follower's command from the leader's position, velocity, and acceleration.
     * @param theta       Leader position θ
     * @param theta_vel   Leader velocity θ̇
     * @param theta_acc   Leader acceleration θ̈ (default 0)
     * @return Follower position / velocity / acceleration (time derivatives); jerk 0, which would need the leader's
     */
    [[nodiscard]] constexpr TrajectoryState<T> follow(T theta, T theta_vel, T theta_acc = T{0}) const {
        const Jet<4, T> f = cam_.eval((leader_scale_ * theta) + leader_phase_); // in the leader parameter
        const T         v = leader_scale_ * theta_vel;                          // and its rate and acceleration
        const T         a = leader_scale_ * theta_acc;
        return {
            .position = (follower_scale_ * f[0]) + follower_offset_,
            .velocity = follower_scale_ * f[1] * v,
            .acceleration = follower_scale_ * ((f[2] * v * v) + (f[1] * a)),
        };
    }

    /** @brief Returns true when the cam's design succeeded. */
    [[nodiscard]] constexpr bool valid() const { return cam_.success; }
    /** @brief Returns the cam table. */
    [[nodiscard]] constexpr const design::CamProfileResult<NPts, Order, T>& profile() const { return cam_; }
    /** @brief Returns the leader's travel over one cycle. */
    [[nodiscard]] constexpr T cycle() const { return cam_.cycle; }

private:
    design::CamProfileResult<NPts, Order, T> cam_{};

    T leader_scale_{T{1}};
    T leader_phase_{T{0}};
    T follower_scale_{T{1}};
    T follower_offset_{T{0}};
};

} // namespace damp::trajectory

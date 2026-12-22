// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cam.hpp
 * @brief Couples an axis to another: a cam table (`design::cam_profile`, `CamFollower`), a gear ratio (`ElectronicGear`), and the standard rises.
 *
 * A cam follower tracks a function of the leader's position, not of time, as in packaging machines, flying shears,
 * and indexing tables. The leader is another axis, real or virtual, and may run backward.
 *
 * To build a cam table, choose the waypoints of one cycle and join them with design::periodic_cubic_spline or
 * design::periodic_quintic_spline, so that nothing steps where the cycle repeats. design::cam_profile makes the
 * spline a cam. The rises (`cycloidal_rise`, `modified_sine_rise`, and the rest) are the textbook laws from one
 * dwell to the next, and design::sample_rise_law samples one into waypoints, or a whole cycle of a rise, a dwell,
 * and a return:
 *
 * | Rise | Peak acceleration, for a unit rise | Where it meets a dwell |
 * | --- | --- | --- |
 * | `cubic_rise` | 6 | the acceleration steps |
 * | `quintic_rise` (3-4-5) | 5.77 | the jerk steps |
 * | `septic_rise` (4-5-6-7) | 7.51 | the jerk is continuous |
 * | `cycloidal_rise` | 6.28 | the jerk steps |
 * | `modified_sine_rise` | 5.53 | the jerk steps |
 * | `modified_trapezoid_rise` | 4.89 | the jerk steps |
 *
 * @see "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009)
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §7
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/law_family.hpp"
#include "damp/law.hpp" // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/trajectory/spline.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_player.hpp"
#include "damp/trajectory/trajectory_types.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a cam table, the follower's position as a function of the leader's over one cycle.
 *
 * The cycle is the spline's span and need not start at 0: a table in degrees may run from 90 to 450. A dwell is a
 * run of equal waypoints. `eval` gives the derivatives in the leader's position, and CamFollower turns them into
 * derivatives in time.
 *
 * @tparam NPts  Number of waypoints (≥ 2)
 * @tparam Order Degree of the spline: 3 or 5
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
        return trajectory::eval_jet<4>(spline, (x < spline.end_time()) ? x : first); // a sum that rounds to the end is the next cycle's start
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr CamProfileResult<NPts, Order, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs the cam table from a spline over the leader's position.
 *
 * Designs a cam table, a follower's position over one cycle of its leader, for CamFollower to run.
 *
 * @code
 * // The leader's turns, and the follower's position there: up, and back
 * constexpr damp::array kTurns{0.0, 0.25, 0.5, 0.75, 1.0};
 * constexpr damp::array kLift{0.0, 0.5, 1.0, 0.5, 0.0};
 * constexpr auto kCam = design::cam_profile(design::periodic_cubic_spline(kTurns, kLift));
 *
 * static constinit Law<kCam, float> follower; // its table in flash
 * const auto ref = follower.follow(turns, turns_per_second); // each tick
 * @endcode
 *
 * @param sp The spline, whose span is the cycle: a periodic one, or the follower steps in acceleration each cycle
 * @return The cam table, a @ref CamProfileResult for a CamFollower to run.
 *
 * @par Errors
 * A failed spline's status, as it is. The cam then holds the spline's first waypoint.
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
 * @brief Samples one rise over a stretch of the leader's travel.
 *
 * Samples a standard rise, or a law of your own, into waypoints for a cam's spline. Join several of them, with
 * dwells between, for a whole cycle.
 *
 * @tparam NPts Number of waypoints (≥ 2)
 * @tparam Law  The type of @p law, deduced
 * @param law         The rise, called as `law(u, h)` with u from 0 to 1, returning a trajectory::Jet: a lambda that calls trajectory::cycloidal_rise, say
 * @param rise_length The leader's travel over the rise, > 0
 * @param h           Height of the rise (default 1)
 * @return The waypoints, a @ref RiseSamples: all 0, which a spline refuses, for a rise length that is not positive and finite.
 */
template<size_t NPts, damp::floating_point T, typename Law>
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

/**
 * @brief Samples a whole cycle: a rise, a dwell at its height, a return by the same law, and a dwell at 0.
 *
 * The waypoints are even over the cycle, and the last is 0 as the first is, so a periodic spline joins them.
 *
 * @code
 * // Up in 0.4 of a turn, held for 0.1, back in 0.4, and down for 0.1
 * constexpr auto kLift = design::sample_rise_law<41>([](double u, double h) { return trajectory::cycloidal_rise(u, h); }, {0.4, 0.1, 0.4, 0.1}, 0.02);
 * constexpr auto kCam = design::cam_profile(design::periodic_quintic_spline(kLift.leader, kLift.follower));
 * @endcode
 *
 * Choose @p NPts so that a waypoint falls where each stretch ends, as 41 does here. The spline rounds the law off
 * where it meets a dwell, by less the closer the waypoints are.
 *
 * @tparam NPts Number of waypoints (≥ 2)
 * @tparam Law  The type of @p law, deduced
 * @param law     The rise, called as `law(u, h)` with u from 0 to 1, returning a trajectory::Jet
 * @param lengths The leader's travel over the rise, the dwell at the height, the return, and the dwell at 0: the rise and the return > 0, a dwell ≥ 0
 * @param h       Height of the rise (default 1)
 * @return The waypoints, a @ref RiseSamples: all 0, which a spline refuses, for a length out of its range or not finite.
 */
template<size_t NPts, damp::floating_point T, typename Law>
[[nodiscard]] constexpr RiseSamples<NPts, T> sample_rise_law(Law law, const T (&lengths)[4], damp::type_identity_t<T> h = T{1}) {
    RiseSamples<NPts, T> out{};
    const auto& [rise, high, back, low] = lengths;
    const T down = rise + high; // where the return starts
    const T cycle = down + back + low;
    if (!damp::finite_positive(rise) || !damp::finite_non_negative(high) || !damp::finite_positive(back) || !damp::finite_non_negative(low)
        || !damp::isfinite(cycle) || NPts < 2) {
        return out;
    }
    for (size_t i = 0; i < NPts; ++i) {
        const T x = cycle * (static_cast<T>(i) / static_cast<T>(NPts - 1));
        out.leader[i] = x;
        out.follower[i] = (x < down) ? law(damp::min(x / rise, T{1}), h).position() : (h - law(damp::min((x - down) / back, T{1}), h).position());
    }
    out.follower[NPts - 1] = out.follower[0]; // the cycle closes, whatever the lengths' sum rounds to
    return out;
}

} // namespace damp::design

namespace damp::trajectory {

/**
 * @brief Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does.
 *
 * The follower's position is `follower_scale·(ratio·θ + phase) + follower_offset`, with θ the leader's.
 *
 * @code
 * constexpr trajectory::ElectronicGear kGear{.ratio = 2.5};
 * const auto ref = kGear.follow(theta, theta_rate); // each tick
 * @endcode
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ElectronicGear {
    T ratio{T{1}};           ///< Follower travel per leader travel
    T phase{T{0}};           ///< Added to ratio·θ
    T follower_scale{T{1}};  ///< Scales the result
    T follower_offset{T{0}}; ///< Added to the result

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
     * @param theta     Leader position θ
     * @param theta_vel Leader velocity θ̇
     * @param theta_acc Leader acceleration θ̈ (default 0)
     * @return The follower's position, velocity, and acceleration, its jerk 0, as it is at a constant leader acceleration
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

// ---- the standard rises: s from 0 to h as u goes from 0 to 1, with its derivatives in u -----

/**
 * @brief Returns a cycloidal rise, whose acceleration is one period of a sine.
 *
 * @f$ s = h\bigl(u - \sin(2\pi u)/(2\pi)\bigr) @f$. Its acceleration is 0 at both ends.
 *
 * @param u Fraction of the rise, held to [0, 1], where the derivatives are 0 outside
 * @param h Height of the rise (default 1)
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
 * @brief Returns a cubic rise, whose acceleration steps where it meets a dwell.
 *
 * @f$ s = h(3u^2 - 2u^3) @f$. Use quintic_rise next to a dwell. design::poly_rise with Order 3 gives its coefficients.
 *
 * @param u Fraction of the rise, held to [0, 1], where the derivatives are 0 outside
 * @param h Height of the rise (default 1)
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
 * @brief Returns a quintic rise, whose acceleration is 0 at its ends (the 3-4-5 polynomial).
 *
 * @f$ s = h(10u^3 - 15u^4 + 6u^5) @f$, the minimum-jerk move. design::poly_rise with Order 5 gives its coefficients.
 *
 * @param u Fraction of the rise, held to [0, 1], where the derivatives are 0 outside
 * @param h Height of the rise (default 1)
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
 * @brief Returns a septic rise, whose acceleration and jerk are 0 at its ends (the 4-5-6-7 polynomial).
 *
 * @f$ s = h(35u^4 - 84u^5 + 70u^6 - 20u^7) @f$, the smoothest of the rises, with the highest peak acceleration.
 * design::poly_rise with Order 7 gives its coefficients.
 *
 * @param u Fraction of the rise, held to [0, 1], where the derivatives are 0 outside
 * @param h Height of the rise (default 1)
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
 * @brief Returns a modified-sine rise, whose low peak velocity suits a heavy follower.
 *
 * A sine of a high frequency at each end, joined by one of a low frequency between, over
 * @f$ u\in[0,\tfrac18],[\tfrac18,\tfrac78],[\tfrac78,1] @f$.
 *
 * @see "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009)
 *
 * @param u Fraction of the rise, held to [0, 1], where the derivatives are 0 outside
 * @param h Height of the rise (default 1)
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
 * `follow(theta, theta_vel)` returns the follower's position, velocity, acceleration, and jerk in time, for the law's
 * reference and its feedforward. `set_leader_map(α, φ)` shifts and scales the leader, and
 * `set_follower_map(k, o)` the follower, so one table serves several stations:
 * @f[
 *   q = k\, f(\alpha \theta + \varphi) + o,\quad
 *   \dot q = k f' \alpha \dot\theta,\quad
 *   \ddot q = k\bigl(f''(\alpha\dot\theta)^2 + f'\alpha\ddot\theta\bigr),\quad
 *   \dddot q = k\bigl(f'''(\alpha\dot\theta)^3 + 3 f''\alpha^2\dot\theta\ddot\theta\bigr).
 * @f]
 *
 * The jerk leaves out one term, @f$ k f'\alpha\dddot\theta @f$, as it does not read the leader's jerk. So it is exact
 * at a constant leader speed, and at a constant leader acceleration given to `follow`. A leader that speeds up without
 * its acceleration given is taken to run at its speed now, and the acceleration and the jerk leave out its share.
 *
 * `Law<kCam, T>` of a `constexpr` cam reads its table from flash, and holds the two maps in RAM. A cam designed at
 * start-up is in RAM: `CamFollower follower{cam};`.
 *
 * @tparam NPts  Number of waypoints
 * @tparam Order Degree of the spline
 * @tparam T     Scalar type
 * @tparam Table Where the cam table lives: a member, the default, or a constant of a `constexpr` cam's Law<kRes, T>
 */
template<size_t NPts, size_t Order, typename T = float, typename Table = detail::HeldValue<design::CamProfileResult<NPts, Order, T>>>
class CamFollower {
public:
    /** @brief Constructs a follower with no cam, which is not valid() until it is assigned one. */
    constexpr CamFollower()
        requires(!Table::constant)
    = default;

    /** @brief Constructs a follower of a cam table. A failed one does not compile under constant evaluation; at run time the follower holds its first knot. */
    constexpr explicit CamFollower(const design::CamProfileResult<NPts, Order, T>& cam)
        requires(!Table::constant)
        : cam_(cam) {
        (void)detail::design_runs(cam.success, cam.status);
    }

    /** @brief Not API: how a Law<kRes, T> starts. Its table is the type's, so the design is not read, and nothing converts it at run time. */
    template<typename U>
        requires(Table::constant)
    constexpr explicit CamFollower(const design::CamProfileResult<NPts, Order, U>& /*design*/) {}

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
     * @return The follower's position, velocity, acceleration, and jerk in time, the jerk without the share of the leader's own
     */
    [[nodiscard]] constexpr TrajectoryState<T> follow(T theta, T theta_vel, T theta_acc = T{0}) const {
        const Jet<4, T> f = profile().eval((leader_scale_ * theta) + leader_phase_); // in the leader parameter
        const T         v = leader_scale_ * theta_vel;                               // and its rate and acceleration
        const T         a = leader_scale_ * theta_acc;
        return {
            .position = (follower_scale_ * f[0]) + follower_offset_,
            .velocity = follower_scale_ * f[1] * v,
            .acceleration = follower_scale_ * ((f[2] * v * v) + (f[1] * a)),
            .jerk = follower_scale_ * v * ((f[3] * v * v) + (T{3} * f[2] * a)),
        };
    }

    /** @brief Returns true when the cam's design succeeded. */
    [[nodiscard]] constexpr bool valid() const { return profile().success; }
    /** @brief Returns the cam table. */
    [[nodiscard]] constexpr const design::CamProfileResult<NPts, Order, T>& profile() const { return cam_.value(); }
    /** @brief Returns the leader's travel over one cycle. */
    [[nodiscard]] constexpr T cycle() const { return profile().cycle; }

private:
    [[no_unique_address]] Table cam_{}; ///< The table: a member, or no storage on a `constexpr` cam's Law<kRes, T>

    T leader_scale_{T{1}};
    T leader_phase_{T{0}};
    T follower_scale_{T{1}};
    T follower_offset_{T{0}};
};

} // namespace damp::trajectory

namespace damp::detail {

/**
 * @brief A cam deploys as CamFollower. Law<kRes, T> holds the table as a constant of the type, in flash;
 *        ::Tunable and ::Dense hold it as a member.
 */
template<size_t NPts, size_t Order, typename U>
struct law_family<design::CamProfileResult<NPts, Order, U>> {
    template<const auto& Res, typename T>
    using dense = trajectory::CamFollower<NPts, Order, T>; ///< The table as a member
    template<const auto& Res, typename T>
    using tunable = dense<Res, T>; ///< The same: a cam has no structure to keep
    template<const auto& Res, typename T>
    using constant = trajectory::CamFollower<NPts, Order, T, TypeConstant<plan_in<Res, T>>>; ///< The table as a constant of the type
};

} // namespace damp::detail

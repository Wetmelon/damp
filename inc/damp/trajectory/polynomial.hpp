// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file polynomial.hpp
 * @brief Designs polynomial moves of a given duration: minimum acceleration, jerk, or snap, or any odd order.
 *
 * design::poly_trajectory\<Order\> finds the polynomial for a
 * cubic/quintic/septic matching position + derivatives at both endpoints over a
 * fixed duration T. Convenience wrappers:
 * - design::min_accel — cubic (C¹ profile, minimizes integrated acceleration²)
 * - design::min_jerk  — quintic (Flash–Hogan, minimizes integrated jerk²)
 * - design::min_snap  — septic (Mellinger–Kumar, minimizes integrated snap²)
 * - design::poly_rise — same families as unit-parameter rest–rest cam polys (T = 1)
 *
 * Trajectory is the runtime player.
 *
 * @code
 * #include "damp/trajectory/polynomial.hpp"
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * constexpr auto p = design::min_jerk(0.0, 1.0, 0.5);  // quintic, 0.5 s
 * static_assert(p.success);
 *
 * Trajectory traj{p};
 * while (!traj.done()) {
 *     auto [pos, vel, acc, jerk] = traj.step(dt);
 * }
 * @endcode
 *
 * @see T. Flash & N. Hogan, "The coordination of arm movements: an experimentally
 *      confirmed mathematical model," J. Neurosci. 5(7), 1985 (minimum jerk).
 * @see D. Mellinger & V. Kumar, "Minimum snap trajectory generation and control
 *      for quadrotors," ICRA 2011 (minimum snap).
 * @see L. Biagiotti & C. Melchiorri, "Trajectory Planning for Automatic Machines
 *      and Robots," Springer, 2008, §4 (polynomial boundary-value formulation).
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/profile_trajectory.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"   // IWYU pragma: export

namespace damp::design {

/**
 * @brief A synthesized polynomial trajectory: the coefficients of
 *        p(t) = Σ cᵢ·tⁱ over t ∈ [0, T], plus the duration.
 *
 * @tparam Order Polynomial order (odd: 3 cubic … 9 nonic, …).
 * @tparam T     Scalar type
 */
template<size_t Order, typename T = double>
struct [[nodiscard]] PolyTrajectoryResult {

    static constexpr size_t NumCoeffs = Order + 1;

    damp::array<T, NumCoeffs> coeffs{};                            ///< c₀ … c_Order (ascending power); a failed design keeps only c₀ = start position
    T                         duration{T{0}};                      ///< Length of the move [s]
    bool                      success{false};                      ///< status == DesignStatus::ok
    DesignStatus              status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the position and its derivatives at time t.
     *
     * Outside the move (t < 0, t ≥ duration) the jet is held at the boundary
     * position and velocity; acceleration and higher derivatives are zero.
     *
     * @tparam NOut Number of derivatives to return (including position as 0).
     *              Default Order+1 returns the full polynomial jet (higher are 0).
     */
    template<size_t NOut = Order + 1>
    [[nodiscard]] constexpr trajectory::Jet<NOut, T> eval_jet(T t) const {
        static_assert(NOut >= 1, "eval_jet needs NOut >= 1");
        const bool outside = (t < T{0}) || (t >= duration);
        return detail::held_outside(detail::polynomial_jet<NOut>(coeffs, damp::clamp(t, T{0}, duration)), outside);
    }

    /** @brief Returns the position, velocity, acceleration, and jerk at time t. */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const {
        return eval_jet<4>(t).as_trajectory_state();
    }

    /** @brief Converts the profile to another scalar type, to plan in double and run in float. */
    template<typename U>
    [[nodiscard]] constexpr PolyTrajectoryResult<Order, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a polynomial move of a given duration from the derivatives at its two ends.
 *
 * Plans a polynomial move of a given duration and any odd order up to 11, from the position and its
 * derivatives at each end. design::min_accel, min_jerk, and min_snap are its moves between rests.
 *
 * Finds @f$ p(t) = \sum c_i t^i @f$ on @f$ t\in[0,T] @f$ in closed form, in the normalized
 * time @f$ u = t/T @f$: the start gives the first D Taylor coefficients, and the rest is @f$ u^D r(u) @f$
 * with r the Taylor series of what is left at @f$ u = 1 @f$ times @f$ u^{-D} @f$. The result is as accurate over
 * a millisecond as over an hour; a duration whose power @f$ T^{-Order} @f$ the scalar cannot hold is
 * DesignStatus::not_converged. Each endpoint supplies @f$ D = (Order+1)/2 @f$ conditions
 * (@f$ p, p', \ldots, p^{(D-1)} @f$) as a Jet of length @p D.
 *
 * The end conditions by order:
 * - 3, cubic: p, v
 * - 5, quintic: p, v, a
 * - 7, septic: p, v, a, j
 * - 9, nonic: p, v, a, j, snap
 *
 * @tparam Order Odd polynomial degree (3, 5, 7, 9, …); at most 11
 * @see poly_trajectory(TrajectoryBoundary, …) for the Order ≤ 7 convenience API
 */
template<size_t Order, typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<Order, T> poly_trajectory(
    const trajectory::Jet<(Order + 1) / 2, T>& bc_start,
    const trajectory::Jet<(Order + 1) / 2, T>& bc_end,
    T                                          duration
) {
    static_assert(Order % 2 == 1, "Order must be odd (cubic, quintic, septic, nonic, …)");
    static_assert(Order >= 1 && Order <= 11, "Order in [1, 11] (raise if needed)");
    constexpr size_t N = Order + 1;
    constexpr size_t D = N / 2;

    PolyTrajectoryResult<Order, T> p{};
    p.coeffs[0] = bc_start.d[0]; // a failed design holds the start position
    p.duration = duration;
    if (!damp::finite_positive(duration)) {
        p.duration = T{0};
        detail::set_status(p, DesignStatus::invalid_parameter);
        return p;
    }
    for (size_t k = 0; k < D; ++k) {
        if (!damp::isfinite(bc_start.d[k]) || !damp::isfinite(bc_end.d[k])) {
            p.duration = T{0};
            detail::set_status(p, DesignStatus::invalid_parameter);
            return p;
        }
    }

    // In u = t/T the derivative of order k is p⁽ᵏ⁾·Tᵏ, and the problem no longer depends on T.
    damp::array<T, D> low{};   // Taylor coefficients at u = 0: the first D of the polynomial
    damp::array<T, D> rise{};  // and at u = 1, of what the low ones leave to the rest
    T                 unit{1}; // Tᵏ/k!
    for (size_t k = 0; k < D; ++k) {
        low[k] = bc_start.d[k] * unit;
        rise[k] = bc_end.d[k] * unit;
        unit *= duration / static_cast<T>(k + 1);
    }
    for (size_t k = 0; k < D; ++k) {
        for (size_t i = D; i-- > k;) { // the differences of the larger terms last
            rise[k] -= detail::binomial<T>(i, k) * low[i];
        }
    }
    // The rest is uᴰ·r(u), so r = rise·u⁻ᴰ: its Taylor series at u = 1, of which its degree D − 1 keeps D terms.
    damp::array<T, D> r{};
    for (size_t n = 0; n < D; ++n) {
        for (size_t k = 0; k <= n; ++k) {
            const T c = detail::binomial<T>(D + n - k - 1, n - k) * rise[k];
            r[n] += ((n - k) % 2 == 0) ? c : -c;
        }
    }
    const T per = T{1} / duration;
    T       scale{1}; // T⁻ⁱ
    for (size_t i = 0; i < N; ++i) {
        T c = (i < D) ? low[i] : T{0};
        for (size_t n = (i < D) ? D : i - D; n < D; ++n) { // r about u = 1 to r about 0
            const T term = detail::binomial<T>(n, i - D) * r[n];
            c += ((n - (i - D)) % 2 == 0) ? term : -term;
        }
        p.coeffs[i] = c * scale;
        if (!damp::finite_positive(scale) || !damp::isfinite(p.coeffs[i])) { // T⁻ⁱ is past the scalar's range
            p.coeffs = {};
            p.coeffs[0] = bc_start.d[0];
            p.duration = T{0};
            detail::set_status(p, DesignStatus::not_converged);
            return p;
        }
        scale *= per;
    }
    detail::set_status(p, DesignStatus::ok);
    return p;
}

/**
 * @brief Designs the move from its ends by name, through the jerk.
 *
 * Each end gives the D = (Order + 1)/2 conditions of the order: its position and velocity for a cubic, and the
 * acceleration for a quintic, and the jerk for a septic. One of a higher derivative than that is refused,
 * `invalid_parameter`, as the polynomial cannot hold it. Requires Order ≤ 7 (use the Jet overload for
 * nonic / higher).
 *
 * @tparam Order Odd polynomial degree: 3, 5, or 7
 */
template<size_t Order, typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<Order, T> poly_trajectory(
    const trajectory::TrajectoryBoundary<T>& bc_start,
    const trajectory::TrajectoryBoundary<T>& bc_end,
    T                                        duration
) {
    static_assert(Order % 2 == 1, "Order must be odd");
    static_assert(Order <= 7, "TrajectoryBoundary only carries p…jerk; use Jet for Order > 7");
    constexpr size_t D = (Order + 1) / 2;
    if (!detail::holds_boundary<D>(bc_start) || !detail::holds_boundary<D>(bc_end)) {
        PolyTrajectoryResult<Order, T> p{};
        p.coeffs[0] = bc_start.position;
        detail::set_status(p, DesignStatus::invalid_parameter);
        return p;
    }
    return poly_trajectory<Order, T>(bc_start.template as_jet<D>(), bc_end.template as_jet<D>(), duration);
}

/** @brief Designs the minimum-jerk move (a quintic) between two positions at rest, in a given time (Flash and Hogan). */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<5, T> min_jerk(T p0, T pT, T duration) {
    return poly_trajectory<5, T>(trajectory::TrajectoryBoundary<T>{p0}, trajectory::TrajectoryBoundary<T>{pT}, duration);
}

/** @brief Designs the minimum-acceleration move (a cubic) between two positions at rest, in a given time. */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<3, T> min_accel(T p0, T pT, T duration) {
    return poly_trajectory<3, T>(trajectory::TrajectoryBoundary<T>{p0}, trajectory::TrajectoryBoundary<T>{pT}, duration);
}

/** @brief Designs the minimum-snap move (a septic) between two positions at rest, in a given time (Mellinger and Kumar). */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<7, T> min_snap(T p0, T pT, T duration) {
    return poly_trajectory<7, T>(trajectory::TrajectoryBoundary<T>{p0}, trajectory::TrajectoryBoundary<T>{pT}, duration);
}

/**
 * @brief Designs a polynomial rise of a given height over a parameter from 0 to 1, for a cam or a shape of your own.
 *
 * Designs a polynomial rise from 0 to a height as its parameter goes from 0 to 1, at rest at both ends, for a
 * cam or a shape of your own.
 *
 * Zero end derivatives through order @f$ D-1 = (Order-1)/2 @f$, duration @f$ T=1 @f$.
 * Returns coefficients of @f$ s(u)=\sum c_i u^i @f$. Evaluate with
 * @ref PolyTrajectoryResult::eval_jet (full jet, including snap for nonic) or
 * @ref PolyTrajectoryResult::eval (truncated to TrajectoryState).
 *
 * The orders by their names as cam laws, and the closed forms that evaluate them:
 * - 3, cubic (Hermite rest-rest): trajectory::cubic_rise
 * - 5, quintic (3-4-5): trajectory::quintic_rise
 * - 7, septic (4-5-6-7): trajectory::septic_rise
 * - 9, nonic (5-6-7-8-9): this function and `eval_jet`
 *
 * @tparam Order Odd degree (3…9 typical; same limit as @ref poly_trajectory)
 * @param h      Rise height; default 1
 */
template<size_t Order, typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<Order, T> poly_rise(T h = T{1}) {
    constexpr size_t      D = (Order + 1) / 2;
    trajectory::Jet<D, T> start{};
    trajectory::Jet<D, T> end{};
    end.d[0] = h;
    return poly_trajectory<Order, T>(start, end, T{1});
}

} // namespace damp::design

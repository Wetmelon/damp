// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file polynomial.hpp
 * @brief Designs polynomial moves of a given duration: `design::min_accel`, `min_jerk`, `min_snap`, and `poly_trajectory`.
 *
 * A polynomial move takes the time you give it and has no limits: check its peaks against your axis's. For the
 * least time under limits, use trapezoidal.hpp or scurve.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a planned polynomial move, its coefficients and its duration, for a Trajectory to play.
 * @tparam Order Degree of the polynomial, odd
 * @tparam T     Scalar type
 */
template<size_t Order, typename T = double>
struct [[nodiscard]] PolyTrajectoryResult {

    static constexpr size_t kCoefficients = Order + 1;

    damp::array<T, kCoefficients> coeffs{};                            ///< c₀ … c_Order, by ascending power; a failed design keeps c₀, the start position, alone
    T                             duration{T{0}};                      ///< Length of the move [s]
    T                             end_position{T{0}};                  ///< Target position [LU], or a failed design's start position
    T                             end_velocity{T{0}};                  ///< Target velocity [LU/s]
    bool                          success{false};                      ///< status == DesignStatus::ok
    DesignStatus                  status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns the position and its derivatives at time t.
     *
     * Outside the move (t < 0, t ≥ duration) the position and the velocity are the ones that end was
     * asked for, exactly, and the acceleration and higher derivatives are zero.
     *
     * @tparam NOut Number of derivatives to return (including position as 0).
     *              Default Order+1 returns the full polynomial jet (higher are 0).
     */
    template<size_t NOut = Order + 1>
    [[nodiscard]] constexpr trajectory::Jet<NOut, T> eval_jet(T t) const {
        static_assert(NOut >= 1, "eval_jet needs NOut >= 1");
        return detail::held_outside(detail::polynomial_jet<NOut>(coeffs, damp::clamp(t, T{0}, duration)), t < T{0}, t >= duration, end_position, end_velocity);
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

namespace detail {

/** @brief A refused polynomial move that holds its start position @p p0. */
template<size_t Order, typename T>
[[nodiscard]] constexpr PolyTrajectoryResult<Order, T> failed_poly(T p0, DesignStatus status) {
    PolyTrajectoryResult<Order, T> p{};
    p.coeffs[0] = p0;
    p.end_position = p0;
    detail::set_status(p, status);
    return p;
}

} // namespace detail

/**
 * @brief Designs the move from each end's position and derivatives, listed in a Jet.
 *
 * Plans a polynomial move of a given duration and any odd order up to 11, from the position and its
 * derivatives at each end. design::min_accel, min_jerk, and min_snap are its moves between rests.
 *
 * Each end gives (Order + 1)/2 conditions: position and velocity for a cubic (3), the acceleration too for a
 * quintic (5), the jerk for a septic (7), and the snap for a nonic (9).
 *
 * @tparam Order   Degree of the polynomial, odd, at most 11
 * @param bc_start The position and its derivatives at the start
 * @param bc_end   The position and its derivatives at the end
 * @param duration Length of the move [s], > 0
 * @return The planned move, a @ref PolyTrajectoryResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: a duration that is not positive and finite, or a condition that is not finite or that the
 *   order cannot hold.
 * - `not_converged`: a duration so short or so long that the scalar cannot hold the coefficients.
 *
 * @par Algorithm
 * Solved in closed form in the normalized time @f$ u = t/T @f$: the start gives the first @f$ D = (Order+1)/2 @f$
 * Taylor coefficients, and the rest is @f$ u^D r(u) @f$, with r the Taylor series of what is left at
 * @f$ u = 1 @f$ times @f$ u^{-D} @f$. It is as accurate over a millisecond as over an hour.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §4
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

    bool ok = damp::finite_positive(duration);
    for (size_t k = 0; k < D; ++k) {
        ok = ok && damp::isfinite(bc_start.d[k]) && damp::isfinite(bc_end.d[k]);
    }
    if (!ok) {
        return detail::failed_poly<Order>(bc_start.d[0], DesignStatus::invalid_parameter);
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
    PolyTrajectoryResult<Order, T> p{};
    p.duration = duration;
    p.end_position = bc_end.d[0];
    const T per = T{1} / duration;
    T       scale{1}; // T⁻ⁱ
    for (size_t i = 0; i < N; ++i) {
        if (i < D) {
            p.coeffs[i] = bc_start.d[i] / detail::factorial<T>(i); // as given, and not through the scaled time and back
        } else {
            T c{0};
            for (size_t n = i - D; n < D; ++n) { // r about u = 1 to r about 0
                const T term = detail::binomial<T>(n, i - D) * r[n];
                c += ((n - (i - D)) % 2 == 0) ? term : -term;
            }
            p.coeffs[i] = c * scale;
        }
        if (!damp::finite_positive(scale) || !damp::isfinite(p.coeffs[i])) { // T⁻ⁱ is past the scalar's range
            return detail::failed_poly<Order>(bc_start.d[0], DesignStatus::not_converged);
        }
        scale *= per;
    }
    if constexpr (D > 1) {
        p.end_velocity = bc_end.d[1];
    } else {
        p.end_velocity = p.coeffs[1]; // a line has one velocity, and no condition for it
    }
    detail::set_status(p, DesignStatus::ok);
    return p;
}

/**
 * @brief Designs the move from each end by name, `{.position = …, .velocity = …}`, for an order up to 7.
 *
 * What is left out is 0. A derivative the order cannot hold, such as an acceleration on a cubic, is refused.
 *
 * @tparam Order   Degree of the polynomial: 3, 5, or 7
 * @param bc_start The position and its derivatives at the start, through the jerk
 * @param bc_end   The same at the end
 * @param duration Length of the move [s], > 0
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
        return detail::failed_poly<Order>(bc_start.position, DesignStatus::invalid_parameter);
    }
    return poly_trajectory<Order, T>(trajectory::as_jet<D>(bc_start), trajectory::as_jet<D>(bc_end), duration);
}

/**
 * @brief Designs the minimum-jerk move between two positions at rest, in a given time.
 *
 * Designs the smoothest move there is in a given time, a quintic with the least integral of the jerk squared:
 * the velocity and the acceleration are 0 at both ends.
 *
 * @code
 * constexpr auto kMove = design::min_jerk(0.0, 0.2, 0.5); // 0 to 0.2 in 0.5 s
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @param from     Start position
 * @param to       Target position
 * @param duration Length of the move [s], > 0
 * @return The planned move, a @ref PolyTrajectoryResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: a duration that is not positive and finite, or a position that is not finite.
 * - `not_converged`: a duration so short or so long that the scalar cannot hold the coefficients.
 *
 * @see "The coordination of arm movements: an experimentally confirmed mathematical model" (Flash & Hogan, 1985)
 */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<5, T> min_jerk(T from, T to, T duration) {
    return poly_trajectory<5, T>(trajectory::TrajectoryBoundary<T>{from}, trajectory::TrajectoryBoundary<T>{to}, duration);
}

/**
 * @brief Designs the minimum-acceleration move between two positions at rest, in a given time.
 *
 * Designs a cubic with the least integral of the acceleration squared, which makes the least heat in a motor that drives an inertia.
 * Its acceleration steps at both ends.
 *
 * @code
 * constexpr auto kMove = design::min_accel(0.0, 0.2, 0.5); // 0 to 0.2 in 0.5 s
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @param from     Start position
 * @param to       Target position
 * @param duration Length of the move [s], > 0
 * @return The planned move, a @ref PolyTrajectoryResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: a duration that is not positive and finite, or a position that is not finite.
 * - `not_converged`: a duration so short or so long that the scalar cannot hold the coefficients.
 */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<3, T> min_accel(T from, T to, T duration) {
    return poly_trajectory<3, T>(trajectory::TrajectoryBoundary<T>{from}, trajectory::TrajectoryBoundary<T>{to}, duration);
}

/**
 * @brief Designs the minimum-snap move between two positions at rest, in a given time.
 *
 * Designs a septic with the least integral of the snap squared, whose jerk is 0 at both ends too: a multirotor's
 * torque follows the snap of its position.
 *
 * @code
 * constexpr auto kMove = design::min_snap(0.0, 0.2, 0.5); // 0 to 0.2 in 0.5 s
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @param from     Start position
 * @param to       Target position
 * @param duration Length of the move [s], > 0
 * @return The planned move, a @ref PolyTrajectoryResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: a duration that is not positive and finite, or a position that is not finite.
 * - `not_converged`: a duration so short or so long that the scalar cannot hold the coefficients.
 *
 * @see "Minimum snap trajectory generation and control for quadrotors" (Mellinger & Kumar, 2011)
 */
template<typename T = double>
[[nodiscard]] constexpr PolyTrajectoryResult<7, T> min_snap(T from, T to, T duration) {
    return poly_trajectory<7, T>(trajectory::TrajectoryBoundary<T>{from}, trajectory::TrajectoryBoundary<T>{to}, duration);
}

/**
 * @brief Designs the rise from 0 to a height, as its parameter goes from 0 to 1.
 *
 * Designs a polynomial rise for a cam or a shape of your own, with every derivative the order holds at 0 at
 * both ends. Read it with `eval_jet`, or sample it into a cam table with design::sample_rise_law.
 *
 * The orders 3, 5, and 7 have closed forms, trajectory::cubic_rise, quintic_rise (3-4-5), and septic_rise
 * (4-5-6-7), which need no coefficients.
 *
 * @tparam Order Degree of the polynomial, odd, at most 11
 * @param h      Height of the rise (default 1)
 * @return The rise, a @ref PolyTrajectoryResult of duration 1.
 *
 * @par Errors
 * - `invalid_parameter`: a height that is not finite.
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

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file spline.hpp
 * @brief Designs splines through waypoints at given times: `design::cubic_spline`, `quintic_spline`, and periodic ones.
 *
 * A spline joins its waypoints with one polynomial per interval. A cubic's acceleration is continuous, and a
 * quintic's jerk and snap are too. A clamped spline starts and ends with the velocity you give, and a periodic one
 * repeats without a step.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/estimation/detail/estimate.hpp" // formed
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/trajectory_player.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"  // IWYU pragma: export

namespace damp::design {

/**
 * @brief Holds a planned spline, its knots and the coefficients of each segment, for a Trajectory to play.
 * @tparam NPts  Number of waypoints (≥ 2)
 * @tparam Order Degree of the segments: 3 (cubic) or 5 (quintic)
 * @tparam T     Scalar type
 */
template<size_t NPts, size_t Order, typename T = double>
struct [[nodiscard]] SplineResult {
    static_assert(NPts >= 2, "a spline needs at least two waypoints");
    static_assert(Order == 3 || Order == 5, "spline Order is 3 (cubic, C²) or 5 (quintic, C⁴)");

    static constexpr size_t kSegments = NPts - 1;
    static constexpr size_t kCoefficients = Order + 1;

    damp::array<T, NPts>                                  knots{};                             ///< When it passes each waypoint, as given
    damp::array<damp::array<T, kCoefficients>, kSegments> coeffs{};                            ///< Each segment's coefficients, by ascending power of t − knots[k]
    T                                                     duration{T{0}};                      ///< From the first knot to the last [s]
    T                                                     end_position{T{0}};                  ///< The last waypoint [LU]
    T                                                     end_velocity{T{0}};                  ///< Velocity there [LU/s]
    bool                                                  success{false};                      ///< status == DesignStatus::ok
    DesignStatus                                          status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the time of the first knot, where the move starts. */
    [[nodiscard]] constexpr T start_time() const { return knots[0]; }

    /** @brief Returns the time the move ends: the last knot, or start_time() + duration where that rounds below it. */
    [[nodiscard]] constexpr T end_time() const { return damp::min(knots[kSegments], knots[0] + duration); }

    /**
     * @brief Returns the position and its derivatives at time t, on the clock of the knots.
     *
     * Outside the move (before the first knot, or from the last on) the position and the velocity are the ones
     * that end was asked for, exactly, and the acceleration and higher derivatives are zero. A failed design holds
     * its first waypoint. The segment is found by binary search over the knots, at
     * most ⌈log₂ kSegments⌉ halvings.
     *
     * @tparam NOut Number of derivatives to return (including position as 0).
     */
    template<size_t NOut = Order + 1>
    [[nodiscard]] constexpr trajectory::Jet<NOut, T> eval_jet(T t) const {
        if (!success) {
            trajectory::Jet<NOut, T> held{};
            held[0] = coeffs[0][0];
            return held;
        }
        const T      tc = damp::clamp(t, knots[0], knots[kSegments]);
        const size_t k = detail::segment_at<kSegments>(kSegments, tc, [this](size_t j) { return knots[j]; });
        return detail::held_outside(detail::polynomial_jet<NOut>(coeffs[k], tc - knots[k]), t < start_time(), t >= end_time(), end_position, end_velocity);
    }

    /** @brief Returns the position, velocity, acceleration, and jerk at time t. */
    [[nodiscard]] constexpr TrajectoryState<T> eval(T t) const { return eval_jet<4>(t).as_trajectory_state(); }

    /** @brief Converts the spline to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr SplineResult<NPts, Order, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief A refused spline that holds its first waypoint @p p0. */
template<size_t NPts, size_t Order, typename T>
[[nodiscard]] constexpr SplineResult<NPts, Order, T> failed_spline(T p0, DesignStatus status) {
    SplineResult<NPts, Order, T> sp{};
    sp.coeffs[0][0] = p0;
    sp.end_position = p0;
    detail::set_status(sp, status);
    return sp;
}

/** @brief Whether the waypoints make a spline: finite, at knots that increase, over a span the scalar holds. */
template<size_t NPts, typename T>
[[nodiscard]] constexpr bool spline_waypoints_ok(const damp::array<T, NPts>& knots, const damp::array<T, NPts>& points) {
    bool ok = damp::isfinite(points[0]) && damp::isfinite(knots[0]) && damp::isfinite(knots[NPts - 1] - knots[0]);
    for (size_t i = 1; i < NPts; ++i) {
        ok = ok && damp::isfinite(points[i]) && damp::isfinite(knots[i]) && damp::finite_positive(knots[i] - knots[i - 1]);
    }
    return ok;
}

/** @brief What closes a spline's system at its two ends. */
enum class SplineEnds : uint8_t {
    clamped, ///< Derivatives given at each end
    periodic ///< The last knot is the first
};

/**
 * @brief The spline's linear system, solved knot by knot
 *
 * The unknowns at a knot are the Taylor coefficients 1 … Order − 1 there, in the time u = τ/h of the
 * segment that starts at it, so no entry holds a power of a time. A segment through its two waypoints then
 * gives those at its other end, one row each, in units of the shorter of the two segments that meet there.
 * Only a segment's own rows and those left over from the knots before it hold a knot's unknowns, so
 * eliminating them with partial pivoting takes a window of rows, and is the elimination
 * of the whole system: the memory and the time are linear in the number of waypoints.
 *
 * A periodic spline's first knot is its last. Its unknowns stay in the rows as a border, and close the
 * system at the end.
 *
 * @see "Stable Parallel Algorithms for Two-Point Boundary Value Problems" (Wright, SIAM J. Sci. Stat.
 *      Comput. 13(3), 1992), the elimination of a two-point boundary value problem's rows with the border
 */
template<size_t NPts, size_t Order, SplineEnds kEnds, typename T>
struct SplineSystem {
    static constexpr bool   kPeriodic = kEnds == SplineEnds::periodic;
    static constexpr size_t kSegments = NPts - 1;
    static constexpr size_t NK = Order - 1;                    ///< Unknowns at a knot
    static constexpr size_t kHeld = kPeriodic ? NK : (NK / 2); ///< Rows left for the next knot
    static constexpr size_t kBorder = kPeriodic ? NK : 0;      ///< The first knot's unknowns, kept in each row
    static constexpr size_t kRhs = (2 * NK) + kBorder;         ///< Column of the right-hand side
    using Row = damp::array<T, kRhs + 1>;                      ///< On a knot's unknowns, the next one's, the border, and the right-hand side
    using Ends = damp::array<T, NK / 2>;                       ///< The derivatives clamped at an end

    damp::array<damp::array<Row, NK>, kSegments> upper{};  ///< Each knot's unknowns, from the next one's
    damp::array<Row, kHeld + NK>                 window{}; ///< The rows that hold the knot being eliminated

    /** @brief The segment's rows: the Taylor coefficients at its end are those the next knot holds, for a segment of length @p h that rises by @p rise before one of length @p after. */
    constexpr void add_segment(T h, T rise, T after) {
        const T unit = damp::min(h, after);
        for (size_t d = 1; d <= NK; ++d) {
            const T own = damp::pow(unit / h, static_cast<int>(d));
            const T top = binomial<T>(Order, d); // the last coefficient is what the rise leaves to it
            Row&    r = window[kHeld + d - 1];
            r = {};
            for (size_t j = 1; j <= NK; ++j) {
                r[j - 1] = own * (((j >= d) ? binomial<T>(j, d) : T{0}) - top);
            }
            r[NK + d - 1] = -damp::pow(unit / after, static_cast<int>(d));
            r[kRhs] = -own * top * rise;
        }
    }

    /** @brief Eliminate the knot @p k from the window, and move what is left onto the next one. False on a pivot of 0. */
    [[nodiscard]] constexpr bool eliminate(size_t k) {
        for (size_t c = 0; c < NK; ++c) {
            size_t pivot = c;
            for (size_t i = c + 1; i < window.size(); ++i) {
                pivot = (damp::abs(window[i][c]) > damp::abs(window[pivot][c])) ? i : pivot;
            }
            const Row p = window[pivot];
            window[pivot] = window[c];
            window[c] = p;
            if (!damp::finite_positive(damp::abs(p[c]))) {
                return false;
            }
            for (size_t i = c + 1; i < window.size(); ++i) {
                const T factor = window[i][c] / p[c];
                for (size_t j = c + 1; j <= kRhs; ++j) {
                    window[i][j] -= factor * p[j];
                }
            }
            upper[k][c] = p;
        }
        for (size_t i = 0; i < kHeld; ++i) {
            Row next = window[NK + i];
            for (size_t j = 0; j < NK; ++j) {
                next[j] = next[NK + j];
                next[NK + j] = T{0};
            }
            window[i] = next;
        }
        return true;
    }

    /** @brief The spline through @p points at @p knots, its derivatives 1 … (Order − 1)/2 at the ends @p first and @p last where they are clamped. */
    [[nodiscard]] constexpr SplineResult<NPts, Order, T> solve(
        const damp::array<T, NPts>& knots, const damp::array<T, NPts>& points, const Ends& first, const Ends& last
    ) {
        damp::array<T, kSegments> h{};
        damp::array<T, kSegments> rise{}; // fenced, or fast-math spreads two far waypoints over the system, which loses their difference
        for (size_t k = 0; k < kSegments; ++k) {
            h[k] = knots[k + 1] - knots[k];
            rise[k] = formed(points[k + 1] - points[k]);
        }
        const T    after_last = kPeriodic ? h[0] : h[kSegments - 1]; // the time the last knot's unknowns are in
        const auto clamp_end = [](Row& r, size_t m, T value, T unit) {
            r = {};
            r[m] = T{1};
            r[kRhs] = value * damp::pow(unit, static_cast<int>(m + 1)) / factorial<T>(m + 1);
        };
        for (size_t m = 0; m < kHeld; ++m) {
            if constexpr (kPeriodic) { // the first knot is the border
                window[m][m] = T{1};
                window[m][(2 * NK) + m] = T{-1};
            } else {
                clamp_end(window[m], m, first[m], h[0]);
            }
        }
        for (size_t k = 0; k < kSegments; ++k) {
            add_segment(h[k], rise[k], (k + 1 < kSegments) ? h[k + 1] : after_last);
            if (!eliminate(k)) {
                return failed_spline<NPts, Order, T>(points[0], DesignStatus::singular);
            }
        }

        // The last knot: what is left on it, with its clamped derivatives, or with the border, which it is.
        Matrix<NK, NK, T> A{};
        ColVec<NK, T>     b{};
        for (size_t i = 0; i < NK; ++i) {
            if constexpr (!kPeriodic) {
                if (i >= kHeld) {
                    clamp_end(window[i], i - kHeld, last[i - kHeld], after_last);
                }
            }
            for (size_t j = 0; j < NK; ++j) {
                A(i, j) = window[i][j] + (kPeriodic ? window[i][(kRhs - NK) + j] : T{0});
            }
            b[i] = window[i][kRhs];
        }
        const auto solved = mat::solve(A, b);
        if (!solved) {
            return failed_spline<NPts, Order, T>(points[0], DesignStatus::singular);
        }

        SplineResult<NPts, Order, T> sp{};
        sp.knots = knots;
        sp.duration = knots[kSegments] - knots[0];
        const ColVec<NK, T> end = solved.value();
        ColVec<NK, T>       x = end; // the next knot's unknowns
        for (size_t k = kSegments; k-- > 0;) {
            ColVec<NK, T> own{};
            for (size_t i = NK; i-- > 0;) {
                const Row& r = upper[k][i];
                T          s = r[kRhs];
                for (size_t j = 0; j < NK; ++j) {
                    s -= r[NK + j] * x[j];
                    if constexpr (kPeriodic) {
                        s -= r[(2 * NK) + j] * end[j];
                    }
                }
                for (size_t j = i + 1; j < NK; ++j) {
                    s -= r[j] * own[j];
                }
                own[i] = s / r[i];
            }
            x = own;

            auto& c = sp.coeffs[k];
            T     top = rise[k]; // the last coefficient: what the others leave of the rise
            T     per{1};        // h⁻ʲ
            c[0] = points[k];
            for (size_t j = 1; j <= Order; ++j) {
                const T in_u = (j < Order) ? x[(j < Order) ? j - 1 : 0] : top;
                top -= in_u;
                per /= h[k];
                c[j] = in_u * per;
                if (!damp::finite_positive(per) || !damp::isfinite(c[j])) { // past the scalar's range
                    return failed_spline<NPts, Order, T>(points[0], DesignStatus::not_converged);
                }
            }
        }
        if constexpr (!kPeriodic) { // the start as given, and not through the scaled time and back
            for (size_t m = 0; m < first.size(); ++m) {
                sp.coeffs[0][m + 1] = first[m] / factorial<T>(m + 1);
            }
        }
        sp.end_position = points[kSegments];
        sp.end_velocity = kPeriodic ? sp.coeffs[0][1] : last[0];
        set_status(sp, DesignStatus::ok);
        return sp;
    }
};

} // namespace detail

/**
 * @brief Designs the spline of either order, with its derivatives given at both ends.
 *
 * Designs a spline of either order through waypoints at given times: design::cubic_spline and
 * design::quintic_spline are its two orders by name.
 *
 * @tparam Order 3 (cubic) or 5 (quintic)
 * @param times    When it passes each waypoint [s], strictly increasing; `eval` is on this clock
 * @param points   The waypoints
 * @param start    Velocity at the first waypoint, and for a quintic the acceleration: at rest where left out. Its
 *                 position is the waypoint's, and is not given
 * @param end      The same at the last waypoint
 * @return The spline, a @ref SplineResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a derivative at an end that
 *   the order cannot hold.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 *
 * @par Algorithm
 * The coefficients solve one banded system, eliminated knot by knot with partial pivoting, so memory and time are
 * linear in the number of waypoints: a microcontroller can plan a long list at start-up.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §4.4
 */
template<size_t Order, size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, Order, T> spline(
    const damp::array<T, NPts>&              times,
    const damp::array<T, NPts>&              points,
    const trajectory::TrajectoryBoundary<T>& start = trajectory::TrajectoryBoundary<T>{},
    const trajectory::TrajectoryBoundary<T>& end = trajectory::TrajectoryBoundary<T>{}
) {
    static_assert(Order == 3 || Order == 5, "spline Order is 3 (cubic) or 5 (quintic)");
    constexpr size_t kEndRows = (Order - 1) / 2; // velocity, and acceleration for quintic

    const bool no_positions = !(damp::abs(start.position) > T{0}) && !(damp::abs(end.position) > T{0});
    if (!detail::spline_waypoints_ok(times, points) || !detail::holds_boundary<1 + kEndRows>(start) || !detail::holds_boundary<1 + kEndRows>(end) || !no_positions) {
        return detail::failed_spline<NPts, Order, T>(points[0], DesignStatus::invalid_parameter);
    }

    const auto               d_start = trajectory::as_jet<1 + kEndRows>(start);
    const auto               d_end = trajectory::as_jet<1 + kEndRows>(end);
    damp::array<T, kEndRows> first{};
    damp::array<T, kEndRows> last{};
    for (size_t m = 0; m < kEndRows; ++m) {
        first[m] = d_start[m + 1];
        last[m] = d_end[m + 1];
    }
    return detail::SplineSystem<NPts, Order, detail::SplineEnds::clamped, T>{}.solve(times, points, first, last);
}

/**
 * @brief Designs the cubic spline, with its velocity given at both ends.
 *
 * Designs a move that passes through waypoints at given times, with a continuous acceleration. Its jerk steps at
 * each waypoint: where that matters, use design::quintic_spline.
 *
 * @code
 * constexpr damp::array kTimes{0.0, 1.0, 2.5, 4.0};  // [s]
 * constexpr damp::array kPoints{0.0, 1.0, 0.5, 2.0};
 * constexpr auto kMove = design::cubic_spline(kTimes, kPoints);
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @param times    When it passes each waypoint [s], strictly increasing
 * @param points   The waypoints
 * @param start    Velocity at the first waypoint, at rest where left out
 * @param end      The same at the last waypoint
 * @return The spline, a @ref SplineResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a derivative at an end that
 *   the order cannot hold.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 3, T> cubic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points,
    const trajectory::TrajectoryBoundary<T>& start = trajectory::TrajectoryBoundary<T>{},
    const trajectory::TrajectoryBoundary<T>& end = trajectory::TrajectoryBoundary<T>{}
) {
    return spline<3>(times, points, start, end);
}

/**
 * @brief Designs the quintic spline, with its velocity and acceleration given at both ends.
 *
 * Designs a move that passes through waypoints at given times, with a continuous jerk and snap. It swings wider
 * between uneven waypoints than design::cubic_spline does.
 *
 * @code
 * constexpr damp::array kTimes{0.0, 1.0, 2.5, 4.0};  // [s]
 * constexpr damp::array kPoints{0.0, 1.0, 0.5, 2.0};
 * constexpr auto kMove = design::quintic_spline(kTimes, kPoints);
 * static constinit trajectory::Trajectory move{kMove.as<float>()};
 * @endcode
 *
 * @param times    When it passes each waypoint [s], strictly increasing
 * @param points   The waypoints
 * @param start    Velocity and acceleration at the first waypoint, at rest where left out
 * @param end      The same at the last waypoint
 * @return The spline, a @ref SplineResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a derivative at an end that
 *   the order cannot hold.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 5, T> quintic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points,
    const trajectory::TrajectoryBoundary<T>& start = trajectory::TrajectoryBoundary<T>{},
    const trajectory::TrajectoryBoundary<T>& end = trajectory::TrajectoryBoundary<T>{}
) {
    return spline<5>(times, points, start, end);
}

/**
 * @brief Designs the periodic spline of either order.
 *
 * Designs a spline that repeats, for a cycle such as a cam's: design::periodic_cubic_spline and
 * design::periodic_quintic_spline are its two orders by name. A clamped spline would step in acceleration
 * at every turn.
 *
 * @tparam Order 3 (cubic) or 5 (quintic)
 * @param times   When it passes each waypoint, strictly increasing: seconds, or a cam's leader position
 * @param points  The waypoints, the last equal to the first
 * @param tol     How far the last may be from the first, relative to the largest waypoint (≥ 0)
 * @return The spline, a @ref SplineResult.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a last waypoint that is not the first.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 *
 * @see "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §4.4
 */
template<size_t Order, size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, Order, T> periodic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points, T tol = default_tol<T>()
) {
    static_assert(Order == 3 || Order == 5, "periodic_spline Order is 3 (cubic) or 5 (quintic)");

    T scale{0};
    for (size_t i = 0; i < NPts; ++i) {
        scale = damp::max(scale, damp::abs(points[i]));
    }
    if (!detail::spline_waypoints_ok(times, points) || !damp::finite_non_negative(tol)
        || damp::abs(points[0] - points[NPts - 1]) > tol * scale) {
        return detail::failed_spline<NPts, Order, T>(points[0], DesignStatus::invalid_parameter);
    }

    return detail::SplineSystem<NPts, Order, detail::SplineEnds::periodic, T>{}.solve(times, points, {}, {});
}

/**
 * @brief Designs the periodic cubic spline.
 *
 * Designs a cubic spline that repeats, for a cycle such as a cam's: its acceleration is continuous across the wrap.
 *
 * @param times   When it passes each waypoint, strictly increasing: seconds, or a cam's leader position
 * @param points  The waypoints, the last equal to the first
 * @param tol     How far the last may be from the first, relative to the largest waypoint (≥ 0)
 * @return The spline, a @ref SplineResult.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a last waypoint that is not the first.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 3, T> periodic_cubic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points, T tol = default_tol<T>()
) {
    return periodic_spline<3>(times, points, tol);
}

/**
 * @brief Designs the periodic quintic spline.
 *
 * Designs a quintic spline that repeats, for a cycle such as a cam's: its jerk and snap are continuous across the wrap.
 *
 * @param times   When it passes each waypoint, strictly increasing: seconds, or a cam's leader position
 * @param points  The waypoints, the last equal to the first
 * @param tol     How far the last may be from the first, relative to the largest waypoint (≥ 0)
 * @return The spline, a @ref SplineResult.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a last waypoint that is not the first.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
 */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 5, T> periodic_quintic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points, T tol = default_tol<T>()
) {
    return periodic_spline<5>(times, points, tol);
}

} // namespace damp::design

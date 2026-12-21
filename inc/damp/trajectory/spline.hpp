// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file spline.hpp
 * @brief Designs splines through waypoints at given times: cubic (C²) and quintic (C⁴), clamped or periodic.
 *
 * Interpolates a list of waypoints with one piecewise polynomial per interval,
 * joined so the whole curve is globally smooth. Two families:
 * - Cubic (Order 3) — C² (continuous acceleration). Solved by matching
 *   position at both ends of each segment, continuity of velocity and acceleration
 *   at interior knots, and clamped end velocities.
 * - Quintic (Order 5) — C⁴ (continuous jerk *and* snap). Adds continuity of
 *   jerk and snap at interior knots, and clamped end velocity + acceleration.
 *
 * The coefficients come from one banded system, eliminated knot by knot, so memory and time are
 * linear in the number of waypoints: a design at start-up on a microcontroller takes a long list.
 *
 * @code
 * #include "damp/trajectory/spline.hpp"
 * using namespace damp;
 * using namespace damp::trajectory;
 *
 * constexpr damp::array<double, 4> t = {0.0, 1.0, 2.5, 4.0};
 * constexpr damp::array<double, 4> p = {0.0, 1.0, 0.5, 2.0};
 * constexpr auto prof = design::cubic_spline(t, p);  // clamped v = 0 at ends
 * static_assert(prof.success);
 *
 * Trajectory traj{prof};
 * while (!traj.done()) {
 *     auto [pos, vel, acc, jerk] = traj.step(dt);
 * }
 * @endcode
 *
 * @see L. Biagiotti & C. Melchiorri, "Trajectory Planning for Automatic Machines
 *      and Robots," Springer, 2008, §4.4 (cubic/quintic multi-segment splines).
 * @see polynomial.hpp for the single-segment case and the min-jerk / min-snap
 *      derivative-optimal wrappers.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/binomial.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/segment.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/trajectory/detail/profile_rules.hpp"
#include "damp/trajectory/profile_trajectory.hpp" // IWYU pragma: export
#include "damp/trajectory/trajectory_types.hpp"   // IWYU pragma: export

namespace damp::design {

/**
 * @brief A synthesized multi-waypoint spline: per-segment polynomial coefficients
 *        (ascending power, in segment-local time) plus the knot times.
 *
 * @tparam NPts  Number of waypoints (≥ 2)
 * @tparam Order Segment polynomial order: 3 (cubic, C²) or 5 (quintic, C⁴)
 * @tparam T     Scalar type
 */
template<size_t NPts, size_t Order, typename T = double>
struct [[nodiscard]] SplineResult {
    static_assert(NPts >= 2, "a spline needs at least two waypoints");
    static_assert(Order == 3 || Order == 5, "spline Order is 3 (cubic, C²) or 5 (quintic, C⁴)");

    static constexpr size_t NSeg = NPts - 1;
    static constexpr size_t NumCoeffs = Order + 1;

    damp::array<T, NPts>                         knots{};                             ///< knot times, as given
    damp::array<damp::array<T, NumCoeffs>, NSeg> coeffs{};                            ///< per-segment coeffs, local time τ = t − knots[k]
    T                                            duration{T{0}};                      ///< from the first knot to the last
    bool                                         success{false};                      ///< status == DesignStatus::ok
    DesignStatus                                 status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the time of the first knot, where the move starts. */
    [[nodiscard]] constexpr T start_time() const { return knots[0]; }

    /** @brief Returns the time the move ends: the last knot, or start_time() + duration where that rounds below it. */
    [[nodiscard]] constexpr T end_time() const { return damp::min(knots[NSeg], knots[0] + duration); }

    /**
     * @brief Returns the position and its derivatives at time t, on the clock of the knots.
     *
     * Outside the move (before the first knot, or from the last on) the state is held at the boundary
     * position and velocity; acceleration and higher derivatives are zero. A failed design holds
     * its first waypoint. The segment is found by binary search over the knots, at
     * most ⌈log₂ NSeg⌉ halvings.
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
        const bool   outside = (t < start_time()) || (t >= end_time());
        const T      tc = damp::clamp(t, knots[0], knots[NSeg]);
        const size_t k = detail::segment_at<NSeg>(NSeg, tc, [this](size_t j) { return knots[j]; });
        return detail::held_outside(detail::polynomial_jet<NOut>(coeffs[k], tc - knots[k]), outside);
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
    static constexpr size_t NSeg = NPts - 1;
    static constexpr size_t NK = Order - 1;                    ///< Unknowns at a knot
    static constexpr size_t kHeld = kPeriodic ? NK : (NK / 2); ///< Rows left for the next knot
    static constexpr size_t kBorder = kPeriodic ? NK : 0;      ///< The first knot's unknowns, kept in each row
    static constexpr size_t kRhs = (2 * NK) + kBorder;         ///< Column of the right-hand side
    using Row = damp::array<T, kRhs + 1>;                      ///< On a knot's unknowns, the next one's, the border, and the right-hand side
    using Ends = damp::array<T, NK / 2>;                       ///< The derivatives clamped at an end

    damp::array<damp::array<Row, NK>, NSeg> upper{};  ///< Each knot's unknowns, from the next one's
    damp::array<Row, kHeld + NK>            window{}; ///< The rows that hold the knot being eliminated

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
        damp::array<T, NSeg> h{};
        for (size_t k = 0; k < NSeg; ++k) {
            h[k] = knots[k + 1] - knots[k];
        }
        const T    after_last = kPeriodic ? h[0] : h[NSeg - 1]; // the time the last knot's unknowns are in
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
        for (size_t k = 0; k < NSeg; ++k) {
            add_segment(h[k], points[k + 1] - points[k], (k + 1 < NSeg) ? h[k + 1] : after_last);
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
        sp.duration = knots[NSeg] - knots[0];
        const ColVec<NK, T> end = solved.value();
        ColVec<NK, T>       x = end; // the next knot's unknowns
        for (size_t k = NSeg; k-- > 0;) {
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
            T     top = points[k + 1] - points[k]; // the last coefficient: what the others leave of the rise
            T     per{1};                          // h⁻ʲ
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
        set_status(sp, DesignStatus::ok);
        return sp;
    }
};

} // namespace detail

/**
 * @brief Designs a spline through waypoints at given times, its derivatives given at both ends.
 *
 * Designs a spline of either order through waypoints at given times: design::cubic_spline and
 * design::quintic_spline are its two orders by name.
 *
 * Each of the `NPts − 1` segments is a degree-`Order` polynomial through its two waypoints, with
 * derivatives `1 … Order−1` continuous at the interior knots and the end conditions clamped (the
 * velocity for cubic; velocity and acceleration for quintic).
 *
 * @tparam Order 3 (cubic, C²) or 5 (quintic, C⁴ — jerk- and snap-continuous)
 * @param times    Strictly increasing knot times; eval is on their clock.
 * @param points   Waypoint positions.
 * @param start    Velocity at the first knot, and for a quintic the acceleration; at rest where left out.
 *                 Its position is the waypoint's, and is not given.
 * @param end      The same at the last knot.
 * @return The spline, a @ref SplineResult for a Trajectory to play.
 *
 * @par Errors
 * - `invalid_parameter`: times that do not increase, an input that is not finite, or a derivative at an end that
 *   the order cannot hold.
 * - `singular` or `not_converged`: the scalar cannot hold the system or the coefficients.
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

    const auto               d_start = start.template as_jet<1 + kEndRows>();
    const auto               d_end = end.template as_jet<1 + kEndRows>();
    damp::array<T, kEndRows> first{};
    damp::array<T, kEndRows> last{};
    for (size_t m = 0; m < kEndRows; ++m) {
        first[m] = d_start[m + 1];
        last[m] = d_end[m + 1];
    }
    return detail::SplineSystem<NPts, Order, detail::SplineEnds::clamped, T>{}.solve(times, points, first, last);
}

/** @brief Designs a cubic spline through waypoints at given times: position, velocity, and acceleration are continuous (C²), with the velocities given at its ends. */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 3, T> cubic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points,
    const trajectory::TrajectoryBoundary<T>& start = trajectory::TrajectoryBoundary<T>{},
    const trajectory::TrajectoryBoundary<T>& end = trajectory::TrajectoryBoundary<T>{}
) {
    return spline<3>(times, points, start, end);
}

/** @brief Designs a quintic spline through waypoints at given times: four derivatives are continuous (C⁴), with the velocities and accelerations given at its ends. */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 5, T> quintic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points,
    const trajectory::TrajectoryBoundary<T>& start = trajectory::TrajectoryBoundary<T>{},
    const trajectory::TrajectoryBoundary<T>& end = trajectory::TrajectoryBoundary<T>{}
) {
    return spline<5>(times, points, start, end);
}

/**
 * @brief Designs a spline that repeats, its derivatives continuous across the wrap.
 *
 * Designs a spline that repeats through waypoints at given times, for a cycle such as a cam's:
 * design::periodic_cubic_spline and design::periodic_quintic_spline are its two orders by name.
 *
 * Same interior interpolation/continuity as @ref spline, but the clamped end rows are
 * replaced by wrap conditions @f$ s_0^{(d)}(0) = s_{\mathrm{last}}^{(d)}(h_L) @f$ for
 * @f$ d = 1,\ldots,\mathrm{Order}-1 @f$. First and last waypoint positions must match
 * (closed curve); otherwise `success` is false.
 *
 * Use for electronic cams over one leader cycle (design::cam_profile).
 *
 * @note Compare with a clamped spline: a cyclic cam needs this or the wrap has an
 *       acceleration step every revolution.
 * @see cam.hpp, Biagiotti & Melchiorri §4.4 / §7
 * @tparam Order 3 (cubic, C²) or 5 (quintic, C⁴)
 * @param times   Strictly increasing knot times.
 * @param points  Waypoint positions, the last equal to the first.
 * @param tol     How far the last may be from the first, relative to the largest waypoint magnitude (≥ 0).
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

/** @brief Designs a periodic cubic spline: position, velocity, and acceleration are continuous across the wrap. */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 3, T> periodic_cubic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points, T tol = default_tol<T>()
) {
    return periodic_spline<3>(times, points, tol);
}

/** @brief Designs a periodic quintic spline: four derivatives are continuous across the wrap. */
template<size_t NPts, typename T = double>
[[nodiscard]] constexpr SplineResult<NPts, 5, T> periodic_quintic_spline(
    const damp::array<T, NPts>& times, const damp::array<T, NPts>& points, T tol = default_tol<T>()
) {
    return periodic_spline<5>(times, points, tol);
}

} // namespace damp::design

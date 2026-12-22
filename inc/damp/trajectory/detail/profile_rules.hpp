// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file profile_rules.hpp
 * @brief What the designs of the motion profiles share
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp" // formed
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/trajectory/trajectory_types.hpp"

namespace damp::design::detail {

/** @brief One end of one axis's move, as the solvers take it. */
template<typename T>
struct MoveEnd {
    T position{0};
    T velocity{0};
    T acceleration{0};
    T jerk{0};

    /** @brief The first N of them, 0 past the jerk. */
    template<size_t N>
    [[nodiscard]] constexpr trajectory::Jet<N, T> as_jet() const {
        const T               all[4] = {position, velocity, acceleration, jerk};
        trajectory::Jet<N, T> j{};
        for (size_t k = 0; k < damp::min(N, size_t{4}); ++k) {
            j[k] = all[k];
        }
        return j;
    }
};

/** @brief @p end as a jet of length N, as `end.as_jet<N>()`, for a template. */
template<size_t N, typename T>
[[nodiscard]] constexpr trajectory::Jet<N, T> as_jet(const MoveEnd<T>& end) {
    return end.template as_jet<N>();
}

/** @brief k!, exact while it fits the mantissa of @p T. */
template<typename T>
[[nodiscard]] constexpr T factorial(size_t k) {
    T f{1};
    for (size_t i = 2; i <= k; ++i) {
        f *= static_cast<T>(i);
    }
    return f;
}

/**
 * @brief The derivatives 0 … NOut − 1 of the polynomial of ascending coefficients @p c at @p t, by
 *        Horner's rule on the Taylor coefficients (repeated synthetic division); 0 past its order
 */
template<size_t NOut, size_t N, typename T>
[[nodiscard]] constexpr trajectory::Jet<NOut, T> polynomial_jet(const damp::array<T, N>& c, T t) {
    trajectory::Jet<NOut, T> b{}; // b[k] gathers p⁽ᵏ⁾(t)/k!
    b[0] = c[N - 1];
    for (size_t i = N - 1; i-- > 0;) {
        for (size_t k = NOut - 1; k > 0; --k) {
            b[k] = (b[k] * t) + b[k - 1];
        }
        b[0] = (b[0] * t) + c[i];
    }
    for (size_t k = 2; k < NOut; ++k) {
        b[k] *= factorial<T>(k);
    }
    return b;
}

/**
 * @brief @p jet held outside its move, taken at the start where @p before and past the end where @p after: the position
 *        and the velocity of that end stay, and what is above them is 0
 *
 * A polynomial in the time from its start is exact there and rounds at its end, by its terms, which are larger than what
 * is left of them. A velocity left so would be held for good, so the end is the one the move was asked for, which its
 * result stores.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr trajectory::Jet<N, T> held_outside(trajectory::Jet<N, T> jet, bool before, bool after, T end_position, T end_velocity) {
    jet[0] = after ? end_position : jet[0];
    if constexpr (N > 1) {
        jet[1] = after ? end_velocity : jet[1];
    }
    for (size_t k = 2; k < N; ++k) {
        jet[k] = (before || after) ? T{0} : jet[k];
    }
    return jet;
}

/**
 * @brief Whether an end of a move is one its design can hold: finite, with nothing in the derivatives from
 *        order @p Held on, for which it has no condition
 */
template<size_t Held, typename T>
[[nodiscard]] constexpr bool holds_boundary(const MoveEnd<T>& end) {
    const auto d = detail::as_jet<4>(end);
    bool       ok = true;
    for (size_t k = 0; k < 4; ++k) {
        ok = ok && damp::isfinite(d[k]) && (k < Held || !(damp::abs(d[k]) > T{0}));
    }
    return ok;
}

/** @brief A move by the speed it peaks at. The changes of speed are held as they are, exact beside an end speed, where the distance goes by them. */
template<typename T>
struct PeakPlan {
    T peak{0};      ///< Speed between the two ramps, signed
    T to_peak{0};   ///< The peak less the start speed
    T from_peak{0}; ///< The end speed less the peak
    T cruise{0};    ///< Time at the peak [s]
    T trim{0};      ///< An S-curve's that never comes to acceleration 0 between its ramps: what each leaves out beside the peak [s]
};

/** @brief What the two ramps of a move take and cover. */
template<typename T>
struct Covered {
    T time{0};
    T distance{0}; ///< Signed
};

/**
 * @brief A move of the least time between two speeds, as a ramp to a peak, a cruise there, and a ramp from it.
 *
 * @p Axis gives the ramps and the peak of a move too short to cruise:
 * - `covered(plan)`: what the least-time ramps to and from the peak of a plan take and cover;
 * - `short_peak(move, dir, left)`: the plan that peaks short of max_velocity, on the side @p dir of the end speeds,
 *   where the direct ramp leaves @p left of the distance.
 *
 * Why this is the least time, by an argument of Damp's own, which the tests hold to a search over every move and to
 * Ruckig's times: of all the moves that take a time T, one has the greatest speed at every instant,
 * the fastest ramp from the start speed, max_velocity, and the fastest ramp to the end speed, joined as soon as
 * the limits let them. It covers the greatest distance x⁺(T), and its mirror image the least, x⁻(T). Both start
 * from the direct ramp's distance, the only one its time leaves, so the least time for a distance past that is the
 * first T at which x⁺(T) reaches it, and for one short of it the first at which x⁻(T) does.
 *
 * As the peak leaves the end speeds, x⁺ falls at most until the peak passes 0 and rises from there on. So from the
 * direct ramp's distance up it takes each value once, and one equation gives the peak.
 *
 * That holds for a start within max_velocity. One past it brakes to max_velocity first: at one deceleration that is the
 * same ramp, and what a jerk limit makes of it is ScurveAxis::fastest's.
 *
 * With an acceleration at an end, Vi and Vf are the speeds at which the jerk brings it to 0. The argument is the same, as
 * the greatest speed at every instant is still the start's fastest ramp, the end's, and a phase at −max_jerk that joins
 * them. That phase may join them before the acceleration comes to 0, and such moves come first, in ScurveAxis::fastest.
 */
template<typename Axis, typename T>
struct LeastTimeMove {
    Axis axis{};      ///< The axis's ramps
    T    h{0};        ///< Distance, signed
    T    Vi{0};       ///< Start speed
    T    Vf{0};       ///< End speed
    T    Vmax{0};     ///< Speed limit
    T    rounding{0}; ///< What the positions resolve, of which a distance is only the difference

    /**
     * @brief The plan that peaks @p m past @p base, without a cruise
     *
     * A short move's @p m is far below the rounding of its speeds. The differences are fenced, or fast-math takes
     * the changes of speed from the rounded peak, which has lost it (clang does), and the ramps miss the distance.
     */
    [[nodiscard]] constexpr PeakPlan<T> peak_at(T base, T m) const {
        return {.peak = base + m, .to_peak = detail::formed(base - Vi) + m, .from_peak = detail::formed(Vf - base) - m};
    }

    /** @brief How far the two ramps of @p plan fall short of the distance. */
    [[nodiscard]] constexpr T left(const PeakPlan<T>& plan) const {
        return h - axis.covered(plan).distance;
    }

    /** @brief The rounding of what a ramp leaves of the distance, where it may reach @p reach. */
    [[nodiscard]] constexpr T tolerance(T reach) const { return (T{32} * damp::eps<T>() * (reach + damp::abs(h))) + rounding; }

    /** @brief The plan of the least time. */
    [[nodiscard]] constexpr PeakPlan<T> fastest() const {
        const PeakPlan<T> direct = peak_at(Vf, T{0});
        const Covered<T>  ramp = axis.covered(direct);
        const T           short_of = h - ramp.distance;
        if (damp::abs(short_of) <= tolerance((damp::abs(Vi) + damp::abs(Vf)) * ramp.time)) {
            return direct; // one ramp covers the distance, to its rounding
        }
        return beyond((short_of > T{0}) ? T{1} : T{-1}, short_of);
    }

    /** @brief The plan of the least time that peaks on the side @p dir of both end speeds, where the direct ramp leaves @p short_of. */
    [[nodiscard]] constexpr PeakPlan<T> beyond(T dir, T short_of) const {
        PeakPlan<T> cruising = peak_at(dir * Vmax, T{0});
        const T     room = dir * left(cruising);
        if (room >= T{0}) {
            cruising.cruise = room / Vmax;
            return cruising;
        }
        return axis.short_peak(*this, dir, short_of);
    }
};

} // namespace damp::design::detail

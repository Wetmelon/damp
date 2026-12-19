// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trajectory_types.hpp
 * @brief Defines the value types that describe a motion profile: its kinematic limits, its position, velocity, and acceleration at a time, and the derivative chain and boundary conditions of a polynomial profile.
 *
 * These are the value types a motion profile is written in. Damp has no profile
 * generator yet (no trapezoid, S-curve, or polynomial planner): a planner of your own
 * fills them, and the Actuators blocks read them.
 * - `TrajectoryState` holds the command at one time, position to jerk: what `ServoBank`
 *   turns into drive setpoints.
 * - `TrajectoryLimits` holds the kinematic bounds, the velocity, acceleration,
 *   deceleration, and jerk limits a planner keeps to.
 * - `Jet` holds an order-N derivative chain, for a profile of an order beyond jerk.
 * - `TrajectoryBoundary` holds the endpoint conditions of a polynomial profile,
 *   position to jerk.
 *
 * Each is a `constexpr` aggregate in your own length unit (rad, m, or counts), with
 * time in seconds.
 *
 * @see ServoBank, ServoAxis
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {

/**
 * @brief Holds the velocity, acceleration, deceleration, and jerk limits of a trapezoidal or S-curve motion profile.
 *
 * @p max_acceleration bounds the approach-to-cruise ramp and @p max_deceleration
 * the approach-to-target ramp (they may differ). The velocity, acceleration, and
 * deceleration limits must be > 0, and the jerk limit too for an S-curve.
 *
 * Units are consistent with the caller's length unit LU: velocity LU/s,
 * acceleration LU/s², jerk LU/s³, and time in seconds. Use the same LU for position
 * endpoints.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct TrajectoryLimits {

    T max_velocity{T{0}};     ///< Velocity limit, |v| ≤ max_velocity [LU/s] (> 0)
    T max_acceleration{T{0}}; ///< Acceleration limit Amax of the approach-to-cruise ramp [LU/s²] (> 0)
    T max_deceleration{T{0}}; ///< Deceleration limit Dmax of the approach-to-target ramp [LU/s²] (> 0)
    T max_jerk{T{0}};         ///< Jerk limit, |j| ≤ max_jerk [LU/s³] (> 0; S-curve only, ignored by a trapezoidal profile)

    /** @brief Returns true if the velocity, acceleration, and deceleration limits are finite and positive (the jerk limit is not required). */
    [[nodiscard]] constexpr bool valid() const {
        return damp::finite_positive(max_velocity) && damp::finite_positive(max_acceleration) && damp::finite_positive(max_deceleration);
    }

    /** @brief Returns true if the limits are valid and the jerk limit is also finite and positive (an S-curve). */
    [[nodiscard]] constexpr bool valid_jerk_limited() const { return valid() && damp::finite_positive(max_jerk); }
};

/**
 * @brief Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.
 *
 * It is a time-domain servo command for the feedforward inputs, and it stops at jerk,
 * which is enough for a trapezoidal profile, an S-curve, and cascade feedforward.
 * Polynomials of higher order (nonic and above) use Jet.
 *
 * Units match TrajectoryLimits: position [LU], velocity [LU/s], acceleration
 * [LU/s²], jerk [LU/s³]. Time arguments that produce a TrajectoryState are
 * in seconds.
 *
 * @tparam T Scalar type
 * @see Jet for order-N derivative chains
 */
template<typename T = double>
struct TrajectoryState {

    T position{T{0}};     ///< Commanded position [LU]
    T velocity{T{0}};     ///< Commanded velocity [LU/s]
    T acceleration{T{0}}; ///< Commanded acceleration [LU/s²]
    T jerk{T{0}};         ///< Commanded jerk [LU/s³] (meaningful for poly / S-curve)
};

/**
 * @brief Holds the position and its first N − 1 time derivatives of a scalar motion sample, d[k] = s⁽ᵏ⁾.
 *
 * @f$d[0]@f$ is position, @f$d[1]@f$ velocity, @f$d[2]@f$ acceleration, and so
 * on. @p N sets the order, so septic and nonic profiles and cam parameter maps can
 * carry snap and beyond, which TrajectoryState cannot.
 *
 * @tparam N Number of stored derivatives (including position as order 0)
 * @tparam T Scalar type
 */
template<size_t N, typename T = double>
struct Jet {
    static_assert(N >= 1, "Jet needs at least position (N >= 1)");

    static constexpr size_t size = N;

    damp::array<T, N> d{}; ///< d[k] = k-th derivative of the scalar sample

    /** @brief Returns a reference to the derivative of order @p i. */
    [[nodiscard]] constexpr T& operator[](size_t i) { return d[i]; }
    /** @brief Returns the derivative of order @p i. */
    [[nodiscard]] constexpr const T& operator[](size_t i) const { return d[i]; }

    /** @brief Returns the position, order 0. */
    [[nodiscard]] constexpr T position() const { return d[0]; }
    /** @brief Returns the velocity, order 1, or 0 if the jet stores none. */
    [[nodiscard]] constexpr T velocity() const {
        if constexpr (N > 1) {
            return d[1];
        }
        return T{0};
    }

    /** @brief Returns the acceleration, order 2, or 0 if the jet stores none. */
    [[nodiscard]] constexpr T acceleration() const {
        if constexpr (N > 2) {
            return d[2];
        }
        return T{0};
    }

    /** @brief Returns the jerk, order 3, or 0 if the jet stores none. */
    [[nodiscard]] constexpr T jerk() const {
        if constexpr (N > 3) {
            return d[3];
        }
        return T{0};
    }

    /** @brief Returns the snap, order 4, or 0 if the jet stores none. */
    [[nodiscard]] constexpr T snap() const {
        if constexpr (N > 4) {
            return d[4];
        }
        return T{0};
    }

    /** @brief Converts the jet to a TrajectoryState, dropping the orders from 4 up and leaving the orders the jet lacks at 0. */
    [[nodiscard]] constexpr TrajectoryState<T> as_trajectory_state() const {
        if constexpr (N > 3) {
            return TrajectoryState<T>{
                .position = d[0],
                .velocity = d[1],
                .acceleration = d[2],
                .jerk = d[3],
            };
        } else if constexpr (N > 2) {
            return TrajectoryState<T>{
                .position = d[0],
                .velocity = d[1],
                .acceleration = d[2],
            };
        } else if constexpr (N > 1) {
            return TrajectoryState<T>{.position = d[0], .velocity = d[1]};
        } else {
            return TrajectoryState<T>{.position = d[0]};
        }
    }

    /** @brief Converts the jet to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr Jet<N, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds the position and its time derivatives through jerk at one endpoint of a polynomial trajectory.
 *
 * It serves the cubic to septic polynomials (order up to 7). For nonic and above, use
 * a Jet of length @f$(\text{order}+1)/2@f$ instead.
 *
 * @tparam T Scalar type
 * @see Jet
 */
template<typename T = double>
struct TrajectoryBoundary {
    T position{T{0}};     ///< Position at the endpoint [LU]
    T velocity{T{0}};     ///< Velocity at the endpoint [LU/s]
    T acceleration{T{0}}; ///< Acceleration at the endpoint [LU/s²]
    T jerk{T{0}};         ///< Jerk at the endpoint [LU/s³]

    /** @brief Packs the conditions into a jet of length @p N; slots beyond jerk stay 0 and orders past @p N are dropped. */
    template<size_t N>
    [[nodiscard]] constexpr Jet<N, T> as_jet() const {
        Jet<N, T> j{};
        j.d[0] = position;
        if constexpr (N > 1) {
            j.d[1] = velocity;
        }
        if constexpr (N > 2) {
            j.d[2] = acceleration;
        }
        if constexpr (N > 3) {
            j.d[3] = jerk;
        }
        return j;
    }
};

namespace design::detail {

/** @brief k! (exact for modest k in float/double; used up through nonic BVP / jets). */
template<typename T>
constexpr T factorial(size_t k) {
    T f{1};
    for (size_t i = 2; i <= k; ++i) {
        f *= static_cast<T>(i);
    }
    return f;
}

/**
 * @brief Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative
 * coefficient of tⁱ. Zero when i < k.
 */
template<typename T>
constexpr T falling_factorial(size_t i, size_t k) {
    if (i < k) {
        return T{0};
    }
    T f{1};
    for (size_t m = 0; m < k; ++m) {
        f *= static_cast<T>(i - m);
    }
    return f;
}

} // namespace design::detail

namespace detail {

/** @brief ⌈log₂ n⌉, 0 for n ≤ 1: the halvings a binary search over n candidates needs. */
[[nodiscard]] consteval size_t ceil_log2(size_t n) {
    size_t bits = 0;
    while (bits < damp::numeric_limits<size_t>::digits && (size_t{1} << bits) < n) {
        ++bits;
    }
    return bits;
}

/**
 * @brief Index of the segment that holds `t`: the largest k < @p count with start(k) ≤ t,
 *        or 0 when there is none.
 *
 * For non-decreasing segment starts this is the index the scan "advance k from 0 while
 * start(k + 1) ≤ t" stops at, found by binary search in at most ⌈log₂ NMax⌉ halvings (a
 * fixed bound: NMax is a template size). start(0) is never read, so segment 0 also holds
 * every t before the first start. A NaN @p t compares false and returns 0.
 *
 * @tparam NMax  Most segments the caller can hold (≥ 1); @p count is clamped to it
 * @param count  Segments in use
 * @param t      Query time
 * @param start  Callable `size_t k → T`, the start time of segment k (called for 1 ≤ k < count)
 */
template<size_t NMax, typename T, typename Start>
[[nodiscard]] constexpr size_t segment_at(size_t count, T t, Start start) {
    static_assert(NMax >= 1, "a piecewise evaluator holds at least one segment");
    constexpr size_t kHalvings = ceil_log2(NMax);
    const size_t     n = (count < NMax) ? count : NMax;
    size_t           lo = 0;
    size_t           hi = (n > 0) ? (n - 1) : 0;
    for (size_t step = 0; step < kHalvings && lo < hi; ++step) {
        const size_t mid = lo + ((hi - lo + 1) / 2); // upper middle: lo < mid ≤ hi
        if (start(mid) <= t) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    return lo;
}

} // namespace detail

} // namespace damp

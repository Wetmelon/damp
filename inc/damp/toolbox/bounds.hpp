// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file bounds.hpp
 * @brief Holds the closed-interval limits of a state, output, or input vector, one interval per channel.
 *
 * Every limit in the library has the same shape: a closed interval
 * @f$[\,\text{lower}_i,\ \text{upper}_i\,]@f$ per channel. A set of state limits is a
 * `Bounds<Nx>` and a set of output or actuator limits is a `Bounds<Nu>`: the same type
 * on a different vector. The ends are column vectors, so they enter matrix expressions
 * directly. A scalar saturation pair is a `Bounds<1>`, `{.lower = lo, .upper = hi}`: the PID
 * output and integrator limits, the ESC and relay-autotune clamps and the SOGI-FLL
 * frequency range. The vector form carries the MPC input, move, and output limits and
 * the MHE state limits. Bounds::symmetric builds the symmetric box
 * @f$|x_i|\le \text{max}_i@f$.
 *
 * It holds hard constraints only. A soft or weighted constraint (an MPC cost
 * coefficient or a slack penalty per channel) pairs a `Bounds` with a weight, which
 * `Bounds` does not hold.
 *
 * A design's result holds its limits as `Bounds`, the box that its `ActuatorLimits`,
 * `OutputLimits`, or `StateLimits` option gave. A clamp of your own on a vector, a saturation
 * channel by channel, is `saturate(x)`, and `contains(x)` tests whether every channel is inside.
 *
 * @par Example
 * @code
 * // A two-input command, each clamped to its own range
 * constexpr Bounds<2> kBox{.lower = {-12.0, 0.0}, .upper = {12.0, 1.0}};
 * constexpr auto      u = kBox.saturate(ColVec{15.0, 0.5}); // 12, 0.5
 * static_assert(kBox.contains(u));
 * @endcode
 *
 * @see design::ActuatorLimits, design::OutputLimits, design::StateLimits, PIDController
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp" // clamp, numeric_limits
#include "damp/detail/convert.hpp"
#include "damp/detail/named_ends.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

namespace detail {

/**
 * @brief One end of a box in scalar U
 *
 * A finite end at or beyond max()/4 in T is unbounded and becomes ±max() of U, and so does a
 * finite end past the range of a narrower U: a plain cast of either to float would overflow, which
 * is undefined. A NaN or ±Inf end stays one, for Bounds::valid or a QP solve to refuse: it is
 * read by its bits before a comparison -ffast-math may fold.
 *
 * The one conversion of a bound to another scalar: Bounds::as end by end, and
 * convert_bounds on the bounds of a QP's rows (ActionGovernor::as, and as<U>() of
 * the MPC, MHE, and invariant-set results).
 */
template<typename U, typename T>
[[nodiscard]] constexpr U bound_as(T v) {
    if (!damp::isfinite(v)) {
        return static_cast<U>(v);
    }
    constexpr T unbounded = damp::numeric_limits<T>::max() / T{4};
    if (v >= unbounded) {
        return damp::numeric_limits<U>::max();
    }
    if (v <= -unbounded) {
        return -damp::numeric_limits<U>::max();
    }
    if constexpr (damp::numeric_limits<U>::max_exponent < damp::numeric_limits<T>::max_exponent) {
        constexpr T widest = static_cast<T>(damp::numeric_limits<U>::max()); // U is narrower: its range fits in T
        return static_cast<U>(damp::clamp(v, -widest, widest));
    }
    return static_cast<U>(v);
}

} // namespace detail

/**
 * @brief Limits each channel of a vector to a closed interval.
 *
 * An aggregate: `{.lower = -12.0, .upper = 12.0}` for one channel (a one-element ColVec takes its
 * scalar), `{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}` for two. Name each end: `Bounds<1>{12.0}`
 * does not compile, and Bounds::symmetric gives ±12. An end left out stays
 * unbounded. The default is unbounded: every end at the widest finite value, ∓max().
 * The ends are never ±Inf, because the library builds under -ffinite-math-only,
 * where producing ±Inf is undefined. A zero-initialised box would clamp every channel to 0.
 *
 * @tparam N Number of channels
 * @tparam T Scalar type (floating point)
 */
template<size_t N, typename T = double>
struct Bounds {
    [[no_unique_address]] detail::NamedEnds<T, N> named{}; ///< Refuses an end without its name; nothing to set

    ColVec<N, T> lower = Matrix<N, 1, T>::constant(-damp::numeric_limits<T>::max()); ///< Lower end of each channel's interval, lower(i) ≤ x(i).
    ColVec<N, T> upper = Matrix<N, 1, T>::constant(damp::numeric_limits<T>::max());  ///< Upper end of each channel's interval, x(i) ≤ upper(i).

    /** @brief Builds the symmetric box [−mag, +mag] per channel, the |xᵢ| ≤ magᵢ convention. */
    [[nodiscard]] static constexpr Bounds symmetric(const ColVec<N, T>& mag) {
        return Bounds{
            .lower = -mag,
            .upper = mag,
        };
    }

    /**
     * @brief Clamps each channel of @p x into its interval.
     *
     * It is damp::clamp per channel, which has no precondition: an interval whose lower end is above its
     * upper one (which valid() refuses at design, but a member set at run time can hold) returns its
     * upper end on every backend.
     */
    constexpr ColVec<N, T> saturate(const ColVec<N, T>& x) const {
        ColVec<N, T> out{};
        for (size_t i = 0; i < N; ++i) {
            out(i) = damp::clamp(x(i), lower(i), upper(i));
        }
        return out;
    }

    /** @brief Returns true if every channel of @p x is within its interval. */
    [[nodiscard]] constexpr bool contains(const ColVec<N, T>& x) const {
        for (size_t i = 0; i < N; ++i) {
            if (x(i) < lower(i) || x(i) > upper(i)) {
                return false;
            }
        }
        return true;
    }

    /** @brief Returns true if the box is usable: every end finite (∓max() for none) and no lower end above its upper one. */
    [[nodiscard]] constexpr bool valid() const {
        for (size_t i = 0; i < N; ++i) {
            if (!damp::isfinite(lower(i)) || !damp::isfinite(upper(i)) || !(lower(i) <= upper(i))) {
                return false;
            }
        }
        return true;
    }

    /** @brief Clamps a scalar into the interval of a single-channel box. */
    [[nodiscard]] constexpr T saturate(T x) const
        requires(N == 1)
    {
        return damp::clamp(x, lower(0), upper(0));
    }

    /** @brief Returns true if a scalar is within the interval of a single-channel box. */
    [[nodiscard]] constexpr bool contains(T x) const
        requires(N == 1)
    {
        return (x >= lower(0)) && (x <= upper(0));
    }

    /**
     * @brief Converts the box to scalar type U, end by end. A finite end at or beyond
     * max()/4 in T is unbounded and becomes ±max() of U, and so does a finite end past the range of a
     * narrower U: a plain cast of either to float would overflow. A NaN or ±Inf end stays one, for
     * valid() to refuse.
     */
    template<typename U>
    [[nodiscard]] constexpr Bounds<N, U> as() const {
        static_assert(detail::member_count<Bounds> == 3, "Bounds: a member added here needs a line in as<U>()");
        Bounds<N, U> out{};
        for (size_t i = 0; i < N; ++i) {
            out.lower(i) = detail::bound_as<U>(lower(i));
            out.upper(i) = detail::bound_as<U>(upper(i));
        }
        return out;
    }
};

namespace detail {

/**
 * @brief The box @p b less @p p, end by end: an absolute box about the point @p p, in deviations
 *        from it. An unbounded end (at or beyond max()/4) stays unbounded. The bounds of
 *        design::mpc's and design::mhe's QPs about an operating point, which those QPs pose in
 *        deviations, and their runtimes' set_limits.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr Bounds<N, T> bounds_less(const Bounds<N, T>& b, const ColVec<N, T>& p) {
    constexpr T  unbounded = damp::numeric_limits<T>::max() / T{4};
    Bounds<N, T> out = b;
    for (size_t i = 0; i < N; ++i) {
        if (b.lower(i) > -unbounded) {
            out.lower(i) = b.lower(i) - p(i);
        }
        if (b.upper(i) < unbounded) {
            out.upper(i) = b.upper(i) - p(i);
        }
    }
    return out;
}

/**
 * @brief The move a rate allows over @p h seconds, @p rate·h: an end of an ActuatorRateLimits, in u's
 *        units per second, as the bound on one tick's move
 *
 * The one conversion of a rate into a move: the LQ laws, the SISO laws, and the MPC take it at their
 * T_s once, where the limit or the period is set (MoveLimit; an MPC's Δu rows and its clamp), and a
 * tick over a measured period at its dt: PIDController::step(r, y, dt) (detail::SisoCommand) and a
 * SlewLimiter.
 *
 * An unbounded end, at or past max()/4 as Bounds::as reads one (∓max() left out), stays as it is
 * over any period. A finite end whose product would reach max()/4 is unbounded too, ±max(): it is
 * compared with (max()/4)/h before the product is formed, and only for h > 1, below which the
 * product is smaller than the rate. No product overflows, so none is an Inf under
 * -ffinite-math-only, whatever T_s or dt. An @p h that is not finite and positive allows no move,
 * 0: no time has passed (a PIDController with no fixed period ticked by step(r, y)); its
 * step(r, y, dt) holds on such a dt before it asks.
 */
template<typename T>
[[nodiscard]] constexpr T move_bound(T rate, T h) {
    constexpr T widest = damp::numeric_limits<T>::max();
    constexpr T unbounded = widest / T{4};
    if (rate >= unbounded || rate <= -unbounded) {
        return rate;
    }
    if (!damp::finite_positive(h)) {
        return T{0};
    }
    if (h > T{1} && damp::abs(rate) >= unbounded / h) {
        return (rate > T{0}) ? widest : -widest;
    }
    return rate * h;
}

/** @brief The box of the moves a rate box @p rate, per second, allows over @p h seconds: move_bound end by end. */
template<size_t N, typename T>
[[nodiscard]] constexpr Bounds<N, T> move_box(const Bounds<N, T>& rate, T h) {
    Bounds<N, T> out{};
    for (size_t i = 0; i < N; ++i) {
        out.lower(i) = move_bound(rate.lower(i), h);
        out.upper(i) = move_bound(rate.upper(i), h);
    }
    return out;
}

/**
 * @brief Whether the box @p b bounds anything: an end inside ∓max()/4, the line Bounds::as and
 *        move_bound draw between a finite end and an unbounded one
 *
 * A box with none, the default, is unbounded: a limit its design left out. A `constexpr` design's
 * Law holds a limit only where its design's box bounds something, and its set_limits refuses one
 * that does where the design's did not. An end that is not a number counts as bounding: valid()
 * refuses it first.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool bounds_anything(const Bounds<N, T>& b) {
    constexpr T unbounded = damp::numeric_limits<T>::max() / T{4};
    for (size_t i = 0; i < N; ++i) {
        if (!(b.lower(i) <= -unbounded) || !(b.upper(i) >= unbounded)) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Whether the command @p u is at an end of its box @p b, or past it, on one of its inputs: what a law's
 *        saturated() says of its ActuatorLimits
 *
 * A clamp returns the end itself, so it is met exactly; a command that a solver put on the end (an MPC's) meets it to
 * @p tol, per input. An unbounded end, ∓max(), is never met.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool at_an_end(const Bounds<N, T>& b, const ColVec<N, T>& u, const ColVec<N, T>& tol = ColVec<N, T>{}) {
    bool at = false;
    for (size_t i = 0; i < N; ++i) {
        at = at || u(i) >= b.upper(i) - tol(i) || u(i) <= b.lower(i) + tol(i);
    }
    return at;
}

/**
 * @brief A move limit as a law holds it: the rate box per second, as its ActuatorRateLimits gave it
 *        and actuator_rate_limits() reads it back, and the box of one tick's move at the law's period
 *
 * The move box is move_box(rate, T_s), formed where the rate or the period changes: at design, in
 * set_limits, and where a law is converted to another scalar. The fixed-rate tick compares with it and adds it, with no product
 * and no guard; a tick over a measured period (PIDController::step(r, y, dt)) forms its own with
 * move_bound. Both boxes are held, so the getter returns the rate exactly as it was set: the move box
 * is two values per input more than the rate alone. The SISO laws hold one in detail::SisoCommand,
 * the LQ laws in StateFeedbackCore.
 */
template<size_t N, typename T>
struct MoveLimit {
    Bounds<N, T> rate{}; ///< The limits on the command's rate, in u's units per second (default unbounded)
    Bounds<N, T> move{}; ///< The limits on one tick's move at the law's period, move_box(rate, T_s) (default unbounded)

    constexpr MoveLimit() = default;

    /** @brief The rate box @p per_second, and its move over the period @p Ts [s]. */
    constexpr MoveLimit(const Bounds<N, T>& per_second, T Ts) : rate(per_second), move(move_box(per_second, Ts)) {}
};

} // namespace detail

/** @brief The move bound under the designs' own detail: design::mpc's QP bounds Δu as the runtimes clamp it. */
namespace design::detail {

using ::damp::detail::move_bound;

} // namespace design::detail

} // namespace damp

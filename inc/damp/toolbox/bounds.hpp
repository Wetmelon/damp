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
 * directly. A scalar saturation pair is a `Bounds<1>`, written `{lo, hi}`: the PID
 * output and integrator limits, the ESC and relay-autotune clamps and the SOGI-FLL
 * frequency range. The vector form carries the MPC input, move, and output limits and
 * the MHE state limits. Bounds::symmetric builds the symmetric box
 * @f$|x_i|\le \text{max}_i@f$.
 *
 * It holds hard constraints only. A soft or weighted constraint (an MPC cost
 * coefficient or a slack penalty per channel) pairs a `Bounds` with a weight, which
 * `Bounds` does not hold.
 *
 * @see controllers/pid.hpp (Bounds<1> on output + integrator),
 *      design/actuator_limits.hpp (ActuatorLimits), design/state_limits.hpp (StateLimits),
 *      estimation/mhe.hpp (MHELimits).
 */


#include "damp/backend.hpp"
#include "damp/design/options.hpp" // clamp, numeric_limits
#include "damp/detail/convert.hpp"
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
 * scalar), `{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}` for two. An end left out stays
 * unbounded. The default is unbounded: every end at the widest finite value, ∓max().
 * The ends are never ±Inf, because the library builds under -ffinite-math-only,
 * where producing ±Inf is undefined. A zero-initialised box would clamp every channel to 0.
 *
 * @tparam N Number of channels
 * @tparam T Scalar type (floating point)
 */
template<size_t N, typename T = double>
struct Bounds {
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
    [[nodiscard]] constexpr ColVec<N, T> saturate(const ColVec<N, T>& x) const {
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
        static_assert(detail::member_count<Bounds> == 2, "Bounds: a member added here needs a line in as<U>()");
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

} // namespace detail

namespace design {

/**
 * @brief Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade.
 *
 * Read the law @f$u = u^* - K z@f$, with @f$z = [x - x^*;\; \xi]@f$, as a cascade on the state
 * @f$s@f$: @f$u = -K_s (z_s - z_c) - (\text{the other terms})@f$. The outer terms are the plant
 * states and integrators listed in `outer`. They ask for the setpoint
 * @f$z_c = -(\sum_{j \in \text{outer}} K_j z_j) / K_s@f$, and the law clamps @f$z_c@f$ into
 * `[lower, upper]` for each input that acts on @f$s@f$ (@f$K_s \ne 0@f$). For example, the
 * position, speed, and integral terms of a balancing robot ask for a lean angle. This option bounds
 * the lean they may ask for. It does not bound the lean itself, which no law without a prediction
 * can do.
 *
 * The integrators hold against this clamp as they do against the `ActuatorLimits`, or unwind with a
 * `tracking_time`. At a steady state, the outer terms carry the input that holds the plant there.
 * That input is 0 for a robot balanced upright, and the spring's force for a plant held against a
 * spring. A limit too small for it holds the plant short of its reference.
 *
 * On each tick the law first computes @f$u = u^* - K z@f$, and then corrects it. For each input
 * @f$i@f$ that acts on @f$s@f$, it forms the outer terms' share
 * @f$o_i = -\sum_{j \in \text{outer}} K_{ij} z_j@f$. Where @f$o_i / K_{is}@f$ falls outside the
 * limits, that share is replaced by @f$K_{is}\operatorname{clamp}(o_i / K_{is})@f$. The gain
 * @f$K@f$ itself never changes. Split @f$K@f$ by columns into the outer terms
 * @f$K_{\mathrm{out}}@f$ and @f$K_{\mathrm{in}} = K - K_{\mathrm{out}}@f$, with @f$k_s@f$ the
 * column on @f$s@f$. The law is then piecewise linear,
 * @f[
 *   u = u^* - K_{\mathrm{in}}\, z + k_s \circ \operatorname{sat}_{\mathrm{lim}}\!\left(\frac{-K_{\mathrm{out}}\, z}{k_s}\right),
 * @f]
 * entry by entry over the inputs. Inside the limits this is @f$u^* - K z@f$. Outside them only the
 * outer terms are bounded, and the gain on @f$s@f$ and the other terms keep their full stiffness.
 * An input whose gain on @f$s@f$ is only rounding (@f$|K_{is}| \le 4\varepsilon@f$ times the
 * largest in its row) is left as it is. When the limit is off, it costs one comparison. When it is
 * on, it costs a second pass over `K` (`NU * (NX + NI)` multiply-adds) and `NU` divisions.
 *
 * What it does not promise: the split is a reading of the gain, not part of its design. The gain is
 * optimal while the clamp is not active. While it is active, the loop holds a saturation that the
 * Riccati equation did not see (a Lur'e system), and nothing certifies that loop. The outer terms
 * then act through a bounded demand. Where they must stabilize a mode that is unstable on its own,
 * the bounded demand may not bring it back. A disturbance can still carry the state itself past the
 * limits. For a bound on the state with a guarantee, use `StateLimits` on `design::mpc`, or an
 * `ActionGovernor` around the law.
 *
 * Published work covers each part of this method: pole-placed state feedback read as an equivalent
 * cascade, to protect the actuator with an override; a saturated pitch setpoint from an outer
 * position loop, with an anti-windup compensator from sector conditions; and nested saturations
 * that keep a chain of integrators provably stable. The combination used here is not published: the
 * setpoint is read out of one finished optimal gain and clamped per input, with the integrators held
 * against it. `docs/demand_lim.md` derives the construction and the loop it makes, and a regional
 * certificate that Damp does not compute.
 *
 * Give it among a design's trailing options, with the outer terms listed by index in `outer`: the
 * plant states `0 ... NX - 1`, then the integrators `NX ... NX + NI - 1`. The delay states of an
 * `InputDelay` are never outer terms. For example,
 * `DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}` lets the position,
 * the speed, and the integrator (index 4) ask for a lean, state 2, of at most 0.26 either way. The
 * count `M` comes from `outer`.
 * The ends are scalars, and one left out is unbounded. The design refuses, with
 * `DesignStatus::invalid_parameter`, a `state` that is not a plant state, an `outer` index that is
 * out of range or listed twice, the state among its own outer terms, an end that is NaN or ±Inf,
 *, and a lower end above the upper one.
 *
 * The ends are values of @f$x_s@f$, in the units the law reads `x` in. About an operating point
 * they are absolute, as the law's other limits are: for a speed whose point is 0.3,
 * `.lower = 0.1, .upper = 0.5` lets the outer terms ask for a speed from 0.1 to 0.5. The law holds
 * the limits less the point's value. It forms them where the limit or the point is set (the design,
 * `set_limits()`, `set_operating_point()`, `set_gains(res)`), never on the tick, and `limits()`
 * returns the ends as you gave them. The limits are relative to a reference that holds @f$x_s@f$ at
 * the point's value (0 without a point). A reference that moves the target of @f$x_s@f$ itself
 * moves the limits by the same amount.
 *
 * A runtime that holds its matrices in members holds this limit with the others, in
 * `StateFeedbackLimits::demand`. Read it with `limits()` and change it with `set_limits()`, with
 * `l.demand = design::DemandLimit{...}`, or `l.demand = {}` to turn it off. The `Law` of a
 * `constexpr` design holds it as a constant of the type, which takes no RAM, and has no
 * `set_limits()`. Its `::Tunable` holds it as a member, and refuses to add one the design left out.
 *
 * @see "Antiwindup and override control for exponentially unstable systems with actuator
 *      constraints" (Glattfelder & Schaufelberger, 2005), 16th IFAC World Congress, §4: a state
 *      feedback read as a cascade
 * @see "Fixed-dynamics antiwindup design: application to pitch-limited position control of multirotor
 *      unmanned aerial vehicles" (Ghignoni, Invernizzi & Lovera, 2021), IEEE Trans. Control Systems
 *      Technology: a saturated setpoint from an outer loop
 * @see "Global stabilization and restricted tracking for multiple integrators with bounded controls"
 *      (Teel, 1992), Systems & Control Letters 18(3): nested saturations
 *
 * @tparam M Number of outer terms listed in `outer` (≥ 1; an empty list does not compile)
 */
template<size_t M, typename T = double>
struct DemandLimit {
    static_assert(M > 0, "DemandLimit lists the terms that ask by index: .outer = {i, ...}, at least one.");
    using option_kind = kind::DemandLimit; ///< Design option kind

    size_t state{static_cast<size_t>(-1)}; ///< s, the state the outer terms ask for: an index of the plant state x (required)
    // An array, so that bare braces give M.
    size_t outer[M]{};                             ///< Indices of the outer terms, which ask: plant states 0 … NX − 1, then the integrators (the list's length gives M)
    T      lower{-damp::numeric_limits<T>::max()}; ///< Lowest value they may ask of x_s [units of x_s], absolute about an operating point; unbounded by default. It moves with a reference that moves the target of x_s
    T      upper{damp::numeric_limits<T>::max()};  ///< Highest value they may ask of x_s [units of x_s], as for the lowest; unbounded by default
};

} // namespace design

namespace detail {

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
 * @brief A move limit as a law holds it: the rate box per second, as its ActuatorRateLimits gave it
 *        and limits() reads it back, and the box of one tick's move at the law's period
 *
 * The move box is move_box(rate, T_s), formed where the rate or the period changes: at design, in
 * set_limits, and where a law's period changes (an LQ law's redesign through set_gains, a law
 * converted to another scalar). The fixed-rate tick compares with it and adds it, with no product
 * and no guard; a tick over a measured period (PIDController::step(r, y, dt)) forms its own with
 * move_bound. Both boxes are held, so limits() returns the rate exactly as it was set: the move box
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

/**
 * @brief A DemandLimit as a law holds it: one flag per term of the gain, the plant states then the
 *        integrators
 *
 * Made from a DemandLimit, whose list it reads; default-constructed it is off. Its box is the
 * limit's as given, absolute about an operating point: what limits() reports and set_limits()
 * takes. The tick clamps into that box less the point (demand_box_about). An index past the N
 * terms, one listed twice, a state that is none of them, or a box that is not one (an end NaN or
 * ±Inf, or the lower above the upper) leaves it unusable: valid() refuses it at design and in
 * set_limits, and the law reads it as off.
 */
template<size_t N, typename T = double>
class DemandTerms {
public:
    static constexpr size_t none = static_cast<size_t>(-1); ///< No state: the limit is off
    static constexpr bool   constant = false;               ///< A member, which set_limits moves

    size_t       state{none}; ///< s: the state asked for (none: off)
    Bounds<1, T> lim{};       ///< The most the outer terms may ask of x_s: values of x_s, absolute about an operating point

    /** @brief Off. */
    constexpr DemandTerms() = default;

    /** @brief The limit @p d on N terms, its outer terms flagged. Its box is tested in U, before as<T>() reads an infinite end as unbounded. */
    template<size_t M, typename U>
    constexpr DemandTerms(const design::DemandLimit<M, U>& d) // NOLINT(google-explicit-constructor): limits.demand = design::DemandLimit{…}
        : state{d.state}, lim{box(d).template as<T>()}, usable_{d.state < N && box(d).valid()} {
        for (size_t j = 0; j < M; ++j) {
            const size_t i = d.outer[j];
            if (i >= N || outer_[i]) {
                usable_ = false; // past the terms, or listed twice
            } else {
                outer_[i] = true;
            }
        }
        if (!usable_) {
            state = none; // the law reads it as off
        }
    }

    /** @brief Whether term @p j asks. */
    [[nodiscard]] constexpr bool outer(size_t j) const {
        return outer_[j];
    }

    /** @brief The same limit in scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr DemandTerms<N, U> as() const {
        DemandTerms<N, U> out{};
        out.state = state;
        out.lim = lim.template as<U>();
        out.outer_ = outer_;
        out.usable_ = usable_;
        return out;
    }

    /** @brief Usable on a plant of @p NX states: off, or its list read whole, a plant state that is not one of its own outer terms, and a box (Bounds::valid). */
    template<size_t NX>
    [[nodiscard]] constexpr bool valid() const {
        return usable_ && ((state == none) || (state < NX && !outer_[state] && lim.valid()));
    }

    /** @brief Whether @p o is the same limit: both off, or the same state, outer terms, and box (both valid, so their ends are numbers). */
    [[nodiscard]] constexpr bool same(const DemandTerms& o) const {
        if (state == none || o.state == none) {
            return state == o.state;
        }
        if (state != o.state || lim.lower(0) != o.lim.lower(0) || lim.upper(0) != o.lim.upper(0)) {
            return false;
        }
        for (size_t j = 0; j < N; ++j) {
            if (outer_[j] != o.outer_[j]) {
                return false;
            }
        }
        return true;
    }

private:
    template<size_t, typename>
    friend class DemandTerms;

    /** @brief The box of a DemandLimit's ends, in its own scalar. */
    template<size_t M, typename U>
    [[nodiscard]] static constexpr Bounds<1, U> box(const design::DemandLimit<M, U>& d) {
        return Bounds<1, U>{.lower = ColVec<1, U>{d.lower}, .upper = ColVec<1, U>{d.upper}};
    }

    damp::array<bool, N> outer_{};      ///< One flag per term
    bool                 usable_{true}; ///< The list was read whole
};

/**
 * @brief The box of the demand limit @p demand about an operating point whose state is @p x_op:
 *        its ends, absolute values of x_s, less x_op on s (bounds_less), the deviation an LQ law's
 *        tick clamps the outer terms' demand into; the box as it is for a limit that is off
 *
 * Formed where the limit or the point is set (a `constexpr` design's constants, the runtime's
 * constructor, set_limits, set_operating_point, and set_gains(res)), never on the tick, as an
 * MPC's StateLimits come to its QP less the point.
 */
template<size_t N, typename T, size_t NX>
[[nodiscard]] constexpr Bounds<1, T> demand_box_about(const DemandTerms<N, T>& demand, const ColVec<NX, T>& x_op) {
    if (demand.state >= NX) {
        return demand.lim; // off
    }
    return bounds_less(demand.lim, ColVec{x_op(demand.state)});
}

} // namespace detail

/**
 * @brief The move bound and the demand terms under the designs' own detail: design::mpc's QP
 *        bounds Δu as the runtimes clamp it, and the LQ designs hold the DemandLimit their law reads.
 */
namespace design::detail {

using ::damp::detail::DemandTerms;
using ::damp::detail::move_bound;

} // namespace design::detail

} // namespace damp

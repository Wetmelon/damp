// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_limits.hpp
 * @brief Limits a model's states: StateLimits, a trailing option of design::mpc and design::mhe,
 *        soft by default in both, and of design::state_feedback, whose law clamps the state's
 *        reference; and Softness, how far a soft limit gives, in a StateLimits and an OutputLimits.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {

namespace detail {

inline constexpr size_t no_term = static_cast<size_t>(-1); ///< An entry of StateLimits::outer that lists no term

} // namespace detail

namespace design {

/**
 * @struct Softness
 * @brief Sets how readily each end of an OutputLimits or a StateLimits gives way.
 *
 * It holds one value per listed signal and end, in the signal's own units. `0` makes that end hard,
 * and an end left out is `1`. Name each end: `.softness = 0.0` does not compile, since it does not say
 * which end is hard. One slack @f$ \varepsilon \ge 0 @f$, shared by every soft end of the
 * QP, moves an end of softness @f$ V @f$ out by @f$ V \varepsilon @f$ at the cost
 * @f$ \rho_\varepsilon \varepsilon^2 @f$. A violation @f$ v @f$ then costs
 * @f$ \rho_\varepsilon (v / V)^2 @f$: twice the softness is a quarter of the cost.
 *
 * Every finite value from 0 up is valid. A negative one, ±Inf, or NaN is refused with
 * `DesignStatus::bad_weights`.
 *
 * At the default slack weight of 10⁵, the useful range is 0.001 to 10 times the signal's own range,
 * `upper − lower`, whatever its units:
 *
 * - Below 0.001 times the range, the end is as good as hard, and in `float` a tick that starts past
 *   it can end `Infeasible`. For a hard end, give `0`.
 * - The signal's range itself is a good first value.
 * - Above about 100 times the range, the end hardly holds.
 *
 * So the default of `1` suits a signal whose range is between 0.1 and 1000. Set `.softness` for a
 * signal in other units (a speed in rpm), and for each of several signals in different units:
 *
 * @code
 * constexpr ColVec soft{2.0 * kSpeedMargin, 2.0 * kLean};
 * design::OutputLimits{
 *     .outputs = {1, 2}, .lower = {-kSpeedMargin, -kLean}, .upper = {kSpeedMargin, kLean}, .softness = {.lower = soft, .upper = soft}};
 *
 * // hard floor, soft ceiling
 * design::OutputLimits{.outputs = {0}, .lower = 0.0, .upper = 1.0, .softness = {.lower = {0.0}}};
 *
 * // both hard
 * design::OutputLimits{.outputs = {0}, .lower = 0.0, .upper = 1.0, .softness = {.lower = {0.0}, .upper = {0.0}}};
 * @endcode
 *
 * @note Compare with MATLAB®'s `mpc` `MinECR` and `MaxECR` (equal concern for relaxation), which
 *       are relative to each signal's `ScaleFactor`.
 */
template<size_t N, typename T = double>
struct Softness {
    [[no_unique_address]] detail::NamedEnds<T, N> named{}; ///< Refuses a value without a name; nothing to set

    ColVec<N, T> lower = Matrix<N, 1, T>::constant(T{1}); ///< Softness of each lower bound [signal units], finite and ≥ 0 (0 = hard; default 1)
    ColVec<N, T> upper = Matrix<N, 1, T>::constant(T{1}); ///< Softness of each upper bound [signal units], finite and ≥ 0 (0 = hard; default 1)

    /** @brief True when every softness entry is finite and ≥ 0. */
    [[nodiscard]] constexpr bool valid() const {
        const auto in_range = [](T v) { return damp::finite_non_negative(v); };
        return mat::all_of(lower, in_range) && mat::all_of(upper, in_range);
    }

    /** @brief True when signal @p i has a hard end. */
    [[nodiscard]] constexpr bool hard(size_t i) const { return lower(i) == T{0} || upper(i) == T{0}; }

    /** @brief Converts to scalar U. */
    template<typename U>
    [[nodiscard]] constexpr Softness<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief A Softness in hand: its scalar. */
template<size_t N, typename T>
struct FieldTraits<Softness<N, T>> {
    static constexpr size_t size = N; ///< Entries
    using scalar = T;                 ///< Scalar
};

using ::damp::detail::no_term;

/** @brief StateLimits::outer where the braces leave it out. */
struct NoOuterTerms {
    /** @brief No term. */
    [[nodiscard]] constexpr size_t operator[](size_t /*j*/) const { return no_term; }
};

/** @brief StateLimits::outer: @p NO terms, whole or not at all, or none. */
template<size_t NO>
using OuterTerms = damp::conditional_t<(NO > 0), EndField<NO, size_t>, NoOuterTerms>;

/** @brief A StateLimits::outer that lists no term. */
template<size_t NO>
[[nodiscard]] constexpr OuterTerms<NO> no_outer_terms() {
    if constexpr (NO > 0) {
        return no_end<NO, size_t>(no_term);
    } else {
        return NoOuterTerms{};
    }
}

/** @brief A list's entries index terms: integers, or an enum's names. */
template<typename I>
concept TermIndex = damp::convertible_to<I, size_t> && !damp::is_floating_point_v<I>;

} // namespace detail

/**
 * @struct StateLimits
 * @brief Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.
 *
 * `StateLimits{.states = {2}, .lower = -0.26, .upper = 0.26}` bounds state 2 of the design's
 * model. The indices are zero-based, and `NXC` is deduced from `.states`, which lists at least one state
 * (`StateLimits<0>` does not compile). An end on one state may be a bare number, and an end left out is
 * unbounded. About an operating point the ends are absolute, as every limit is.
 *
 * | | `design::state_feedback` | `design::mpc`, `design::mhe` |
 * | --- | --- | --- |
 * | What is held | the state's reference, which the gain's outer terms ask for | the state, over the horizon or the window |
 * | `.states` | one plant state | one or more, a delayed model's delay states after the plant's |
 * | `.outer` | the terms that ask, needed | refused |
 * | `.softness` | refused | how readily each end gives way, 1 by default |
 * | `set_limits` changes | the state, the outer terms, and the ends | the ends |
 *
 * @par On an LQ law
 * @code
 * // A balancing robot, x = [p, v, θ, ω, ξ]: the position, the speed, and the integrator ask for a lean of at most 0.26 rad
 * design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0},
 *                        design::StateLimits{.states = {2}, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26});
 * @endcode
 * The law @f$u = u^* - K z@f$, with @f$z = [x - x^*;\; \xi]@f$, is read as a cascade on the listed state
 * @f$s@f$. The terms in `.outer` make the outer loop. On each input that acts on @f$s@f$
 * (@f$k_s = K_{is} \ne 0@f$) they ask for the reference
 * @f[
 *   r = x_s^* - \frac{1}{k_s} \sum_{j \in \mathrm{outer}} K_{ij}\, z_j,
 * @f]
 * and the law clamps @f$r@f$ into the limits, as an outer loop's limit does in a cascade: the command
 * moves by @f$k_s (\operatorname{clamp}(r) - r)@f$. The gain is as designed, and the terms not listed keep
 * their full stiffness.
 *
 * - The law never asks for more than the limits. The state itself can overshoot its
 *   reference and pass them, and a disturbance can carry it past. For a limit on the state itself, use this
 *   option on `design::mpc`, or put an `ActionGovernor` around the law.
 * - The whole reference counts. @f$x_s^*@f$ is the state's own reference: a `TrackedOutputs` or a
 *   disturbance model's target, and the `x_ref` given to the tick. At limits of ±0.26 and a commanded 0.1, the
 *   outer terms add at most 0.16 upward. An @f$x_s^*@f$ outside the limits is clamped into them too.
 * - `.outer` lists the plant's states `0 ... NX - 1`, then the integrators `NX ... NX + NI - 1`. The delay
 *   states of an `InputDelay` are never outer terms, nor is the state itself. It is not deduced from the
 *   model, and a design without it does not compile.
 * - The integrators hold against this clamp as against the `ActuatorLimits`, or unwind by the
 *   `AntiWindup::tracking_time`. At a steady state the outer terms ask for what holds the plant there, so
 *   limits too small for that hold the plant short of its reference.
 * - While it binds, the loop holds a saturation that the Riccati equation did not see. Nothing
 *   certifies that loop, and outer terms that stabilize an unstable mode may not bring it back.
 *   `docs/lq_state_limits.md` derives the loop.
 * - An input whose gain on @f$s@f$ is only rounding (@f$|K_{is}| \le 4\varepsilon@f$ times the largest in
 *   its row) is left as it is.
 * - At run time, `set_limits()` of a `::Dense`, or of a `::Tunable` whose design gave the option, may
 *   change the state and the outer terms too. `StateLimits{.states = {2}}`, with the outer terms and both ends left
 *   out, turns the limit off. `state_limits()` returns the one in force, its `.outer` with a place for every term of the gain
 *   and `size_t(-1)` in those left over. For a limit that is off, `.states` holds `size_t(-1)` too.
 *
 * The design refuses with `DesignStatus::invalid_parameter` a state that is not the plant's, an outer
 * term out of range, listed twice, or the state itself, an end that is not finite, a lower end above its
 * upper one, and a `.softness` other than 1. More than one state does not compile.
 *
 * @par On an MPC and an MHE
 * The limits are soft by default, as with MATLAB®'s equal concern for relaxation. One slack
 * @f$ \varepsilon \ge 0 @f$, shared by every soft row of the QP, relaxes each row to
 * @f$ x_i \le \bar x_i + V_i\,\varepsilon @f$ at the cost @f$ \rho_\varepsilon \varepsilon^2 @f$. A
 * violation @f$ v @f$, in the state's own units, then costs @f$ \rho_\varepsilon (v / V_i)^2 @f$
 * whatever the distance between the limits. @f$ V_i @f$ is the end's `Softness`, finite and ≥ 0:
 * `softness.lower(i)` for the lower end and `softness.upper(i)` for the upper one. `0` makes that
 * end hard, and a larger value relaxes it more readily than the others. @f$ \rho_\varepsilon @f$ is
 * the design's slack penalty: a `SlackWeight` in `design::mpc` (10⁵ by default), and 10⁵ in
 * `design::mhe`. At the default slack weight, a softness of 0.001 to 10 times the signal's range `upper − lower`
 * works, and the range itself is a good first value: the default `1` suits a range between 0.1 and
 * 1000 (`Softness` gives the reasons).
 *
 * A state not listed adds no rows to the QP, and a listed one with both ends left out still has its
 * rows, so its limits can be given at run time. `set_limits()` moves the ends, and an option with
 * other states or another softness than the design's is refused. An `.outer` does not
 * compile, or where it has as many terms as there are states is refused with `DesignStatus::bad_index_lists`, as
 * an index out of range or listed twice is. An end that is not finite, or a lower end
 * above its upper one, is refused with `DesignStatus::invalid_parameter`. A negative or non-finite softness is
 * refused with `DesignStatus::bad_weights`.
 *
 * @see "Antiwindup and override control for exponentially unstable systems with actuator
 *      constraints" (Glattfelder & Schaufelberger, 2005), 16th IFAC World Congress, §4: a state
 *      feedback read as a cascade
 * @see "Fixed-dynamics antiwindup design: application to pitch-limited position control of multirotor
 *      unmanned aerial vehicles" (Ghignoni, Invernizzi & Lovera, 2021), IEEE Trans. Control Systems
 *      Technology: a saturated setpoint from an outer loop
 *
 * @tparam NXC Number of listed states
 * @tparam NO  Number of outer terms listed in `.outer` (0: left out)
 */
template<size_t NXC, typename T = double, size_t NO = 0>
struct StateLimits {
    using option_kind = kind::StateLimits; ///< Design option kind
    static constexpr size_t listed = NXC;  ///< Number of bounded states
    static_assert(NXC > 0, "StateLimits lists the states it bounds: .states = {i, ...}, at least one.");

    // An array, so bare braces give NXC.
    size_t states[NXC]{}; ///< Zero-based indices of the model states it bounds, each once (one on an LQ law)

    /**
     * @brief Lists the gain's terms that ask for the state, on an LQ law alone: indices of the
     *        plant's states 0 … NX − 1, then of the integrators.
     */
    detail::OuterTerms<NO> outer = detail::no_outer_terms<NO>();

    /** @brief Lower bound per listed state [units of x], relaxed by softness.lower in a QP (default: unbounded). */
    ColVec<NXC, T> lower = Matrix<NXC, 1, T>::constant(-damp::numeric_limits<T>::max());

    /** @brief Upper bound per listed state [units of x], relaxed by softness.upper in a QP (default: unbounded). */
    ColVec<NXC, T> upper = Matrix<NXC, 1, T>::constant(damp::numeric_limits<T>::max());

    Softness<NXC, T> softness{}; ///< Softness per end [units of x], finite and ≥ 0, sized near upper − lower (0 = hard; default 1): an MPC's and an MHE's
};

namespace detail {

/** @brief The scalar of a StateLimits' ends and softness: that of the first field that is a number, a column, or a Softness (double with none). */
template<typename... Fields>
using state_limits_scalar_t = first_scalar_t<field_scalar_t<Fields>..., double>;

} // namespace detail

/** @brief StateLimits{.states = {i, …}, …}: the count from the indices. */
template<size_t N, typename L = detail::FieldBraces<N>, typename U = detail::FieldBraces<N>, typename S = detail::FieldBraces<N>>
StateLimits(const size_t (&)[N], L = {}, U = {}, S = {}) -> StateLimits<N, detail::state_limits_scalar_t<L, U, S>>;

/** @brief StateLimits{.states = {i}, .outer = {j, …}, …}: the second list is as long as no end is, so it is the outer terms'. */
template<size_t N, size_t M, typename L = detail::FieldBraces<N>, typename U = detail::FieldBraces<N>, typename S = detail::FieldBraces<N>>
    requires(M != N)
StateLimits(const size_t (&)[N], const size_t (&)[M], L = {}, U = {}, S = {}) -> StateLimits<N, detail::state_limits_scalar_t<L, U, S>, M>;

// A guide reads the fields by position, so .outer = {0} and .lower = {0} are one to it: both get the
// place for the terms, and the values say which it was (detail::outer_given).
/** @brief StateLimits{.states = {i}, .outer = {j}, …}: as many integers as states, the outer terms or an end. */
template<size_t N, detail::TermIndex I, typename L = detail::FieldBraces<N>, typename U = detail::FieldBraces<N>, typename S = detail::FieldBraces<N>>
StateLimits(const size_t (&)[N], const I (&)[N], L = {}, U = {}, S = {}) -> StateLimits<N, detail::state_limits_scalar_t<L, U, S>, N>;

} // namespace design

namespace detail {

/** @brief Whether two lists of indices are the same, in the same order. */
template<size_t N>
[[nodiscard]] constexpr bool same_list(const damp::array<size_t, N>& a, const damp::array<size_t, N>& b) {
    bool same = true;
    for (size_t i = 0; i < N; ++i) {
        same = same && a[i] == b[i];
    }
    return same;
}

/** @brief Whether @p given has the entries of @p held, to the rounding of a product and a quotient by the sample time: a NaN or an Inf is another entry. */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool same_entries(const Matrix<R, C, T>& held, const Matrix<R, C, T>& given) {
    bool same = true;
    for (size_t r = 0; r < R; ++r) {
        for (size_t c = 0; c < C; ++c) {
            same = same && damp::isfinite(given(r, c)) && damp::abs(given(r, c) - held(r, c)) <= T{4} * eps<T>() * damp::abs(held(r, c));
        }
    }
    return same;
}

/** @brief Whether a limit option's list @p given and its softness @p soft are those its design has, @p held and @p held_soft, in the design's order (set_limits, detail::Access::same_rows). */
template<size_t N, typename T, typename U>
[[nodiscard]] constexpr bool same_listed(const damp::array<size_t, N>& held, const design::Softness<N, T>& held_soft, const size_t (&given)[N], const design::Softness<N, U>& soft) {
    bool same = true;
    for (size_t i = 0; i < N; ++i) {
        same = same && given[i] == held[i];
    }
    const auto s = damp::as<T>(soft);
    return same && same_entries(held_soft.lower, s.lower) && same_entries(held_soft.upper, s.upper);
}

/** @brief The limit option @p Option of its kind's box in the storage @p lim, with the list @p held (into its @p list) and the softness @p soft of its design: what set_limits takes back as it is. */
template<typename Option, typename Limits, size_t N, typename T>
[[nodiscard]] constexpr Option listed_option(const Limits& lim, size_t (Option::*list)[N], const damp::array<size_t, N>& held, const design::Softness<N, T>& soft) {
    Option o = limit_option<Option>(lim);
    for (size_t i = 0; i < N; ++i) {
        (o.*list)[i] = held[i];
    }
    o.softness = soft;
    return o;
}

// ---- .outer on a design with a QP ------------------------------------------------------

/** @brief Whether the limit option @p O lists outer terms, where its type can tell: as many integers as states may be an end too (outer_given). */
template<typename O>
inline constexpr bool lists_outer = false;
/** @brief A StateLimits whose second list is longer or shorter than an end. */
template<size_t N, typename T, size_t NO>
inline constexpr bool lists_outer<design::StateLimits<N, T, NO>> = NO > 0 && NO != N;

/** @brief Whether @p o lists an outer term. */
template<size_t N, typename T, size_t NO>
[[nodiscard]] constexpr bool outer_given(const design::StateLimits<N, T, NO>& o) {
    bool given = false;
    for (size_t j = 0; j < NO; ++j) {
        given = given || o.outer[j] != no_term;
    }
    return given;
}

/** @brief The compile-time check of an MPC's and an MHE's StateLimits among @p Opts: it lists no outer terms. */
template<typename... Opts>
consteval void check_planned_states() {
    static_assert(
        !(lists_outer<Opts> || ...),
        "StateLimits::outer lists the terms of an LQ gain that ask for the state. An MPC holds the state itself in its plan, and an MHE in its window: leave .outer out."
    );
}

/** @brief The states an MPC's or an MHE's StateLimits @p o lists, into @p to: no index in place of the first where it lists outer terms, which indices_valid refuses. */
template<size_t N, typename T, size_t NO>
constexpr void copy_states(damp::array<size_t, N>& to, const design::StateLimits<N, T, NO>& o) {
    copy_listed(to, o.states);
    if (outer_given(o)) {
        to[0] = no_term;
    }
}

// ---- the reference of a state on an LQ law -----------------------------------------------

/**
 * @brief An LQ law's StateLimits as the law holds it: the state, one flag per term of the gain that asks
 *        for it, the plant states then the integrators, and the box
 *
 * Made from a StateLimits on one state, whose lists it reads; default-constructed it is off. Its box
 * is the option's as given, absolute about an operating point: what state_limits() reports and
 * set_limits() takes. The tick clamps into it less the point (demand_box_about). An index past the N
 * terms, one listed twice, no term at all, a state that is none of them, a softness, or a box that is
 * not one (an end NaN or ±Inf, or the lower above the upper) leaves it unusable: valid() refuses it at
 * design and in set_limits, and the law reads it as off.
 */
template<size_t N, typename T = double>
class DemandTerms {
public:
    static constexpr size_t none = no_term;   ///< No state: the limit is off
    static constexpr bool   constant = false; ///< A member, which set_limits moves

    size_t       state{none}; ///< s: the state asked for (none: off)
    Bounds<1, T> lim{};       ///< The range of the reference of x_s, absolute about an operating point

private:
    damp::array<bool, N> outer_{};      ///< One flag per term that asks
    bool                 usable_{true}; ///< The lists were read whole

public:
    /** @brief Its members, public, in declaration order: what feed_constants walks in place of the class, whose members it cannot bind. */
    struct Values {
        size_t               state{none}; ///< The state asked for
        Bounds<1, T>         lim{};       ///< The box
        damp::array<bool, N> outer{};     ///< One flag per term that asks
        bool                 usable{};    ///< The lists were read whole
    };

    /** @brief Off. */
    constexpr DemandTerms() = default;

    /** @brief The limit @p o on N terms, its outer terms flagged. Its box is tested in U, before as<T>() reads an infinite end as unbounded. */
    template<typename U, size_t NO>
    constexpr explicit DemandTerms(const design::StateLimits<1, U, NO>& o) {
        const Bounds<1, U> box{.lower = o.lower, .upper = o.upper};
        const auto         one = [](U v) { return damp::isfinite(v) && v == U{1}; };
        state = o.states[0];
        lim = damp::as<T>(box);
        usable_ = state < N && outer_given(o) && box.valid() && one(o.softness.lower(0)) && one(o.softness.upper(0));
        for (size_t j = 0; j < NO; ++j) {
            const size_t i = o.outer[j];
            if (i < N && !outer_[i] && (j == 0 || o.outer[j - 1] != none)) {
                outer_[i] = true;
            } else if (i != none) {
                usable_ = false; // past the terms, listed twice, or after a gap
            }
        }
        if (!usable_) {
            state = none; // the law reads it as off
        }
    }

    /** @brief Whether term @p j asks. */
    [[nodiscard]] constexpr bool outer(size_t j) const { return outer_[j]; }

    /** @brief The limit as the option state_limits() returns: its outer terms in order, then `none` in the places left over. */
    [[nodiscard]] constexpr design::StateLimits<1, T, N> option() const {
        design::StateLimits<1, T, N> o{};
        size_t                       listed = 0;
        for (size_t j = 0; j < N; ++j) {
            if (outer_[j] && state != none) {
                o.outer[listed++] = j;
            }
        }
        o.states[0] = state;
        o.lower = lim.lower;
        o.upper = lim.upper;
        return o;
    }

    /** @brief The same limit in scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr DemandTerms<N, U> as() const {
        DemandTerms<N, U> out{};
        out.state = state;
        out.lim = damp::as<U>(lim);
        out.outer_ = outer_;
        out.usable_ = usable_;
        return out;
    }

    /** @brief Usable on a plant of @p NX states: off, or its lists read whole, a plant state that is none of its own outer terms, and a box (Bounds::valid). */
    template<size_t NX>
    [[nodiscard]] constexpr bool valid() const {
        return usable_ && (state == none || (state < NX && !outer_[state] && lim.valid()));
    }

    /** @brief Its members, for a name that holds them (feed_constants). */
    [[nodiscard]] constexpr Values law_values() const { return Values{state, lim, outer_, usable_}; }

    /** @brief Whether @p o is the same limit: both off, or the same state, terms, and box (both valid, so their ends are numbers). */
    [[nodiscard]] constexpr bool same(const DemandTerms& o) const {
        if (state == none || o.state == none) {
            return state == o.state;
        }
        bool same = state == o.state && lim.lower(0) == o.lim.lower(0) && lim.upper(0) == o.lim.upper(0);
        for (size_t j = 0; j < N; ++j) {
            same = same && outer_[j] == o.outer_[j];
        }
        return same;
    }

private:
    template<size_t, typename>
    friend class DemandTerms;
};

/**
 * @brief The box of the limit @p demand about an operating point whose state is @p x_op: its ends,
 *        absolute values of x_s, less x_op on s (bounds_less), the deviation an LQ law's tick clamps
 *        the reference into; the box as it is for a limit that is off
 *
 * Formed where the limit or the point is set (a `constexpr` design's constants, the runtime's
 * constructor, set_limits, set_operating_point, and set_gains(res)), never on the tick, as an
 * MPC's StateLimits come to its QP less the point.
 */
template<size_t N, typename T, size_t NX>
[[nodiscard]] constexpr Bounds<1, T> demand_box_about(const DemandTerms<N, T>& demand, const ColVec<NX, T>& x_op) {
    return (demand.state < NX) ? bounds_less(demand.lim, ColVec<1, T>{x_op(demand.state)}) : demand.lim;
}

/** @brief The states of an LQ law's StateLimits: one. */
template<size_t N, typename T>
inline constexpr size_t box_size<DemandTerms<N, T>> = 1;

/** @brief Puts the limit @p o on an LQ law's storage @p lim, or turns it off, where the outer terms and both ends are left out: one the law cannot use leaves the storage's unusable, which take_limits refuses. */
template<typename Limits, typename U, size_t NO>
    requires requires(Limits& l) { l.demand; }
constexpr void lay_over(Limits& lim, const design::StateLimits<1, U, NO>& o) {
    using Terms = damp::remove_cvref_t<decltype(lim.demand)>;
    const Bounds<1, U> box{.lower = o.lower, .upper = o.upper};
    lim.demand = (!outer_given(o) && box.valid() && !bounds_anything(box)) ? Terms{} : Terms(o);
}

} // namespace detail

namespace design::detail {

using ::damp::detail::check_planned_states;
using ::damp::detail::copy_states;
using ::damp::detail::DemandTerms;

} // namespace design::detail

} // namespace damp

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file state_limits.hpp
 * @brief StateLimits, the limits on the states a QP design lists: a trailing option of
 *        design::mpc and design::mhe, soft by default in both; and Softness, how far a soft limit
 *        gives, in a StateLimits and an OutputLimits
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp {

namespace design {

/**
 * @struct Softness
 * @brief Sets how readily each end of an OutputLimits or a StateLimits gives way.
 *
 * It holds one value per listed signal and end, in the signal's own units. `0` makes that end hard,
 * and an end left out is `1`. One slack @f$ \varepsilon \ge 0 @f$, shared by every soft end of the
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
 *     .outputs = {1, 2}, .lower = {-kSpeedMargin, -kLean}, .upper = {kSpeedMargin, kLean}, .softness = {soft, soft}};
 *
 * // hard floor, soft ceiling
 * design::OutputLimits{.outputs = {0}, .lower = {0.0}, .upper = {1.0}, .softness = {.lower = {0.0}}};
 * @endcode
 *
 * @note Compare with MATLAB®'s `mpc` `MinECR` and `MaxECR` (equal concern for relaxation), which
 *       are relative to each signal's `ScaleFactor`.
 */
template<size_t N, typename T = double>
struct Softness {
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

} // namespace detail

/**
 * @struct StateLimits
 * @brief Constrains the listed states over an MPC's horizon or an MHE's window, as soft constraints
 *        by default.
 *
 * `StateLimits{.states = {2}, .lower = -0.26, .upper = 0.26}` bounds state 2 of the design's
 * model. The indices are zero-based, and a delayed model's delay states come after the plant's
 * states. `NXC` is deduced from `.states`, which lists at least one state (`StateLimits<0>` does
 * not compile), and an end on one state may be a bare number. An end left out is unbounded, and a
 * state not listed adds no rows to the QP.
 *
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
 * At run time, `set_limits()` of the law or the estimator takes this option, and `state_limits()`
 * returns it. It moves the ends: `.states` and `.softness` are the design's, and an option with others
 * is refused. A listed state with both ends left out still has its rows, so its limits can be given at
 * run time. An index out of range or listed twice is refused with
 * `DesignStatus::bad_index_lists`, and an end that is not finite, or a lower end above its upper
 * one, with `DesignStatus::invalid_parameter`. A
 * negative or non-finite softness is refused with `DesignStatus::bad_weights`.
 */
template<size_t NXC, typename T = double>
struct StateLimits {
    using option_kind = kind::StateLimits; ///< Design option kind
    static constexpr size_t listed = NXC;  ///< Number of bounded states
    static_assert(NXC > 0, "StateLimits lists the states it bounds: .states = {i, ...}, at least one.");

    // An array, so bare braces give NXC.
    size_t states[NXC]{}; ///< Zero-based indices of the model states it bounds, each once

    /** @brief Lower bound per listed state [units of x], relaxed by softness.lower (default: unbounded). */
    ColVec<NXC, T> lower = Matrix<NXC, 1, T>::constant(-damp::numeric_limits<T>::max());

    /** @brief Upper bound per listed state [units of x], relaxed by softness.upper (default: unbounded). */
    ColVec<NXC, T> upper = Matrix<NXC, 1, T>::constant(damp::numeric_limits<T>::max());

    Softness<NXC, T> softness{}; ///< Softness per end [units of x], finite and ≥ 0, sized near upper − lower (0 = hard; default 1)
};

/** @brief StateLimits{.states = {i, …}, …}: the count from the indices, and the scalar of the first field that is a number, a column, or a Softness (double with none). */
template<size_t N, typename L = detail::FieldBraces<N>, typename U = detail::FieldBraces<N>, typename S = detail::FieldBraces<N>>
StateLimits(const size_t (&)[N], L = {}, U = {}, S = {}) -> StateLimits<N, detail::first_scalar_t<detail::field_scalar_t<L>, detail::field_scalar_t<U>, detail::field_scalar_t<S>, double>>;

} // namespace design

namespace detail {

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

} // namespace detail

} // namespace damp

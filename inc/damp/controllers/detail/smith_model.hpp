// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file smith_model.hpp
 * @brief What the Smith predictor runs on: its first-order model sampled with the input delay
 *        (design::smith_predictor), as members or as the constants of a `constexpr` design's Law<kRes, T>,
 *        and the ring of the commands in flight (SmithPredictor)
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/detail/delay_split.hpp" // split_delay

namespace damp {
namespace detail {

/** @brief Which of the Smith predictor's optional members an Off stands in for (Off, maybe). */
enum class SmithSlot : uint8_t {
    smith_stale, ///< SmithGainSet's gain on the command before the switch (a delay of whole samples)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::SmithSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/** @brief What a SmithGainSet holds beyond its pole, its gains on u_k and u_{k−d}, and its delay: each part a bit (detail/parts.hpp). */
enum class SmithParts : uint8_t {
    none = 0,        ///< No gain on the command before the switch: a `constexpr` design's Law of a delay of whole samples
    stale = 1U << 0, ///< The gain on the command before the switch, u_{k−d−1}: the runtime's, and a Law's of a delay that is not a whole number of samples
};

/** @brief SmithParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<SmithParts> = true;

/**
 * @brief A SmithPredictor's model: its pole, its gains and the delay's whole samples, the members
 *        a SmithPredictor holds or the constants of a `constexpr` design's Law<kRes, T>
 *
 * @tparam C     Where its design is checked: where_declared for a `constexpr` design's Law
 * @tparam Parts What it holds beyond its pole, its gains on u_k and u_{k−d}, and its delay:
 *               SmithParts::stale, the gain on the command before the switch, which the runtime
 *               holds and a `constexpr` design's Law only for a delay that is not a whole number
 *               of samples (b_stale ≠ 0), so a whole one is no term and no RAM
 */
template<typename T, Checked C = Checked::at_run_time, SmithParts Parts = SmithParts::stale>
struct SmithGainSet {
    static constexpr Checked    checked = C;                           ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true
    static constexpr SmithParts parts = Parts;                         ///< What it holds beyond its pole, its gains on u_k and u_{k−d}, and its delay
    static constexpr bool       stale = has(Parts, SmithParts::stale); ///< The gain on u_{k−d−1} is held

    T                                                             a{T{0}};          ///< e^{−T_s/τ}
    T                                                             b{T{0}};          ///< The delay-free model's gain on u_k
    T                                                             b_fresh{T{0}};    ///< The delayed model's gain on u_{k−d}
    [[no_unique_address]] maybe<stale, T, SmithSlot::smith_stale> b_stale{};        ///< Its gain on u_{k−d−1} (0 for a delay of whole samples): none where the structure leaves it out
    size_t                                                        delay_samples{0}; ///< d, the delay's whole periods
};

/**
 * @brief The model of pole @p a, gains @p b, @p b_fresh, @p b_stale and @p d whole periods, or
 *        nullopt when it does not run in N delay states: an entry not finite, b = 0, d > N, d = N
 *        with a gain on the command before the oldest held, or b_stale ≠ 0 where @p Parts leaves
 *        that gain out
 */
template<size_t N, Checked C = Checked::at_run_time, SmithParts Parts = SmithParts::stale, typename T>
[[nodiscard]] constexpr damp::optional<SmithGainSet<T, C, Parts>> smith_gain_set(T a, T b, T b_fresh, T b_stale, size_t d) {
    using Set = SmithGainSet<T, C, Parts>;
    const bool finite = damp::isfinite(a) && damp::isfinite(b) && damp::isfinite(b_fresh) && damp::isfinite(b_stale);
    if (!finite || (b == T{0}) || (d > N) || (d == N && b_stale != T{0}) || (!Set::stale && b_stale != T{0})) {
        return damp::nullopt;
    }
    Set set{.a = a, .b = b, .b_fresh = b_fresh, .delay_samples = d};
    if constexpr (Set::stale) {
        set.b_stale = b_stale;
    }
    return set;
}

} // namespace detail

namespace design::detail {

/**
 * @brief The first-order model K/(τs + 1) under ZOH at T_s, with an input delay θ = d·T_s + τ_f
 *        (0 ≤ τ_f < T_s): the delay-free model x⁺ = a x + b u, and the delayed one
 *        x⁺ = a x + b_fresh u_{k−d} + b_stale u_{k−d−1}
 *
 * Over a period the delayed input holds u_{k−d−1} until τ_f, then u_{k−d}, so
 * b_stale = e^{−(T_s−τ_f)/τ}·K(1 − e^{−τ_f/τ}) and b_fresh = K(1 − e^{−(T_s−τ_f)/τ}), and
 * b = b_fresh + b_stale = K(1 − a), so both models settle on the same output. A delay of whole
 * samples has b_stale = 0.
 */
template<typename T>
struct SmithModel {
    T            a{T{0}};                  ///< e^{−T_s/τ}
    T            b{T{0}};                  ///< The delay-free model's gain on u_k: b_fresh + b_stale
    T            b_fresh{T{0}};            ///< The delayed model's gain on u_{k−d}, held from the switch
    T            b_stale{T{0}};            ///< Its gain on u_{k−d−1}, held until the switch (0 for whole samples)
    size_t       whole{0};                 ///< d, the delay's whole periods
    DesignStatus status{DesignStatus::ok}; ///< ok, invalid_sample_time or invalid_parameter
};

/**
 * @brief The model of a plant of gain @p K and time constant @p tau sampled at @p Ts, its input
 *        @p seconds late, in at most @p capacity delay states
 * @return status invalid_sample_time for a Ts that is not finite and positive; invalid_parameter
 *         for K not finite or 0, τ not finite and positive, a delay that is negative, not finite
 *         or longer than capacity·Ts, or a model gain that is 0 or not finite; else ok
 */
template<typename T>
[[nodiscard]] constexpr SmithModel<T> smith_model(T K, T tau, T seconds, T Ts, size_t capacity) {
    SmithModel<T> m{};
    if (!damp::finite_positive(Ts)) {
        m.status = DesignStatus::invalid_sample_time;
        return m;
    }
    const auto split = split_delay(seconds, Ts, capacity);
    if (!damp::isfinite(K) || K == T{0} || !damp::finite_positive(tau) || !split) {
        m.status = DesignStatus::invalid_parameter;
        return m;
    }
    m.whole = split->whole;
    m.a = damp::exp(-Ts / tau);
    const T held = damp::exp(-(Ts - split->fraction) / tau); // over the part of the period after the switch
    m.b_fresh = K * (T{1} - held);
    m.b_stale = (split->fraction > T{0}) ? (held * K * (T{1} - damp::exp(-split->fraction / tau))) : T{0};
    m.b = m.b_fresh + m.b_stale;
    if (!damp::isfinite(m.b) || !damp::isfinite(m.b_fresh) || !damp::isfinite(m.b_stale) || m.b == T{0}) {
        m.status = DesignStatus::invalid_parameter;
    }
    return m;
}

} // namespace design::detail

} // namespace damp

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file signal_filter.hpp
 * @brief What a composite law asks of the design of the filter it holds: whether it is stable, its
 *        gain at DC, and its direct term (design::detail::signal_filter)
 */

#include "damp/backend.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/fir.hpp"
#include "damp/filters/first_order_section.hpp"

namespace damp::design::detail {

/** @brief What a composite law checks of its filter. */
template<typename T>
struct SignalFilter {
    bool stable{false}; ///< Every pole is inside the unit circle
    T    dc{};          ///< Its gain at DC, read where it is stable
    T    direct{};      ///< Its direct term: what a tick's output takes of the same tick's input
};

/** @brief Of a first-order section, or a second-order one: by its margins from the stability triangle, and the sums at z = 1 it runs on. */
template<typename R>
    requires requires(const R& r) { r.a1; r.b_dc; r.a_dc; }
[[nodiscard]] constexpr auto signal_filter(const R& r) {
    using T = damp::remove_cvref_t<decltype(r.a1)>;
    T a2{0};
    if constexpr (requires { r.a2; }) {
        a2 = r.a2;
    }
    const auto m = section_margins(r.a1, a2);
    const auto sums = kept_sums(r);
    const bool stable = m.dc > T{0} && m.nyquist > T{0} && m.loss > T{0};
    return SignalFilter<T>{.stable = stable, .dc = stable ? sums.b / sums.a : T{0}, .direct = r.b0};
}

/** @brief Of a cascade of them, a low-pass's too: every section's. */
template<size_t NS, typename T>
[[nodiscard]] constexpr SignalFilter<T> signal_filter(const SecondOrderSectionsResult<NS, T>& r) {
    SignalFilter<T> out{.stable = true, .dc = T{1}, .direct = T{1}};
    for (const auto& section : r.sections) {
        const auto one = signal_filter(section);
        out = {.stable = out.stable && one.stable, .dc = out.dc * one.dc, .direct = out.direct * one.direct};
    }
    return out;
}

/** @brief Of an FIR filter, stable as it has no feedback: the sum of its taps. */
template<size_t MaxTaps, typename T>
[[nodiscard]] constexpr SignalFilter<T> signal_filter(const FirResult<MaxTaps, T>& r) {
    SignalFilter<T> out{.stable = true, .direct = r.b[0]};
    for (size_t k = 0; k < r.n_taps; ++k) {
        out.dc += r.b[k];
    }
    return out;
}

/** @brief The design of a filter of one signal, which a composite law can hold. */
template<typename R>
concept signal_filter_design = requires(const R& r) { signal_filter(r).stable; };

} // namespace damp::design::detail

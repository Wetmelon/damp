// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file measurement_filter.hpp
 * @brief Puts a filter between the plant's reading and the law: MeasurementFilter, among the
 *        options of design::pid, the lead-lag designs, design::smith_predictor, and
 *        design::loop_margins.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design {

namespace detail {

/** @brief A filter's model, and its design's status: void where there is none to read. */
template<typename Sys>
struct ReadingFilter {
    Sys          sys{};                    ///< From the raw reading to the filtered one, continuous or at its period
    DesignStatus status{DesignStatus::ok}; ///< ok, or why the filter's design failed
};

/** @brief No model: the argument is no filter. */
template<>
struct ReadingFilter<void> {};

/** @brief The model of @p filter: itself where it is a StateSpace, a transfer function's realization (continuous), or a filter design's to_state_space(). */
template<typename F>
[[nodiscard]] constexpr auto reading_filter(const F& filter) {
    if constexpr (is_state_space_v<F>) {
        return ReadingFilter<F>{.sys = filter};
    } else if constexpr (requires { filter.num; filter.den; filter.to_state_space(); }) { // a TransferFunction
        const auto sys = filter.to_state_space();
        using Model = ReadingFilter<damp::remove_cvref_t<decltype(*sys)>>;
        return sys ? Model{.sys = *sys} : Model{.status = DesignStatus::invalid_parameter}; // den[0] = 0
    } else if constexpr (requires { filter.tf; filter.status; }) {                                                    // a continuous filter design
        auto out = reading_filter(filter.tf);
        if (!filter.success) {
            out.status = filter.status;
        }
        return out;
    } else if constexpr (requires { filter.to_state_space().A; filter.status; }) { // a filter design at Ts
        return ReadingFilter<damp::remove_cvref_t<decltype(filter.to_state_space())>>{.sys = filter.to_state_space(), .status = filter.status};
    } else {
        return ReadingFilter<void>{};
    }
}

/** @brief The states of a filter's model, 0 for one that is no filter of one reading. */
template<typename Model>
inline constexpr size_t reading_filter_states = 0;

/** @brief A filter of one reading: its model's states. */
template<size_t NF, typename T, size_t NW, size_t NV>
inline constexpr size_t reading_filter_states<ReadingFilter<StateSpace<NF, 1, 1, T, NW, NV>>> = NF;

/** @brief Whether @p F is a filter that a MeasurementFilter takes: a linear one, of one reading, with a state. */
template<typename F>
inline constexpr bool filters_reading = reading_filter_states<decltype(reading_filter(damp::declval<const F&>()))> > 0;

} // namespace detail

/**
 * @struct MeasurementFilter
 * @brief Puts the filter that runs on the reading in the loop the design tunes and checks.
 *
 * A filter ahead of a law is part of its loop: a first-order low-pass at @f$f_c@f$ takes
 * @f$\arctan(\omega_c / 2\pi f_c)@f$ of phase at the crossover @f$\omega_c@f$. Give the design the
 * result that the firmware's filter runs, so that the cutoff is written once and sets both the
 * filter's coefficients and the law's gains. The law does not run the filter: tick the filter first,
 * and give the law its output.
 *
 * @code
 * constexpr double kTs = 0.01;
 * static constexpr auto kLpf = design::lowpass<1>({.cutoff = 5.0}, kTs);
 * static constexpr auto kPi = design::pid(design::FOPDT{.K = 0.1, .L = 0.02, .tau = 0.5}, kTs, design::SIMC{.tau_c = 0.15},
 *                                         design::MeasurementFilter{kLpf});
 * static constinit Law<kLpf, float> lpf;
 * static constinit Law<kPi, float> pi;
 * float tick(float r, float y) { return pi.step(r, lpf.step(y)); }
 * @endcode
 *
 * It takes one of these:
 * - a filter design at `Ts`: `design::lowpass`, `notch`, `fir`, and the others, whose
 *   `to_state_space()` is the filter as it runs. A filter at another period than the law's is refused
 *   with `DesignStatus::invalid_sample_time`;
 * - a model of a filter that is not in the firmware, such as the anti-alias RC ahead of the ADC: a
 *   filter design without `Ts` (`design::lowpass_1st({.cutoff = 1e3})`), a `TransferFunction` in s, or a
 *   `StateSpace`. A continuous one is sampled with the plant, so it needs a continuous plant.
 *
 * `design::pid` and `design::smith_predictor` take the filter as a dead time and a gain where they tune on
 * an `FOPDT`, and `LoopShape`, `design::lead`, `lag`, and `lead_lag` fit their loop on its response at the
 * crossover. A `Require` and `design::loop_margins` measure the loop with the filter itself. A design
 * without a plant has no loop to put it in and refuses it, as do the designs with an estimator, which
 * reads the raw reading.
 *
 * For two filters, connect their models: `MeasurementFilter{*series(rc, kLpf.to_state_space())}` at one
 * period. The reference and an operating point's `.y` are in the units of the filtered reading, which
 * a filter with a gain of 1 at DC leaves as the plant's. A filter whose own design failed gives the law's
 * design the same status, and a model with an entry that is not finite `DesignStatus::invalid_parameter`.
 *
 * @tparam F The filter's design result, or its model
 */
template<typename F>
struct MeasurementFilter {
    static_assert(
        detail::filters_reading<F>,
        "A MeasurementFilter is a linear filter of one reading, one input and one output: a filter's design, MeasurementFilter{design::lowpass<1>({.cutoff = fc}, kTs)}, "
        "or its model, a StateSpace or a TransferFunction."
    );
    using option_kind = kind::MeasurementFilter; ///< Design option kind
    F filter{};                                  ///< The filter's design result, or its model
};

/** @brief The filter's type from the filter: `MeasurementFilter{kLpf}`. */
template<typename F>
MeasurementFilter(F) -> MeasurementFilter<F>;

} // namespace damp::design

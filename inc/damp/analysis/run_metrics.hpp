// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file run_metrics.hpp
 * @brief Measures a simulation's run: a response on a channel and a window, its error, and the command.
 *
 * Each takes the run, the channel, and a window, so a SIL reads a second step or
 * a disturbance without copying a trace out: `step_info(sim, 0, {1.0, 3.0}, r)`. The channel is an
 * output's index, or `StateIndex{i}` for a state. A window holds the samples with t₀ ≤ t ≤ t₁, and
 * every time returned counts from t₀. One with no sample returns the measure's defaults, not recovered.
 */

#include <cstddef>
#include <vector>

#include "damp/analysis/time_response.hpp"
#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::analysis {

/** @brief Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}`. */
struct StateIndex {
    std::size_t index{0}; ///< The state's index
};

/** @brief Sets the error a response counts as recovered within, in error_info: `{.error = 0.5}`. */
template<typename T = double>
struct RecoveryBand {
    T error{}; ///< The largest |y − r| inside the band, in y's units (default 0)
};

/** @brief Holds a response's error against a constant reference over a window, e = y − r. */
template<typename T = double>
struct ErrorInfo {
    T    worst{};          ///< The largest |e|
    T    worst_time{};     ///< [s] When it came
    T    recovery_time{};  ///< [s] When |e| came back inside the band for good: 0 if it never left it, the window's length if not recovered
    bool recovered{false}; ///< The window ends inside the band
    T    integral{};       ///< ∫|e| dt over the window [units·s]
    T    rms{};            ///< The time-weighted RMS of e (0 where the samples span no time)
    T    last{};           ///< e at the window's last sample, signed
};

/** @brief Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits. */
template<typename T = double>
struct CommandInfo {
    T           peak{};          ///< The largest |u|
    T           min{};           ///< The lowest u
    T           max{};           ///< The highest u
    T           travel{};        ///< Σ|Δu|, the distance the command moved
    std::size_t reversals{0};    ///< Times the command changed direction
    std::size_t landings{0};     ///< Times it came onto a limit from off it, the window's first value included
    T           time_at_lower{}; ///< [s] Time on its lower limit
    T           time_at_upper{}; ///< [s] Time on its upper limit
};

/** @brief Matches a run with a time vector and output vectors: a SimulationResult, an LsimResult, a hybrid, or a two-rate run. */
template<typename R>
concept OutputRun = requires(const R& run) {
    run.t.front();
    run.y.front()[0];
};

/** @brief Matches a channel of a run: an output's index, or a StateIndex. */
template<typename C>
concept RunChannel = damp::is_integral_v<C> || damp::is_same_v<C, StateIndex>;

/** @brief Names the scalar of a run, the type of its times. */
template<typename R>
using run_scalar_t = decltype(R::t)::value_type;

/** @brief Holds a window of a run's time, {t₀, t₁} [s], both ends included: `{1.0, 3.0}`. */
template<typename R>
using run_window_t = damp::pair<run_scalar_t<R>, run_scalar_t<R>>;

namespace detail {

/** @brief A channel of a run over a window, its times counted from the window's start. */
template<typename T>
struct WindowedSignal {
    std::vector<T> t{};             ///< [s] Each sample's time, from the window's start
    std::vector<T> y{};             ///< The channel at each sample
    bool           diverged{false}; ///< The run failed inside the window, or the channel holds a sample that is not finite
    T              diverged_at{};   ///< When: the first such sample's time, or the last one's of a run cut short
};

/** @brief Sample @p k of output @p i. */
template<typename Run>
[[nodiscard]] auto channel_at(const Run& run, std::size_t i, std::size_t k) {
    return run.y[k][i];
}

/** @brief Sample @p k of a state. */
template<typename Run>
[[nodiscard]] auto channel_at(const Run& run, StateIndex i, std::size_t k) {
    return run.x[k][i.index];
}

/** @brief Whether @p t is in @p window, its ends included to the rounding of a tick's time k·Ts. */
template<typename T>
[[nodiscard]] constexpr bool in_window(T t, const damp::pair<T, T>& window) {
    const T rounding = T{4} * eps<T>() * damp::abs(t);
    return t >= window.first - rounding && t <= window.second + rounding;
}

/** @brief @p channel of @p run over @p window. */
template<typename Run, typename Channel>
[[nodiscard]] WindowedSignal<run_scalar_t<Run>> windowed(const Run& run, Channel channel, const run_window_t<Run>& window) {
    WindowedSignal<run_scalar_t<Run>> out;
    for (std::size_t k = 0; k < run.t.size(); ++k) {
        if (in_window(run.t[k], window)) {
            out.t.push_back(damp::max(run.t[k] - window.first, run_scalar_t<Run>{0}));
            out.y.push_back(channel_at(run, channel, k));
        }
    }
    const std::size_t bad = first_not_finite(out.y);
    out.diverged = bad < out.y.size();
    if constexpr (requires { run.success; }) {
        out.diverged = out.diverged || (!run.success && !run.t.empty() && run.t.back() < window.second);
    }
    if (out.diverged && !out.t.empty()) {
        out.diverged_at = out.t[damp::min(bad, out.t.size() - 1)];
    }
    return out;
}

/** @brief An output's index as a std::size_t, a StateIndex as it is. */
template<RunChannel C>
[[nodiscard]] constexpr auto as_channel(C c) {
    if constexpr (damp::is_integral_v<C>) {
        return static_cast<std::size_t>(c);
    } else {
        return c;
    }
}

} // namespace detail

/**
 * @brief Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start.
 *
 * A run that failed inside the window, or a channel with a sample that is not finite, has diverged: not
 * risen, its overshoot and peak the scalar's largest value and its settling time the window's length.
 *
 * @param run     The run
 * @param channel An output's index, or StateIndex{i}
 * @param window  {t₀, t₁} [s]: the step at t₀, the change measured from the value there
 * @param y_final The value the response settles to
 * @param band    Settling band, its fraction of |y_final − y(t₀)| (default ±2 %)
 * @return StepInfo, its times from t₀
 */
template<OutputRun Run, RunChannel Channel>
[[nodiscard]] StepInfo<run_scalar_t<Run>> step_info(
    const Run& run, Channel channel, const run_window_t<Run>& window, run_scalar_t<Run> y_final,
    const SettlingBand<run_scalar_t<Run>>& band = {}
) {
    const auto s = detail::windowed(run, detail::as_channel(channel), window);
    return s.diverged ? detail::diverged_step(window.second - window.first, s.diverged_at) : step_info(s.y, s.t, y_final, band);
}

/**
 * @brief Measures a response in a run: a channel's extremes over a window, and its settling to @p y_final.
 *
 * @param run     The run
 * @param channel An output's index, or StateIndex{i}
 * @param window  {t₀, t₁} [s]
 * @param y_final The value it settles to
 * @param band    Settling band, its fraction of the window's peak error (default 2 %)
 * @return ResponseInfo, its times from t₀
 */
template<OutputRun Run, RunChannel Channel>
[[nodiscard]] ResponseInfo<run_scalar_t<Run>> response_info(
    const Run& run, Channel channel, const run_window_t<Run>& window, run_scalar_t<Run> y_final,
    const SettlingBand<run_scalar_t<Run>>& band = {}
) {
    const auto s = detail::windowed(run, detail::as_channel(channel), window);
    return s.diverged ? detail::diverged_response(window.second - window.first, s.diverged_at) : response_info(s.y, s.t, y_final, band);
}

/**
 * @brief Measures how far a run's channel strays from @p r over a window, and when it is back: a disturbance's rejection.
 *
 * With a disturbance at t₀, `worst` is the deviation it causes and `recovery_time` how long until
 * |y − r| stays within @p band, the window's length where it ends outside it, so a sweep ranks the
 * run that never recovers as the slowest. On a window at the end of a run, `worst` is what the law leaves.
 * A run that failed inside the window, or a channel with a sample that is not finite, has diverged:
 * not recovered, its errors the scalar's largest value.
 *
 * @param run     The run
 * @param channel An output's index, or StateIndex{i}
 * @param window  {t₀, t₁} [s]
 * @param r       The reference
 * @param band    The |y − r| that counts as recovered, `{.error = …}` (default 0)
 * @return ErrorInfo, its times from t₀
 */
template<OutputRun Run, RunChannel Channel>
[[nodiscard]] ErrorInfo<run_scalar_t<Run>> error_info(
    const Run& run, Channel channel, const run_window_t<Run>& window, run_scalar_t<Run> r,
    const RecoveryBand<run_scalar_t<Run>>& band = {}
) {
    using T = run_scalar_t<Run>;
    const auto s = detail::windowed(run, detail::as_channel(channel), window);
    if (s.diverged) {
        constexpr T worst = damp::numeric_limits<T>::max();
        return {.worst = worst, .worst_time = s.diverged_at, .recovery_time = window.second - window.first, .integral = worst, .rms = worst, .last = worst};
    }
    ErrorInfo<T> info;
    T            squares{};
    bool         inside = true;
    for (std::size_t k = 0; k < s.t.size(); ++k) {
        const T e = s.y[k] - r;
        const T size = damp::abs(e);
        if (size > info.worst) {
            info.worst = size;
            info.worst_time = s.t[k];
        }
        if (size <= band.error && !inside) {
            info.recovery_time = s.t[k];
        }
        inside = size <= band.error;
        info.recovered = inside;
        if (k + 1 < s.t.size()) {
            const T dt = s.t[k + 1] - s.t[k];
            info.integral += size * dt;
            squares += e * e * dt;
        }
        info.last = e;
    }
    if (!info.recovered) {
        info.recovery_time = window.second - window.first;
    }
    if (!s.t.empty() && s.t.back() > s.t.front()) {
        info.rms = damp::sqrt(squares / (s.t.back() - s.t.front()));
    }
    return info;
}

/**
 * @brief Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits.
 *
 * The plant filters a command that chatters, so a response alone does not show it. On a sampled
 * simulation the command is what the law returned at each tick in the window, held to the next; on
 * any other run it is the input recorded. It is on a limit within a few float roundings of it,
 * so a float law and a limit written in double agree.
 *
 * @param run    The run
 * @param input  The input's index
 * @param window {t₀, t₁} [s]
 * @param limits The inputs' limits, one entry per input (default unbounded)
 * @return CommandInfo, its times in seconds
 */
template<typename Run, typename Input = std::size_t>
    requires requires(const Run& run) { run.t.front(); run.u.front()[0]; }
[[nodiscard]] CommandInfo<run_scalar_t<Run>> command_info(
    const Run& run, Input input, const run_window_t<Run>& window,
    const Bounds<decltype(run.u)::value_type::rows(), run_scalar_t<Run>>& limits = {}
) {
    using T = run_scalar_t<Run>;
    const auto  i = static_cast<std::size_t>(input);
    const auto* t = &run.t;
    const auto* u = &run.u;
    if constexpr (requires { run.t_tick; run.command; }) {
        if (!run.t_tick.empty()) {
            t = &run.t_tick;
            u = &run.command;
        }
    }
    const T lower = limits.lower[i];
    const T upper = limits.upper[i];
    const T rounding = static_cast<T>(4.0f * damp::numeric_limits<float>::epsilon());

    CommandInfo<T> info;
    bool           first = true;
    bool           was_on = false;
    T              last{};
    T              last_move{};
    for (std::size_t k = 0; k < t->size(); ++k) {
        if (!detail::in_window((*t)[k], window)) {
            continue;
        }
        const T v = (*u)[k][i];
        const T until = damp::min((k + 1 < t->size()) ? (*t)[k + 1] : run.t.back(), window.second);
        const T held = damp::max(until - (*t)[k], T{0});
        const T move = first ? T{0} : v - last;
        if (move != T{0}) {
            info.reversals += ((move > T{0}) != (last_move > T{0}) && last_move != T{0}) ? 1U : 0U;
            last_move = move;
        }
        info.peak = damp::max(info.peak, damp::abs(v));
        info.min = first ? v : damp::min(info.min, v);
        info.max = first ? v : damp::max(info.max, v);
        info.travel += damp::abs(move);
        const bool at_lower = v <= lower + (rounding * damp::abs(lower));
        const bool at_upper = v >= upper - (rounding * damp::abs(upper));
        info.time_at_lower += at_lower ? held : T{0};
        info.time_at_upper += at_upper ? held : T{0};
        info.landings += ((at_lower || at_upper) && !was_on) ? 1U : 0U;
        was_on = at_lower || at_upper;
        last = v;
        first = false;
    }
    return info;
}

} // namespace damp::analysis

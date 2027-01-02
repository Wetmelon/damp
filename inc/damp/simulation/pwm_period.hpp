// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pwm_period.hpp
 * @brief Simulates a converter or an inverter switch by switch, one PWM period at a time, with the dead time of its gate drivers.
 *
 * A law for a converter is designed on an average, and its duty is loaded a period after the sample it
 * was computed from. The switched circuit shows what that leaves out: the ripple, where in it the
 * current is sampled, and what the dead time takes. Write the circuit as ẋ = f(x, on), from the
 * outputs of the PWM channels that are on, and call `simulate_pwm_period` once a period, around the tick
 * of the firmware. The circuit may be nonlinear, and a diode is an `if` on the sign of its current.
 * `simulate_piecewise_lti` is for a few linear modes, which it solves exactly.
 *
 * @par Example
 * @code
 * // A synchronous buck from 24 V, x = [i_L, v_C]: with both switches off, a diode takes the current
 * constexpr double L = 10e-6, C = 330e-6, R = 1.2, kTs = 5e-6;
 * const auto buck = [](const ColVec<2>& x, const sim::PWMOutputs<1>& on) {
 *     const bool   to_input = on.main[0] || (on.off(0) && x[0] < 0.0);
 *     const double v_node = to_input ? 24.0 : 0.0;
 *     return ColVec{(v_node - x[1]) / L, (x[0] - (x[1] / R)) / C};
 * };
 *
 * // law: a Law<kRes, float> that commands the duty from the current and the output voltage
 * ColVec x{0.0, 0.0};
 * ColVec duty{0.0};
 * for (int k = 0; k < 2000; ++k) {
 *     const float next = law.step(12.0f, x.as<float>());                        // the sample, at the period's start
 *     x = sim::simulate_pwm_period(buck, x, duty, kTs, {.dead_time = 50e-9}).x; // under the duty of the tick before
 *     duty[0] = static_cast<double>(next);                                      // the timer loads it for the next period
 * }
 * @endcode
 */

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp::sim {

/** @brief Says which outputs of N PWM channels are on: each channel's own, and its complement. In the dead time neither is. */
template<size_t N>
struct PWMOutputs {
    damp::array<bool, N> main{};       ///< The channels' own outputs, on for the duty
    damp::array<bool, N> complement{}; ///< Their complements, on for the rest

    /** @brief Returns whether neither output of channel @p k is on, so that a diode takes its leg's current. */
    [[nodiscard]] constexpr bool off(size_t k) const { return !main[k] && !complement[k]; }
};

/** @brief Sets the dead time of a simulated PWM period, and how finely it is integrated. */
struct PWMPeriodOptions {
    double      dead_time{0.0}; ///< [s] From an output's turn-off to its complement's turn-on, both ways
    std::size_t steps{48};      ///< Integration steps in a period, shared out over the intervals between its edges. Each takes two at least
};

/** @brief Holds where a simulated PWM period ends, and its average. */
template<size_t NX>
struct [[nodiscard]] PWMPeriodResult {
    ColVec<NX> x{};       ///< The state at the period's end
    ColVec<NX> average{}; ///< The state's average over the period
};

namespace detail {

/** @brief Holds one channel's edges in a period: when its pulse starts and ends, centered, and how long both outputs are off after each. */
struct PWMPulse {
    double rise{};      ///< [s] Where the complement turns off
    double fall{};      ///< [s] Where the channel's own output turns off
    double dead_time{}; ///< [s] From each to the other output's turn-on: 0 at a duty of 0 or 1, which does not switch

    /** @brief The pulse of a duty, which is held to [0, 1]. */
    [[nodiscard]] static PWMPulse of(double duty, double Ts, double dead_time) {
        const double rise = 0.5 * (1.0 - damp::clamp(duty, 0.0, 1.0)) * Ts;
        return {.rise = rise, .fall = Ts - rise, .dead_time = (rise > 0.0 && rise < 0.5 * Ts) ? dead_time : 0.0};
    }

    /** @brief Where the complement turns on, in a period of @p Ts: past its end, at the same place of the next one. */
    [[nodiscard]] double complement_on(double Ts) const { return fall + dead_time < Ts ? fall + dead_time : fall + dead_time - Ts; }

    [[nodiscard]] bool main_at(double t) const { return t >= rise + dead_time && t < fall; }
    [[nodiscard]] bool complement_at(double t, double Ts) const {
        const double on = complement_on(Ts);
        return on < fall ? (t >= on && t < rise) : (t < rise || t >= on);
    }
};

} // namespace detail

/**
 * @brief Simulates one PWM period of a switched circuit, ẋ = circuit(x, on), from its state at the period's start.
 *
 * Each channel's pulse is centered in the period, as an up-down counter makes it. So the period starts in
 * the middle of the complement's interval, where an inductor's ripple crosses its average: a law that
 * samples there reads the average. Each interval between two edges is integrated on its own, by RK4. A duty
 * of 0 or 1 does not switch and has no dead time. At a period's start the dead time of the last falling edge may not
 * be over: it is taken to be where this period's own edge puts it.
 *
 * The circuit is a function `(const ColVec<NX>& x, const PWMOutputs<N>& on)` that returns ẋ. Give it the sources of
 * this period, such as the line's voltage in the period's middle, as captures.
 *
 * `after_step`, called as `after_step(t, x, on)` after each integration step with the time in the period, records the ripple.
 * It takes x by reference and may change it: a diode that stops a current at 0 sets it there.
 *
 * @param circuit    The circuit's ẋ from its state and the outputs that are on
 * @param x0         The state at the period's start
 * @param duties     The duty of each channel, in [0, 1]
 * @param Ts         The period [s]
 * @param options    The dead time and the integration steps
 * @param after_step Called after each integration step, left out where nothing looks inside the period
 * @return The state at the period's end, and its average
 */
template<size_t NX, size_t N, typename Circuit, typename AfterStep>
PWMPeriodResult<NX> simulate_pwm_period(
    const Circuit&          circuit,
    const ColVec<NX>&       x0,
    const ColVec<N>&        duties,
    double                  Ts,
    const PWMPeriodOptions& options,
    AfterStep&&             after_step
) {
    damp::array<detail::PWMPulse, N> pulses{};
    damp::array<double, (4 * N) + 2> edges{};
    edges[1] = Ts;
    for (size_t k = 0; k < N; ++k) {
        const auto p = detail::PWMPulse::of(duties[k], Ts, options.dead_time);
        pulses[k] = p;
        edges[2 + (4 * k)] = p.rise;
        edges[3 + (4 * k)] = p.rise + p.dead_time;
        edges[4 + (4 * k)] = p.fall;
        edges[5 + (4 * k)] = p.complement_on(Ts);
    }
    std::sort(edges.begin(), edges.end());

    ColVec<NX> x = x0;
    ColVec<NX> area{};
    for (size_t j = 0; j + 1 < edges.size(); ++j) {
        const double span = edges[j + 1] - edges[j];
        if (!(span > 0.0)) {
            continue;
        }
        PWMOutputs<N> on{};
        const double  middle = 0.5 * (edges[j] + edges[j + 1]);
        for (size_t k = 0; k < N; ++k) {
            on.main[k] = pulses[k].main_at(middle);
            on.complement[k] = pulses[k].complement_at(middle, Ts);
        }
        const int    n = damp::max(2, static_cast<int>(std::ceil(static_cast<double>(options.steps) * span / Ts)));
        const double h = span / n;
        for (int i = 1; i <= n; ++i) {
            const ColVec<NX> k1 = circuit(x, on);
            const ColVec<NX> k2 = circuit(ColVec<NX>{x + (k1 * (0.5 * h))}, on);
            const ColVec<NX> k3 = circuit(ColVec<NX>{x + (k2 * (0.5 * h))}, on);
            const ColVec<NX> k4 = circuit(ColVec<NX>{x + (k3 * h)}, on);
            area += (x * h) + ((k1 + k2 + k3) * (h * h / 6.0)); // the same step of ∫x dt
            x += (k1 + (k2 * 2.0) + (k3 * 2.0) + k4) * (h / 6.0);
            after_step(edges[j] + (i * h), x, on);
        }
    }
    return {.x = x, .average = area / Ts};
}

/** @brief Simulates one PWM period of a switched circuit without looking inside it. */
template<size_t NX, size_t N, typename Circuit>
PWMPeriodResult<NX> simulate_pwm_period(const Circuit& circuit, const ColVec<NX>& x0, const ColVec<N>& duties, double Ts, const PWMPeriodOptions& options = {}) {
    return simulate_pwm_period(circuit, x0, duties, Ts, options, [](double, ColVec<NX>&, const PWMOutputs<N>&) {});
}

} // namespace damp::sim

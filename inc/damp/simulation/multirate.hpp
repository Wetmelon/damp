// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file multirate.hpp
 * @brief Simulates a closed loop whose laws tick at different rates.
 *
 * Firmware runs its loops at several rates: a current loop in an interrupt at kilohertz, a speed
 * or a position loop in a task at a tenth or a hundredth of that. A SIL that runs them all at one
 * rate misses what the rates do to each other: the outer loop's reference held between its ticks,
 * and the plant the outer loop sees only on its own grid. Those are where most "works in the
 * simulation, oscillates on the bench" gaps come from. `simulate_two_rate` runs an outer law that
 * gives the inner one its reference, and `simulate_multirate` runs one step per base tick that
 * schedules its own laws with `fires_at`.
 *
 * @par Example
 * @code
 * // A DC motor, x = [i, ω] and u = V: a current loop every 100 µs under a speed loop every 1 ms
 * constexpr double R = 1.0, L = 1e-3, Kt = 0.05, J = 1e-4;
 * const auto motor = [](const ColVec<2>& x, const ColVec<1>& u) {
 *     return ColVec{(u[0] - (R * x[0]) - (Kt * x[1])) / L, (Kt * x[0]) / J};
 * };
 * const auto read = [](const ColVec<2>& x) { return x; }; // the current and the speed, measured
 * constexpr double kTs = 1e-4; // [s] the current loop's period, the base tick
 * PIController<double> speed_pi{design::pid(design::Parallel{.Kp = 0.2, .Ki = 4.0}, 10 * kTs)};
 * PIController<double> current_pi{design::pid(design::Parallel{.Kp = 1.0, .Ki = 1000.0}, kTs)};
 * const auto speed = [&](double t, const ColVec<2>& y) { return speed_pi.step(100.0, y[1]); }; // → i* [A]
 * // → V
 * const auto current = [&](double t, const ColVec<1>& i_ref, const ColVec<2>& y) {
 *     return current_pi.step(i_ref[0], y[0]);
 * };
 *
 * // The speed loop every 10 base ticks, the current loop every tick
 * const auto run = sim::simulate_two_rate(
 *     motor, read, speed, 10, current, 1, sim::FixedStepSolver(sim::RK4<2>{}, kTs / 10.0),
 *     kTs, ColVec{0.0, 0.0}, {0.0, 0.5});
 *
 * // run.y holds the current and the speed; run.r, the current the speed loop asked for, held between its ticks
 * @endcode
 *
 * @par The model
 * - `Ts_base` is the period of the fastest law, the base tick.
 * - Each law fires every `divisor` base ticks, an integer of 1 or more.
 * - The plant is continuous: the solver advances it between base ticks with the input held, the
 *   command of the law that drives it.
 * - Every crossing between rates is a sample and hold: from a slower law to a faster one, and from
 *   the laws to the plant.
 * - The options are `simulate_sampled`'s, after the time span: `design::InputDelay` on the plant's
 *   input, `design::TickJitter` on the base ticks, `design::LogStride`, and `design::OperatingPoint`.
 *
 * @par Each base tick
 * At base tick k, at the time @f$ t = t_0 + k\,T_{s,base} @f$, in this order:
 * - the plant's output is sampled, y = output(x);
 * - the laws that fire on this tick run, the slowest first: in a cascade, the outer law updates
 *   the held reference, then the inner law updates the held input;
 * - the plant is integrated over the base period with the input held.
 *
 * With every divisor 1, a run is a single-rate one, the same as `simulate_sampled`'s with the same
 * law.
 *
 * @see "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 3rd ed.),
 *      multirate sampling chapter
 */

#include <cstddef>
#include <utility>
#include <vector>

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::sim {

/**
 * @brief Returns whether a law that fires every @p divisor base ticks fires on base tick @p tick.
 *
 * Tick 0 fires for every divisor of 1 or more, so the held signals start on the first sample. A
 * divisor of 0 never fires.
 */
[[nodiscard]] constexpr bool fires_at(std::size_t tick, std::size_t divisor) noexcept {
    return divisor != 0 && (tick % divisor) == 0;
}

/**
 * @brief Holds a two-rate run: a SimulationResult, its ticks the base ticks, and the outer law's reference at each sample.
 *
 * The reference `r` is the one the outer law gave at its last tick, held between its ticks.
 */
template<size_t NX, size_t NU, size_t NY, size_t NR, typename T = double>
struct [[nodiscard]] TwoRateSimulationResult : SimulationResult<NX, NU, NY, T> {
    std::vector<ColVec<NR, T>> r{};                ///< The reference the outer law gives the inner one, held between its ticks
    std::size_t                base_tick_count{0}; ///< The base ticks run
};

/**
 * @brief Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it.
 *
 * At each base tick k, `u = control_step(k, t, y)` runs once, and u is held while @p fine_solver
 * integrates the plant over the next @p Ts_base. The control step schedules its laws itself, with
 * `fires_at(k, divisor)` or any logic of its own.
 *
 * @tparam Plant        (ColVec\<NX\> x, ColVec\<NU\> u) (a Dynamics) or (T t, ColVec\<NX\> x, ColVec\<NU\> u) → ColVec\<NX\>  (dx/dt)
 * @tparam Output       (ColVec\<NX\> x) → ColVec\<NY\>
 * @tparam ControlStep  (std::size_t k, T t, ColVec\<NY\> y), and a Recorder& after them if it records, → ColVec\<NU\> or, for one input, a number
 * @tparam Solver       FixedStepSolver (plant sub-step)
 *
 * @param plant        Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u)
 * @param output       Measurement map y = g(x)
 * @param control_step The laws that fire at base tick k
 * @param fine_solver  Fixed-step continuous solver
 * @param Ts_base      Base (fastest) discrete period [s]
 * @param x0           Initial plant state
 * @param t_span       Integration interval {t0, tf}
 * @param opts         simulate_sampled's options: design::InputDelay, design::TickJitter, design::LogStride, and design::OperatingPoint
 *
 * @see simulate_sampled, the same run when control_step runs every law on every tick
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename ControlStep, typename Solver, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NU = detail::tick_rows<T, ControlStep, std::size_t, T, ColVec<NY, T>>, typename... Opts>
SimulationResult<NX, NU, NY, T> simulate_multirate(
    Plant&&                 plant,
    Output&&                output,
    ControlStep&&           control_step,
    const Solver&           fine_solver,
    T                       Ts_base,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts
) {
    SimulationResult<NX, NU, NY, T> sim{};
    Recorder                        recorder;
    const auto                      tick = [&](const std::size_t& k, const T& t, const ColVec<NY, T>& y) {
        recorder.at(static_cast<double>(t));
        return detail::to_command<NU, T>(detail::call_tick<T>(control_step, recorder, k, t, y));
    };
    detail::run_sampled(sim, plant, output, tick, fine_solver, Ts_base, x0, t_span, [] {}, opts...);
    sim.signals = recorder.take();
    return sim;
}

namespace detail {

/** @brief simulate_two_rate with its sizes known, for an output map g(x) or g(x, u). */
template<size_t NU, size_t NY, size_t NR, size_t NX, typename T, typename Plant, typename Output, typename Outer, typename Inner, typename Solver, typename... Opts>
TwoRateSimulationResult<NX, NU, NY, NR, T> run_two_rate(
    Plant&                  plant,
    Output&                 output,
    Outer&                  outer,
    std::size_t             outer_div,
    Inner&                  inner,
    std::size_t             inner_div,
    const Solver&           fine_solver,
    T                       Ts_base,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts
) {
    TwoRateSimulationResult<NX, NU, NY, NR, T> sim{};
    if (outer_div == 0 || inner_div == 0) {
        sim.success = false;
        return sim;
    }
    Recorder      recorder;
    ColVec<NR, T> r{};
    ColVec<NU, T> u{};
    // Slow → fast: outer reference first, then inner plant command.
    const auto tick = [&](std::size_t k, const T& t, const ColVec<NY, T>& y) {
        recorder.at(static_cast<double>(t));
        if (fires_at(k, outer_div)) {
            r = to_command<NR, T>(call_tick<T>(outer, recorder, t, y));
        }
        if (fires_at(k, inner_div)) {
            u = to_command<NU, T>(call_tick<T>(inner, recorder, t, std::as_const(r), y));
        }
        return u;
    };
    sim.base_tick_count = run_sampled<NX, NU, NY, T>(sim, plant, output, tick, fine_solver, Ts_base, x0, t_span, [&] { sim.r.push_back(r); }, opts...);
    sim.signals = recorder.take();
    return sim;
}

} // namespace detail

/**
 * @brief Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference.
 *
 * The outer law fires every @p outer_div base ticks and gives the reference r, held for the inner
 * law. The inner law fires every @p inner_div base ticks and gives the plant's input u, held. Both
 * read the plant's sample at the start of the base tick, as two tasks that share one ADC sample on
 * the target.
 *
 * In a typical cascade @p inner_div is 1 (an interrupt) and @p outer_div is much larger (a task).
 * The outer law sees the plant only on its own grid: what happens between its ticks reaches it a
 * tick late.
 *
 * @tparam Outer  (T t, ColVec\<NY\> y) → ColVec\<NR\> or, for one reference, a number
 * @tparam Inner  (T t, ColVec\<NR\> r, ColVec\<NY\> y) → ColVec\<NU\> or, for one input, a number; either law may take a Recorder& last
 *
 * @param plant        Continuous plant dx/dt = f(x, u) (a Dynamics) or f(t, x, u)
 * @param output       Measurement map y = g(x)
 * @param outer        Outer reference law (fires every outer_div base ticks)
 * @param outer_div    Outer period as multiple of Ts_base
 * @param inner        Inner plant-input law (fires every inner_div base ticks)
 * @param inner_div    Inner period as multiple of Ts_base
 * @param fine_solver  Fixed-step continuous solver
 * @param Ts_base      Base (fastest) discrete period [s]
 * @param x0           Initial plant state
 * @param t_span       Integration interval {t0, tf}
 * @param opts         simulate_sampled's options: design::InputDelay (on u), design::TickJitter (on the base ticks),
 *                     design::LogStride, and design::OperatingPoint (the u held before the first command)
 */
template<
    size_t NX, typename T, typename Plant, typename Output, typename Outer, typename Inner, typename Solver, size_t NY = detail::result_rows<Output, ColVec<NX, T>>(),
    size_t NR = detail::tick_rows<T, Outer, T, ColVec<NY, T>>, size_t NU = detail::tick_rows<T, Inner, T, ColVec<NR, T>, ColVec<NY, T>>, typename... Opts>
TwoRateSimulationResult<NX, NU, NY, NR, T> simulate_two_rate(
    Plant&&                 plant,
    Output&&                output,
    Outer&&                 outer,
    std::size_t             outer_div,
    Inner&&                 inner,
    std::size_t             inner_div,
    const Solver&           fine_solver,
    T                       Ts_base,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span,
    const Opts&... opts
) {
    return detail::run_two_rate<NU, NY, NR>(plant, output, outer, outer_div, inner, inner_div, fine_solver, Ts_base, x0, t_span, opts...);
}

/**
 * @brief Simulates a cascade of two laws at two rates on a continuous LTI plant.
 *
 * The plant is ẋ = A x + B u. The laws read y = C x + D u with the input held from the previous
 * base tick (zero before the first), as `simulate_lti_siso` does, and each recorded sample uses
 * the input held over its period, so every recorded pair of y and u satisfies y = C x + D u.
 * The other arguments and the options are simulate_two_rate's.
 */
template<
    StateSpaceModel Sys, typename Outer, typename Inner, typename Solver,
    size_t          NR = detail::tick_rows<typename Sys::scalar, Outer, typename Sys::scalar, ColVec<Sys::outputs, typename Sys::scalar>>, typename... Opts>
TwoRateSimulationResult<Sys::states, Sys::inputs, Sys::outputs, NR, typename Sys::scalar> simulate_two_rate_lti(
    const Sys&                                                    sys,
    Outer&&                                                       outer,
    std::size_t                                                   outer_div,
    Inner&&                                                       inner,
    std::size_t                                                   inner_div,
    const Solver&                                                 fine_solver,
    typename Sys::scalar                                          Ts_base,
    const ColVec<Sys::states, typename Sys::scalar>&              x0,
    const damp::pair<typename Sys::scalar, typename Sys::scalar>& t_span,
    const Opts&... opts
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    const auto plant = [&](T /*t*/, const ColVec<NX, T>& x, const ColVec<NU, T>& u) -> ColVec<NX, T> {
        return sys.A * x + sys.B * u;
    };
    const auto output = [&](const ColVec<NX, T>& x, const ColVec<NU, T>& u) -> ColVec<NY, T> { return sys.C * x + sys.D * u; };
    return detail::run_two_rate<NU, NY, NR>(plant, output, outer, outer_div, inner, inner_div, fine_solver, Ts_base, x0, t_span, opts...);
}

} // namespace damp::sim

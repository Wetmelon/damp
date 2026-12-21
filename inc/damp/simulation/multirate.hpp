// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file multirate.hpp
 * @brief Multi-rate closed-loop simulation harness
 *
 * Host-only (`std::vector` result storage) — not embeddable.
 *
 * Real deployments are multi-rate: an ISR-level inner loop at kilohertz and
 * RTOS outer loops at hertz. A faithful SIL must reproduce the rate hierarchy
 * and its inter-rate effects — sample-and-hold across rate boundaries and the
 * one-sample transport delay an outer task sees on plant state. That is where
 * most "works in sim, oscillates on hardware" gaps come from.
 *
 * Model
 * -----
 * - @c Ts_base is the fastest discrete tick (base rate).
 * - Each discrete law fires every @c divisor base ticks (integer ≥ 1).
 * - The plant is continuous: a fine-step ODE solver advances it between base
 *   ticks with the held plant input (ZOH from the fastest law that drives @c u).
 * - All rate crossings are sample-and-hold: slower→faster and control→plant.
 * - The options are simulate_sampled's, after the time span: design::InputDelay on the plant's input,
 *   design::TickJitter on the base ticks and design::LogStride.
 *
 * Order at base tick @c k (time @c t = t0 + k·Ts_base):
 * 1. Sample plant output @c y = output(x).
 * 2. Run discrete laws that fire this tick (slow → fast for a cascade: outer
 *    updates the held reference, then inner updates the held plant input).
 * 3. Integrate the plant with held @c u over @c [t, t + Ts_base].
 *
 * Single-rate is the special case @c divisor = 1 for every law (and matches
 * simulate_sampled when the control law is the same).
 *
 * @code
 * // Two-rate cascade: outer every 10 base ticks, inner every tick
 * auto outer = [&](double, const ColVec<1>& y) {
 *     return ColVec<1>{outer_pi.step(r, y[0])};  // → i*
 * };
 * auto inner = [&](double, const ColVec<1>& r_i, const ColVec<1>& y) {
 *     return ColVec<1>{inner_pi.step(r_i[0], y[0])};  // → u
 * };
 * RK4<2> rk4;
 * FixedStepSolver plant_solver(rk4, 1e-5);
 * auto tr = simulate_two_rate(
 *     plant, output, outer, 10, inner, 1, plant_solver, 1e-4, x0, {0.0, 1.0});
 * @endcode
 *
 * @see simulate_sampled for the single-rate digital-control pattern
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
 * @brief True when base tick @p tick is a firing instant for @p divisor
 *
 * Divisor 0 never fires (invalid schedule). Tick 0 fires for every positive
 * divisor so held signals are initialized on the first sample.
 */
[[nodiscard]] constexpr bool fires_at(std::size_t tick, std::size_t divisor) noexcept {
    return divisor != 0 && (tick % divisor) == 0;
}

/**
 * @brief Result of a two-rate cascade simulation
 *
 * A SimulationResult, its ticks the base ticks, with the held outer reference @c r at each
 * logged sample (ZOH of the outer law between its firing instants).
 */
template<size_t NX, size_t NU, size_t NY, size_t NR, typename T = double>
struct [[nodiscard]] TwoRateSimulationResult : SimulationResult<NX, NU, NY, T> {
    std::vector<ColVec<NR, T>> r{};                ///< Held outer → inner reference
    std::size_t                base_tick_count{0}; ///< Base ticks executed
};

/**
 * @brief Multi-rate closed-loop simulation: one control step per base tick, which schedules its own laws
 *
 * At each base tick @c k the callable
 * @c u = control_step(k, t, y) runs once; @c u is held while @p fine_solver
 * integrates the continuous plant over the next @p Ts_base. Implement multi-rate
 * scheduling inside @p control_step with @ref fires_at (or free-form logic).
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
 * @brief Two-rate cascade: outer reference law + inner plant-input law
 *
 * Outer fires every @p outer_div base ticks and produces a held reference
 * @c r for the inner law. Inner fires every @p inner_div base ticks and
 * produces the held plant input @c u. Both laws see the plant sample at the
 * start of the base tick (same ADC/snapshot semantics as a shared sample
 * instant on hardware).
 *
 * Typical cascade: @p inner_div = 1 (ISR), @p outer_div ≫ 1 (RTOS task).
 * The outer task only observes plant state on its own firing grid — the
 * inter-sample evolution is invisible to it (transport delay / hold).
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
 * @brief Two-rate cascade on a continuous LTI plant (A, B, C, D)
 *
 * Plant RHS is @c Ax + Bu. The laws sample y = Cx + D·u with the input held from the
 * previous base tick (zero before the first), as simulate_lti_siso; recorded samples use
 * the input held over their period, so every logged (y, u) pair satisfies y = Cx + Du.
 * The other arguments and the options are simulate_two_rate's.
 */
template<
    size_t NX, size_t NU, size_t NY, size_t NW, size_t NV, typename T, typename Outer, typename Inner, typename Solver,
    size_t NR = detail::tick_rows<T, Outer, T, ColVec<NY, T>>, typename... Opts>
[[nodiscard]] TwoRateSimulationResult<NX, NU, NY, NR, T> simulate_two_rate_lti(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    Outer&&                                  outer,
    std::size_t                              outer_div,
    Inner&&                                  inner,
    std::size_t                              inner_div,
    const Solver&                            fine_solver,
    T                                        Ts_base,
    const ColVec<NX, T>&                     x0,
    const damp::pair<T, T>&                  t_span,
    const Opts&... opts
) {
    const auto plant = [&](T /*t*/, const ColVec<NX, T>& x, const ColVec<NU, T>& u) -> ColVec<NX, T> {
        return sys.A * x + sys.B * u;
    };
    const auto output = [&](const ColVec<NX, T>& x, const ColVec<NU, T>& u) -> ColVec<NY, T> { return sys.C * x + sys.D * u; };
    return detail::run_two_rate<NU, NY, NR>(plant, output, outer, outer_div, inner, inner_div, fine_solver, Ts_base, x0, t_span, opts...);
}

} // namespace damp::sim

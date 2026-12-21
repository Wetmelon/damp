// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file recorder.hpp
 * @brief Records named signals from a tick while a sampled simulation runs, and names a run's signals.
 *
 * What to do with a run once it has run: look inside the law while it ticks, keep the run in a
 * file, run it again over a table of plants, or reconstruct the state from a log of the target.
 * All of it is host only, `#include <damp/workbench.hpp>`. Which call for which job:
 * - a signal inside the tick, an error or an estimate its command does not show: give the tick a
 *   `sim::Recorder&` as its last parameter and write `record("name", value)`; the run keeps it in
 *   `signals`;
 * - a run to a file: `sim::write_csv(path, run, names)` for a spreadsheet or pandas, and
 *   `sim::write_npy(path, run)` for a long, dense run, read back with `numpy.load`;
 *   `sim::write_npy_f64` writes an array of your own;
 * - one SIL over many plants, a Monte Carlo or the corners of a tolerance table: `sim::corners` or
 *   `sim::samples` give the plants, `sim::sweep` runs them, and `Sweep::worst` names the case with
 *   the largest of a measure;
 * - a log from the target: `sim::smooth` runs the filter the firmware runs over its inputs and
 *   readings, then back (a Rauch–Tung–Striebel smoother), for the state at each step from every
 *   reading.
 *
 * @par Example
 * @code
 * // A tank's level under a PI every 0.1 s, its error recorded from inside the tick
 * constexpr double kTs = 0.1; // [s]
 * constexpr auto kPi =
 *     design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.2}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}});
 *
 * PIController<double> pi{kPi};
 * // inflow less outflow
 * const auto tank = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{u[0] - (0.1 * x[0])}; };
 * const auto level = [](const ColVec<1>& x) { return x; };
 * const auto tick = [&](double t, const ColVec<1>& y, sim::Recorder& record) {
 *     const double r = t < 30.0 ? 2.0 : 3.0; // [m] a step at 30 s
 *     record("error [m]", r - y[0]);
 *     return pi.step(r, y[0]);
 * };
 * const auto run = sim::simulate_sampled(
 *     tank, level, tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 10.0), kTs, ColVec{0.0}, {0.0, 60.0});
 *
 * // One file: the time, the level, the inflow, each tick's reading and command, and the error
 * const bool written = sim::write_csv("tank.csv", run, {.y = {"level [m]"}, .u = {"inflow [m/s]"}});
 * @endcode
 */

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

#include "damp/backend.hpp"

namespace damp::sim {

/** @brief Holds a signal recorded from inside a tick: a value each time the tick wrote it. */
struct Signal {
    std::string         name{};  ///< Its name
    std::vector<double> t{};     ///< [s] The time of each tick that wrote it
    std::vector<double> value{}; ///< What each of them wrote
};

/**
 * @brief Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it.
 *
 * A tick with a `Recorder&` as its last parameter writes the signals its return value does not
 * show, once per tick each, and the result keeps them (`SimulationResult::signals`), where
 * `write_csv`, `write_npy`, and `plot::plot_simulation` read them. It records in double, whatever
 * the precision of the run or the law.
 *
 * @code
 * // law: a heater's Law<kRes, float> designed with an InputDisturbance; r: the reference [°C]
 * const auto tick = [&](double t, const ColVec<1, float>& y, sim::Recorder& record) {
 *     const float p = law.step(r, y);
 *     record("disturbance estimate [W]", law.disturbance_estimate()(0));
 *     return p;
 * };
 * @endcode
 */
class Recorder {
public:
    /** @brief Writes @p value, of any arithmetic type, on the signal @p name at this tick. */
    template<typename V>
    void operator()(std::string_view name, const V& value) {
        for (Signal& s : signals_) {
            if (s.name == name) {
                write(s, static_cast<double>(value));
                return;
            }
        }
        signals_.push_back(Signal{.name = std::string{name}});
        write(signals_.back(), static_cast<double>(value));
    }

    /** @brief Moves to the tick at time @p t; the simulation calls it, not the tick. */
    void at(double t) { now_ = t; }

    /** @brief Returns the signals recorded, in the order they were first written, and keeps none. */
    [[nodiscard]] std::vector<Signal> take() { return damp::move(signals_); }

private:
    void write(Signal& s, double value) const {
        s.t.push_back(now_);
        s.value.push_back(value);
    }

    std::vector<Signal> signals_{}; ///< The signals written so far
    double              now_{0.0};  ///< [s] The time of the tick that writes now
};

/**
 * @brief Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend.
 *
 * A name left out is the signal's letter and index: x0, y1, u0.
 */
struct SignalNames {
    std::vector<std::string> x{}; ///< The states' names
    std::vector<std::string> y{}; ///< The outputs' names
    std::vector<std::string> u{}; ///< The inputs' names
};

namespace detail {

/** @brief Entry @p i of @p names, or @p letter and the index when it has none. */
[[nodiscard]] inline std::string signal_name(const std::vector<std::string>& names, const char* letter, std::size_t i) {
    return (i < names.size()) ? names[i] : letter + std::to_string(i);
}

} // namespace detail

} // namespace damp::sim

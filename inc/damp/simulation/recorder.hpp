// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file recorder.hpp
 * @brief Named signals a tick records while a sampled simulation runs, and the names of a run's signals
 *
 * Host-only: the storage is @c std::vector.
 */

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

#include "damp/backend.hpp"

namespace damp::sim {

/** @brief A signal recorded from inside a tick: a value each time the tick wrote it. */
struct Signal {
    std::string         name{};  ///< Its name
    std::vector<double> t{};     ///< [s] The time of each tick that wrote it
    std::vector<double> value{}; ///< What each of them wrote
};

/**
 * @brief Records a tick's internal signals by name: a sampled simulation hands it to a tick that takes one
 *
 * A tick with a `Recorder&` as its last parameter writes the signals its return value does not
 * show, once per tick each, and the result keeps them (SimulationResult::signals), where
 * @c write_csv, @c write_npy, and @c plot::plot_simulation read them. It records in double, whatever
 * the precision of the run or the law.
 *
 * @code
 * const auto tick = [&](double t, const ColVec<1, float>& y, Recorder& record) {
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

    /** @brief Moves to the tick at time @p t: the simulation's call, not the tick's. */
    void at(double t) { now_ = t; }

    /** @brief The signals recorded, in the order they were first written, leaving none. */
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

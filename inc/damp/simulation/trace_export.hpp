// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trace_export.hpp
 * @brief Writes a simulation's whole trace to a CSV or a .npy file in one call.
 *
 * One row per recorded sample, one column per signal, in the order
 * - the time,
 * - a hybrid run's mode,
 * - the states, outputs, and inputs,
 * - a two-rate run's held reference, and
 * - from a sampled simulation, what its ticks held at that sample: the readings, the commands, and
 *   the signals recorded (Recorder).
 *
 * A tick's value is held from its tick to the next, as the input is: the sample at a tick's instant
 * ends the period before it.
 */

#include <charconv>
#include <cstddef>
#include <fstream>
#include <ios>
#include <string>
#include <string_view>
#include <vector>

#include "damp/backend.hpp"
#include "damp/simulation/npy_export.hpp"
#include "damp/simulation/recorder.hpp"

namespace damp::sim {

namespace detail {

/** @brief One column of a trace. */
template<typename T>
struct Column {
    std::string    name{};  ///< The column's header
    std::vector<T> value{}; ///< Its value at each row
};

/**
 * @brief @p value, written at the times @p at, held at each of @p t: the last written before it, and
 *        the first before any was
 */
template<typename T, typename S>
[[nodiscard]] std::vector<T> held_on(const std::vector<T>& t, const std::vector<S>& at, const std::vector<S>& value) {
    std::vector<T> out;
    out.reserve(t.size());
    std::size_t k = 0;
    for (const T& ti : t) {
        while (k + 1 < at.size() && at[k + 1] < static_cast<S>(ti)) {
            ++k;
        }
        out.push_back(at.empty() ? T{0} : static_cast<T>(value[k]));
    }
    return out;
}

/** @brief Entry @p i of each vector of a trace. */
template<typename T, typename V>
[[nodiscard]] std::vector<T> channel(const std::vector<V>& trace, std::size_t i) {
    std::vector<T> out;
    out.reserve(trace.size());
    for (const V& v : trace) {
        out.push_back(static_cast<T>(v[i]));
    }
    return out;
}

/** @brief A run's columns (trace_export.hpp's order), each as long as its time vector. */
template<typename Run>
[[nodiscard]] auto trace_columns(const Run& run, const SignalNames& names) {
    using T = decltype(run.t)::value_type;
    std::vector<Column<T>> out;
    const auto             add = [&out](const std::vector<std::string>& given, const char* letter, const auto& trace) {
        using V = damp::remove_cvref_t<decltype(trace)>::value_type;
        for (std::size_t i = 0; i < V::rows(); ++i) {
            out.push_back({signal_name(given, letter, i), channel<T>(trace, i)});
        }
    };
    out.push_back({"t", run.t});
    if constexpr (requires { run.mode; }) {
        std::vector<T> mode;
        for (const auto m : run.mode) {
            mode.push_back(static_cast<T>(m));
        }
        out.push_back({"mode", mode});
    }
    add(names.x, "x", run.x);
    if constexpr (requires { run.y; }) {
        add(names.y, "y", run.y);
    }
    if constexpr (requires { run.u; }) {
        add(names.u, "u", run.u);
    }
    if constexpr (requires { run.r; }) {
        add({}, "r", run.r);
    }
    if constexpr (requires { run.t_tick; }) {
        const auto add_ticks = [&](const std::vector<std::string>& given, const char* letter, const char* what, const auto& trace) {
            using V = damp::remove_cvref_t<decltype(trace)>::value_type;
            for (std::size_t i = 0; i < V::rows(); ++i) {
                out.push_back({signal_name(given, letter, i) + what, held_on(run.t, run.t_tick, channel<T>(trace, i))});
            }
        };
        if (!run.t_tick.empty()) {
            add_ticks(names.y, "y", " (reading)", run.reading);
            add_ticks(names.u, "u", " (command)", run.command);
        }
        for (const auto& s : run.signals) {
            out.push_back({s.name, held_on(run.t, s.t, s.value)});
        }
    }
    return out;
}

/** @brief A CSV field: quoted, its quotes doubled, when it holds a comma, a quote, or a line break (RFC 4180). */
[[nodiscard]] inline std::string csv_field(const std::string& text) {
    if (text.find_first_of(",\"\r\n") == std::string::npos) {
        return text;
    }
    std::string out = "\"";
    for (const char c : text) {
        out += (c == '"') ? std::string{"\"\""} : std::string{c};
    }
    return out + "\"";
}

} // namespace detail

/**
 * @brief Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample.
 *
 * The columns are in the order above: the time, a hybrid run's mode, the states, outputs, and
 * inputs, a two-rate run's reference, and a sampled run's readings, commands, and recorded signals. Each number is the shortest text that reads back as the same
 * value, with a decimal point in every locale, and the text is UTF-8. The folder must exist.
 *
 * @code
 * // run: what simulate_sampled returned, for a heater's temperature under its power
 * const bool written = sim::write_csv("plots/control/heater_lqg.csv", run, {.y = {"T [°C]"}, .u = {"P [W]"}});
 * @endcode
 *
 * @param path  Output path
 * @param run   A SimulationResult, a TwoRateSimulationResult, a HybridSimulationResult, or a SmoothingResult
 * @param names The states', outputs', and inputs' names (default x0, y0, u0, …)
 * @return true when the file was written whole
 */
template<typename Run>
[[nodiscard]] bool write_csv(std::string_view path, const Run& run, const SignalNames& names = {}) {
    const auto  columns = detail::trace_columns(run, names);
    std::string text;
    for (std::size_t c = 0; c < columns.size(); ++c) {
        text += ((c == 0) ? "" : ",") + detail::csv_field(columns[c].name);
    }
    text += '\n';
    for (std::size_t i = 0; i < run.t.size(); ++i) {
        for (std::size_t c = 0; c < columns.size(); ++c) {
            char       digits[64];
            const auto end = std::to_chars(digits, digits + sizeof(digits), columns[c].value[i]).ptr;
            if (c != 0) {
                text += ',';
            }
            text.append(digits, end);
        }
        text += '\n';
    }
    std::ofstream out{std::string(path), std::ios::binary};
    out.write(text.data(), static_cast<std::streamsize>(text.size()));
    out.close();
    return static_cast<bool>(out);
}

/**
 * @brief Writes a run as one float64 array of a row per sample and a column per signal, write_csv's columns without their names.
 *
 * @param path Output path
 * @param run  A SimulationResult, a TwoRateSimulationResult, a HybridSimulationResult, or a SmoothingResult
 * @return true when the file was written whole (write_npy_f64)
 */
template<typename Run>
[[nodiscard]] bool write_npy(std::string_view path, const Run& run) {
    const auto          columns = detail::trace_columns(run, {});
    std::vector<double> data;
    data.reserve(run.t.size() * columns.size());
    for (std::size_t i = 0; i < run.t.size(); ++i) {
        for (const auto& c : columns) {
            data.push_back(static_cast<double>(c.value[i]));
        }
    }
    return write_npy_f64(path, {run.t.size(), columns.size()}, data);
}

} // namespace damp::sim

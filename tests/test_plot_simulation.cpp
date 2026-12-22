// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_plot_simulation.cpp
 * @brief plot::plot_simulation's event lines, time window, time unit, and rows, read from the figure's JSON
 */

#include <string>
#include <vector>

#include "damp/simulation/plot_plotly.hpp"
#include "damp/simulation/recorder.hpp"
#include "damp/simulation/simulate.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

/// A loop's own log: y = t² at 0, 1, … 10 s, with a setpoint recorded at each
sim::SimulationResult<1, 1, 1> logged() {
    sim::SimulationResult<1, 1, 1> run;
    sim::Recorder                  record;
    for (int k = 0; k <= 10; ++k) {
        const double t = k;
        run.t.push_back(t);
        run.y.push_back(ColVec{t * t});
        record.at(t);
        record("setpoint", 25.0);
    }
    run.signals = record.take();
    return run;
}

using Values = std::vector<double>;

} // namespace

TEST_SUITE("plot_simulation") {
    TEST_CASE("Left out, the options draw the whole run in seconds, with no events") {
        const auto fig = plot::plot_simulation(logged()).json();
        CHECK(fig["data"][0]["x"].size() == 11);
        CHECK(fig["layout"]["xaxis2"]["title"]["text"] == "Time (s)");
        CHECK_FALSE(fig["layout"]["xaxis"].contains("range"));
        CHECK(fig["layout"]["shapes"].empty());
        CHECK(fig["layout"]["annotations"].empty());
    }

    TEST_CASE("A row the run holds nothing for is left out, and a lone recorded signal titles its row") {
        const auto fig = plot::plot_simulation(logged(), "log", {.names = {.y = {"level [m]"}}}).json();
        CHECK(fig["data"].size() == 2); // y and the setpoint, no states and no inputs
        CHECK(fig["layout"]["yaxis"]["title"]["text"] == "level [m]");
        CHECK(fig["layout"]["yaxis2"]["title"]["text"] == "setpoint");
        CHECK_FALSE(fig["layout"].contains("yaxis3"));

        // A recorded signal placed with the inputs makes their row, without an input kept
        const auto inputs = plot::plot_simulation(logged(), "log", {.on_inputs = {"setpoint"}}).json();
        CHECK(inputs["layout"]["yaxis2"]["title"]["text"] == "Inputs");
        CHECK_FALSE(inputs["layout"].contains("yaxis3"));
    }

    TEST_CASE("An event is one line from the bottom row to the top, its label above it") {
        const auto  fig = plot::plot_simulation(logged(), "log", {.events = {{.t = 2.5, .label = "load step"}, {.t = damp::test::runtime_nan<double>(), .label = "never"}}}).json();
        const auto& layout = fig["layout"];
        REQUIRE(layout["shapes"].size() == 1); // the one that is not finite is not drawn
        CHECK(layout["shapes"][0]["x0"] == 2.5);
        CHECK(layout["shapes"][0]["x1"] == 2.5);
        CHECK(layout["shapes"][0]["yref"] == "paper");
        CHECK(layout["shapes"][0]["y0"] == 0);
        CHECK(layout["shapes"][0]["y1"] == 1);
        REQUIRE(layout["annotations"].size() == 1);
        CHECK(layout["annotations"][0]["text"] == "load step");
        CHECK(layout["annotations"][0]["x"] == 2.5);
    }

    TEST_CASE("Milliseconds scale the lines, the events, and the window, all given in seconds") {
        const auto fig = plot::plot_simulation(logged(), "log", {.events = {{.t = 5.0, .label = "e"}}, .window = plot::TimeWindow{.start = 4.0, .end = 6.0}, .time_unit = plot::TimeUnit::Milliseconds}).json();
        CHECK(fig["layout"]["xaxis2"]["title"]["text"] == "Time (ms)");
        CHECK(fig["layout"]["xaxis"]["range"].get<Values>() == Values{4000.0, 6000.0});
        CHECK(fig["layout"]["shapes"][0]["x0"] == 5000.0);
        CHECK(fig["data"][0]["x"].get<Values>() == Values{4000.0, 5000.0, 6000.0});
    }

    TEST_CASE("A window draws its samples and one on each side, and the events inside it") {
        const auto fig = plot::plot_simulation(logged(), "log", {.events = {{.t = 1.0, .label = "before"}, {.t = 5.0, .label = "inside"}}, .window = plot::TimeWindow{.start = 3.5, .end = 6.5}}).json();
        for (const auto& trace : fig["data"]) { // the recorded signal too
            CHECK(trace["x"].get<Values>() == Values{3.0, 4.0, 5.0, 6.0, 7.0});
        }
        CHECK(fig["data"][0]["y"].get<Values>() == Values{9.0, 16.0, 25.0, 36.0, 49.0});
        CHECK(fig["layout"]["xaxis"]["range"].get<Values>() == Values{3.5, 6.5});
        CHECK(fig["layout"]["xaxis2"]["range"].get<Values>() == Values{3.5, 6.5});
        REQUIRE(fig["layout"]["annotations"].size() == 1);
        CHECK(fig["layout"]["annotations"][0]["text"] == "inside");

        // At the run's ends there is no sample past the edge, and a window off the run stays on its axis
        const auto start = plot::plot_simulation(logged(), "log", {.window = plot::TimeWindow{.start = -1.0, .end = 0.5}}).json();
        CHECK(start["data"][0]["x"].get<Values>() == Values{0.0, 1.0});
        const auto off = plot::plot_simulation(logged(), "log", {.window = plot::TimeWindow{.start = 20.0, .end = 30.0}}).json();
        CHECK(off["layout"]["xaxis"]["range"].get<Values>() == Values{20.0, 30.0});
    }

    TEST_CASE("A window that is not one is left out: the whole run") {
        const double nan = damp::test::runtime_nan<double>();
        for (const plot::TimeWindow window : {plot::TimeWindow{}, plot::TimeWindow{.start = 6.0, .end = 4.0}, plot::TimeWindow{.start = nan, .end = 4.0}, plot::TimeWindow{.start = 4.0, .end = nan}}) {
            const auto fig = plot::plot_simulation(logged(), "log", {.window = window}).json();
            CHECK(fig["data"][0]["x"].size() == 11);
            CHECK_FALSE(fig["layout"]["xaxis"].contains("range"));
        }
    }
}

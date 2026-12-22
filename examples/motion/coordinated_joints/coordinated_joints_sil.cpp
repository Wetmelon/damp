// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file coordinated_joints_sil.cpp
 * @brief Five-bar dispenser — host SIL: each motor's limits, the arrival, and the tool on its line, on every tick of the sketch's machine
 *
 * Host only. Flashable path: coordinated_joints_sketch.cpp + coordinated_joints_controller.hpp.
 */

#include <vector>

#include "coordinated_joints_controller.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_coordinated_joints;

namespace {

/** What a motor used of its limits, 1 at the limit. */
double share(const TrajectoryState<float>& m) {
    return damp::max(damp::abs(static_cast<double>(m.velocity)) / kMotor.max_velocity, damp::abs(static_cast<double>(m.acceleration)) / kMotor.max_acceleration);
}

} // namespace

int main() {
    bool       ok = true;
    const auto check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    Dispenser           machine{};
    std::vector<double> t{};
    std::vector<double> velocity[2]{};
    std::vector<double> acceleration[2]{};
    double              arrival[2]{};  // [s], when each motor last moved on the way to the line
    double              used[2]{};     // the most of its limits each motor used
    double              step_error{0}; // [rad], the most a position step differs from its velocity
    double              off_line{0};   // [m]
    size_t              drawing{0};    // ticks on the line
    size_t              at_limit{0};   // and those with a motor within 5 % of a limit
    auto                last = machine.approach.eval(0.0F);
    Vec2<double>        tool{};

    while (!machine.done() && t.size() < 5000) {
        const bool on_line = machine.approach.done();
        const auto motors = machine.step();
        const auto now = static_cast<double>(t.size() + 1) * kTs;
        for (size_t j = 0; j < 2; ++j) {
            const double moved = static_cast<double>(motors[j].position - last[j].position);
            used[j] = damp::max(used[j], share(motors[j]));
            step_error = damp::max(step_error, damp::abs(moved - (0.5 * kTs * static_cast<double>(motors[j].velocity + last[j].velocity))));
            arrival[j] = (!on_line && last[j].velocity != 0.0F) ? now : arrival[j];
            velocity[j].push_back(static_cast<double>(motors[j].velocity));
            acceleration[j].push_back(static_cast<double>(motors[j].acceleration));
        }
        if (on_line) {
            const auto   point = kBar.forward({static_cast<double>(motors[0].position), static_cast<double>(motors[1].position)});
            const double along = ((point.values[0] - kFrom[0]) * (kTo[0] - kFrom[0]) + (point.values[1] - kFrom[1]) * (kTo[1] - kFrom[1])) / kLine.length();
            const auto   on = kLine(along);
            off_line = damp::max(off_line, point ? damp::hypot(point.values[0] - on[0], point.values[1] - on[1]) : 1.0);
            tool = point.values;
            ++drawing;
            at_limit += (damp::max(share(motors[0]), share(motors[1])) > 0.95) ? 1U : 0U;
        }
        t.push_back(now);
        last = motors;
    }

    const double busy = static_cast<double>(at_limit) / static_cast<double>(drawing);
    fmt::print("To the line: {:.3f} s for the left motor alone and {:.3f} s for the right; together they arrive at {:.3f} s and {:.3f} s\n", kLeft.duration, kRight.duration, arrival[0], arrival[1]);
    fmt::print("The line: {:.0f} mm in {:.3f} s, the tool at most {:.1f} um off it, a motor at a limit on {:.0f} % of the ticks\n", 1e3 * kLine.length(), kDraw.duration, 1e6 * off_line, 100.0 * busy);
    fmt::print("The most of its limits: {:.4f} for the left motor and {:.4f} for the right\n", used[0], used[1]);

    check(machine.done(), "the machine finishes");
    check(used[0] <= 1.0 + 1e-4 && used[1] <= 1.0 + 1e-4, "each motor stays within its velocity and acceleration limits");
    check(damp::abs(kLeft.duration - kRight.duration) > 0.02, "alone, one motor would arrive 20 ms before the other");
    check(arrival[0] == arrival[1], "together, they arrive on the same tick");
    check(step_error < 1e-5, "each position moves by its velocity, with no jump between the moves");
    check(off_line < 20e-6, "the tool stays within 20 um of the line");
    check(damp::hypot(tool[0] - kTo[0], tool[1] - kTo[1]) < 5e-6, "the tool stops at the line's end");
    check(busy > 0.95, "a motor is at a limit nearly all along the line, as the least time needs");

    using namespace plotlypp;
    Figure     fig;
    const auto line = [&](const std::vector<double>& y, const char* name, size_t color, bool below) {
        fig.addTrace(Scatter().x(t).y(y).mode({Scatter::Mode::Lines}).name(name).legendgroup(name).showlegend(!below).xaxis(below ? "x2" : "x").yaxis(below ? "y2" : "y").line([&](auto& ln) { ln.color(plot::panel_color(color)); }));
    };
    for (size_t j = 0; j < 2; ++j) {
        const char* name = (j == 0) ? "left motor" : "right motor";
        line(velocity[j], name, j, false);
        line(acceleration[j], name, j, true);
    }
    fig.setLayout(Layout()
                      .title([](auto& text) { text.text("Five-bar: to the line together, then along it in the least time"); })
                      .xaxis(Layout::Xaxis().showticklabels(false).anchor("y"))
                      .yaxis(Layout::Yaxis().title([](auto& text) { text.text("velocity (rad/s)"); }).domain({0.53, 1.0}))
                      .xaxis(2, Layout::Xaxis().matches("x").title([](auto& text) { text.text("Time (s)"); }).anchor("y2"))
                      .yaxis(2, Layout::Yaxis().title([](auto& text) { text.text("acceleration (rad/s²)"); }).domain({0.0, 0.47})));
    plot::write_html(fig, "plots/motion/coordinated_joints.html");
    return ok ? 0 : 1;
}

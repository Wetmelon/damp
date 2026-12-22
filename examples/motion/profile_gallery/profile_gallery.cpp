// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file profile_gallery.cpp
 * @brief The motion profiles and the cams side by side: position, velocity, acceleration, and jerk, with their limits and their steps checked
 *
 * Three columns: moves from 0 to 1 m in time, the standard cam rises over the leader's travel, and
 * a cam table of a whole cycle, up, dwell, and back, run by a CamFollower. Host only: to deploy
 * one, start from input_shaper/ or coordinated_joints/.
 */

#include <string>
#include <vector>

#include "damp/control.hpp"
#include "damp/simulation/plot_plotly.hpp"
#include "damp/trajectory/trajectory.hpp"
#include "fmt/core.h"
#include "fmt/format.h"

using namespace damp;
using namespace damp::trajectory;

namespace {

constexpr size_t kSamples = 4000;

/** One motion: its position and first three derivatives over [from, to]. */
struct Curve {
    std::string         name{};
    double              h{0}; ///< the sample spacing
    std::vector<double> x{};
    std::vector<double> d[4]{};

    [[nodiscard]] double peak(size_t k) const {
        double most = 0.0;
        for (const double v : d[k]) {
            most = damp::max(most, damp::abs(v));
        }
        return most;
    }

    /** The most the k-th derivative changes from one sample to the next. */
    [[nodiscard]] double jump(size_t k) const {
        double most = 0.0;
        for (size_t i = 1; i < kSamples; ++i) {
            most = damp::max(most, damp::abs(d[k][i] - d[k][i - 1]));
        }
        return most;
    }

    /** Whether the k-th derivative steps: between two samples it changes by more than the next one explains. */
    [[nodiscard]] bool steps(size_t k) const { return jump(k) > (1.01 * peak(k + 1) * h) + (1e-9 * peak(k)); }
};

template<typename F>
Curve sample(const char* name, double from, double to, F&& f) {
    Curve c{.name = name, .h = (to - from) / static_cast<double>(kSamples - 1)};
    for (size_t i = 0; i < kSamples; ++i) {
        const double         x = from + (static_cast<double>(i) * c.h);
        const Jet<4, double> at = f(x);
        c.x.push_back(x);
        for (size_t k = 0; k < 4; ++k) {
            c.d[k].push_back(at[k]);
        }
    }
    return c;
}

/** A move, from a little before it to a little after. */
template<typename Profile>
Curve sample_move(const char* name, const Profile& move) {
    return sample(name, -0.1, 1.6, [&move](double t) {
        const auto s = move.eval(t);
        return Jet<4, double>{{s.position, s.velocity, s.acceleration, s.jerk}};
    });
}

// The moves: 1 m, in the least time the limits allow, or in the S-curve's time
constexpr design::StartBoundary     kFrom{0.0};
constexpr design::EndBoundary       kTo{1.0};
constexpr design::VelocityLimit     kSpeed{1.0};
constexpr design::AccelerationLimit kAccel{4.0};
constexpr auto                      kTrapezoid = design::trajectory(kFrom, kTo, kSpeed, kAccel);
constexpr auto                      kScurve = design::trajectory(kFrom, kTo, kSpeed, kAccel, design::JerkLimit{40.0});

// The smoothest curves in that time: at rest up to the acceleration (minimum jerk), and up to the jerk (minimum snap)
constexpr design::Duration kTime{kScurve.duration};
constexpr auto             kMinJerk = design::trajectory(design::StartBoundary{0.0, 0.0, 0.0}, design::EndBoundary{1.0, 0.0, 0.0}, kTime);
constexpr auto             kMinSnap = design::trajectory(design::StartBoundary{0.0, 0.0, 0.0, 0.0}, design::EndBoundary{1.0, 0.0, 0.0, 0.0}, kTime);
static_assert(kTrapezoid && kScurve && kMinJerk && kMinSnap);

/** The cam's cycle: up in 0.4 of a turn, a dwell of 0.1, back in 0.4, and a dwell of 0.1. */
constexpr Jet<4, double> cycle(double turn) {
    if (turn < 0.5) {
        const auto up = cycloidal_rise(turn / 0.4);
        return {{up[0], up[1] / 0.4, up[2] / 0.16, up[3] / 0.064}};
    }
    const auto back = cycloidal_rise((turn - 0.5) / 0.4);
    return {{1.0 - back[0], -back[1] / 0.4, -back[2] / 0.16, -back[3] / 0.064}};
}

// The same cycle as a table for the firmware: 41 waypoints, joined by a periodic spline
constexpr auto kLift = design::sample_rise_law<41>([](double u, double h) { return cycloidal_rise(u, h); }, {0.4, 0.1, 0.4, 0.1});
constexpr auto kCam = design::cam_profile(design::periodic_spline<5>(kLift.leader, kLift.follower));
static_assert(kCam);

bool all_ok = true;

void check(bool ok, const std::string& claim) {
    if (!ok) {
        fmt::print("FAIL: {}\n", claim);
        all_ok = false;
    }
}

/** What every motion does, and whether the acceleration and the jerk step. */
void check_steps(const Curve& c, bool acceleration, bool jerk) {
    check(!c.steps(0) && !c.steps(1), c.name + ": the position and the velocity are continuous");
    check(c.steps(2) == acceleration, c.name + (acceleration ? ": the acceleration steps" : ": the acceleration is continuous"));
    check((c.jump(3) > 0.05 * c.peak(3)) == jerk, c.name + (jerk ? ": the jerk steps" : ": the jerk is continuous"));
}

} // namespace

int main() {
    const std::vector<Curve> moves{
        sample_move("trapezoidal", kTrapezoid),
        sample_move("scurve", kScurve),
        sample_move("min_jerk", kMinJerk),
        sample_move("min_snap", kMinSnap),
    };
    const std::vector<Curve> rises{
        sample("cubic_rise", -0.1, 1.1, [](double u) { return cubic_rise(u); }),
        sample("quintic_rise", -0.1, 1.1, [](double u) { return quintic_rise(u); }),
        sample("septic_rise", -0.1, 1.1, [](double u) { return septic_rise(u); }),
        sample("cycloidal_rise", -0.1, 1.1, [](double u) { return cycloidal_rise(u); }),
        sample("modified_sine_rise", -0.1, 1.1, [](double u) { return modified_sine_rise(u); }),
        sample("modified_trapezoid_rise", -0.1, 1.1, [](double u) { return modified_trapezoid_rise(u); }),
    };

    // The follower's tick, its leader at one turn a second: two turns, so the cycle's seam shows
    const CamFollower        follower{kCam};
    const std::vector<Curve> cams{
        sample("CamFollower", 0.0, 2.0, [&follower](double turn) {
        const auto s = follower.follow(turn, 1.0);
        return Jet<4, double>{{s.position, s.velocity, s.acceleration, s.jerk}};
    }),
        sample("cycloidal_rise, up and back", 0.0, 2.0, [](double turn) { return cycle(damp::wrap(turn, 0.0, 1.0)); }),
    };

    fmt::print("{:<30} {:>9} {:>9} {:>9}\n", "peak", "velocity", "accel.", "jerk");
    for (const auto* column : {&moves, &rises, &cams}) {
        for (const Curve& c : *column) {
            fmt::print("{:<30} {:9.3f} {:9.3f} {:9.2f}\n", c.name, c.peak(1), c.peak(2), c.peak(3));
        }
    }

    // The moves: their limits, their ends, and what steps
    for (const Curve& c : moves) {
        check(c.d[0].front() == 0.0 && c.d[0].back() == 1.0, c.name + ": from 0 to 1 m");
        check(c.d[1].back() == 0.0 && c.d[2].back() == 0.0, c.name + ": at rest after the move");
    }
    for (const Curve& c : {moves[0], moves[1]}) {
        check(c.peak(1) <= 1.0 + 1e-12 && c.peak(2) <= 4.0 + 1e-12, c.name + ": within its velocity and acceleration limits");
        check(c.peak(1) > 0.999 && c.peak(2) > 3.99, c.name + ": at both of them, as the least time needs");
    }
    check(moves[1].peak(3) <= 40.0 + 1e-9, "scurve: within its jerk limit");
    check(kTrapezoid.duration < kScurve.duration, "the jerk limit costs time");
    check_steps(moves[0], true, false); // its jerk is an impulse, given as 0
    check_steps(moves[1], false, true);
    check_steps(moves[2], false, true);
    check_steps(moves[3], false, false);

    // The rises: the peak accelerations of cam.hpp's table, and what steps next to a dwell
    constexpr damp::array kPeaks{6.0, 5.77, 7.51, 6.28, 5.53, 4.89};
    for (size_t i = 0; i < rises.size(); ++i) {
        check(damp::abs(rises[i].peak(2) - kPeaks[i]) < 0.01, rises[i].name + fmt::format(": peaks at {} of acceleration", kPeaks[i]));
        check_steps(rises[i], i == 0, i != 2);
    }

    // The table follows the law it was sampled from, over the seam too
    check(!cams[0].steps(0) && !cams[0].steps(1) && !cams[0].steps(2), "CamFollower: continuous to the acceleration, from one cycle to the next");
    double off = 0.0;
    for (size_t i = 0; i < kSamples; ++i) {
        off = damp::max(off, damp::abs(cams[0].d[0][i] - cams[1].d[0][i]));
    }
    fmt::print("The cam table is at most {:.1e} of its lift off the law\n", off);
    check(off < 1e-3, "CamFollower: the table is within 0.1 % of the lift of its law");

    using namespace plotlypp;
    Figure                    fig;
    Layout                    layout;
    constexpr damp::array     kRows{"position", "velocity", "acceleration", "jerk"};
    constexpr damp::array     kColumns{"Time (s)", "Rise u", "Leader (turns)"};
    constexpr damp::array     kLegends{"Moves", "Cam rises", "A cam cycle"};
    const std::vector<Curve>* columns[3]{&moves, &rises, &cams};
    for (size_t col = 0; col < 3; ++col) {
        layout.legend(static_cast<int>(col) + 1, plot::panel_legend(1.0 - (0.3 * static_cast<double>(col))).title([&](auto& t) { t.text(kLegends[col]); }));
        for (size_t row = 0; row < 4; ++row) {
            const auto        n = static_cast<int>((3 * row) + col + 1);
            const std::string id = (n == 1) ? "" : std::to_string(n);
            const double      left = 0.35 * static_cast<double>(col);
            const double      top = 1.0 - (0.255 * static_cast<double>(row));
            for (size_t i = 0; i < columns[col]->size(); ++i) {
                const Curve& c = (*columns[col])[i];
                fig.addTrace(Scatter().x(c.x).y(c.d[row]).mode({Scatter::Mode::Lines}).name(c.name).legendgroup(c.name).showlegend(row == 0).legend(plot::panel_legend_id(static_cast<int>(col) + 1)).xaxis("x" + id).yaxis("y" + id).line([&](auto& ln) { ln.color(plot::panel_color(i)); }));
            }
            layout.xaxis(n, Layout::Xaxis().domain({left, left + 0.3}).anchor("y" + id).showticklabels(row == 3).title([&](auto& t) { t.text((row == 3) ? kColumns[col] : ""); }));
            layout.yaxis(n, Layout::Yaxis().domain({top - 0.225, top}).anchor("x" + id).title([&](auto& t) { t.text((col == 0) ? kRows[row] : ""); }));
        }
    }
    layout.title([](auto& t) { t.text("Motion profiles, cam rises, and a cam table"); });
    fig.setLayout(damp::move(layout));
    plot::write_html(fig, "plots/motion/profile_gallery.html");
    return all_ok ? 0 : 1;
}

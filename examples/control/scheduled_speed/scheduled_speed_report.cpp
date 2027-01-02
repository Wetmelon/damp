// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file scheduled_speed_report.cpp
 * @brief Spindle speed loop: the design report of the table of PIs the sketch deploys, with the loop at each of its speeds and between them
 *
 * `make` runs it: it fails when the report differs from its committed copy, scheduled_speed_report.txt, or when the loop
 * misses its margins at one of the speeds. After a reviewed change of the design, `make reports` writes the copy anew.
 *
 *   scheduled_speed_report [--write] [path]    path: the committed copy, from examples/ by default
 */

#include <ostream>

#include "../../report_main.hpp"
#include "damp/workbench.hpp"
#include "scheduled_speed_controller.hpp"

using namespace damp;
using namespace damp::examples_scheduled_speed;

int main(int argc, char** argv) {
    // The plant at a speed, its dead time apart, as the margins take it
    const auto lag_at = [](double w) {
        const auto p = plant_at(w);
        return StateSpace{.A = Matrix{{-1.0 / p.tau}}, .B = Matrix{{p.K / p.tau}}, .C = Matrix{{1.0}}};
    };
    return examples_report::report_main(argc, argv, "control/scheduled_speed/scheduled_speed_report.txt", [&](std::ostream& os) {
        return analysis::write_report<float>(os, "speed", speed_table, lag_at, design::InputDelay<2>{L}, design::Require{.phase_margin = 60, .gain_margin_db = 12});
    });
}

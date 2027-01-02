// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file cart_pole_report.cpp
 * @brief Cart-pole LQG: the design report of the law the sketch deploys, checked against its committed copy
 *
 * The product lists each Law it deploys here, a write_report call each, in the scalar the sketch
 * ticks in. `make` runs it: it writes the report and fails when it differs from
 * cart_pole_report.txt, or when a check fails. A change of the design then fails the build until
 * the committed copy is rewritten (`make reports`, which runs this with --write), and that copy's
 * diff is what review reads: the gains, the poles, the margins, and the checksum the firmware
 * reports at boot.
 *
 *   cart_pole_report [--write] [path]    path: the committed copy, from examples/ by default
 */

#include <ostream>

#include "../../report_main.hpp"
#include "cart_pole_controller.hpp"
#include "damp/workbench.hpp"

using namespace damp;
using namespace damp::examples_cart_pole;

int main(int argc, char** argv) {
    return examples_report::report_main(argc, argv, "control/cart_pole/cart_pole_report.txt", [](std::ostream& os) {
        // The law the sketch deploys, Law<lqg, float>, on the plant it was designed on, with the margins
        // this product asks of its loop
        return analysis::write_report<float>(os, "balance", lqg, upright, design::Require{.phase_margin = 30, .gain_margin_db = 3});
    });
}

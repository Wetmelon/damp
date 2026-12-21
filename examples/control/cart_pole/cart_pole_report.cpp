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

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>

#include "cart_pole_controller.hpp"
#include "damp/workbench.hpp"

using namespace damp;
using namespace damp::examples_cart_pole;

int main(int argc, char** argv) {
    bool        write = false;
    std::string path = "control/cart_pole/cart_pole_report.txt";
    for (int i = 1; i < argc; ++i) {
        if (std::string_view(argv[i]) == "--write") {
            write = true;
        } else {
            path = argv[i];
        }
    }

    // The law the sketch deploys, Law<lqg, float>, on the plant it was designed on, with the margins
    // this product asks of its loop
    std::ostringstream report;
    const bool         checks = analysis::write_report<float>(report, "balance", lqg, upright, design::Require{.phase_margin = 30, .gain_margin_db = 3});
    std::cout << report.str();

    if (write) {
        std::ofstream(path, std::ios::binary) << report.str();
        std::printf("wrote %s\n", path.c_str());
        return checks ? 0 : 1;
    }
    const bool same = analysis::matches_golden(report.str(), path, std::cerr);
    if (!checks) {
        std::printf("FAIL: a check of the design failed: see its line above\n");
    }
    return (checks && same) ? 0 : 1;
}

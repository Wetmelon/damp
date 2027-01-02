// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file examples/report_main.hpp
 * @brief Host-only: the main of a design report's program, which checks the report against its committed copy or writes that copy anew
 */

#include <cstdio>
#include <fstream>
#include <iostream>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>

#include "damp/workbench.hpp"

namespace damp::examples_report {

/**
 * @brief Runs a report's program, `<name>_report [--write] [path]`: 0 where every check passed and the report is its committed copy's
 * @param argc  main's
 * @param argv  main's
 * @param path  The committed copy, from examples/
 * @param write Writes each law's report to a stream, a write_report call each, and returns whether every check passed
 */
template<typename Write>
int report_main(int argc, char** argv, std::string path, const Write& write) {
    bool anew = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string_view(argv[i]) == "--write") {
            anew = true;
        } else {
            path = argv[i];
        }
    }
    std::ostringstream report;
    const bool         checks = write(report);
    std::cout << report.str();
    if (anew) {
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

} // namespace damp::examples_report

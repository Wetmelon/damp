// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The checksum the firmware logs is the one its reviewed report prints (#565): the report is written
// on the host, and the firmware computes its law_crc with the target's compiler, from a design that
// compiler made. tools/target_crc_check.sh compiles this for a Cortex-M7 with REPORT_CRC the
// checksum in examples/control/cart_pole/cart_pole_report.txt.

#include "../../examples/control/cart_pole/cart_pole_controller.hpp"
#include "damp/law_crc.hpp"

static_assert(damp::law_crc<float>(damp::examples_cart_pole::lqg) == REPORT_CRC, "the target's compiler makes another design than the report's");

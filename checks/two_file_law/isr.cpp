// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The ISR's file: it ticks the law law.cpp defines.

#include "law.hpp"

float two_file_law::control_isr(float r, float y) {
    return law.step(r, y);
}

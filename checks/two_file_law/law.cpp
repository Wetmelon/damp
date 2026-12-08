// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The law's file: it defines the law isr.cpp ticks, and runs the ISR against a law of its own.

#include "law.hpp"

#include <cstdio>

using namespace two_file_law;

constinit damp::Law<kRes, float> two_file_law::law;

namespace {

bool close(float a, float b) {
    return damp::abs(a - b) <= 1e-5f * (1.0f + damp::abs(b));
}

} // namespace

int main() {
    // The ISR's commands against this file's own law, given the same readings: the speed climbs
    // from rest, and the command saturates then leaves the clamp.
    damp::Law<kRes, float> ref;
    for (int k = 0; k < 200; ++k) {
        const float y = 0.25f * static_cast<float>(k);
        const float u = control_isr(40.0f, y);
        const float u_ref = ref.step(40.0f, y);
        if (!close(u, u_ref)) {
            std::printf("FAIL: tick %d: the ISR's command %g, not %g\n", k, static_cast<double>(u), static_cast<double>(u_ref));
            return 1;
        }
    }
    // One law: the integral the ISR's ticks built is this file's law's.
    if (!close(law.i_term(), ref.i_term()) || law.i_term() == 0.0f) {
        std::printf("FAIL: the law's integral %g, not the ISR's %g\n", static_cast<double>(law.i_term()), static_cast<double>(ref.i_term()));
        return 1;
    }
    std::printf("two_file_law: 200 ISR ticks match, integral %g\n", static_cast<double>(law.i_term()));
    return 0;
}

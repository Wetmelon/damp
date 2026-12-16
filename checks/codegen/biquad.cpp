// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): a 4th-order Butterworth low-pass, two biquads in cascade.

#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"

namespace {

constexpr float kTs = 1e-3f;

// Clang 19, the oldest supported, compiles these files on every make and no test suite: what only it refused.
static_assert(damp::sincos_turns(0.25).first == 1.0);

} // namespace

extern "C" float tick__biquad(const float* x) {
    static constinit damp::BiquadCascade<2, float> lpf{damp::design::lowpass_sections<4>({.cutoff = 100.0f}, kTs)};
    return lpf.step(*x);
}

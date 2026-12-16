// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): a 32-tap FIR low-pass (#305).

#include "damp/filters/fir.hpp"

namespace {

constexpr double kTs = 1e-3;

} // namespace

extern "C" float tick__fir(const float* x) {
    static constinit damp::FirFilter<32, float> fir{damp::design::fir<32>({.taps = 32, .cutoff = 100.0}, kTs)};
    return fir.step(*x);
}

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lpf_filter.hpp
 * @brief Low-pass filter design — the cutoff, the sample time and the designs the firmware deploys
 *
 * Folder layout:
 *
 *   lpf_filter.hpp      — this file (nameplate, the designs)
 *   lpf_sketch.cpp      — setup/loop: a sample in, the filtered sample out (float deploy)
 *   lpf_sil.cpp         — host check: both filters' −3 dB at fc, the first order's step
 *   lpf_derivation.md   — filter model notes
 */

#pragma once

#include "damp/control.hpp"

namespace damp::examples_lpf {

inline constexpr double fc = 10.0;  // [Hz] cutoff
inline constexpr double Ts = 0.001; // [s] 1 kHz

// The designs run in double at compile time; the sketch and the SIL deploy them in float
// (Law<coeffs1, float>, a LowPass whose coefficients are constants of the type). Both put the
// −3 dB corner on fc (prewarped Tustin).
inline constexpr auto coeffs1 = design::lowpass<1>({.cutoff = fc}, Ts); // first order
inline constexpr auto coeffs2 = design::lowpass<2>({.cutoff = fc}, Ts); // second-order Butterworth (ζ = 1/√2)

} // namespace damp::examples_lpf

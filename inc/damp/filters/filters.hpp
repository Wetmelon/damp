// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file filters.hpp
 * @brief Filters: the design:: functions and the runtimes that run them — umbrella
 *
 * Design at compile time or init, run the runtime each sample: `LowPass lpf{design::lowpass<2>({.cutoff = fc}, Ts)}`,
 * then `y = lpf.step(x)`. Every runtime built from a failed design refuses it under constant evaluation.
 *
 * | Need | Design | Runtime | Header |
 * | ---- | ------ | ------- | ------ |
 * | Low-pass (Butterworth), order 1–4, one direct form | `design::lowpass<N>({.cutoff = fc}, Ts)` | `LowPass` | iir_design.hpp |
 * | The same low-pass, any order, in sections | `design::lowpass_sections<N>({.cutoff = fc}, Ts)` | `BiquadCascade` | iir_design.hpp |
 * | High-pass / washout or low-pass, order 1 | `design::highpass_1st({.cutoff = fc}, Ts)`, `design::lowpass_1st({.cutoff = fc}, Ts)` | `FirstOrderSection` | iir_design.hpp |
 * | High-pass, any order (Butterworth) | `design::highpass_sections<N>({.cutoff = fc}, Ts)` | `BiquadCascade` | iir_design.hpp |
 * | One second-order shape | `design::lowpass_2nd`, `highpass_2nd`, `bandpass`, `notch`, `allpass`, `peaking`, `lowshelf`, `highshelf` | `Biquad` | iir_design.hpp |
 * | Any transfer function in z, order ≥ 3 | `design::second_order_sections(tf, Ts)` | `BiquadCascade` | second_order_sections.hpp |
 * | Fractional-sample delay (Thiran) | `fractional_delay<N>(τ, Ts)`, then `design::second_order_sections` | `BiquadCascade` | systems/discretization.hpp |
 * | Whole-sample delay | | `Delay` | delay.hpp |
 * | Rational delay model e^(−sT) (Padé), continuous or Tustin | `design::pade_delay_1st`, `design::pade_delay_2nd` | | pade.hpp |
 * | FIR, window method | `design::fir<MaxTaps>({.taps = n_taps, .cutoff = fc}, Ts)` | `FirFilter` | fir.hpp |
 * | Adaptive FIR | | `NlmsFilter` | fir.hpp |
 * | Moving average, comb notch | | `MovingAverage` | moving_average.hpp |
 * | Spike rejection | | `MedianFilter` | median.hpp |
 * | Blend a fast and a slow sensor | `design::complementary({.tau})` | `ComplementaryFilter<T, T>` (one scalar), `ComplementaryFilter<T>` (orientation) | estimation/sensor_fusion.hpp, through control.hpp |
 * | Derivative of a noisy signal | `design::exact_differentiator({.second_derivative = L}, Ts)` | `RobustExactDifferentiator` | differentiator.hpp |
 * | Quadrature signals, resonant band-pass | `design::sogi`, `design::mstogi` | `SOGI`, `MSTOGI` | sogi.hpp |
 * | A tone's frequency, tracked | `design::sogi_fll({.frequency = f0}, Ts)` | `SOGIFLL` | sogi.hpp |
 * | One frequency's amplitude and phase | | `Goertzel`, `HarmonicAnalyzer` | spectral.hpp |
 *
 * Above second order, run a filter as sections rather than one direct form: rounding in a
 * direct form's coefficients moves poles near z = 1 far more than it moves them in a section.
 * An IIR runtime's own header (biquad.hpp, first_order_section.hpp, lowpass.hpp) holds it and its
 * design's result, and reaches no design. The phase-locked loops (pll.hpp) close a PI loop, so they
 * are exported by control.hpp.
 */

#include "damp/filters/biquad.hpp"                // IWYU pragma: export
#include "damp/filters/delay.hpp"                 // IWYU pragma: export
#include "damp/filters/differentiator.hpp"        // IWYU pragma: export
#include "damp/filters/fir.hpp"                   // IWYU pragma: export
#include "damp/filters/first_order_section.hpp"   // IWYU pragma: export
#include "damp/filters/iir_design.hpp"            // IWYU pragma: export
#include "damp/filters/lowpass.hpp"               // IWYU pragma: export
#include "damp/filters/median.hpp"                // IWYU pragma: export
#include "damp/filters/moving_average.hpp"        // IWYU pragma: export
#include "damp/filters/pade.hpp"                  // IWYU pragma: export
#include "damp/filters/second_order_sections.hpp" // IWYU pragma: export
#include "damp/filters/sogi.hpp"                  // IWYU pragma: export
#include "damp/filters/spectral.hpp"              // IWYU pragma: export

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/filters/fir.hpp"

/**
 * @file fir_types.hpp
 * @brief Defines the types of a FIR design: what it is given (FirSpec and FirBandSpec, their
 *        FirType and FirWindow) and the taps it gives (FirResult).
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {

/** @brief Names the band a FIR design passes, for design::fir and matlab::fir1. */
enum class FirType {
    Lowpass,  ///< Pass [0, fc], stop above fc to Nyquist
    Highpass, ///< Stop [0, fc], pass above fc to Nyquist
    Bandpass, ///< Pass [f_lo, f_hi]
    Bandstop  ///< Stop [f_lo, f_hi]
};

/**
 * @brief Names the window that shapes the truncated impulse response of a FIR design.
 *
 * FirSpec compares them by stopband attenuation and transition width.
 *
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer), window method
 */
enum class FirWindow {
    Rectangular, ///< w[n] = 1: the narrowest transition, the least attenuation
    Hann,        ///< 0.5 − 0.5 cos: a raised cosine, 0 at both ends (also called Hanning)
    Hamming,     ///< 0.54 − 0.46 cos (MATLAB® fir1 default)
    Blackman     ///< 0.42 − 0.5 cos + 0.08 cos of twice the angle: the widest transition, the most attenuation
};

/**
 * @struct FirSpec
 * @brief Sets the length, the cutoff, and the window of a low-pass or high-pass FIR.
 *
 * `cutoff` is the middle of the transition band, where the gain is about 1/2 (−6 dB), not −3 dB as for an
 * IIR filter. The window sets the attenuation of the stopband. The window and the number of taps N set
 * the width of the transition band:
 *
 * | Window | Stopband attenuation | Transition width [Hz] |
 * | --- | --- | --- |
 * | Rectangular | 21 dB | 0.9 / ((N − 1)·Ts) |
 * | Hann | 44 dB | 3.1 / ((N − 1)·Ts) |
 * | Hamming | 54 dB | 3.3 / ((N − 1)·Ts) |
 * | Blackman | 75 dB | 5.6 / ((N − 1)·Ts) |
 *
 * More taps narrow the transition and add delay, (N − 1)/2 samples. For example, a Hamming low-pass at 1 kHz with
 * a 100 Hz wide transition needs 34 taps.
 *
 * The type and the window are enumerators of `design::FirType` and `design::FirWindow`:
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kHigh = design::fir<64>(
 *     {.taps = 31, .cutoff = 100.0, .type = design::FirType::Highpass, .window = design::FirWindow::Blackman}, kTs);
 * @endcode
 */
template<typename T = double>
struct FirSpec {
    size_t    taps{0};                    ///< The number of taps N, 1 to MaxTaps: odd for a Highpass, and design::fir makes an even one odd
    T         cutoff{};                   ///< [Hz] The cutoff, where the gain is about 1/2, > 0 and below Nyquist
    FirType   type{FirType::Lowpass};     ///< Lowpass, the default, or Highpass
    FirWindow window{FirWindow::Hamming}; ///< Rectangular, Hann, Hamming (the default), or Blackman
};

/**
 * @struct FirBandSpec
 * @brief Sets the length, the band, and the window of a band-pass or band-stop FIR.
 *
 * The edges are the middles of the two transition bands, where the gain is about 1/2 (−6 dB). `FirSpec`
 * gives the attenuation and the transition width of each window.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * constexpr auto   kStop = design::fir<64>(
 *     design::FirBandSpec{.taps = 101, .lower = 45.0, .upper = 55.0, .type = design::FirType::Bandstop}, kTs);
 * @endcode
 */
template<typename T = double>
struct FirBandSpec {
    size_t    taps{0};                    ///< The number of taps N, 1 to MaxTaps. A Bandstop needs an odd number, and design::fir makes an even one odd
    T         lower{};                    ///< [Hz] The lower edge of the band, > 0
    T         upper{};                    ///< [Hz] The upper edge of the band, above the lower one and below Nyquist
    FirType   type{FirType::Bandpass};    ///< Bandpass, the default, or Bandstop
    FirWindow window{FirWindow::Hamming}; ///< Rectangular, Hann, Hamming (the default), or Blackman
};

/**
 * @brief Holds the taps of a FIR filter, which FirFilter runs.
 *
 * b[0] multiplies the newest sample. To run taps of your own, set `b`, `n_taps`, and `Ts`, with
 * `success` true and `status` DesignStatus::ok.
 *
 * @tparam MaxTaps Storage capacity for coefficients
 * @tparam T       Scalar type
 */
template<size_t MaxTaps, typename T = double>
struct [[nodiscard]] FirResult {
    damp::array<T, MaxTaps> b{};       ///< The taps: b[k] multiplies x[n−k], and only the first n_taps are used
    size_t                  n_taps{0}; ///< The number of taps in use, 1 to MaxTaps
    T                       Ts{};      ///< [s] The sample time, > 0

    bool         success{false};                      ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::not_converged}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Converts the taps to the scalar U.
     * @tparam U The scalar to convert to
     */
    template<typename U>
    constexpr FirResult<MaxTaps, damp::remove_const_t<U>> as() const {
        return detail::convert<T, U>(*this);
    }

    /** @brief Returns the filter as a discrete state-space model, with the last MaxTaps − 1 inputs as its state. */
    [[nodiscard]] constexpr StateSpace<MaxTaps - 1, 1, 1, T> to_state_space() const {
        StateSpace<MaxTaps - 1, 1, 1, T> out{.Ts = Ts};
        out.D(0, 0) = b[0];
        for (size_t i = 0; i + 1 < MaxTaps; ++i) {
            out.C(0, i) = (i + 1 < n_taps) ? b[i + 1] : T{0};
            out.A(i, i - ((i > 0) ? 1 : 0)) = (i > 0) ? T{1} : T{0};
            out.B(i, 0) = (i == 0) ? T{1} : T{0};
        }
        return out;
    }
};

} // namespace design
} // namespace damp

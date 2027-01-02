// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/sincos.hpp
 * @brief Decodes the sine and cosine channels of a resolver, a sin/cos encoder, or a linear scale into a
 *        position.
 *
 * Resolvers, analog (1 Vpp) sin/cos encoders, and sin/cos linear scales all deliver
 * two quadrature channels @f$ (\sin\phi,\ \cos\phi) @f$ whose phase @f$ \phi @f$
 * is the position within one signal period (one turn of a 1-speed resolver, one line
 * of an encoder, one pitch of a scale). Decoding takes two steps:
 * - the fine phase: `decode_sincos` trims the channels and takes
 *   @f$\operatorname{atan2}@f$, which gives the fraction of a period and the signal's
 *   amplitude, to detect a lost signal. It keeps no state.
 * - the period count, which period the axis is in, kept exact as a `SplitReal`.
 *   `combine_quadrature` merges a hardware quadrature counter (the comparator square
 *   waves on a timer, 4 counts per period) with the fine phase, at any speed: the usual
 *   choice for an encoder or a scale of many periods. A `PhaseUnwrapper` counts periods
 *   from successive phases alone, while the axis moves less than half a period between
 *   samples: right for a resolver, with one period per turn, and wrong for a 2048-line
 *   encoder at speed.
 *
 * The result is a measurement. Pass it to an `EncoderTracker`, or a Kalman filter, for
 * a smooth angle and speed between samples.
 *
 * @par Example
 * @code
 * // A 1-speed resolver, its carrier demodulated into two ADC readings, counted in turns
 * constexpr SinCosCalibration<float> kTrim{.sin_gain = 1.02f, .sin_offset = 0.01f};
 * PhaseUnwrapper<float>              turns;
 * bool                               signal_lost = false;
 *
 * SplitReal<float> resolver_turns(float adc_sin, float adc_cos) { // each tick
 *     const auto s = decode_sincos(adc_sin, adc_cos, kTrim);
 *     signal_lost = s.amplitude < 0.5f; // about 1 on a good signal
 *     return signal_lost ? turns.position() : turns.update(s.frac);
 * }
 * @endcode
 *
 * A resolver's excitation carrier is demodulated before this header, by synchronous
 * rectification or by sampling at the carrier's peak, as a resolver-to-digital
 * converter's front end does. Sin/cos encoders and scales are at baseband already.
 *
 * @see Analog Devices AN-263 / the AD2S resolver-to-digital converter tracking loop.
 * @see "Interfaces of HEIDENHAIN Encoders" (Heidenhain): the 1 Vpp sine and cosine signals, and their interpolation
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"       // damp::atan2, damp::hypot, damp::floor, damp::wrap
#include "damp/math/split_real.hpp" // SplitReal

namespace damp {

/**
 * @brief Holds the gain and offset trims of a sine and cosine channel pair.
 *
 * Each channel has its DC offset subtracted and is then scaled by its gain, so that the trimmed pair
 * traces a unit circle. Fit them once on a slow move over a full period: the offsets to the midpoints of
 * the channels, and the gains to the reciprocals of their amplitudes.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
struct SinCosCalibration {
    T sin_gain{T{1}};   ///< Gain of the sine channel, the reciprocal of its amplitude (default 1)
    T cos_gain{T{1}};   ///< Gain of the cosine channel, the reciprocal of its amplitude (default 1)
    T sin_offset{T{0}}; ///< DC offset of the sine channel, subtracted before the gain (default 0)
    T cos_offset{T{0}}; ///< DC offset of the cosine channel, subtracted before the gain (default 0)
};

/**
 * @brief Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
struct SinCosSample {
    T frac{T{0}};      ///< Phase within the current period [periods], from −0.5 to below 0.5
    T amplitude{T{0}}; ///< Amplitude √(sin² + cos²) of the trimmed channels: about 1 on a good signal, near 0 when the signal is lost
};

/**
 * @brief Decodes a sine and cosine pair into its phase and its amplitude.
 *
 * The phase is the position within one signal period: one turn of a 1-speed resolver, one line of an
 * encoder, or one pitch of a scale. Check the amplitude for a lost signal. For the period the axis is in,
 * pass the phase to `combine_quadrature` with a hardware counter, or to PhaseUnwrapper without one. The
 * carrier of a resolver is demodulated before this function, for example by sampling at the carrier's peak.
 *
 * @code
 * // A sin/cos encoder whose zero crossings clock a hardware counter, 4 counts a period, at 10 kHz
 * constexpr double                   kTs = 1e-4; // [s]
 * constexpr SinCosCalibration<float> kTrim{.cos_gain = 0.98f};
 * static constinit EncoderTracker    tracker{design::encoder_tracker({.bandwidth = 500.0}, kTs).as<float>()};
 *
 * float speed(float adc_sin, float adc_cos, int64_t timer_count) { // each tick, in periods a second
 *     const auto s = decode_sincos(adc_sin, adc_cos, kTrim);        // the phase in the period
 *     const auto pos = combine_quadrature(timer_count, s.frac);     // the absolute position, in periods
 *     tracker.predict(static_cast<float>(kTs));
 *     tracker.update(pos, static_cast<float>(kTs));
 *     return tracker.velocity();
 * }
 * @endcode
 *
 * @param sin_raw Reading of the sine channel.
 * @param cos_raw Reading of the cosine channel.
 * @param cal     Gain and offset trims of the channels (none by default).
 * @return The phase atan2(sin, cos) / 2π of the trimmed channels [periods], from −0.5 to below 0.5, and their amplitude.
 */
template<typename T>
[[nodiscard]] constexpr SinCosSample<T> decode_sincos(T sin_raw, T cos_raw, const SinCosCalibration<T>& cal = {}) {
    constexpr T inv_two_pi = T{1} / (T{2} * damp::numbers::pi_v<T>);
    constexpr T half = static_cast<T>(0.5);
    const T     s = (sin_raw - cal.sin_offset) * cal.sin_gain;
    const T     c = (cos_raw - cal.cos_offset) * cal.cos_gain;
    // atan2 is in (−π, π]; wrap maps the single +π point onto −0.5.
    return {.frac = damp::wrap(damp::atan2(s, c) * inv_two_pi, -half, half), .amplitude = detail::plain_hypot(s, c)};
}

/**
 * @brief Combines a quadrature counter with the phase inside the period into an absolute position.
 *
 * The comparator square waves of the sine and cosine channels clock a quadrature counter, four counts per
 * period, at any speed. The counter resolves a quarter of a period, and the phase does not say which
 * period it is in. Rounding @f$\lfloor q/4 \rfloor + (q \bmod 4)/4 + 1/8 - \phi@f$ to an integer gives the
 * period, and the phase gives the position inside it. The 1/8 is the mean lag of q/4 behind the position.
 * The rounding absorbs comparator edges that switch early or late relative to the ADC sample, up to ±3/8
 * of a period.
 *
 * Zero the counter so that a count q means a position of about q/4 periods, at a phase of 0. Reset it on
 * the index pulse or at commissioning.
 *
 * @param quarter_count Value of the quadrature counter, 4 counts per period, sign-extended.
 * @param frac          Phase from `decode_sincos` [periods], from −0.5 to below 0.5.
 * @return The absolute position, in periods.
 */
template<typename T>
[[nodiscard]] constexpr SplitReal<T> combine_quadrature(int64_t quarter_count, T frac) {
    // Floor division by 4 (C++ division truncates toward zero; fix up negative counts).
    int64_t q_whole = quarter_count / 4;
    int64_t q_rem = quarter_count % 4;
    if (q_rem < 0) {
        q_rem += 4;
        --q_whole;
    }
    const T coarse_frac = static_cast<T>(q_rem) * static_cast<T>(0.25); // 0, ¼, ½, ¾
    // An ideal count is q = ⌊4p⌋, so q/4 trails the position by 1/8 period on average: the
    // extra 1/8 centres the rounding on it, leaving 3/8 period for early and for late edges.
    const T n = damp::floor(coarse_frac - frac + static_cast<T>(0.625)); // 0 or 1 for an ideal count
    return {q_whole + static_cast<int64_t>(n), frac};
}

} // namespace damp

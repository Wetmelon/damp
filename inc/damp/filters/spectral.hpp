// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file spectral.hpp
 * @brief Amplitude and phase of a signal at one known frequency (Goertzel), and at a fundamental and
 *        its harmonics, with their THD (HarmonicAnalyzer).
 *
 * They measure a frequency you know, such as a grid's fundamental and its harmonics or a motor's ripple
 * order, in an ISR and without an FFT. For general spectral analysis use a DSP library.
 */


#include "damp/backend.hpp"   // damp::array, damp::numbers
#include "damp/math/math.hpp" // damp::sin/cos/sqrt/atan2

namespace damp {

/**
 * @ingroup filters
 * @brief Measures a signal's amplitude and phase at one known frequency, over blocks of samples.
 *
 * Call `push(x)` with each sample. It returns true when a block of N samples is complete, and
 * `amplitude()`, `phase()`, and the others then read that block. They hold its results until the next
 * block completes, which the next `push(x)` starts. It stores no samples, so it fits an ISR.
 *
 * It has no design: its frequency, sample time, and block size set it whole. The result is exact when the
 * block holds a whole number of cycles, so choose N so that N·f·Ts, the cycles in a block, is a whole
 * number. It computes one bin of a DFT, at the frequency you choose, for N multiply-adds per block: where
 * an FFT gives the whole spectrum, it gives the one line you need.
 *
 * @code
 * constexpr float kTs = 1e-3f;
 * Goertzel<float> tone{50.0f, kTs, 200}; // 50 Hz over blocks of 200 ms, 10 cycles
 * // each tick: if (tone.push(x)) { a = tone.amplitude(); phi = tone.phase(); }
 * @endcode
 *
 * @tparam T Scalar type, float or double.
 *
 * @par Algorithm
 * It computes one bin of the DFT, @f$X(\omega) = \sum_n x_n e^{-j\omega n}@f$, by the recurrence
 * @f$s_n = x_n + 2\cos\omega\; s_{n-1} - s_{n-2}@f$, in Reinsch's form. That form carries
 * @f$d_n = s_n \mp s_{n-1}@f$ with the coefficient @f$-4\sin^2(\omega/2)@f$ or
 * @f$4\cos^2(\omega/2)@f$, which keep the frequency to full precision near @f$\omega = 0@f$ and
 * @f$\omega = \pi@f$, where @f$2\cos\omega@f$ does not.
 *
 * @see "Introduction to Numerical Analysis" (Stoer & Bulirsch, 2002), §2.3.3 (the algorithms of Goertzel and Reinsch)
 */
template<typename T = float>
class Goertzel {
public:
    /** @brief Constructs a detector of the 0 Hz level over blocks of one sample. */
    constexpr Goertzel() = default;

    /**
     * @brief Constructs the detector from the frequency to measure, the sample period, and the block size.
     *
     * An argument out of its range leaves the detector inert: push() never completes a block, and the
     * amplitude is 0.
     *
     * @param frequency  Frequency to measure [Hz], ≥ 0 and below the Nyquist frequency 1/(2·Ts)
     * @param Ts         Sample period [s], finite and positive
     * @param block_size Samples per block, N ≥ 1
     */
    constexpr Goertzel(T frequency, T Ts, size_t block_size)
        : n_(block_size) {
        const bool ok = (block_size >= 1) && (Ts > T{0}) && damp::isfinite(Ts) && damp::finite_non_negative(frequency)
                     && (frequency * Ts < T{0.5});
        if (!ok) {
            n_ = 0;
            cos_ = T{1};
            sin_ = T{0};
            lambda_ = T{0};
            amp_scale_ = T{0};
            return;
        }
        const T omega = T{2} * damp::numbers::pi_v<T> * frequency * Ts;
        const auto [s, c] = damp::sincos(omega);
        cos_ = c;
        sin_ = s;
        near_dc_ = !(c < T{0});
        const auto [hs, hc] = damp::sincos(omega / T{2});
        lambda_ = near_dc_ ? (T{-4} * hs * hs) : (T{4} * hc * hc);
        // The recurrence ends on e^{jω(N−1)}·X(ω); undo that rotation once per block.
        const auto [rs, rc] = damp::sincos(omega * static_cast<T>(block_size - 1));
        rot_cos_ = rc;
        rot_sin_ = rs;
        // A DC bin carries the full level in |X|/N; any other bin splits it with −ω.
        amp_scale_ = ((frequency > T{0}) ? T{2} : T{1}) / static_cast<T>(block_size);
    }

    /** @brief Adds one sample, and returns true when it completes a block. */
    constexpr bool push(T x) {
        if (n_ == 0) {
            return false;
        }
        if (complete_) {
            // Auto-restart for the next block.
            s_ = T{0};
            d_ = T{0};
            count_ = 0;
            complete_ = false;
        }
        if (near_dc_) {
            // d[n] = s[n] − s[n−1]: d ← d + λ·s + x, s ← s + d, λ = −4 sin²(ω/2).
            d_ += (lambda_ * s_) + x;
            s_ += d_;
        } else {
            // d[n] = s[n] + s[n−1]: d ← λ·s − d + x, s ← d − s, λ = 4 cos²(ω/2).
            d_ = (lambda_ * s_) - d_ + x;
            s_ = d_ - s_;
        }
        if (++count_ >= n_) {
            // y = s[N−1] − e^{−jω}·s[N−2] = e^{jω(N−1)}·X(ω); X = y·e^{−jω(N−1)}.
            // Re y = s[N−1]·(1 ∓ cos ω) ± cos ω·d, without the s[N−1] − cos ω·s[N−2] cancellation.
            const T s2 = near_dc_ ? (s_ - d_) : (d_ - s_);
            const T yr = near_dc_ ? ((cos_ * d_) - (lambda_ * s_ / T{2})) : ((lambda_ * s_ / T{2}) - (cos_ * d_));
            const T yi = s2 * sin_;
            real_ = (yr * rot_cos_) + (yi * rot_sin_);
            imag_ = (yi * rot_cos_) - (yr * rot_sin_);
            complete_ = true;
            return true;
        }
        return false;
    }

    /** @brief Returns true from the sample that completes a block until the next push(). */
    [[nodiscard]] constexpr bool complete() const { return complete_; }

    /** @brief Returns the magnitude of the DFT bin, |X(ω)|, over the last complete block. */
    [[nodiscard]] constexpr T magnitude() const { return detail::plain_hypot(real_, imag_); }

    /** @brief Returns the power of the DFT bin, |X(ω)|². */
    [[nodiscard]] constexpr T power() const { return (real_ * real_) + (imag_ * imag_); }

    /**
     * @brief Returns the peak amplitude of the sine at the measured frequency, in the signal's units, or 0 for an inert detector.
     *
     * It is 2·|X(ω)| / N, or the level |X(0)| / N at 0 Hz.
     */
    [[nodiscard]] constexpr T amplitude() const { return amp_scale_ * magnitude(); }

    /**
     * @brief Returns the phase of the sine at the measured frequency [rad], from −π to π.
     *
     * It is φ for x[n] = A·cos(ω·n + φ), with n = 0 at the first sample of the block.
     */
    [[nodiscard]] constexpr T phase() const { return damp::atan2(imag_, real_); }

    /** @brief Returns the real part of the DFT bin X(ω) over the last complete block. */
    [[nodiscard]] constexpr T real() const { return real_; }

    /** @brief Returns the imaginary part of the DFT bin X(ω) over the last complete block. */
    [[nodiscard]] constexpr T imag() const { return imag_; }

    /** @brief Discards the block in progress and the last results. */
    constexpr void reset() {
        s_ = T{0};
        d_ = T{0};
        count_ = 0;
        complete_ = false;
        real_ = T{0};
        imag_ = T{0};
    }

    /** @brief Returns the samples per block, N, or 0 for an inert detector. */
    [[nodiscard]] constexpr size_t block_size() const { return n_; }

private:
    T      lambda_{T{0}};    ///< −4 sin²(ω/2) near DC, 4 cos²(ω/2) near Nyquist
    bool   near_dc_{true};   ///< cos ω ≥ 0
    T      cos_{T{1}};       ///< cos ω
    T      sin_{T{0}};       ///< sin ω
    T      rot_cos_{T{1}};   ///< cos(ω(N−1)): end-of-block phase rotation
    T      rot_sin_{T{0}};   ///< sin(ω(N−1))
    T      amp_scale_{T{1}}; ///< 2/N (1/N for the DC bin); 0 when inert
    size_t n_{1};            ///< N, the samples per block; 0 for an inert detector

    T      s_{T{0}};  ///< s[n]
    T      d_{T{0}};  ///< s[n] − s[n−1] near DC, s[n] + s[n−1] near Nyquist
    size_t count_{0}; ///< The samples taken in the block in progress

    T    real_{T{0}};      ///< Re X(ω) over the last complete block
    T    imag_{T{0}};      ///< Im X(ω) over the last complete block
    bool complete_{false}; ///< The last push() completed a block
};

/**
 * @ingroup filters
 * @brief Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples.
 *
 * Call `push(x)` with each sample. It returns true when a block is complete, and `amplitude(h)`,
 * `phase(h)`, `fundamental_rms()`, `rms()`, and `thd()` then read that block, until the next one
 * completes. Harmonic 1 is the fundamental, and K is the highest one tracked.
 *
 * Use it for the THD of a grid's voltage or current, or for the orders of a motor's torque ripple. It
 * runs one `Goertzel` per harmonic and has no design either: choose a block that holds a whole number of
 * cycles of the fundamental. The RMS splits as IEEE 1459 splits it: `fundamental_rms()` is the
 * fundamental's alone, `total_harmonic_rms()` that of the harmonics above it together, and `rms()` both,
 * the signal's RMS but for its DC level and anything between or above the K harmonics. A harmonic at
 * or above the Nyquist frequency reads 0.
 *
 * @code
 * constexpr float kTs = 1e-3f;
 * HarmonicAnalyzer<5> grid{50.0f, kTs, 200}; // 50 to 250 Hz over blocks of 200 ms
 * // each tick: if (grid.push(v)) { thd = grid.thd(); v1 = grid.fundamental_rms(); v3 = grid.amplitude(3); }
 * @endcode
 *
 * @tparam K Number of harmonics tracked, the fundamental included, 1 or more.
 * @tparam T Scalar type, float or double.
 */
template<size_t K, typename T = float>
class HarmonicAnalyzer {
public:
    static_assert(K >= 1, "HarmonicAnalyzer needs at least the fundamental (K >= 1)");

    /** @brief Constructs an analyzer without a fundamental: every harmonic reads the 0 Hz level over blocks of one sample. */
    constexpr HarmonicAnalyzer() = default;

    /**
     * @brief Constructs the analyzer from the fundamental frequency, the sample period, and the block size.
     *
     * An argument out of its range leaves the analyzer inert: push() never completes a block.
     *
     * @param fundamental Fundamental frequency [Hz], ≥ 0 and below the Nyquist frequency 1/(2·Ts)
     * @param Ts          Sample period [s], finite and positive
     * @param block_size  Samples per block, N ≥ 1
     */
    constexpr HarmonicAnalyzer(T fundamental, T Ts, size_t block_size) {
        for (size_t h = 0; h < K; ++h) {
            bins_[h] = Goertzel<T>(fundamental * static_cast<T>(h + 1), Ts, block_size);
        }
    }

    /** @brief Adds one sample to every harmonic, and returns true when it completes a block. */
    constexpr bool push(T x) {
        // Every live bin shares the block length, so the fundamental's flag is the
        // block flag (a harmonic at/above Nyquist is inert and never completes).
        const bool done = bins_[0].push(x);
        for (size_t h = 1; h < K; ++h) {
            (void)bins_[h].push(x);
        }
        return done;
    }

    /** @brief Returns the peak amplitude of a harmonic, in the signal's units: 1 is the fundamental, and 0 is returned for 0 or above K. */
    [[nodiscard]] constexpr T amplitude(size_t harmonic) const {
        if (harmonic < 1 || harmonic > K) {
            return T{0};
        }
        return bins_[harmonic - 1].amplitude();
    }

    /** @brief Returns the phase of a harmonic [rad], as Goertzel::phase(): 1 is the fundamental, and 0 is returned for 0 or above K. */
    [[nodiscard]] constexpr T phase(size_t harmonic) const {
        if (harmonic < 1 || harmonic > K) {
            return T{0};
        }
        return bins_[harmonic - 1].phase();
    }

    /** @brief Returns the RMS of the fundamental alone, A₁/√2. */
    [[nodiscard]] constexpr T fundamental_rms() const { return bins_[0].amplitude() / damp::numbers::sqrt2_v<T>; }

    /** @brief Returns the RMS of the K harmonics together, √(A₁² + … + A_K²)/√2: the signal's, but for its DC level and anything between or above them. */
    [[nodiscard]] constexpr T rms() const { return detail::plain_hypot(fundamental_rms(), total_harmonic_rms()); }

    /** @brief Returns the RMS of the harmonics above the fundamental together, √(A₂² + … + A_K²)/√2. */
    [[nodiscard]] constexpr T total_harmonic_rms() const {
        T sum_sq = T{0};
        for (size_t h = 1; h < K; ++h) {
            const T a = bins_[h].amplitude();
            sum_sq += a * a;
        }
        return damp::sqrt(sum_sq) / damp::numbers::sqrt2_v<T>;
    }

    /** @brief Returns the total harmonic distortion, √(A₂² + … + A_K²)/A₁, as a ratio, or 0 when the fundamental is 0. */
    [[nodiscard]] constexpr T thd() const {
        const T fundamental = bins_[0].amplitude();
        if (!(fundamental > T{0})) {
            return T{0};
        }
        return (total_harmonic_rms() * damp::numbers::sqrt2_v<T>) / fundamental;
    }

    /** @brief Returns true from the sample that completes a block until the next push(). */
    [[nodiscard]] constexpr bool complete() const { return bins_[0].complete(); }

    /** @brief Discards the block in progress and the last results. */
    constexpr void reset() {
        for (size_t h = 0; h < K; ++h) {
            bins_[h].reset();
        }
    }

private:
    damp::array<Goertzel<T>, K> bins_{};
};

} // namespace damp

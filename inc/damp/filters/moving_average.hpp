// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file moving_average.hpp
 * @brief Averages a signal over a sliding window: MovingAverage, and comb_notch_window for the window that
 *        removes a ripple and its harmonics.
 */


#include "damp/backend.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/math/math.hpp"

namespace damp {
/**
 * @brief Returns the MovingAverage window that removes a ripple and all its harmonics.
 *
 * An average over N samples has a gain of 1 at DC and 0 at every multiple of 1/(N·Ts). The window
 * N = 1/(f·Ts), rounded to the nearest whole number, puts the first null on the ripple's frequency f. The
 * null is exact where 1/(f·Ts) is a whole number.
 *
 * The DC bus of a rectifier is an example. Its ripple is at twice the line frequency and the multiples of
 * that, so `comb_notch_window(2 * f_line, Ts)` removes the ripple and keeps the average.
 *
 * @tparam T Scalar type
 * @param notch_frequency The lowest frequency to remove [Hz]
 * @param Ts         The sample time [s]
 * @return The window N, 1 or more; 0 where notch_frequency or Ts is not finite and positive, notch_frequency·Ts is
 *         not below 1, or N would be 2³¹ or more.
 */
template<typename T>
[[nodiscard]] constexpr size_t comb_notch_window(T notch_frequency, T Ts) {
    const T cycles = notch_frequency * Ts; // f_notch / fs
    if (!damp::finite_positive(notch_frequency) || !damp::finite_positive(Ts) || !(cycles > T{0}) || !(cycles < T{1})) {
        return 0;
    }
    const T n = (T{1} / cycles) + static_cast<T>(0.5);
    if (!(n < static_cast<T>(size_t{1} << 31U))) {
        return 0; // no window that long; the cast would overflow
    }
    return static_cast<size_t>(n); // round to nearest
}

/**
 * @ingroup filters
 * @brief Averages the last N samples, which smooths a signal and removes a ripple with its harmonics.
 *
 * Call `step(x)` once per sample period. The gain is 1 at DC and 0 at every multiple of 1/(N·Ts), so a
 * window as long as a ripple's period removes the ripple and all its harmonics, and keeps the average.
 * `comb_notch_window` returns that window. The filter delays the signal by (N − 1)/2 samples.
 *
 * @code
 * constexpr double kTs = 1.0 / 12000.0;
 * MovingAverage<128> average{comb_notch_window(120.0, kTs)}; // 100 samples: nulls 120 Hz, 240 Hz, ...
 * float v_dc = average.step(v_bus);                          // once per sample
 * @endcode
 *
 * The window is MaxN samples, unless the constructor or set_window makes it shorter. A longer one is
 * clamped to MaxN, which moves the nulls, so make MaxN large enough for it. The window starts full of
 * zeros, so the output rises to the signal over the first N samples.
 *
 * A tick adds the newest sample to a running sum and subtracts the oldest. Once every N ticks it adds up
 * the whole window instead, so that rounding errors do not accumulate.
 *
 * @note The tick does not test its input. After a sample that is not finite, the output is NaN for up to
 *       2N − 1 ticks, or until reset(). Check the readings before the filter, with damp::isfinite.
 *
 * @tparam MaxN The longest window it can have.
 * @tparam T    Scalar type, float or double.
 */
template<size_t MaxN, typename T = float>
class MovingAverage {
public:
    static_assert(MaxN >= 1, "MovingAverage needs MaxN >= 1");

    /** @brief Constructs a filter with a window of MaxN samples. */
    constexpr MovingAverage() = default;

    /** @brief Constructs a filter with a window of the given number of samples, clamped to 1 to MaxN. */
    constexpr explicit MovingAverage(size_t window) { set_window(window); }

    /** @brief Sets the length of the window, clamped to 1 to MaxN samples, and clears the samples held. */
    constexpr void set_window(size_t window) {
        n_ = damp::clamp(window, size_t{1}, MaxN);
        inv_n_ = T{1} / static_cast<T>(n_);
        reset();
    }

    /** @brief Adds one sample to the window and returns the average. */
    constexpr T step(T x) {
        const T old = buffer_[write_];
        buffer_[write_] = x;
        write_ = detail::ring_next(write_, n_ - 1);
        if (write_ == 0) {
            // Exact resum once per full window bounds float round-off drift to a
            // single window. Plain sum (stable under -ffast-math);
            // O(N) here is amortized O(1) and the WCET is O(N) either way.
            T s = T{0};
            for (size_t i = 0; i < n_; ++i) {
                s += buffer_[i];
            }
            sum_ = s;
        } else {
            sum_ += x - old;
        }
        return sum_ * inv_n_;
    }

    /** @brief Clears the samples held and keeps the length of the window. */
    constexpr void reset() {
        buffer_ = {};
        sum_ = T{0};
        write_ = 0;
    }

    /** @brief Returns the length of the window, in samples. */
    [[nodiscard]] constexpr size_t window() const { return n_; }

private:
    damp::array<T, MaxN> buffer_{};
    T                    sum_{T{0}};
    T                    inv_n_{T{1} / static_cast<T>(MaxN)}; ///< 1/N, formed when the window is set
    size_t               n_{MaxN};                            ///< active window length
    size_t               write_{0};
};
} // namespace damp

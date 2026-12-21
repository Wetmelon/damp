// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file median.hpp
 * @brief Removes spikes with the median of a sliding window: MedianFilter.
 */


#include "damp/backend.hpp"
#include "damp/filters/detail/ring.hpp"

namespace damp {
/**
 * @brief Removes spikes from a signal by taking the median of its last N samples.
 *
 * Call `step(x)` once per sample period. A burst of bad samples shorter than half the window does not reach
 * the output, where a moving average would spread it over N samples. A step in the signal stays a step,
 * (N − 1)/2 samples later for an odd N. Use it on ADC and encoder glitches and on range-finder dropouts.
 *
 * @code
 * MedianFilter<5> despike;
 * float clean = despike.step(sample); // once per sample
 * @endcode
 *
 * The window is MaxN samples, unless the constructor or set_window makes it shorter. Until it has filled,
 * the median is over the samples so far. An even window returns the mean of its two middle samples.
 *
 * Each tick sorts a copy of the window by insertion, so its time grows as N² in the worst case. Keep the
 * window short: 3 to 9 samples remove most spikes.
 *
 * @note The tick does not test its input. A NaN has no place in the order, so the output is not reliable
 *       while the window holds one. Check the readings before the filter, with damp::isfinite.
 *
 * @tparam MaxN The longest window it can have.
 * @tparam T    Scalar type, float or double.
 */
template<size_t MaxN, typename T = float>
class MedianFilter {
public:
    static_assert(MaxN >= 1, "MedianFilter needs MaxN >= 1");

    /** @brief Constructs a filter with a window of MaxN samples. */
    constexpr MedianFilter() = default;

    /** @brief Constructs a filter with a window of the given number of samples, clamped to 1 to MaxN. */
    constexpr explicit MedianFilter(size_t window) { set_window(window); }

    /** @brief Sets the length of the window, clamped to 1 to MaxN samples, and clears the samples held. */
    constexpr void set_window(size_t window) {
        n_ = damp::clamp(window, size_t{1}, MaxN);
        reset();
    }

    /** @brief Adds one sample to the window and returns the median. */
    constexpr T step(T x) {
        buffer_[write_] = x;
        write_ = detail::ring_next(write_, n_ - 1);
        if (count_ < n_) {
            ++count_;
        }

        // Insertion-sort a copy of the valid samples (n_ is small).
        damp::array<T, MaxN> s{};
        for (size_t i = 0; i < count_; ++i) {
            s[i] = buffer_[i];
        }
        for (size_t i = 1; i < count_; ++i) {
            const T key = s[i];
            size_t  j = i;
            while (j > 0 && s[j - 1] > key) {
                s[j] = s[j - 1];
                --j;
            }
            s[j] = key;
        }

        const size_t mid = count_ / 2;
        if (count_ % 2 == 0) {
            return (s[mid - 1] + s[mid]) / T{2}; // even window: mean of the two middle
        }
        return s[mid];
    }

    /** @brief Clears the samples held and keeps the length of the window. */
    constexpr void reset() {
        buffer_ = {};
        write_ = 0;
        count_ = 0;
    }

    /** @brief Returns the length of the window, in samples. */
    [[nodiscard]] constexpr size_t window() const { return n_; }

private:
    damp::array<T, MaxN> buffer_{};
    size_t               n_{MaxN};  ///< active window length
    size_t               write_{0}; ///< ring write position
    size_t               count_{0}; ///< samples seen so far (≤ n_)
};
} // namespace damp

// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file delay.hpp
 * @brief Delays a signal by a whole number of samples: Delay.
 */


#include "damp/backend.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/systems/detail/delay_split.hpp" // split_delay

namespace damp {
/**
 * @brief Delays a signal by a whole number of samples.
 *
 * Call `step(x)` once per sample period. It returns the input of delay_samples() ticks ago, and 0 until
 * that many have passed. The delay is 1 sample, or 0 with a MaxDelay of 1, until set_delay changes it.
 *
 * @code
 * constexpr double kTs = 1e-3;
 * Delay<16> line;                      // up to 15 samples
 * if (!line.set_delay(3e-3, kTs)) { }  // 3 samples; refused past 15: nothing changed
 * float delayed = line.step(x);        // once per sample
 * @endcode
 *
 * The longest delay is MaxDelay − 1 samples, because the buffer also holds the newest one. Make MaxDelay
 * one more than the longest delay you need.
 *
 * It delays a signal in the firmware. For a delay in the plant, give the law's design an `InputDelay` or
 * an `OutputDelay`. For a fraction of a sample, use `fractional_delay`, a Thiran all-pass.
 *
 * @tparam MaxDelay The length of the buffer, 1 or more. With 1, the delay is 0.
 * @tparam T        Scalar type, float or double.
 */
template<size_t MaxDelay, typename T = float>
class Delay {
    static_assert(MaxDelay >= 1, "Delay needs MaxDelay >= 1");

private:
    damp::array<T, MaxDelay> buffer_{};                            ///< Circular buffer for delayed samples
    size_t                   write_idx_{0};                        ///< Current write position
    size_t                   delay_samples_{MaxDelay > 1 ? 1 : 0}; ///< Number of samples to delay (≤ MaxDelay−1)

public:
    /**
     * @brief Sets the delay in samples.
     *
     * The samples held stay, so the next output is the input from the new delay ago.
     *
     * @param samples The delay, 0 to MaxDelay − 1 samples.
     * @return True when it is set. False, with nothing changed, for a delay past MaxDelay − 1 samples.
     */
    [[nodiscard]] constexpr bool set_delay(size_t samples) {
        if (samples > MaxDelay - 1) { // MaxDelay makes read_idx == write_idx (zero delay after write)
            return false;
        }
        delay_samples_ = samples;
        return true;
    }

    /**
     * @brief Sets the delay from a time, which must be a whole number of samples.
     *
     * A delay within 16·eps·max(seconds, Ts) of a whole number of samples is that number, as for the θ of an
     * `InputDelay`: 0.003 s at 1 kHz is 3 samples. Any other delay is refused, never rounded. The samples held
     * stay.
     *
     * @param seconds The delay [s].
     * @param Ts      The sample time [s], finite and positive.
     * @return True when it is set. False, with nothing changed, for a delay that is not a whole number of
     *         samples, is negative, not finite or past MaxDelay − 1 samples, or for a Ts that is not finite
     *         and positive.
     */
    template<typename S>
        requires damp::floating_point<S>
    [[nodiscard]] constexpr bool set_delay(S seconds, S Ts) {
        const auto split = detail::split_delay(seconds, Ts, MaxDelay - 1);
        return split && !(split->fraction > S{0}) && set_delay(split->whole);
    }

    /**
     * @brief Stores one sample and returns the one from delay_samples() ticks ago.
     *
     * It returns 0 until that many samples have passed. A delay of 0 returns the input.
     */
    constexpr T step(T input) {
        // Store current input
        buffer_[write_idx_] = input;

        // The sample delay_samples_ ticks back, then the next slot: a compare and a wrap each, no division
        const T output = buffer_[detail::ring_back(write_idx_, delay_samples_, MaxDelay - 1)];
        write_idx_ = detail::ring_next(write_idx_, MaxDelay - 1);
        return output;
    }

    /** @brief Clears the samples held and keeps the delay. */
    constexpr void reset() {
        buffer_ = {};
        write_idx_ = 0;
    }

    /** @brief Returns the delay in force, in samples. */
    [[nodiscard]] constexpr size_t delay_samples() const { return delay_samples_; }
};
} // namespace damp

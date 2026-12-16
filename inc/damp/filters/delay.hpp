// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file delay.hpp
 * @brief Discrete-time delay buffer runtime
 */


#include "damp/backend.hpp"
#include "damp/filters/detail/ring.hpp"
#include "damp/systems/detail/delay_split.hpp" // split_delay

namespace damp {
/**
 * @brief Discrete-time delay buffer
 *
 * Circular buffer of capacity @p MaxDelay. Realizable delay is
 * @f$ 0 \le d \le \texttt{MaxDelay}-1 @f$ samples: @f$ d = \texttt{MaxDelay} @f$
 * collides read and write indices and is clamped down. Prefer sizing
 * @p MaxDelay as one more than the largest delay you need.
 *
 * It is a primitive with no design: its one setting is the delay, 1 sample until set_delay(samples)
 * or set_delay(seconds, Ts) changes it. The samples held stay, so the next output is the one from
 * the new delay ago; reset() clears them.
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
     * @brief Set the delay to @p samples, the samples held kept
     * @return false, nothing changed, past MaxDelay − 1 samples
     */
    [[nodiscard]] constexpr bool set_delay(size_t samples) {
        if (samples > MaxDelay - 1) { // MaxDelay makes read_idx == write_idx (zero delay after write)
            return false;
        }
        delay_samples_ = samples;
        return true;
    }

    /**
     * @brief Set the delay from a time, the samples held kept: @p seconds at the sample time @p Ts, a
     *        whole number of samples
     *
     * A delay within 16·eps·max(θ, Ts) of a whole number of samples is that number, as an
     * InputDelay's θ is read (0.003 s at 1 kHz is 3 samples). A fractional delay is refused, never
     * rounded: a fraction of a sample is a fractional_delay's (Thiran) or an InputDelay's.
     *
     * @return false, nothing changed, for a delay that is not a whole number of samples, negative,
     *         not finite or past MaxDelay − 1 samples, or a Ts that is not finite and positive
     */
    template<typename S>
        requires damp::floating_point<S>
    [[nodiscard]] constexpr bool set_delay(S seconds, S Ts) {
        const auto split = detail::split_delay(seconds, Ts, MaxDelay - 1);
        return split && !(split->fraction > S{0}) && set_delay(split->whole);
    }

    /**
     * @brief Process input sample and return delayed output
     * @param input Current input sample
     * @return Sample from @c delay_samples ticks ago (zero before that many inputs;
     *         a 0-sample delay returns @p input)
     */
    constexpr T step(T input) {
        // Store current input
        buffer_[write_idx_] = input;

        // The sample delay_samples_ ticks back, then the next slot: a compare and a wrap each, no division
        const T output = buffer_[detail::ring_back(write_idx_, delay_samples_, MaxDelay - 1)];
        write_idx_ = detail::ring_next(write_idx_, MaxDelay - 1);
        return output;
    }

    /**
     * @brief Clear the buffer, the delay kept
     */
    constexpr void reset() {
        buffer_ = {};
        write_idx_ = 0;
    }

    /** @brief The delay in force, in samples (SmithPredictor::delay_samples() reads its own the same way). */
    [[nodiscard]] constexpr size_t delay_samples() const { return delay_samples_; }
};
} // namespace damp

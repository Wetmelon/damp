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
     * @brief Initialize delay buffer
     * @param delay_samples Samples of delay; clamped to [0, MaxDelay−1]
     */
    constexpr void init(size_t delay_samples) {
        // d == MaxDelay makes read_idx == write_idx (zero delay after write).
        constexpr size_t max_d = MaxDelay - 1;
        delay_samples_ = delay_samples > max_d ? max_d : delay_samples;
        reset();
    }

    /**
     * @brief Initialize the delay from a time: @p seconds at the sample time @p Ts, a whole number
     *        of samples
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
    [[nodiscard]] constexpr bool init(S seconds, S Ts) {
        const auto split = detail::split_delay(seconds, Ts, MaxDelay - 1);
        if (!split || split->fraction > S{0}) {
            return false;
        }
        init(split->whole);
        return true;
    }

    /**
     * @brief Process input sample and return delayed output
     * @param input Current input sample
     * @return Sample from @c delay_samples ticks ago (zero before that many inputs;
     *         a 0-sample delay returns @p input)
     */
    constexpr T operator()(T input) {
        // Store current input
        buffer_[write_idx_] = input;

        // The sample delay_samples_ ticks back, then the next slot: a compare and a wrap each, no division
        const T output = buffer_[detail::ring_back(write_idx_, delay_samples_, MaxDelay - 1)];
        write_idx_ = detail::ring_next(write_idx_, MaxDelay - 1);
        return output;
    }

    /**
     * @brief Reset delay buffer to zero
     */
    constexpr void reset() {
        buffer_ = {};
        write_idx_ = 0;
    }

    /** @brief The delay in force, in samples (SmithPredictor::delay_samples() reads its own the same way). */
    [[nodiscard]] constexpr size_t delay_samples() const { return delay_samples_; }
};
} // namespace damp

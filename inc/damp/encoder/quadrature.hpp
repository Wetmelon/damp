// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/quadrature.hpp
 * @brief Decodes the A and B channels of an incremental encoder into a position, and takes the
 *        difference of two counter readings across a wrap.
 *
 * These blocks turn an encoder's signals into a position, exact over any number of turns.
 * Which one for which sensor:
 * - an incremental (A/B) encoder on a hardware timer in encoder mode: read the timer each
 *   tick, and `wrapped_delta` gives the counts moved across the timer's wrap; on two
 *   GPIO pins: `QuadratureDecoder`;
 * - a resolver, a sin/cos encoder, or a sin/cos scale: `decode_sincos` for the phase in
 *   the period, then `combine_quadrature` with a hardware counter for the period, or a
 *   `PhaseUnwrapper` without one;
 * - a single-turn absolute encoder (a magnetic or an SPI one): `PhaseUnwrapper` counts
 *   the turns;
 * - readings that can be bad (a failed CRC, a glitch): `EncoderGate` drops them before
 *   they reach a tracker;
 * - a position with its scale, in turns, metres, or commutation angle: `AxisPosition`.
 *
 * The result is a measurement. `EncoderTracker` turns it into a smooth position and a
 * speed between readings. Every block is `constexpr` and allocation-free.
 *
 * @par Example
 * @code
 * // A 2000-line encoder on a 16-bit hardware timer, 8000 counts a turn, read every tick
 * constexpr double                kTs = 1e-4; // [s]
 * static constinit EncoderTracker tracker{design::encoder_tracker({.natural_frequency = 500.0}, kTs).as<float>()};
 * uint16_t                        last_count = 0;
 * int64_t                         counts = 0;
 *
 * float speed_rpm(uint16_t timer_count) { // each tick
 *     counts += wrapped_delta(last_count, timer_count); // right across the timer's wrap
 *     last_count = timer_count;
 *     tracker.predict(static_cast<float>(kTs));
 *     tracker.update(SplitReal<float>{counts, 0.0f}, static_cast<float>(kTs));
 *     return tracker.omega() * 60.0f / 8000.0f; // counts/s → rpm
 * }
 * @endcode
 *
 * @see EncoderTracker, TurnPhase
 */


#include "damp/backend.hpp"

namespace damp {

/**
 * @brief Computes the signed difference between two readings of an unsigned counter, correct when the
 *        counter wraps between them.
 *
 * `curr − prev` is taken in modular (unsigned) arithmetic and read as signed, so a counter that rolls
 * over gives the small signed difference and no jump. It is right while the true motion between the two
 * readings is less than half the counter's range.
 *
 * @tparam U Unsigned counter type, such as `uint16_t` or `uint32_t`.
 * @param prev Previous reading.
 * @param curr Current reading.
 * @return The change from the previous reading to the current one, in the signed type of the same width.
 */
template<typename U>
[[nodiscard]] constexpr damp::make_signed_t<U> wrapped_delta(U prev, U curr) {
    static_assert(damp::is_unsigned_v<U>, "wrapped_delta requires an unsigned counter type");
    return static_cast<damp::make_signed_t<U>>(static_cast<U>(curr - prev));
}

/** @brief Selects how many edges of the A and B channels a decoder counts per cycle. */
enum class QuadMode {
    X1, ///< One count per cycle, on one edge of A.
    X2, ///< Two counts per cycle, on both edges of A.
    X4, ///< Four counts per cycle, on every edge of A and B (full resolution).
};

/**
 * @brief Decodes the A and B channels of an incremental encoder into a signed position, in software.
 *
 * Call `update` with the levels of A and B at every sample, often enough that at most one of them changes
 * between two samples. B leading A (AB: 00, 01, 11, 10) counts up, and A leading B counts down. Swap the
 * two arguments to reverse the direction. A transition where both channels change is a missed sample, and
 * is ignored.
 *
 * The position is an `int32_t` and wraps modulo 2³², without signed overflow. Take its rate with
 * `wrapped_delta`, or the position and speed of a shaft with EncoderTracker. The count is exact, so
 * `update` returns the position and there is no `last_status()`.
 *
 * In mode X1 a forward step counts on the rising edge of A and a reverse step on its falling edge. These
 * are the same physical edge, so a shaft that dithers across it accumulates no counts.
 *
 * @code
 * QuadratureDecoder dec{QuadMode::X4};
 * // each sample:
 * dec.update(a_pin, b_pin);
 * int32_t pos = dec.position();
 * @endcode
 */
class QuadratureDecoder {
public:
    /** @brief Constructs a decoder in mode X4, at position 0. */
    constexpr QuadratureDecoder() = default;
    /** @brief Constructs a decoder in the given mode, at position 0. */
    constexpr explicit QuadratureDecoder(QuadMode mode) : mode_(mode) {}

    /**
     * @brief Takes one sample of the A and B channels and returns the new position.
     *
     * The first sample after construction or `reset()` counts nothing: it gives the levels that the next one
     * is compared with.
     */
    constexpr int32_t update(bool a, bool b) {
        const uint8_t state = static_cast<uint8_t>((static_cast<uint8_t>(a) << 1) | static_cast<uint8_t>(b));
        // Transition index: (previous << 2) | current, into a table of {-1, 0, +1} (0 for
        // no change, for an invalid double transition, and for the first sample).
        const uint8_t idx = static_cast<uint8_t>((prev_ << 2) | state);
        const int8_t  step = kTransition[idx];

        const bool a_changed = ((prev_ ^ state) & 0b10) != 0;
        const bool a_rising = a_changed && (state & 0b10) != 0;
        bool       count = false;
        switch (mode_) {
            case QuadMode::X4:
                count = true;
                break;
            case QuadMode::X2:
                count = a_changed; // only transitions of A (the high bit)
                break;
            case QuadMode::X1:
                // One count per cycle at the same physical A edge in either
                // direction: forward on its rise, reverse on its fall.
                count = a_changed && ((step > 0) == a_rising);
                break;
        }
        if (count) {
            // Modular add in uint32 (well-defined wrap; int32 += would be UB at the limit).
            position_ = static_cast<int32_t>(static_cast<uint32_t>(position_) + static_cast<uint32_t>(static_cast<int32_t>(step)));
        }
        prev_ = state;
        return position_;
    }

    /** @brief Sets the position to 0 when the index (zero) mark `z` is true. */
    constexpr void index(bool z) {
        if (z) {
            position_ = 0;
        }
    }

    /** @brief Returns the position, in counts of the mode. */
    [[nodiscard]] constexpr int32_t position() const { return position_; }

    /** @brief Sets the position to 0 and forgets the levels of A and B: the next sample counts nothing. */
    constexpr void reset() {
        position_ = 0;
        prev_ = kNoSample;
    }

private:
    static constexpr uint8_t kNoSample = 4; ///< prev_ before the first sample: past the four levels, so its row of the table counts nothing

    // Quadrature transition table indexed by (prev<<2 | curr); +1 forward,
    // -1 reverse, 0 for no movement or an illegal (both-bits) transition. The last row is kNoSample's.
    static constexpr damp::array<int8_t, 20> kTransition{
        0, +1, -1, 0,
        -1, 0, 0, +1,
        +1, 0, 0, -1,
        0, -1, +1, 0,
        0, 0, 0, 0
    };

    QuadMode mode_{QuadMode::X4};
    uint8_t  prev_{kNoSample};
    int32_t  position_{0};
};

} // namespace damp

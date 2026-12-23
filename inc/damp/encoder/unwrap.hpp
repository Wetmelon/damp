// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/unwrap.hpp
 * @brief Unwraps the readings of a single-turn or single-period absolute sensor into an exact position
 *        over any number of periods.
 *
 * An absolute angle sensor (magnetic encoder, resolver, sin/cos) reports a value that
 * wraps every period, and the difference of two readings across the wrap is a full-scale jump.
 * PhaseUnwrapper folds each per-sample change onto the shortest arc and
 * keeps the result as a SplitReal, so it stays exact however many periods accumulate.
 * Feed it the phase as a fraction of a period: divide radians by 2π, a raw single-turn
 * count by the counts per turn, or give an n-bit count as a TurnPhase.
 *
 * @see wrapped_delta, which takes the difference of two integer counts.
 */

#include "damp/math/math.hpp"       // damp::wrap
#include "damp/math/split_real.hpp" // SplitReal
#include "damp/math/turns.hpp"      // TurnPhase

namespace damp {

/**
 * @brief Counts whole periods from successive phase readings, without a hardware counter.
 *
 * Each `update` takes the shortest step from the previous phase and adds it to the position, which is a
 * SplitReal, exact over any number of periods. The count is right only while the axis moves less than half
 * a period between samples. Use it for a resolver or a single-turn encoder, whose period is a whole turn,
 * and `combine_quadrature` for an encoder or a scale with many periods.
 *
 * The phase is a fraction of a period: divide an angle in radians by 2π, or a single-turn count by the
 * counts per turn, or give an n-bit count as a TurnPhase. Every reading is taken as it is, and there is
 * no `last_status()`. Check the readings first (EncoderGate): a bad one can be counted as a turn.
 *
 * @code
 * PhaseUnwrapper<float> unwrap{};
 * // each reading of an encoder of kCountsPerTurn counts:
 * const SplitReal<float> turns = unwrap.update(static_cast<float>(raw) / kCountsPerTurn);
 * @endcode
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class PhaseUnwrapper {
public:
    /** @brief Constructs an unwrapper at position 0. */
    constexpr PhaseUnwrapper() noexcept = default;

    /** @brief Constructs an unwrapper at a known absolute position, such as one after homing. */
    constexpr explicit PhaseUnwrapper(SplitReal<T> start) noexcept : pos_(start) {}

    /**
     * @brief Advances by the shortest step to the phase `frac` [periods] and returns the position.
     *
     * Any representative of the phase gives the same position, to rounding: 0.75 is the phase −0.25.
     * A phase that is not finite holds the position.
     */
    constexpr SplitReal<T> update(T frac) {
        if (!damp::isfinite(frac)) {
            return pos_;
        }
        constexpr T half = static_cast<T>(0.5);
        pos_ += damp::wrap(frac - pos_.frac, -half, half);
        return pos_;
    }

    /**
     * @brief Advances by the shortest step to the angle `phase` and returns the position.
     *
     * The reading of an n-bit encoder is `TurnPhase<T>::from_count(raw << (32 - n))`.
     */
    constexpr SplitReal<T> update(TurnPhase<T> phase) { return update(phase.turns()); }

    /** @brief Returns the position, in periods. */
    [[nodiscard]] constexpr SplitReal<T> position() const { return pos_; }

    /** @brief Sets the position to 0. */
    constexpr void reset() { pos_ = {}; }

    /** @brief Sets the position to `start`: false, with nothing changed, for one that is not finite. */
    [[nodiscard]] constexpr bool reset(SplitReal<T> start) {
        if (!damp::isfinite(start.frac)) {
            return false;
        }
        pos_ = start;
        return true;
    }

private:
    SplitReal<T> pos_{};
};

} // namespace damp

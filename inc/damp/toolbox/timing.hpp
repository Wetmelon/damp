// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/timing.hpp
 * @brief Provides non-blocking software timers: a stopwatch, a one-shot timeout, and a periodic trigger.
 *
 * They answer "how long since", "has it been N ticks yet", and "do this every N ticks"
 * without blocking. Each takes the elapsed amount `dt` per call, so it does not depend
 * on a clock source, and each is `constexpr` and allocation-free.
 *
 * The time type `T` defaults to `uint32_t`, a free-running tick or millisecond
 * counter, but any arithmetic type works; use `float` or `double` for `dt` in seconds.
 *
 * The IEC 61131-3 `TON`, `TOF`, and `TP` timers in `iec61131.hpp` suit ladder-style
 * logic; these suit general scheduling.
 *
 * @see iec61131.hpp for the standard PLC timers.
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp {

namespace detail {

/**
 * @brief Slack for comparing an accumulated time against a preset
 *
 * A floating-point sum of n steps of dt misses n·dt by up to O(n·eps) — 0.1
 * summed eight times is 0.7999999999999999, not 0.8 — so an exact
 * `elapsed >= preset` test fires a tick late. The slack √eps·|preset| absorbs
 * that drift for any practical tick count while staying far below one tick.
 * Integral time types count exactly and get zero slack.
 */
template<typename T>
[[nodiscard]] constexpr T timer_slack(T preset) {
    if constexpr (damp::is_floating_point_v<T>) {
        return damp::sqrt(eps<T>()) * damp::abs(preset);
    } else {
        return T{0};
    }
}

/** @brief A period that fires: > 0, and finite for a floating time type (by the bit test, so a NaN never fires under -ffast-math). */
template<typename T>
[[nodiscard]] constexpr bool timer_period_valid(T period) {
    if constexpr (damp::is_floating_point_v<T>) {
        return damp::finite_positive(period);
    } else {
        return period > T{0};
    }
}

/** @brief True once @p elapsed has reached @p preset (up to the accumulation slack). */
template<typename T>
[[nodiscard]] constexpr bool timer_reached(T elapsed, T preset) {
    return elapsed >= preset - timer_slack(preset);
}

/**
 * @brief Advance @p elapsed by @p dt toward @p preset, saturating exactly at it
 *
 * Overflow-safe for unsigned/integral time types (never forms elapsed + dt past
 * the preset) and snaps a floating sum within the slack onto @p preset, so the
 * caller's `elapsed >= preset` check is exact. Assumes `elapsed ≤ preset`.
 */
template<typename T>
[[nodiscard]] constexpr T timer_advance(T elapsed, T dt, T preset) {
    if (!(elapsed < preset) || dt >= (preset - elapsed) - timer_slack(preset)) {
        return preset;
    }
    return elapsed + dt;
}

} // namespace detail

/**
 * @brief Accumulates elapsed time and reports the total since the last reset.
 *
 * It adds `dt` on each @ref tick; call @ref reset when you start timing something.
 * With the default `uint32_t` the total wraps modulo 2³² like a hardware tick
 * counter, so reset it, or take wrapped differences, for spans longer than the
 * counter range.
 *
 * @tparam T Time/count type (default: uint32_t)
 */
template<typename T = uint32_t>
class Stopwatch {
public:
    /** @brief Constructs a stopwatch at 0. */
    constexpr Stopwatch() = default;

    /** @brief Advances the clock by @p dt and returns the new elapsed total. */
    constexpr T tick(T dt) {
        elapsed_ += dt;
        return elapsed_;
    }

    /** @brief Returns the elapsed total. */
    [[nodiscard]] constexpr T elapsed() const { return elapsed_; }

    /** @brief Sets the elapsed total to @p t0 (0 by default). */
    constexpr void reset(T t0 = T{0}) { elapsed_ = t0; }

private:
    T elapsed_{0};
};

/**
 * @brief Expires once a duration of time has elapsed.
 *
 * It counts elapsed time toward @ref duration and reports @ref expired once the
 * duration is reached. The accumulator saturates at `duration`. Re-arm it with
 * @ref reset.
 *
 * @code
 * Timeout<> comms{50};          // 50 ticks (e.g. ms); or Timeout<float>{0.050f} for seconds
 * // each tick:
 * if (comms.tick(dt)) { enter_comms_fault(); }
 * if (rx_ok) { comms.reset(); }
 * @endcode
 *
 * @tparam T Time/count type (default: uint32_t)
 */
template<typename T = uint32_t>
class Timeout {
public:
    T duration{0}; ///< Time until expiry, in `dt` units (ticks or seconds).

    /** @brief Constructs a timeout with a duration of 0, which is expired. */
    constexpr Timeout() = default;
    /** @brief Constructs a timeout with the given duration, in the units of dt. */
    constexpr explicit Timeout(T duration_) : duration(duration_) {}

    /** @brief Advances by @p dt and returns true if the timeout has expired. */
    constexpr bool tick(T dt) {
        elapsed_ = detail::timer_advance(elapsed_, dt, duration); // saturates at duration, overflow-safe
        return expired();
    }

    /** @brief Returns true if the duration has elapsed. */
    [[nodiscard]] constexpr bool expired() const { return elapsed_ >= duration; }
    /** @brief Returns the time left until expiry, 0 once expired. */
    [[nodiscard]] constexpr T remaining() const {
        return elapsed_ >= duration ? T{0} : duration - elapsed_;
    }

    /** @brief Restarts the count from 0. */
    constexpr void reset() { elapsed_ = T{0}; }

private:
    T elapsed_{0};
};

/**
 * @brief Fires once per elapsed period.
 *
 * Feed it `dt` and it returns `true` on the ticks where a full @ref period has
 * elapsed, carrying the remainder forward so the average rate has no drift. If a single `dt` spans several periods it fires
 * once and carries at most one period, so it fires once more on the next call
 * and drops the rest of the backlog (a stall does not replay a burst of fires);
 * the stored phase stays bounded by one period. An integral phase saturates
 * instead of wrapping. A @ref period that is not positive, or not finite, never fires.
 *
 * @code
 * Periodic<> telemetry{100};       // every 100 ticks; or Periodic<float>{0.1f} for 10 Hz
 * if (telemetry(dt)) { send_telemetry(); }
 * @endcode
 *
 * @tparam T Time/count type (default: uint32_t)
 */
template<typename T = uint32_t>
class Periodic {
public:
    T period{0}; ///< Trigger interval, in `dt` units (ticks or seconds). Must be > 0 to fire.

    /** @brief Constructs a trigger with a period of 0, which never fires. */
    constexpr Periodic() = default;
    /** @brief Constructs a trigger with the given period, in the units of dt. */
    constexpr explicit Periodic(T period_) : period(period_) {}

    /** @brief Advances by @p dt and returns true once per elapsed period (never when the period is not positive or not finite). */
    constexpr bool operator()(T dt) {
        if (!detail::timer_period_valid(period)) {
            return false;
        }
        if (damp::is_integral_v<T> && phase_ > T{0} && dt > damp::numeric_limits<T>::max() - phase_) {
            phase_ = damp::numeric_limits<T>::max(); // saturate instead of wrapping (or signed overflow)
        } else {
            phase_ += dt;
        }
        if (detail::timer_reached(phase_, period)) {
            // Carry the remainder, at most one period; a within-slack shortfall
            // leaves a tiny negative phase rather than firing a tick late.
            phase_ -= period;
            if (phase_ > period) {
                phase_ = period;
            }
            return true;
        }
        return false;
    }

    /** @brief Restarts the period from 0. */
    constexpr void reset() { phase_ = T{0}; }

private:
    T phase_{0};
};

} // namespace damp

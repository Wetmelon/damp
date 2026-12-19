// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/logic.hpp
 * @brief Provides edge detectors, set and reset latches, on-delay, off-delay, and pulse timers, a debounce, a toggle, and an up/down counter as blocks whose call returns their output.
 *
 * These are the bits of logic around a control loop: which inputs are on, when a fault
 * counts, when a mode starts and stops. Which block for which job:
 * - a switch or a contact that bounces: `Debounce`;
 * - a fault that counts only once it has lasted (an over-temperature for 2 s):
 *   `OnDelayTimer`; a run signal held on after its input drops (a fan that runs on):
 *   `OffDelayTimer`; a pulse of fixed width on an edge: `PulseTimer`;
 * - an event on a change: `RisingEdge` and `FallingEdge`;
 * - a trip that stays until it is reset: `Latch`, set-dominant by default, or
 *   `ResetDominantLatch`, `Latch<Dominant::reset>`, where a reset wins;
 * - a push-button that turns a mode on and off: `Toggle`; a count of events: `Counter`;
 * - run a task every so often, time out, or measure a time: `Periodic`, `Timeout`, and
 *   `Stopwatch`.
 *
 * Each block's call returns its output, `debounce(in, dt)`, and keeps its state private
 * behind named accessors. The timers take the time since their last call, as the rest
 * of Damp does, so they hold their times at any tick rate and through jitter. The time
 * type is a template argument: `OnDelayTimer<float>` counts seconds, and
 * `OnDelayTimer<int>` with `dt = 1` counts ticks exactly. Each block is `constexpr` and
 * allocation-free.
 *
 * The `plc::` blocks (`plc::TON`, `plc::SR`, `plc::R_TRIG`, …) are names over these:
 * the same steps with IEC 61131-3's names and public members (`.Q`, `.ET`, `.PT`). Use
 * them to port ladder logic or structured text line for line, and these in new code.
 *
 * @par Example
 * @code
 * // An over-temperature trip: it counts after 2 s above 90 °C, and holds until a
 * // reset button's press, which needs 20 ms without bounce
 * constexpr float     kTs = 0.001f; // [s]
 * OnDelayTimer<float> too_hot_for{2.0f};
 * Debounce<float>     reset_button{0.02f};
 * RisingEdge          reset_pressed;
 * Latch<>             trip;
 *
 * bool tripped(float temp_c, bool reset_pin) { // each tick
 *     const bool hot = too_hot_for(temp_c > 90.0f, kTs);
 *     const bool reset = reset_pressed(reset_button(reset_pin, kTs));
 *     return trip(hot, reset); // set wins: a reset while hot does not clear it
 * }
 * @endcode
 *
 * @see Hysteresis, io::Button
 */

#include "damp/backend.hpp"
#include "damp/toolbox/timing.hpp" // detail::timer_advance

namespace damp {

/** @brief Names the input of a Latch that wins when both are true. */
enum class Dominant : uint8_t {
    reset, ///< Reset wins: q = ¬R ∧ (S ∨ q)
    set,   ///< Set wins, so a trip overrides a clear: q = S ∨ (q ∧ ¬R)
};

namespace detail {

// The steps of the edges, latches, and timers, written once: the blocks below keep their
// state private, and the plc:: blocks of iec61131.hpp keep it in IEC 61131-3's public
// members, and both run these.

/** @brief Returns true when @p x is true and @p prev was false, and stores @p x in @p prev. */
[[nodiscard]] constexpr bool rising_edge(bool& prev, bool x) {
    const bool edge = x && !prev;
    prev = x;
    return edge;
}

/** @brief Returns true when @p x is false and @p prev was true, and stores @p x in @p prev. */
[[nodiscard]] constexpr bool falling_edge(bool& prev, bool x) {
    const bool edge = prev && !x;
    prev = x;
    return edge;
}

/** @brief Returns a latch's next state from @p q, set dominant (q = S ∨ (q ∧ ¬R)) or reset dominant (q = ¬R ∧ (S ∨ q)), as @p D says. */
template<Dominant D>
[[nodiscard]] constexpr bool latch_step(bool q, bool set, bool reset) {
    if constexpr (D == Dominant::set) {
        return set || (q && !reset);
    } else {
        return !reset && (set || q);
    }
}

/** @brief Advances an on-delay by @p dt: @p out is true once @p in has been true for @p delay, and @p elapsed is that time, up to @p delay. */
template<typename T>
constexpr bool on_delay_step(bool in, T dt, T delay, T& elapsed, bool& out) {
    // Saturates at delay (overflow-safe for integral T, rounding-safe for floats), and
    // follows a delay changed while the input is true.
    elapsed = in ? timer_advance(elapsed, dt, delay) : T{0};
    out = in && (elapsed >= delay);
    return out;
}

/** @brief Advances an off-delay by @p dt: @p out is true while @p in is and for @p delay after it falls, and @p elapsed is the time since it fell, up to @p delay. */
template<typename T>
constexpr bool off_delay_step(bool in, T dt, T delay, T& elapsed, bool& out) {
    if (in) {
        elapsed = T{0};
        out = true;
    } else if (out) {
        elapsed = timer_advance(elapsed, dt, delay);
        out = (elapsed < delay);
    }
    return out;
}

/**
 * @brief Advances a pulse by @p dt: a rising edge of @p in while idle starts a pulse of @p width, and edges during it are ignored.
 *
 * @p elapsed runs through the pulse, holds @p width while @p in stays true after it,
 * and returns to 0 once @p in is false and the pulse is over.
 */
template<typename T>
constexpr bool pulse_step(bool in, T dt, T width, T& elapsed, bool& out, bool& prev) {
    if (rising_edge(prev, in) && !out) {
        out = true;
        elapsed = T{0};
    }
    if (out) {
        elapsed = timer_advance(elapsed, dt, width);
        out = (elapsed < width);
    } else if (!in) {
        elapsed = T{0};
    }
    return out;
}

} // namespace detail

/** @brief Detects a rising edge: returns true on the tick @p x goes from false to true. */
class RisingEdge {
public:
    /** @brief Updates the detector with @p x and returns true on a rising edge. */
    constexpr bool operator()(bool x) { return detail::rising_edge(prev_, x); }
    /** @brief Clears the remembered input to false. */
    constexpr void reset() { prev_ = false; }

private:
    bool prev_{false};
};

/** @brief Detects a falling edge: returns true on the tick @p x goes from true to false. */
class FallingEdge {
public:
    /** @brief Updates the detector with @p x and returns true on a falling edge. */
    constexpr bool operator()(bool x) { return detail::falling_edge(prev_, x); }
    /** @brief Clears the remembered input to false. */
    constexpr void reset() { prev_ = false; }

private:
    bool prev_{false};
};

/**
 * @brief Holds a bit that is set by one input and cleared by another.
 * @tparam D The input that wins when both are true: Dominant::set (the default, so a trip
 *           overrides a clear), or Dominant::reset.
 */
template<Dominant D = Dominant::set>
class Latch {
public:
    /** @brief Updates the latch with the set and reset inputs and returns its state. */
    constexpr bool operator()(bool set, bool reset) {
        q_ = detail::latch_step<D>(q_, set, reset);
        return q_;
    }
    /** @brief Returns the current state. */
    [[nodiscard]] constexpr bool value() const { return q_; }
    /** @brief Clears the latch to false. */
    constexpr void reset() { q_ = false; }

private:
    bool q_{false};
};

/** @brief Names the latch in which reset wins over set when both inputs are true. */
using ResetDominantLatch = Latch<Dominant::reset>;

/**
 * @brief Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false.
 * @tparam T Time type: float for seconds, integral with `dt = 1` for ticks.
 */
template<typename T = float>
class OnDelayTimer {
public:
    /** @brief Constructs a timer with a delay of 0. */
    constexpr OnDelayTimer() = default;
    /** @brief Constructs a timer with the given delay, in the units of dt. */
    constexpr explicit OnDelayTimer(T delay) : delay_(delay) {}

    /** @brief Advances the timer by @p dt with the input @p in and returns the output. */
    constexpr bool operator()(bool in, T dt) { return detail::on_delay_step(in, dt, delay_, elapsed_, out_); }

    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return out_; }
    /** @brief Returns the time the input has been true, up to the delay. */
    [[nodiscard]] constexpr T elapsed() const { return elapsed_; }
    /** @brief Clears the output and the elapsed time. */
    constexpr void reset() {
        elapsed_ = T{0};
        out_ = false;
    }

private:
    T    delay_{};
    T    elapsed_{};
    bool out_{false};
};

/**
 * @brief Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay.
 * @tparam T Time type (see @ref OnDelayTimer).
 */
template<typename T = float>
class OffDelayTimer {
public:
    /** @brief Constructs a timer with a delay of 0. */
    constexpr OffDelayTimer() = default;
    /** @brief Constructs a timer with the given delay, in the units of dt. */
    constexpr explicit OffDelayTimer(T delay) : delay_(delay) {}

    /** @brief Advances the timer by @p dt with the input @p in and returns the output. */
    constexpr bool operator()(bool in, T dt) { return detail::off_delay_step(in, dt, delay_, elapsed_, out_); }

    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return out_; }
    /** @brief Returns the time the input has been false since the output was last held, up to the delay. */
    [[nodiscard]] constexpr T elapsed() const { return elapsed_; }
    /** @brief Clears the output and the elapsed time. */
    constexpr void reset() {
        elapsed_ = T{0};
        out_ = false;
    }

private:
    T    delay_{};
    T    elapsed_{};
    bool out_{false};
};

/**
 * @brief Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable).
 * @tparam T Time type (see @ref OnDelayTimer).
 */
template<typename T = float>
class PulseTimer {
public:
    /** @brief Constructs a timer with a pulse width of 0. */
    constexpr PulseTimer() = default;
    /** @brief Constructs a timer with the given pulse width, in the units of dt. */
    constexpr explicit PulseTimer(T width) : width_(width) {}

    /** @brief Advances the timer by @p dt with the input @p in and returns the output. */
    constexpr bool operator()(bool in, T dt) { return detail::pulse_step(in, dt, width_, elapsed_, out_, prev_); }

    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return out_; }
    /** @brief Returns the time elapsed in the pulse, up to the width: it holds the width while the input stays true after the pulse, and returns to 0 once the input is false. */
    [[nodiscard]] constexpr T elapsed() const { return elapsed_; }
    /** @brief Clears the output, the elapsed time, and the remembered input. */
    constexpr void reset() {
        elapsed_ = T{0};
        out_ = false;
        prev_ = false;
    }

private:
    T    width_{};
    T    elapsed_{};
    bool out_{false};
    bool prev_{false};
};

/**
 * @brief Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time.
 * @tparam T Time type (see @ref OnDelayTimer).
 */
template<typename T = float>
class Debounce {
public:
    /** @brief Constructs a debounce with a stable time of 0 and the output false. */
    constexpr Debounce() = default;
    /** @brief Constructs a debounce with the given stable time, in the units of dt, and the given initial output. */
    constexpr explicit Debounce(T stable_time, bool initial = false)
        : stable_(stable_time), state_(initial) {}

    /** @brief Advances the debounce by @p dt with the input @p in and returns the output. */
    constexpr bool operator()(bool in, T dt) {
        if (in == state_) {
            elapsed_ = T{0}; // no pending change
        } else {
            elapsed_ = detail::timer_advance(elapsed_, dt, stable_);
            if (elapsed_ >= stable_) {
                state_ = in;
                elapsed_ = T{0};
            }
        }
        return state_;
    }

    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return state_; }
    /** @brief Sets the output to @p state (false by default) and clears the pending change. */
    constexpr void reset(bool state = false) {
        state_ = state;
        elapsed_ = T{0};
    }

private:
    T    stable_{};
    T    elapsed_{};
    bool state_{false};
};

/** @brief Flips its output on each rising edge of the input (a T flip-flop). */
class Toggle {
public:
    /** @brief Constructs a toggle with the given initial output (false by default). */
    constexpr explicit Toggle(bool initial = false) : q_(initial) {}

    /** @brief Updates the toggle with @p in and returns the output. */
    constexpr bool operator()(bool in) {
        q_ = (q_ != detail::rising_edge(prev_, in));
        return q_;
    }
    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return q_; }
    /** @brief Sets the output to @p state (false by default) and clears the remembered input. */
    constexpr void reset(bool state = false) {
        q_ = state;
        prev_ = false;
    }

private:
    bool q_{false};
    bool prev_{false};
};

/**
 * @brief Counts rising edges up on one input and down on another.
 *
 * The count rises on each rising edge of @p up and falls on each rising edge of
 * @p down. It saturates at the limits of @p T and does not wrap.
 * @tparam T Integer count type.
 */
template<typename T = int>
class Counter {
public:
    /** @brief Constructs a counter at 0. */
    constexpr Counter() = default;
    /** @brief Constructs a counter at the given count. */
    constexpr explicit Counter(T initial) : count_(initial) {}

    /** @brief Updates the counter with the @p up and @p down inputs and returns the count. */
    constexpr T operator()(bool up, bool down) {
        if (detail::rising_edge(prev_up_, up) && count_ < damp::numeric_limits<T>::max()) {
            ++count_;
        }
        if (detail::rising_edge(prev_down_, down) && count_ > damp::numeric_limits<T>::lowest()) {
            --count_;
        }
        return count_;
    }

    /** @brief Returns the count. */
    [[nodiscard]] constexpr T value() const { return count_; }
    /** @brief Sets the count to @p value (0 by default) and clears the remembered inputs. */
    constexpr void reset(T value = T{0}) {
        count_ = value;
        prev_up_ = false;
        prev_down_ = false;
    }

private:
    T    count_{};
    bool prev_up_{false};
    bool prev_down_{false};
};

} // namespace damp

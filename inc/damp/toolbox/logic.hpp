// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file toolbox/logic.hpp
 * @brief Provides edge detectors, set and reset latches, on-delay, off-delay, and pulse timers, a debounce, a toggle, and an up/down counter as blocks whose call returns their output.
 *
 * These are value-returning counterparts of the PLC function blocks: `operator()`
 * returns the primary output, the state is private with named accessors, and
 * everything is `constexpr` and allocation-free.
 *
 * Timers take the elapsed time per call (`operator()(in, dt)`), as the rest of Damp
 * does (`PIDController` and others), so they tolerate jitter and run at any rate. The
 * time type is a template argument: `OnDelayTimer<float>` counts seconds, and an
 * integral `OnDelayTimer<int>` with `dt = 1` counts ticks exactly.
 *
 * @see toolbox/iec61131.hpp (namespace `damp::plc`) for the IEC 61131-3 blocks with
 *      their standard `.Q` members.
 * @see toolbox/conditioning.hpp for the analog signal-shaping siblings.
 */

#include "damp/backend.hpp"
#include "damp/toolbox/timing.hpp" // detail::timer_advance

namespace damp {

/** @brief Detects a rising edge: returns true on the tick @p x goes from false to true. */
class RisingEdge {
public:
    /** @brief Updates the detector with @p x and returns true on a rising edge. */
    constexpr bool operator()(bool x) {
        const bool edge = x && !prev_;
        prev_ = x;
        return edge;
    }
    /** @brief Clears the remembered input to false. */
    constexpr void reset() { prev_ = false; }

private:
    bool prev_{false};
};

/** @brief Detects a falling edge: returns true on the tick @p x goes from true to false. */
class FallingEdge {
public:
    /** @brief Updates the detector with @p x and returns true on a falling edge. */
    constexpr bool operator()(bool x) {
        const bool edge = !x && prev_;
        prev_ = x;
        return edge;
    }
    /** @brief Clears the remembered input to false. */
    constexpr void reset() { prev_ = false; }

private:
    bool prev_{false};
};

/**
 * @brief Holds a bit that is set by one input and cleared by another.
 * @tparam SetDominant True if set wins when both inputs are true (the default, so a
 *         trip overrides a clear), false if reset wins.
 */
template<bool SetDominant = true>
class Latch {
public:
    /** @brief Updates the latch with the set and reset inputs and returns its state. */
    constexpr bool operator()(bool set, bool reset) {
        if constexpr (SetDominant) {
            if (set) {
                q_ = true;
            } else if (reset) {
                q_ = false;
            }
        } else {
            if (reset) {
                q_ = false;
            } else if (set) {
                q_ = true;
            }
        }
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
using ResetDominantLatch = Latch<false>;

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
    constexpr bool operator()(bool in, T dt) {
        if (!in) {
            elapsed_ = T{0};
            out_ = false;
        } else if (!out_) {
            // Saturates at delay_ (overflow-safe for integral T, rounding-safe for floats).
            elapsed_ = detail::timer_advance(elapsed_, dt, delay_);
            out_ = (elapsed_ >= delay_);
        }
        return out_;
    }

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
    constexpr bool operator()(bool in, T dt) {
        if (in) {
            out_ = true;
            elapsed_ = T{0};
        } else if (out_) {
            elapsed_ = detail::timer_advance(elapsed_, dt, delay_);
            out_ = (elapsed_ < delay_);
        }
        return out_;
    }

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
    constexpr bool operator()(bool in, T dt) {
        const bool rising = in && !prev_;
        prev_ = in;
        if (rising && !out_) {
            out_ = true;
            elapsed_ = T{0};
        }
        if (out_) {
            elapsed_ = detail::timer_advance(elapsed_, dt, width_);
            out_ = (elapsed_ < width_);
        }
        return out_;
    }

    /** @brief Returns the output. */
    [[nodiscard]] constexpr bool value() const { return out_; }
    /** @brief Returns the time elapsed in the current pulse, up to the width. */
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
        if (in && !prev_) {
            q_ = !q_;
        }
        prev_ = in;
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
        if (up && !prev_up_ && count_ < damp::numeric_limits<T>::max()) {
            ++count_;
        }
        if (down && !prev_down_ && count_ > damp::numeric_limits<T>::lowest()) {
            --count_;
        }
        prev_up_ = up;
        prev_down_ = down;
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

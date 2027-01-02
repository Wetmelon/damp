# Edges, latches, and timers

Provides edge detectors, set and reset latches, on-delay, off-delay, and pulse timers, a debounce, a toggle, and an up/down counter as blocks whose call returns their output. Provides non-blocking software timers: a stopwatch, a one-shot timeout, and a periodic trigger.

Header <damp/toolbox/logic.hpp>, Header <damp/toolbox/timing.hpp>, Category Embedded toolbox

## Overview

These are the bits of logic around a control loop: which inputs are on, when a fault counts, when a mode starts and stops. Which block for which job:

- a switch or a contact that bounces: `Debounce`;

- a fault that counts only once it has lasted (an over-temperature for 2 s): `OnDelayTimer`; a run signal held on after its input drops (a fan that runs on): `OffDelayTimer`; a pulse of fixed width on an edge: `PulseTimer`;

- an event on a change: `RisingEdge` and `FallingEdge`;

- a trip that stays until it is reset: `Latch`, set-dominant by default, or `ResetDominantLatch`, `Latch<Dominant::reset>`, where a reset wins;

- a push-button that turns a mode on and off: `Toggle`; a count of events: `Counter`;

- run a task every so often, time out, or measure a time: `Periodic`, `Timeout`, and `Stopwatch`.

Each block's call returns its output, `debounce(in, dt)`, and keeps its state private behind named accessors. The timers take the time since their last call, as the rest of Damp does, so they hold their times at any tick rate and through jitter. The time type is a template argument: `OnDelayTimer<float>` counts seconds, and `OnDelayTimer<int>` with `dt = 1` counts ticks exactly. Each block is `constexpr` and allocation-free.

The `plc::` blocks (`plc::TON`, `plc::SR`, `plc::R_TRIG`, …) are names over these: the same steps with IEC 61131-3's names and public members (`.Q`, `.ET`, `.PT`). Use them to port ladder logic or structured text line for line, and these in new code.

#### Example

```cpp
// An over-temperature trip: it counts after 2 s above 90 °C, and holds until a
// reset button's press, which needs 20 ms without bounce
constexpr float     kTs = 0.001f; // [s]
OnDelayTimer<float> too_hot_for{2.0f};
Debounce<float>     reset_button{0.02f};
RisingEdge          reset_pressed;
Latch<>             trip;

bool tripped(float temp_c, bool reset_pin) { // each tick
    const bool hot = too_hot_for(temp_c > 90.0f, kTs);
    const bool reset = reset_pressed(reset_button(reset_pin, kTs));
    return trip(hot, reset); // set wins: a reset while hot does not clear it
}
```

They answer "how long since", "has it been long enough yet", and "do this every so often" without blocking: a `Stopwatch` adds up time, a `Timeout` expires unless it is reset (a watchdog on a message that stops arriving), and a `Periodic` fires once per period (a slow task inside a fast tick). Each takes the time since its last call, `dt`, so it needs no clock source.

Their time type `T` defaults to `uint32_t`, for a free-running tick or millisecond counter. Any arithmetic type works: `float` or `double` for `dt` in seconds.

## RisingEdge

Detects a rising edge: returns true on the tick `x` goes from false to true.

- `operator()(x);`: Updates the detector with `x` and returns true on a rising edge.

```cpp
constexpr bool operator()(bool x);
```

- `reset();`: Clears the remembered input to false.

```cpp
constexpr void reset();
```

## FallingEdge

Detects a falling edge: returns true on the tick `x` goes from true to false.

- `operator()(x);`: Updates the detector with `x` and returns true on a falling edge.

```cpp
constexpr bool operator()(bool x);
```

- `reset();`: Clears the remembered input to false.

```cpp
constexpr void reset();
```

## Latch

Holds a bit that is set by one input and cleared by another.

- `operator()(set, reset);`: Updates the latch with the set and reset inputs and returns its state.

```cpp
constexpr bool operator()(bool set, bool reset);
```

- `value();`: Returns the current state.

```cpp
constexpr bool value() const;
```

- `reset();`: Clears the latch to false.

```cpp
constexpr void reset();
```

## OnDelayTimer

Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false.

- `OnDelayTimer();`: Constructs a timer with a delay of 0.

```cpp
constexpr OnDelayTimer();
```

- `OnDelayTimer(delay);`: Constructs a timer with the given delay, in the units of dt.

```cpp
constexpr OnDelayTimer(T delay);
```

- `operator()(in, dt);`: Advances the timer by `dt` with the input `in` and returns the output.

```cpp
constexpr bool operator()(bool in, T dt);
```

- `value();`: Returns the output.

```cpp
constexpr bool value() const;
```

- `elapsed();`: Returns the time the input has been true, up to the delay.

```cpp
constexpr T elapsed() const;
```

- `reset();`: Clears the output and the elapsed time.

```cpp
constexpr void reset();
```

## OffDelayTimer

Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay.

- `OffDelayTimer();`: Constructs a timer with a delay of 0.

```cpp
constexpr OffDelayTimer();
```

- `OffDelayTimer(delay);`: Constructs a timer with the given delay, in the units of dt.

```cpp
constexpr OffDelayTimer(T delay);
```

- `operator()(in, dt);`: Advances the timer by `dt` with the input `in` and returns the output.

```cpp
constexpr bool operator()(bool in, T dt);
```

- `value();`: Returns the output.

```cpp
constexpr bool value() const;
```

- `elapsed();`: Returns the time the input has been false since the output was last held, up to the delay.

```cpp
constexpr T elapsed() const;
```

- `reset();`: Clears the output and the elapsed time.

```cpp
constexpr void reset();
```

## PulseTimer

Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable).

- `PulseTimer();`: Constructs a timer with a pulse width of 0.

```cpp
constexpr PulseTimer();
```

- `PulseTimer(width);`: Constructs a timer with the given pulse width, in the units of dt.

```cpp
constexpr PulseTimer(T width);
```

- `operator()(in, dt);`: Advances the timer by `dt` with the input `in` and returns the output.

```cpp
constexpr bool operator()(bool in, T dt);
```

- `value();`: Returns the output.

```cpp
constexpr bool value() const;
```

- `elapsed();`: Returns the time elapsed in the pulse, up to the width: it holds the width while the input stays true after the pulse, and returns to 0 once the input is false.

```cpp
constexpr T elapsed() const;
```

- `reset();`: Clears the output, the elapsed time, and the remembered input.

```cpp
constexpr void reset();
```

## Debounce

Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time.

- `Debounce();`: Constructs a debounce with a stable time of 0 and the output false.

```cpp
constexpr Debounce();
```

- `Debounce(stable_time, initial);`: Constructs a debounce with the given stable time, in the units of dt, and the given initial output.

```cpp
constexpr Debounce(T stable_time, bool initial = false);
```

- `operator()(in, dt);`: Advances the debounce by `dt` with the input `in` and returns the output.

```cpp
constexpr bool operator()(bool in, T dt);
```

- `value();`: Returns the output.

```cpp
constexpr bool value() const;
```

- `reset(state);`: Sets the output to `state` (false by default) and clears the pending change.

```cpp
constexpr void reset(bool state = false);
```

## Toggle

Flips its output on each rising edge of the input (a T flip-flop).

- `Toggle(initial);`: Constructs a toggle with the given initial output (false by default).

```cpp
constexpr Toggle(bool initial = false);
```

- `operator()(in);`: Updates the toggle with `in` and returns the output.

```cpp
constexpr bool operator()(bool in);
```

- `value();`: Returns the output.

```cpp
constexpr bool value() const;
```

- `reset(state);`: Sets the output to `state` (false by default) and clears the remembered input.

```cpp
constexpr void reset(bool state = false);
```

## Counter

Counts rising edges up on one input and down on another.

The count rises on each rising edge of `up` and falls on each rising edge of `down`. It saturates at the limits of `T` and does not wrap.

- `Counter();`: Constructs a counter at 0.

```cpp
constexpr Counter();
```

- `Counter(initial);`: Constructs a counter at the given count.

```cpp
constexpr Counter(T initial);
```

- `operator()(up, down);`: Updates the counter with the `up` and `down` inputs and returns the count.

```cpp
constexpr T operator()(bool up, bool down);
```

- `value();`: Returns the count.

```cpp
constexpr T value() const;
```

- `reset(value);`: Sets the count to `value` (0 by default) and clears the remembered inputs.

```cpp
constexpr void reset(T value = T{0});
```

## Stopwatch

Accumulates elapsed time and reports the total since the last reset.

It adds `dt` on each `tick`; call `reset` when you start timing something. With the default `uint32_t` the total wraps modulo 2³² like a hardware tick counter, so reset it, or take wrapped differences, for spans longer than the counter range.

- `Stopwatch();`: Constructs a stopwatch at 0.

```cpp
constexpr Stopwatch();
```

- `tick(dt);`: Advances the clock by `dt` and returns the new elapsed total.

```cpp
constexpr T tick(T dt);
```

- `elapsed();`: Returns the elapsed total.

```cpp
constexpr T elapsed() const;
```

- `reset(t0);`: Sets the elapsed total to `t0` (0 by default).

```cpp
constexpr void reset(T t0 = T{0});
```

## Timeout

Expires once a duration of time has elapsed.

It counts elapsed time toward `duration` and reports `expired` once the duration is reached. The accumulator saturates at `duration`. Re-arm it with `reset`.

```cpp
Timeout<> comms{50};          // 50 ticks (e.g. ms); or Timeout<float>{0.050f} for seconds
// each tick:
if (comms.tick(dt)) { enter_comms_fault(); }
if (rx_ok) { comms.reset(); }
```

| Field | Type | Meaning |
| --- | --- | --- |
| `duration` | `T` | Time until expiry, in `dt` units (ticks or seconds). |

- `Timeout();`: Constructs a timeout with a duration of 0, which is expired.

```cpp
constexpr Timeout();
```

- `Timeout(duration_);`: Constructs a timeout with the given duration, in the units of dt.

```cpp
constexpr Timeout(T duration_);
```

- `tick(dt);`: Advances by `dt` and returns true if the timeout has expired.

```cpp
constexpr bool tick(T dt);
```

- `expired();`: Returns true if the duration has elapsed.

```cpp
constexpr bool expired() const;
```

- `remaining();`: Returns the time left until expiry, 0 once expired.

```cpp
constexpr T remaining() const;
```

- `reset();`: Restarts the count from 0.

```cpp
constexpr void reset();
```

## Periodic

Fires once per elapsed period.

Feed it `dt` and it returns `true` on the ticks where a full `period` has elapsed, carrying the remainder forward so the average rate has no drift. If a single `dt` spans several periods it fires once and carries at most one period, so it fires once more on the next call and drops the rest of the backlog (a stall does not replay a burst of fires); the stored phase stays bounded by one period. An integral phase saturates instead of wrapping. A `period` that is not positive, or not finite, never fires.

```cpp
Periodic<> telemetry{100};       // every 100 ticks; or Periodic<float>{0.1f} for 10 Hz
if (telemetry(dt)) { send_telemetry(); }
```

| Field | Type | Meaning |
| --- | --- | --- |
| `period` | `T` | Trigger interval, in `dt` units (ticks or seconds). Must be > 0 to fire. |

- `Periodic();`: Constructs a trigger with a period of 0, which never fires.

```cpp
constexpr Periodic();
```

- `Periodic(period_);`: Constructs a trigger with the given period, in the units of dt.

```cpp
constexpr Periodic(T period_);
```

- `operator()(dt);`: Advances by `dt` and returns true once per elapsed period (never when the period is not positive or not finite).

```cpp
constexpr bool operator()(T dt);
```

- `reset();`: Restarts the period from 0.

```cpp
constexpr void reset();
```

## Dominant

Names the input of a Latch that wins when both are true.

| Value | Meaning |
| --- | --- |
| `reset` | Reset wins: q = ¬R ∧ (S ∨ q). |
| `set` | Set wins, so a trip overrides a clear: q = S ∨ (q ∧ ¬R). |

## Other names

| Name | What it is |
| --- | --- |
| `ResetDominantLatch` | Names the latch in which reset wins over set when both inputs are true. |

## See also

- `Hysteresis`, `io::Button`
- `plc::TON`, `plc::TOF`, `plc::TP`

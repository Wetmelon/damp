# Delay

Delays a signal by a whole number of samples.

Header <damp/filters/delay.hpp>, Category Filters

## Description

Call `step(x)` once per sample period. It returns the input of `delay_samples()` ticks ago, and 0 until that many have passed. The delay is 1 sample until `set_delay` changes it.

```cpp
constexpr double kTs = 1e-3;
Delay<16> line;                      // up to 15 samples
if (!line.set_delay(3e-3, kTs)) { }  // 3 samples; refused past 15: nothing changed
float delayed = line.step(x);        // once per sample
```

The longest delay is MaxDelay − 1 samples, because the buffer also holds the newest one. Make MaxDelay one more than the longest delay you need.

It delays a signal in the firmware. For a delay in the plant, give the law's design an `InputDelay` or an `OutputDelay`. For a fraction of a sample, use `fractional_delay`, a Thiran all-pass.

## Object functions

- `set_delay(samples);`: Sets the delay in samples.

```cpp
constexpr bool set_delay(size_t samples);
```

The samples held stay, so the next output is the input from the new delay ago.

| Argument | Meaning |
| --- | --- |
| `samples` | The delay, 0 to MaxDelay − 1 samples. |

Returns: True when it is set. False, with nothing changed, for a delay past MaxDelay − 1 samples.

- `set_delay(seconds, Ts);`: Sets the delay from a time, which must be a whole number of samples.

```cpp
template<typename S>
    requires damp::floating_point<S>
constexpr bool set_delay(S seconds, S Ts);
```

A delay within 16·eps·max(θ, Ts) of a whole number of samples is that number, as for the θ of an `InputDelay`: 0.003 s at 1 kHz is 3 samples. Any other delay is refused, never rounded. The samples held stay.

| Argument | Meaning |
| --- | --- |
| `seconds` | The delay θ [s]. |
| `Ts` | The sample time [s], finite and positive. |

Returns: True when it is set. False, with nothing changed, for a delay that is not a whole number of samples, is negative, not finite or past MaxDelay − 1 samples, or for a Ts that is not finite and positive.

- `step(input);`: Stores one sample and returns the one from `delay_samples()` ticks ago.

```cpp
constexpr T step(T input);
```

It returns 0 until that many samples have passed. A delay of 0 returns the input.

- `reset();`: Clears the samples held and keeps the delay.

```cpp
constexpr void reset();
```

- `delay_samples();`: Returns the delay in force, in samples.

```cpp
constexpr size_t delay_samples() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `MaxDelay` | The length of the buffer, 1 or more. With 1, the delay is 0. |
| `T` | Scalar type, float or double. |

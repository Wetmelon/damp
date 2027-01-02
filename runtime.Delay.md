# Delay

Delays a signal by a whole number of samples.

Header <damp/filters/delay.hpp>, Category FIR and averages

## Description

Call `step(x)` once per sample period. It returns the input of `delay_samples()` ticks ago, and 0 until that many have passed. Give the delay to the constructor, in samples or as a time and the sample time, or later to `set_delay`. Left out, it is 1 sample, or 0 with a MaxDelay of 1.

```cpp
constexpr double kTs = 1e-3;
static constinit Delay<16> line{3};        // up to 15 samples, 3 here; past 15 does not compile
static constinit Delay<16> same{3e-3, kTs}; // the same 3 samples, as a time
float delayed = line.step(x);               // once per sample
if (!line.set_delay(5)) { }                 // at run time: refused past 15, nothing changed
```

The longest delay is MaxDelay − 1 samples, because the buffer also holds the newest one. Make MaxDelay one more than the longest delay you need.

It delays a signal in the firmware. For a delay in the plant, give the law's design an `InputDelay` or an `OutputDelay`. For a fraction of a sample, use `fractional_delay`, a Thiran all-pass.

## Construction

- `Delay();`: Constructs a delay of 1 sample, or of 0 with a MaxDelay of 1.

```cpp
constexpr Delay();
```

- `Delay(samples);`: Constructs a delay of the given number of samples.

```cpp
constexpr Delay(size_t samples);
```

A delay past MaxDelay − 1 samples does not compile where the constructor is constant-evaluated (`constinit`). At run time it is refused as `set_delay` refuses it, and the delay is the default one, 1 sample: `delay_samples()` shows it. (`MovingAverage` clamps a window past its capacity instead.)

| Argument | Meaning |
| --- | --- |
| `samples` | The delay, 0 to MaxDelay − 1 samples. |

- `Delay(seconds, Ts);`: Constructs a delay from a time, which must be a whole number of samples.

```cpp
template<typename S>
    requires damp::floating_point<S>
constexpr Delay(S seconds, S Ts);
```

A delay `set_delay`(seconds, Ts) refuses does not compile where the constructor is constant-evaluated (`constinit`). At run time the delay is then the default one, 1 sample, which `delay_samples()` shows.

| Argument | Meaning |
| --- | --- |
| `seconds` | The delay [s]. |
| `Ts` | The sample time [s], finite and positive. |

## Object functions

- `step(input);`: Stores one sample and returns the one from `delay_samples()` ticks ago.

```cpp
constexpr T step(T input);
```

It returns 0 until that many samples have passed. A delay of 0 returns the input.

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

A delay within 16·eps·max(seconds, Ts) of a whole number of samples is that number, as for the θ of an `InputDelay`: 0.003 s at 1 kHz is 3 samples. Any other delay is refused, never rounded. The samples held stay.

| Argument | Meaning |
| --- | --- |
| `seconds` | The delay [s]. |
| `Ts` | The sample time [s], finite and positive. |

Returns: True when it is set. False, with nothing changed, for a delay that is not a whole number of samples, is negative, not finite or past MaxDelay − 1 samples, or for a Ts that is not finite and positive.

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

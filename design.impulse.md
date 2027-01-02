# design::impulse

Designs an impulse, a rectangular pulse of a set height and width, then 0.

Header <damp/identification/excitation/impulse.hpp>, Category Test signals

## Overview

It stands in for a Dirac impulse whose area is the height times the width. Use it to record a plant's impulse response. Deploy the result as `Impulse excitation{res.as<float>()}`, and call `step()` once per tick.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kPulse = design::impulse({.amplitude = 2.0, .width = 3e-3}, kTs);
static constinit Impulse excitation{kPulse.as<float>()}; // Impulse<float>
// each tick: u = u_op + excitation.step();
```

## Description

- `design::impulse(spec, Ts);`: Designs an impulse from its height and its width, at the sample period Ts.

```cpp
template<typename T = double>
constexpr ImpulseResult<T> design::impulse(const ImpulseSpec<T>& spec, T Ts);
```

The width is rounded to the nearest whole number of samples, at least one. A width within rounding error of a whole number is read as that number, as an `InputDelay`'s is: 3 ms at a `Ts` of 1 ms is 3 samples.

The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ImpulseSpec<T>` | Height and width. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`ImpulseResult`) holding the spec, the width in samples, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `width_samples` | Width of the pulse in samples: width/Ts rounded, at least one. |
| `Ts` | Sample period of `step()` [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr ImpulseResult<U> as() const;
```

The result runs as `Impulse`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `amplitude` is not finite, or `width` is negative, not finite, or more samples than a count holds. |

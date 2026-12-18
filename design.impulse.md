# design::impulse

Designs an impulse, a rectangular pulse of a set height and width, then 0. It stands in for a Dirac impulse whose area is the height times the width. Use it to record a plant's impulse response. Deploy the result as `Impulse excitation{res.as<float>()}`, and call `step()` once per tick.

Header <damp/estimation/excitation/impulse.hpp>, Category Test signals

## Description

- `design::impulse(config, Ts);`: Designs an impulse from its height and its width, at the sample period Ts.

```cpp
template<typename T = double>
constexpr ImpulseResult<T> design::impulse(const ImpulseConfig<T>& config, T Ts);
```

The width is rounded to the nearest whole number of samples, at least one. A width within rounding error of a whole number is read as that number, as an `InputDelay`'s is: 3 ms at a `Ts` of 1 ms is 3 samples.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kPulse = design::impulse({.amplitude = 2.0, .width_s = 3e-3}, kTs);
static constinit Impulse excitation{kPulse.as<float>()}; // Impulse<float>
// each tick: u = excitation.step();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `ImpulseConfig<T>` | Height and width. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`ImpulseResult`) holding the configuration, the width in samples, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `config` | The configuration, as given. |
| `width_samples` | Width of the pulse in samples: width_s/Ts rounded, at least one. |
| `Ts` | Sample period of `step()` [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `Impulse`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `amplitude` is not finite, or `width_s` is negative, not finite, or more samples than a count holds. |

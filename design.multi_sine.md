# design::multi_sine

Designs a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose.

Header <damp/identification/excitation/multi_sine.hpp>, Category Test signals

## Overview

Use it to excite a plant at several frequencies at once: the parallel bank of a `FrequencyResponseEstimator` then measures the response at all of them in one block. Deploy the result as `MultiSine excitation{res.as<float>()}`, and call `step()` once per tick. The signal does not end.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineSpec kTones{
    .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 0.5, .frequency = 20.0}}};

constexpr auto kSines = design::multi_sine(kTones, kTs);
static constinit MultiSine excitation{kSines.as<float>()}; // MultiSine<2, float>
// each tick: u = u_op + excitation.step();
```

## Description

- `design::multi_sine(spec, Ts);`: Designs a multi-sine from its table of tones, at the sample period Ts.

```cpp
template<size_t NTones, typename T = double>
constexpr MultiSineResult<NTones, T> design::multi_sine(
    const MultiSineSpec<NTones, T>& spec,
    T Ts = T{0});
```

The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.

Give the same spec and `Ts` to `design::frequency_response_estimator`, and it measures the response at every tone over whole periods of the signal. Put the tones on the harmonics of one frequency, each period a whole number of samples, so that the signal's period is short: the harmonics of 10 Hz at 1 kHz repeat every 100 samples.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `MultiSineSpec<NTones, T>` | The tones. |
| `Ts` | `T` | Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`. |

## Output arguments

Design result (`MultiSineResult`) holding the spec, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]; 0 is for step(t) alone. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr MultiSineResult<NTones, U> as() const;
```

The result runs as `MultiSine`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is negative or not finite. |
| `invalid_parameter` | A tone's amplitude or frequency is negative or not finite, a phase is not finite, no tone has an amplitude above 0, or, when `Ts` is above 0, a frequency is not below the Nyquist frequency 1/(2·Ts). |

## Algorithm

The signal is

$$
u(t) = \sum_i A_i \sin(2\pi f_i t + \varphi_i).
$$

## Compare with MATLAB®

Compare with MATLAB®'s idinput with the type 'sine', a sum of sines on a grid of frequencies.

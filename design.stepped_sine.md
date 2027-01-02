# design::stepped_sine

Designs a stepped sine, which runs a sine at one frequency after another from a table.

Header <damp/identification/excitation/stepped_sine.hpp>, Category Test signals

## Overview

Use it to measure a plant's frequency response one frequency at a time: design a `design::frequency_response_estimator` from the same spec and `Ts`, and give it each sample. Deploy the result as `SteppedSine excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr design::SteppedSineSpec kTable{
    .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10};

constexpr auto kSine = design::stepped_sine(kTable, kTs);
static constinit SteppedSine excitation{kSine.as<float>()}; // SteppedSine<3, float>
// each tick, until excitation.done(): u = u_op + excitation.step();
```

## Description

- `design::stepped_sine(spec, Ts);`: Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts.

```cpp
template<size_t NFreq, typename T = double>
constexpr SteppedSineResult<NFreq, T> design::stepped_sine(
    const SteppedSineSpec<NFreq, T>& spec,
    T Ts);
```

The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `SteppedSineSpec<NFreq, T>` | Frequencies, amplitude, settling and measured periods, blocks, and start phase. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`SteppedSineResult`) holding the spec, the samples at each frequency, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `samples` | Samples run at each frequency, the settling periods and the blocks. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr SteppedSineResult<NFreq, U> as() const;
```

The result runs as `SteppedSine`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A frequency is not finite and positive or is not below the Nyquist frequency 1/(2·Ts), `amplitude` is negative or not finite, `cycles_per_freq` or `blocks` is 0, `blocks` does not divide `cycles_per_freq`, or `phase` is not finite. |

## Algorithm

At each frequency $f_i$ the signal is $u(t) = A \sin(2\pi f_i t + \varphi)$, its time counted from the first sample at that frequency. It lasts the settling periods rounded to whole samples, then `blocks` blocks of `cycles_per_freq / blocks` periods, each rounded to whole samples. Prefer frequencies whose period is a whole number of samples, so that each block holds whole periods.

## Examples

resonance_notch

A notch from a measured resonance — the nameplate, the stepped sine and its estimator, and the notch (single source of truth)

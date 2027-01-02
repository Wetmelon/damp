# design::frequency_response_estimator

Designs a frequency-response estimator, which measures a plant's response G(j2πf) at a table of frequencies from its input and output samples, with the coherence of each point.

Header <damp/identification/frequency_response.hpp>, Category System identification

## Overview

This form takes the spec of a `design::stepped_sine` and its `Ts`, so the estimator's points are the generator's frequencies and it moves from one to the next in step with it. At each frequency it discards the `settle_cycles` periods and averages the `cycles_per_freq` periods after them in `blocks` blocks. Deploy the result as `FrequencyResponseEstimator frf{res.as<float>()}`, and give it the plant's input and output with `push(u, y)` once per tick, each sample the generator produced.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr design::SteppedSineSpec kTable{
    .frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5, .cycles_per_freq = 20, .settle_cycles = 10, .blocks = 2};

static constinit SteppedSine excitation{design::stepped_sine(kTable, kTs).as<float>()};
// FrequencyResponseEstimator<3, float>
static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};
// each tick, until frf.done(): u = u_op + excitation.step(); apply u, read y; (void)frf.push(u, y);
// then: frf.table(), and design::extract_modes<1>(frf.table()) for its resonance
```

## Description

- `design::frequency_response_estimator(table, Ts);`: Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts.

```cpp
template<size_t NFreq, typename T>
constexpr FrequencyResponseEstimatorResult<NFreq, T> design::frequency_response_estimator(
    const SteppedSineSpec<NFreq, T>& table,
    T Ts);
```

- `design::frequency_response_estimator(tones, Ts);`: Designs an estimator of a plant's frequency response at a multi-sine's tones, all at once, sampled every Ts.

```cpp
template<size_t NTones, typename T>
constexpr FrequencyResponseEstimatorResult<NTones, T> design::frequency_response_estimator(
    const MultiSineSpec<NTones, T>& tones,
    T Ts);
```

This form takes the spec of a `design::multi_sine` and a `Ts`, and measures every tone's point at once over a block that holds whole periods of every tone: the multi-sine's period, the fewest samples that do, up to 2¹⁶. Each block is a measurement of its own and replaces the table, so its points report a coherence of 0. The first block holds the plant's transient: read the table after the plant has settled.

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineSpec kTones{.tones = {
    {.amplitude = 1.0, .frequency = 10.0},
    {.amplitude = 1.0, .frequency = 20.0},
    {.amplitude = 1.0, .frequency = 40.0}}};

static constinit MultiSine excitation{design::schroeder_multi_sine(kTones, kTs).as<float>()};
// a block of 100 samples
static constinit FrequencyResponseEstimator frf{design::frequency_response_estimator(kTones, kTs).as<float>()};
// each tick: u = u_op + excitation.step(); apply u, read y; if (frf.push(u, y)): a block is measured
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `table` | `SteppedSineSpec<NFreq, T>` | The stepped sine's spec: its frequencies, its settling and measured periods, and its blocks. |
| `tones` | `MultiSineSpec<NTones, T>` | The multi-sine's spec, one point per tone, in its order. |
| `Ts` | `T` | `frequency_response_estimator(table, Ts)`: Sample period of `push()` [s], the stepped sine's, finite and positive. `frequency_response_estimator(tones, Ts)`: Sample period of `push()` [s], the multi-sine's, finite and positive. |

## Output arguments

Design result (`FrequencyResponseEstimatorResult`) holding the frequencies, the samples of each point, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `frequencies` | The points' frequencies, in the order of the table [Hz]. |
| `settle_samples` | Samples discarded at each frequency before its first block; 0 on a bank. |
| `block_samples` | Samples in each block of each frequency. |
| `blocks` | Blocks averaged at each frequency; 1 on a bank, whose every block is a measurement of its own. |
| `bank` | True to measure every point at once, from a multi-sine; false to measure one after another, from a stepped sine. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `push()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr FrequencyResponseEstimatorResult<NFreq, U> as() const;
```

The result runs as `FrequencyResponseEstimator`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` |  | `Ts` is not finite and positive. |
| `invalid_parameter` | `frequency_response_estimator(table, Ts)` | `design::stepped_sine` refuses the spec at `Ts`. |
| `invalid_parameter` | `frequency_response_estimator(tones, Ts)` | `design::multi_sine` refuses the spec at `Ts`, a tone is at 0 Hz, or no block of up to 2¹⁶ samples holds whole periods of every tone. |

## Algorithm

Over each block, the input and the output, less their means, are multiplied by the same unit phasor $e^{-j\omega n}$ and summed, which gives their DFTs $U$ and $Y$ at the frequency. Summed over the blocks, with $\bar U$ the conjugate, they give the H1 estimate and the coherence:

$$
S_{yu} = \sum Y \bar U, \quad S_{uu} = \sum |U|^2, \quad S_{yy} = \sum |Y|^2, \qquad
   G = \frac{S_{yu}}{S_{uu}}, \qquad \gamma^2 = \frac{|S_{yu}|^2}{S_{uu} S_{yy}}.
$$

One block gives $\gamma^2 = 1$ for any data, so a point measured over one block reports 0.

## Compare with MATLAB®

Compare with MATLAB®'s frestimate with a frest.Sinestream input, whose SettlingPeriods it discards as this design discards `settle_cycles`.

Compare with MATLAB®'s tfestimate, the H1 estimate from any input over Welch's windows: this form reads it at the multi-sine's tones, over whole periods of the signal, with no window.

## References

- "System Identification: Theory for the User" (Ljung, 1999), ch. 6: frequency-domain methods
- "Random Data: Analysis and Measurement Procedures" (Bendat & Piersol, 2010), §9.1: the H1 estimate and the coherence

## Examples

resonance_notch

A notch from a measured resonance — the nameplate, the stepped sine and its estimator, and the notch (single source of truth)

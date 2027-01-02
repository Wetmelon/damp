# SteppedSineSpec

Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs.

Header <damp/identification/excitation/stepped_sine.hpp>, Category Test signals

## Description

At each frequency of `frequencies`, in the order of the table, the generator runs `settle_cycles` periods while the plant's transient dies out, then `cycles_per_freq` periods to measure, at the same amplitude. `design::frequency_response_estimator` takes the same spec, so its points are the generator's frequencies: it discards the settling periods and averages the measured ones in `blocks` blocks.

The number of frequencies and the scalar come from the braces: `SteppedSineSpec{.frequencies = {10.0, 20.0, 40.0}, .amplitude = 0.5}` is a `SteppedSineSpec<3, double>`.

## Fields

```cpp
design::SteppedSineSpec{.frequencies = {…}, .amplitude = …, .cycles_per_freq = …, .settle_cycles = …, .blocks = …, .phase = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequencies` | `T[NFreq]` | The frequencies in the order they run [Hz], each finite, > 0, and below the Nyquist frequency 1/(2·Ts). |
| `.amplitude` | `T` | Peak of the sine [units of u], finite and ≥ 0 (default 1). |
| `.cycles_per_freq` | `size_t` | Periods measured at each frequency, after the settling ones, ≥ 1 (default 10). |
| `.settle_cycles` | `size_t` | Periods run first at each frequency, while the plant's transient dies out, which an estimator discards (default 0). |
| `.blocks` | `size_t` | Blocks an estimator averages the measured periods in, ≥ 1 and dividing `cycles_per_freq`; two or more measure the coherence (default 1). |
| `.phase` | `T` | Phase each frequency starts at [deg], finite (default 0). |

## Example call

```cpp
constexpr auto kRes = design::stepped_sine(design::SteppedSineSpec{.frequencies = {…}, .amplitude = …, .cycles_per_freq = …, .settle_cycles = …, .blocks = …, .phase = …}, kTs);
```

## Designs

- `design::frequency_response_estimator` its `table` argument

- `design::stepped_sine` its `spec` argument

# design::with_schroeder_phases

Sets the phases of a multi-sine's tones by Schroeder's rule, which keeps the peak of the sum low.

Header <damp/identification/excitation/multi_sine.hpp>, Category Test signals

## Overview

It keeps the amplitudes and the frequencies and replaces every phase. The rule is made for tones of equal amplitude at the harmonics of one frequency, in order. With other tables it is a heuristic. `design::schroeder_multi_sine` applies it and designs the signal in one call.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineSpec kTones{
    .tones = {{.amplitude = 1.0, .frequency = 10.0}, {.amplitude = 1.0, .frequency = 20.0}}};

constexpr auto kSines = design::multi_sine(design::with_schroeder_phases(kTones), kTs);
```

## Description

- `design::with_schroeder_phases(spec);`: Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule.

```cpp
template<size_t NTones, typename T = double>
constexpr MultiSineSpec<NTones, T> design::with_schroeder_phases(MultiSineSpec<NTones, T> spec);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `MultiSineSpec<NTones, T>` | The tones, their phases ignored. |

## Output arguments

The spec (`MultiSineSpec`) with the new phases.

See `MultiSineSpec`.

## Algorithm

In the order of the table, the tone $n = 1, \dots, N$ gets the phase

$$
\varphi_n = -180^\circ\,\frac{n\,(n - 1)}{N},
$$

so the first tone's is 0.

## References

- "Synthesis of low-peak-factor signals and binary sequences with low autocorrelation" (Schroeder, 1970), IEEE Trans. Inf. Theory

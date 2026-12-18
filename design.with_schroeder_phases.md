# design::with_schroeder_phases

Sets the phases of a multi-sine's tones by Schroeder's rule, which keeps the peak of the sum low. It keeps the amplitudes and the frequencies and replaces every phase. The rule is made for tones of equal amplitude at the harmonics of one frequency, in order. With other tables it is a heuristic. `design::schroeder_multi_sine` applies it and designs the signal in one call.

Header <damp/estimation/excitation/multi_sine.hpp>, Category Test signals

## Description

- `design::with_schroeder_phases(config);`: Returns a multi-sine's configuration with the phase of each tone set by Schroeder's rule.

```cpp
template<size_t NTones, typename T = double>
constexpr MultiSineConfig<NTones, T> design::with_schroeder_phases(
    MultiSineConfig<NTones, T> config);
```

```cpp
constexpr double kTs = 1e-3;
constexpr design::MultiSineConfig<2> kTones{.tones = {{{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 1.0, .freq_hz = 20.0}}}};
constexpr auto kSines = design::multi_sine(design::with_schroeder_phases(kTones), kTs);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `MultiSineConfig<NTones, T>` | The tones, their phases ignored. |

## Output arguments

The configuration (`MultiSineConfig`) with the new phases.

| Member | Meaning |
| --- | --- |
| `tones` | The tones, NTones of them. |

## Algorithm

In the order of the table, the tone $n = 1, \dots, N$ gets the phase

$$
\varphi_n = -\pi\,\frac{n\,(n - 1)}{N},
$$

so the first tone's is 0.

## References

- "Synthesis of low-peak-factor signals and binary sequences with low autocorrelation" (Schroeder, 1970), IEEE Trans. Inf. Theory

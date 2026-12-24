# MultiSineSpec

Sets the tones of a multi-sine: the amplitude, frequency, and phase of each.

Header <damp/estimation/excitation/multi_sine.hpp>, Category Test signal specs

## Description

Each entry of `tones` is a `design::Tone{.amplitude, .freq_hz, .phase_rad}`: an amplitude ≥ 0 in the command's units, a frequency ≥ 0 in Hz, and a phase at time 0 in radians. At least one amplitude must be above 0. `design::with_schroeder_phases` sets the phases for a low peak.

The number of tones comes from the braces: `MultiSineSpec{.tones = {{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 0.5, .freq_hz = 20.0}}}` is a `MultiSineSpec<2, double>`. Tones spelled `design::Tone{…}` give their scalar too.

## Fields

```cpp
design::MultiSineSpec{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tones` | `Tone<T>[NTones]` | The tones, NTones of them. |

## Designs

- `design::frequency_response_estimator` its `tones` argument

- `design::multi_sine` its `spec` argument

- `design::schroeder_multi_sine` its `spec` argument

- `design::with_schroeder_phases` its `spec` argument

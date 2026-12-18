# MultiSineConfig

Sets the tones of a multi-sine: the amplitude, frequency, and phase of each.

Header <damp/estimation/excitation/multi_sine.hpp>, Category Test signal specs

## Description

Each entry of `tones` is a `design::Tone{.amplitude, .freq_hz, .phase_rad}`: an amplitude ≥ 0 in the command's units, a frequency ≥ 0 in Hz, and a phase at time 0 in radians. At least one amplitude must be above 0. `design::with_schroeder_phases` sets the phases for a low peak.

## Fields

```cpp
design::MultiSineConfig{.tones = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tones` | `damp::array<Tone<T>, NTones>` | The tones, NTones of them. |

## Designs

- `design::multi_sine` its `config` argument

- `design::schroeder_multi_sine` its `config` argument

- `design::with_schroeder_phases` its `config` argument

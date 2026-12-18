# ChirpConfig

Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law.

Header <damp/estimation/excitation/chirp.hpp>, Category Test signal specs

## Description

An end frequency below the start sweeps down. With `ChirpMode::Linear` the frequency changes by the same number of Hz each second. With `ChirpMode::Log` it changes by the same ratio each second, so every octave takes the same time, and both frequencies must be above 0.

## Fields

```cpp
design::ChirpConfig{.amplitude = …, .f_start_hz = …, .f_end_hz = …, .duration_s = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Peak of the sine [units of u], finite and > 0 (default 1). |
| `.f_start_hz` | `T` | Frequency at time 0 [Hz], finite and ≥ 0, > 0 for `ChirpMode::Log` (default 1). |
| `.f_end_hz` | `T` | Frequency at duration_s [Hz], finite and ≥ 0, > 0 for `ChirpMode::Log` (default 10). |
| `.duration_s` | `T` | Time the sweep takes [s], finite and > 0 (default 1). |
| `.mode` | `ChirpMode` | Sweep law: `ChirpMode::Linear` (default) or `ChirpMode::Log`. |

## Designs

- `design::chirp` its `config` argument

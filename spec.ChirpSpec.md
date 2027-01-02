# ChirpSpec

Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law.

Header <damp/identification/excitation/chirp.hpp>, Category Test signals

## Description

An end frequency below the start sweeps down. With `ChirpMode::Linear` the frequency changes by the same number of Hz each second. With `ChirpMode::Log` it changes by the same ratio each second, so every octave takes the same time, and both frequencies must be above 0.

## Fields

```cpp
design::ChirpSpec{.amplitude = …, .start_frequency = …, .end_frequency = …, .duration = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Peak of the sine [units of u], finite and > 0 (default 1). |
| `.start_frequency` | `T` | Frequency at time 0 [Hz], finite and ≥ 0, > 0 for `ChirpMode::Log` (default 1). |
| `.end_frequency` | `T` | Frequency at duration [Hz], finite and ≥ 0, > 0 for `ChirpMode::Log` (default 10). |
| `.duration` | `T` | Time the sweep takes [s], finite and > 0 (default 1). |
| `.mode` | `ChirpMode` | Sweep law: `ChirpMode::Linear` (default) or `ChirpMode::Log`. |

## Example call

```cpp
constexpr auto kRes = design::chirp(design::ChirpSpec{.amplitude = …, .start_frequency = …, .end_frequency = …, .duration = …, .mode = …}, kTs);
```

## Designs

- `design::chirp` its `spec` argument

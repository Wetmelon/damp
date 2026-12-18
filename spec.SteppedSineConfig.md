# SteppedSineConfig

Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs.

Header <damp/estimation/excitation/stepped_sine.hpp>, Category Test signal specs

## Description

The generator runs `cycles_per_freq` periods of each frequency in `frequencies_hz`, in the order of the table, at the same amplitude.

## Fields

```cpp
design::SteppedSineConfig{.frequencies_hz = …, .amplitude = …, .cycles_per_freq = …, .phase_rad = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequencies_hz` | `damp::array<T, NFreq>` | The frequencies in the order they run [Hz], NFreq of them, each finite and > 0. |
| `.amplitude` | `T` | Peak of the sine [units of u], finite and ≥ 0 (default 1). |
| `.cycles_per_freq` | `size_t` | Periods run at each frequency, ≥ 1 (default 10). |
| `.phase_rad` | `T` | Phase each frequency starts at [rad], finite (default 0). |

## Designs

- `design::stepped_sine` its `config` argument

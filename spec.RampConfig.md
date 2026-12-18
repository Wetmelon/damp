# RampConfig

Sets a ramp's target, its rate and how long the target is held.

Header <damp/estimation/excitation/ramp.hpp>, Category Test signal specs

## Description

The command starts at 0 and reaches `target` after `|target| / rate`.

## Fields

```cpp
design::RampConfig{.target = …, .rate = …, .hold_at_end_s = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.target` | `T` | Value the ramp ends at [units of u], finite, of either sign (default 1). |
| `.rate` | `T` | Magnitude of the slope [units of u per s], finite and > 0 (default 1). |
| `.hold_at_end_s` | `T` | Time at the target before `done()` is true [s], finite and ≥ 0 (default 0). |

## Designs

- `design::ramp` its `config` argument

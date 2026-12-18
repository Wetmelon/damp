# ImpulseConfig

Sets an impulse's height and its width.

Header <damp/estimation/excitation/impulse.hpp>, Category Test signal specs

## Description

The pulse is `amplitude` for `width_s`, rounded to whole samples (at least one), then 0. The default width, 0, is one sample.

## Fields

```cpp
design::ImpulseConfig{.amplitude = …, .width_s = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Height of the pulse [units of u], finite (default 1). |
| `.width_s` | `T` | Width of the pulse [s], finite and ≥ 0: width_s/Ts samples, rounded, and at least one (default 0: one sample). |

## Designs

- `design::impulse` its `config` argument

# ImpulseSpec

Sets an impulse's height and its width.

Header <damp/identification/excitation/impulse.hpp>, Category Test signals

## Description

The pulse is `amplitude` for `width`, rounded to whole samples (at least one), then 0. The default width, 0, is one sample.

## Fields

```cpp
design::ImpulseSpec{.amplitude = …, .width = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Height of the pulse [units of u], finite (default 1). |
| `.width` | `T` | Width of the pulse [s], finite and ≥ 0: width/Ts samples, rounded, and at least one (default 0: one sample). |

## Example call

```cpp
constexpr auto kRes = design::impulse(design::ImpulseSpec{.amplitude = …, .width = …}, kTs);
```

## Designs

- `design::impulse` its `spec` argument

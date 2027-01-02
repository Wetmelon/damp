# SOGISpec

Sets a generalized integrator's center frequency and damping gain.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Description

Pass it to `design::sogi` and `design::mstogi`, and to every tick of `SOGI` and `MSTOGI`. A lower gain filters harder and settles later.

## Fields

```cpp
design::SOGISpec{.frequency = …, .gain = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | Center frequency f₀ [Hz], finite and > 0. |
| `.gain` | `T` | Damping gain α, finite and > 0, typically 1 to 2 (default √2). |

## Example call

```cpp
constexpr auto kRes = design::sogi(design::SOGISpec{.frequency = …, .gain = …}, kTs);
```

## Designs

- `design::mstogi` its `spec` argument

- `design::sogi` its `spec` argument

## Runtimes

- `MSTOGI` its `step`

- `SOGI` its `step`

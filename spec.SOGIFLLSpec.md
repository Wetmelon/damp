# SOGIFLLSpec

Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks.

Header <damp/filters/sogi.hpp>, Category PLL and differentiator specs

## Description

Pass it to `design::sogi_fll`. `SOGIFLL::gains()` and `set_gains()` read and retune it at run time.

## Fields

```cpp
design::SOGIFLLSpec{.frequency = …, .gain = …, .fll_gain = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | Frequency the loop starts at [Hz], > 0. |
| `.gain` | `T` | Resonator damping gain k, > 0 (default √2). |
| `.fll_gain` | `T` | Normalized frequency-loop gain Γ [1/s], ≥ 0 (larger locks faster and less smoothly; default 2). |

## Designs

- `design::sogi_fll` its `spec` argument

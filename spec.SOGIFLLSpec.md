# SOGIFLLSpec

Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Description

Pass it to `design::sogi_fll`. `SOGIFLL::gains()` and `set_gains()` read and retune it at run time.

The frequency follows a step in the input's frequency as a first-order lag of time constant α/Γ, so it settles to 1 % in about 4.6·α/Γ: 3.3 s at the defaults, α = √2 and Γ = 2. For a lock in 0.1 s at α = √2, Γ is about 65. A larger Γ locks faster and lets more of the input's noise and harmonics into the frequency.

```cpp
constexpr double kTs = 1e-4;
// locks in about 0.1 s
constexpr auto   kFll = design::sogi_fll({.frequency = 50.0, .gain = 1.0, .fll_gain = 50.0}, kTs);
```

## Fields

```cpp
design::SOGIFLLSpec{.frequency = …, .gain = …, .fll_gain = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | Frequency the loop starts at [Hz], > 0. |
| `.gain` | `T` | Resonator damping gain α, > 0, typically 1 to 2 (default √2): a lower one filters harder and settles later. |
| `.fll_gain` | `T` | Normalized frequency-loop gain Γ [1/s], ≥ 0 (default 2): the frequency settles in about 4.6·α/Γ. |

## Designs

- `design::sogi_fll` its `spec` argument

## Runtimes

- `SOGIFLL` its `set_gains`

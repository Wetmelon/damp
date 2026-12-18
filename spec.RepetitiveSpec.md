# RepetitiveSpec

Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it.

Header <damp/controllers/repetitive.hpp>, Category Single-loop specs

## Description

Example: `design::repetitive({.w0 = 2.0 * pi * 50.0, .gain = 1.0, .q = 0.98, .lead = 1e-3}, kTs)` at 1 kHz has a 50 Hz period of `N = 20` samples, and applies the correction one sample early.

## Fields

```cpp
design::RepetitiveSpec{.w0 = …, .gain = …, .q = …, .lead = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.w0` | `T` | Fundamental frequency ω₀ of the periodic reference or disturbance [rad/s], > 0; a period is N = round(2π/(ω₀·Ts)) samples. |
| `.gain` | `T` | Learning gain `k_rc`, in (0, 2], default 1; how much of that range is stable depends on the plant. |
| `.q` | `T` | Robustness filter's DC gain, in (0, 1], default 1: the scalar Q, or the scale of a binomial filter's taps. |
| `.lead` | `T` | Phase lead that offsets the plant's lag [s], ≥ 0, default 0; rounded to m = round(lead/Ts) samples, and m plus the filter's half-width must be below N. A time within roundoff of a whole number of samples counts as that number. |

## Designs

- `design::repetitive` its `spec` argument

- `design::repetitive_binomial` its `spec` argument

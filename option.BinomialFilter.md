# BinomialFilter

Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics.

Header <damp/controllers/repetitive.hpp>, Kind design::kind::RobustnessFilter, Category Single-loop control

## Description

The filter is $Q(z) = \sum_{i=-M}^{M} q_i z^{-i}$ with $q_i = q\binom{2M}{M+i}/4^M$, the spec's `q` its DC gain: `.half_width = 1` gives `q * [1, 2, 1] / 4`, and 2 gives `q * [1, 4, 6, 4, 1] / 16`. It keeps nearly full rejection of the low harmonics and rolls the model's gain off toward 0 near Nyquist, where the plant's phase is least known, and adds no phase: the standard choice over the scalar `Q = q` a design without it has. Its window on the memory must lie in the past, so the lead in samples plus the half-width must be below the period.

`MaxHalfWidth` sizes the taps the result holds, 4 by default (9 taps); a `constexpr` design's `Law<kRes, T>` holds the half-width it has, no more. A half-width above it is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::BinomialFilter{.half_width = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.half_width` | `size_t` | Half-width M of the filter, the taps on each side of the centre, 0 to MaxHalfWidth (default 1, [1, 2, 1]/4); 0 is the scalar Q. |

## Designs

- `design::repetitive`

The robustness filter, a zero-phase binomial FIR of half-width M, its taps scaled by the spec's `q`. The lead in samples plus M must be below N, and `N + M` within a `MaxPeriod` named.

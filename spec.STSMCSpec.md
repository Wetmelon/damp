# STSMCSpec

Specifies a super-twisting controller by the bound L on the matched disturbance's rate, |ḋ| ≤ L.

Header <damp/controllers/stsmc.hpp>, Category Single-loop specs

## Description

Passed to `design::stsmc`, which computes the gains by a standard sufficient choice (Levant; Moreno and Osorio), $k_1 = 1.5\sqrt{L}$ and $k_2 = 1.1 L$, both multiplied by `gain_margin`: `design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, Ts)`.

## Fields

```cpp
design::STSMCSpec{.disturbance_bound = …, .lambda = …, .k_lin = …, .phi = …, .gain_margin = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.disturbance_bound` | `T` | Upper bound L on disturbance rate \|ḋ\|, > 0. |
| `.lambda` | `T` | Slope λ of step(r, y)'s surface [1/s], ≥ 0; 0 when you pass s to `step_sliding`(s) yourself. |
| `.k_lin` | `T` | Linear gain `k_lin` of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm. |
| `.phi` | `T` | Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign. |
| `.gain_margin` | `T` | Robustness multiplier on both k₁ and k₂, ≥ 1 (default 1). |

## Designs

- `design::stsmc` its `spec` argument

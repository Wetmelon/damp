# STSMCSpec

Specifies a super-twisting controller by the bound L on the matched disturbance's rate, |ḋ| ≤ L.

Header <damp/controllers/stsmc.hpp>, Category Nonlinear control

## Description

Passed to `design::stsmc`, which computes the gains by a standard sufficient choice (Levant; Moreno and Osorio), $k_1 = 1.5\sqrt{L}$ and $k_2 = 1.1 L$, both multiplied by `gain_factor`: `design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, Ts)`.

The law runs on $\dot s = b_0 u + d$, with $b_0$ the plant's input gain, and divides its gains by it: give `L` in units of $\dot s$ per second, an acceleration per second on a plant $\ddot y = f + b_0 u$.

## Fields

```cpp
design::STSMCSpec{.disturbance_bound = …, .b0 = …, .lambda = …, .k_lin = …, .phi = …, .gain_factor = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.disturbance_bound` | `T` | Upper bound L on disturbance rate \|ḋ\|, in units of ṡ per second, > 0. |
| `.b0` | `T` | Plant input gain b₀ in ṡ = b₀u + d (ÿ = f + b₀u for step(r, y)), finite and nonzero (< 0 for a reverse-acting plant). |
| `.lambda` | `T` | Slope λ of step(r, y)'s surface [1/s], ≥ 0; 0 when you pass s to `step_sliding`(s) yourself. |
| `.k_lin` | `T` | Linear gain `k_lin` of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm. |
| `.phi` | `T` | Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign. |
| `.gain_factor` | `T` | Factor on both k₁ and k₂, for robustness to model error, ≥ 1 (default 1). |

## Example call

```cpp
constexpr auto kRes = design::stsmc(design::STSMCSpec{.disturbance_bound = …, .b0 = …, .lambda = …, .k_lin = …, .phi = …, .gain_factor = …}, kTs);
```

## Designs

- `design::stsmc` its `spec` argument

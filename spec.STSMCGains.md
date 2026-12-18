# STSMCGains

Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain `k_lin`, and smoothed-sign half-width φ.

Header <damp/controllers/stsmc.hpp>, Category Single-loop specs

## Description

Passed to `design::stsmc` when you tune `k1` and `k2` yourself, stored in `STSMCResult::gains`, and retuned at run time with `STSMCController::gains()` and `set_gains()`: `design::stsmc({.k1 = 2.0, .k2 = 2.2, .lambda = 5.0}, Ts)`.

## Fields

```cpp
design::STSMCGains{.k1 = …, .k2 = …, .lambda = …, .k_lin = …, .phi = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.k1` | `T` | Gain k₁ on √\|s\|·sign(s), > 0. |
| `.k2` | `T` | Integral gain k₂ on sign(s), > 0. |
| `.lambda` | `T` | Slope λ of step(r, y)'s surface σ = −(λe + ė) [1/s], ≥ 0; 0 when you pass s to `step_sliding`(s) yourself. |
| `.k_lin` | `T` | Linear gain `k_lin` of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm. |
| `.phi` | `T` | Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign. Exact for \|s\| ≥ φ, so \|s\| settles within about φ. |

## Designs

- `design::stsmc` its `gains` argument

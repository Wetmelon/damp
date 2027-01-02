# STSMCGains

Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain `k_lin`, and smoothed-sign half-width φ.

Header <damp/controllers/stsmc.hpp>, Category Nonlinear control

## Description

Passed to `design::stsmc` when you tune `k1` and `k2` yourself, stored in `STSMCResult::gains`, and retuned at run time with `STSMCController::gains()` and `set_gains()`: `design::stsmc({.k1 = 2.0, .k2 = 2.2, .b0 = 1.0, .lambda = 5.0}, Ts)`. `k1` and `k2` act on the sliding variable's rate ṡ = b₀u + d, and the law divides them by `b0` to form its command.

## Fields

```cpp
design::STSMCGains{.k1 = …, .k2 = …, .b0 = …, .lambda = …, .k_lin = …, .phi = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.k1` | `T` | Gain k₁ on √\|s\|·sign(s), in units of ṡ, > 0. |
| `.k2` | `T` | Integral gain k₂ on sign(s), in units of ṡ per second, > 0. |
| `.b0` | `T` | Plant input gain b₀ in ṡ = b₀u + d (ÿ = f + b₀u for step(r, y)), finite and nonzero (< 0 for a reverse-acting plant). |
| `.lambda` | `T` | Slope λ of step(r, y)'s surface σ = −(λe + ė) [1/s], ≥ 0; 0 when you pass s to `step_sliding`(s) yourself. |
| `.k_lin` | `T` | Linear gain `k_lin` of the generalized algorithm, ≥ 0; 0 (default) is the classic algorithm. |
| `.phi` | `T` | Smoothed-sign half-width φ, ≥ 0; 0 (default) is the true sign. Exact for \|s\| ≥ φ, so \|s\| settles within about φ. |

## Example call

```cpp
constexpr auto kRes = design::stsmc(design::STSMCGains{.k1 = …, .k2 = …, .b0 = …, .lambda = …, .k_lin = …, .phi = …}, kTs);
```

## Designs

- `design::stsmc` its `gains` argument

## Runtimes

- `STSMCController` its `set_gains`

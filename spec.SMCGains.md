# SMCGains

Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ.

Header <damp/controllers/smc.hpp>, Category Nonlinear control

## Description

Passed to `design::smc`, stored in `SMCResult::gains`, and retuned at run time with `SMCController::gains()` and `set_gains()`: the design takes the gains the runtime holds, so there is no `SMCSpec`. SMC has no gain formula: you choose `lambda` and `k`, and `design::smc` says how. Give each number by name: `design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, Ts)`.

## Fields

```cpp
design::SMCGains{.lambda = …, .k = …, .b0 = …, .phi = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lambda` | `T` | Sliding surface slope λ in s = λe + ė [1/s], > 0 (larger is faster but amplifies noise). |
| `.k` | `T` | Switching gain k, > 0; choose it above the lumped disturbance's bound on ÿ. |
| `.b0` | `T` | Plant input gain b₀ in ÿ = f + b₀u, finite and nonzero (< 0 for a reverse-acting plant). |
| `.phi` | `T` | Boundary-layer thickness φ, ≥ 0; 0 (default) is the hard relay sign(s), φ > 0 the saturation sat(s/φ). |

## Example call

```cpp
constexpr auto kRes = design::smc(design::SMCGains{.lambda = …, .k = …, .b0 = …, .phi = …}, kTs);
```

## Designs

- `design::smc` its `gains` argument

## Runtimes

- `SMCController` its `set_gains`

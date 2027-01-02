# RLSGains

Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀.

Header <damp/identification/rls.hpp>, Category System identification

## Description

Passed to `design::rls<NP>` (`design::rls<2>({.memory = 0.5, .p0 = 1e4}, Ts)`), stored in `RLSResult::gains`, and retuned at run time via `RLS::gains()` and `set_gains()`.

## Fields

```cpp
design::RLSGains{.memory = …, .p0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.memory` | `T` | Memory time constant τ [s], > 0: each update weights the past by λ = exp(−Ts/τ) (default `max()`: no forgetting, λ = 1). |
| `.p0` | `T` | Initial covariance scale in P₀ = p₀·I, > 0 (large = weak prior; default 1); also sets the covariance trace cap tr(P)/NP ≤ p₀. |

## Example call

```cpp
constexpr auto kRes = design::rls<NP>(design::RLSGains{.memory = …, .p0 = …}, kTs);
```

## Designs

- `design::rls` its `gains` argument

## Runtimes

- `FirstOrderPlantEstimator` its `set_gains`

- `RLS` its `set_gains`

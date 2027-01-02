# FirstOrderPlantEstimatorSpec

Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator.

Header <damp/identification/parameter_estimation.hpp>, Category Adaptive control

## Description

Example: `design::first_order_plant_estimator({.memory = 2.0, .p0 = 1e4}, Ts)`.

## Fields

```cpp
design::FirstOrderPlantEstimatorSpec{.memory = …, .p0 = …, .confidence_scale = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.memory` | `T` | RLS memory time constant τ [s], > 0: each update weights the past by exp(−Ts/τ) (default `max()`: no forgetting). |
| `.p0` | `T` | RLS initial covariance scale in P₀ = p₀·I, > 0 (large = weak prior; default 100). |
| `.confidence_scale` | `T` | Covariance trace at which `confidence()` equals 0.5, > 0 (default 1e-3). |

## Example call

```cpp
constexpr auto kRes = design::first_order_plant_estimator(design::FirstOrderPlantEstimatorSpec{.memory = …, .p0 = …, .confidence_scale = …}, kTs);
```

## Designs

- `design::first_order_plant_estimator` its `spec` argument

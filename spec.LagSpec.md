# LagSpec

Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits.

Header <damp/controllers/lead_lag.hpp>, Kind design::kind::LagSpec, Category Single-loop control

## Description

Without a plant, the lag's high-frequency gain is 1. On a plant, `design::lag(plant, kTs, LagSpec{…})`, the gain makes the loop cross at ωc.

## Fields

```cpp
design::LagSpec{.crossover = …, .dc_gain_boost = …, .margin_factor = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.crossover` | `T` | Target crossover ωc to stay below [rad/s], > 0. |
| `.dc_gain_boost` | `T` | DC gain boost factor, > 1 (e.g., 10 for +20 dB). |
| `.margin_factor` | `T` | Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10); a larger one lags less at ωc. |

## Example call

```cpp
constexpr auto kRes = design::lag(plant, kTs, design::LagSpec{.crossover = …, .dc_gain_boost = …, .margin_factor = …});
```

## Designs

- `design::lag` its `spec` argument

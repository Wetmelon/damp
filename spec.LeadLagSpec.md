# LeadLagSpec

Specifies a lead and a lag in series at one crossover frequency.

Header <damp/controllers/lead_lag.hpp>, Kind design::kind::LeadLagSpec, Category Single-loop control

## Description

Without a plant, the gain at ωc of the lead that runs is 1. On a plant, ``design::lead_lag`(plant, kTs, `LeadLagSpec`{…})`, the gain makes the loop cross at ωc.

## Fields

```cpp
design::LeadLagSpec{.phase_boost = …, .crossover = …, .dc_gain_boost = …, .margin_factor = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_boost` | `T` | Lead section's peak phase boost φ [deg], in (0, 90). |
| `.crossover` | `T` | Target crossover ωc [rad/s], > 0. |
| `.dc_gain_boost` | `T` | Lag section's DC gain boost factor, > 1. |
| `.margin_factor` | `T` | Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10). |

## Example call

```cpp
constexpr auto kRes = design::lead_lag(plant, kTs, design::LeadLagSpec{.phase_boost = …, .crossover = …, .dc_gain_boost = …, .margin_factor = …});
```

## Designs

- `design::lead_lag` its `spec` argument

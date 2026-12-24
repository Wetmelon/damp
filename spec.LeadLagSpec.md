# LeadLagSpec

Specifies a lead and a lag in series at one crossover frequency.

Header <damp/controllers/lead_lag.hpp>, Kind design::kind::LeadLagSpec, Category Single-loop specs

## Description

Without a plant, the lead's gain at ωc is 1. On a plant, ``design::lead_lag`(plant, kTs, `LeadLagSpec`{…})`, the gain makes the loop cross at ωc.

## Fields

```cpp
design::LeadLagSpec{.phase_max = …, .wc = …, .dc_gain_boost = …, .margin_factor = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_max` | `T` | Lead section's maximum phase boost φmax [rad], in (0, π/2). |
| `.wc` | `T` | Target crossover frequency ωc [rad/s], > 0. |
| `.dc_gain_boost` | `T` | Lag section's DC gain boost factor, > 1. |
| `.margin_factor` | `T` | Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10). |

## Designs

- `design::lead_lag` its `Ts` argument

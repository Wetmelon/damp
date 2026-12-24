# LeadSpec

Specifies a lead compensator by its peak phase boost and target crossover frequency.

Header <damp/controllers/lead_lag.hpp>, Kind design::kind::LeadSpec, Category Single-loop specs

## Description

Without a plant, the lead's gain at ωc is 1, and the loop's gain is the one you set elsewhere. On a plant, `design::lead(plant, kTs, LeadSpec{…})`, the gain makes the loop cross at ωc.

## Fields

```cpp
design::LeadSpec{.phase_max = …, .wc = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_max` | `T` | Maximum phase boost φmax [rad], in (0, π/2). |
| `.wc` | `T` | Target crossover frequency ωc where peak phase boost occurs [rad/s], > 0. |

## Designs

- `design::lead` its `Ts` argument

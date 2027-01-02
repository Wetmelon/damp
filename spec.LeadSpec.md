# LeadSpec

Specifies a lead compensator by its peak phase boost and target crossover frequency.

Header <damp/controllers/lead_lag.hpp>, Kind design::kind::LeadSpec, Category Single-loop control

## Description

Without a plant, the gain at ωc of the lead that runs is 1, and the loop's gain is the one you set elsewhere. On a plant, `design::lead(plant, kTs, LeadSpec{…})`, the gain makes the loop cross at ωc.

## Fields

```cpp
design::LeadSpec{.phase_boost = …, .crossover = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_boost` | `T` | Peak phase boost φ [deg], in (0, 90). |
| `.crossover` | `T` | Target crossover ωc where peak phase boost occurs [rad/s], > 0. |

## Example call

```cpp
constexpr auto kRes = design::lead(plant, kTs, design::LeadSpec{.phase_boost = …, .crossover = …});
```

## Designs

- `design::lead` its `spec` argument

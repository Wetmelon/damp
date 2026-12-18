# LeadSpec

Specifies a lead compensator by its peak phase boost and target crossover frequency.

Header <damp/controllers/lead_lag.hpp>, Category Single-loop specs

## Fields

```cpp
design::LeadSpec{.phase_max = …, .wc = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.phase_max` | `T` | Maximum phase boost φmax [rad], in (0, π/2). |
| `.wc` | `T` | Target crossover frequency ωc where peak phase boost occurs [rad/s], > 0. |

## Designs

- `design::lead` its `spec` argument

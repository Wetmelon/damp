# ESOGains

Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀.

Header <damp/estimation/eso.hpp>, Category Estimator specs

## Description

It is the input of `design::eso`, as in `design::eso<2>({.wo = 40.0, .b0 = 20.0}, Ts)`, and the observer half of the gains `design::adrc` takes (`ADRCGains`).

## Fields

```cpp
design::ESOGains{.wo = …, .b0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.wo` | `T` | Observer bandwidth ωo [rad/s], > 0: every observer pole is at −ωo. |
| `.b0` | `T` | Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite (< 0 for a reverse-acting plant; 0 for a plain differentiator). |

## Designs

- `design::eso` its `gains` argument

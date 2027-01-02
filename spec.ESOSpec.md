# ESOSpec

Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀.

Header <damp/estimation/eso.hpp>, Kind design::kind::ESOSpec, Category Kalman filters and observers

## Description

It is the input of `design::eso`, as in `design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, Ts)`, and the observer half of what `design::adrc` takes (`ADRCSpec`), whose observer has the same poles. On a plant, `design::eso(plant, Ts, ESOSpec{.bandwidth = 40.0})`, the order and a `b0` left at 0 are the plant's.

## Fields

```cpp
design::ESOSpec{.bandwidth = …, .b0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Observer bandwidth ωo [rad/s], > 0: every observer pole is at −ωo. |
| `.b0` | `T` | Plant high-frequency gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite (< 0 for a reverse-acting plant; 0 for a plain differentiator); on a plant, left at 0 it is the plant's. |

## Example call

```cpp
constexpr auto kRes = design::eso(plant, kTs, design::ESOSpec{.bandwidth = …, .b0 = …});
```

## Designs

- `design::eso` its `spec` argument

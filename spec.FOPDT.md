# FOPDT

Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and `SIMC` and `AMIGO` tune.

Header <damp/design/fopdt.hpp>, Category PID rules, gains and models

## Description

Example: `FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}`. The scalar type is deduced from `K`, and the other fields convert to it. A higher-order plant reduces to one by Skogestad's half rule, or by a fit to its step response, `design::fit_fopdt`.

## Fields

```cpp
design::FOPDT{.K = …, .L = …, .tau = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.K` | `T` | Static gain K, finite and nonzero (< 0 for a reverse-acting plant). |
| `.L` | `T` | Dead time L [s], ≥ 0 (`AMIGO` requires L > 0). |
| `.tau` | `T` | Time constant τ [s], > 0. |

## Designs

- `design::pid` its `fopdt` argument

- `design::smith_predictor` its `model` argument

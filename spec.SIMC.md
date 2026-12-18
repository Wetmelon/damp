# SIMC

Tunes a PID on an `FOPDT` model using Skogestad's `SIMC` rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)).

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category PID rules, gains and models

## Description

It has one tuning number, the closed-loop time constant $\tau_c$. $\tau_c = L$ is the rule's own choice, tight control with good robustness. A larger $\tau_c$ is slower and more robust. The default mode is PI, and `PIDMode::P` drops the integral. `PIDMode::PD` and `PIDMode::PID` add a derivative gain $K_d = K_p L / 2$, which is a dead-time heuristic and not part of `SIMC`.

## Fields

```cpp
design::SIMC{.tau_c = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tau_c` | `T` | Closed-loop time constant τc [s], with τc + L > 0. |
| `.mode` | `PIDMode` | Controller mode: P, PI (default), PD, or PID. |

## Designs

- `design::pid` its `rule` argument

- `design::smith_predictor` its `primary` argument

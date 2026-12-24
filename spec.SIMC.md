# SIMC

Tunes a PID on an `FOPDT` model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)).

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category PID rules, gains and models

## Description

It has one tuning number, the closed-loop time constant $\tau_c$. $\tau_c = L$ is the rule's own choice, tight control with good robustness, and a larger $\tau_c$ is slower and more robust: 2 to 3 times L where the plant's gain or lag varies from unit to unit. An `InputDelay` among the options adds to `L`. The default mode is PI, and `PIDMode::P` drops the integral. `PIDMode::PD` and `PIDMode::PID` add a derivative gain $K_d = K_p L / 2$, which is a dead-time heuristic and not part of `SIMC`.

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

## References

- "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003), J. Process Control 13(4)

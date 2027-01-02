# SIMC

Tunes a PID on an `FOPDT` model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category Single-loop control

## Description

It has one tuning number, the closed-loop time constant $\tau_c$. Left out, `SIMC{}`, it is $\tau_c = L$, Skogestad's own choice, fast with good robustness: a gain margin of about 3 and a phase margin of about 60°, or 47° on a plant with a lag much longer than $8L$. A larger $\tau_c$ is slower and more robust: 2 to 3 times L where the plant's gain or lag varies from unit to unit. A smaller one is faster and less robust: `.tau_c = 0.0` has a gain margin of about 1.5.

`L` is the loop's whole dead time here, as Skogestad counts it. The rule is a continuous one, so the design adds to the model's `L` the half period, Ts/2, by which a command held over `Ts` lags one that is not, and an `InputDelay` and a `MeasurementFilter` among the options add theirs. On a model with no dead time of its own that sum may be Ts/2 alone, and $\tau_c$ left out then asks for the fastest loop the period allows: give a `.tau_c` there. The default mode is PI, and `PIDMode::P` drops the integral. `PIDMode::PD` and `PIDMode::PID` add a derivative gain $K_d = K_p L / 2$, which is a dead-time heuristic and not part of `SIMC`.

## Fields

```cpp
design::SIMC{.tau_c = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tau_c` | `T` | Closed-loop time constant τc [s], with τc + L > 0; left out, L, the loop's whole dead time. |
| `.mode` | `PIDMode` | Controller mode: P, PI (default), PD, or PID. |

## Example call

```cpp
constexpr auto kRes = design::pid(fopdt, kTs, design::SIMC{.tau_c = …, .mode = …});
```

## Designs

- `design::pid` its `rule` argument

- `design::smith_predictor` its `primary` argument

## References

- "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003), J. Process Control 13(4)

# PolePlacement

Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category PID rules, gains and models

## Description

On a first-order plant $b_0 / (a_1 s + a_0)$, a PI places the pair, and $\omega_i$ must be 0. On a second-order plant $b_0 / (a_2 s^2 + a_1 s + a_0)$, a PD places the pair and its derivative filter's pole at $-10\omega$. With $\omega_i > 0$ a PID places the integrator's pole too. The derivative is on the measurement (`c = 0`), unless a `SetpointWeights` sets both weights. The rule sets the derivative filter itself, so it takes no `DerivativeFilter`. Keep $\omega$ at about a tenth of the sample rate or below, so that the continuous placement holds at `Ts`.

## Fields

```cpp
design::PolePlacement{.omega = …, .zeta = …, .omega_i = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.omega` | `T` | Natural frequency ω of the placed pole pair [rad/s], > 0. |
| `.zeta` | `T` | Damping ratio ζ of the pole pair, > 0; 1 (default) gives critical damping. |
| `.omega_i` | `T` | The integrator's pole at −ωᵢ [rad/s], ≥ 0, on a second-order plant only; 0 (default) gives a PD there. |

## Designs

- `design::pid` its `rule` argument

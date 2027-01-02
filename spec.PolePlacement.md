# PolePlacement

Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category Single-loop control

## Description

On a first-order plant $b_0 / (a_1 s + a_0)$, a PI places the pair, and $\omega_i$ must be 0. On a second-order plant $b_0 / (a_2 s^2 + a_1 s + a_0)$, a PD places the pair and its derivative filter's pole at $-10\omega_n$. With $\omega_i > 0$ a PID places the integrator's pole too. The derivative is on the measurement (`c = 0`), unless a `SetpointWeights` sets both weights. The rule sets the derivative filter itself, so it takes no `DerivativeFilter`.

The poles are placed at $z = e^{s T_s}$ on the plant sampled by a zero-order hold, so they are where you ask at any `Ts`, as `state_feedback`'s `Poles` are. On a second-order plant, a pair faster than about a seventh of the sample rate, in rad/s over Hz, leaves no room for the derivative filter: its time constant is 0, and its pole falls where the others leave it.

## Fields

```cpp
design::PolePlacement{.omega_n = …, .damping_ratio = …, .omega_i = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.omega_n` | `T` | Natural frequency ωn of the placed pole pair [rad/s], > 0. |
| `.damping_ratio` | `T` | Damping ratio ζ of the pole pair, > 0; 1 (default) gives critical damping. |
| `.omega_i` | `T` | The integrator's pole at −ωᵢ [rad/s], ≥ 0, on a second-order plant only; 0 (default) gives a PD there. |

## Example call

```cpp
constexpr auto kRes = design::pid(plant, kTs, design::PolePlacement{.omega_n = …, .damping_ratio = …, .omega_i = …});
```

## Designs

- `design::pid` its `rule` argument

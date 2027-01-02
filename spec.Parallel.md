# Parallel

Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Description

Example: `design::pid(Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`. The scalar type is deduced from `Kp`. The options add the derivative filter, the setpoint weights, the anti-windup, and the limits.

## Fields

```cpp
design::Parallel{.Kp = …, .Ki = …, .Kd = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Kp` | `T` | Proportional gain Kp. |
| `.Ki` | `T` | Integral gain Kᵢ [1/s]; 0 (default) is no integral. |
| `.Kd` | `T` | Derivative gain K_d [s]; 0 (default) is no derivative. |

## Example call

```cpp
constexpr auto kRes = design::pid(design::Parallel{.Kp = …, .Ki = …, .Kd = …}, kTs);
```

## Designs

- `design::pid` its `parallel` argument

- `design::smith_predictor` its `primary` argument

# ExplicitRange

Bounds the parameter an explicit MPC is solved over: the state, the held input, the disturbance, and the reference.

Header <damp/controllers/explicit_mpc.hpp>, Kind design::kind::ExplicitRange, Category Model predictive control

## Description

`design::explicit_mpc` solves the MPC's QP for every parameter θ = [x; `u_prev`; d; `y_ref`] in this box, and its law covers no other: past it, the law takes the nearest region and says so (`QPStatus::OutsideRange`). Each field is a `Bounds` in its signal's units, absolute about an operating point. A box wider than the law will meet costs regions, and each entry left out of θ removes a dimension.

- `.state` bounds x, the law's model state: the plant's states, then the delay states of an `InputDelay` on the measured state.

- `.input` bounds `u_prev`, the input held from the last tick: usually the `ActuatorLimits`.

- `.disturbance` bounds the disturbance channels [d̂; d]: the estimated ones of a disturbance model, then a `MeasuredDisturbance`'s. Left out where the design has none.

- `.reference` bounds `y_ref`, one entry per output the target holds. Left out on a regulator.

Every end is finite, and each lower end is below its upper one (`DesignStatus::invalid_parameter` otherwise).

Note

Compare with MATLAB®'s `generateExplicitRange`, whose `State`, `ManipulatedVariable`, `MeasuredDisturbance`, and `Reference` ranges these are.

## Fields

```cpp
design::ExplicitRange{.state = …, .input = …, .disturbance = …, .reference = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.state` | `Bounds<NX, T>` | Range of the law's model state x. |
| `.input` | `Bounds<NU, T>` | Range of the held input `u_prev`, usually the actuator limits. |
| `.disturbance` | `Bounds<NDM, T>` | Range of the disturbance channels [d̂; d] (none: left out). |
| `.reference` | `Bounds<NR, T>` | Range of `y_ref` on the outputs the target holds (a regulator: left out). |

## Example call

```cpp
constexpr auto kRes = design::explicit_mpc<NR_max, NF_max>(result, design::ExplicitRange{.state = …, .input = …, .disturbance = …, .reference = …});
```

## Designs

- `design::explicit_mpc` its `range` argument

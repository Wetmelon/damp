# DisturbanceLimits

Bounds the disturbance estimate d̂, per disturbance state, in d's units.

Header <damp/design/actuator_limits.hpp>, Kind design::kind::DisturbanceLimits, Category Limits

## Description

Each update clamps `d̂` into these limits. A load past them (a wall the plant is held against, a sensor fault, a bad model) then does not wind up `d̂`, nor the target or the compensation that uses it, as an integrator's limits keep `ξ` from winding up. The limits are an option and not part of the tuning, because the filter's or the observer's gain is the same with or without them. Write each end as a number for one disturbance state, or as a flat brace list with one entry per state, as in `ActuatorLimits`: `DisturbanceLimits{.lower = -2.0, .upper = 2.0}` for one.

Without this option `d̂` is unbounded. The `Law` and the `::Tunable` of a `constexpr` LQ, MPC, MHE, or filter design then hold no box and no clamp, and `set_limits()` does not add one. The dense runtime, `Law<kRes, T>::Dense`, always holds a box, unbounded at first, that `set_limits()` can change. On a filter (`design::kalman`, `design::observer`) both its runtimes clamp: `FixedGainObserver` and the recursive `KalmanFilter`, whose covariance the clamp leaves as it is. `set_limits()` of a law, a filter, an MHE, a `PlantParameterEstimator`, a DOB, and an `InnovationDOB` takes this option, and `disturbance_limits()` returns it.

An LQ, MPC, MHE, filter, or `design::parameter_estimator` design without a disturbance model does not compile with this option, and neither does a design with a count other than its disturbance states (1 on a DOB or an `InnovationDOB`). Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::DisturbanceLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `detail::EndField<ND, T>` | Lowest estimate per disturbance state [units of d]; left out, unbounded. |
| `.upper` | `detail::EndField<ND, T>` | Highest estimate per disturbance state [units of d]; left out, unbounded. |

## Designs

- `design::adrc`

Bounds the disturbance estimate, in u's units: the most of a load, $f / b_0$, the law leans against.

- `design::dob`

- `design::innovation_dob`

- `design::kalman`

The result holds the box as `limits.disturbance`, and both runtimes clamp d̂ into it, `FixedGainObserver` and the recursive `KalmanFilter`. M, L, and P are those of the design without it.

- `design::mhe`

Holds d̂ inside hard rows at every window state. An LQG and an MPC clamp d̂ after the update; here the estimate of x is the one that fits the readings with d̂ inside its bounds. `MHE::set_limits()` moves them. Left out, the `Law<kRes, T>` of a `constexpr` design carries no rows for d̂, and its `::Dense` carries them unbounded until `set_limits` bounds them.

- `design::mpc`

Clamps `d̂` before the target and the QP read it. `set_limits()` moves it at run time, with an `InvariantSet` too.

- `design::observer`

The result holds the box as `limits.disturbance`, and each runtime of it clamps d̂ into the box after each update: `FixedGainObserver`, and on a design with a `KalmanNoise` the recursive `KalmanFilter` too. The gain is the same without it.

- `design::parameter_estimator`

The box that d̂ is clamped into after each reading taken, and at the start.

- `design::state_feedback`

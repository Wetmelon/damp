# DisturbanceLimits

Bounds the disturbance estimate d̂, per disturbance state, in d's units.

Header <damp/design/actuator_limits.hpp>, Kind design::kind::DisturbanceLimits, Category Limits

## Description

Each update clamps `d̂` into these limits. A load past them (a wall the plant is held against, a sensor fault, a bad model) then does not wind up `d̂`, nor the target or the compensation that uses it, as an integrator's limits keep `ξ` from winding up. The limits are an option and not part of the tuning, because the filter's or the observer's gain is the same with or without them. Write each end as a flat brace list with one entry per disturbance state, as in `ActuatorLimits`: `DisturbanceLimits{.lower = {-2.0}, .upper = {2.0}}` for one.

Without this option `d̂` is unbounded. The `Law` and the `::Tunable` of a `constexpr` LQ, MPC, or MHE design then hold no box and no clamp, and `set_limits()` refuses to add one. The dense runtime, `Law<kRes, T>::Dense`, always holds a box, unbounded at first, that `set_limits()` can change (`StateFeedbackLimits::disturbance`, `MPCLimits::disturbance`, `MHELimits::disturbance`). A DOB holds its box at run time in `DOBLimits::disturbance`, which `limits()` reads and `set_limits()` changes.

An LQ, MPC, or MHE design without a disturbance model does not compile with this option, and neither does a design with a count other than its disturbance states (1 on a DOB). Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::DisturbanceLimits{.lower = {…}, .upper = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `T[ND]` | Lowest estimate per disturbance state [units of d]; left out, unbounded. |
| `.upper` | `T[ND]` | Highest estimate per disturbance state [units of d]; left out, unbounded. |

## Designs

- `design::classical_dob`

- `design::dob`

- `design::mhe`

Holds d̂ inside hard rows at every window state. An LQG and an MPC clamp d̂ after the update; here the estimate of x is the one that fits the readings with d̂ inside its bounds. `MHE::set_limits()` moves them (`MHELimits::disturbance`). Left out, the `Law<kRes, T>` of a `constexpr` design carries no rows for d̂, and its `::Dense` carries them unbounded until `set_limits` bounds them.

- `design::mpc`

Clamps `d̂` before the target and the QP read it. `set_limits()` moves it at run time, with an `InvariantSet` too.

- `design::state_feedback`

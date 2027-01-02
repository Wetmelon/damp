# design::innovation_dob

Designs an innovation disturbance observer, which estimates a disturbance from the error of a prediction you form with your own model, linear or not.

Header <damp/estimation/dob.hpp>, Category Kalman filters and observers

## Overview

Each update moves the estimate d̂ by a share of the innovation ν = y − ŷ. When your prediction ŷ carries d̂, d̂ follows d as a first-order lag at the bandwidth. This observer takes no plant model, where `design::dob` inverts a nominal plant. The result runs on `InnovationDOB`, `InnovationDOB dob{res.as<float>()}` or `Law<kRes, float>`: each tick `dob.update(y_model, y)`, then `u = dob.compensate(u_nominal)`.

## Example

```cpp
// A motor's speed: J ω̇ = u + d, with u the torque command and d the torque the model leaves out [N·m]
constexpr double kTs = 1e-3;
constexpr double kJ = 2e-4; // [kg·m²]
constexpr auto   kDob = design::innovation_dob(
    {.bandwidth = 50.0, .leak_time = 2.0},
    kTs,
    design::DisturbanceLimits{.lower = -0.5, .upper = 0.5});

static constinit InnovationDOB dob{kDob.as<float>()}; // a failed design does not compile

// The prediction and the reading in the command's units, N·m: the speed times J/Ts
constexpr float kScale = static_cast<float>(kJ / kTs);
float           speed_last = 0.0F; // the last reading [rad/s]
float           u_last = 0.0F;     // the torque applied over the last period [N·m]

// Each tick, with the speed read and the speed loop's command
float tick(float speed, float u_nominal) {
    dob.update(kScale * speed_last + u_last + dob.disturbance_estimate(), kScale * speed); // ν = d − d̂
    const float u = dob.compensate(u_nominal); // u_nominal − d̂: the load cancelled
    speed_last = speed;
    u_last = u;
    return u;
}
```

## Description

- `design::innovation_dob(spec, Ts, opts...);`: Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr InnovationDOBResult<T> design::innovation_dob(
    const InnovationDOBSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

`compensate` subtracts d̂ from the command as it is, so d̂, the prediction, and the reading are all in the command's units. Form them from one period of your model, scaled to those units. For a motor's speed, $J \dot\omega = u + d$, one period reads $(J/T_s)\,\omega_k = (J/T_s)\,\omega_{k-1} + u_{k-1} + d$. The reading is then $(J/T_s)\,\omega_k$ and the prediction $(J/T_s)\,\omega_{k-1} + u_{k-1} + \hat d$, both in N·m, and the innovation is $d - \hat d$.

Each update is d̂ ← (1 − leak)·d̂ + `innovation_weight`·ν. The weight comes from the bandwidth ωb, and the lag is exact for a d held over the period. The leak comes from the time constant τ, `leak_time`. With τ = 0 (the default) or unbounded there is no leak, and the observer is an integrator.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `InnovationDOBSpec<T>` | The tuning: the bandwidth and the leak time. |
| `Ts` | `T` | The period between updates [s], finite and positive. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InnovationDeadband`: Makes a disturbance observer ignore an innovation smaller than the threshold.
Read more about InnovationDeadband →

### Limits

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.
Read more about DisturbanceLimits →

## Output arguments

The design, a `InnovationDOBResult`, with the per-sample innovation weight and leak it runs at Ts.

| Member | Meaning |
| --- | --- |
| `gains` | Bandwidth ωb and leak time constant τ. |
| `innovation_weight` | The share of the innovation an update takes, 1 − exp(−ωb·Ts). |
| `leak` | The share of d̂ an update forgets, 1 − exp(−Ts/τ) (0: an integrator). |
| `Ts` | Update sample period [s]. |
| `deadband` | Innovation deadband threshold (0 if disabled). |
| `limits` | Clamp box applied to d̂ (from `DisturbanceLimits`; unbounded if omitted). |
| `steady_state_gain` | `innovation_weight` / leak: the d̂ a constant innovation of 1, not fed back, settles at (0 for an integrator, which has none). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr InnovationDOBResult<U> as() const;
```

The result runs as `InnovationDOB`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | Ts is not finite and positive. |
| `invalid_parameter` | The bandwidth is not finite and positive; the leak time is negative or not finite; the weight or the leak is not finite at Ts; the `DisturbanceLimits` is not a box (an end is NaN or ±Inf, or the lower end is above the upper one); or the deadband is negative or not finite. |

## Algorithm

The innovation weight w and the leak are

$$
w = 1 - e^{-\omega_b T_s}, \qquad \text{leak} = 1 - e^{-T_s/\tau},
$$

each formed as $1 - e^{-x}$ without the cancellation at small x. With both, the pole is $e^{-T_s/\tau} - w$.

## References

- "Disturbance Observer-Based Control" (S. Li et al., CRC Press, 2016)

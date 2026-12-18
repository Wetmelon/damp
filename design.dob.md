# design::dob

Designs a first-order disturbance observer (DOB), which estimates a disturbance from the error of your own model's prediction. Each update moves the estimate d̂ by a share of the innovation ν = y − ŷ, which the caller forms. When the caller's prediction ŷ carries d̂, d̂ follows d as a first-order lag at the bandwidth. This observer takes no plant model, where `design::classical_dob` inverts a nominal plant. The result runs on DOB, `DOB<float> dob{res.as<float>()}` or `Law<kRes, float>`: each tick `dob.update(y_model, y)`, then `u = dob.compensate(u_nominal)`.

Header <damp/estimation/dob.hpp>, Category Estimation

## Description

- `design::dob(spec, Ts, opts...);`: Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr DOBResult<T> design::dob(const DOBSpec<T>& spec, T Ts, const Opts&... opts);
```

Each update is d̂ ← (1 − leak)·d̂ + `innovation_weight`·ν. The weight comes from the bandwidth ωb, and the lag is exact for a d held over the period. The leak comes from the time constant τ, `leak_time`. With τ = 0 (the default) or unbounded there is no leak, and the observer is an integrator.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDob = design::dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs, design::DisturbanceLimits{.lower = {-5.0}, .upper = {5.0}});
static constinit DOB<float> dob{kDob.as<float>()}; // a failed design does not compile
// each tick: dob.update(y_model, y); u = dob.compensate(u_nominal);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `DOBSpec<T>` | The tuning: the bandwidth and the leak time. |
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

The design, a `DOBResult`, with the per-sample innovation weight and leak it runs at Ts.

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

The result runs as `DOB`, or by name with `Law<kRes, T>`.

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

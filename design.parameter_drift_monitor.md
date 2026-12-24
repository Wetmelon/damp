# design::parameter_drift_monitor

Designs a monitor that detects when the plant has moved away from its model. The monitor tracks the magnitude of a residual, such as `FirstOrderPlantEstimator::residual()` or a filter's innovation, with two exponential averages. The fast one follows recent behavior and the slow one is the baseline. Their ratio, `drift_score()`, is about 1 while the model explains the data, and it rises when the plant changes faster than the estimator adapts. `drift_detected()` is true when the score is above `threshold`, once the baseline has had two slow time constants to form. Deploy the result as `ParameterDriftMonitor monitor{res.as<float>()}` or `Law<kRes, float>`, and call `monitor.update(residual)` each tick.

Header <damp/estimation/parameter_estimation.hpp>, Category Identification and adaptation

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDrift = design::parameter_drift_monitor({.fast_time = 0.02, .slow_time = 0.5}, kTs);
static constinit ParameterDriftMonitor monitor{kDrift.as<float>()}; // a failed design does not compile
// each tick: monitor.update(estimator.residual()); if (monitor.drift_detected()) { ... }
```

## Description

- `design::parameter_drift_monitor(spec, Ts, opts...);`: Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr ParameterDriftMonitorResult<T> design::parameter_drift_monitor(
    const ParameterDriftMonitorSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ParameterDriftMonitorSpec<T>` | Fast and slow averaging time constants [s], and the score above which drift is flagged. |
| `Ts` | `T` | Update sample period [s], finite and positive. |
| `opts` | `Opts...` | None: passing any option fails to compile. |

## Output arguments

Design result (`ParameterDriftMonitorResult`) holding the per-sample weights, warm-up count, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Fast/slow time constants and detection threshold. |
| `fast_weight` | Per-sample weight 1 − exp(−Ts/`fast_time`) for the recent average. |
| `slow_weight` | Per-sample weight 1 − exp(−Ts/`slow_time`) for the baseline average. |
| `warmup` | Warm-up sample count (two slow time constants) before drift can be flagged. |
| `Ts` | Update sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr ParameterDriftMonitorResult<U> as() const;
```

The result runs as `ParameterDriftMonitor`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | Either time constant or `threshold` is not finite and positive, `slow_time` is not above `fast_time`, or `Ts` is so short that the two weights round together. |

## Algorithm

Each update moves the two averages of the residual's magnitude toward it:

$$
f \leftarrow f + \alpha_f\,(|r| - f), \qquad s \leftarrow s + \alpha_s\,(|r| - s), \qquad
   \alpha = 1 - e^{-T_s/\tau}.
$$

The score is $f / s$. The tick compares $f$ with the threshold times $s$, so it divides by nothing.

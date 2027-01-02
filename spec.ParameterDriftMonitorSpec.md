# ParameterDriftMonitorSpec

Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor.

Header <damp/identification/parameter_estimation.hpp>, Category Adaptive control

## Description

Passed to `design::parameter_drift_monitor` and stored in `ParameterDriftMonitorResult::gains`: `design::parameter_drift_monitor({.fast_time = 0.2, .slow_time = 5.0, .threshold = 3.0}, Ts)`. Each average weights a new residual by $1 - e^{-T_s/\tau}$, so the same $\tau$ is the same memory at any sample rate.

## Fields

```cpp
design::ParameterDriftMonitorSpec{.fast_time = …, .slow_time = …, .threshold = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.fast_time` | `T` | Fast averaging time constant for recent residuals [s], finite and > 0; required: the design fails without it. |
| `.slow_time` | `T` | Slow averaging time constant for the baseline [s], finite and > `fast_time`; required: the design fails without it. |
| `.threshold` | `T` | `drift_score()` above which drift is flagged, finite and > 0 (default 3). |

## Example call

```cpp
constexpr auto kRes = design::parameter_drift_monitor(design::ParameterDriftMonitorSpec{.fast_time = …, .slow_time = …, .threshold = …}, kTs);
```

## Designs

- `design::parameter_drift_monitor` its `spec` argument

## Runtimes

- `ParameterDriftMonitor` its `set_gains`

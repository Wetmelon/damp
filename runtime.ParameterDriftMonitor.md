# ParameterDriftMonitor

Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one.

Header <damp/identification/parameter_estimation.hpp>, Category Adaptive control

## Description

Call `update(residual)` every tick, with `FirstOrderPlantEstimator::residual()` or a Kalman filter's innovation. `drift_score()` is the ratio of the two averages, about 1 while the model explains the data. `drift_detected()` is true when it is above the threshold, once the slow average has had two of its time constants to form. Identify the plant again when it fires, or check the estimate with an `AdaptationGate`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kDrift = design::parameter_drift_monitor({.fast_time = 0.02, .slow_time = 0.5}, kTs);
static constinit ParameterDriftMonitor monitor{kDrift.as<float>()}; // ParameterDriftMonitor<float>
// each tick: monitor.update(estimator.residual()); if (monitor.drift_detected()) { ... }
```

A residual that is not finite is refused (`last_status()`), and the averages stay. A failed design does not compile when constant-evaluated. At run time `valid()` is false and every update is refused.

## Designs

| Design | What it does |
| --- | --- |
| `parameter_drift_monitor` | Designs a monitor that detects when the plant has moved away from its model. |

## Construction

- `ParameterDriftMonitor();`: Constructs a monitor with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr ParameterDriftMonitor();
```

- `ParameterDriftMonitor(ParameterDriftMonitorResult<U> result);`: Constructs the monitor from a design in another scalar, converted with `.as<T>()`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<U>& result);
```

- `ParameterDriftMonitor(ParameterDriftMonitorResult<T> result);`: Constructs the monitor from its design: a failed one does not compile when constant-evaluated.

```cpp
constexpr ParameterDriftMonitor(const design::ParameterDriftMonitorResult<T>& result);
```

## Object functions

- `update(residual);`: Updates both averages with the magnitude of one residual.

```cpp
constexpr void update(T residual);
```

Refused (`last_status()`), nothing changed, for a residual that is not finite or on a monitor that is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `residual` | Residual of this tick, of either sign. |

- `drift_score();`: Returns the fast average over the slow one: about 1 while the model explains the data, 0 before a residual other than 0.

```cpp
constexpr T drift_score() const;
```

- `drift_detected();`: Returns true when the score is above the threshold, once two slow time constants of samples have been taken.

```cpp
constexpr bool drift_detected() const;
```

- `gains();`: Returns the time constants and the threshold it runs.

```cpp
constexpr design::ParameterDriftMonitorSpec<T> gains() const;
```

- `set_gains(g);`: Retunes the time constants and the threshold, the averages and the samples taken kept.

```cpp
constexpr bool set_gains(const design::ParameterDriftMonitorSpec<T>& g);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, on a monitor that is not `valid()` or for a tuning `design::parameter_drift_monitor` would refuse.

- `set_gains(result);`: Installs another design, in any scalar: the time constants and the threshold.

```cpp
template<typename U>
constexpr bool set_gains(const design::ParameterDriftMonitorResult<U>& result);
```

The averages and the samples taken stay. It starts a runtime that is not `valid()`, as one built from the design.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another `sample_time()`, or one this scalar cannot hold.

- `sample_time();`: Returns the period between updates the design was made for [s].

```cpp
constexpr T sample_time() const;
```

- `valid();`: Returns false when it was built from a failed design (or default-constructed).

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last update did with its residual: taken, or refused.

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Clears both averages, the warm-up, and the last status.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
| `Gains` | Where the gains live: void, the default, for members; `Law<kRes, T>` names the constants of a `constexpr` design here. |

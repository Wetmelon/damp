# design::step_train

Designs a step train, which alternates a command between two opposite levels for a set number of cycles.

Header <damp/identification/excitation/step_train.hpp>, Category Test signals

## Overview

Use it to excite a plant with repeated steps in both directions. Deploy the result as `StepTrain excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kTrain = design::step_train({.amplitude = 0.5, .hold = 0.2, .cycles = 4}, kTs);
static constinit StepTrain excitation{kTrain.as<float>()}; // StepTrain<float>
// each tick, until excitation.done(): u = u_op + excitation.step();
```

## Description

- `design::step_train(spec, Ts);`: Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts.

```cpp
template<typename T = double>
constexpr StepTrainResult<T> design::step_train(const StepTrainSpec<T>& spec, T Ts = T{0});
```

The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `StepTrainSpec<T>` | Level, hold time, and number of cycles. |
| `Ts` | `T` | Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`. |

## Output arguments

Design result (`StepTrainResult`) holding the spec, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]; 0 is for step(t) alone. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr StepTrainResult<U> as() const;
```

The result runs as `StepTrain`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is negative or not finite. |
| `invalid_parameter` | `amplitude` or `hold` is not finite and positive, or `cycles` is 0. |

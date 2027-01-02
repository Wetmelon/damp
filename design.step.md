# design::step

Designs a single step of a command, held for a set time or until the plant's output settles.

Header <damp/identification/excitation/step.hpp>, Category Test signals

## Overview

Use it to record a plant's step response. With a `settle_rate_tol`, the generator watches the plant's output and ends the step once the output has stopped moving, or at `max_hold`. Deploy the result as `Step excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kStep = design::step({.amplitude = 2.0, .min_hold = 0.1, .max_hold = 5.0, .settle_rate_tol = 0.01}, kTs);
static constinit Step excitation{kStep.as<float>()}; // Step<float>
// each tick, until excitation.done(): u = u_op + excitation.step(); excitation.observe(y);
```

## Description

- `design::step(spec, Ts);`: Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts.

```cpp
template<typename T = double>
constexpr StepResult<T> design::step(const StepSpec<T>& spec, T Ts);
```

The step is about 0: add it to the command that holds the plant at rest, `u = u_op + excitation.step()`. Record the time, the command, and the output from a few samples before the step until `done()`, and `design::fit_fopdt` fits a first-order-plus-dead-time model to the record, which `design::pid` tunes on. A `settle_rate_tol` ends the step once the output has settled, which is where the fit needs the record to end.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `StepSpec<T>` | Level, hold times, and settling tolerance. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`StepResult`) holding the spec, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr StepResult<U> as() const;
```

The result runs as `Step`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `amplitude` is not finite, `min_hold` is not finite and positive, `max_hold` is not finite or is below `min_hold`, or `settle_rate_tol` or `confirm_time` is negative or not finite. |

## Algorithm

The output's rate is the backward difference $(y_k - y_{k-1})/T_s$. A sample is quiet when $|y_k - y_{k-1}| \le r\,T_s$, with $r$ the `settle_rate_tol`. The step ends when consecutive quiet samples, counted from `min_hold` on, add up to `confirm_time`.

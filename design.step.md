# design::step

Designs a single step of a command, held for a set time or until the plant's output settles. Use it to record a plant's step response. With a `settle_rate_tol`, the generator watches the plant's output and ends the step once the output has stopped moving, or at `max_hold_s`. Deploy the result as `Step excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

Header <damp/estimation/excitation/step.hpp>, Category Test signals

## Description

- `design::step(config, Ts);`: Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts.

```cpp
template<typename T = double>
constexpr StepResult<T> design::step(const StepConfig<T>& config, T Ts);
```

```cpp
constexpr double kTs = 1e-3;
constexpr auto kStep = design::step({.amplitude = 2.0, .min_hold_s = 0.1, .max_hold_s = 5.0, .settle_rate_tol = 0.01}, kTs);
static constinit Step excitation{kStep.as<float>()}; // Step<float>
// each tick, until excitation.done(): u = excitation.step(); excitation.observe(y);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `config` | `StepConfig<T>` | Level, hold times, and settling tolerance. |
| `Ts` | `T` | Sample period of `step()` [s], finite and positive. |

## Output arguments

Design result (`StepResult`) holding the configuration, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `config` | The configuration, as given. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `Step`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `amplitude` is not finite, `min_hold_s` is not finite and positive, `max_hold_s` is not finite or is below `min_hold_s`, or `settle_rate_tol` or `settle_confirm_s` is negative or not finite. |

## Algorithm

The output's rate is the backward difference $(y_k - y_{k-1})/T_s$. A sample is quiet when $|y_k - y_{k-1}| \le r\,T_s$, with $r$ the `settle_rate_tol`. The step ends when consecutive quiet samples, counted from `min_hold_s` on, add up to `settle_confirm_s`.

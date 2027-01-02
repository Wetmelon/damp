# design::ramp

Designs a ramp, which moves a command from 0 to a target at a constant rate and holds it there.

Header <damp/identification/excitation/ramp.hpp>, Category Test signals

## Overview

Use it to take a plant to a test level without a step. Deploy the result as `Ramp excitation{res.as<float>()}`, and call `step()` once per tick. The command stays at the target after `done()`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kRamp = design::ramp({.target = -2.0, .rate = 4.0, .hold_at_end = 0.5}, kTs); // -2 after 0.5 s
static constinit Ramp excitation{kRamp.as<float>()}; // Ramp<float>
// each tick, until excitation.done(): u = u_op + excitation.step();
```

## Description

- `design::ramp(spec, Ts);`: Designs a ramp from its target, its rate, and its hold time, at the sample period Ts.

```cpp
template<typename T = double>
constexpr RampResult<T> design::ramp(const RampSpec<T>& spec, T Ts = T{0});
```

The ramp starts at 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and the command moves from `u_op` to `u_op + target`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `RampSpec<T>` | Target, rate, and hold time. |
| `Ts` | `T` | Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`. |

## Output arguments

Design result (`RampResult`) holding the spec, Ts, and the status.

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
constexpr RampResult<U> as() const;
```

The result runs as `Ramp`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is negative or not finite. |
| `invalid_parameter` | `target` is not finite, `rate` is not finite and positive, or `hold_at_end` is negative or not finite. |

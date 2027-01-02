# design::encoder_tracker

Designs an encoder tracker, which gives position and smoothed velocity from absolute counts.

Header <damp/encoder/tracker.hpp>, Category Kalman filters and observers

## Overview

Velocity comes from a second-order tracking loop on the reading, the encoder PLL, critically damped at its bandwidth. Position is the last reading, extrapolated by the velocity estimate between readings, or the loop's own estimate with `InterpolatePosition`. Deploy the result as `EncoderTracker tracker{res.as<float>()}` or `Law<kRes, float>`. Call `tracker.predict(dt)` each tick, with dt the time since the last tick, and `tracker.update(counts, dt)` on a reading, with dt the time since the last reading.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
// EncoderTracker<float>; a failed design does not compile
static constinit EncoderTracker tracker{kTracker.as<float>()};
// each tick, dt after the last: tracker.predict(dt);
// on a reading, dt_read after the last: tracker.update(counts, dt_read);
```

## Description

- `design::encoder_tracker(spec, Ts, opts...);`: Designs an encoder PLL's gains from its bandwidth, with a reading every Ts.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr EncoderTrackerResult<T> design::encoder_tracker(
    const EncoderTrackerSpec<T>& spec,
    T Ts,
    const Opts&... opts);
```

The loop is type 2, so it has no lag at constant velocity. The velocity estimate is the shaft velocity through $\omega_n^2 / (s + \omega_n)^2$, a delay of about $2 / \omega_n$. The gains place the loop's double pole at $-\omega_n$ with a reading every `Ts`, at any bandwidth. One of at most 0.5/Ts leaves the loop room for a reading that comes a period late.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `EncoderTrackerSpec<T>` | Tracking-loop bandwidth ωn [rad/s]. |
| `Ts` | `T` | Period between encoder readings [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::encoder_tracker

Two entries, the state the tracker starts from: its position in counts, then its velocity in counts/s, which `reset()` with no argument returns to. Another number of entries does not compile.

Read more about InitialEstimate →

### More

- `InterpolatePosition`: Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity.
Read more about InterpolatePosition →

## Output arguments

Design result (`EncoderTrackerResult`) holding kₚ, kᵢ, the starting state, and status.

| Member | Meaning |
| --- | --- |
| `gains` | Loop bandwidth ωn. |
| `kp` | Position correction gain, about 2·ωn [1/s]. |
| `ki` | Velocity correction gain, about ωn² [1/s²]. |
| `Ts` | Period between readings, at which the gains place the loop [s]. |
| `x0` | Initial state [position (counts), velocity (counts/s)] from `InitialEstimate` (0 if omitted). |
| `interpolate_position` | True when `InterpolatePosition` was passed. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr EncoderTrackerResult<U> as() const;
```

The result runs as `EncoderTracker`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | `bandwidth` is not finite and positive, a gain it gives is not, or an `InitialEstimate` entry is not finite. |

## Algorithm

The tracker predicts, then updates, every Ts, and the error in position and velocity has the characteristic polynomial $z^2 - (2 - k_p T_s - k_i T_s^2) z + (1 - k_p T_s)$. Matched to $(z - e^{-\omega_n T_s})^2$,

$$
k_p = \frac{1 - e^{-2\omega_n T_s}}{T_s},\qquad k_i = \frac{(1 - e^{-\omega_n T_s})^2}{T_s^2},
$$

which tend to $2\omega_n$ and $\omega_n^2$ at a small $\omega_n T_s$.

## References

- ODrive's encoder PLL, whose gains are the limits at a small ω_n·Ts: https://github.com/odriverobotics/ODrive/blob/fw-v0.5.6/Firmware/MotorControl/encoder.cpp

## Examples

encoder_velocity

Encoder velocity — the nameplate and the tracker designs the firmware deploys (single source of truth)

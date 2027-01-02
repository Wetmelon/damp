# design::complementary

Designs a complementary filter, which fuses a rate with a reading of the same quantity.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Overview

It trusts the rate above the crossover $1/\tau$ and the reading below it. Each tick propagates the estimate with the rate, then blends it toward the reading by $1 - \alpha$, where $\alpha = \tau / (\tau + dt)$. The crossover is therefore $1/\tau$ at any sample rate. `design::complementary({.tau = 0.5})` deploys as `ComplementaryFilter<T>`, which estimates an orientation. With `ScalarEstimate` the design deploys as `ComplementaryFilter<T, T>`, which estimates one scalar.

## Example

```cpp
// an orientation from a gyroscope and an accelerometer, in NED
constexpr auto kTilt = design::complementary({.tau = 0.5}); // [s]: the accelerometer below 2 rad/s
static constinit Law<kTilt, float> tilt;                     // a failed design does not compile
// each sample: q = tilt.step(accel, gyro, dt); dt the time since the last one

// an altitude from a barometer and a climb rate
constexpr auto kAltitude = design::complementary({.tau = 2.0}, design::ScalarEstimate{});
static constinit Law<kAltitude, float> altitude;
// each sample: h = altitude.step(baro_altitude, climb_rate, dt);
```

## Description

- `design::complementary(spec, opts...);`: Designs a complementary filter from its crossover time constant τ.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::complementary(const ComplementarySpec<T>& spec, const Opts&... opts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ComplementarySpec<T>` | Crossover time constant τ [s]. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimate (pick one)

- `OrientationEstimate`: Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope.
Read more about OrientationEstimate →

- `ScalarEstimate`: Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope.
Read more about ScalarEstimate →

### Frame

- `ReferenceFrame`: Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU.

#### On design::complementary

The frame of an orientation, NED by default. A `ScalarEstimate` has none, and refuses one at compile time.

Read more about ReferenceFrame →

## Output arguments

The design, a `ComplementaryResult`, with τ and the frame.

- `ComplementaryResult`: Holds a complementary filter design: its crossover time constant τ, and whether and why it failed.

Both `ComplementaryFilter<T>` (orientation) and `ComplementaryFilter<T, T>` (one scalar) are built from it. A filter built from a failed design does not compile when constant-evaluated, and the error names `status`. At run time that filter is not `valid()`.

| Member | Meaning |
| --- | --- |
| `gains` | Crossover time constant τ. |
| `frame` | Navigation frame of an orientation (a `ScalarEstimate` has none: NED). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ComplementaryResult<U, Estimate> as() const;
```

The result runs as `ComplementaryFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | `tau` is not finite and positive. |

## References

- "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)

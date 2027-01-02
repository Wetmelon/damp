# design::mahony

Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or from the first two alone.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Overview

It is the complementary filter on rotations: a proportional-integral correction turns the gyroscope's rates toward the directions that the accelerometer and the magnetometer give. The result runs on `MahonyFilter` (`MahonyFilter filt{res.as<float>()}`), or as `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)`, or `step(accel, gyro, dt)` without a magnetometer, takes its own dt, so the design takes no sample time. For a covariance, see `design::eskf_marg`.

## Example

```cpp
constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
static constinit MahonyFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
```

## Description

- `design::mahony(gains, opts...);`: Designs a Mahony filter from its proportional and integral gains.

```cpp
template<typename T = double, typename... Opts>
constexpr MahonyResult<T> design::mahony(const MahonyGains<T>& gains, const Opts&... opts);
```

On a `constexpr` design with Ki = 0, the `Law<kRes, T>` holds no bias estimate, and its `::Tunable` refuses a Ki other than 0.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `MahonyGains<T>` | The gains Kp and Ki, a `MahonyGains`. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Frame

- `ReferenceFrame`: Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU.

#### On design::mahony

The frame of the orientation, NED by default.

Read more about ReferenceFrame →

## Output arguments

The design, a `MahonyResult`, with the gains and the frame.

- `MahonyResult`: Holds a Mahony filter design: its gains Kp and Ki, and whether and why it failed.

A runtime built from a failed design does not compile when constant-evaluated, and the error names `status`. At run time it is not `valid()`.

| Member | Meaning |
| --- | --- |
| `gains` | Gains Kp and Ki. |
| `frame` | Navigation frame of the orientation. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr MahonyResult<U> as() const;
```

The result runs as `MahonyFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | `Kp` is not finite and positive, or `Ki` is negative or not finite. |

## Algorithm

With $a$ and $m$ the directions the accelerometer and the magnetometer read, in the body frame, and $R$ the rotation of the estimate $\hat q$, body to navigation frame, the orientation error is

$$
e = a \times R^\top u + m \times R^\top b, \qquad
   h = R\,m, \qquad b = \sqrt{h_x^2 + h_y^2}\;n + h_z\,\hat z ,
$$

with $u$ up and $n$ north in the navigation frame: $u = -\hat z$ and $n = \hat x$ in NED, $u = \hat z$ and $n = \hat y$ in ENU. The magnetic field's reference $b$ is the reading itself with its horizontal part turned north. Without a magnetometer, the second term is left out. The step integrates the bias estimate $\hat b$ and the corrected rates over dt:

$$
\dot{\hat b} = -K_i\,e, \qquad
   \dot{\hat q} = \tfrac12\,\hat q \otimes \bigl(\omega - \hat b + K_p\,e\bigr),
$$

with $\omega$ the gyroscope's rates.

## References

- "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony, Hamel & Pflimlin, 2008), IEEE TAC 53(5)

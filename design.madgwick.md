# design::madgwick

Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or from the first two alone.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Overview

Each step integrates the gyroscope's rates, and turns the estimate toward the directions that the accelerometer and the magnetometer give, at a rate the gain $\beta$ sets. It has one gain and no estimate of the gyroscope's bias. For a bias estimate, see `design::mahony`, and for a covariance too, `design::eskf_marg`. The result runs on `MadgwickFilter` (`MadgwickFilter filt{res.as<float>()}`), or as `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)`, or `step(accel, gyro, dt)` without a magnetometer, takes its own dt, so the design takes no sample time.

## Example

```cpp
constexpr auto kDesign = design::madgwick({.gyro_error = 0.05});
static constinit MadgwickFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
```

## Description

- `design::madgwick(gains, opts...);`: Designs a Madgwick filter from the gain β you choose.

```cpp
template<typename T = double, typename... Opts>
constexpr MadgwickResult<T> design::madgwick(const MadgwickGains<T>& gains, const Opts&... opts);
```

This form takes β itself, `design::madgwick({.beta = 0.1})`. The other form sets it from the gyroscope's error.

- `design::madgwick(spec, opts...);`: Designs a Madgwick filter from its gyroscope's measurement error.

```cpp
template<typename T = double, typename... Opts>
constexpr MadgwickResult<T> design::madgwick(const MadgwickSpec<T>& spec, const Opts&... opts);
```

The gain is the paper's rule, $\beta = \sqrt{3/4}\;\tilde\omega_\beta$, with $\tilde\omega_\beta$ the gyroscope's error (Madgwick, 2010, §3.6).

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `MadgwickGains<T>` | The gain β, a `MadgwickGains`. |
| `spec` | `MadgwickSpec<T>` | The gyroscope's error, a `MadgwickSpec`. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Frame

- `ReferenceFrame`: Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU.

#### On design::madgwick

The frame of the orientation, NED by default.

Read more about ReferenceFrame →

## Output arguments

The design, a `MadgwickResult`, with the gain β and the frame.

- `MadgwickResult`: Holds a Madgwick filter design: its gain β, and whether and why it failed.

A runtime built from a failed design does not compile when constant-evaluated, and the error names `status`. At run time it is not `valid()`.

| Member | Meaning |
| --- | --- |
| `gains` | Gain β. |
| `frame` | Navigation frame of the orientation. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr MadgwickResult<U> as() const;
```

The result runs as `MadgwickFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` | `madgwick(gains)` | `beta` is not finite and positive. |
| `invalid_parameter` | `madgwick(spec)` | `gyro_error` is not finite and positive. |

## Algorithm

With $a$ and $m$ the directions the accelerometer and the magnetometer read, in the body frame, and $R$ the rotation of the estimate $\hat q$, body to navigation frame, the orientation error is

$$
e = a \times R^\top u + m \times R^\top b, \qquad
   h = R\,m, \qquad b = \sqrt{h_x^2 + h_y^2}\;n + h_z\,\hat z ,
$$

with $u$ up and $n$ north in the navigation frame: $u = -\hat z$ and $n = \hat x$ in NED, $u = \hat z$ and $n = \hat y$ in ENU. The magnetic field's reference $b$ is the reading itself with its horizontal part turned north, so an error in the field's dip has no effect. Without a magnetometer, the second term is left out. The step integrates

$$
\dot{\hat q} = \tfrac12\,\hat q \otimes \omega + \beta\,\frac{g}{\lVert g \rVert}, \qquad
   g = \tfrac12\,\hat q \otimes e ,
$$

over dt, with $\omega$ the gyroscope's rates, then normalizes $\hat q$. The correction $g$ is the cross-product error of the Mahony filter, which is the direction of the paper's gradient $J^\top f$ on the unit sphere. The paper's gradient, over the four components of $\hat q$, also has a part along $\hat q$ that only changes its norm, and its normalization counts that part. Damp leaves it out, so the correction turns $\hat q$ at exactly 2β rad/s, where the paper's turns it slower while the error is large: the paper's reference code gives slightly different numbers.

## References

- "An efficient orientation filter for inertial and inertial/magnetic sensor arrays" (Madgwick, 2010)

# design::madgwick

Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer. Each step integrates the gyroscope's rates, and turns the estimate toward the directions that the accelerometer and the magnetometer give, at a rate the gain β sets. It has one gain and no estimate of the gyroscope's bias. For a bias estimate, see `design::mahony`, and for a covariance too, `design::eskf_marg`. The result runs on `MadgwickFilter`, `MadgwickFilter filt{res.as<float>()}` or `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)` takes its own dt, so the design takes no sample time.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

- `design::madgwick(gains);`: Designs a Madgwick filter from the gain β you choose.

```cpp
template<typename T = double>
constexpr MadgwickResult<T> design::madgwick(const MadgwickGains<T>& gains);
```

This form takes β itself, `design::madgwick({.beta = 0.1})`. The other form sets it from the gyroscope's error.

- `design::madgwick(spec);`: Designs a Madgwick filter from its gyroscope's measurement error.

```cpp
template<typename T = double>
constexpr MadgwickResult<T> design::madgwick(const MadgwickSpec<T>& spec);
```

The gain is the paper's rule, $\beta = \sqrt{3/4}\;\tilde\omega_\beta$, with $\tilde\omega_\beta$ the gyroscope's error (Madgwick, 2010, §3.6).

```cpp
constexpr auto kDesign = design::madgwick({.gyro_error = 0.05});
static constinit MadgwickFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `MadgwickGains<T>` | The gain β, a `MadgwickGains`. |
| `spec` | `MadgwickSpec<T>` | The gyroscope's error, a `MadgwickSpec`. |

## Output arguments

The design, a `MadgwickResult`, with the gain β.

| Member | Meaning |
| --- | --- |
| `gains` | Gain β. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `MadgwickFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | `beta` is not finite and positive. `madgwick(spec)`: `gyro_error` is not finite and positive. |

## Algorithm

With $a$ and $m$ the directions the accelerometer and the magnetometer read, in the body frame, and $R$ the rotation of the estimate $\hat q$, body to world, the orientation error is

$$
e = a \times R^\top z + m \times R^\top b, \qquad
   h = R\,m, \qquad b = \begin{bmatrix} 0 & \sqrt{h_x^2 + h_y^2} & h_z \end{bmatrix}^\top ,
$$

with $z$ up in the world frame. The magnetic field's reference $b$ is the reading itself with its horizontal part turned to the y axis, so an error in the field's dip has no effect. The gradient of the error is normalized, and the step integrates

$$
\dot{\hat q} = \tfrac12\,\hat q \otimes \omega + \beta\,\frac{g}{\lVert g \rVert}, \qquad
   g = \tfrac12\,\hat q \otimes e ,
$$

over dt, with $\omega$ the gyroscope's rates, then normalizes $\hat q$.

## References

- "An efficient orientation filter for inertial and inertial/magnetic sensor arrays" (Madgwick, 2010)

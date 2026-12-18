# design::mahony

Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer. It is the complementary filter on rotations: a proportional-integral correction turns the gyroscope's rates toward the directions that the accelerometer and the magnetometer give. The result runs on `MahonyFilter`, `MahonyFilter filt{res.as<float>()}` or `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)` takes its own dt, so the design takes no sample time. For a covariance, see `design::eskf_marg`.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

- `design::mahony(gains);`: Designs a Mahony filter from its proportional and integral gains.

```cpp
template<typename T = double>
constexpr MahonyResult<T> design::mahony(const MahonyGains<T>& gains);
```

On a `constexpr` design with Ki = 0, the `Law<kRes, T>` holds no integral, and its `::Tunable` refuses a Ki other than 0.

```cpp
constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
static constinit MahonyFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `gains` | `MahonyGains<T>` | The gains Kp and Ki, a `MahonyGains`. |

## Output arguments

The design, a `MahonyResult`, with the gains.

| Member | Meaning |
| --- | --- |
| `gains` | Gains Kp and Ki. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `MahonyFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | `Kp` is not finite and positive, or `Ki` is negative or not finite. |

## Algorithm

With $a$ and $m$ the directions the accelerometer and the magnetometer read, in the body frame, and $R$ the rotation of the estimate $\hat q$, body to world, the orientation error is

$$
e = a \times R^\top z + m \times R^\top b, \qquad
   h = R\,m, \qquad b = \begin{bmatrix} 0 & \sqrt{h_x^2 + h_y^2} & h_z \end{bmatrix}^\top ,
$$

with $z$ up in the world frame. The magnetic field's reference $b$ is the reading itself with its horizontal part turned to the y axis. The step integrates the corrected rates over dt:

$$
\dot{\hat q} = \tfrac12\,\hat q \otimes \Bigl(\omega + K_p\,e + K_i \int e\,dt\Bigr),
$$

with $\omega$ the gyroscope's rates.

## References

- "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony, Hamel & Pflimlin, 2008), IEEE TAC 53(5)

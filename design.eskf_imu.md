# design::eskf_imu

Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance.

Header <damp/estimation/eskf.hpp>, Category Attitude and navigation

## Overview

It is an error-state Kalman filter. The gyroscope's rates carry the orientation from one sample to the next, and the accelerometer corrects roll and pitch. Yaw is not observable without a heading reading, and drifts with the gyroscope. With a magnetometer, use `design::eskf_marg`. Use this one where the magnetic field is not usable, such as near a steel structure.

## Example

```cpp
constexpr auto kDesign = design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3});
static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, dt); dt the time since the last one
```

## Description

- `design::eskf_imu(noise);`: Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors.

```cpp
template<typename T = double>
constexpr ESKFResult<6, 3, T> design::eskf_imu(const AttitudeNoise<T>& noise);
```

The result runs on `ESKFOrientationFilter`, whose `step(accel, gyro, dt)` takes its own dt. The noise is integrated over it, so the design takes no sample time. The orientation is in NED, and in ENU when the step is given gravity in ENU, `gravity_nav(NavFrame::ENU, kStandardGravity<float>)`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `noise` | `AttitudeNoise<T>` | The noise of the gyroscope and the accelerometer and the initial uncertainty, an `AttitudeNoise`. Its `mag_std` is not read. |

## Output arguments

The design, an `ESKFResult` with 6 error states and 3 readings.

- `ESKFResult`: Holds an error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed.

It runs on `ESKFOrientationFilter`, `INSNavigator`, or `ErrorStateKalmanFilter`. Q is a density on the rate of the error state, not a covariance per step: each predict integrates it over its own dt, so the result holds no sample time. Use `.as<float>()` for embedded deployment. A runtime built from a failed design does not compile when constant-evaluated, and the error names `status`. At run time it is not `valid()`.

| Member | Meaning |
| --- | --- |
| `Q` | Process-noise density on the rate of the error state, which predict integrates over each dt. |
| `R` | Covariance of one sample's readings. |
| `P0` | Initial covariance of the error state. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ESKFResult<NDX, NY, U> as() const;
```

The result runs as `ESKFOrientationFilter` or `ErrorStateKalmanFilter`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_weights` | A field other than `mag_std` is negative or not finite, or `accel_std` is 0. A reading with no noise would leave the innovation covariance singular, since the accelerometer observes two axes of the three. |

## Algorithm

The error state is $\delta x = [\delta\theta;\ \delta b_g]$, the rotation error in the body frame and the error of the bias. The design forms, with $\sigma_g$ the field `gyro_density`, $\sigma_{bg}$ the field `gyro_bias_walk`, and $\sigma_a$ the field `accel_std`,

$$
Q_c = \begin{bmatrix} \tfrac12 \sigma_g^2 I_3 & 0 \\ 0 & \sigma_{bg}^2 I_3 \end{bmatrix}, \qquad
   R = \sigma_a^2 I_3 ,
$$

and a diagonal $P_0$ from the initial standard deviations. The ½ is not a typo: $\sigma_g$ is a one-sided density, whose white noise has the intensity $\tfrac12\sigma_g^2$ (`AttitudeNoise` gives the conversion from the other conventions). The page of `ESKFOrientationFilter` gives the step.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6

## See also

- `design::eskf_marg`, the same filter with a magnetometer

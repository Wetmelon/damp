# design::eskf_marg

Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the gyroscope's bias with their covariance.

Header <damp/estimation/eskf.hpp>, Category Attitude and navigation

## Overview

Such an IMU is a MARG sensor (magnetic, angular rate, and gravity), or a 9-axis IMU. It is an error-state Kalman filter. The gyroscope's rates carry the orientation from one sample to the next, the accelerometer corrects roll and pitch, and the magnetometer corrects yaw where the local field is usable. Without a magnetometer, use `design::eskf_imu`. For a filter with one or two gains and no covariance, see `design::madgwick` and `design::mahony`.

## Example

```cpp
constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
                                            .accel_std = 0.3, .mag_std = 3.0}); // mag_std in µT
static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // a failed design does not compile
// each sample: q = filt.step(accel, gyro, mag, dt, gravity, field); dt the time since the last one
```

## Description

- `design::eskf_marg(noise);`: Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise.

```cpp
template<typename T = double>
constexpr ESKFResult<6, 6, T> design::eskf_marg(const AttitudeNoise<T>& noise);
```

The result runs on `ESKFOrientationFilter`, whose `step(accel, gyro, mag, dt, g_nav, m_nav)` takes its own dt. The noise is integrated over it, so the design takes no sample time. Give the step the local magnetic field as `m_nav`, in the units of the reading and of `mag_std`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `noise` | `AttitudeNoise<T>` | The noise of the three sensors and the initial uncertainty, an `AttitudeNoise`. |

## Output arguments

The design, an `ESKFResult` with 6 error states and 6 readings, the accelerometer's and then the magnetometer's.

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
| `bad_weights` | A field is negative or not finite, or `accel_std` or `mag_std` is 0. A reading with no noise would leave the innovation covariance singular, since each sensor observes two axes of the three. |

## Algorithm

The error state, $Q_c$ and $P_0$ are those of `design::eskf_imu`. The readings' covariance is $R = \operatorname{blkdiag}(\sigma_a^2 I_3,\ \sigma_m^2 I_3)$, with $\sigma_m$ the field `mag_std`. The page of `ESKFOrientationFilter` gives the step.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6

## See also

- `design::eskf_imu`, the same filter without a magnetometer

## Examples

eskf

MARG attitude ESKF — the nameplate and the design the firmware deploys (single source of truth)

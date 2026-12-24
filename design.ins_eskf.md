# design::ins_eskf

Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases. The IMU carries the estimate from one sample to the next, and aiding readings (a GNSS or camera position, a velocity, a heading, an orientation) correct it when they arrive. The estimator is an error-state Kalman filter with 15 states. For an orientation alone, see `design::eskf_imu` and `design::eskf_marg`.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation

## Example

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5}); // [m], a GNSS fix's
static constinit InsNavigator nav{kDesign.as<float>(), NavFrame::ENU}; // a failed design does not compile
// each IMU sample: nav.predict(imu, dt);
// each GNSS fix: nav.update_position(enu_from_geodetic(fix, origin).as<float>());
```

## Description

- `design::ins_eskf(noise);`: Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading.

```cpp
template<typename T = double>
constexpr ESKFResult<kInsErrorDim, kInsMeasDim, T> design::ins_eskf(const InsNoise<T>& noise);
```

The result runs on `InsNavigator`, whose `predict(imu, dt)` takes its own dt. The noise is integrated over it, so the design takes no sample time. The covariance of the position reading is the default of `InsNavigator::update_position`. The other readings bring their own.

The navigator is in NED unless its constructor is given `NavFrame::ENU`, as here. A GNSS receiver gives latitude, longitude, and height: `enu_from_geodetic` (or `ned_from_geodetic` in NED) turns each fix into meters about an origin, the position `update_position` takes.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `noise` | `InsNoise<T>` | The noise of the IMU and of the position reading and the initial uncertainty, an `InsNoise`. |

## Output arguments

The design, an `ESKFResult` with 15 error states and 3 readings. Its `R` is the covariance of a position reading, which `InsNavigator::update_position` takes when it is given none.

- `ESKFResult`: Error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed.

It runs on `ESKFOrientationFilter`, `InsNavigator`, or `ErrorStateKalmanFilter`. Qc is a density on the rate of the error state, not a covariance per step: each predict integrates it over its own dt, so the result holds no sample time. Use `.as<float>()` for embedded deployment. A runtime built from a failed design does not compile when constant-evaluated, and the error names `status`. At run time it is not `valid()`.

| Member | Meaning |
| --- | --- |
| `Qc` | Process-noise density on the rate of the error state, which predict integrates over each dt. |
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

The result runs as `ESKFOrientationFilter`, `ErrorStateKalmanFilter`, or `InsNavigator`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_weights` | A field is negative or not finite, or `position_std` is 0. |

## Algorithm

The error state is $\delta x = [\delta\theta;\ \delta v;\ \delta p;\ \delta b_g;\ \delta b_a]$, with the rotation error $\delta\theta$ in the body frame. With $\sigma_g$ and $\sigma_a$ the densities of the gyroscope and the accelerometer, and $\sigma_{bg}$ and $\sigma_{ba}$ the walks of their biases, the design forms

$$
Q_c = \operatorname{blkdiag}\bigl(\tfrac12\sigma_g^2 I_3,\ \tfrac12\sigma_a^2 I_3,\ 0,\ \sigma_{bg}^2 I_3,\ \sigma_{ba}^2 I_3\bigr), \qquad
   R = \sigma_p^2 I_3 ,
$$

and a diagonal $P_0$ from the initial standard deviations. The position has no noise of its own: the navigator integrates $Q_c$ through the transition over each step, so the accelerometer's noise reaches the position through the velocity, and the walk of a bias reaches the orientation or the velocity it drives. The covariances that couple them are exact to second order in dt.

## References

- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
- "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)

## Examples

ins_navigator

15-state INS navigator — the nameplate and the design the firmware deploys (single source of truth)

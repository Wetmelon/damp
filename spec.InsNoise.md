# InsNoise

Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation specs

## Description

- `gyro_density` and `accel_density` are densities, since the IMU drives the estimate between aiding readings. Take them from the datasheet's noise densities N, one-sided amplitude densities. Each white noise has the intensity N²/2, and its angle or velocity random walk, the Allan deviation at 1 s, is N/√2.

- `gyro_bias_walk` and `accel_bias_walk` are the random-walk coefficients K of the two biases, with the intensity K². The navigator integrates the densities over each step's dt, so one design runs at any rate.

- `position_std` is the standard deviation of one position reading, not scaled by the sample time.

- The fields that start with `initial_` are one standard deviation of the error at start-up.

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
```

## Fields

```cpp
design::InsNoise{.gyro_density = …, .accel_density = …, .gyro_bias_walk = …, .accel_bias_walk = …, .position_std = …, .initial_attitude_std = …, .initial_velocity_std = …, .initial_position_std = …, .initial_gyro_bias_std = …, .initial_accel_bias_std = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.gyro_density` | `T` | White noise of the gyroscope, the datasheet's one-sided amplitude density [rad/s/√Hz], ≥ 0 (default 0). |
| `.accel_density` | `T` | White noise of the accelerometer, the datasheet's one-sided amplitude density [m/s²/√Hz], ≥ 0 (default 0). |
| `.gyro_bias_walk` | `T` | Random-walk coefficient K of the gyroscope's bias [rad/s/√s], ≥ 0 (default 0): the bias drifts by K·√t in t seconds, 1σ. |
| `.accel_bias_walk` | `T` | Random-walk coefficient K of the accelerometer's bias [m/s²/√s], ≥ 0 (default 0): the bias drifts by K·√t in t seconds, 1σ. |
| `.position_std` | `T` | Noise of one position reading, 1σ per axis [m], > 0 (default 1), used by an `update_position` without a covariance of its own. |
| `.initial_attitude_std` | `T` | Initial error of the orientation, 1σ per axis [rad], ≥ 0 (default 0.1). |
| `.initial_velocity_std` | `T` | Initial error of the velocity, 1σ per axis [m/s], ≥ 0 (default 1). |
| `.initial_position_std` | `T` | Initial error of the position, 1σ per axis [m], ≥ 0 (default 10). |
| `.initial_gyro_bias_std` | `T` | Initial error of the gyroscope's bias, 1σ per axis [rad/s], ≥ 0 (default 0.01). |
| `.initial_accel_bias_std` | `T` | Initial error of the accelerometer's bias, 1σ per axis [m/s²], ≥ 0 (default 0.1). |

## Designs

- `design::ins_eskf` its `noise` argument

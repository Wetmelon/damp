# INSNoise

Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty.

Header <damp/estimation/ins_eskf.hpp>, Category Attitude and navigation

## Description

- `gyro_density` and `accel_density` are densities, since the IMU drives the estimate between aiding readings, and both are required. Take them from the datasheet's noise densities N, one-sided amplitude densities: each white noise has the intensity N²/2, as in `design::AttitudeNoise`, and as MATLAB®'s `gyroparams` and `accelparams` read `NoiseDensity` with their default `NoiseType`. Kalibr's noise densities and IEEE 952's angle and velocity random walks, the Allan deviation at τ = 1 s, are N/√2: give √2 times them. No value stands for one left out: 0 is a perfect sensor, whose covariance collapses.

- `gyro_bias_walk` and `accel_bias_walk` are the random-walk coefficients K of the two biases, with the intensity K²: IEEE 952's rate random walk and Kalibr's `gyroscope_random_walk` and `accelerometer_random_walk`. A bias drifts by K·√t in t seconds, 1σ. 0, the default, is a bias that does not move. The navigator integrates the densities over each step's dt, so one design runs at any rate.

- `position_std` is the standard deviation of one position reading, not scaled by the sample time.

- The fields that start with `initial_` are one standard deviation of the error at start-up.

```cpp
constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
                                           .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
                                           .position_std = 0.5});
```

## Fields

```cpp
design::INSNoise{.gyro_density = …, .accel_density = …, .gyro_bias_walk = …, .accel_bias_walk = …, .position_std = …, .initial_attitude_std = …, .initial_velocity_std = …, .initial_position_std = …, .initial_gyro_bias_std = …, .initial_accel_bias_std = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.gyro_density` | `T` | Gives the gyroscope's white noise, the datasheet's one-sided amplitude density [rad/s/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan deviation at 1 s. |
| `.accel_density` | `T` | Gives the accelerometer's white noise, the datasheet's one-sided amplitude density [m/s²/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan deviation at 1 s. |
| `.gyro_bias_walk` | `T` | Random-walk coefficient K of the gyroscope's bias [rad/s/√s], ≥ 0 (default 0, a bias that does not move). |
| `.accel_bias_walk` | `T` | Random-walk coefficient K of the accelerometer's bias [m/s²/√s], ≥ 0 (default 0, a bias that does not move). |
| `.position_std` | `T` | Noise of one position reading, 1σ per axis [m], > 0 (default 1), used by an `update_position` without a covariance of its own. |
| `.initial_attitude_std` | `T` | Initial error of the orientation, 1σ per axis [rad], ≥ 0 (default 0.1). |
| `.initial_velocity_std` | `T` | Initial error of the velocity, 1σ per axis [m/s], ≥ 0 (default 1). |
| `.initial_position_std` | `T` | Initial error of the position, 1σ per axis [m], ≥ 0 (default 10). |
| `.initial_gyro_bias_std` | `T` | Initial error of the gyroscope's bias, 1σ per axis [rad/s], ≥ 0 (default 0.01). |
| `.initial_accel_bias_std` | `T` | Initial error of the accelerometer's bias, 1σ per axis [m/s²], ≥ 0 (default 0.1). |

## Designs

- `design::ins_eskf` its `noise` argument

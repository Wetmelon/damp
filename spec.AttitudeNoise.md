# AttitudeNoise

Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty.

Header <damp/estimation/eskf.hpp>, Category Attitude and navigation specs

## Description

- `gyro_density` and `gyro_bias_walk` are densities, since the gyroscope's noise drives the estimate between readings. The filter integrates both over each step's dt, so one design runs at any rate, and through a late or missed sample.

- `gyro_density` is required. It is the datasheet's rate noise density N, a one-sided amplitude density, whose intensity is N²/2. MATLAB®'s `gyroparams` reads its `NoiseDensity` so with its default `NoiseType`, `"double-sided"`. Kalibr's `gyroscope_noise_density` and IEEE 952's angle random walk, the Allan deviation at τ = 1 s in rad/√s, are the intensity's square root, N/√2: give √2 times either. No value stands for one left out: 0 is a perfect gyroscope, whose covariance collapses.

- `gyro_bias_walk` is the random-walk coefficient K of the bias, with the intensity K²: IEEE 952's rate random walk, read on the Allan deviation's slope of +½ at τ = 3 s, and Kalibr's `gyroscope_random_walk`. The bias drifts by K·√t in t seconds, 1σ. 0, the default, is a bias that does not move.

- `accel_std` and `mag_std` are the standard deviations of one reading, as the firmware gets it. Do not scale them by the sample time. Log the sensor at rest and take its standard deviation, or take σ = ASD·√B from a datasheet, with B the noise bandwidth of the sensor's configured filter (`reading_variance` gives σ²).

- The fields that start with `initial_` are one standard deviation of the error at start-up.

```cpp
constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
                                            .accel_std = 0.3, .mag_std = 3.0});
```

## Fields

```cpp
design::AttitudeNoise{.gyro_density = …, .gyro_bias_walk = …, .accel_std = …, .mag_std = …, .initial_attitude_std = …, .initial_gyro_bias_std = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.gyro_density` | `T` | White noise of the gyroscope, the datasheet's rate noise density N, a one-sided amplitude density [rad/s/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan deviation at 1 s. |
| `.gyro_bias_walk` | `T` | Random-walk coefficient K of the gyroscope's bias [rad/s/√s], ≥ 0 (default 0, a bias that does not move). |
| `.accel_std` | `T` | Noise of one accelerometer reading, 1σ per axis [m/s²], > 0. |
| `.mag_std` | `T` | Noise of one magnetometer reading, 1σ per axis, in the reading's units, > 0 (`design::eskf_imu` does not read it). |
| `.initial_attitude_std` | `T` | Initial error of the orientation, 1σ per axis [rad], ≥ 0 (default 0.1). |
| `.initial_gyro_bias_std` | `T` | Initial error of the gyroscope's bias, 1σ per axis [rad/s], ≥ 0 (default 0.01). |

## Designs

- `design::eskf_imu` its `noise` argument

- `design::eskf_marg` its `noise` argument

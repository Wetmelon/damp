# MadgwickSpec

Sets a Madgwick filter's gain from its gyroscope's measurement error.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation specs

## Description

The gain is the paper's rule, $\beta = \sqrt{3/4}\;\tilde\omega_\beta$, with $\tilde\omega_\beta$ the zero-mean error of the gyroscope on each axis (Madgwick, 2010, §3.6). A larger error trusts the accelerometer and the magnetometer more, and the gyroscope less. To give the gain itself, use `MadgwickGains`.

## Fields

```cpp
design::MadgwickSpec{.gyro_error = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.gyro_error` | `T` | Zero-mean measurement error of the gyroscope on each axis [rad/s], finite and > 0. |

## Designs

- `design::madgwick` its `spec` argument

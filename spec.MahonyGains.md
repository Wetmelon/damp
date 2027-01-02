# MahonyGains

Sets the proportional and integral gains of a Mahony filter, which act on the orientation error.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Kp sets the filter's crossover. Below it the accelerometer and the magnetometer set the orientation, and above it the gyroscope does. In tilt, with the accelerometer alone, the crossover is Kp, and with Ki = 0 the filter is `ComplementaryFilter`'s blend with τ = 1/Kp. The magnetometer adds to that correction, up to a crossover of 2·Kp. In heading the crossover is $K_p \cos^2\delta$, with $\delta$ the dip of the magnetic field: 0.25·Kp at a dip of 60°.

Ki integrates the error into an estimate of the gyroscope's bias. Where the crossover is Kp, the linearized error has the characteristic polynomial $s^2 + K_p s + K_i$, so Ki = Kp²/4 is critically damped.

`MahonyFilter::gains()` and `set_gains()` read the gains and change them at run time.

## Fields

```cpp
design::MahonyGains{.Kp = …, .Ki = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Kp` | `T` | Proportional gain [rad/s], finite and > 0. |
| `.Ki` | `T` | Integral gain [rad/s²], finite and ≥ 0 (0, the default, estimates no gyroscope bias). |

## Example call

```cpp
constexpr auto kRes = design::mahony(design::MahonyGains{.Kp = …, .Ki = …});
```

## Designs

- `design::mahony` its `gains` argument

## Runtimes

- `MahonyFilter` its `set_gains`

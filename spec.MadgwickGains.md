# MadgwickGains

Gives the gain β of a Madgwick filter directly.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

β is the size of the correction toward the accelerometer and the magnetometer, as the magnitude of a quaternion's derivative. The correction turns the estimate at 2β rad/s, whatever the size of the error. A larger β trusts the two sensors more, and the gyroscope less. To set it from the gyroscope's error, use `MadgwickSpec`.

`MadgwickFilter::gains()` and `set_gains()` read it and change it at run time.

## Fields

```cpp
design::MadgwickGains{.beta = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.beta` | `T` | Gain β, the magnitude of the correction's quaternion derivative [rad/s], finite and > 0. |

## Example call

```cpp
constexpr auto kRes = design::madgwick(design::MadgwickGains{.beta = …});
```

## Designs

- `design::madgwick` its `gains` argument

## Runtimes

- `MadgwickFilter` its `set_gains`

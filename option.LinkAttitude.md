# LinkAttitude

Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns.

Header <damp/kinematics/serial_arm_pose.hpp>, Kind design::kind::LinkAttitude, Category Robot kinematics

## Description

Without it the chain's base frame is the world. With it, the filter runs an `ESKFOrientationFilter` on the IMU of DH frame `frame`, and that frame's attitude places the whole chain in the world.

## Fields

```cpp
design::LinkAttitude{.frame = …, .noise = …, .accel_gate = …, .nav = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frame` | `size_t` | DH frame that carries the attitude, 0 (the base) to N. |
| `.noise` | `AttitudeNoise<T>` | The IMU's noise, as `eskf_imu` takes it (required: `.gyro_density` and `.accel_std` have no default). |
| `.accel_gate` | `T` | Skip the accelerometer when \| \|a\|/g − 1 \| is past this, ≥ 0 (0: never skip). |
| `.nav` | `NavFrame` | The world's axes, for gravity (default ENU, z up, so `update_height` reads a height; the attitude filters alone default to NED). |

## Designs

- `design::serial_arm_pose`

# ArmPoseNoise

Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings.

Header <damp/kinematics/serial_arm_pose.hpp>, Kind design::kind::ArmPoseNoise, Category Robot kinematics

## Description

Each field is one standard deviation, an angle's in rad and a length's in the arm's length unit: a revolute joint takes the angle fields, a prismatic one the length fields. A joint's angle between readings is its neighbours' gyros integrated, so its uncertainty grows as a random walk: `angle_walk` is that walk's deviation after one second, and the filter integrates it over each tick's dt. A prismatic joint is not seen by the gyros at all, and `length_walk` is how far the stroke may move in a second. A reading's deviation is that of one reading, with no sample-time scaling.

No length has a default, since the arm's unit is yours: an arm with a prismatic joint needs `length_walk` and `initial_length_std`. A reading's deviation left out says that the arm has no such reading: its update is refused unless the call gives the variance.

## Fields

```cpp
design::ArmPoseNoise{.angle_walk = …, .length_walk = …, .initial_angle_std = …, .initial_length_std = …, .angle_std = …, .length_std = …, .position_std = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.angle_walk` | `T` | A revolute joint's random walk, 1σ after 1 s [rad/√s], ≥ 0. |
| `.length_walk` | `T` | A prismatic joint's, 1σ after 1 s [length/√s], > 0 on an arm that has one. |
| `.initial_angle_std` | `T` | A revolute joint's start, 1σ [rad], ≥ 0. |
| `.initial_length_std` | `T` | A prismatic joint's start, 1σ [length], > 0 on an arm that has one. |
| `.angle_std` | `T` | An encoder's reading of a revolute joint, 1σ [rad]: `update_joint`'s noise (left out: none). |
| `.length_std` | `T` | A length sensor's reading of a prismatic joint, 1σ [length]: `update_joint`'s noise (left out: none). |
| `.position_std` | `T` | A position reading of a frame, 1σ per axis [length]: `update_position`'s noise (left out: none). |

## Example call

```cpp
constexpr auto kRes = design::serial_arm_pose(chain, design::ArmPoseNoise{.angle_walk = …, .length_walk = …, .initial_angle_std = …, .initial_length_std = …, .angle_std = …, .length_std = …, .position_std = …});
```

## Designs

- `design::serial_arm_pose` its `noise` argument

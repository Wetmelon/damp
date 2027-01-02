# IMUMounts

Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it.

Header <damp/kinematics/serial_arm_pose.hpp>, Kind design::kind::IMUMounts, Category Robot kinematics

## Description

One quaternion per DH frame, base first, each turning the IMU's axes into the frame's. List them, or set `orientation` entry by entry on an `IMUMounts` of N + 1, whose entries start at the identity. Another count than the arm's N + 1 frames does not compile. Left out, every IMU is aligned with its frame and the filter turns no reading. Where an IMU sits along its link matters only to a `LinkLevels`, which takes the positions.

## Fields

```cpp
design::IMUMounts{.orientation = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.orientation` | `damp::array<Quaternion<T>, M>` | From the IMU's axes to its frame's, one per DH frame {0,…,N}. |

## Designs

- `design::serial_arm_pose`

# LinkLevels

Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor.

Header <damp/kinematics/serial_arm_pose.hpp>, Kind design::kind::LinkLevels, Category Robot kinematics

## Description

Each accelerometer shows which way is up in its link, and the difference between two links is the joint between them. The filter reads them on every tick. An accelerometer also feels the arm move, so the filter takes out the motion that the gyros show, and a machine that swings or digs does not lean its estimate.

- A level says nothing about a turn around the vertical, such as an excavator's swing. The filter takes from each joint what its axis shows, and nothing where the axis is vertical: give that joint an encoder, and read it with `update_joint`.

- On a slope every link leans alike, and the lean drops out. The base's z has to point up, roughly: an arm mounted on a wall, or on a machine that rolls far over, needs a `LinkAttitude` too.

- It takes no stroke of a prismatic joint, and takes a stroke to move slowly.

```cpp
constexpr auto kPose = design::serial_arm_pose(
    kArm.chain,
    design::ArmPoseNoise{.angle_walk = 0.01, .initial_angle_std = 0.5},
    design::LinkLevels{.angle_std = 0.1}
);
```

With `.angle_walk` it sets how fast a joint follows its levels: in about `.angle_std` · √Ts / `.angle_walk` seconds, 0.6 s for the numbers above at 250 Hz. A slower filter averages more noise, and a gyro's bias then turns a joint by more, by the bias times that time.

## Fields

```cpp
design::LinkLevels{.angle_std = …, .position = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.angle_std` | `T` | One tick's level of one joint, 1σ [rad], > 0 (required): the accelerometers' noise over g, and the noise of the motion taken out, which the gyros' noise over Ts makes several times larger. |
| `.position` | `damp::array<Vec3<T>, M>` | Where each IMU sits in its link's DH frame [length], base first. Left out: at the frame's origin, which is the link's far end. |

## Designs

- `design::serial_arm_pose`

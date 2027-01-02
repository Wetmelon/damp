# Arm readings and simulated IMUs

Estimates a serial arm's joints from an IMU on each link, with an optional attitude filter on one link and sparse encoder, length, and position readings.

Header <damp/kinematics/serial_arm_pose.hpp>, Category Robot kinematics

## Overview

The state is the arm's joint vector $q \in \mathbb{R}^{N}$ on its `DHChain`, plus the attitude of one chosen DH frame (an undercarriage, or the house above the swing). The link orientations follow from q by forward kinematics, so they are not free $\mathrm{SO}(3)$ states that can drift apart.

Opt-in, outside control.hpp. `SerialArmPoseFilter` is the runtime, `design::serial_arm_pose` its design, and `synthetic_arm_imus` makes its readings for a SIL.

## kinematics::PositionAxes

Selects which world components of a frame's position a reading gives.

All three for a marker (mocap, IR), `z_only()` for a laser plane or another height.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `bool` | Fuse x. |
| `y` | `bool` | Fuse y. |
| `z` | `bool` | Fuse z. |

- `all();`: Returns x, y, and z.

```cpp
static constexpr PositionAxes all();
```

- `z_only();`: Returns the height alone.

```cpp
static constexpr PositionAxes z_only();
```

- `xy();`: Returns the horizontal position alone.

```cpp
static constexpr PositionAxes xy();
```

## Functions

- `kinematics::arm_frames_world(arm, q, R0);`: Returns the world poses of an arm's DH frames {0,…,N}, the chain's origin at the world's and its base turned by R0.

```cpp
template<size_t N, typename T>
constexpr damp::array<Pose<T>, N + 1> arm_frames_world(
    const SerialArm<N, T>& arm,
    const damp::array<T, N>& q,
    const Quaternion<T>& R0 = Quaternion<T>::identity());
```

| Argument | Meaning |
| --- | --- |
| `arm` | The arm. |
| `q` | Joint values. |
| `R0` | Base orientation, body → world. |

- `kinematics::synthetic_link_imu(before, last, now, dt, nav);`: Returns an IMU's sample from three successive world poses of it, for a SIL.

```cpp
template<typename T>
constexpr IMUSample<T> synthetic_link_imu(const Pose<T>& before,
                                          const Pose<T>& last,
                                          const Pose<T>& now,
                                          T dt,
                                          NavFrame nav = NavFrame::ENU);
```

The gyro is the mean body rate over the last step, and the specific force the second difference of the position less gravity. At a `dt` that is not finite and positive, the sample of an IMU at rest.

| Argument | Meaning |
| --- | --- |
| `before` | Pose two samples back. |
| `last` | Pose one sample back. |
| `now` | Pose at this sample. |
| `dt` | Sample period [s]. |
| `nav` | The world's axes, for gravity. |

- `kinematics::synthetic_arm_imus(arm, before, last, now, dt, nav, mounts, R0);`: Returns the IMU samples of every link of an arm from three successive joint vectors, for a SIL.

```cpp
template<size_t N, typename T>
constexpr damp::array<IMUSample<T>, N + 1> synthetic_arm_imus(
    const SerialArm<N, T>& arm,
    const damp::array<T, N>& before,
    const damp::array<T, N>& last,
    const damp::array<T, N>& now,
    T dt,
    NavFrame nav = NavFrame::ENU,
    const damp::array<Pose<T>, N + 1>& mounts = {},
    const Quaternion<T>& R0 = Quaternion<T>::identity());
```

| Argument | Meaning |
| --- | --- |
| `arm` | The arm. |
| `before` | Joint values two samples back. |
| `last` | Joint values one sample back. |
| `now` | Joint values at this sample. |
| `dt` | Sample period [s]. |
| `nav` | The world's axes, for gravity. |
| `mounts` | Each IMU's pose in its link's DH frame. |
| `R0` | The base's orientation, body → world, held constant. |

## References

- "Human Joint Angle Estimation with Inertial Sensors and Validation with A Robot Arm" (El-Gohary & McNames, 2015), IEEE Trans. Biomed. Eng. 62(7)
- "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017)

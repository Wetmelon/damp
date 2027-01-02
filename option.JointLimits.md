# JointLimits

Limits the velocity and the acceleration of each joint that moves a tool along a path.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::JointLimits, Category Trajectories

## Description

Each field has an entry per joint, in the order that your inverse kinematics returns them: a list, or a number for one joint. Their count is the number of joints of the move. Both are magnitudes, the same in both directions.

```cpp
constexpr design::JointLimits kJoints{.velocity = {4.0, 4.0}, .acceleration = {40.0, 40.0}}; // two motors
```

The acceleration limit holds where a joint speeds up and where it slows down, as it may do either anywhere on the path. For a joint that brakes harder than it speeds up, or softer, give the lower of the two.

## Fields

```cpp
design::JointLimits{.velocity = …, .acceleration = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.velocity` | `detail::EndField<N, T>` | Greatest \|q̇\| of each joint [rad/s] or [LU/s], > 0. |
| `.acceleration` | `detail::EndField<N, T>` | Greatest \|q̈\| of each joint [rad/s²] or [LU/s²], > 0. |

## Designs

- `design::cartesian_move`

One entry per joint of the inverse kinematics. The call needs one.

- `design::topp`

One entry per joint of the inverse kinematics. The call needs one.

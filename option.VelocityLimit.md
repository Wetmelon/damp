# VelocityLimit

Limits the velocity of a move, |v| ≤ max.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::VelocityLimit, Category Trajectories

## Description

On several axes a number limits the speed along the line, so it needs axes of one unit, as X, Y, and Z are. A `ColVec` limits each axis, and is what axes of different units need, or an axis slower than the others.

On a tool's path, `design::cartesian_move`, it is a number, the tool's speed along the path, and the joints' limits are `JointLimits`. On a `trajectory::JerkLimitedAxis` it is that axis's, a number too.

## Fields

```cpp
design::VelocityLimit{.max = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max` | `L` | Greatest \|v\| [LU/s], > 0. |

## Designs

- `design::cartesian_move`

The tool's speed along the path, a number, before the joints slow it. The call needs one.

- `design::trajectory`

## Runtimes

- `JerkLimitedAxis` its constructor

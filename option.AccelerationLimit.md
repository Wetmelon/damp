# AccelerationLimit

Limits the acceleration of a move, |a| ≤ max, where it speeds up, and where it slows down unless a `DecelerationLimit` is there.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::AccelerationLimit, Category Trajectories

## Description

With a `VelocityLimit` it gives `design::trajectory` a trapezoidal move, whose acceleration steps. A `JerkLimit` takes the step out.

## Fields

```cpp
design::AccelerationLimit{.max = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max` | `L` | Greatest \|a\| [LU/s²], > 0. |

## Designs

- `design::cartesian_move`

The tool's along the path, a number. The call needs one.

- `design::trajectory`

## Runtimes

- `JerkLimitedAxis` its constructor

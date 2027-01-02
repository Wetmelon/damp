# JerkLimit

Limits the jerk of a move, |j| ≤ max, which makes it an S-curve.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::JerkLimit, Category Trajectories

## Description

The acceleration then ramps, and the machine is excited less than by a trapezoidal move's steps.

## Fields

```cpp
design::JerkLimit{.max = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max` | `L` | Greatest \|j\| [LU/s³], > 0. |

## Designs

- `design::cartesian_move`

The tool's along the path, a number, which makes the S-curve. The call needs one.

- `design::trajectory`

## Runtimes

- `JerkLimitedAxis` its constructor

# DecelerationLimit

Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::DecelerationLimit, Category Trajectories

## Description

It goes by whether the speed falls, and not by the sign of the acceleration, so it is the same limit in both directions.

## Fields

```cpp
design::DecelerationLimit{.max = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max` | `L` | Greatest \|a\| while the speed falls [LU/s²], > 0. |

## Designs

- `design::cartesian_move`

The `AccelerationLimit`'s where left out.

- `design::trajectory`

The `AccelerationLimit`'s where left out.

## Runtimes

- `JerkLimitedAxis` its constructor

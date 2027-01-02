# Times

Sets when a move passes each of its Waypoints and arrives at its end, in place of limits.

Header <damp/trajectory/trajectory_design.hpp>, Kind design::kind::Times, Category Trajectories

## Description

Count the times from the start of the move. `Times{0.8}` is a move of 0.8 s, and `Times{0.4, 0.7, 1.2}` passes two Waypoints and arrives at 1.2 s. A `damp::array` of them does too, `Times{times}`.

The move is then the smoothest curve through its points: a polynomial between two ends, and a spline through Waypoints. Nothing limits its velocity or acceleration: shorter times make them larger.

## Fields

```cpp
design::Times{t1, t2, …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.seconds` | `damp::array<T, N>` | One time per point after the start [s], from the start on: > 0, and increasing. |

## Designs

- `design::trajectory`

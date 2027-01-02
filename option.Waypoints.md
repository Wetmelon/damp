# Waypoints

Lists the points that a move goes through between its two ends.

Header <damp/trajectory/trajectory_design.hpp>, Kind design::kind::Waypoints, Category Trajectories

## Description

Each point is a `ColVec`, or a number for one axis: `Waypoints{p1, p2}`, or `Waypoints{points}` from a `damp::array` of them. What goes with them picks the path:

- With Times, a smooth curve passes each point at its time, a spline. It may bulge out between two of them.

- With limits, the move goes in straight lines, from rest to rest, as fast as the limits along the path let it. It stops at each corner, or rounds it off with a `CornerRadius`.

## Fields

```cpp
design::Waypoints{p1, p2, …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.points` | `damp::array<P, N>` | The points, in order, without the two ends. |

## Designs

- `design::trajectory`

With Times, each passed at its own. Under limits, in straight lines from rest to rest, on two axes or more.

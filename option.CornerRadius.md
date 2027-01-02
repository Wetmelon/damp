# CornerRadius

Rounds the corners of a move through Waypoints, so that it passes them without a stop.

Header <damp/trajectory/waypoint_move.hpp>, Kind design::kind::CornerRadius, Category Trajectories

## Description

The move leaves the straight line at most this far before a waypoint, and is on the next line at most as far after it, as the blend zone of an industrial robot's linear move does. In between it turns at constant acceleration, or under a `JerkLimit` with an acceleration that ramps, and it passes the waypoint at no more than half the radius. A corner never takes more than half of either line.

A larger radius is faster: the speed through a corner grows about with the square root of it. Left out, or 0, the move goes to each waypoint exactly and stops there, but for one that is on a straight line between its neighbors. So it does too at a corner whose radius is so small that slowing down for it and turning would take longer than a stop, which happens under a `JerkLimit` alone.

## Fields

```cpp
design::CornerRadius{.radius = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.radius` | `T` | How far before and after a waypoint the move may leave the lines [LU], ≥ 0. |

## Designs

- `design::trajectory`

With Waypoints under limits alone.

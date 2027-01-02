# SnapLimit

Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps.

Header <damp/trajectory/move_limits.hpp>, Kind design::kind::SnapLimit, Category Trajectories

## Description

Most machines do not need it. Start with a `JerkLimit`, and if the machine still rings try `design::input_shaper` first, which takes out the frequency that it rings at.

It is not like the other limits:

- It smooths the move, and does not find the fastest one. The move is the average of an S-curve over a short window, within about 5 % of the usual snap-limited profile's time.

- It is slow to plan, 17 to 34 times the work of an S-curve. Make the move `constexpr`, or plan it at start-up, and not on a tick.

- It takes a new target only at rest or at a steady speed, and refuses a start that speeds up or slows down.

- A move that passes through a stop, as one that starts away from its target does, keeps the lower of the acceleration and the deceleration limit throughout. Where the two are far apart, plan to a stop first and then to the target: with an acceleration limit of a quarter of the deceleration's, that takes 21 % longer than a plain S-curve, and the one move twice as long.

## Fields

```cpp
design::SnapLimit{.max = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max` | `L` | Greatest \|snap\| [LU/s⁴], > 0. |

## Designs

- `design::trajectory`

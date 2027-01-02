# design::sample_rise_law

Samples a standard rise, or a law of your own, into waypoints for a cam's spline.

Header <damp/trajectory/cam.hpp>, Category Trajectories

## Overview

Join several of them, with dwells between, for a whole cycle.

## Example

```cpp
// Up in 0.4 of a turn, held for 0.1, back in 0.4, and down for 0.1
constexpr auto kLift = design::sample_rise_law<41>([](double u, double h) { return trajectory::cycloidal_rise(u, h); }, {0.4, 0.1, 0.4, 0.1}, 0.02);
constexpr auto kCam = design::cam_profile(design::periodic_spline<5>(kLift.leader, kLift.follower));
```

## Description

- `design::sample_rise_law<NPts>(law, rise_length, h);`: Samples one rise over a stretch of the leader's travel.

```cpp
template<size_t NPts, damp::floating_point T, typename Law>
constexpr RiseSamples<NPts, T> design::sample_rise_law(Law law, T rise_length, T h = T{1});
```

- `design::sample_rise_law<NPts>(law, lengths, h);`: Samples a whole cycle: a rise, a dwell at its height, a return by the same law, and a dwell at 0.

```cpp
template<size_t NPts, damp::floating_point T, typename Law>
constexpr RiseSamples<NPts, T> design::sample_rise_law(Law law, const T[]& lengths, T h = T{1});
```

The waypoints are even over the cycle, and the last is 0 as the first is, so a periodic spline joins them.

Choose `NPts` so that a waypoint falls where each stretch ends, as 41 does here. The spline rounds the law off where it meets a dwell, by less the closer the waypoints are.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NPts` | template argument, `size_t` | Number of waypoints (≥ 2). |
| `law` | `Law` | `sample_rise_law<NPts>(law, rise_length, h)`: The rise, called as `law(u, h)` with u from 0 to 1, returning a `trajectory::Jet`: a lambda that calls `trajectory::cycloidal_rise`, say. `sample_rise_law<NPts>(law, lengths, h)`: The rise, called as `law(u, h)` with u from 0 to 1, returning a `trajectory::Jet`. |
| `rise_length` | `T` | The leader's travel over the rise, > 0. |
| `lengths` | `T[]` | The leader's travel over the rise, the dwell at the height, the return, and the dwell at 0: the rise and the return > 0, a dwell ≥ 0. |
| `h` | `T` | Height of the rise (default 1). |

## Output arguments

The waypoints, a `RiseSamples` all 0, which a spline refuses, for a rise length that is not positive and finite.

| Member | Meaning |
| --- | --- |
| `leader` | Leader position at each knot. |
| `follower` | Follower position there. |

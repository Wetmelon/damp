# design::periodic_spline

Designs a spline that repeats, for a cycle such as a cam's: `design::periodic_spline<3>(times, points)` is the cubic one, and `<5>` the quintic.

Header <damp/trajectory/spline.hpp>, Category Trajectories

## Overview

The curve of a move, `design::trajectory` with Times, would step in acceleration at every turn.

## Description

- `design::periodic_spline<Order>(times, points, tol);`: Designs the periodic spline of either order.

```cpp
template<size_t Order, size_t NPts, typename T = double>
constexpr SplineResult<NPts, Order, T> design::periodic_spline(
    const damp::array<T, NPts>& times,
    const damp::array<T, NPts>& points,
    T tol = default_tol<T>());
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `Order` | template argument, `size_t` | 3 (cubic) or 5 (quintic). |
| `times` | `damp::array<T, NPts>` | When it passes each waypoint, strictly increasing: seconds, or a cam's leader position. |
| `points` | `damp::array<T, NPts>` | The waypoints, the last equal to the first. |
| `tol` | `T` | How far the last may be from the first, relative to the largest waypoint (≥ 0). |

## Output arguments

The spline, a `SplineResult`.

| Member | Meaning |
| --- | --- |
| `knots` | When it passes each waypoint, as given. |
| `coeffs` | Each segment's coefficients, by ascending power of t − knots[k]. |
| `duration` | From the first knot to the last [s]. |
| `end_position` | The last waypoint [LU]. |
| `end_velocity` | Velocity there [LU/s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `start_time();`: Returns the time of the first knot, where the move starts.

```cpp
constexpr T start_time() const;
```

- `end_time();`: Returns the time the move ends: the last knot, or `start_time()` + duration where that rounds below it.

```cpp
constexpr T end_time() const;
```

- `eval_jet(t);`: Returns the position and its derivatives at time t, on the clock of the knots.

```cpp
template<size_t NOut = Order + 1>
constexpr trajectory::Jet<NOut, T> eval_jet(T t) const;
```

Outside the move (before the first knot, or from the last on) the position and the velocity are the ones that end was asked for, exactly, and the acceleration and higher derivatives are zero. A failed design holds its first waypoint. The segment is found by binary search over the knots, at most ⌈log₂ kSegments⌉ halvings.

- `eval(t);`: Returns the position, velocity, acceleration, and jerk at time t.

```cpp
constexpr TrajectoryState<T> eval(T t) const;
```

- `as<U>();`: Converts the spline to another scalar type.

```cpp
template<typename U>
constexpr SplineResult<NPts, Order, damp::remove_const_t<U>> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | Times that do not increase, an input that is not finite, or a last waypoint that is not the first. |
| `singular` | The scalar cannot hold the system or the coefficients. |
| `not_converged` | The scalar cannot hold the system or the coefficients. |

## References

- "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §4.4

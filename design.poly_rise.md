# design::poly_rise

Designs a polynomial rise for a cam or a shape of your own, with every derivative the order holds at 0 at both ends.

Header <damp/trajectory/polynomial.hpp>, Category Trajectories

## Overview

Read it with `eval_jet`, or sample it into a cam table with `design::sample_rise_law`.

## Description

- `design::poly_rise<Order>(h);`: Designs the rise from 0 to a height, as its parameter goes from 0 to 1.

```cpp
template<size_t Order, typename T = double>
constexpr PolyTrajectoryResult<Order, T> design::poly_rise(T h = T{1});
```

The orders 3, 5, and 7 have closed forms, `trajectory::cubic_rise`, `quintic_rise` (3-4-5), and `septic_rise` (4-5-6-7), which need no coefficients.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `Order` | template argument, `size_t` | Degree of the polynomial, odd, at most 11. |
| `h` | `T` | Height of the rise (default 1). |

## Output arguments

The rise, a `PolyTrajectoryResult` of duration 1.

| Member | Meaning |
| --- | --- |
| `coeffs` | c₀ … c_Order, by ascending power; a failed design keeps c₀, the start position, alone. |
| `duration` | Length of the move [s]. |
| `end_position` | Target position [LU], or a failed design's start position. |
| `end_velocity` | Target velocity [LU/s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `eval_jet(t);`: Returns the position and its derivatives at time t.

```cpp
template<size_t NOut = Order + 1>
constexpr trajectory::Jet<NOut, T> eval_jet(T t) const;
```

Outside the move (t < 0, t ≥ duration) the position and the velocity are the ones that end was asked for, exactly, and the acceleration and higher derivatives are zero.

- `eval(t);`: Returns the position, velocity, acceleration, and jerk at time t.

```cpp
constexpr TrajectoryState<T> eval(T t) const;
```

- `as<U>();`: Converts the profile to another scalar type, to plan in double and run in float.

```cpp
template<typename U>
constexpr PolyTrajectoryResult<Order, damp::remove_const_t<U>> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A height that is not finite. |

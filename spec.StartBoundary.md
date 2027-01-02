# StartBoundary

Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order.

Header <damp/trajectory/trajectory_design.hpp>, Kind design::kind::StartBoundary, Category Trajectories

## Description

`StartBoundary{p}` gives a position, `StartBoundary{p, v}` a velocity too, and `StartBoundary{p, v, a}` an acceleration. Each is a number for one axis, a `ColVec` for several, or kZero, which is 0 on every axis.

`StartBoundary{ref}` starts from the state that the player commanded last, `ref = player.step(dt)`: a new target then takes over with no step in position, velocity, or acceleration. It takes as much of the state as the move can hold, and never the jerk.

Under limits, a derivative that you leave out is 0. In a time that you give, both ends give the same derivatives, and how many sets the order of the curve. The start's position also sets the scalar type that the move is planned in.

## Spelling

```cpp
design::StartBoundary{position, velocity, …}
```

## Example call

```cpp
constexpr auto kRes = design::trajectory(design::StartBoundary{position, velocity, …}, end);
```

## Designs

- `design::trajectory` its `start` argument

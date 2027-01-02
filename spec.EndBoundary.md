# EndBoundary

Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order.

Header <damp/trajectory/trajectory_design.hpp>, Kind design::kind::EndBoundary, Category Trajectories

## Description

`EndBoundary{p}` under limits comes to rest at p. `EndBoundary{p, v}` passes it at the velocity v, and the player holds that velocity until the next move takes over. The entries are a `StartBoundary`'s.

## Spelling

```cpp
design::EndBoundary{position, velocity, …}
```

## Example call

```cpp
constexpr auto kRes = design::trajectory(start, design::EndBoundary{position, velocity, …});
```

## Designs

- `design::trajectory` its `end` argument

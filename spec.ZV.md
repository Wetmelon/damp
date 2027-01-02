# ZV

Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Description

`ZV` is short for zero vibration.

## Spelling

```cpp
design::ZV{}
```

## Example call

```cpp
constexpr auto kRes = design::input_shaper(mode, kTs, design::ZV{});
```

## Designs

- `design::input_shaper` its `shaper` argument

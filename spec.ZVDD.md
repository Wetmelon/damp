# ZVDD

Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Description

`ZVDD` is short for zero vibration and two derivatives.

## Spelling

```cpp
design::ZVDD{}
```

## Example call

```cpp
constexpr auto kRes = design::input_shaper(mode, kTs, design::ZVDD{});
```

## Designs

- `design::input_shaper` its `shaper` argument

# ZVD

Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Description

`ZVD` is short for zero vibration and derivative.

## Spelling

```cpp
design::ZVD{}
```

## Example call

```cpp
constexpr auto kRes = design::input_shaper(mode, kTs, design::ZVD{});
```

## Designs

- `design::input_shaper` its `shaper` argument

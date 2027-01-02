# EI

Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it.

Header <damp/trajectory/input_shaper.hpp>, Category Trajectories

## Description

`EI` is short for extra-insensitive, to an error in the frequency.

The vibration left peaks at the tolerance V at the mode's frequency, falls to zero at one frequency on each side of it, and stays at most V over the whole band around them. Damping widens the band.

V is at most half the mode's own overshoot to a step, $e^{-\pi\zeta/\sqrt{1-\zeta^2}}/2$: 0.5 at ζ = 0, 0.18 at ζ = 0.3, 0.08 at ζ = 0.5, and 0.02 at ζ = 0.7. `ZV`, `ZVD`, and `ZVDD` take any damping.

## Fields

```cpp
design::EI{.tolerance = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tolerance` | `T` | Residual vibration V let through, as a fraction of the unshaped one: up to half the mode's overshoot, and given (0.05 is usual). |

## Example call

```cpp
constexpr auto kRes = design::input_shaper(mode, kTs, design::EI{.tolerance = …});
```

## Designs

- `design::input_shaper` its `shaper` argument

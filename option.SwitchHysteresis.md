# SwitchHysteresis

Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary.

Header <damp/controllers/scheduled.hpp>, Kind design::kind::SwitchHysteresis, Category Adaptive control

## Description

The law of a table of `design::mpc` designs runs one design at a time, that of the nearest grid point, so the boundary between two points is halfway between them. With a margin the law leaves the design it runs only where the variable is past that boundary by more than the margin, so a noisy or a slowly moving variable does not switch it on every tick. Take a margin above the variable's noise.

```cpp
// the design at 100 runs up to 160, and the one at 200 down to 140
static constexpr auto kTable = design::schedule({100.0, 200.0}, mpc_at, design::SwitchHysteresis{.margin = 10.0});
```

The margin is below half of the smallest gap between two neighbouring points (`DesignStatus::invalid_parameter` otherwise), so at a grid point the law always runs that point's design. Left out, it is 0 and the law switches at the boundary.

A table whose gains are interpolated has no boundary, and does not take one.

## Fields

```cpp
design::SwitchHysteresis{.margin = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.margin` | `double` | How far past the boundary the variable goes before the law switches, in its units; finite and ≥ 0 (0: at the boundary). |

## Designs

- `design::schedule`

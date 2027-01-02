# FlexibleMode

Describes a second-order mode that vibrates, by its natural frequency and its damping ratio.

Header <damp/design/flexible_mode.hpp>, Category Trajectories

## Description

`design::fit_ring_down` fits one to a recorded free vibration, and `design::input_shaper` shapes a command that leaves it at rest.

## Fields

```cpp
design::FlexibleMode{.omega_n = …, .damping_ratio = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.omega_n` | `T` | Natural frequency ωn [rad/s] (> 0): √(k/m) of a mass on a spring, √(g/L) of a load on a cable. |
| `.damping_ratio` | `T` | Damping ratio ζ ∈ [0, 1): 0, left out, is an undamped mode. |

## Example call

```cpp
constexpr auto kRes = design::input_shaper(design::FlexibleMode{.omega_n = …, .damping_ratio = …}, kTs, shaper);
```

## Designs

- `design::input_shaper` its `mode` argument

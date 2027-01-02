# ComplementarySpec

Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

Above $1/\tau$ the estimate follows the integrated rate, and below it the reading. The filter is often written with a blend $\alpha$ per tick of a fixed period $T_s$. That blend is $\tau = \alpha T_s / (1 - \alpha)$: $\alpha = 0.98$ at 100 Hz is $\tau = 0.49\;\text{s}$.

## Fields

```cpp
design::ComplementarySpec{.tau = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tau` | `T` | Crossover time constant τ [s], > 0 (larger values trust the rate longer). |

## Example call

```cpp
constexpr auto kRes = design::complementary(design::ComplementarySpec{.tau = …});
```

## Designs

- `design::complementary` its `spec` argument

## Runtimes

- `ComplementaryFilter` its `set_gains`

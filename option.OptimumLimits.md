# OptimumLimits

Bounds an extremum-seeking controller's estimate û of the optimum.

Header <damp/controllers/esc.hpp>, Kind design::kind::OptimumLimits, Category Limits

## Description

Each tick clamps û into these limits and into the `ActuatorLimits`, so the search stays inside the band they give. To keep the dither from being clipped, set them inside the `ActuatorLimits` by the dither's amplitude a on each side: `OptimumLimits{.lower = lo + a, .upper = hi - a}`. Where the two boxes do not overlap, the `ActuatorLimits` win.

Without this option, a `constexpr` design's `Law` and its `::Tunable` hold no box for û, and clamp it only into the `ActuatorLimits`: the `::Tunable`'s `set_limits()` of one does not compile. The runtime, `Law<kRes, T>::Dense`, always holds one. It is unbounded until `set_limits()` changes it, and `optimum_limits()` returns it. The design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::OptimumLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `detail::EndField<N, T>` | Lower bound on û [units of u]; unbounded if omitted. |
| `.upper` | `detail::EndField<N, T>` | Upper bound on û [units of u]; unbounded if omitted. |

## Designs

- `design::esc`

- `design::esc_mppt`

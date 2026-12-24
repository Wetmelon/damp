# OperatingPointLimits

Bounds an extremum-seeking controller's operating point û.

Header <damp/controllers/esc.hpp>, Kind design::kind::OperatingPointLimits, Category Limits

## Description

Each tick clamps û into these limits and into the `ActuatorLimits`, so the search stays inside the band they give. To keep the dither from being clipped, set them inside the `ActuatorLimits` by the dither's amplitude a on each side: `OperatingPointLimits{.lower = {lo + a}, .upper = {hi - a}}`. Where the two boxes do not overlap, the `ActuatorLimits` win.

Without this option, a `constexpr` design's `Law` and its `::Tunable` hold no box for û, and clamp it only into the `ActuatorLimits`. The `::Tunable`'s `set_limits()` refuses to add one. The runtime, `Law<kRes, T>::Dense`, always holds one (`ESCLimits::operating_point`). It is unbounded until `set_limits()` changes it. The design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::OperatingPointLimits{.lower = {…}, .upper = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `T[N]` | Lower bound on operating point û [units of u]; unbounded if omitted. |
| `.upper` | `T[N]` | Upper bound on operating point û [units of u]; unbounded if omitted. |

## Designs

- `design::esc`

- `design::esc_mppt`

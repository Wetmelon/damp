# LimitCycle

Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled.

Header <damp/identification/relay_autotune.hpp>, Kind design::kind::LimitCycle, Category System identification

## Description

The test discards the first `warmup` half-periods as transient, then averages the next `measure` half-periods to compute `Tu`. It rounds `measure` up to an even count, so that the unequal halves of an asymmetric relay pair. The limit cycle counts as settled when the spread of its full periods, `(max − min) / mean`, is at most `period_tolerance`. The defaults are `warmup = 2`, `measure = 6`, and `period_tolerance = 0.05`. The design refuses `measure < 2`, or a tolerance that is not finite and positive, with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::LimitCycle{.warmup = …, .measure = …, .period_tolerance = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.warmup` | `size_t` | Initial half-periods discarded as transient (default 2). |
| `.measure` | `size_t` | Half-periods averaged for Tᵤ, ≥ 2 (rounded up to even; default 6). |
| `.period_tolerance` | `T` | Largest spread of the full periods, (max − min)/mean, that counts as settled, > 0 (default 0.05). |

## Designs

- `design::relay_test`

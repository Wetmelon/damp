# InitialEstimate

Starts a recursive estimator from the estimate given, one entry per state or parameter.

Header <damp/design/options.hpp>, Kind design::kind::InitialEstimate, Category Estimators

## Description

Write it as `InitialEstimate{1.25, -0.5}` or `InitialEstimate{{1.25, -0.5}}`. The count comes from the list, and the scalar from its first entry (`double` for an integer). Left out, the estimate starts from 0. A count other than the design's states or parameters does not compile, and an entry that is not finite is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::InitialEstimate{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.values` | `T[NP]` | Starting estimate, one entry per state or parameter (default 0). |

## Designs

- `design::encoder_tracker`

Two entries, the state the tracker starts from: its position in counts, then its speed in counts/s. Another number of entries does not compile. `reset()` with no argument restarts from zeros, not from this state.

- `design::first_order_plant_estimator`

The estimate `θ = (a, b)` starts from, as in `design::rls`. From a nameplate τ₀ and K₀, give a = e^{−Ts/τ₀} and b = K₀·(1 − a).

- `design::rls`

The estimate `θ₀` the runtime starts from and `reset()` returns to, projected into the `ParameterLimits`. Use it to start from nameplate values. `p0` then sets how far the data may move the estimate from them.

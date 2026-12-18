# LagSpec

Specifies a lag compensator by its DC gain boost and how far below the crossover it sits.

Header <damp/controllers/lead_lag.hpp>, Category Single-loop specs

## Fields

```cpp
design::LagSpec{.dc_gain_boost = …, .wc = …, .margin_factor = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.dc_gain_boost` | `T` | DC gain boost factor, > 1 (e.g., 10 for +20 dB). |
| `.wc` | `T` | Target crossover frequency ωc to stay below [rad/s], > 0. |
| `.margin_factor` | `T` | Ratio ωc/z, how far the lag zero sits below the crossover, > 0 (default 10); a larger one lags less at ωc. |

## Designs

- `design::lag` its `spec` argument

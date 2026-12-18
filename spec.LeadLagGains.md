# LeadLagGains

Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p).

Header <damp/controllers/lead_lag.hpp>, Category Single-loop specs

## Description

Passed to `design::lead_lag_direct`, stored per section in `LeadLagResult`, and retuned at run time through `LeadLagController::gains()` and `set_gains()`.

## Fields

```cpp
design::LeadLagGains{.K = …, .z = …, .p = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.K` | `T` | High-frequency gain K, finite (DC gain is K·z/p). |
| `.z` | `T` | Zero frequency z [rad/s], positive (places the zero at s = −z). |
| `.p` | `T` | Pole frequency p [rad/s], positive (places the pole at s = −p). |

## Designs

- `design::lead_lag_direct` its `gains` argument

# LeadLagGains

Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p).

Header <damp/controllers/lead_lag.hpp>, Category Single-loop control

## Description

Passed to `design::lead_lag(gains, Ts)`, stored per section in `LeadLagResult`, and retuned at run time through `LeadLagController::gains()` and `set_gains()`.

## Fields

```cpp
design::LeadLagGains{.K = …, .z = …, .p = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.K` | `T` | High-frequency gain K, finite (DC gain is K·z/p). |
| `.z` | `T` | Zero frequency z [rad/s], positive (places the zero at s = −z). |
| `.p` | `T` | Pole frequency p [rad/s], positive (places the pole at s = −p). |

## Example call

```cpp
constexpr auto kRes = design::lead_lag(design::LeadLagGains{.K = …, .z = …, .p = …}, kTs);
```

## Designs

- `design::lead_lag` its `gains` argument

## Runtimes

- `LeadLagController` its `set_gains`

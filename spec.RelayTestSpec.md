# RelayTestSpec

Specifies the relay amplitudes and hysteresis for a relay-feedback experiment.

Header <damp/identification/relay_autotune.hpp>, Category System identification

## Description

By default (`amplitude_neg == 0`) the relay is symmetric: `u = u_bias ± amplitude`. A positive `amplitude_neg` other than `amplitude` makes an asymmetric (biased) relay: the positive half uses `amplitude` and the negative half `amplitude_neg`. Its mean command is not zero, so the test can also estimate the static gain $K_s \approx \bar y / \bar u$ (deviations about the operating point) that `AMIGO` needs. A `hysteresis` above 0 rejects measurement noise: the relay switches only when `|y − setpoint| > hysteresis`.

## Fields

```cpp
design::RelayTestSpec{.amplitude = …, .hysteresis = …, .amplitude_neg = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.amplitude` | `T` | Positive relay half-amplitude d⁺ [units of u], finite and > 0. |
| `.hysteresis` | `T` | Switching hysteresis ε around the setpoint [units of y], finite and ≥ 0 (default 0). |
| `.amplitude_neg` | `T` | Negative relay half-amplitude d⁻ [units of u], finite and ≥ 0; 0 (default) matches d⁺ for a symmetric relay. |

## Example call

```cpp
constexpr auto kRes = design::relay_test(design::RelayTestSpec{.amplitude = …, .hysteresis = …, .amplitude_neg = …}, kTs);
```

## Designs

- `design::relay_test` its `spec` argument

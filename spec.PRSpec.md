# PRSpec

Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth.

Header <damp/controllers/pr.hpp>, Category Single-loop control

## Description

Give all four numbers: `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, Ts)`. With `design::Harmonics` among the options they describe the fundamental: the harmonic of order $h$ gets the gain $K_i / h$ at $h\omega_0$, and `Kp` is applied once. How the resonant terms respond to a clamp is not part of the linear law. An `AntiWindup` option sets it, as on `design::pid`, and the result's `PRGains` holds its tracking time beside these four gains.

## Fields

```cpp
design::PRSpec{.Kp = …, .Ki = …, .frequency = …, .bandwidth = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Kp` | `T` | Proportional gain Kp, finite. |
| `.Ki` | `T` | Resonant (integral) gain Kᵢ at ω₀, finite. |
| `.frequency` | `T` | Resonant frequency ω₀/2π [Hz], > 0, the fundamental's in a bank: 50 for a 50 Hz grid. |
| `.bandwidth` | `T` | Resonant bandwidth ωc [rad/s], ≥ 0; 0 is the ideal PR, and 5–15 rad/s is typical of a non-ideal one. |

## Example call

```cpp
constexpr auto kRes = design::pr(design::PRSpec{.Kp = …, .Ki = …, .frequency = …, .bandwidth = …}, kTs);
```

## Designs

- `design::pr` its `spec` argument

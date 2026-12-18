# ESCSpec

Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it.

Header <damp/controllers/esc.hpp>, Category Single-loop specs

## Description

`design::esc` and `design::esc_mppt` take it, with every frequency in rad/s: `design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * pi * 40.0, .gain = 60.0, .lp_omega = 2.0 * pi * 8.0}, Ts)`. The result holds `ESCGains`, a separate type, which the runtime retunes. The limits are options of the design, not fields of the spec.

`dither_amplitude`, `dither_omega`, and `gain` have no usable default: a design with one of them left at 0 is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::ESCSpec{.dither_amplitude = …, .dither_omega = …, .gain = …, .type = …, .hp_omega = …, .lp_omega = …, .u_init = …, .demod_phase = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.dither_amplitude` | `T` | Dither amplitude a [units of u], > 0. |
| `.dither_omega` | `T` | Dither frequency ω [rad/s], > 0, with at least 8 samples per period (ω·Ts ≤ π/4). |
| `.gain` | `T` | Adaptation (integrator) gain k, > 0. |
| `.type` | `ExtremumType` | Search direction: Maximize (default) or Minimize. |
| `.hp_omega` | `T` | High-pass corner frequency [rad/s], ≥ 0, normally below `dither_omega`; 0 (default) selects `dither_omega` / 5. |
| `.lp_omega` | `T` | Gradient low-pass corner frequency [rad/s], ≥ 0; 0 (default) is no low-pass. |
| `.u_init` | `T` | Initial operating point û₀ [units of u], finite (default 0). |
| `.demod_phase` | `T` | Demodulation phase offset φ, for the plant's phase lag [rad], finite (default 0). |

## Designs

- `design::esc` its `spec` argument

- `design::esc_mppt` its `spec` argument

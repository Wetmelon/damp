# ESCSpec

Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies.

Header <damp/controllers/esc.hpp>, Category Nonlinear control

## Description

`design::esc` and `design::esc_mppt` take it, with every frequency in rad/s, and the sample period beside it: `design::esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * numbers::pi_v<double> * 40.0, .gain = 60.0}, kTs)`. `design::esc` says how to choose them. The result holds `ESCGains`, a separate type, which the runtime retunes. The limits are options of the design, not fields of the spec.

`dither_amplitude`, `dither_omega`, and `gain` have no usable default: a design with one of them left at 0 is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::ESCSpec{.dither_amplitude = …, .dither_omega = …, .gain = …, .type = …, .highpass_omega = …, .lowpass_omega = …, .u_init = …, .demodulation_phase = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.dither_amplitude` | `T` | Dither amplitude a [units of u], > 0. |
| `.dither_omega` | `T` | Dither frequency ω [rad/s], > 0, with at least 8 samples per period (ω·Ts ≤ π/4). |
| `.gain` | `T` | Adaptation (integrator) gain k, > 0. |
| `.type` | `ExtremumType` | Search direction: Maximize (default) or Minimize. |
| `.highpass_omega` | `T` | High-pass corner frequency [rad/s], ≥ 0, normally below `dither_omega`; 0 (default) selects `dither_omega` / 5. |
| `.lowpass_omega` | `T` | Gradient low-pass corner frequency [rad/s], ≥ 0; 0 (default) is no low-pass. |
| `.u_init` | `T` | Initial estimate û₀ of the optimum [units of u], finite (default 0). |
| `.demodulation_phase` | `T` | Demodulation phase φ [deg]: the plant's phase lag at the dither, from u to the measured J, less the high-pass's lead; finite (default 0). |

## Example call

```cpp
constexpr auto kRes = design::esc(design::ESCSpec{.dither_amplitude = …, .dither_omega = …, .gain = …, .type = …, .highpass_omega = …, .lowpass_omega = …, .u_init = …, .demodulation_phase = …}, kTs);
```

## Designs

- `design::esc` its `spec` argument

- `design::esc_mppt` its `spec` argument

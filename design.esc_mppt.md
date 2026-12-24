# design::esc_mppt

Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. It always maximizes, so `spec.type` is ignored, and the gradient low-pass is at `dither_omega / 5` unless `spec.lp_omega` sets one. Set the starting point in `spec.u_init` and the band in an `ActuatorLimits`. It takes the same options as `design::esc`, and is refused in the same way.

Header <damp/controllers/esc.hpp>, Category Nonlinear

## Example

```cpp
// A converter's duty cycle, perturbed at 100 Hz to find the panel's maximum power
constexpr double kTs = 1e-4; // [s]
constexpr auto   kMppt = design::esc_mppt({.dither_amplitude = 0.02, .dither_omega = 628.0, .gain = 200.0, .u_init = 0.5},
                                          kTs, design::ActuatorLimits{.lower = {0.2}, .upper = {0.8}});
static constinit Law<kMppt, float> mppt; // each tick, P the power measured: duty = mppt.step(P);
```

## Description

- `design::esc_mppt(spec, Ts, opts...);`: Designs an extremum-seeking controller that maximizes a measured power by perturbing the operating point (a converter's duty cycle or reference voltage), deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr ESCResult<T> design::esc_mppt(const ESCSpec<T>& spec, T Ts, const Opts&... opts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ESCSpec<T>` | Dither, adaptation gain, and initial operating point, as for `design::esc`. |
| `Ts` | `T` | Controller sample period [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options (`ActuatorLimits` and `OperatingPointLimits`). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.
Read more about ActuatorLimits →

- `OperatingPointLimits`: Bounds an extremum-seeking controller's operating point û.
Read more about OperatingPointLimits →

## Output arguments

Design result (`ESCResult`), as `design::esc` returns it.

- `ESCResult`: Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from.

Built by `esc` from an `ESCSpec`. The runtime computes the dither's rotation and the filters' coefficients at T_s from the gains (`detail::esc_gain_set`).

| Member | Meaning |
| --- | --- |
| `gains` | Dither, adaptation gain, and filter corners (with default `hp_omega` resolved). |
| `demod_phase` | Demodulation phase offset φ [rad], for the plant's phase lag. |
| `direction` | Search sign: +1 to maximize, −1 to minimize. |
| `u_init` | Initial operating point û₀. |
| `limits` | Initial limits on the applied input and operating point. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr ESCResult<damp::remove_const_t<U>> as() const;
```

The result runs as `ExtremumSeekingController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A spec field other than `type` is out of domain, a limit is not a box, the dither has fewer than 8 samples per period, or a coefficient overflows at `Ts`. |

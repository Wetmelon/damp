# design::sogi

Designs a second-order generalized integrator (SOGI) as a state-space model, which band-passes a signal about one frequency and gives the same signal 90° behind.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Overview

Its input is the signal `v`, and its two outputs are the band-passed signal `v′` and its quadrature `qv′`. Both have unity gain at the center frequency. Grid synchronization reads a single-phase signal's phase from the pair. The model is for simulation and analysis. On a target, run a `SOGI`, which takes its frequency on every tick, or design a `design::sogi_fll`, which tracks it.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto kSogi = design::sogi({.frequency = 50.0}, kTs); // the gain left out: √2
// each sample of a simulation: y = kSogi.sys.C * x; x = (kSogi.sys.A * x) + (kSogi.sys.B * v);
```

## Description

- `design::sogi(spec[, Ts]);`: Designs the generator as a discrete-time state-space model at the sample period Ts.

```cpp
template<typename T = double>
constexpr StateSpaceResult<2, 1, 2, T> design::sogi(const SOGISpec<T>& spec, T Ts);

template<typename T = double>
constexpr StateSpaceResult<2, 1, 2, T> design::sogi(const SOGISpec<T>& spec);
```

The model is the exact ZOH discretization of the continuous one. `SOGI` does not run it: it forms its own resonator from the frequency each tick gives it.

#### Without `Ts`

Designs the generator as a continuous-time state-space model.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `SOGISpec<T>` | Center frequency f₀ [Hz] and damping gain α. |
| `Ts` | `T` | Sample period [s], finite and positive. |

## Output arguments

Design result (`StateSpaceResult`) holding the model, with the outputs [v′, qv′], and the status.

| Member | Meaning |
| --- | --- |
| `sys` | The designed model (zero when refused); sys.Ts is its domain. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr StateSpaceResult<NX, NU, NY, U> as() const;
```

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` |  | `frequency` or `gain` is not finite and positive. |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |
| `singular` | With `Ts` | The discretization failed. |

## Algorithm

With $\omega_0 = 2\pi f_0$, the transfer functions from $v$ are

$$
\frac{v'}{v} = \frac{\alpha\omega_0 s}{s^2 + \alpha\omega_0 s + \omega_0^2}, \qquad
   \frac{qv'}{v} = \frac{\alpha\omega_0^2}{s^2 + \alpha\omega_0 s + \omega_0^2}.
$$

The error $v - v'$ is a notch at $\omega_0$, $(s^2 + \omega_0^2) / (s^2 + \alpha\omega_0 s + \omega_0^2)$. The quadrature passes a DC offset of the input with the gain $\alpha$. `design::mstogi` removes it.

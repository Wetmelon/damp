# design::mstogi

Designs a mixed second- and third-order generalized integrator (MSTOGI) as a state-space model, which band-passes a signal about one frequency and gives the same signal 90° behind, free of the input's DC offset.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Overview

The quadrature of a `design::sogi` passes an offset with the gain $\alpha$, which corrupts a phase read from the pair. This one tracks the offset with a third integrator and subtracts it. Its input is the signal `v`, and its two outputs are the band-passed signal `v′` and the quadrature. Both have unity gain at the center frequency. The model is for simulation and analysis. On a target, run an `MSTOGI`, which takes its frequency on every tick.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto kMstogi = design::mstogi({.frequency = 50.0}, kTs); // the gain left out: √2
// each sample of a simulation: y = kMstogi.sys.C * x; x = (kMstogi.sys.A * x) + (kMstogi.sys.B * v);
```

## Description

- `design::mstogi(spec[, Ts]);`: Designs the generator as a discrete-time state-space model at the sample period Ts.

```cpp
template<typename T = double>
constexpr StateSpaceResult<3, 1, 2, T> design::mstogi(const SOGISpec<T>& spec, T Ts);

template<typename T = double>
constexpr StateSpaceResult<3, 1, 2, T> design::mstogi(const SOGISpec<T>& spec);
```

The model is the exact ZOH discretization of the continuous one, so its center frequency is not warped. `MSTOGI` does not run it: it uses a lighter realization, the undamped resonator with a forward-Euler step for the offset's tracker.

#### Without `Ts`

Designs the generator as a continuous-time state-space model.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `SOGISpec<T>` | Center frequency f₀ [Hz] and damping gain α. |
| `Ts` | `T` | Sample period [s], finite and positive. |

## Output arguments

Design result (`StateSpaceResult`) holding the model, with the outputs [v′, quadrature], and the status.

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

The states are the in-phase signal $v'$, the quadrature $v''$, and the offset's tracker $o$. With $\omega_0 = 2\pi f_0$,

$$
\dot v' = \alpha\omega_0 (v - v') - \omega_0 v'', \qquad
   \dot v'' = \omega_0 v', \qquad
   \dot o = \alpha\omega_0 (v - v') - \omega_0 o.
$$

The outputs are $v'$ and $qv' = v'' - o$:

$$
\frac{v'}{v} = \frac{\alpha\omega_0 s}{s^2 + \alpha\omega_0 s + \omega_0^2}, \qquad
   \frac{qv'}{v} = \frac{\alpha\omega_0 s\,(\omega_0 - s)}{(s + \omega_0)(s^2 + \alpha\omega_0 s + \omega_0^2)}.
$$

The zero at $s = 0$ rejects the offset. At $\omega_0$ the two outputs are 1 and 1 at −90°.

## References

- "Discrete-time implementation of second order generalized integrators for grid converters" (Rodríguez et al., 2008), IECON, https://doi.org/10.1109/IECON.2008.4757983

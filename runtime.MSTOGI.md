# MSTOGI

Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Description

It is a `SOGI` with a tracker that takes a DC offset of the input out of the quadrature, a mixed second- and third-order generalized integrator (MSTOGI). Its tick is the same: `step(in, {.frequency, .gain}, Ts)` returns a `QuadraturePair`. Nothing designs it either: `design::mstogi` is its model, for simulation and analysis.

```cpp
MSTOGI<float> mstogi;
// each tick, at the frequency f [Hz] of the loop around it, Ts the period [s]:
const auto [v, qv] = mstogi.step(in, {.frequency = f}, Ts); // the gain left out: √2
```

The generator is stable only while α < cot(π·f₀·Ts), as `SOGI` is, and its tracker while π·f₀·Ts < 1. The tick does not check them.

## Object functions

- `step(in, at, Ts);`: Advances the generator one sample and returns the pair {v′, qv′}, the band-passed signal and its quadrature 90° behind.

```cpp
constexpr QuadraturePair<T> step(T in, const design::SOGISpec<T>& at, T Ts);
```

A sample, a frequency, a gain, or a period that is not finite, or a negative period, is refused (`last_status()`): the state holds, and the pair returned is the one it holds.

| Argument | Meaning |
| --- | --- |
| `in` | Input sample. |
| `at` | Center frequency f₀ [Hz] and damping gain α of this tick: `{.frequency = f, .gain = a}`, α √2 when left out. |
| `Ts` | Time since the last sample [s]. |

- `last_status();`: Returns what the last step did with its sample: taken, or refused and the state held.

```cpp
constexpr UpdateStatus last_status() const;
```

- `reset();`: Clears the generator's state and the last status.

```cpp
constexpr void reset();
```

## Returned types

### `QuadraturePair`

Holds a signal's band-passed copy and the same signal 90° behind, as `SOGI` and `MSTOGI` return them.

`const auto [v, qv] = sogi.step(in, {.frequency = f}, Ts);` reads both.

| Field | Type | Meaning |
| --- | --- | --- |
| `in_phase` | `T` | v′, the signal band-passed about the center frequency. |
| `quadrature` | `T` | qv′, the same 90° behind. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |

## Algorithm

The resonator is the exact one of `SOGI`. The offset's estimate $o$ takes a forward-Euler step, which needs no exponential on the tick and holds while $\omega_0 T_s \ll 1$:

$$
o \leftarrow (1 - \omega_0 T_s)\,o + \omega_0 T_s\,\alpha\,(v - v').
$$

The quadrature returned is the resonator's less $o$.

## References

- "Discrete-time implementation of second order generalized integrators for grid converters" (Rodríguez et al., 2008), IECON, https://doi.org/10.1109/IECON.2008.4757983

## See also

- `design::mstogi`, the model and its transfer functions

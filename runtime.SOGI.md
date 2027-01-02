# SOGI

Filters a sine, and gives the same sine a quarter period behind, at a frequency you set on each tick.

Header <damp/filters/sogi.hpp>, Category PLLs and tones

## Description

It is a second-order generalized integrator (SOGI): it band-passes its input about the center frequency and gives the same signal 90° behind. Call `step(in, {.frequency, .gain}, Ts)` once per sample. It returns the two as a `QuadraturePair`, `.in_phase` (v′) and `.quadrature` (qv′).

Nothing designs it: the frequency, the damping gain, and the period are arguments of its tick, because the PLL or FLL around it moves them. `design::sogi` is its model, for simulation and analysis, not a design it runs, and `design::sogi_fll` designs a tracker built on it. A DC offset of the input passes into the quadrature: use `MSTOGI` where there is one.

```cpp
SOGI<float> sogi;
// each tick, at the frequency f [Hz] of the loop around it, Ts the period [s]:
const auto [v, qv] = sogi.step(in, {.frequency = f}, Ts); // the gain left out: √2
```

The generator is stable only while α < cot(π·f₀·Ts), or f₀·Ts < 0.196 at α = √2. The tick does not check it.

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

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |

## Algorithm

The tick steps the undamped resonator at $\omega_0 = 2\pi f_0$ exactly, its input held over the period. With $\theta = \omega_0 T_s$ and $u = \alpha\,(v - v')$,

$$
qv' \leftarrow \cos\theta\; qv' + \sin\theta\; v' + (1 - \cos\theta)\,u, \qquad
   v' \leftarrow -\sin\theta\; qv' + \cos\theta\; v' + \sin\theta\; u.
$$

The pair returned is the one held before the step. The damping enters through $u$, so this is not the realization of `design::sogi(spec, Ts)`, which discretizes the damped system. The closed loop's characteristic polynomial is $z^2 + (\alpha\sin\theta - 2\cos\theta)\,z + (1 - \alpha\sin\theta)$, which gives the bound on $\alpha$.

## References

- "Understanding Digital Signal Processing" (Lyons, 2011), §13.36

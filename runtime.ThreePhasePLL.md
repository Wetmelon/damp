# ThreePhasePLL

Locks to the phase and the frequency of a balanced three-phase signal.

Header <damp/filters/pll.hpp>, Category PLLs and signal analysis

## Description

Build it from a `design::pll` without an input option, or with a `design::ThreePhase`: another input's design does not compile. Call `step(abc)` once per sample at the design's `Ts`, or `step(abc, Ts)` over a period you measure each time. Both return the phase estimate θ̂ [rad], and `frequency()` gives f̂ [Hz]. The lock does not depend on the signal's amplitude.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kPll = design::pll({.frequency = 50.0, .bandwidth = 60.0}, kTs);
static constinit Law<kPll, float> pll; // a ThreePhasePLL on the design's constants
// each tick: theta = pll.step(v_abc);
```

The input must be balanced, with no negative or zero sequence. On an unbalanced or distorted grid use a `DSOGIPLL`, which separates the sequences ahead of the same loop.

It is an estimator, not a controller: give its phase or its frequency to a law. It has no reference, so it is not a `SisoController`.

`gains()` and `set_gains(spec)` read and retune the phase loop, and `limits()` and `set_limits(lim)` read and move the band the frequency is clamped into. The loop filter's integral holds against that clamp.

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL) for grid and signal synchronization. |

## Construction

- `ThreePhasePLL();`: A PLL with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr ThreePhasePLL();
```

- `ThreePhasePLL(design);`: From a design for a balanced three-phase input, in any scalar, at its nominal frequency. A failed design does not compile when constant-evaluated.

```cpp
template<typename U>
constexpr ThreePhasePLL(const design::PLLResult<U, ThreePhase>& design);
```

## Object functions

- `gains();`: The nominal frequency f [Hz], and the phase loop's natural frequency ω_n [rad/s] and damping ζ in force.

```cpp
constexpr design::PLLSpec<T> gains() const;
```

- `set_gains(spec);`: Retunes the PLL: the loop filter's Kp, Kᵢ, and tracking time from `spec`.

```cpp
constexpr bool set_gains(const design::PLLSpec<T>& spec);
```

The phase, the frequency it tracks, and the band are kept. A new nominal frequency is the one the next `reset()` starts from and an `integrator_leak` bleeds toward.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, on a PLL that is not `valid()` or for a spec `design::pll` would refuse in this band

- `set_gains(result);`: Installs another design for this input, in any scalar: its spec and its input's settings.

```cpp
template<typename U>
    requires kHeld
constexpr bool set_gains(const design::PLLResult<U, Input>& result);
```

The phase, the frequency it tracks, and the band are kept. A PLL that is not `valid()` starts on the design instead, its band included, as one built from it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one for another `sample_time()`, one whose spec does not fit the band in force, one this scalar cannot hold, or, on a `constexpr` design's ::Tunable, a `reject_dc` its design left out

- `limits();`: The band the frequency is clamped into [Hz], as given: its upper end is held to what the front end runs at besides.

```cpp
constexpr design::FrequencyLimits<T> limits() const;
```

- `set_limits(lim);`: Moves the band; the frequency is clamped into it at once.

```cpp
constexpr bool set_limits(const design::FrequencyLimits<T>& lim);
```

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, on a PLL that is not `valid()`, for a band that is not one, or one that leaves the nominal frequency above it

- `input();`: What it locks to, with its front end's settings in force.

```cpp
constexpr Input<T> input() const;
```

- `loop_filter();`: The PI loop filter, to read: its gains, its integral, and its limits on the frequency offset [Hz] about nominal.

```cpp
constexpr auto& loop_filter() const;
```

- `sample_time();`: [s] The period the design was made for, which step(…) without a Ts ticks at.

```cpp
constexpr T sample_time() const;
```

- `frequency();`: Estimated frequency f̂ [Hz], inside the band.

```cpp
constexpr T frequency() const;
```

- `phase();`: Estimated phase θ̂ [rad], from 0 up to 2π.

```cpp
constexpr T phase() const;
```

- `valid();`: False when it was built from a failed design (or default-constructed): every sample is refused.

```cpp
constexpr bool valid() const;
```

- `last_status();`: What the last step did with its sample: taken, or refused.

```cpp
constexpr UpdateStatus last_status() const;
```

A step refuses every sample on a PLL that is not `valid()`, a sample or a measured period that is not finite, and a negative period. On a running PLL a refused sample leaves the loop filter and the front end as they were, and θ̂ advances at f̂ over the period, so a dropped sample costs no phase. A period that is refused moves nothing. A measured period of 0 is taken and moves nothing.

- `step(abc);`: Advances the PLL one sample at the design's Ts and returns the phase estimate θ̂ [rad].

```cpp
constexpr T step(const damp::ColVec<3, T>& abc);
```

A sample that is not finite is refused (`last_status()`): θ̂ advances at f̂ and nothing else moves. On a PLL that is not `valid()` nothing changes.

| Argument | Meaning |
| --- | --- |
| `abc` | Balanced phase voltages [a, b, c], in any unit. |

- `step(abc, Ts);`: Advances the PLL over a measured period and returns the phase estimate θ̂ [rad].

```cpp
constexpr T step(const damp::ColVec<3, T>& abc, const T Ts);
```

A sample that is not finite is refused (`last_status()`): θ̂ advances at f̂ and nothing else moves. Nothing changes for a period that is not finite or is negative, nor on a PLL that is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `abc` | Balanced phase voltages [a, b, c], in any unit. |
| `Ts` | Time since the last sample [s]. |

- `reset();`: Restarts at the nominal frequency, clamped into the band, with the phase at 0 and the loop filter and the last status cleared.

```cpp
constexpr void reset();
```

## Related functions

- `positive_sequence_ab(v, qv);`: Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature.

```cpp
template<typename T = float>
constexpr AlphaBeta<T> positive_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv);
```

The αβ-domain analogue of the (phasor) Fortescue transform. Given the αβ vector `v` and its 90°-lagged quadrature `qv` (the `q = e^{-jpi/2}` operator, supplied by a SOGI/MSTOGI quadrature-signal generator), the instantaneous positive-sequence component is

$$
\begin{bmatrix} v_\alpha^+ \\ v_\beta^+ \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} 1 & -q \\ q & 1 \end{bmatrix}
     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} v_\alpha - q v_\beta \\ q v_\alpha + v_\beta \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `v` | αβ vector. |
| `qv` | 90°-lagged quadrature of `v` (per-axis SOGI quadrature output). |

Returns: Instantaneous positive-sequence αβ

- `negative_sequence_ab(v, qv);`: Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature.

```cpp
template<typename T = float>
constexpr AlphaBeta<T> negative_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv);
```

Companion to `positive_sequence_ab()`:

$$
\begin{bmatrix} v_\alpha^- \\ v_\beta^- \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} 1 & q \\ -q & 1 \end{bmatrix}
     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} v_\alpha + q v_\beta \\ -q v_\alpha + v_\beta \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `v` | αβ vector. |
| `qv` | 90°-lagged quadrature of `v`. |

Returns: Instantaneous negative-sequence αβ

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (float for embedded deployment). |
| `Gains` | Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>. |

## Algorithm

This is the synchronous-reference-frame (SRF) PLL. The Clarke and Park transforms project the phases onto the phase estimate, $v_q = |v|\sin(\varphi - \hat\theta)$, and $v_q / |v|$ is the phase error, so the loop gains are per unit. The PI loop filter turns it into the frequency's offset from nominal, and the phase integrates the frequency, wrapped into one turn. At lock $v_q$ is 0 and $v_d$ is $|v|$.

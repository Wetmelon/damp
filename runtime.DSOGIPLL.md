# DSOGIPLL

Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence.

Header <damp/filters/pll.hpp>, Category PLLs and tones

## Description

Build it from a `design::pll` with a `design::PositiveSequence`: another input's design does not compile. Its input is the stationary-frame vector αβ, `clarke_transform(v_abc)`. Call `step(v_ab)` once per sample at the design's `Ts`, or `step(v_ab, Ts)` over a period you measure each time, and `frequency()` gives f̂ [Hz]. The lock does not depend on the signal's amplitude. A step returns θ̂ of its sample, which `phase()` then reads, and `phase_after(dt)` gives the phase dt later, for a command applied then. `positive_sequence()` and `negative_sequence()` give the two sequences, to monitor the unbalance or to control each one.

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
constexpr auto   kPll = design::pll({.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs, design::PositiveSequence{});
static constinit Law<kPll, float> pll; // a DSOGIPLL on the design's constants
// each tick: const TurnPhase<float> theta = pll.step(clarke_transform(v_abc)); // this sample's phase
```

The option's `reject_dc` makes both quadrature generators reject a DC offset, as `MSTOGI` does.

It is an estimator, not a controller: give its phase or its frequency to a law. It has no reference, so it is not a `SisoController`.

`gains()` and `set_gains(spec)` read and retune the phase loop, and `limits()` and `set_limits(lim)` read and move the band the frequency is clamped into. The loop filter's integral holds against that clamp. Call them between ticks, from the context that runs them (Guide: Who owns a law).

θ̂ is a `TurnPhase`, which `park_transform` takes as it is: `theta.to_radians()` reads it in radians, in [−π, π], and `sincos_turns(theta)` gives its sine and cosine.

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL), which locks onto the phase and the frequency of a sine, such as a grid's voltage. |

## Construction

- `DSOGIPLL();`: Constructs a PLL with no design to run: it is not `valid()` until it is assigned one.

```cpp
constexpr DSOGIPLL();
```

- `DSOGIPLL(design);`: Constructs the PLL from a design with a `PositiveSequence`, in any scalar, at its nominal frequency. A failed design does not compile when constant-evaluated.

```cpp
template<typename U>
constexpr DSOGIPLL(const design::PLLResult<U, PositiveSequence>& design);
```

## Object functions

- `step(v_ab);`: Advances the PLL one sample at the design's Ts and returns the phase estimate θ̂ of that sample.

```cpp
constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab);
```

A sample that is not finite is refused (`last_status()`): θ̂ advances at f̂ and nothing else moves. On a PLL that is not `valid()` nothing changes.

| Argument | Meaning |
| --- | --- |
| `v_ab` | Input vector αβ, `clarke_transform(v_abc)`, in any unit. |

- `step(v_ab, Ts);`: Advances the PLL over a measured period and returns the phase estimate θ̂ of that sample.

```cpp
constexpr TurnPhase<T> step(const AlphaBeta<T>& v_ab, const T Ts);
```

A sample that is not finite is refused (`last_status()`): θ̂ advances at f̂ and nothing else moves. Nothing changes for a period that is not finite or is negative, nor on a PLL that is not `valid()`.

| Argument | Meaning |
| --- | --- |
| `v_ab` | Input vector αβ, `clarke_transform(v_abc)`, in any unit. |
| `Ts` | Time since the last sample [s]. |

- `gains();`: Returns the nominal frequency f [Hz], and the phase loop's natural frequency ωn [rad/s] and damping ζ in force.

```cpp
constexpr design::PLLSpec<T> gains() const;
```

- `set_gains(spec);`: Retunes the phase loop from a new spec, which sets the loop filter's Kp, Kᵢ, and tracking time.

```cpp
constexpr bool set_gains(const design::PLLSpec<T>& spec);
```

The phase, the frequency it tracks, and the band are kept. A new nominal frequency is the one the next `reset()` starts from and an `integrator_leak` bleeds toward.

Returns: True when it is set. False, with nothing changed, on a PLL that is not `valid()` or for a spec `design::pll` would refuse in this band.

- `set_gains(result);`: Installs another design for this input, in any scalar: its spec and its input's settings.

```cpp
template<typename U>
constexpr bool set_gains(const design::PLLResult<U, Input>& result);
```

The phase, the frequency it tracks, and the band are kept. A PLL that is not `valid()` starts on the design instead, its band included, as one built from it.

Returns: True when it is installed. False, with nothing changed, for a failed design, one for another `sample_time()`, one whose spec does not fit the band in force, one this scalar cannot hold, or, on a `constexpr` design's ::Tunable, a `reject_dc` its design left out.

- `input();`: Returns what it locks to, with its front end's settings in force.

```cpp
constexpr Input<T> input() const;
```

- `sample_time();`: Returns the period the design was made for [s], which step(…) without a Ts ticks at.

```cpp
constexpr T sample_time() const;
```

- `limits();`: Returns the band the frequency is clamped into [Hz], as given: its upper end is also held to what the front end runs at.

```cpp
constexpr design::FrequencyLimits<T> limits() const;
```

- `set_limits(lim);`: Moves the band the frequency is clamped into, at once.

```cpp
constexpr bool set_limits(const design::FrequencyLimits<T>& lim);
```

Returns: True when it is moved. False, with nothing changed, on a PLL that is not `valid()`, for a band that is not one, or for one that leaves the nominal frequency above it.

- `loop_filter();`: Returns the PI loop filter, to read: its gains, its integral, and its limits on the frequency's offset [Hz] about nominal.

```cpp
constexpr auto& loop_filter() const;
```

- `frequency();`: Returns the frequency estimate f̂ [Hz], inside the band.

```cpp
constexpr T frequency() const;
```

- `phase();`: Returns the phase estimate θ̂ of the last sample `step()` took, in turns: the angle `park_transform` takes for that sample, 0 before the first.

```cpp
constexpr TurnPhase<T> phase() const;
```

- `phase_after(dt);`: Returns θ̂ advanced at f̂ over `dt` [s]: the phase a command applied dt after the last sample meets.

```cpp
constexpr TurnPhase<T> phase_after(T dt) const;
```

`phase_after(sample_time())` is exactly what the next `step()` returns: θ̂ of a sample is predicted from the samples before it, and the sample itself corrects only f̂ and the phase after it. A converter whose command takes effect 1.5 periods after its sample, the computation's period and half the PWM's, rotates it with `phase_after(1.5f * pll.sample_time())`.

- `valid();`: Returns false when it was built from a failed design, or default-constructed: every sample is then refused.

```cpp
constexpr bool valid() const;
```

- `last_status();`: Returns what the last step did with its sample: taken, or refused.

```cpp
constexpr UpdateStatus last_status() const;
```

A step refuses every sample on a PLL that is not `valid()`, a sample or a measured period that is not finite, and a negative period. On a running PLL a refused sample leaves the loop filter and the front end as they were, and θ̂ advances at f̂ over the period, so a dropped sample costs no phase. A period that is refused moves nothing. A measured period of 0 is taken and moves nothing.

- `positive_sequence();`: Returns the input's positive sequence αβ at the last sample taken.

```cpp
constexpr AlphaBeta<T> positive_sequence() const;
```

- `negative_sequence();`: Returns the input's negative sequence αβ at the last sample taken, which measures its unbalance.

```cpp
constexpr AlphaBeta<T> negative_sequence() const;
```

- `positive_dq();`: Returns the positive sequence in the frame of θ̂: at lock q is 0 and d is the sequence's magnitude.

```cpp
constexpr DirectQuadrature<T> positive_dq() const;
```

- `reset();`: Restarts at the nominal frequency, clamped into the band, with the phase at 0, which the first step advances from, and the front ends, the loop filter, and the last status cleared.

```cpp
constexpr void reset();
```

## Related functions

- `positive_sequence_ab(v, qv);`: Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature.

```cpp
template<typename T = float>
constexpr AlphaBeta<T> positive_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv);
```

It is the Fortescue transform in the αβ frame, on instantaneous values. Give it the vector `v` and its quadrature `qv`, the same vector 90° behind, as a `SOGI` or an `MSTOGI` on each axis gives it. With $q$ the 90° lag, $q = e^{-j\pi/2}$, the positive sequence is

$$
\begin{bmatrix} v_\alpha^+ \\ v_\beta^+ \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} 1 & -q \\ q & 1 \end{bmatrix}
     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} v_\alpha - q v_\beta \\ q v_\alpha + v_\beta \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `v` | The vector αβ. |
| `qv` | Its quadrature, 90° behind, from a quadrature generator on each axis. |

Returns: The positive sequence αβ at this sample.

#### References

- "Method of symmetrical co-ordinates applied to the solution of polyphase networks" (Fortescue, 1918)
- "Decoupled double synchronous reference frame PLL for power converters control" (P. Rodríguez et al., 2007), IEEE Trans. Power Electron. 22(2), https://doi.org/10.1109/TPEL.2006.890000

- `negative_sequence_ab(v, qv);`: Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature.

```cpp
template<typename T = float>
constexpr AlphaBeta<T> negative_sequence_ab(const AlphaBeta<T>& v, const AlphaBeta<T>& qv);
```

It is the companion of `positive_sequence_ab()`, with $q$ the same 90° lag:

$$
\begin{bmatrix} v_\alpha^- \\ v_\beta^- \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} 1 & q \\ -q & 1 \end{bmatrix}
     \begin{bmatrix} v_\alpha \\ v_\beta \end{bmatrix}
   = \frac{1}{2}\begin{bmatrix} v_\alpha + q v_\beta \\ -q v_\alpha + v_\beta \end{bmatrix}
$$

| Argument | Meaning |
| --- | --- |
| `v` | The vector αβ. |
| `qv` | Its quadrature, 90° behind. |

Returns: The negative sequence αβ at this sample.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Gains` | Where the gains live: void, the default, for members, or the constants of a `constexpr` design's Law<kRes, T>. |

## Algorithm

This is the dual-SOGI PLL. A quadrature generator on each axis, at the estimated frequency, gives $v_\alpha$ and $v_\beta$ filtered, with their quadratures. The positive sequence is

$$
v_\alpha^+ = \tfrac{1}{2}(v_\alpha - q v_\beta), \qquad
   v_\beta^+ = \tfrac{1}{2}(q v_\alpha + v_\beta),
$$

where $q$ is the 90° lag the generators give. The Park transform projects it onto the phase estimate, and $v_q^+ / |v^+|$ is the phase error of the same loop as `ThreePhasePLL`'s.

## References

- "Decoupled double synchronous reference frame PLL for power converters control" (P. Rodríguez et al., 2007), IEEE Trans. Power Electron. 22(2), https://doi.org/10.1109/TPEL.2006.890000

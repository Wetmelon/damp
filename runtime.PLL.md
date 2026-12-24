# PLL

Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to.

Header <damp/filters/pll.hpp>, Category PLLs and tones

## Description

`PLL pll{res.as<float>()}` is a `ThreePhasePLL`, a `SinglePhasePLL`, or a `DSOGIPLL`, as the design has no input option, a `design::SinglePhase` or a `design::PositiveSequence`. Its gains are members, which `set_gains()` changes at run time. `Law<kRes, float>` names the same three on a `constexpr` design's constants. The page of each one says how to run it.

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
constexpr auto   kPll = design::pll({.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs, design::SinglePhase{});
static constinit PLL pll{kPll.as<float>()}; // a SinglePhasePLL<float>, whose gains set_gains changes
// each tick: const TurnPhase<float> theta = pll.step(v); // this sample's phase
```

Retune and move the band between ticks, from the context that runs them (Guide: Who owns a law).

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL), which locks onto the phase and the frequency of a sine, such as a grid's voltage. |

## Construction

- `PLL();`: Constructs a PLL with no design to run: it is not `valid()` until it is assigned one.

```cpp
constexpr PLL();
```

- `PLL(result);`: Constructs the PLL from a design for this input, in any scalar. A failed design does not compile when constant-evaluated.

```cpp
template<typename U>
constexpr PLL(const design::PLLResult<U, Input>& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(x), step(x, Ts)` | One tick on the sample x, at the design's Ts or over a measured period; returns θ̂ of that sample, a `TurnPhase`. x is the phases [a, b, c], the single-phase sample, or the vector αβ, as the PLL takes. |
| `phase(), phase_after(dt)` | θ̂ of the last sample taken, in turns (`.to_radians()` in [−π, π]); θ̂ advanced at f̂ over dt [s], for a command applied then. |
| `frequency()` | The frequency estimate f̂ [Hz]. |
| `gains(), set_gains(spec), set_gains(res)` | The nominal frequency, ωn, and ζ of the phase loop (`design::PLLSpec`); change them, or install another design, with the tracked frequency kept. |
| `limits(), set_limits(lim)` | The band f̂ is clamped into (`design::FrequencyLimits`); move it. |
| `input(), loop_filter()` | The input option with its settings; the PI loop filter, to read. |
| `sample_time(), valid(), last_status()` | The design's Ts [s]; whether the design runs; whether the last sample was taken or refused. |
| `reset()` | Back to the nominal frequency and phase 0. |
| `positive_sequence(), negative_sequence(), positive_dq()` | On a DSOGIPLL: the two sequences αβ, and the positive one in the frame of θ̂. |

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
| `Input` | `design::ThreePhase`, `design::SinglePhase`, or `design::PositiveSequence`. |

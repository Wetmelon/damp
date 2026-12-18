# PLL

Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to.

Header <damp/filters/pll.hpp>, Category PLLs and signal analysis

## Description

`PLL pll{res.as<float>()}` is a `ThreePhasePLL`, a `SinglePhasePLL`, or a `DSOGIPLL`, as the design has no input option, a `design::SinglePhase` or a `design::PositiveSequence`. Its gains are members, which `set_gains()` changes at run time. `Law<kRes, float>` names the same three on a `constexpr` design's constants. The page of each one says how to run it.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kPll = design::pll({.frequency = 50.0, .bandwidth = 60.0}, kTs, design::SinglePhase{});
static constinit PLL pll{kPll.as<float>()}; // a SinglePhasePLL<float>
// each tick: theta = pll.step(v);
```

## Designs

| Design | What it does |
| --- | --- |
| `pll` | Designs a phase-locked loop (PLL) for grid and signal synchronization. |

## Construction

- `PLL();`: A PLL with no design to run: not `valid()` until it is assigned one.

```cpp
constexpr PLL();
```

- `PLL(result);`: From a design for this input, in any scalar. A failed design does not compile when constant-evaluated.

```cpp
template<typename U>
constexpr PLL(const design::PLLResult<U, Input>& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(x), step(x, Ts)` | One tick on the sample x, at the design's Ts or over a measured period; returns θ̂ [rad]. x is the phases [a, b, c], the single-phase sample, or the vector αβ, as the PLL takes. |
| `phase(), frequency()` | The phase estimate θ̂ [rad], from 0 up to 2π, and the frequency estimate f̂ [Hz]. |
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
| `Input` | `design::ThreePhase`, `design::SinglePhase` or `design::PositiveSequence`. |

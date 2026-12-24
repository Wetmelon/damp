# Conversions and connections

Holds a linear time-invariant model as state-space matrices, continuous or discrete, and connects models in series, in parallel, and in feedback. Holds a SISO transfer function G(s) or G(z) as numerator and denominator polynomials. Holds a SISO LTI model as its zeros, poles, and gain, and converts it to and from the other forms.

Header <damp/systems/state_space.hpp>, Header <damp/systems/transfer_function.hpp>, Header <damp/systems/zpk.hpp>, Category LTI models

## Overview

A `StateSpace` is the plant every linear design takes. Write it in braces: the sizes and the scalar come from the matrices, and `.Ts` left out (0) makes it continuous. A design takes a continuous plant with the sample time beside it, `design::state_feedback(plant, kTs, …)`, and samples it itself; a discrete plant (`.Ts > 0`) goes in without one.

#### Example

```cpp
// A motor's speed, a 0.1 s lag, read through a sensor's 10 ms filter
constexpr StateSpace motor{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
constexpr StateSpace sensor{.A = {{-100.0}}, .B = {{100.0}}, .C = {{1.0}}};
constexpr auto       open = sensor * motor;            // the motor, then the sensor: an optional
constexpr auto       closed = feedback(motor, sensor); // y = motor(r − sensor(y)): an optional
static_assert(open && closed);
```

The connections take their names from MATLAB®'s:

| Damp | MATLAB® | Signal path |
| --- | --- | --- |
| `series(sys1, sys2)` or `sys2 * sys1` | `series(sys1, sys2)` or `sys2 * sys1` | u → sys1 → sys2 → y |
| `parallel(sys1, sys2)` or `sys1 + sys2` | `parallel(sys1, sys2)` or `sys1 + sys2` | one u to both, y = y₁ + y₂ |
| `subtract(sys1, sys2)` or `sys1 - sys2` | `sys1 - sys2` | one u to both, y = y₁ − y₂ |
| `feedback(sys1, sys2)` | `feedback(sys1, sys2)` | negative feedback, y = sys1(r − sys2(y)) |
| `lft(P, K)` | `lft(P, K)` | K closes P's last outputs to its last inputs (u = K·y), w → z open |
| `select(sys, iy, iu)` | `sys(iy + 1, iu + 1)` | the channel from one input to one output |
| `mix(sys, iu, g, terms)` | none | v = g·u + Σ kᵢ·yᵢ on one input |
| `ss_gain(k)` | `ss(k)` | a static gain y = k·u |

Each returns an optional, empty where the sample times differ or the loop is ill-posed (where MATLAB® stops with an error). The operators `*`, `+`, and `-` also take that optional, on either side, so a chain is checked once: an empty operand gives an empty result, and `P * C * F` is `series(series(F, C), P)`. There is no `/`: MATLAB®'s is right division (`a/b` is a·inv(b)), so a loop is closed with `feedback` only.

The noise inputs G and H, which a Kalman design reads, are carried through every connection that succeeds.

A `TransferFunction` is a plant or a filter by its polynomials, the form a datasheet or a textbook gives. Coefficients are highest power first, as MATLAB® writes them and as a characteristic equation reads: `.num = {b_m, …, b_1, b_0}` is b_m sᵐ + … + b_1 s + b_0.

It has no sample time. A design that takes one (`design::pid`, for one) reads it as continuous, in s. For a model in z, keep track of the domain yourself, or realize it with `to_state_space()` and set the `StateSpace`'s `.Ts`; for c2d, realize it, then `discretize`. `ZPK` holds the same model by its roots.

#### Example

```cpp
constexpr TransferFunction plant{.num = {2.0}, .den = {1.0, 3.0, 2.0}}; // 2/((s + 1)(s + 2))
constexpr TransferFunction lead{.num = {1.0, 2.0}, .den = {1.0, 10.0}}; // (s + 2)/(s + 10)
constexpr auto             loop = feedback(lead * plant, TransferFunction{.num = {1.0}, .den = {1.0}});
constexpr auto             ss = loop.to_state_space(); // an optional StateSpace, continuous
```

The algebra (`*`, `+`, `-`, and `feedback`) multiplies the polynomials out and cancels nothing, so the order grows with each connection: `design::minreal`, on the `StateSpace` or on the `ZPK`, takes out the poles and zeros that cancel.

A `ZPK` is a model by its roots, k·∏(s − zᵢ)/∏(s − pⱼ): the form a root locus, a Bode sketch, or a filter design speaks in. Like `TransferFunction` it has no sample time, and its roots are in s or in z as you keep track. `ZPK::dcgain` is H(0) for a continuous model and `ZPK::dcgain_discrete` H(1) for a discrete one.

#### Example

```cpp
// A lead compensator, (s + 2)/(s + 10), from its polynomials to its roots and back
constexpr TransferFunction lead{.num = {1.0, 2.0}, .den = {1.0, 10.0}};
constexpr auto             factored = to_zpk(lead); // ZPKResult: zero −2, pole −10, gain 1
static_assert(factored.success);
constexpr auto back = factored.zpk.to_transfer_function();
```

#### Conversions

| From → To | Call | What it does |
| --- | --- | --- |
| ZPK → TF | `ZPK::to_transfer_function` | Multiplies the factors out; always succeeds |
| ZPK → SS | `ZPK::to_state_space` | The companion realization of that transfer function |
| TF → ZPK | `to_zpk(tf)` | Roots of both polynomials; succeeds where the leading coefficients are not 0 and the eigenvalues converge |
| SS → ZPK | `to_zpk(sys)`, SISO | Zeros from the system pencil (`transmission_zeros`), gain from the Markov parameter at the relative degree |
| SS → TF | `to_transfer_function(sys)` or `ss2tf(sys)` | The factors of `to_zpk(sys)` multiplied out, checked against the Markov parameters |

A `StateSpace` carries `Ts`, and its conversion to a ZPK drops it: set it again on a model you realize from one.

The polynomial roots are the eigenvalues of the companion matrix (`mat::compute_eigenvalues`): closed form to degree 2, the Francis QR iteration above, and `success` false where it does not converge. The zeros of a `StateSpace` come from its system pencil, not from the numerator's coefficients, so they do not carry those coefficients' rounding. The root finding is solid for the orders of a plant, but it is not a multiprecision polynomial solver: past degree 8 to 12, keep a model as a `StateSpace`.

## SsFeed

Weighs one output in a mix, k · `y_iy`.

A term of `mix` (a plant output fed forward into an input) and of `mix_outputs`.

| Field | Type | Meaning |
| --- | --- | --- |
| `iy` | `size_t` | Output index (0-based). |
| `k` | `T` | Weight on that output. |

## PolyRootsResult

Roots of a real polynomial given highest power first.

For coefficients $c_0 x^{N-1} + c_1 x^{N-2} + \cdots + c_{N-1}$, returns the $N-1$ roots as eigenvalues of the companion matrix. Requires a nonzero leading coefficient $c_0$ (only an exact zero is rejected: the coefficients scale as powers of the variable's unit, so no magnitude floor on them is unit-invariant).

- Degree 0 (`N` == 1): empty root set, `success` = true

- Degree 1–2: closed form

- Higher degree: Francis QR via `mat::compute_eigenvalues`; `success` mirrors the eigen convergence flag

Note

Compare with MATLAB®'s roots(c).

| Field | Type | Meaning |
| --- | --- | --- |
| `roots` | `damp::array<damp::complex<T>, (N > 0 ? N - 1 : 0)>` | Roots (empty when N ≤ 1). |
| `success` | `bool` | true if leading coeff OK and eigen converged. |

- `as<U>();`: The same roots in the scalar `U`.

```cpp
template<typename U>
constexpr PolyRootsResult<N, U> as() const;
```

## ZPKResult

Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged.

Note

Compare with MATLAB®'s tf2zpk, or `[z, p, k] = zpkdata(tf)`.

| Field | Type | Meaning |
| --- | --- | --- |
| `zpk` | `ZPK<Nz, Np, T>` | Factored model (valid when success). |
| `success` | `bool` | true if both poly root solves succeeded. |

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr ZPKResult<Nz, Np, U> as() const;
```

## StateSpaceZPKResult

Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros.

Poles fill `poles`[0..NX). Finite zeros fill `zeros`[0..`n_zeros`). Call `as_zpk<Nz>()` for a `ZPK` when you know `n_zeros` at compile time.

Note

Compare with MATLAB®'s ss2zpk, or zpk(`ss_sys`).

| Field | Type | Meaning |
| --- | --- | --- |
| `poles` | `damp::array<damp::complex<T>, NX>` | Eigenvalues of A. |
| `zeros` | `damp::array<damp::complex<T>, NX>` | First `n_zeros` entries valid. |
| `n_zeros` | `size_t` | Number of finite zeros. |
| `gain` | `T` | Gain k of the monic factored form. |
| `success` | `bool` | true if the eigen/root solves converged. |

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr StateSpaceZPKResult<NX, U> as() const;
```

- `as_zpk<Nz>();`: Returns the model as a `ZPK` of Nz zeros, where Nz equals `n_zeros`.

```cpp
template<size_t Nz>
constexpr damp::optional<ZPK<Nz, NX, T>> as_zpk() const;
```

Returns: The `ZPK`, or an empty optional where Nz is not `n_zeros` or the factoring failed.

## Functions

- `eval_frf(sys, s);`: Evaluates a model's frequency response, G(s) or G(z), at one complex point.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NY, NU, damp::complex<T>>> eval_frf(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    damp::complex<T> s);
```

Continuous: $G(s) = C(sI-A)^{-1}B + D$. Discrete: $G(z) = C(zI-A)^{-1}B + D$.

It solves with `mat::solve`, forming no inverse, and returns an empty optional where $sI-A$ (or $zI-A$) is singular, such as exactly at a pole.

Note

Compare with MATLAB®'s evalfr and freqresp at a single complex point.

- `series(sys1, sys2);`: Connects two models in series, sys1 first: u → sys1 → sys2 → y.

```cpp
template<size_t NX1, size_t NU1, size_t NY1, size_t NW1, size_t NV1, size_t NX2, size_t NU2, size_t NY2, size_t NW2, size_t NV2, typename T>
    requires(NY1 == NU2)
constexpr damp::optional<StateSpace<NX1 + NX2, NU1, NY2, T, NW1 + NW2, NV1 + NV2>> series(
    const StateSpace<NX1, NU1, NY1, T, NW1, NV1>& sys1,
    const StateSpace<NX2, NU2, NY2, T, NW2, NV2>& sys2);
```

$$
A = \begin{bmatrix} A_1 & 0 \\ B_2 C_1 & A_2 \end{bmatrix},\;
   B = \begin{bmatrix} B_1 \\ B_2 D_1 \end{bmatrix},\;
   C = \begin{bmatrix} D_2 C_1 & C_2 \end{bmatrix},\;
   D = D_2 D_1
$$

Noise: $G = \mathrm{blkdiag}(G_1, G_2)$, $H = [D_2 H_1 \;\; H_2] $. The path of sys1's measurement noise into sys2's states ($B_2 H_1 v_1$) is not representable in the (G, H) split, where only $w$ drives states, and is dropped; model it as an extra process-noise input if it matters.

Returns: The connected model, or an empty optional where the sample times differ.

Note

Compare with MATLAB®'s series(sys1, sys2), which is also `sys2 * sys1`.

- `parallel(sys1, sys2);`: Connects two models in parallel: one input to both, their outputs summed.

```cpp
template<size_t NX1, size_t NU1, size_t NY1, size_t NW1, size_t NV1, size_t NX2, size_t NU2, size_t NY2, size_t NW2, size_t NV2, typename T>
    requires(NU1 == NU2) && (NY1 == NY2)
constexpr damp::optional<StateSpace<NX1 + NX2, NU1, NY1, T, NW1 + NW2, NV1 + NV2>> parallel(
    const StateSpace<NX1, NU1, NY1, T, NW1, NV1>& sys1,
    const StateSpace<NX2, NU2, NY2, T, NW2, NV2>& sys2);
```

Returns: The connected model, or an empty optional where the sample times differ.

Note

Compare with MATLAB®'s parallel(sys1, sys2), which is also `sys1 + sys2`.

- `feedback(StateSpace<NX1, NU1, NY1, T, NW1, NV1> sys1, StateSpace<NX2, NU2, NY2, T, NW2, NV2> sys2);`: Closes a negative feedback loop around two models, y = sys1(u − sys2(y)).

```cpp
template<size_t NX1, size_t NU1, size_t NY1, size_t NW1, size_t NV1, size_t NX2, size_t NU2, size_t NY2, size_t NW2, size_t NV2, typename T>
    requires(NY1 == NU2) && (NU1 == NY2)
constexpr damp::optional<StateSpace<NX1 + NX2, NU1, NY1, T, NW1 + NW2, NV1 + NV2>> feedback(
    const StateSpace<NX1, NU1, NY1, T, NW1, NV1>& sys1,
    const StateSpace<NX2, NU2, NY2, T, NW2, NV2>& sys2);
```

With $V=(I+D_2 D_1)^{-1}$, $W=(I+D_1 D_2)^{-1}$ (solved via LU, not explicit inverse). Returns `nullopt` if sample times differ or the algebraic loop is ill-posed: either matrix singular, or so close to it that $\|V\|_F (\|I\|_F + \|\,|D_2|\,|D_1|\,\|_F)$ (likewise W, entrywise magnitudes), its condition relative to the terms that form it, reaches 1/(64·n·eps), as in lft. Channels that do not interact (D₂D₁ = 0 by structure) add nothing to those terms, whatever their gains.

Noise: $G = \mathrm{blkdiag}(G_1, G_2)$ and $H = [W H_1 \;\; -W D_1 H_2] $ (the exact output map of $v$). The paths of measurement noise into states around the loop ($v_1$ through $B_2$, $v_2$ through $B_1$) are not representable in the (G, H) split, where only $w$ drives states, and are dropped.

Note

Compare with MATLAB®'s feedback(sys1, sys2), negative feedback.

- `lft(P, K);`: Closes K around the last outputs and inputs of P, the lower linear fractional transformation.

```cpp
template<size_t NXP, size_t NUP, size_t NYP, size_t NWP, size_t NVP, size_t NXK, size_t NUK, size_t NYK, size_t NWK, size_t NVK, typename T>
    requires(NUK <= NYP) && (NYK <= NUP)
constexpr damp::optional<StateSpace<NXP + NXK, NUP - NYK, NYP - NUK, T, NWP + NWK, NVP + NVK>> lft(
    const StateSpace<NXP, NUP, NYP, T, NWP, NVP>& P,
    const StateSpace<NXK, NUK, NYK, T, NWK, NVK>& K);
```

Closes the measured / controlled channels of a MIMO plant while the disturbance → performance channels stay open for analysis. `P` maps [w; u] → [z; y]: its last NYK inputs are the controls u, its last NUK outputs the measurements y, the rest the exogenous inputs w and performance outputs z. `K` maps y → u, and the result maps w → z:

$$
F_l(P, K) = P_{11} + P_{12} K (I - P_{22} K)^{-1} P_{21}.
$$

The loop is u = K y with no sign change, as MATLAB®'s lft: pass the controller negated for u = −K y. With $W = (I - D_{22} D_K)^{-1}$ (solved via LU, not an explicit inverse) the measurement is $y = W (C_2 x + D_{22} C_K x_K + D_{21} w)$ and the state is $[x; x_K] $.

Returns `nullopt` if sample times differ or the loop is ill-posed: $I - D_{22} D_K$ singular, or so close to it that $\|W\|_F (\|I\|_F + \|\,|D_{22}|\,|D_K|\,\|_F)$ (entrywise magnitudes), its condition relative to the terms that form it, reaches 1/(64·NUK·eps).

Noise: $G = \mathrm{blkdiag}(G_P, G_K)$; H is the exact map of P's and K's measurement noise to z. Their paths into the states around the loop are not representable in the (G, H) split, where only w drives states, and are dropped (as in feedback).

| Argument | Meaning |
| --- | --- |
| `P` | Generalized plant, inputs [w; u], outputs [z; y]. |
| `K` | Controller, NUK measurements in, NYK controls out. |

Returns: The closed loop w → z (NXP + NXK states), or `nullopt` as above.

Note

Compare with MATLAB®'s lft(P, K) (K's sizes set the partition).

#### References

- "Robust and Optimal Control" (Zhou, Doyle & Glover, 1996), §10 (linear fractional transformations)
- "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), Appendix A.7

- `subtract(sys1, sys2);`: Subtracts one model's output from another's, one input to both: y = y₁ − y₂.

```cpp
template<size_t NX1, size_t NU1, size_t NY1, size_t NW1, size_t NV1, size_t NX2, size_t NU2, size_t NY2, size_t NW2, size_t NV2, typename T>
    requires(NU1 == NU2) && (NY1 == NY2)
constexpr damp::optional<StateSpace<NX1 + NX2, NU1, NY1, T, NW1 + NW2, NV1 + NV2>> subtract(
    const StateSpace<NX1, NU1, NY1, T, NW1, NV1>& sys1,
    const StateSpace<NX2, NU2, NY2, T, NW2, NV2>& sys2);
```

Returns: The connected model, or an empty optional where the sample times differ.

- `operator+(sys1, sys2);`: Connects two models in parallel, as `parallel(sys1, sys2)` does.

```cpp
template<class S1, class S2>
constexpr auto operator+(const S1& sys1, const S2& sys2);
```

Either operand may be the optional an earlier operator returned, so a chain is checked once: an empty operand gives an empty result.

- `operator-(sys1, sys2);`: Subtracts one model's output from another's, as `subtract(sys1, sys2)` does.

```cpp
template<class S1, class S2>
constexpr auto operator-(const S1& sys1, const S2& sys2);
```

Either operand may be the optional an earlier operator returned, so a chain is checked once: an empty operand gives an empty result.

- `operator*(sys1, sys2);`: Connects two models in series, the right one first, as `series(sys2, sys1)` does.

```cpp
template<class S1, class S2>
constexpr auto operator*(const S1& sys1, const S2& sys2);
```

Signal path: $u \to \mathrm{sys2} \to \mathrm{sys1} \to y$ (the right factor acts first), so `a * b * c` is `series(series(c, b), a)`. `series` reads left to right. Either operand may be the optional an earlier operator returned, so a chain is checked once: an empty operand gives an empty result.

- `ss_gain(k);`: Makes a static gain y = k·u, with no states.

```cpp
template<typename T = double>
constexpr StateSpace<0, 1, 1, T> ss_gain(T k);
```

As the second argument of `feedback`, it closes a unity (or weighted) loop: `feedback(plant, ss_gain(1.0))`.

- `select(sys, iy, iu);`: Takes the channel of a model from one input to one output, `y_iy` / `u_iu`.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<StateSpace<NX, 1, 1, T, NW, NV>> select(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    size_t iy,
    size_t iu);
```

Returns: The channel's model, or an empty optional where `iy` or `iu` is out of range.

Note

Compare with MATLAB®'s `sys(iy + 1, iu + 1)`, whose indices count from 1.

- `mix(sys, iu, path_gain, feeds);`: Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NF>
constexpr damp::optional<StateSpace<NX, 1, NY, T, NW, NV>> mix(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    size_t iu,
    T path_gain,
    const damp::array<SsFeed<T>, NF>& feeds);
```

Example: a summer on a controlled-source command ($v_{\mathrm{sw}} = u + V_{\mathrm{out}}$). Returns NU=1, same NY. An ill-posed algebraic loop ($1 - k^\top D_{\cdot,\mathrm{iu}}$ lost to cancellation, relative to the terms forming it) is `nullopt`.

Noise: G is kept; H is the exact output map of v, $H + D_{\cdot,\mathrm{iu}} (1 - k^\top D_{\cdot,\mathrm{iu}})^{-1} k^\top H$. The path of measurement noise into the states through B is not representable in the (G, H) split and is dropped (as in feedback).

- `mix(sys, iu, path_gain);`: Scales one input by the path gain, `mix` with no output fed forward.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr auto mix(const StateSpace<NX, NU, NY, T, NW, NV>& sys, size_t iu, T path_gain = T{1});
```

- `mix_outputs(sys, terms);`: Combines a model's outputs into one, y = Σ αⱼ·yⱼ.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, size_t NT>
    requires(NT > 0)
constexpr damp::optional<StateSpace<NX, NU, 1, T, NW, NV>> mix_outputs(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const damp::array<SsFeed<T>, NT>& terms);
```

- `feedback_read(G_loop, G_out, k);`: Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out.

```cpp
template<size_t NX, typename T, size_t NW, size_t NV>
constexpr damp::optional<StateSpace<NX, 1, 1, T, NW, NV>> feedback_read(
    const StateSpace<NX, 1, 1, T, NW, NV>& G_loop,
    const StateSpace<NX, 1, 1, T, NW, NV>& G_out,
    T k = T{1});
```

`G_loop` and `G_out` must share A, B, and Ts (same realization, different C/D) — typically `series(C, P_i)` and `series(C, P_v)` from one mixed plant. G is that of `G_loop`; H is the exact map of v to the read output, $H_{out} - D_{out} k H_{loop} / (1 + k D_{loop})$. Returns `nullopt` if A, B, or Ts differ, or the loop is ill-posed (as feedback).

- `operator*(tf1, tf2);`: Connects two transfer functions in series, G1·G2.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto operator*(const TransferFunction<Nnum1, Nden1, T>& tf1,
                         const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `operator+(tf1, tf2);`: Connects two transfer functions in parallel, G1 + G2.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto operator+(const TransferFunction<Nnum1, Nden1, T>& tf1,
                         const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `operator-(tf1, tf2);`: Subtracts one transfer function from another, G1 − G2.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto operator-(const TransferFunction<Nnum1, Nden1, T>& tf1,
                         const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `series(tf1, tf2);`: Connects two transfer functions in series, G1·G2, as MATLAB®'s series does.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto series(const TransferFunction<Nnum1, Nden1, T>& tf1,
                      const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `parallel(tf1, tf2);`: Connects two transfer functions in parallel, G1 + G2, as MATLAB®'s parallel does.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto parallel(const TransferFunction<Nnum1, Nden1, T>& tf1,
                        const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `subtract(tf1, tf2);`: Subtracts one transfer function from another, G1 − G2.

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto subtract(const TransferFunction<Nnum1, Nden1, T>& tf1,
                        const TransferFunction<Nnum2, Nden2, T>& tf2);
```

- `feedback(TransferFunction<Nnum1, Nden1, T> sys1, TransferFunction<Nnum2, Nden2, T> sys2);`: Closes a negative feedback loop around two transfer functions, G/(1 + G·H).

```cpp
template<size_t Nnum1, size_t Nden1, size_t Nnum2, size_t Nden2, typename T>
constexpr auto feedback(const TransferFunction<Nnum1, Nden1, T>& sys1,
                        const TransferFunction<Nnum2, Nden2, T>& sys2);
```

The polynomials are multiplied out without cancellation: `design::minreal`, on the realized `StateSpace` or on the `ZPK`, takes out what cancels.

Note

Compare with MATLAB®'s feedback(sys1, sys2).

- `poly_roots(c);`: Finds the roots of a real polynomial, its coefficients highest power first.

```cpp
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr PolyRootsResult<N, T> poly_roots(const damp::array<T, N>& c);
```

| Argument | Meaning |
| --- | --- |
| `c` | Coefficients c₀, c₁, …, c_{N−1} of c₀·xᴺ⁻¹ + c₁·xᴺ⁻² + … + c_{N−1}. |

Returns: The roots, with `success` false where c₀ = 0 or the eigenvalues do not converge.

- `to_zpk(tf);`: Factors a SISO transfer function into its zeros, poles, and gain.

```cpp
template<size_t Nnum, size_t Nden, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr ZPKResult<(Nnum > 0 ? Nnum - 1 : 0), (Nden > 0 ? Nden - 1 : 0), T> to_zpk(
    const TransferFunction<Nnum, Nden, T>& tf);
```

Factors $G = \mathrm{num}/\mathrm{den}$ by rooting both real polynomials. The ZPK gain is $k = a_{\mathrm{num,lead}} / a_{\mathrm{den,lead}}$ so $G(s) = k \prod(s-z)/\prod(s-p)$ with monic factors.

Requires nonzero leading coefficients (a zero-padded array has fewer roots than its fixed size and is rejected; a constant denominator of 0 is refused too). That includes the numerator `to_transfer_function`(`StateSpace`) returns for a strictly proper model, padded with leading zeros: `to_zpk`(`StateSpace`) is the direct route there. Degree ≥ 3 uses iterative QR (design-time).

| Argument | Meaning |
| --- | --- |
| `tf` | Transfer function (coefficients highest power first). |

Returns: The factored model, with `success` false where a leading coefficient is 0 or the roots do not converge.

Note

Compare with MATLAB®'s tf2zpk, or zpk(`tf_sys`).

#### See also

- `ZPK::to_transfer_function`, the inverse map, and `poly_roots`.

- `to_zpk(sys);`: Factors a SISO state-space model into its zeros, poles, and gain.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
    requires damp::is_floating_point_v<T>
constexpr StateSpaceZPKResult<NX, T> to_zpk(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

- Poles: eigenvalues of $A$

- Zeros: `transmission_zeros`, the finite zeros of the system pencil (QZ on the pencil reduced by orthogonal transformations; no polynomial is formed and D is not inverted). A D at roundoff level counts as zero, and the zeros it would put far out as infinite

- Gain: the leading numerator coefficient, the Markov parameter at the relative degree r = NX − `n_zeros`: $k = D$ for r = 0, $k = C A^{r-1} B$ otherwise

The rank decisions are relative to the model scaled by powers of two, so `n_zeros` does not depend on the units of time, of the input, of the output, or of the states.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO plant (NU = NY = 1). |

Returns: The factored model, with its number of finite zeros.

Note

Compare with MATLAB®'s zpk(sys) for SISO ss.

- `to_transfer_function(sys);`: Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr TransferFunction<NX + 1, NX + 1, T> to_transfer_function(
    const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Monic denominator, highest power first. The leading numerator coefficient, num[0], is `D` (zero when strictly proper, so the numerator is padded with leading zeros, which `to_zpk`(`TransferFunction`) refuses: `to_zpk`(`StateSpace`) is the direct route to the factors).

The polynomials are the expanded factors of `to_zpk`(`StateSpace`): den = ∏(s − pᵢ) over the eigenvalues of A, num = k·∏(s − zᵢ) over the transmission zeros, k the Markov parameter at the relative degree. Expanding factors loses no digits to cancellation when the poles spread over decades, which the Faddeev–LeVerrier trace recursion does (its coefficients come from cancelling terms that grow like |λ_max|ᵏ). The numerator is checked against the Markov parameters, num[k] = Σ_{j≤k} den[j]·h_{k−j} with h₀ = D and hᵢ = C·A^{i−1}·B: transmission zeros of a badly scaled pencil (a Tustin realization in float, B ~ 1e−9 against C ~ 1e6) can move by percents, and when the expanded factors miss that sum by more than its roundoff the sum is the numerator. Faddeev–LeVerrier is the fallback only when the eigenvalue or zero computation does not converge.

Note

Compare with MATLAB®'s ss2tf, or tf(`ss_sys`).

#### References

- "Computation of zeros of linear multivariable systems" (Emami-Naeini & Van Dooren, 1982)

- `ss2tf(sys);`: Converts a SISO state-space model to a transfer function, as `to_transfer_function` does.

```cpp
template<size_t NX, typename T = double, size_t NW = 0, size_t NV = 0>
constexpr TransferFunction<NX + 1, NX + 1, T> ss2tf(const StateSpace<NX, 1, 1, T, NW, NV>& sys);
```

Note

Compare with MATLAB®'s ss2tf.

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini)

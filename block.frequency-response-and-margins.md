# Frequency response and margins

Computes frequency responses and margins: Bode, Nyquist, Nichols, singular values, loop metrics, and Middlebrook's impedance test. Computes disk margins, the gain and phase variation a loop tolerates at once, SISO and loop-at-a-time MIMO. Forms the gang of four and gang of seven, the closed-loop maps of a plant and its controller, as state-space models. Computes the DC gain and the H2 and H∞ norms of a state-space model. Computes open-loop poles, damping and natural frequency, pole-zero maps, and the root locus.

Header <damp/analysis/frequency.hpp>, Header <damp/analysis/disk_margin.hpp>, Header <damp/analysis/sensitivity.hpp>, Header <damp/analysis/norms.hpp>, Header <damp/analysis/poles.hpp>, Category Analysis and simulation

## Overview

Use these to check a loop before it runs: how much gain and phase it can lose before it oscillates, how much it amplifies a disturbance, and where its bandwidth is. Each call takes a model, a `StateSpace` or a `TransferFunction`, and a grid of frequencies in rad/s, such as `analysis::geomspace(0.01, 100.0, 500)`. A model with a sample time is evaluated on the unit circle, $z = e^{j\omega T_s}$, so a law's sampled loop is analyzed as the firmware runs it. Which call for which question:

- the margins of a loop L, broken at the plant's input and closed under negative feedback: `analysis::loop_metrics(L, w)` gives the gain and phase margins, the bandwidth, and the peak sensitivity in one result, and `analysis::loop_response(L, w)` keeps the curves of L, S, and T;

- the curves alone, to plot or to read a number off: `analysis::bode`, `analysis::nyquist`, and `analysis::nichols`;

- gain and phase that vary at once: `analysis::disk_margin`, and for a MIMO loop `analysis::loop_at_a_time_disk_margin`;

- the closed-loop maps of a plant and its controller, the load and noise responses included: `analysis::gang_of_four`, and their peaks with `analysis::norm_hinf`;

- a MIMO model's gain over frequency: `analysis::sigma`, its singular values;

- a source and a load that are stable apart but may not be together, such as an input filter ahead of a converter: `analysis::impedance`, then `analysis::middlebrook`;

- the poles, their damping, and how they move with a gain: `analysis::damp`, `analysis::pzmap`, and `analysis::rlocus`.

#### Example

```cpp
// The loop L(s) = 4/(s + 1)³, broken at the plant's input: a gain of 4 on three lags
constexpr TransferFunction L{.num = {4.0}, .den = {1.0, 3.0, 3.0, 1.0}};
const auto w = analysis::geomspace(0.01, 100.0, 500); // [rad/s]

const auto m = analysis::loop_metrics(L, w);
// m.gain_margin is {6 dB, at 1.73 rad/s}, m.phase_margin {27°, at 1.23 rad/s}

const auto curves = analysis::bode(L, w);                      // to plot: curves.points[k].magnitude_db
const auto disk = analysis::disk_margin(*L.to_state_space()); // gain and phase varying at once
// disk.gain_low to disk.gain_high is 0.68 to 1.47, with ±21° of phase
```

These run on the host: `#include <damp/workbench.hpp>`. They return `std::vector`s and never go in firmware. A frequency that sits on a pole on the imaginary axis, or on the unit circle, is skipped, so a result may hold fewer points than the grid. Where the loop crosses 0 dB or −180° more than once, the margins are those of the crossing nearest to instability. They are read off the grid between samples, so give the grid a few hundred points over the decades around the crossover; `analysis::norm_hinf` and `analysis::disk_margin` need no grid.

## Functions

- `analysis::bode(sys, omega);`: Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr BodeResult<T> bode(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                             const std::vector<T>& omega);
```

A continuous model is evaluated at $G(j\omega) = C(j\omega I - A)^{-1}B + D$, and a discrete one (`Ts > 0`) on the unit circle, at $z = e^{j\omega T_s}$.

Frequencies where $sI-A$ (or $zI-A$) is singular — i.e. the evaluation point sits exactly on a jω-axis / unit-circle pole — are omitted from the result. No infinite or NaN samples are fabricated; the returned grid may be shorter than `omega`. `eval_frf` returns `nullopt` at those points and this function skips them.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system (continuous or discrete). |
| `omega` | Vector of frequencies (rad/s). |

Returns: `BodeResult` with magnitude and phase at each successfully evaluated frequency.

Note

Compare with MATLAB®'s bode(sys, w) (data portion).

#### See also

- `eval_frf()`, `nyquist()`, `sigma()`

- `analysis::bode(num, den, omega);`: Computes the Bode data of a continuous SISO transfer function given by its coefficients.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const damp::array<T, Nnum>& num,
                             const damp::array<T, Nden>& den,
                             const std::vector<T>& omega);
```

Evaluates $H(j\omega) = \mathrm{num}(j\omega) / \mathrm{den}(j\omega)$ over the grid. Samples where den(jω) vanishes to round-off relative to Σ|den_i|·|ω|^i (jω-axis poles) are omitted — same honest skip policy as the state-space overload.

| Argument | Meaning |
| --- | --- |
| `num` | Numerator coefficients, highest power of s first. |
| `den` | Denominator coefficients, highest power of s first. |
| `omega` | Vector of frequencies (rad/s). |

Returns: `BodeResult` with magnitude and phase at each successfully evaluated frequency.

- `analysis::bode(tf, omega);`: Computes the Bode data of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr BodeResult<T> bode(const TransferFunction<Nnum, Nden, T>& tf,
                             const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s bode(sys, w) (its data).

- `analysis::loop_response(StateSpace<NX, 1, 1, T, NW, NV> loop, vector<T> omega);`: Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr LoopResponseResult<T> loop_response(const StateSpace<NX, 1, 1, T, NW, NV>& loop,
                                              const std::vector<T>& omega);
```

At each frequency, $S = 1/(1 + L)$ and $T = L/(1 + L)$. A continuous model is evaluated at $s = j\omega$, a discrete one at $z = e^{j\omega T_s}$. A frequency on a pole of L is skipped, as by `bode()`, and so is one on a closed-loop pole (1 + L = 0), where S and T are not finite.

- `analysis::loop_response(TransferFunction<Nnum, Nden, T> loop, vector<T> omega);`: Computes a continuous SISO transfer function loop's L, S, T, and Nyquist curve.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr LoopResponseResult<T> loop_response(const TransferFunction<Nnum, Nden, T>& loop,
                                              const std::vector<T>& omega);
```

Returns an empty result where the leading coefficient of the denominator is zero.

- `analysis::loop_metrics(StateSpace<NX, 1, 1, T, NW, NV> loop, vector<T> omega);`: Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr LoopSummary<T> loop_metrics(const StateSpace<NX, 1, 1, T, NW, NV>& loop,
                                      const std::vector<T>& omega);
```

The loop L is broken at the plant's input, closed under negative feedback: the plant in series with the controller, its sign such that the closed loop is L/(1 + L).

- `analysis::loop_metrics(TransferFunction<Nnum, Nden, T> loop, vector<T> omega);`: Computes a continuous SISO transfer function loop's margins, bandwidth, and peak sensitivity in one call.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr LoopSummary<T> loop_metrics(const TransferFunction<Nnum, Nden, T>& loop,
                                      const std::vector<T>& omega);
```

- `analysis::disk_margin(loop, skew);`: Computes the disk margin of a SISO loop L under negative feedback: the gain and phase it tolerates varying together.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr DiskMarginResult<T> disk_margin(const StateSpace<NX, 1, 1, T, NW, NV>& loop,
                                          T skew = T{0});
```

With S = 1/(1 + L), the loop tolerates every perturbation in the disk D(α, σ) up to

$$
\alpha_{\max} = \frac{1}{\max_\omega \left| S(j\omega) + \tfrac{\sigma - 1}{2} \right|},
$$

which for the balanced disk (σ = 0) is $2 / \lVert S - T \rVert_\infty$. The disk meets the real axis at the gain margins $g_{\min} = \frac{2 - \alpha(1-\sigma)}{2 + \alpha(1+\sigma)}$ and $g_{\max} = \frac{2 + \alpha(1-\sigma)}{2 - \alpha(1+\sigma)}$ (unbounded once the denominator reaches 0), and the unit circle at the phase margin $\cos\phi = \frac{4 - \alpha^2(1+\sigma^2)}{4 + \alpha^2(1-\sigma^2)}$; for σ = 0 that is $\phi = 2\arctan(\alpha/2)$. Unlike the classical margins, these hold for gain and phase varying together.

The peak is the H∞ norm of $S + (\sigma - 1)/2$, computed by `norm_hinf()` on the realization $(A - B(1+D)^{-1}C,\; B(1+D)^{-1},\; -(1+D)^{-1}C,\; (1+D)^{-1} + (\sigma-1)/2)$ to the relative tolerance `default_tol()`, so a narrow peak between frequency samples is not missed. A nominal closed loop that is not stable, or 1 + D = 0, has no disk margin: `alpha` = 0, `stable` = false.

| Argument | Meaning |
| --- | --- |
| `loop` | Open-loop SISO L (continuous or discrete). |
| `skew` | Disk skew σ (default 0, the balanced disk), finite. |

Returns: Disk margin α, gain interval, phase margin, and critical frequency; success false for a non-finite skew.

Note

Compare with MATLAB®'s DM = diskmargin(L, sigma): DiskMargin, GainMargin, PhaseMargin, and Frequency. `matlab::diskmargin` is the alias.

#### References

- "An Introduction to Disk Margins" (Seiler, Packard & Gahinet, 2020), IEEE Control Systems Magazine 40(5), https://doi.org/10.1109/MCS.2020.3005277

#### See also

- `loop_at_a_time_disk_margin()` for a MIMO loop

- `analysis::nyquist(sys, omega);`: Computes the Nyquist curve of a SISO state-space loop over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NyquistResult<T> nyquist(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

A continuous model is evaluated at $s = j\omega$, a discrete one at $z = e^{j\omega T_s}$. A frequency on a pole is skipped, as by `bode()`.

Note

Compare with MATLAB®'s nyquist(sys, w) (data portion).

- `analysis::nyquist(tf, omega);`: Computes the Nyquist curve of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NyquistResult<T> nyquist(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Realizes `tf` in companion form and takes the state-space path. Returns an empty result where the leading coefficient of the denominator is zero.

- `analysis::nichols(bode);`: Builds the Nichols locus from Bode data already computed.

```cpp
template<typename T>
constexpr NicholsResult<T> nichols(const BodeResult<T>& bode);
```

Copies $(\phi(\omega),\,|G|_{\mathrm{dB}}(\omega))$ from each Bode sample. Phase is left as stored on the Bode result (typically principal value in $[-180, 180]$); unwrap with `unwrap_phase_deg` if a continuous locus is needed.

| Argument | Meaning |
| --- | --- |
| `bode` | `BodeResult` from `analysis::bode()`. |

Returns: `NicholsResult` with the same frequency samples.

Note

Compare with MATLAB®'s nichols(sys) (data portion).

- `analysis::nichols(sys, omega);`: Computes the Nichols locus of a SISO state-space model over a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr NicholsResult<T> nichols(const StateSpace<NX, 1, 1, T, NW, NV>& sys,
                                   const std::vector<T>& omega);
```

Continuous-time systems use $s = j\omega$; discrete-time systems use $z = e^{j\omega T_s}$ (same dispatch as `bode()`).

| Argument | Meaning |
| --- | --- |
| `sys` | SISO state-space system. |
| `omega` | Frequency grid (rad/s). |

Returns: `NicholsResult` open-loop phase vs magnitude locus.

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::nichols(tf, omega);`: Computes the Nichols locus of a continuous SISO transfer function over a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr NicholsResult<T> nichols(const TransferFunction<Nnum, Nden, T>& tf,
                                   const std::vector<T>& omega);
```

Note

Compare with MATLAB®'s nichols(sys, w).

- `analysis::sigma(sys, omega);`: Computes the singular values of a state-space model's response over a grid, MIMO or SISO.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr SigmaResult<(NY < NU ? NY : NU), T> sigma(
    const StateSpace<NX, NU, NY, T, NW, NV>& sys,
    const std::vector<T>& omega);
```

At each `omega` sample evaluates $G$ on the stability boundary (continuous: $s=j\omega$; discrete: $z=e^{j\omega T_s}$) and returns all singular values of $G$ in descending order. SISO reduces to $\sigma_1 = |G|$ without forming an SVD.

A frequency on a pole is skipped, as by `bode()`, so the result may hold fewer points than `omega`.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (any NU, NY). |
| `omega` | Frequency grid (rad/s). |

Returns: `SigmaResult` with NS = min(NY, NU) singular values per frequency.

Note

Compare with MATLAB®'s sigma(sys, w).

#### See also

- `norm_hinf()` for the peak of σ̄ over all frequencies
- `mat::svd()` for the underlying decomposition

- `analysis::sigma(tf, omega);`: Computes the gain of a continuous SISO transfer function over a grid, as its one singular value.

```cpp
template<size_t Nnum, size_t Nden, typename T>
constexpr SigmaResult<1, T> sigma(const TransferFunction<Nnum, Nden, T>& tf,
                                  const std::vector<T>& omega);
```

Returns an empty result if companion realization fails.

Note

Compare with MATLAB®'s sigma(sys, w).

- `analysis::unwrap_phase_deg(phase_deg);`: Unwraps phase samples in degrees, removing the jumps of 360° at ±180°.

```cpp
template<typename T>
constexpr std::vector<T> unwrap_phase_deg(const std::vector<T>& phase_deg);
```

Given wrapped phase samples (typically in [-180, 180]), produces a continuous phase trajectory by adding/subtracting 360 deg at jumps.

| Argument | Meaning |
| --- | --- |
| `phase_deg` | Wrapped phase samples in degrees. |

Returns: Unwrapped phase samples in degrees.

- `analysis::phase_margin_unwrapped(result);`: Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped.

```cpp
template<typename T>
constexpr damp::optional<damp::pair<T, T>> phase_margin_unwrapped(const BodeResult<T>& result);
```

Scans every 0 dB crossing of the Bode magnitude, downward and upward, computes 180° + phase(ωc) at each, maps it to (-180, 180], and keeps the crossing with the smallest |PM|: the critical one when the loop crosses 0 dB more than once (a resonance poking above 0 dB).

Returns: {the phase margin [deg], the gain crossover [rad/s]}, or empty without a 0 dB crossing.

- `analysis::gain_margin_unwrapped(result);`: Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped.

```cpp
template<typename T>
constexpr damp::optional<damp::pair<T, T>> gain_margin_unwrapped(const BodeResult<T>& result);
```

Scans every crossing of -180° (mod 360°) on the unwrapped phase trajectory, computes the gain margin −|L|_dB at each, and keeps the crossing with the smallest |GM_dB|: the critical one for a conditionally stable loop, where a gain increase and a gain decrease both destabilize.

Returns: {the gain margin [dB], the phase crossover [rad/s]}, or empty without a −180° (mod 360°) crossing.

- `analysis::summarize_loop_response(response);`: Reads a loop's margins, bandwidth, and peak sensitivity off a `loop_response()` result.

```cpp
template<typename T>
constexpr LoopSummary<T> summarize_loop_response(const LoopResponseResult<T>& response);
```

- `analysis::impedance_from_admittance(admittance_sys, omega);`: Computes an impedance over a grid from a SISO admittance model, Z = 1/G.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr ImpedanceResult<T> impedance_from_admittance(
    const StateSpace<NX, 1, 1, T, NW, NV>& admittance_sys,
    const std::vector<T>& omega);
```

Given a model G = I/V (an admittance: the current out per voltage in), computes Z = 1/G = V/I at each frequency. A continuous model is evaluated at $s = j\omega$, a discrete one (`Ts > 0`) on the unit circle, as by `bode()`. A zero of the admittance on the grid, where Z is not finite, is skipped, as `eval_frf()` skips a pole.

| Argument | Meaning |
| --- | --- |
| `admittance_sys` | SISO state-space system where output = current, input = voltage. |
| `omega` | Vector of frequencies (rad/s). |

Returns: `ImpedanceResult` with Z at each frequency.

- `analysis::impedance(impedance_sys, omega);`: Computes an impedance over a grid from a SISO impedance model.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
constexpr ImpedanceResult<T> impedance(const StateSpace<NX, 1, 1, T, NW, NV>& impedance_sys,
                                       const std::vector<T>& omega);
```

Given Z directly as a state-space system (voltage out per current in), evaluates the frequency response. A continuous model is evaluated at $s = j\omega$, a discrete one on the unit circle, as by `bode()`.

| Argument | Meaning |
| --- | --- |
| `impedance_sys` | SISO state-space system where output = voltage, input = current. |
| `omega` | Vector of frequencies (rad/s). |

Returns: `ImpedanceResult` with Z at each frequency.

- `analysis::middlebrook(Z_source, Z_load);`: Tests a source and a load for stability together by Middlebrook's criterion, from their impedances.

```cpp
template<typename T>
constexpr MiddlebrookResult<T> middlebrook(const ImpedanceResult<T>& Z_source,
                                           const ImpedanceResult<T>& Z_load);
```

Evaluates the minor loop gain T_m = Z_s / Z_L. Z_s and Z_L come from measurement, from `impedance()` of an impedance model (V/I), or from `impedance_from_admittance()` of an admittance model (I/V). Samples are paired by equal ω (both results in the same grid order); a frequency present in only one is dropped, and so is one where Z_L = 0 (T_m not finite).

| Argument | Meaning |
| --- | --- |
| `Z_source` | Source impedance frequency response. |
| `Z_load` | Load impedance frequency response. |

Returns: `MiddlebrookResult` with minor loop gain and margins.

- `analysis::loop_at_a_time_disk_margin(loop, skew);`: Computes the disk margin of each channel of a square MIMO loop L, broken one at a time with the others closed.

```cpp
template<size_t NX, size_t N, size_t NW, size_t NV, typename T>
constexpr LoopDiskMarginResult<N, T> loop_at_a_time_disk_margin(
    const StateSpace<NX, N, N, T, NW, NV>& loop,
    T skew = T{0});
```

Breaking loop i with the others closed leaves the SISO loop $L_i$ with $1/(1 + L_i) = S_{ii}$, the i-th diagonal entry of $S = (I + L)^{-1}$. Each channel's margin is therefore `disk_margin()`'s computation on $S_{ii}$: the peak of $|S_{ii} + (\sigma - 1)/2|$ by `norm_hinf()`, and the same gain and phase margins. Where the loop is broken (plant input or output) is the caller's choice of L. A diagonal L gives each channel's SISO disk margin.

Each margin holds for a perturbation in its own channel with the other channels at their nominal values. The multiloop (simultaneous) disk margin, for independent perturbations in every channel at once, is a structured singular value (μ) problem and is not computed: it can be much smaller than every loop-at-a-time margin, as for a spinning satellite whose channels each tolerate any gain increase while a small simultaneous perturbation destabilizes the loop.

| Argument | Meaning |
| --- | --- |
| `loop` | Open-loop square MIMO L (continuous or discrete), N inputs and N outputs. |
| `skew` | Disk skew σ (default 0, the balanced disk), finite. |

Returns: Per-channel disk margins, nominal stability, and success (false for a non-finite skew).

Note

Compare with MATLAB®'s DM = diskmargin(L, sigma) for a MIMO L (the loop-at-a-time margins; the multiloop MM is not computed). `matlab::diskmargin` is the alias.

#### References

- "An Introduction to Disk Margins" (Seiler, Packard & Gahinet, 2020), IEEE Control Systems Magazine 40(5), https://doi.org/10.1109/MCS.2020.3005277

#### See also

- `disk_margin()`

- `analysis::gang_of_seven(plant, controller);`: Forms the gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y]: the gang of four and the responses to the reference.

```cpp
template<size_t NXP, size_t NU, size_t NY, size_t NWP, size_t NVP, size_t NXK, size_t NUK, size_t NYK, size_t NWK, size_t NVK, typename T>
    requires(NUK == 2 * NY) && (NYK == NU)
constexpr GangOfSevenResult<NXP + NXK, NU, NY, T> gang_of_seven(
    const StateSpace<NXP, NU, NY, T, NWP, NVP>& plant,
    const StateSpace<NXK, NUK, NYK, T, NWK, NVK>& controller);
```

The controller is the map from the reference and the measurement to the control, the way a law's `step(r, y)` reads: its first NY inputs are r, its last NY inputs y. Split as $u = C_r r - C_y y$, the loop closes through $C_y$ alone, so S, T, PS, and CS are those of $C_y$, and the reference reaches y, u, and e = r − y through $C_r$:

$$
y = (I + P C_y)^{-1} P C_r\, r, \qquad u = (I + C_y P)^{-1} C_r\, r .
$$

A setpoint weight on P or D changes the reference responses and leaves the four alone.

The loop is built as the generalized plant with inputs [r; d; n; u] and outputs [y; u; r; y + n], closed by `lft()`, so every member is a block of one closed loop on the NXP + NXK states [x_P; x_K]: T is −(n → y), S = I − T, PS is d → y, and CS is −(n → u). The plant's and controller's noise channels (G, H) are not carried.

Returns `success` = false when the sample times differ or the loop is not well posed (`lft()` refuses I − D₂₂D_K). An unstable closed loop is returned with `stable` = false; `norm_hinf()` refuses its members.

| Argument | Meaning |
| --- | --- |
| `plant` | Plant P, NU inputs and NY outputs (continuous or discrete). |
| `controller` | Controller K, inputs [r; y] (2·NY), NU outputs, on the plant's sample time. |

Returns: The seven closed-loop maps, closed-loop stability, and success.

Note

Compare with MATLAB®'s loopsens(P, C) (Robust Control Toolbox), which returns the one-degree-of-freedom set with input- and output-side forms.

#### References

- "Feedback Systems: An Introduction for Scientists and Engineers" (Åström & Murray, 2008), §12.1 (the gang of four and the gang of six)
- "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), §3.2 (input and output sensitivities)

#### See also

- `gang_of_four()`, `norm_hinf()` for the peaks

- `analysis::gang_of_four(plant, controller);`: Forms the gang of four of a plant P and a controller C on the error, u = C(r − y): the sensitivity, its complement, and the load and noise responses.

```cpp
template<size_t NXP, size_t NU, size_t NY, size_t NWP, size_t NVP, size_t NXC, size_t NUC, size_t NYC, size_t NWC, size_t NVC, typename T>
    requires(NUC == NY) && (NYC == NU)
constexpr GangOfFourResult<NXP + NXC, NU, NY, T> gang_of_four(
    const StateSpace<NXP, NU, NY, T, NWP, NVP>& plant,
    const StateSpace<NXC, NUC, NYC, T, NWC, NVC>& controller);
```

$$
S = (I + PC)^{-1},\quad T = PC(I + PC)^{-1},\quad PS = P(I + CP)^{-1},\quad CS = C(I + PC)^{-1}.
$$

S and T alone do not show a plant pole the controller cancels: it stays in PS, the response to a load disturbance, and CS is the gain from measurement noise to the actuator. The peaks are `norm_hinf()` of each member, e.g. $M_s = \lVert S \rVert_\infty$.

Runs `gang_of_seven()` with K = [C, −C] on [r; y], so the members are blocks of one closed loop on the NXP + NXC states [x_P; x_C].

```cpp
const auto g = analysis::gang_of_four(plant, *design::PIDGains{.Kp = 2.0, .Ki = 3.0}.to_continuous_state_space());
const auto Ms = analysis::norm_hinf(g.sensitivity);      // peak sensitivity and its frequency
const auto Mn = analysis::norm_hinf(g.noise_sensitivity); // noise → actuator gain
```

| Argument | Meaning |
| --- | --- |
| `plant` | Plant P, NU inputs and NY outputs (continuous or discrete). |
| `controller` | Controller C from the error r − y (NY inputs) to u (NU outputs). |

Returns: S, T, PS, CS, closed-loop stability, and success.

Note

Compare with MATLAB®'s loopsens(P, C) (Robust Control Toolbox): So, To, PSi, and CSo.

#### References

- "Feedback Systems: An Introduction for Scientists and Engineers" (Åström & Murray, 2008), §12.1 (the gang of four)

#### See also

- `gang_of_seven()` for a controller with separate setpoint and feedback paths

- `analysis::dcgain(sys);`: Computes the steady-state gain of a model, its response to a constant input.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<Matrix<NY, NU, T>> dcgain(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

$G(0) = C(-A)^{-1}B + D$ for a continuous model, and $G(1) = C(I - A)^{-1}B + D$ for a discrete one, each by a solve.

Returns: DC gain matrix, or nullopt if A is singular at the evaluation point.

Note

Compare with MATLAB®'s dcgain(sys).

- `analysis::norm_h2(sys);`: Computes the H2 norm of a stable state-space model, the RMS of its output under white noise.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr damp::optional<T> norm_h2(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

$\lVert G \rVert_2^2 = \mathrm{tr}(C W_c C^\top)$ (continuous) or $\mathrm{tr}(C W_c C^\top + D D^\top)$ (discrete), where $W_c$ is the controllability Gramian. The continuous H2 norm is finite only for a strictly proper model ($D = 0$): with a nonzero $D$ it is unbounded, and this returns an empty optional, never a +Inf.

Returns: ‖G‖₂, or `damp::nullopt` if the Gramian solve fails or the continuous norm is infinite (D != 0).

Note

Compare with MATLAB®'s norm(sys, 2). Requires $A$ stable.

#### See also

- `norm_hinf()`, `stability::controllability_gramian()`.

- `analysis::norm_hinf(sys, tol);`: Computes the H∞ norm of a stable state-space model, the peak of its largest singular value over frequency, and where it peaks.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
constexpr HinfNormResult<T> norm_hinf(const StateSpace<NX, NU, NY, T, NW, NV>& sys,
                                      T tol = default_tol<T>());
```

On a sensitivity S it is the peak sensitivity Ms, the distance to instability that the classical margins only bound; on a MIMO model it is the worst gain over every direction.

Computed to a relative tolerance by the Bruinsma–Steinbuch algorithm: a lower bound $\gamma_{lb}$ from DC, ω → ∞, and the pole magnitudes, then the imaginary-axis eigenvalues of the Hamiltonian $H(\gamma)$ at $\gamma = (1 + 2\,\mathrm{tol})\gamma_{lb}$. Those eigenvalues are the frequencies where a singular value of $G(j\omega)$ equals $\gamma$; σ̄ at the midpoints between them raises the bound, and the iteration converges quadratically. It stops when $H(\gamma)$ has no imaginary eigenvalue, so $\gamma_{lb} \le \lVert G \rVert_\infty \le (1 + 2\,\mathrm{tol})\gamma_{lb}$, with a cap of 30 passes.

A discrete system is mapped to the continuous one with the same values on the boundary, $G_c(s) = G\!\left(\frac{1+s}{1-s}\right)$: $A_c = (A+I)^{-1}(A-I)$, $B_c = \sqrt2 (A+I)^{-1}B$, $C_c = \sqrt2\,C(A+I)^{-1}$, $D_c = D - C(A+I)^{-1}B$, by solves with $A + I$ (nonsingular for a stable A). The unit circle $z = e^{j\theta}$ maps to $s = j\tan(\theta/2)$, so the norms agree, and σ̄ is evaluated on the discrete G at $\theta = 2\arctan\omega_c$.

An unstable or marginally stable A (Re λ ≥ 0, or |λ| ≥ 1 for a discrete system) has no H∞ norm: `success` = false, as `norm_h2()` returns nullopt. So does a `tol` that is not positive.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `tol` | Relative tolerance on the norm, > 0 (default 1e-12, 1e-6 for float). |

Returns: Peak gain, its frequency [rad/s], and whether it converged.

Note

Compare with MATLAB®'s [ninf, fpeak] = hinfnorm(sys, tol) / norm(sys, Inf); `matlab::hinfnorm` is the alias.

#### References

- "A Fast Algorithm to Compute the H∞-Norm of a Transfer Function Matrix" (Bruinsma & Steinbuch, 1990), Systems & Control Letters 14(4)
- "A Regularity Result for the Singular Values of a Transfer Matrix and a Quadratically Convergent Algorithm for Computing its L∞-Norm" (Boyd & Balakrishnan, 1990), Systems & Control Letters 15(1)

#### See also

- `norm_h2()`, `sigma()`

- `analysis::poles(A);`: Returns the poles of a state matrix, the eigenvalues of A.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<damp::array<damp::complex<T>, NX>> poles(const Matrix<NX, NX, T>& A);
```

The eigenvalues from the Francis QR eigensolver, or nullopt when it does not converge or A has a non-finite entry.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |

Returns: Pole locations as complex numbers, or nullopt if the eigensolver fails.

- `analysis::damp(A);`: Computes the natural frequency, damping ratio, and time constant of each pole of A.

```cpp
template<size_t NX, typename T = double>
constexpr damp::optional<damp::array<PoleInfo<T>, NX>> damp(const Matrix<NX, NX, T>& A);
```

Reads A as a continuous model's, its poles in the s-plane. For a discrete model's, map each pole z to $s = \ln(z) / T_s$ first.

| Argument | Meaning |
| --- | --- |
| `A` | State matrix. |

Returns: Array of `PoleInfo` with ωn, ζ, τ for each pole, or nullopt if the eigensolver fails (as `poles`).

- `analysis::poly_roots(c);`: Returns the roots of a polynomial, its coefficients highest power first.

```cpp
template<size_t N, typename T>
std::vector<damp::complex<T>> poly_roots(const damp::array<T, N>& c);
```

For coefficients c[0]·x^{N-1} + … + c[N-2]·x + c[N-1], returns the roots as the eigenvalues of the companion matrix. Leading zero coefficients (fixed-size padding, e.g. a TF numerator of lower degree than its array) are dropped, so a degree-m polynomial yields m roots. An all-zero polynomial, or an eigensolver that does not converge, yields no roots.

- `analysis::pzmap(tf);`: Returns the poles and zeros of a SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
PoleZeroMap<T> pzmap(const TransferFunction<Nnum, Nden, T>& tf);
```

Poles are the roots of the denominator, zeros the roots of the numerator.

Note

Compare with MATLAB®'s pzmap(tf).

- `analysis::pzmap(A);`: Returns the poles of a state matrix, the eigenvalues of A, with no zeros.

```cpp
template<size_t NX, typename T>
PoleZeroMap<T> pzmap(const Matrix<NX, NX, T>& A);
```

`pzmap(sys)` on a `StateSpace` adds the transmission zeros. No poles when the eigensolver fails.

- `analysis::pzmap(sys);`: Returns the poles and transmission zeros of a state-space model.

```cpp
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV>
PoleZeroMap<T> pzmap(const StateSpace<NX, NU, NY, T, NW, NV>& sys);
```

Any number of inputs and outputs. The poles are the eigenvalues of A, and the zeros are `transmission_zeros(sys)`, none when it fails.

Note

Compare with MATLAB®'s pzmap(sys).

- `analysis::rlocus(sys, gains);`: Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid.

```cpp
template<size_t NX, size_t NW, size_t NV, typename T>
RootLocusResult<T> rlocus(const StateSpace<NX, 1, 1, T, NW, NV>& sys, const std::vector<T>& gains);
```

Samples the closed-loop poles of the negative feedback $u = -k y$ at each gain in `gains`. Points where $|1 + k D|$ is near zero (infinite closed-loop pole from direct feedthrough) are skipped.

| Argument | Meaning |
| --- | --- |
| `sys` | SISO plant (continuous or discrete; same A_cl formula). |
| `gains` | Gain samples (typically non-negative, increasing). |

Returns: `RootLocusResult` with per-gain pole vectors and open-loop poles.

Note

Compare with MATLAB®'s r = rlocus(sys, k).

- `analysis::rlocus(tf, gains);`: Computes the root locus of a SISO transfer function: its closed-loop poles at each gain of a grid.

```cpp
template<size_t Nnum, size_t Nden, typename T>
RootLocusResult<T> rlocus(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& gains);
```

Realizes the transfer function in companion form and takes the state-space path. Open-loop zeros are filled from the numerator roots. Returns an empty result (zeros still filled when possible) if companion realization fails (zero leading denominator coefficient).

Note

Compare with MATLAB®'s r = rlocus(sys, k).

## FrequencyPoint

Holds a model's response at one frequency, its magnitude and phase.

| Field | Type | Meaning |
| --- | --- | --- |
| `omega` | `T` | Frequency (rad/s). |
| `magnitude` | `T` | Magnitude (absolute). |
| `magnitude_db` | `T` | Magnitude (dB). |
| `phase_deg` | `T` | Phase (degrees). |

## BodeResult

Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth.

The margins read the phase unwrapped, so a phase that passes −180° more than once is handled.

| Field | Type | Meaning |
| --- | --- | --- |
| `points` | `std::vector<FrequencyPoint<T>>` | Frequency response data points. |

- `gain_margin();`: Returns the gain margin: how far the gain is below 0 dB where the phase crosses −180°.

```cpp
constexpr damp::optional<damp::pair<T, T>> gain_margin() const;
```

The gain margin is 1/|G(jω)| at the frequency where the phase crosses −180°. Positive values indicate stability. Uses the unwrapped phase trajectory (same as `gain_margin_unwrapped`) so multi-wrap Bode data is handled correctly. With several phase crossovers, the one with the smallest |GM_dB|.

Returns: {the gain margin [dB], the phase crossover [rad/s]}, or empty without a −180° crossing.

- `phase_margin();`: Returns the phase margin: how far the phase is above −180° where the gain crosses 0 dB.

```cpp
constexpr damp::optional<damp::pair<T, T>> phase_margin() const;
```

The phase margin is 180° + phase(G(jω)) at the frequency where |G(jω)| = 1 (0 dB). Positive values indicate stability. Uses the unwrapped phase trajectory (same as `phase_margin_unwrapped`) so multi-wrap Bode data is handled correctly; the result is mapped to (-180, 180]. With several gain crossovers, the one with the smallest |PM|.

Returns: {the phase margin [deg], the gain crossover [rad/s]}, or empty without a 0 dB crossing.

- `bandwidth();`: Returns the −3 dB bandwidth, the first frequency where the gain is 3 dB below its low-frequency value.

```cpp
constexpr damp::optional<T> bandwidth() const;
```

The first frequency at which the magnitude drops 3 dB below its value at the first (lowest-frequency) sample, taken as the DC gain; linear interpolation between the bracketing samples.

Returns: The bandwidth [rad/s], or empty where the gain never drops 3 dB.

## NyquistPoint

Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1.

| Field | Type | Meaning |
| --- | --- | --- |
| `omega` | `T` | Frequency (rad/s). |
| `value` | `damp::complex<T>` | The loop's value, L(jω), or L(e^(jωTs)) on a discrete model. |
| `real` | `T` | Real part. |
| `imag` | `T` | Imaginary part. |
| `distance_to_minus_one` | `T` | \|1 + L\|. |

## NyquistResult

Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1.

| Field | Type | Meaning |
| --- | --- | --- |
| `points` | `std::vector<NyquistPoint<T>>` | The curve, one point per frequency of the grid. |

- `min_distance_to_minus_one();`: Returns the curve's closest approach to −1, min |1 + L|, the inverse of the peak sensitivity.

```cpp
constexpr damp::optional<damp::pair<T, T>> min_distance_to_minus_one() const;
```

Returns: {min |1 + L|, its frequency [rad/s]}, or empty for a curve with no points.

## LoopResponseResult

Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid.

| Field | Type | Meaning |
| --- | --- | --- |
| `open_loop` | `BodeResult<T>` | L, the loop broken at the plant's input. |
| `sensitivity` | `BodeResult<T>` | S = 1/(1 + L): a disturbance at the output → y. |
| `complementary_sensitivity` | `BodeResult<T>` | T = L/(1 + L): the reference → y. |
| `nyquist` | `NyquistResult<T>` | L as a complex curve, with its distance to −1. |

- `phase_margin_unwrapped();`: Returns the phase margin of L, {[deg], [rad/s]}, as `BodeResult::phase_margin`.

```cpp
constexpr damp::optional<damp::pair<T, T>> phase_margin_unwrapped() const;
```

- `gain_margin_unwrapped();`: Returns the gain margin of L, {[dB], [rad/s]}, as `BodeResult::gain_margin`.

```cpp
constexpr damp::optional<damp::pair<T, T>> gain_margin_unwrapped() const;
```

- `closed_loop_bandwidth();`: Returns the closed loop's −3 dB bandwidth [rad/s], read off T.

```cpp
constexpr damp::optional<T> closed_loop_bandwidth() const;
```

## LoopSummary

Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity.

What a check of a loop reads: a SIL prints `FAIL:` where the phase margin is under 45° or the peak sensitivity over 6 dB, for example. Each optional is empty where the curve has no such crossing.

| Field | Type | Meaning |
| --- | --- | --- |
| `phase_margin` | `damp::optional<damp::pair<T, T>>` | {PM [deg], gain crossover omega [rad/s]}. |
| `gain_margin` | `damp::optional<damp::pair<T, T>>` | {GM [dB], phase crossover omega [rad/s]}. |
| `bandwidth` | `damp::optional<T>` | Closed-loop bandwidth from T=L/(1+L), rad/s. |
| `min_nyquist_distance` | `damp::optional<damp::pair<T, T>>` | {min\|1+L\|, omega [rad/s]}. |
| `peak_sensitivity_db` | `T` | The peak sensitivity, max 20·log₁₀\|S\| [dB]; the lowest T where S has no points. |

## NicholsPoint

Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency.

Axes match the classical Nichols chart: phase (deg) on the abscissa and open-loop magnitude (dB) on the ordinate. The critical point for unity negative feedback is $(-180^\circ,\,0\,\mathrm{dB})$.

| Field | Type | Meaning |
| --- | --- | --- |
| `omega` | `T` | Frequency (rad/s). |
| `phase_deg` | `T` | Open-loop phase (degrees). |
| `magnitude_db` | `T` | Open-loop magnitude (dB). |

## NicholsResult

Holds a loop's locus on the Nichols chart over a grid.

Note

Compare with MATLAB®'s nichols (its data).

| Field | Type | Meaning |
| --- | --- | --- |
| `points` | `std::vector<NicholsPoint<T>>` | The locus, one point per frequency of the grid. |

## SigmaPoint

Holds the singular values of G(jω) at one frequency.

| Field | Type | Meaning |
| --- | --- | --- |
| `omega` | `T` | Frequency (rad/s). |
| `sigma` | `damp::array<T, NS>` | Singular values σ₁ ≥ … ≥ σ_NS (≥ 0). |
| `sigma_db` | `damp::array<T, NS>` | 20·log₁₀(σᵢ); −300 dB when σᵢ = 0. |

## SigmaResult

Holds a model's singular values over a grid, and finds the peak of the largest.

Note

Compare with MATLAB®'s sigma / svplot data.

| Field | Type | Meaning |
| --- | --- | --- |
| `points` | `std::vector<SigmaPoint<NS, T>>` | One sample per frequency. |

- `peak_sigma_max();`: Returns the peak of the largest singular value over the grid, and its frequency.

```cpp
constexpr damp::optional<damp::pair<T, T>> peak_sigma_max() const;
```

Returns: {the peak, its frequency [rad/s]}, or empty for a result with no points.

## ImpedanceResult

Holds an impedance over a grid, complex and as magnitude and phase.

| Field | Type | Meaning |
| --- | --- | --- |
| `points` | `std::vector<Point>` | The impedance at each frequency of the grid. |

## MiddlebrookResult

Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances.

The minor loop gain is $T_m = Z_s / Z_L$. The source and the load are stable together where $T_m$ meets the Nyquist criterion, which for a stable $T_m$ asks for:

- a gain margin: $|T_m|$ well below 0 dB where its phase crosses −180°;

- a phase margin: its phase well above −180° where $|T_m|$ crosses 0 dB.

A sufficient condition, and a conservative one, is $|Z_s| < |Z_L|$ at every frequency.

| Field | Type | Meaning |
| --- | --- | --- |
| `minor_loop_gain` | `BodeResult<T>` | Bode data for T_m = Z_s / Z_L. |
| `source_impedance` | `ImpedanceResult<T>` | Z_s frequency response. |
| `load_impedance` | `ImpedanceResult<T>` | Z_L frequency response. |

- `is_stable_sufficient();`: Returns whether the source's impedance is below the load's at every frequency, which is enough for stability.

```cpp
constexpr bool is_stable_sufficient() const;
```

Returns true if |Z_s(jω)| < |Z_L(jω)| at every frequency point, i.e. the minor loop gain magnitude is strictly below 0 dB everywhere. This is a conservative criterion (sufficient but not necessary).

- `gain_margin();`: Returns the gain margin of the minor loop gain.

```cpp
constexpr damp::optional<damp::pair<T, T>> gain_margin() const;
```

Gain margin at the -180° phase crossing of T_m. Positive dB = stable.

Returns: {gain_margin_dB, frequency} or nullopt.

- `phase_margin();`: Returns the phase margin of the minor loop gain.

```cpp
constexpr damp::optional<damp::pair<T, T>> phase_margin() const;
```

Phase margin at the 0 dB crossing of T_m. Positive degrees = stable.

Returns: {`phase_margin_deg`, frequency} or nullopt.

- `worst_case_margin();`: Returns the smallest ratio of the load's impedance to the source's over the grid, and its frequency.

```cpp
constexpr damp::pair<T, T> worst_case_margin() const;
```

Returns the minimum |Z_L|/|Z_s| ratio, i.e. how close the system is to violating the sufficient condition. Values > 1 mean the sufficient condition holds at all frequencies.

Returns: {`min_ratio`, `frequency_of_worst_case`}.

## DiskMarginResult

Holds the disk margin of a SISO loop: the disk size α, and the gain and phase margins it guarantees together.

The loop stays stable for every multiplicative perturbation f of L inside the disk D(α, σ) = { (1 + (1−σ)δ/2) / (1 − (1+σ)δ/2) : |δ| < α }: gain variations in [`gain_low`, `gain_high`] and phase variations of ± `phase_margin_deg`, also applied together.

| Field | Type | Meaning |
| --- | --- | --- |
| `alpha` | `T` | Disk margin α (0: the nominal closed loop is unstable or ill-posed). |
| `skew` | `T` | Skew σ of the disk (0: balanced, 1: from S, −1: from T). |
| `gain_low` | `T` | Smallest gain factor tolerated (linear, ≥ 0). |
| `gain_high` | `T` | Largest gain factor tolerated (linear); the largest finite T when `gain_high_unbounded`. |
| `gain_high_unbounded` | `bool` | The gain can grow without bound (MATLAB®'s Inf). |
| `phase_margin_deg` | `T` | Phase variation tolerated, ± degrees. |
| `frequency` | `T` | [rad/s] Where \|S + (σ−1)/2\| peaks; the largest finite T when the peak is approached as ω → ∞. |
| `stable` | `bool` | Nominal closed loop (unity negative feedback) stable. |
| `success` | `bool` | The margin was computed: stable, and the peak of \|S + (σ−1)/2\| converged. |

## LoopDiskMarginResult

Holds the loop-at-a-time disk margins of a square MIMO loop, one SISO disk margin per channel.

channel[i] is the disk margin of loop i broken with the other loops closed, so it holds for a perturbation in that channel alone.

| Field | Type | Meaning |
| --- | --- | --- |
| `channel` | `damp::array<DiskMarginResult<T>, N>` | Disk margin of each channel, the others closed. |
| `stable` | `bool` | Nominal MIMO closed loop (unity negative feedback) stable. |
| `success` | `bool` | Every channel's margin was computed. |

## GangOfFourResult

Holds the gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states.

Output-side forms for a MIMO loop. Every member shares the closed loop's A, so `stable` holds for all four.

| Field | Type | Meaning |
| --- | --- | --- |
| `sensitivity` | `StateSpace<NX, NY, NY, T>` | S = (I + PC)⁻¹: r → e, and an output disturbance → y. |
| `complementary_sensitivity` | `StateSpace<NX, NY, NY, T>` | T = PC(I + PC)⁻¹: r → y, and measurement noise → −y. |
| `load_sensitivity` | `StateSpace<NX, NU, NY, T>` | PS = P(I + CP)⁻¹: a load disturbance at the plant input → y. |
| `noise_sensitivity` | `StateSpace<NX, NY, NU, T>` | CS = C(I + PC)⁻¹: measurement noise → −u. |
| `stable` | `bool` | Closed loop stable. |
| `success` | `bool` | Sample times match and the loop is well posed. |

## GangOfSevenResult

Holds the gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path and the reference responses.

With the controller split as u = C_r r − C_y y, the four are those of C_y. For a one-degree-of-freedom controller (C_r = C_y) the reference responses equal T, CS, and S.

| Field | Type | Meaning |
| --- | --- | --- |
| `sensitivity` | `StateSpace<NX, NY, NY, T>` | S = (I + PC_y)⁻¹: an output disturbance → y. |
| `complementary_sensitivity` | `StateSpace<NX, NY, NY, T>` | T = PC_y(I + PC_y)⁻¹: measurement noise → −y. |
| `load_sensitivity` | `StateSpace<NX, NU, NY, T>` | PS = P(I + C_y P)⁻¹: a load disturbance at the plant input → y. |
| `noise_sensitivity` | `StateSpace<NX, NY, NU, T>` | CS = C_y(I + PC_y)⁻¹: measurement noise → −u. |
| `reference_to_output` | `StateSpace<NX, NY, NY, T>` | r → y: (I + PC_y)⁻¹ P C_r. |
| `reference_to_control` | `StateSpace<NX, NY, NU, T>` | r → u: (I + C_y P)⁻¹ C_r. |
| `reference_to_error` | `StateSpace<NX, NY, NY, T>` | r → e = r − y: I minus `reference_to_output`. |
| `stable` | `bool` | Closed loop stable. |
| `success` | `bool` | Sample times match and the loop is well posed. |

## HinfNormResult

Holds the H∞ norm of a stable model, its peak gain over frequency, and the frequency of the peak.

The true norm lies in [gain, (1 + 2·tol)·gain], and σ̄(G) equals `gain` at `frequency`.

| Field | Type | Meaning |
| --- | --- | --- |
| `gain` | `T` | ‖G‖∞ to the relative tolerance (a lower bound attained at frequency). |
| `frequency` | `T` | [rad/s] Where σ̄(G) peaks; the largest finite T when the peak is σ̄(D), approached as ω → ∞ (MATLAB®'s Inf). |
| `success` | `bool` | false: A not stable, an eigenvalue or Cholesky solve failed, or the iteration cap was reached. |

## PoleInfo

Holds a pole with its natural frequency, damping ratio, and time constant.

| Field | Type | Meaning |
| --- | --- | --- |
| `location` | `damp::complex<T>` | The pole, in the s-plane [rad/s]. |
| `natural_freq` | `T` | ωn = \|pole\| (rad/s). |
| `damping_ratio` | `T` | ζ = -Re(pole)/\|pole\|. |
| `time_constant` | `T` | τ = -1/Re(pole) (seconds, for stable poles). |

## PoleZeroMap

Holds the poles and zeros of a system, for a pole-zero plot.

Vectors, because the number of zeros depends on the data.

Note

Compare with MATLAB®'s pzmap (its data).

| Field | Type | Meaning |
| --- | --- | --- |
| `poles` | `std::vector<damp::complex<T>>` | Pole locations. |
| `zeros` | `std::vector<damp::complex<T>>` | Zero locations. |

## RootLocusResult

Holds a root locus: the closed-loop poles at each gain of a grid.

For unity negative feedback with scalar gain $k$, the closed-loop state matrix of a SISO plant $(A,B,C,D)$ is

$$
A_{\mathrm{cl}}(k) = A - \frac{k}{1 + k D}\, B C
$$

(the usual $A - kBC$ when $D = 0$). Each sample stores the eigenvalues of $A_{\mathrm{cl}}(k)$, ordered for continuity along the gain grid by nearest-neighbor matching to the previous sample.

Note

Compare with MATLAB®'s rlocus / rlocusplot (minimal gain-grid form; no adaptive branch tracking beyond nearest-neighbor reordering).

| Field | Type | Meaning |
| --- | --- | --- |
| `gains` | `std::vector<T>` | Gain samples k. |
| `poles` | `std::vector<std::vector<damp::complex<T>>>` | poles[i] = closed-loop poles at gains[i]. |
| `open_loop_poles` | `std::vector<damp::complex<T>>` | Eigenvalues of A (k = 0). |
| `open_loop_zeros` | `std::vector<damp::complex<T>>` | Open-loop zeros: numerator roots (TF) or transmission zeros (SS). |

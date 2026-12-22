# Encoder / hall velocity estimation — motion, quantization and estimators

Teaching notes for [`encoder_velocity_estimator.hpp`](encoder_velocity_estimator.hpp) /
[`encoder_velocity_sketch.cpp`](encoder_velocity_sketch.cpp) / [`encoder_velocity_sil.cpp`](encoder_velocity_sil.cpp).
Design path: `design::encoder_tracker({.bandwidth = …}, kTs, design::InterpolatePosition{})` → `EncoderTracker tracker{kTracker.as<float>()}`, its scalar deduced from the design.
The SIL compares the deployed tracker with three other velocity estimators on whole encoder counts at an 8 kHz loop rate. The tracker takes and gives counts; the SIL reports turns and turns/s.

---

## Physical setup

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`\Delta t`$ | `kTs` | $`1/8000`$ s | Sample period (8 kHz current-loop rate), a reading every tick |
| $`N_c`$ | `kCountsPerTurn` | $`16384`$ | A 14-bit absolute encoder's counts per turn |
| $`\omega_n`$ | `kBandwidth` | $`1000`$ rad/s | Its tracker's bandwidth |
| $`N_c`$ | `kHallCountsPerTurn` | $`42`$ | Hall sensors: 6 states an electrical turn, 7 pole pairs |
| $`\omega_n`$ | `kHallBandwidth` | $`100`$ rad/s | Their tracker's bandwidth |
| $`A`$ | `amplitude` | scenario | Motion amplitude [turns] |
| $`f`$ | `freq` | scenario | Motion frequency [Hz] |
| $`\omega`$ | `w` | $`2\pi f`$ | Angular frequency [rad/s] of the sinusoid |

True continuous motion (scalar axis in turns):

```math
\begin{aligned}
\theta(t)
&=
A\,\sin(\omega t)
\\
\dot\theta(t)
&=
A\,\omega\,\cos(\omega t)
\\
\ddot\theta(t)
&=
-A\,\omega^2\,\sin(\omega t)
\end{aligned}
```

Encoder (whole counts):

```math
n(t)
=
\operatorname{round}\bigl(N_c\,\theta(t)\bigr)
```

Peak counts per sample scale as $`A\omega\Delta t\,N_c`$.
Near reversals, motion is a fraction of a count per sample — raw differencing is mostly quantization noise.

---

## Scenarios (as coded)

| Scenario | $`N_c`$ | Tracker $`\omega_n`$ [rad/s] | $`A`$ [turns] | $`f`$ [Hz] | LPF $`\tau`$ [s] |
| -------- | ------- | ------------------------------- | ------------- | ---------- | ---------------- |
| 14-bit absolute | 16384 | 1000 | 0.25 | 1.0 | $`3\times 10^{-3}`$ |
| 6-state hall × 7 pole pairs | 42 | 100 | 1.0 | 0.5 | $`8\times 10^{-3}`$ |

Metrics: rms velocity error after the first eighth of the run, and the same restricted to near-reversal samples $`|\dot\theta| < 0.15\,A\omega`$.

---

## Estimators

All four run in float on the same counts.

### 1. Raw finite difference

```math
v_{\mathrm{fd}}[k]
=
\frac{n[k] - n[k-1]}{\Delta t}
```

Zero lag; high quantization noise at low speed.

### 2. The finite difference low-passed

The library's first-order low-pass, `design::lowpass<1>({.cutoff = f_c}, Ts)`, at $`f_c = 1/(2\pi\tau)`$, on $`v_{\mathrm{fd}}`$.

### 3. `EncoderTracker`, the one the sketch deploys

The encoder PLL: a second-order tracking loop on the count, critically damped at $`\omega_n`$. Each tick predicts, then takes the reading:

```math
\begin{aligned}
\hat\theta &\leftarrow \hat\theta + \hat\omega\,\Delta t
\\
e &= n - \hat\theta
\\
\hat\theta &\leftarrow \hat\theta + k_p\,e\,\Delta t,
\qquad
\hat\omega \leftarrow \hat\omega + k_i\,e\,\Delta t
\end{aligned}
,\qquad
k_p = \frac{1 - e^{-2\omega_n \Delta t}}{\Delta t} \approx 2\,\omega_n,\quad k_i = \left(\frac{1 - e^{-\omega_n \Delta t}}{\Delta t}\right)^2 \approx \omega_n^2
```

`design::encoder_tracker` computes $`k_p, k_i`$, which place the loop's double pole at $`-\omega_n`$ with a reading every $`\Delta t`$ (here $`\omega_n\Delta t`$ is 0.125 and 0.0125). With `InterpolatePosition`, `position()` is $`\hat\theta`$, which moves within a count; without it, the last count extrapolated by $`\hat\omega`$. The loop is type 2, so the speed estimate follows the shaft's through

```math
\frac{\hat\omega(s)}{\dot\theta(s)} = H(s) = \frac{\omega_n^2}{(s + \omega_n)^2}
```

a delay of about $`2/\omega_n`$ and no error at a constant speed.

### 4. Levant robust exact differentiator

`design::exact_differentiator({.second_derivative = L}, Ts)`, run by `ExactDifferentiator`. Bound $`L = 2\,A\,\omega^2 N_c`$ in counts/s², twice the motion's peak acceleration.

---

## What the SIL checks

The design promises the speed through $`H(s)`$: on a sinusoid at $`\omega`$ the lag alone leaves an error of $`|1 - H(j\omega)|`$ of the speed,

```math
e_{\mathrm{rms}} = \bigl|1 - H(j\omega)\bigr|\,\frac{A\,\omega}{\sqrt2}
\approx \frac{2\omega}{\omega_n}\,\frac{A\,\omega}{\sqrt2}
```

0.0140 turns/s on the absolute encoder and 0.139 on the hall sensors. The counts' quantization adds the rest: nothing on 0.02° counts, a third more on 8.6° ones. So the SIL fails, per scenario, when:

| Check | Band | Why |
| ----- | ---- | --- |
| The tracker's rms speed error | 1.25 × the lag (absolute), 2 × (hall) | The design's lag, and the quantization's share |
| The tracker against the raw and the low-passed difference | below both | What a tracker is for |
| The tracker against Levant's differentiator | within 25% of each other | Neck and neck; which one leads flips with the regime |

```text
--- 14-bit absolute, tracker at 1000 rad/s ---
  estimator                  rms err [turns/s]      near-reversal
  raw finite difference                0.1919             0.1976
  low-passed difference                0.0218             0.0302
  EncoderTracker                       0.0140             0.0191
  Levant differentiator                0.0124             0.0161
  The tracker's lag alone (its design's ω_n²/(s + ω_n)² at 1.00 Hz): 0.0140 turns/s rms
--- 6-state hall, 7 pole pairs (42 counts/turn), tracker at 100 rad/s ---
  raw finite difference               19.3911             0.2725
  low-passed difference                0.7965             0.4302
  EncoderTracker                       0.1939             0.3215
  Levant differentiator                0.2282             0.2684
  The tracker's lag alone (its design's ω_n²/(s + ω_n)² at 0.50 Hz): 0.1395 turns/s rms
```

Levant's differentiator gets there model-free, with no bandwidth to tune, just an acceleration bound, and it is the matched rate estimator for the super-twisting controller; the tracker's lag is known from its one number, $`\omega_n`$, which a cascade sets from the speed loop's bandwidth.

---

## Outputs

| Plot | Scenario |
| ---- | -------- |
| `plots/estimation/encoder_velocity_absolute.html` | 14-bit absolute |
| `plots/estimation/encoder_velocity_absolute_reversal.html` | The same, the 40 ms about a reversal |
| `plots/estimation/encoder_velocity_hall.html` | 42 counts a turn, hall |
| `plots/estimation/encoder_velocity_hall_reversal.html` | The same, the 300 ms about a reversal |

---

## Files

| File | Role |
| ---- | ---- |
| [`encoder_velocity_derivation.md`](encoder_velocity_derivation.md) | This derivation |
| [`encoder_velocity_estimator.hpp`](encoder_velocity_estimator.hpp) | Nameplate, the two tracker designs |
| [`encoder_velocity_sketch.cpp`](encoder_velocity_sketch.cpp) | Flashable sketch: counts in, the shaft's angle and speed out |
| [`encoder_velocity_sil.cpp`](encoder_velocity_sil.cpp) | The tracker against the three others, checked and plotted |
| `inc/damp/encoder/tracker.hpp` | `design::encoder_tracker`, `EncoderTracker` |
| `inc/damp/filters/differentiator.hpp` | `design::exact_differentiator`, `ExactDifferentiator` |

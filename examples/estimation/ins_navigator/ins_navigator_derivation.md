# 15-state INS navigator — design / deploy model

Teaching notes for [`ins_navigator_estimator.hpp`](ins_navigator_estimator.hpp) /
[`ins_navigator_sketch.cpp`](ins_navigator_sketch.cpp) / [`ins_navigator_sil.cpp`](ins_navigator_sil.cpp).
Design path: `design::ins_eskf` → `InsNavigator nav{kIns.as<float>(), kFrame}`, its scalar deduced from the design.

Canonical references: Solà (ESKF, 2017); Groves, *Principles of GNSS, Inertial, and Multisensor Integrated Navigation* (2nd ed.).

---

## Physical setup / nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`\Delta t`$ | `kTs` | $`0.01`$ s | IMU period (100 Hz) |
| Frame | `kFrame` | ENU | East–North–Up local level |
| $`\sigma_g`$ | `kGyroDensity` | $`0.003`$ rad/s/√Hz | Gyro noise density, one-sided as a datasheet gives it: an intensity $`q_g = \sigma_g^2/2`$ |
| $`\sigma_a`$ | `kAccelDensity` | $`0.03`$ m/s²/√Hz | Accel noise density, one-sided: an intensity $`q_a = \sigma_a^2/2`$ |
| $`\sigma_{bg}`$ | `kGyroBiasWalk` | $`10^{-4}`$ rad/s^{3/2} | Gyro bias random-walk coefficient: the bias drifts $`\sigma_{bg}\sqrt{t}`$ in $`t`$ seconds |
| $`\sigma_{ba}`$ | `kAccelBiasWalk` | $`10^{-3}`$ m/s^{5/2} (≡ m/s³/√Hz) | Accel bias random-walk coefficient |
| $`\sigma_p`$ | `kPositionStd` | $`1.0`$ m | A GPS fix, 1σ per axis |
| $`\sigma_\psi`$ | `kHeadingStd` | $`0.02`$ rad | A dual-antenna heading along body x, 1σ (about 1°) |

Design call:

```text
design::ins_eskf({.gyro_density = kGyroDensity, .accel_density = kAccelDensity, .gyro_bias_walk = kGyroBiasWalk,
                  .accel_bias_walk = kAccelBiasWalk, .position_std = kPositionStd})
```

Default $`P_0`$ 1σ (library defaults, not overridden): attitude $`0.1`$ rad, velocity $`1`$ m/s, position $`10`$ m, $`b_g`$ $`0.01`$ rad/s, $`b_a`$ $`0.1`$ m/s².

---

## Nominal navigation state

`InsState` integrated by strapdown mechanization (`mechanize_step` inside `predict`):

```math
x =
\{
q,\;
v,\;
p,\;
b_g,\;
b_a
\}
```

| Quantity | Units | Meaning |
| -------- | ----- | ------- |
| $`q`$ | — | Body → nav quaternion |
| $`v`$ | m/s | Velocity in nav (ENU) |
| $`p`$ | m | Position in nav |
| $`b_g`$ | rad/s | Gyro bias (body) |
| $`b_a`$ | m/s² | Accel bias (body) |

Bias-corrected IMU and one-step mechanization (flat Earth, no Earth rate / transport rate):

```math
\begin{aligned}
\omega &= \omega_m - b_g
\\
a_b &= a_m - b_a
\\
a_n &= R(q)\,a_b + g_n
\\
v^+ &= v + a_n\,\Delta t
\\
p^+ &= p + v\,\Delta t + \tfrac12 a_n (\Delta t)^2
\\
q^+ &= q \otimes \Delta q(\omega\,\Delta t)
\end{aligned}
```

ENU gravity: $`g_n = (0,0,-g)`$ with $`g = 9.80665`$ (`kStandardGravity`).
At rest, body specific force $`a_b = -R(q)^\top g_n`$ (`specific_force_at_rest`): the sketch's mock IMU, level, reads $`(0, 0, +g)`$.

---

## Error state (15)

```math
\delta x =
\begin{bmatrix}
\delta\theta \\
\delta v \\
\delta p \\
\delta b_g \\
\delta b_a
\end{bmatrix}
\in \mathbb{R}^{15}
```

Index blocks (`ins_err`): $`\delta\theta`$ 0–2, $`\delta v`$ 3–5, $`\delta p`$ 6–8, $`\delta b_g`$ 9–11, $`\delta b_a`$ 12–14.

Right-multiplicative attitude error: $`q_{\mathrm{true}} = q \otimes \exp(\delta\theta)`$.

Continuous error model (Solà local ESKF; $`\omega = \omega_m - b_g`$, $`a_b = a_m - b_a`$, $`R = R(q)`$ body→nav):

```math
\begin{aligned}
\dot{\delta\theta}
&=
-[\omega]_\times\,\delta\theta
- \delta b_g
\\
\dot{\delta v}
&=
-R[a_b]_\times\,\delta\theta
- R\,\delta b_a
\\
\dot{\delta p}
&=
\delta v
\\
\dot{\delta b}_g
&=
0
\\
\dot{\delta b}_a
&=
0
\end{aligned}
```

Discretization: $`F_d = I + F_c\,\Delta t`$ (`detail::ins_error_jacobian`). Leading blocks:

```math
\begin{aligned}
\delta\theta^+
&\approx
\bigl(I - [\omega]_\times\Delta t\bigr)\delta\theta
- \Delta t\,\delta b_g
\\
\delta v^+
&\approx
\delta v
- R[a_b]_\times\Delta t\,\delta\theta
- R\,\Delta t\,\delta b_a
\\
\delta p^+
&\approx
\delta p
+ \Delta t\,\delta v
\end{aligned}
```

Process noise input matrix $`G = I`$: the design's density $`Q_c`$ is on $`\delta\dot x`$ directly.

---

## Process noise: the density $`Q_c`$, integrated over each step

`design::ins_eskf` holds the IMU's densities on $`\delta\dot x`$, none on position:

```math
Q_c = \operatorname{diag}\bigl(q_g I_3,\; q_a I_3,\; 0,\; \sigma_{bg}^2 I_3,\; \sigma_{ba}^2 I_3\bigr)
,\qquad
q_g = \frac{\sigma_g^2}{2},\quad q_a = \frac{\sigma_a^2}{2}
```

$`\sigma_g`$ and $`\sigma_a`$ are one-sided amplitude densities, the numbers a datasheet gives and `damp::reading_variance` takes: over a noise bandwidth $`B`$ each gives a variance $`\sigma^2 B`$, so the intensity of its white noise, the variance its integral gains per second, is $`\sigma^2/2`$. The bias walks are random-walk coefficients, so their intensities are the squares.

Each `predict(imu, dt)` integrates it over that step's $`\Delta t`$ through the step's $`F`$, by the trapezoidal rule:

```math
P^+ = F\,\bigl(P + \tfrac{\Delta t}{2} Q_c\bigr)\,F^\top + \tfrac{\Delta t}{2} Q_c
```

Level and at rest, from $`P = 0`$, that adds per axis:

```math
\begin{aligned}
Q_{\theta\theta}
&=
q_g\,\Delta t + \sigma_{bg}^2\frac{\Delta t^3}{2}
\\
Q_{\theta,b_g}
&=
-\sigma_{bg}^2\frac{\Delta t^2}{2}
\\
Q_{b_g b_g}
&=
\sigma_{bg}^2\,\Delta t
\\
Q_{vv}
&=
q_a\,\Delta t + \sigma_{ba}^2\frac{\Delta t^3}{2}
\\
Q_{v,b_a}
&=
-\sigma_{ba}^2\frac{\Delta t^2}{2}
\\
Q_{b_a b_a}
&=
\sigma_{ba}^2\,\Delta t
\\
Q_{pp}
&=
q_a\frac{\Delta t^3}{2}
\\
Q_{pv}
&=
q_a\frac{\Delta t^2}{2}
\end{aligned}
```

Accuracy note. The cross terms are exact ($`Q_{\theta,b_g}`$, $`Q_{v,b_a}`$, $`Q_{pv}`$); the $`\Delta t^3`$ terms are $`/2`$ where the exact integral gives $`/3`$. Off level, the transition carries the noise through $`R(q)`$ and $`R[a_b]_\times`$ as the IMU stands then (the $`\delta v`$–$`\delta b_a`$ term is $`-R(q)\,\sigma_{ba}^2\Delta t^2/2`$), to second order in $`\Delta t`$. The noise follows the time that passed: a late or missed IMU sample adds the noise of the longer step.

---

## Measurement models (sparse aids)

Default position $`R`$ from design (isotropic):

```math
R_p = \sigma_p^2\, I_3
= I_3
\quad(\sigma_p = 1\,\mathrm{m})
```

Position (`update_position`): $`z = p_m - p`$, selector $`H`$ = $`I_3`$ on $`\delta p`$.

Heading (`update_heading`): dual-antenna / yaw aid. The direction of the antennas' baseline, body x by default, mapped to nav; ENU heading

```math
\psi = \operatorname{atan2}(E, N)
```

from north toward east, so $`\psi = \pi/2`$ faces east. Its variance $`R_\psi = \sigma_\psi^2 = (0.02)^2`$; another baseline is `update_heading`'s third argument, a body axis.

Control period (sketch): `predict(imu, kTs)` every tick; when a GPS fix arrived, `update_position`; when a heading arrived, `update_heading`. In the sketch both arrive every 50 ticks (2 Hz).

---

## Design → deploy

1. Bake $`Q_c,R,P_0`$ at compile time with `design::ins_eskf({...})`.
2. `static constinit InsNavigator nav{kIns.as<float>(), kFrame};`: the deduction guide reads the scalar from the design.
3. ISR / RTOS: `nav.predict` + sparse absolute aids; read `nav.state().p/v/q/b_g/b_a`.

No plant ODE is closed on target — the “plant” is the vehicle + IMU; the navigator is open-loop mechanization corrected by absolute measurements.

---

## SIL: a vehicle with a biased IMU, fixed at 2 Hz

[`ins_navigator_sil.cpp`](ins_navigator_sil.cpp) runs the sketch's navigator, `InsNavigator` in float, on the same calls at $`\Delta t`$ for 60 s. The vehicle starts at rest at the origin facing east, where the navigator starts:

```math
a_n(t) =
\begin{cases}
(1.2,\; 0,\; 0) & t < 3~\mathrm{s} \\
(0,\; 0,\; 0) & \text{otherwise}
\end{cases}
,\qquad
\omega_b(t) =
\begin{cases}
(0,\; 0,\; 0.35) & 4 \le t < 7~\mathrm{s} \\
(0,\; 0,\; 0) & \text{otherwise}
\end{cases}
```

($`a_n`$ in m/s² east, then 3.6 m/s; $`\omega_b`$ a 1.05 rad left turn about up.) The truth moves exactly over each period (a constant acceleration, a constant rate), in the SIL's own lines, not through `mechanize_step`. Its IMU reads the motion with each sensor's bias and white noise at the design's densities:

```math
\omega_m = \omega_b + b_g + n_g
,\qquad
a_m = R(q)^\top \bigl(a_n - g_n\bigr) + b_a + n_a
```

with $`b_g = (0.003, -0.002, 0.005)`$ rad/s and $`b_a = (0.05, 0, 0)`$ m/s², within the design's priors, and $`n_g`$, $`n_a`$ of $`\sigma_g/\sqrt{2\Delta t}`$ and $`\sigma_a/\sqrt{2\Delta t}`$ per sample, each density over the band a sample holds, $`1/(2\Delta t)`$. Every 50 samples (2 Hz) a GPS fix reads the true position with noise of $`\sigma_p`$ per axis, and the dual antenna the true heading with noise of $`\sigma_\psi`$ (`sim::RandomSource` with a fixed seed, so the run repeats on every toolchain).

Beside the navigator the same IMU is mechanized open loop, with no fixes (`mechanize_step`): the biases integrate into position, $`\tfrac12 |b_a|\,t^2 = 90`$ m in the minute from the accelerometer's alone, and far more from the tilt the gyro's bias builds, $`g\,|b_g|\,t^3/6`$.

### What the SIL checks

Over the last 30 s, with the navigator settled:

| Check | Band | Why |
| ----- | ---- | --- |
| Position error, rms | below the GPS fixes' own rms ($`\approx\sqrt3\,\sigma_p`$) | Between fixes the IMU carries the position, so the navigator averages many fixes: fusion beats the fix |
| Position error, largest | 5 m | About 3 fixes' rms: no divergence between fixes |
| Heading error, largest | 0.06 rad | 3σ of one heading fix; the gyro carries the heading between them |
| Gyro bias error at the end | 0.003 rad/s | About 3σ of the navigator's own covariance, half the bias: the heading fixes show the bias about up, the position through the tilt the two others |
| The IMU alone's drift | at least half of $`\tfrac12 \lvert b_a\rvert\,t^2`$ | The scenario's biases have to test the navigator |

The accelerometer's bias is not checked: with position fixes alone, a horizontal accelerometer bias looks like a tilt, $`g\,\delta\theta`$, and the two separate only as the vehicle turns, slowly. The navigator estimates their sum, which is what the position needs.

```text
Over the last 30 s: position error 0.76 m rms, 1.69 m at most (the GPS fixes': 1.64 m rms); heading error 0.0129 rad at most
Gyro bias: true (0.0030, -0.0020, 0.0050), estimated (0.0030, -0.0023, 0.0049) rad/s, error 0.0003 (the navigator's 1σ: 0.0009)
The IMU alone, mechanized open loop: 1036 m from the truth at most
```

Host plot: `plots/estimation/ins_navigator_3d.html` (Play): the truth (green), the IMU alone (orange, off the scene), the navigator (cyan), the vehicle's body axes.

---

## Files

| File | Role |
| ---- | ---- |
| [`ins_navigator_derivation.md`](ins_navigator_derivation.md) | This derivation |
| [`ins_navigator_estimator.hpp`](ins_navigator_estimator.hpp) | Nameplate, the aids' noise, the design |
| [`ins_navigator_sketch.cpp`](ins_navigator_sketch.cpp) | Flashable sketch: the IMU every tick, GPS and heading fixes when they arrive |
| [`ins_navigator_sil.cpp`](ins_navigator_sil.cpp) | A vehicle with a biased IMU under the sketch's navigator, checked and animated |
| `inc/damp/estimation/ins_eskf.hpp` | Design + `InsNavigator` |
| `inc/damp/estimation/ins_mechanization.hpp` | Strapdown step, frames, `InsState` |

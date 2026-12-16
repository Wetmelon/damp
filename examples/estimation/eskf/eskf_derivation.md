# MARG attitude ESKF — design / deploy model

Teaching notes for [`eskf_estimator.hpp`](eskf_estimator.hpp) /
[`eskf_sketch.cpp`](eskf_sketch.cpp) / [`eskf_sil.cpp`](eskf_sil.cpp).
Design path: `design::eskf_marg` → `ESKFOrientationFilter filt{kDesign.as<float>()}`, its size (6 readings) deduced from the design.

Canonical reference: Solà et al., *Quaternion kinematics for the error-state Kalman filter* (2017).

---

## Physical setup

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`\Delta t`$ | `kTs` | $`0.01`$ s | IMU period (100 Hz) |
| $`\sigma_g`$ | `kGyroDensity` | $`0.003`$ rad/s/√Hz | Gyro noise density, one-sided as a datasheet gives it: an intensity $`q_g = \sigma_g^2/2`$, an angle random walk of $`\sigma_g/\sqrt2`$ |
| $`\sigma_{bg}`$ | `kGyroBiasWalk` | $`10^{-4}`$ rad/s/√s | Gyro bias random-walk coefficient: the bias drifts $`\sigma_{bg}\sqrt{t}`$ in $`t`$ seconds |
| $`\sigma_a`$ | `kAccelStd` | $`0.3`$ m/s² | Accelerometer noise of one reading, 1σ (a $`0.03`$ m/s²/√Hz density over a 100 Hz noise bandwidth) |
| $`\sigma_m`$ | `kMagStd` | $`3`$ µT | Magnetometer noise of one reading, 1σ |
| $`\sigma_{\theta,0}`$ | `kInitialAttitudeStd` | $`0.5`$ rad | The attitude at power-up, unknown to about 30° |
| $`\sigma_{b,0}`$ | `kInitialGyroBiasStd` | $`0.05`$ rad/s | The gyro's turn-on bias, up to about 3°/s |
| $`m_n`$ | `kField` | $`(0, 20, -45)`$ µT | The local magnetic field in ENU: 20 µT north, 45 µT down |
| $`g`$ | `gravity_nav(ENU)` | $`9.80665`$ m/s² | Gravity magnitude (ENU) |

Call site:

```text
design::eskf_marg({.gyro_density = kGyroDensity, .gyro_bias_walk = kGyroBiasWalk, .accel_std = kAccelStd, .mag_std = kMagStd,
                   .initial_attitude_std = kInitialAttitudeStd, .initial_gyro_bias_std = kInitialGyroBiasStd})
```

The design takes no sample period: the gyro's densities are integrated over each step's own $`\Delta t`$ (`filt.step(…, dt, …)`).

Nav / body convention. Quaternion $`q`$ is body → world (ENU). The sketch passes gravity and the local field to the MARG `step`:

```math
g_n = \begin{bmatrix} 0 \\ 0 \\ -g \end{bmatrix}
\quad\text{(ENU)},
\qquad
m_n = \begin{bmatrix} 0 \\ 20 \\ -45 \end{bmatrix}\ \mu\mathrm{T}
```

The field is the site's (a model such as the WMM gives it), in the units the magnetometer reads; `step`'s default, $`m_n = (0, 1, 0)`$, is a field normalized and level, with no dip. Mock sensors in the sketch, at rest at $`q = I`$: specific force $`a = (0,0,+g)`$, gyro zero, mag $`m_b = m_n`$.

---

## Nominal state

```math
x = \{ q,\; b_g \}
```

| Quantity | Meaning |
| -------- | ------- |
| $`q`$ | Body → world unit quaternion |
| $`b_g`$ | Gyro bias [rad/s], body |

Predict (bias-corrected body rate, right-multiplicative integrate):

```math
\begin{aligned}
\omega &= \omega_m - b_g
\\
q &\leftarrow q \otimes \Delta q(\omega\,\Delta t)
\end{aligned}
```

with first-order $`\Delta q`$ as in `Quaternion::integrate_body_rates`.

---

## Error state (6)

```math
\delta x =
\begin{bmatrix}
\delta\theta \\
\delta b_g
\end{bmatrix}
\in \mathbb{R}^{6}
```

Right-multiplicative attitude error: $`q_{\mathrm{true}} = q \otimes \exp(\delta\theta)`$.

Continuous error dynamics (aligned with the attitude block of the INS ESKF):

```math
\begin{aligned}
\dot{\delta\theta}
&=
-[\omega]_\times\,\delta\theta
- \delta b_g
\\
\dot{\delta b}_g
&=
0
\end{aligned}
```

Discrete first-order map used in the filter:

```math
\delta\theta^+
\approx
\bigl(I - [\omega]_\times\Delta t\bigr)\delta\theta
- \Delta t\,\delta b_g
```

After the Kalman update, inject and reset:

```math
q \leftarrow q \otimes \exp(\delta\theta),
\qquad
b_g \leftarrow b_g + \delta b_g,
\qquad
\delta x \leftarrow 0
```

---

## Process noise: the density $`Q_c`$, integrated over each step

The design holds the gyro's densities on $`\delta\dot x`$ (`design::detail::attitude_bias_density` in `eskf.hpp`):

```math
Q_c = \operatorname{diag}\bigl(q_g I_3,\; \sigma_{bg}^2 I_3\bigr)
,\qquad
q_g = \frac{\sigma_g^2}{2}
```

The two numbers are not the same kind. $`\sigma_g`$ is a one-sided amplitude density, the number a datasheet gives and `damp::reading_variance` takes: over a noise bandwidth $`B`$ it gives a variance $`\sigma_g^2 B`$, so the intensity of the white noise, the variance its integral gains per second, is $`\sigma_g^2/2`$. $`\sigma_{bg}`$ is a random walk's coefficient, so its intensity is $`\sigma_{bg}^2`$.

Each predict integrates it over its own $`\Delta t`$ through the step's transition $`F`$, by the trapezoidal rule (as the EKF and UKF do with theirs):

```math
P^+ = F\,\bigl(P + \tfrac{\Delta t}{2} Q_c\bigr)\,F^\top + \tfrac{\Delta t}{2} Q_c
```

From $`P = 0`$ that adds, per axis,

```math
\begin{aligned}
Q_{\theta\theta}
&=
q_g\,\Delta t
+ \sigma_{bg}^2\,\frac{\Delta t^3}{2}
\\
Q_{\theta b}
&=
-\sigma_{bg}^2\,\frac{\Delta t^2}{2}
\\
Q_{bb}
&=
\sigma_{bg}^2\,\Delta t
\end{aligned}
```

against the exact integral's $`\sigma_{bg}^2\,\Delta t^3/3`$ on $`Q_{\theta\theta}`$, and the skew-$`\omega`$ coupling of $`F`$ to second order. The noise follows the time that passed: an IMU sample that arrives late, or one missed, adds the noise of the longer step.

---

## Measurement model

Specific force (tilt / pitch–roll), body frame:

```math
a_{\mathrm{pred}}
=
-R(q)^\top g_n
```

(matches `specific_force_at_rest`.)

Residual $`z_a = a_m - a_{\mathrm{pred}}`$; right-multiplicative Jacobian

```math
H_a = [a_{\mathrm{pred}}]_\times
```

(columns on $`\delta\theta`$; zeros on $`\delta b_g`$).

Magnetometer (yaw / heading), body field:

```math
m_{\mathrm{pred}}
=
R(q)^\top m_n
\qquad
H_m = [m_{\mathrm{pred}}]_\times
```

MARG stacks $`y = [a; m]`$ (6×1). Mag update is independent of the accel magnitude gate (default $`\gamma = 0`$: always update tilt).

Measurement noise: the variance of one reading, with no $`\Delta t`$ scaling. A reading's noise is set by the sensor's own filter, not by how often the firmware samples it: log the sensor at rest and take its standard deviation, or from a datasheet $`\sigma = \mathrm{ASD}\sqrt{B}`$ with $`B`$ the configured noise bandwidth.

```math
R_a = \sigma_a^2\, I_3
,\qquad
R_m = \sigma_m^2\, I_3
,\qquad
R = \operatorname{diag}(R_a, R_m)
```

Initial covariance (diagonal, from the nameplate's initial 1σ):

```math
P_0(\delta\theta_i,\delta\theta_i) = (0.5)^2
,\qquad
P_0(\delta b_{g,i},\delta b_{g,i}) = (0.05)^2
```

---

## Design → deploy

1. `design::eskf_marg({…})` with the nameplate above → `ESKFResult<6, 6>` with $`Q_c,R,P_0`$ and its `status`, at compile time.
2. `static constinit ESKFOrientationFilter filt{kDesign.as<float>()};`: the deduction guide reads the size from the design (6 readings: accelerometer and magnetometer).
3. Loop: `filt.step(accel, gyro, mag, dt, g_n, m_n)` → `filt.orientation()` (body → ENU), `filt.gyro_bias()`.

Observability: accel observes pitch/roll via gravity; mag observes yaw through the field's horizontal component. Without mag, use `design::eskf_imu`, and the same filter deduces 3 readings.

---

## SIL: a rotating body, a gyro bias, a wrong start

[`eskf_sil.cpp`](eskf_sil.cpp) ticks the sketch's filter, `ESKFOrientationFilter` in float, at $`\Delta t`$ on a body that turns about each of its axes in turn and then rests. The IMU is at the centre of rotation, so the accelerometer reads gravity alone.

True body rate $`\omega(t)`$ [rad/s] (`body_rate`):

```math
\omega(t) =
\begin{cases}
(0,\; 0,\; 0.6) & t < 3~\mathrm{s} \quad\text{(yaw about body }z\text{)} \\
(0,\; 0.5,\; 0) & 3 \le t < 6~\mathrm{s} \quad\text{(pitch about body }y\text{)} \\
(0.4,\; 0,\; 0) & 6 \le t < 9~\mathrm{s} \quad\text{(roll about body }x\text{)} \\
(0,\; 0,\; 0) & 9 \le t \le 30~\mathrm{s}
\end{cases}
```

The truth turns exactly over each period, $`q \leftarrow q \otimes \exp(\omega\,\Delta t)`$. It starts at yaw 0.5, pitch −0.2, roll 0.3 rad (ZYX), 0.64 rad from the identity where the filter starts. The sensors read, in the body frame:

```math
\omega_m = \omega + b_g + n_g,
\qquad
a_m = -R(q)^\top g_n + n_a,
\qquad
m_m = R(q)^\top m_n + n_m
```

with a constant turn-on bias $`b_g = (0.02, -0.03, 0.05)`$ rad/s, within the design's 1σ, and white noise at the design's numbers: $`n_g`$ of $`\sigma_g/\sqrt{2\Delta t} = 0.021`$ rad/s per sample (the density over the 50 Hz a sample at 100 Hz holds), $`n_a`$ of $`\sigma_a`$, $`n_m`$ of $`\sigma_m`$ (`sim::RandomSource` with a fixed seed, so the run repeats on every toolchain).

The gyro integrated alone, from the true start, shows why the filter exists: the bias turns it away from the truth by up to $`|b_g|\,t`$, 1.8 rad in 30 s, less what the turns cancel.

### What the SIL checks

What the design promises, per reading and at steady state:

- One reading's angle: the accelerometer gives the tilt to $`\sigma_a/g \approx 0.031`$ rad, the field's 20 µT north gives the yaw to $`\sigma_m/20 = 0.15`$ rad.
- The prior's 1σ (0.5 rad) is far above both, so the first readings take out most of the 0.64 rad start, within 0.2 s.
- At steady state an angle that walks by $`q_g\Delta t`$ a step, under readings of it with variance $`\sigma_r^2`$, settles at a variance $`P \approx \sqrt{q_g}\,\sigma_r\sqrt{\Delta t}`$, with a time constant $`\sigma_r\sqrt{\Delta t}/\sqrt{q_g}`$: a 1σ of about 0.0026 rad and 1.5 s on each tilt axis, 0.006 rad and 7 s on yaw, 0.007 rad for the three together. The filter's own covariance, which carries the bias's share too, reads 0.008 rad.

Until the filter has learned the bias, the yaw carries it, and the magnetometer corrects that over seconds. So the SIL fails when:

| Check | Band | Why |
| ----- | ---- | --- |
| The attitude error from 1 s on, through the turns | 0.15 rad | The start taken out; the yaw holds the unlearned bias for a few seconds |
| The attitude error over the last 10 s, at rest | 0.04 rad | About 5σ of the filter's 0.008 rad, the largest of 1000 ticks |
| The gyro bias estimate at the end | 0.005 rad/s | About 5σ of the filter's 0.0010 rad/s, a tenth of the bias |
| The gyro alone's drift | at least half of $`\lvert b_g\rvert\,t`$ | The scenario's bias has to test the filter |

```text
Attitude error: 0.638 rad at the start, 0.0341 at most from 1 s on, 0.0116 at most over the last 10 s at rest (the filter's 1σ: 0.0081)
Gyro bias: true (0.0200, -0.0300, 0.0500), estimated (0.0205, -0.0305, 0.0505) rad/s, error 0.0008 (filter's 1σ 0.0010)
The gyro integrated alone drifts 1.540 rad in 30 s (|b_g|·t = 1.849 rad)
```

Host plot: `plots/estimation/eskf_3d.html` (Play): world axes, the true body (solid), the filter from its wrong start (dashed), the gyro alone (dotted).

---

## Files

| File | Role |
| ---- | ---- |
| [`eskf_derivation.md`](eskf_derivation.md) | This derivation |
| [`eskf_estimator.hpp`](eskf_estimator.hpp) | Nameplate, the local field, the design |
| [`eskf_sketch.cpp`](eskf_sketch.cpp) | Flashable sketch: the three sensors in, the attitude out |
| [`eskf_sil.cpp`](eskf_sil.cpp) | A rotating body under the sketch's filter, checked and animated |
| `inc/damp/estimation/eskf.hpp` | Design $`Q_c/R/P_0`$ |
| `inc/damp/estimation/sensor_fusion.hpp` | `ESKFOrientationFilter` runtime |

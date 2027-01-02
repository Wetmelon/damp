# PMSM FOC current loop (PI vs I-P)

Notes for [`foc_sil.cpp`](foc_sil.cpp) / [`foc_controller.hpp`](foc_controller.hpp).
Implementation: `damp/motor/foc.hpp` (`design::foc` → `motor::FOController`).

---

## Field-oriented control

FOC regulates stator current in the rotor $`dq`$ frame instead of in $`abc`$ or
$`\alpha\beta`$. With the electrical angle $`\theta_e`$ from the rotor:

1. Measure $`i_{abc}`$ → Clarke → Park($`\theta_e`$) → $`(i_d, i_q)`$.
2. Current regulators produce $`(v_d^*, v_q^*)`$.
3. Inverse Park → $`v_{\alpha\beta}`$ → PWM (SVPWM in a full drive; this SIL
   applies $`v_{dq}`$ directly to a dq plant).

For a surface PM machine ($`L_d = L_q`$), electromagnetic torque is

```math
T_e = \tfrac{3}{2}\,p\,\lambda\, i_q
```

so $`i_q`$ is the torque channel and $`i_d`$ is held at $`0`$ (MTPA). Cross-coupling
and back-EMF appear as known terms in the $`dq`$ voltage equations; FOC cancels
them with feedforward so each axis looks like a first-order $`R`$-$`L`$ plant to
its PI.

---

## Plant

Turnigy D5065 270KV surface PMSM. $`\omega_e`$ held fixed so only the current
loop is exercised. The nameplate, the rates and the bandwidth are in the deploy
header; $`\omega_e`$ is the SIL's scenario.

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`R_s`$ | `Rs` | $`0.039`$ Ω | Phase resistance |
| $`L_s`$ | `Ls` | $`16`$ µH | $`L_d = L_q`$ |
| $`K_t`$ | `Kt_spec` | $`0.031`$ Nm/A | Torque constant (amplitude) |
| $`p`$ | `pole_pairs` | $`7`$ | Pole pairs |
| $`\lambda`$ | `lambda_pm` | from $`K_t`$ | PM flux [Wb] |
| $`V_{\mathrm{dc}}`$ | `Vdc` | $`24`$ V | DC bus |
| $`\omega_e`$ | `omega_e` | $`600`$ rad/s | Fixed electrical speed, $`13.6`$ turns/s of the shaft |
| $`f_{\mathrm{sw}}`$ | `fsw` | $`20`$ kHz | Sample rate |
| $`T_s`$ | `Ts` | $`1/f_{\mathrm{sw}}`$ | Control period |
| $`\omega_{\mathrm{bw}}`$ | `bw` | $`2\pi f_{\mathrm{sw}}/13`$ | Current-loop bandwidth |

### Coupled $`dq`$ equations

```math
\begin{aligned}
L_d\,\dot i_d &= v_d - R_s\, i_d + \omega_e L_q\, i_q \\
L_q\,\dot i_q &= v_q - R_s\, i_q - \omega_e L_d\, i_d - \omega_e \lambda
\end{aligned}
```

### State-space form

Treat currents as the state, applied $`dq`$ voltages as the input, and measured
currents as the output:

| Symbol | Definition | Size |
| ------ | ---------- | ---- |
| $`x`$ | $`[i_d,\ i_q]^\top`$ | $`2\times 1`$ |
| $`u`$ | $`[v_d,\ v_q]^\top`$ | $`2\times 1`$ |
| $`y`$ | $`x`$ (currents measured) | $`2\times 1`$ |
| $`e`$ | affine back-EMF term $`[0,\ -\omega_e\lambda/L_q]^\top`$ | $`2\times 1`$ |

```math
\dot x = A x + B u + e,\qquad y = C x + D u
```

with

```math
A =
\begin{bmatrix}
-R_s/L_d & \omega_e L_q/L_d \\
-\omega_e L_d/L_q & -R_s/L_q
\end{bmatrix},
\quad
B =
\begin{bmatrix}
1/L_d & 0 \\
0 & 1/L_q
\end{bmatrix},
\quad
C = I_2,
\quad
D = 0
```

For this surface machine ($`L_d = L_q = L_s`$)

```math
A =
\begin{bmatrix}
-R_s/L_s & \omega_e \\
-\omega_e & -R_s/L_s
\end{bmatrix},
\quad
B = \frac{1}{L_s} I_2,
\quad
e =
\begin{bmatrix}
0 \\
-\omega_e\lambda/L_s
\end{bmatrix}.
```

No mechanical states: $`\omega_e`$ is an exogenous constant, so $`A`$ and $`e`$
are frozen over the run and the model is LTI, $`e`$ a constant voltage on $`q`$
($`e = B\,[0,\ -\omega_e\lambda]^\top`$). The SIL discretizes it exactly at
$`T_s`$ (`discretize`, ZOH), the voltage held over each period as the PWM holds
it, and steps it once per tick.

### Decoupled axis used for tuning

After ideal decoupling / back-EMF cancellation, each axis is an independent
SISO plant. For one axis, redefine

| Symbol | Definition |
| ------ | ---------- |
| $`x`$ | current $`i`$ ($`i_d`$ or $`i_q`$) |
| $`u`$ | regulator voltage $`v`$ (PI output for that axis) |
| $`y`$ | $`x`$ |

```math
\dot x = A x + B u,\qquad y = C x + D u
```

```math
A = -\frac{R}{L},\qquad B = \frac{1}{L},\qquad C = 1,\qquad D = 0
```

Transfer function $`G(s) = C(sI-A)^{-1}B + D = 1/(L s + R)`$. That is the plant
`design::foc` sets each axis's gains on, through `motor::current_loop_pi` and `design::pid`.

---

## Current controller (`FOController::step`)

### Decoupling feedforward

```math
\begin{aligned}
v_d^{\mathrm{ff}} &= -\omega_e L_q\, i_q^* \\
v_q^{\mathrm{ff}} &= \omega_e (L_d\, i_d^* + \lambda)
\end{aligned}
```

It is computed from the **references**: with the readings it would be a loop of its own, which a wrong inductance or a late PWM can make unstable at high speed. Applied voltages are

```math
u =
\begin{bmatrix} v_d^{\mathrm{ff}} \\ v_q^{\mathrm{ff}} \end{bmatrix}
+
\begin{bmatrix} u_d \\ u_q \end{bmatrix}
```

where $`u_d,u_q`$ are the PI outputs.

### PI with setpoint weight $`b`$

On each axis, with reference $`r`$ and measurement $`y`$:

```math
\begin{aligned}
u &= K_p\bigl(b\, r - y\bigr) + I \\
\dot I &= K_i (r - y)
\end{aligned}
```

| $`b`$ | Structure | Proportional term |
| ----- | --------- | ----------------- |
| $`1`$ | PI | on error $`r - y`$ |
| $`0`$ | I-P | on measurement $`-y`$ only |

### Voltage circle and anti-windup

The linear SVPWM limit on the $`dq`$ voltage vector is

```math
V_{\max} = \frac{V_{\mathrm{dc}}}{\sqrt{3}}.
```

In code that is `power::linear_voltage_limit(Vdc, scheme)`, and in a drive
`ThreePhaseVSI::vmax(v_dc)` on each tick, as the bus moves. If $`\|v_{dq}^*\| > V_{\max}`$,
the d axis keeps its part and the q axis gets what is left of the circle,
$`\sqrt{V_{\max}^2 - v_d^2}`$, so that the flux stays under control. Both PIs are told
what was applied (`back_calculate`), so they do not wind up against the limit.

---

## Gain placement

`current_loop_pi(L, R, ω_bw, Ts, opts…)` is `design::pid` of the gains below, deployed at $`T_s`$. On each axis's $`G(s) = 1/(L s + R)`$ held over $`T_s`$ they are the internal-model current controller (Harnefors and Nee) at the bandwidth $`\omega_{\mathrm{bw}}`$, with $`w = (1 - e^{-\omega_{\mathrm{bw}} T_s})/T_s`$ and $`x = R T_s/L`$:

```math
K_p = w L\,\frac{x}{e^x - 1},\qquad
K_i = w R
```

They tend to ODrive's formula, $`K_p = \omega_{\mathrm{bw}} L`$ and $`K_i = \omega_{\mathrm{bw}} R`$, as $`T_s \to 0`$. The PI's zero cancels the plant pole, and the PI's reference response is $`\omega_{\mathrm{bw}}/(s + \omega_{\mathrm{bw}})`$ at the samples: first order, no overshoot. The I-P's is $`\omega_{\mathrm{bw}}(R/L)/((s + R/L)(s + \omega_{\mathrm{bw}}))`$, slowed by the plant pole it no longer cancels. The integrator holds against the voltage circle (conditional integration; no tracking time). $`\omega_{\mathrm{bw}} \approx 2\pi f_{\mathrm{sw}}/13`$ leaves margin for the wait of the PWM's register load, which the gains do not count. `FOController::set_gains(res)` installs another design, for a motor measured again.

Same loop for PI and I-P; only $`b`$ differs (`SetpointWeights{.b}` among the options): identical linear disturbance rejection. The step response differs: PI applies a full $`K_p \Delta r`$ kick; I-P ramps only through the integral.

---

## Scenario in `foc_sil`

1. $`i_d^* = 0`$, $`i_q^*`$ steps $`0 \to 8`$ A at $`t = 0.5`$ ms.
2. Unmodeled $`v_q`$ disturbance $`-1`$ V at $`t = 3`$ ms.
3. Two runs: $`b = 1`$ (PI, `kLoops`, the sketch's) and $`b = 0`$
   (I-P, `kSoftLoops`), each through the sketch's tick: `Law<kLoops, float>`,
   `step(i_ref, i, speed, Vmax)`.

Plots: `examples/plots/motor/foc_current_loop.html`,
`examples/plots/motor/foc_id_iq.html`.

| File | Role |
| ---- | ---- |
| [`foc_controller.hpp`](foc_controller.hpp) | Nameplate, rates, the PI and I-P designs |
| [`foc_sil.cpp`](foc_sil.cpp) | The windings at a fixed speed under the sketch's tick, PI vs I-P |
| [`foc_sketch.cpp`](foc_sketch.cpp) | The firmware loop: the law's `step` tick |

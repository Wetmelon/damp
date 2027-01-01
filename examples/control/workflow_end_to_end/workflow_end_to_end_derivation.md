# Workflow end-to-end — nonlinear plant, linearization, LQGI, margins

Teaching notes for [`workflow_end_to_end_controller.hpp`](workflow_end_to_end_controller.hpp) /
[`workflow_end_to_end_sil.cpp`](workflow_end_to_end_sil.cpp).
Read this before forking the sketch. Code numbers must match the equations here.

Design Is Deploy fence: one nonlinear model, linearized at compile time → a discrete LQGI designed
at compile time → `Law<kLqgi, float>` in the sketch and the SIL → the loop's margins from the
design's own blocks → the nonlinear plant under the float law.

---

## Nameplate / rates

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`T_s`$ | `kTs` | $`0.001`$ s | 1 kHz sample |
| $`u_{max}`$ | `u_max` | $`1`$ | The actuator's limit |
| $`x_{\mathrm{op}}`$, $`u_{\mathrm{op}}`$ | `origin` | $`[0,\,0]^\top`$, $`0`$ | Linearization point |
| $`y_{\mathrm{ref}}`$ | `reference` | $`0.5`$ rad | Setpoint (sketch and SIL) |
| $`x_0`$ | | $`[0,\,0]^\top`$ | SIL initial state |
| horizon | | $`[0,\,10]`$ s | Simulation |

---

## Nonlinear plant (the one model)

State $`x = [x_1,\, x_2]^\top`$, an angle [rad] and its rate, scalar input $`u`$, output $`y = x_1`$:

```math
\begin{aligned}
\dot x_1
&=
x_2
\\
\dot x_2
&=
-0.8\, x_2 - 2.0\,\sin(x_1) + 1.5\, u
\end{aligned}
```

`plant_nonlinear(x, u)` / `plant_output(x, u)` in the header: a `Dynamics` and a `Measurement`
([model_concepts.hpp](../../../inc/damp/systems/model_concepts.hpp)), `constexpr`. A damped pendulum about where it
hangs: viscous damping, a restoring term nonlinear in the angle, a drive gain of 1.5. The design
linearizes them at compile time and the SIL integrates the same function; an EKF or UKF would
take them too.

## Linearization at the origin

`origin` is `design::linearize(plant_nonlinear, plant_output)`, central differences at compile time, at the origin since no `OperatingPoint` is given. At $`(x,u)=(0,0)`$, $`\sin(x_1)\approx x_1`$:

```math
A
=
\begin{bmatrix}
0 & 1 \\
-2 & -0.8
\end{bmatrix}
,\qquad
B
=
\begin{bmatrix}
0 \\
1.5
\end{bmatrix}
,\qquad
C
=
\begin{bmatrix}
1 & 0
\end{bmatrix}
,\qquad
D = 0
```

The design is at the origin while the SIL holds $`y_{\mathrm{ref}} = 0.5`$: there the nonlinear plant needs
$`u_{\mathrm{eq}} = (2/1.5)\sin 0.5 = 0.6392`$, where the linear model says $`(2/1.5)\cdot 0.5 = 0.6667`$.
The integrator supplies the difference.

---

## Design (what the controller header does)

`kLqgi = design::state_feedback(origin, kTs, design::LQRCost{.Q, .R}, KalmanNoise{…}, IntegralAction{…}, ActuatorLimits{…})`, the linearization itself as the plant (its point, the origin, the law's):
the continuous plant plus `kTs` discretizes the dynamics (ZOH), the cost and the process noise
(Van Loan), then solves the regulator's DARE (with the integrator) and the filter's, at compile time.

```math
Q
=
\operatorname{diag}(20,\, 2)
,\qquad
Q_{\mathrm{integral}} = 80
,\qquad
R = 0.25
```

- `KalmanNoise`: the process noise is the model's error on $`\dot x_2`$, a density of $`10^{-2}`$
  (the sine it linearizes away, an actuator not quite as modeled), none on $`\dot x_1`$; the angle's
  variance as read is $`(1\ \text{mrad})^2 = 10^{-6}`$.
- `IntegralAction{.Q = 80.0}`: an integrator on $`y_{\mathrm{ref}} - y`$, which holds the angle at $`y_{\mathrm{ref}}`$ on the
  nonlinear plant. (The law also feeds y_ref forward; the integrator carries what the model misses.)
- `ActuatorLimits`: the command is clamped to $`\pm u_{max}`$; the filter runs on the clamped command
  and the integrator holds while the clamp is against it.

Deploy: `static constinit Law<kLqgi, float> law;` in the sketch and the SIL, the design's gains,
filter, integrator and limits constants of the type; one tick is `law.step(y_ref, y)`.

## Margins (host)

`kLqgi.to_state_space()` is the law as a discrete block from $`[y_{\mathrm{ref}};\,y]`$ to $`u`$. Its $`y \to u`$ channel
$`K_y`$ (`select(…, 0, 1)`), negated, after the plant the design discretized (`kLqgi.estimator.sys`),
is the loop broken at the plant's input, $`L = -K_y P`$ under unity negative feedback.
`analysis::loop_response` and `summarize_loop_response` give its gain and phase margins,
`analysis::disk_margin` the gain interval it holds with phase varying at the same time:

| Margin | Value |
| ------ | ----- |
| Gain | 22.1 dB at 59.6 rad/s |
| Phase | 62.3° at 6.84 rad/s |
| Disk | gain from 0.26 to 3.78, phase ±60.4° |

An LQG loop, a filter in it, has no guaranteed margins: the LQR's $`[1/2, \infty)`$ and 60° do not
carry over. So the SIL checks the usual targets, 6 dB, 45° and a disk from 1/2 to 2, and fails a
retune (a slower filter, say) that loses them.

## SIL

The SIL integrates `plant_nonlinear` with RK4 at 1 ms and ticks the sketch's float law at
$`T_s`$ through `sim::simulate_sampled`, from rest at the origin to $`y_{\mathrm{ref}} = 0.5`$, for 10 s. The
feedforward of the step asks for more than the limit, so the command starts on it, 1.0. From 8 s to 10 s the angle is within 0.1 mrad of $`y_{\mathrm{ref}}`$
(1 µrad: in float the integrator's step $`T_s e`$ falls under half an ulp of its state once $`e`$
is a few µrad, where it stops) and the command within 0.001 of $`u_{\mathrm{eq}}`$, not the linear
model's 0.6667.

---

## Files

| File | Role |
| ---- | ---- |
| [`workflow_end_to_end_derivation.md`](workflow_end_to_end_derivation.md) | This derivation |
| [`workflow_end_to_end_controller.hpp`](workflow_end_to_end_controller.hpp) | Rates, the model, its linearization, the LQGI |
| [`workflow_end_to_end_sketch.cpp`](workflow_end_to_end_sketch.cpp) | Flashable sketch: the angle in, the command out |
| [`workflow_end_to_end_sil.cpp`](workflow_end_to_end_sil.cpp) | The loop's margins, then the model under the sketch's law, checked and plotted |

Host plots: `examples/plots/control/workflow_end_to_end_step.html` (the step),
`workflow_end_to_end_loop.html` (the loop's Bode).

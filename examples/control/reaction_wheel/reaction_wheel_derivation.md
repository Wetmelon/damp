# Reaction-wheel roll — plant model

Teaching notes for [`reaction_wheel_controller.hpp`](reaction_wheel_controller.hpp) and [`reaction_wheel_sil.cpp`](reaction_wheel_sil.cpp).

One linear plant, many design calls (cascade PI, ADRC / SMC / STSMC, placed / LQR / LQI, LQGI, MPC with a disturbance model), each deployed the same way, as the design's `Law<kRes, float>`, and each given the motor's torque limit. The sketch flashes the cascade PI; the SIL closes the loop on the plant with every law and fails when one leaves its band.

---

## Physical setup

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`\omega_0`$ | `w0` | $`1.0`$ rad/s | Open-loop unstable natural frequency |
| $`b_u`$ | `b_u` | $`1.0`$ rad/s² per N·m | Input gain: $`\dot\omega`$ per unit wheel torque |
| $`T_s`$ | `Ts` | $`0.001`$ s | Sample period (1 kHz control) |
| $`u_{\max}`$ | `u_max` | $`12`$ N·m | Wheel torque limit, `motor_limits`, given to every design |
| $`\omega^*_{\max}`$ | `w_cmd_max` | $`8`$ rad/s | The angle loop's rate command limit |

States:

```math
x =
\begin{bmatrix} \theta \\ \omega \end{bmatrix}
=
\begin{bmatrix}
\text{body roll [rad]} \\
\text{body roll rate [rad/s]}
\end{bmatrix}
```

Input $`u`$ — reaction-wheel torque [N·m] about the same body axis.

Output $`y = \theta`$ (roll). Rate $`\omega`$ is available for the cascade and the full-state designs (gyro); LQGI and the MPC estimate the state from $`y`$ only.

Physical picture: body roll about upright with a single reaction wheel on that axis. A wheel can only torque its spin axis — body-frame SISO by construction. $`\omega_0`$ is a teaching stand-in for $`\sqrt{m g \ell / I}`$-style lean dynamics (unstable upright); the code does not expand $`m,\ell,I`$ separately.

Sensing: treat $`\theta`$ as a fused roll estimate (gyro integrated + accel tilt / complementary filter) and $`\omega`$ from the gyro. Full 6-axis ESKF is out of scope; the SIL reads both exactly.

---

## Continuous dynamics (linear plant)

As written in `plant`:

```math
\begin{aligned}
\dot\theta &= \omega \\
\dot\omega &= \omega_0^2\,\theta + b_u\, u
\end{aligned}
```

No viscous term on $`\omega`$ in this nameplate. In matrix form $`\dot x = A x + B u`$, $`y = C x`$, with the nameplate numbers ($`\omega_0 = 1`$, $`b_u = 1`$):

```math
A =
\begin{bmatrix}
0 & 1 \\
\omega_0^2 & 0
\end{bmatrix}
=
\begin{bmatrix}
0 & 1 \\
1 & 0
\end{bmatrix}
,\qquad
B =
\begin{bmatrix}
0 \\
b_u
\end{bmatrix}
,\qquad
C =
\begin{bmatrix}
1 & 0
\end{bmatrix}
```

Open-loop eigenvalues of $`A`$ are $`\pm\omega_0`$ (one RHP pole) — upright is unstable.

Every model-based design takes this continuous plant and `Ts`, `design::…(plant, Ts, …)`: the design samples it (ZOH) and discretizes the cost and the noise exactly, so the weights are per second and the process noise a density. A Kalman design without `G` and `H` reads its noise on every state and every reading.

---

## Transfer functions (SISO slices used by cascade)

Full linear plant:

```math
P(s)
=
\frac{\Theta(s)}{U(s)}
=
\frac{b_u}{s^2 - \omega_0^2}
=
\frac{1}{s^2 - 1}
```

Cascade successive-loop-closure approximations (when the inner rate loop is tight):

```math
\frac{\Omega(s)}{U(s)}
\approx
\frac{b_u}{s}
\qquad
\text{(rate plant for inner PI)}
```

```math
\frac{\Theta(s)}{\Omega^*(s)}
\approx
\frac{1}{s}
\qquad
\text{(angle plant for outer PI when rate tracks } \omega^*\text{)}
```

Bandwidth separation: $`w_{\mathrm{rate}} = 25`$ rad/s, $`w_{\mathrm{angle}} = 5`$ rad/s (×5). Each PI is placed on its integrator at a double pole $`\omega`$ (`PolePlacement`), so its zero sits at $`\omega/2`$, and on its own each loop overshoots a step by $`e^{-2}`$ = 13.5 %.

---

## Control design map (what the header synthesizes)

All designs share the plant above and take `motor_limits`, $`|u| \le u_{\max}`$: each law clamps its torque and holds its memory (integral, observer, filter) against the clamp. Weights for the model-based linear laws, per second:

| Weight | Value | Intent |
| ------ | ----- | ------ |
| $`Q`$ | $`\mathrm{diag}(40, 4)`$ | Angle heavily, rate lightly |
| $`R`$ | $`1`$ | Unit torque penalty |
| $`Q_I`$ | $`80`$ | LQI/LQGI: integral of $`y_{\mathrm{ref}} - y`$ (`IntegralAction`) |
| $`Q_{\mathrm{kf}}`$ | $`\mathrm{diag}(0.1, 1)`$ | Process noise density on $`\dot\theta`$, $`\dot\omega`$ (larger on $`\omega`$) |
| $`R_{\mathrm{kf}}`$ | $`10^{-3}`$ rad² | Variance of each $`\theta`$ reading |
| MPC $`Q_y`$, $`R_{\Delta u}`$ | $`20`$, $`1.7 \cdot 10^{-10}`$ | $`\theta`$ error; a light weight on the torque's rate, so the plan uses the full torque |
| MPC disturbance walk | $`10`$ (N·m)²/s | How fast the estimated torque may move |

| Family | Library path | Notes |
| ------ | ------------ | ----- |
| Cascade PI | `design::pid(…, Ts, PolePlacement{.omega_n}, …)` on $`b_u/s`$ then $`1/s`$, deployed as `Cascade<Law<angle_pi, float>, Law<rate_pi, float>>` | Industry default on a rate-capable axis; the sketch's law |
| ADRC | `design::adrc<2>({.bandwidth = 8, .observer_bandwidth = 40, .b0 = b_u}, Ts, motor_limits)` | Treats $`\ddot\theta = f + b_0 u`$: gravity and any torque are $`f`$ |
| SMC / STSMC | `design::smc({.lambda, .k, .b0, .phi}, Ts, motor_limits)` / `design::stsmc({.disturbance_bound, .b0, .lambda}, Ts, motor_limits)` | Sliding on $`e,\dot e`$ (ST continuous $`u`$) |
| Placed | `design::state_feedback(plant, Ts, design::Poles{-8.0, -12.0}, motor_limits)` | An LQ law placed at s-plane poles: the discrete gain on the ZOH model |
| LQR | `design::state_feedback(plant, Ts, lqr_cost, motor_limits)` | The same call, weighted |
| LQI | `… lqr_cost, integral, motor_limits)` | An integrator on $`y_{\mathrm{ref}}-y`$ |
| LQGI | `… lqr_cost, estimator_noise, integral, motor_limits)` | Separation: a Kalman filter on $`y`$, and the integrator |
| OF-MPC | `design::mpc<10, 4>(plant, Ts, design::MPCCost{.Qy, .Rdu}, motor_limits, estimator_noise, InputDisturbance{.walk})` | From $`y`$; a constant torque estimated as an input disturbance; the torque limit in the QP |

The options pick the law: `IntegralAction` makes the LQR an LQI, a `KalmanNoise` an LQG, both an LQGI; `Poles` or `LQRCost` in the spec's slot give the same runtime. The LQG, `lqr_cost, estimator_noise`, is not in the gallery: without a disturbance model its filter reads a constant torque as a tilt, and it settles further off than the LQR.

Cascade tick: `cascade.step(r, θ, ω)`, the angle PI's $`\omega^*`$ into the rate PI's torque. While the rate PI's torque is clamped, the inner loop cannot follow $`\omega^*`$, and the Cascade holds the angle PI's integral at the last command the inner loop could follow. The full-state laws step on $`x`$ (`step(x)`, LQI `step(r, x)`), LQGI and the MPC on $`y`$ (`step(r, y)`), the SISO laws on $`(r, \theta)`$.

---

## What the SIL shows

`reaction_wheel_sil.cpp` integrates `plant` with RK4 at 10 kHz under `sim::simulate_sampled`; every 1 ms a law, the design's `Law<kRes, float>`, reads what it uses of $`\theta`$ and $`\omega`$, and its torque is held until the next tick. Upright at rest, the body is pushed (10 N·m for 0.1 s at 0.5 s, 1 rad/s of roll rate) and from 7 s carries a payload off-centre, a constant 0.5 N·m.

| Law | Peak tilt | Peak torque | Under the payload |
| --- | --- | --- | --- |
| cascade PI | 0.008 rad | 12.0 N·m | no offset |
| ADRC | 0.036 rad | 12.0 N·m | no offset |
| SMC | 0.017 rad | 8.0 N·m | 0.31 mrad |
| STSMC | 0.115 rad | 4.5 N·m | no offset |
| placed | 0.036 rad | 10.0 N·m | 5.3 mrad |
| LQR | 0.161 rad | 3.8 N·m | 78 mrad |
| LQI | 0.122 rad | 4.7 N·m | no offset |
| LQGI | 0.248 rad | 3.0 N·m | no offset |
| OF-MPC | 0.027 rad | 12.0 N·m | no offset |

It is a gallery, not a bake-off: the laws read different sensors and are tuned for different things. What the SIL checks, for every law: the torque stays within `motor_limits`, and the body is back within 0.1° of upright before the payload (the slowest pole here, the LQ integrator's at 1.6 rad/s, shrinks an error five-fold a second). Under the payload, the laws with an integrator or a disturbance estimate (the cascade, ADRC, STSMC, LQI, LQGI, the MPC) hold upright within 0.1° in the last second; the proportional ones settle where their stiffness $`K`$ puts them, $`\theta = b_u d/(b_u K - \omega_0^2)`$, to 2 %: the placed law's and the LQR's $`K_1`$, and the SMC's $`k\lambda/(b_0\varphi)`$ inside its boundary layer.

A second run tips the body 0.3 rad (17°), which clamps the cascade's torque for the first 0.2 s. The Cascade swings 7.4 % past upright, inside the angle PI's own 13.5 %; the same two PIs chained by hand, the angle PI never told of the clamp, wind up its integral and swing 34 %. The SIL fails above 15 % for the Cascade, or if the hand-chained pair swings less than twice as far.

---

## Files

| File | Role |
| ---- | ---- |
| [`reaction_wheel_derivation.md`](reaction_wheel_derivation.md) | This plant + design map |
| [`reaction_wheel_controller.hpp`](reaction_wheel_controller.hpp) | Nameplate, plant, `motor_limits`, every design |
| [`reaction_wheel_sketch.cpp`](reaction_wheel_sketch.cpp) | The cascade PI on the board: `static constinit Cascade<Law<angle_pi, float>, Law<rate_pi, float>>` |
| [`reaction_wheel_sil.cpp`](reaction_wheel_sil.cpp) | Every law on the plant through a push and a payload, and the Cascade against hand-chained PIs |

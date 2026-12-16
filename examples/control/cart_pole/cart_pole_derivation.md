# Cart-pole — plant model

Teaching notes for [`cart_pole_controller.hpp`](cart_pole_controller.hpp) /
[`cart_pole_sil.cpp`](cart_pole_sil.cpp).
Read this before forking the sketch. Code numbers must match the equations here.

Related external reading (different $`I`$-based parameterization, continuous design):
[UMich CTMS — Inverted Pendulum](https://ctms.engin.umich.edu/CTMS/index.php?example=InvertedPendulum&section=SystemModeling).
This folder is the design-is-deploy path (one nonlinear model, linearized at compile time, a discrete LQG, nonlinear SIL, flashable sketch).

---

## Physical setup

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`M`$ | `M` | $`1.0`$ kg | Cart mass |
| $`m`$ | `m_pole` | $`0.1`$ kg | Pole mass (point mass) |
| $`\ell`$ | `L` | $`0.5`$ m | Distance pivot → pole CoM |
| $`b`$ | `b_fric` | $`0.1`$ N·s/m | Viscous friction on the cart |
| $`g`$ | `g` | $`9.81`$ m/s² | Gravity |
| $`T_s`$ | `Ts` | $`0.01`$ s | Sample period (100 Hz control) |
| $`F_{max}`$ | `force_max` | $`10`$ N | The cart motor's peak force |
| $`q_p`$ | `cart_lsb` | $`0.1`$ mm | One count of the cart's encoder |
| $`q_\theta`$ | `pole_lsb` | $`2\pi/4096`$ rad | One count of the pivot's encoder (4096 a turn) |

States (column vector $`x`$):

```math
x =
\begin{bmatrix} p \\ \dot p \\ \theta \\ \dot\theta \end{bmatrix}
=
\begin{bmatrix}
\text{cart position [m]} \\
\text{cart velocity [m/s]} \\
\text{pole angle from upright [rad]} \\
\text{pole rate [rad/s]}
\end{bmatrix}
```

Input $`u = F`$ — horizontal force on the cart [N].

Angle convention: $`\theta = 0`$ is upright (unstable equilibrium). Positive $`\theta`$ is a small tip of the pole; gravity pulls the pole *away* from upright for small $`\theta`$.

Modeling assumptions (what this demo implements):

- Planar motion; no wheel slip model — force $`F`$ acts directly on the cart.
- Pole is a point mass at distance $`\ell`$ (no separate moment of inertia $`I`$ about CoM).
- Friction only on the cart ($`b \dot p`$); no damping on $`\dot\theta`$.
- No actuator dynamics; the force is limited to $`\pm F_{max}`$. The SIL quantizes the two encoders to their counts.

The CTMS page keeps a rod inertia $`I`$ and a common denominator $`p = I(M+m)+M m \ell^2`$. This demo uses the lighter “point-mass pole” form below; both are standard teaching plants.

---

## Nonlinear dynamics (SIL plant)

`cart_pole` in `cart_pole_controller.hpp`: the design linearizes it and the SIL integrates it. Let $`s = \sin\theta`$, $`c = \cos\theta`$.

```math
D = M + m\, s^2
```

```math
\begin{aligned}
\ddot p
&=
\frac{
  F - b\,\dot p + m\, s\,(\ell\,\dot\theta^2 - g\, c)
}{D}
\\
\ddot\theta
&=
\frac{g\, s - \ddot p\, c}{\ell}
\end{aligned}
```

The $`\ddot\theta`$ identity is the point-mass moment balance
($`x_p = p + \ell\sin\theta`$, $`\theta = 0`$ upright). $`\ddot p`$ already
substitutes that identity into the cart force balance.

First-order form for integration: $`\dot x = f(x,u)`$ with $`\dot p = x_2`$, $`\dot\theta = x_4`$.

---

## Linearization at upright ($`\theta = 0`$)

At the origin $`x = 0`$, $`u = 0`$: $`s \approx \theta`$, $`c \approx 1`$, $`\dot\theta = 0`$, $`D \to M`$.

Jacobian of the nonlinear plant at the origin. The code doesn't hand-copy it: `design::linearize(cart_pole, encoders)` takes it from `cart_pole` by central differences at compile time, at the origin since no `OperatingPoint` is given (accurate to about $`10^{-10}`$ here, and exactly 0 where `cart_pole` doesn't read a coordinate); the entries below are what it finds.
$`\ddot\theta = (g\theta - \ddot p)/\ell`$ at the origin, so the pole row inherits
$`-\ddot p/\ell`$ (force-to-$`\theta`$ is opposite the cart acceleration):

```math
\begin{aligned}
\ddot p
&=
-\frac{b}{M}\,\dot p
-
\frac{m g}{M}\,\theta
+
\frac{1}{M}\, F
\\
\ddot\theta
&=
\frac{b}{M \ell}\,\dot p
+
\frac{(M+m) g}{M \ell}\,\theta
-
\frac{1}{M \ell}\, F
\end{aligned}
```

In matrix form $`\dot x = A x + B u`$:

```math
A =
\begin{bmatrix}
0 & 1 & 0 & 0 \\
0 & -b/M & -m g/M & 0 \\
0 & 0 & 0 & 1 \\
0 & b/(M\ell) & (M+m)g/(M\ell) & 0
\end{bmatrix}
,\qquad
B =
\begin{bmatrix}
0 \\
1/M \\
0 \\
-1/(M\ell)
\end{bmatrix}
```

With the nameplate numbers:

```math
A =
\begin{bmatrix}
0 & 1 & 0 & 0 \\
0 & -0.1 & -0.981 & 0 \\
0 & 0 & 0 & 1 \\
0 & 0.2 & 21.582 & 0
\end{bmatrix}
,\qquad
B =
\begin{bmatrix}
0 \\ 1 \\ 0 \\ -2
\end{bmatrix}
```

```math
\begin{aligned}
a_{23}
&=
-m g / M
=
-0.981
\\
a_{43}
&=
(M+m)g/(M\ell)
=
1.1 \times 9.81 / 0.5
=
21.582
\end{aligned}
```

Outputs: the two encoders, the cart's on its motor and the pole's on the pivot (`encoders`); no velocity is measured, so the law estimates $`\dot p`$ and $`\dot\theta`$:

```math
C =
\begin{bmatrix}
1 & 0 & 0 & 0 \\
0 & 0 & 1 & 0
\end{bmatrix}
,\qquad
y =
\begin{bmatrix} p \\ \theta \end{bmatrix}
```

Open-loop: $`A`$ has a right-half-plane eigenvalue from the upright pole — the plant is open-loop unstable (as expected).

---

## Transfer functions

Cart position and pole angle are coupled through gravity ($`a_{23}`$), so the
SISO maps $`p(s)/F(s)`$ and $`\theta(s)/F(s)`$ are the corresponding rows of

```math
G(s) = C(sI - A)^{-1} B
```

with the $`A,B,C`$ above (fourth-order, one RHP pole from upright $`a_{43}=(M+m)g/(M\ell)`$).
LQR design uses the state-space form directly; expand $`G(s)`$ only if you need Bode
slices of a single output.

---

## Control design (what `cart_pole_controller.hpp` does)

1. The continuous plant $`(A,B,C)`$ above, from `design::linearize` of `cart_pole` and `encoders` (`upright`).
2. A discrete LQG via `design::state_feedback(upright, Ts, design::LQRCost{.Q = …, .R = …}, KalmanNoise{…}, TrackedOutputs{…}, ActuatorLimits{…})`, the linearization itself as the plant (its point, the origin, the law's): a continuous plant plus `Ts` discretizes the dynamics (ZOH), the cost and the process noise (Van Loan), then solves the two DAREs, the regulator's and the filter's, at compile time.
3. Cost weights (diagonal $`Q`$, $`R = 1`$):

| State | $`Q_{ii}`$ | Intent |
| ----- | ---------- | ------ |
| $`p`$ | 10 | Moderate cart regulation |
| $`\dot p`$ | 0.1 | Light velocity penalty |
| $`\theta`$ | 100 | Keep the pole upright tightly |
| $`\dot\theta`$ | 10 | Damp pole rate |
| $`F`$ | $`R = 1`$ | Unit control effort |

4. Noise (`KalmanNoise`): each encoder's variance is its count's quantization, $`q^2/12`$; the process noise is the model's error on the two accelerations, a density of $`10^{-3}`$ (m/s²)²·s on $`\ddot p`$ and $`10^{-2}`$ (rad/s²)²·s on $`\ddot\theta`$, none on the positions. Raising it makes the filter trust the encoders more: faster, with more force chatter from their counts.
5. `TrackedOutputs{.outputs = {0}}`: the law holds the cart's position, output 0, at the reference $`y_{\mathrm{ref}}`$ through the model's steady-state target, with the pole upright. Without it the law is a regulator about the origin and takes no $`y_{\mathrm{ref}}`$.
6. `ActuatorLimits`: the force is clamped to $`\pm F_{max}`$, and the filter runs on the clamped force.
7. Law: `law.step(y_ref, y)` with $`y = [p, \theta]`$ from the encoders: the filter's prediction on the last (clamped) force, its update on $`y`$, then $`F = F^* - K(\hat x - x^*)`$ with $`x^*, F^*`$ the target for $`y_{\mathrm{ref}}`$, clamped. The sketch and the SIL both run `Law<lqg, float>`, the design's LQG with its gains, filter and limits folded into the tick as constants (`Law<lqg, float>::Tunable` holds them as members, which `set_gains` and `set_limits` retune).

The SIL sends the cart 0.5 m from a 0.1 rad tilt: the force saturates at its 10 N for the first ticks, the cart reaches 1 cm of the target in about 2.6 s, and then the encoders' counts leave a small limit cycle around it, a few counts of the cart's and about one of the pole's. That is the sensors' resolution, not an error of the law; the SIL's bands (1 cm, 2 mrad over the last 2 s) allow for it.

Tuning tip: raise $`Q_{33}`$ (angle) for stiffer upright recovery; raise $`R`$ if the force saturates.

---

## Files

| File | Role |
| ---- | ---- |
| [`cart_pole_derivation.md`](cart_pole_derivation.md) | This derivation |
| [`cart_pole_controller.hpp`](cart_pole_controller.hpp) | Nameplate, the model (`cart_pole`, `encoders`), its linearization, the LQG |
| [`cart_pole_sketch.cpp`](cart_pole_sketch.cpp) | Flashable sketch: two encoders in, the force out |
| [`cart_pole_sil.cpp`](cart_pole_sil.cpp) | The same model integrated under the sketch's law, checked and plotted |

Host plot: `examples/plots/control/cart_pole_lqg.html`.

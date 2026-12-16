# Simple pendulum (LQR at any angle) — plant model

Teaching notes for [`pendulum_controller.hpp`](pendulum_controller.hpp) /
[`pendulum_sil.cpp`](pendulum_sil.cpp).
Read this before forking the sketch. Code numbers must match the equations here.

Design Is Deploy fence: the controller header holds one nonlinear model, `pendulum_f`, and
designs an LQR on its linearization at any angle the pendulum can be held: the compiler for
upright, the MCU at start-up for an angle it learns then. The SIL integrates the same model
under the sketch's law.

Related full design-is-deploy path (4-state cart–pole, one equilibrium, encoders and a Kalman
filter): [`../cart_pole/`](../cart_pole/)
([`cart_pole_derivation.md`](../cart_pole/cart_pole_derivation.md)). What this folder adds is
the redesign at start-up: a cart-pole has one equilibrium, upright, while a pendulum has one at
every angle.

---

## Physical setup

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`g`$ | `g` | $`9.81`$ m/s² | Gravity |
| $`\ell`$ | `L` | $`1.0`$ m | Pivot → bob length |
| $`m`$ | `m` | $`1.0`$ kg | Point mass at tip |
| $`b`$ | `b_damp` | $`0.1`$ N·m·s/rad | Viscous damping at the pivot |
| $`\tau_{max}`$ | `torque_max` | $`8`$ N·m | The motor's peak torque |
| $`T_s`$ | `kTs` | $`0.01`$ s | Sample period (100 Hz control) |

States (column vector $`x`$):

```math
x =
\begin{bmatrix} \theta \\ \dot\theta \end{bmatrix}
=
\begin{bmatrix}
\text{angle from upright [rad]} \\
\text{angular rate [rad/s]}
\end{bmatrix}
```

Input $`u = \tau`$ — torque about the pivot [N·m].

Angle convention: $`\theta = 0`$ is upright (unstable equilibrium). Positive
$`\theta`$ is a tip; gravity pulls the bob *away* from upright.
This is the inverted (upright) convention, not hanging-down $`\theta = \pi`$.

Modeling assumptions:

- Point mass at distance $`\ell`$; no separate rod inertia about CoM.
- Single viscous term $`b\,\dot\theta`$ (pivot damping only).
- Actuator applies torque $`u`$ directly (no motor dynamics), limited to $`\pm\tau_{max}`$.
- The law reads the state $`[\theta, \dot\theta]`$; the SIL gives it the exact state (cart_pole shows encoders and a filter).

---

## Nonlinear dynamics (the one model)

`pendulum_f` in `pendulum_controller.hpp`: `design::trim` finds the holding torque from it, both designs linearize it and the SIL integrates it.
From Newton–Euler about the pivot (or Lagrange with generalized coordinate $`\theta`$):

```math
m \ell^2 \ddot\theta = m g \ell \sin\theta - b\,\dot\theta + \tau
```

First-order form $`\dot x = f(x,u)`$ with $`x = [\theta,\, \dot\theta]^\top`$:

```math
\begin{aligned}
\dot x_1 &= x_2 \\
\dot x_2 &= \frac{g}{\ell}\sin x_1 - \frac{b}{m\ell^2}\, x_2 + \frac{1}{m\ell^2}\,\tau
\end{aligned}
```

---

## Operating points

The pendulum is held still at any angle $`\theta_{op}`$ by the torque that cancels gravity there
($`\ddot\theta = 0`$ at $`\dot\theta = 0`$). `held_at(theta)` doesn't write it down: it is `design::trim(pendulum_f, design::OperatingPoint{.x = {theta, 0.0}}, design::FixedStates{0})`, which holds $`\theta`$ at $`\theta_{op}`$ and solves $`\dot x = f(x, u) = 0`$ in `pendulum_f` for $`\dot\theta`$ and $`\tau`$. It finds

```math
\tau_{op} = -m g \ell \sin\theta_{op}
```

At $`\theta_{op} = 0.5`$ rad that is $`\tau_{op} = -4.703`$ N·m, 59 % of the motor's 8 N·m.

## Linearization at $`(\theta_{op}, \tau_{op})`$

`linearized_at(op)` is `design::linearize(pendulum_f, op)` at the point `held_at` found, central differences
at compile time for upright and at run time for another angle. It finds

```math
A =
\begin{bmatrix}
0 & 1 \\
(g/\ell)\cos\theta_{op} & -b/(m\ell^2)
\end{bmatrix}
,\qquad
B =
\begin{bmatrix}
0 \\
1/(m\ell^2)
\end{bmatrix}
```

with $`x - x_{op}`$ and $`\tau - \tau_{op}`$ as its state and input. $`B`$ is the same at every angle; the
stiffness $`a_{21} = (g/\ell)\cos\theta_{op}`$ is not:

| $`\theta_{op}`$ | $`a_{21}`$ | $`a_{22}`$ | $`b_2`$ |
| --------------- | ---------- | ---------- | ------- |
| 0 (upright) | $`9.81`$ | $`-0.1`$ | $`1`$ |
| 0.5 rad | $`9.81\cos 0.5 = 8.609`$ | $`-0.1`$ | $`1`$ |

Open-loop $`A`$ has a positive eigenvalue $`\approx +\sqrt{(g/\ell)\cos\theta_{op}}`$ — every held angle is unstable.

The transfer function from torque to angle, upright:

```math
P(s)
=
\frac{\Theta(s)}{U(s)}
=
\frac{1/(m\ell^2)}{s^2 + \bigl(b/(m\ell^2)\bigr)s - g/\ell}
=
\frac{1}{s^2 + 0.1\, s - 9.81}
```

(Note the sign of the constant term: $`-g/\ell`$ for the upright linearization.)

---

## Control design (what the controller header does)

1. `lqr_at(op)`: the plant is the linearization itself, `design::state_feedback(linearized_at(op), kTs, design::LQRCost{.Q = Q, .R = R}, ActuatorLimits{…})`: ZOH dynamics and the Van Loan cost on its continuous $`A`$ and $`B`$, then the DARE, and the law carries the point $`(x_{op}, \tau_{op})`$.
2. Cost weights, the same at every angle:

| State / input | Weight | Intent |
| ------------- | ------ | ------ |
| $`\theta`$ | $`Q_{11} = 10`$ | Angle regulation |
| $`\dot\theta`$ | $`Q_{22} = 10`$ | Rate damping |
| $`u`$ | $`R = 1`$ | Control effort |

   (`Q = diag(10.0, 10.0)`.) Upright $`K = [19.76,\ 6.84]`$; at 0.5 rad, where gravity's stiffness is 12 % lower, $`K = [17.48,\ 6.52]`$.

3. `ActuatorLimits`: the motor's own, $`\pm\tau_{max}`$. The law's command is the torque itself, holding included, so its limits are absolute at every angle.
4. Law: `law.step(x)` $`= \mathrm{clamp}\bigl(\tau_{op} - K(x - x_{op})\bigr)`$, the LQR about the point it was designed at, formed inside the law: it takes the angle and rate as the encoder reads them and returns the torque to write.
5. Deploy: `static constinit Law<lqr, float>::Dense law{lqr.as<float>()};` — the upright design, made
   by the compiler (`lqr = lqr_at(upright.operating_point)`, `upright = held_at(0.0)`), on dense members. In `setup()` the sketch reads the angle
   to hold, trims `held_at(angle)`, designs `lqr_at` its point on the MCU and, if both succeeded, assigns it
   (`law = redesign.as<float>()`), its point with it. `law.set_operating_point(op)` moves the point alone, the gain kept. A design made at start-up has no constants to fold, so it runs
   as `::Dense`, which takes any design of the same shape.

## SIL

The SIL integrates `pendulum_f` with RK4 at 1 ms and ticks the sketch's law, `law.step(x)`, at
$`T_s`$ through `sim::simulate_sampled`, for 5 s each:

1. **Upright, from a 30° tip**, the compile-time design. The motor's 8 N·m beat gravity's 4.9 N·m
   there, so the torque saturates for the first ticks and the pendulum never tips further than it
   started. The slower closed-loop pole, 0.980 a tick (2.0 /s), leaves about 0.3 mrad by 4 s:
   the band is 1 mrad from 4 s to 5 s.
2. **Held at 0.5 rad, from upright at rest**, the start-up redesign assigned to the same law. The
   model's equilibrium is exact there, so the torque comes to $`\tau_{op}`$; the slower pole, 0.981
   a tick (1.9 /s), leaves about 0.6 mrad of the move by 4 s: the bands are 2 mrad and 0.05 N·m
   (1 % of the holding torque) from 4 s to 5 s.

Both runs fail when the torque leaves $`\pm\tau_{max}`$.

3. **Upright's gains over a grid of angles**, 0 to 1 rad, each held with `set_operating_point` and released 0.1 rad past it. $`K`$ is 19.8 N·m/rad against gravity's 9.8 at most, so one linearization's gains hold every angle (within 1 mrad from 4 s to 5 s) until the torque ends: at release the motor has to beat $`m g \ell \sin(\theta + 0.1)`$, which passes 8 N·m at $`\theta = 0.85`$ rad. The SIL fails if an angle below that leaves the band, or one above it does not.

Tuning tip: raise $`Q_{11}`$ for tighter recovery; raise $`R`$ if the torque saturates.

---

## Files

| File | Role |
| ---- | ---- |
| [`pendulum_derivation.md`](pendulum_derivation.md) | This derivation |
| [`pendulum_controller.hpp`](pendulum_controller.hpp) | Nameplate, the model, the design at an operating point, the tick about it |
| [`pendulum_sketch.cpp`](pendulum_sketch.cpp) | Flashable sketch: the redesign at start-up, the state in, the torque out |
| [`pendulum_sil.cpp`](pendulum_sil.cpp) | The same model under the sketch's law, upright and held at 0.5 rad, checked and plotted |
| [`../cart_pole/`](../cart_pole/) | 4-state cart–pole design-is-deploy path |

Host plots: `examples/plots/control/pendulum_upright.html`, `pendulum_held.html`.

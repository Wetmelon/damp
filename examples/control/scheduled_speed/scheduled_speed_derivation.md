# Spindle speed PI scheduled on the measured speed: the model and the table

Teaching notes for [`scheduled_speed_controller.hpp`](scheduled_speed_controller.hpp) / [`scheduled_speed_sil.cpp`](scheduled_speed_sil.cpp).
Code numbers match the equations here.

A spindle's speed loop on a drive that weakens the motor's field above base speed, so the torque per amp falls with the speed. One SIMC design per speed of a table, `design::schedule`, deployed as `static constinit Law<speed_table, float> law;` and ticked with `law.set_schedule(|speed|)`, then `law.step(r, speed)`.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`J`$ | `J` | $`0.01`$ kg·m² | The rotor and the chuck |
| $`b`$ | `b` | $`0.0005`$ N·m·s/rad | Viscous friction |
| $`K_{t0}`$ | `Kt0` | $`0.5`$ N·m/A | Torque per amp up to base speed |
| $`\omega_b`$ | `w_base` | $`300`$ rad/s | Base speed: the drive weakens the field above it |
| $`\omega_{max}`$ | `w_max` | $`900`$ rad/s | Top speed, three times base speed |
| $`i_{max}`$ | `i_max` | $`20`$ A | The drive's current limit |
| $`T_s`$ | `Ts` | $`1`$ ms | Control period (1 kHz) |
| $`L`$ | `L` | $`2`$ ms | The current loop and the speed estimate, as a dead time |
| $`\theta`$ | | $`0.5`$ ms | $`T_s/2`$, the hold's half period, which the design adds to $`L`$ |
| $`\tau_c`$ | `tau_c` | $`8`$ ms | SIMC's closed-loop time constant, the same at every speed |

---

## Model

```math
J\dot\omega = K_t(\omega)\,i(t - L) - b\,\omega, \qquad
K_t(\omega) = \begin{cases} K_{t0} & |\omega| \le \omega_b \\ K_{t0}\,\omega_b / |\omega| & |\omega| > \omega_b \end{cases}
```

Above base speed the drive holds the voltage at its limit by weakening the flux as $`1/\omega`$, and the torque per amp falls with it: at top speed it is a third of base speed's. The SIL integrates this model.

About a steady speed $`\omega_0`$ the loop sees a first-order plant from the current to the speed. Its input gain is $`K_t(\omega_0)/J`$. Above base speed the torque also falls as the speed rises, $`\partial (K_t i)/\partial\omega = -K_t i_0/\omega_0 = -b`$ at rest, which adds $`b`$ to the damping:

```math
P_{\omega_0}(s) = \frac{K\,e^{-Ls}}{\tau s + 1}, \qquad
K = \frac{K_t(\omega_0)}{d}, \quad \tau = \frac{J}{d}, \quad
d = \begin{cases} b & |\omega_0| \le \omega_b \\ 2b & |\omega_0| > \omega_b \end{cases}
```

`plant_at(w)` is that `design::FOPDT`. $`\tau`$ is 20 s or 10 s: at the loop's 10 ms time scale the plant is an integrator, $`K_t(\omega_0)/(Js)`$, whose gain falls threefold from base to top speed.

---

## The table

`speed_pi_at(w)` is `design::pid` on `plant_at(w)` at `Ts` with `design::SIMC{.tau_c = tau_c}` and `design::ActuatorLimits{.lower = -i_max, .upper = i_max}`:

```math
K_p = \frac{\tau}{K(\tau_c + L + \theta)} = \frac{J}{K_t(\omega_0)(\tau_c + L + \theta)}, \qquad
T_i = \min\bigl(\tau,\; 4(\tau_c + L + \theta)\bigr) = 42\text{ ms}
```

| Speed [rad/s] | $`K_t`$ [N·m/A] | $`K_p`$ [A per rad/s] | $`K_i`$ [A/rad] |
| ------------- | --------------- | --------------------- | --------------- |
| 0 | 0.5 | 1.905 | 45.4 |
| 300 | 0.5 | 1.905 | 45.4 |
| 600 | 0.25 | 3.810 | 90.7 |
| 900 | 0.167 | 5.714 | 136.1 |

`speed_table = design::schedule({0.0, w_base, 2.0 * w_base, w_max}, speed_pi_at)` calls the design at each speed and checks every point: each succeeded, the points increase, and the sample period and the current limit are the same at every point. A table that fails any of them does not compile as a `Law`.

$`K_p \propto 1/K_t(\omega_0)`$ is the drive's own rule, the speed loop's gain scaled by $`\omega/\omega_b`$ in field weakening: above base speed it is linear in the speed, so the table's linear interpolation between grid points is exact there. Below base speed the gains are flat.

`set_schedule(p)` interpolates the gains between the two grid points about $`p`$, and clamps $`p`$ to the grid. The PI's integral state is its I term, in amps, which a change of gains leaves where it is, so the command stays continuous as the gains move.

---

## SIL

[`scheduled_speed_sil.cpp`](scheduled_speed_sil.cpp) integrates the model with RK4 at 10 kHz under `sim::simulate_sampled`; every 1 ms the sketch's tick, `speed_tick(law, r, speed)`, reads the speed, and its current reaches the motor $`L`$ later, the simulation's `design::InputDelay<4>{L}`.

1. **A step of 1 rad/s at six speeds**, on and between the grid points, after the loop has settled at each. $`K_p \cdot 1`$ is at most 5.7 A, inside the current limit: the linear response. The spec is the base-speed design on its own speed: 11.2 ms from 10 % to 90 %, 16 % overshoot (SIMC's $`T_i = 4(\tau_c + L + \theta)`$ on an integrator). The SIL checks:

   | Law | Band |
   | --- | ---- |
   | The table, at every speed | rise within 20 % of the spec, overshoot within 5 points |
   | The base-speed design, above base speed | rise slower than the band: 17 to 30 ms, its gain a third short at top speed |
   | The top-speed design, at and below base speed | overshoot past the band: 33 %, three times the gain, the crossover into the delay's phase loss |

   The table holds 11.2 ms and 16 % at every speed.

2. **A ramp from standstill to top speed in 4 s**, the schedule following the measured speed across every grid point: 225 rad/s², 16 A at top speed with the friction. The SIL checks the speed follows the ramp within 1 rad/s (0.17), the current stays inside its limit, the speed holds top speed to 0.01 rad/s at the end, and there is no bump: the command's move in a tick where the schedule crosses a grid point is under 1.5 times its largest in the 10 ticks either side (0.95).

It fails `make` when any of those leaves its band.

---

## Deploy

```cpp
static constinit Law<speed_table, float> law; // the grid and its gains in flash, the gains in force in RAM
write_current(speed_tick(law, speed_target, read_speed())); // set_schedule(|speed|), then step
```

`Law<speed_table, float>::Tunable` holds the table as members, which `set_gains(table)` replaces at run time.

---

## Files

| File | Role |
| ---- | ---- |
| [`scheduled_speed_derivation.md`](scheduled_speed_derivation.md) | This note |
| [`scheduled_speed_controller.hpp`](scheduled_speed_controller.hpp) | The motor, its plant at each speed, the table, and the tick |
| [`scheduled_speed_sketch.cpp`](scheduled_speed_sketch.cpp) | Flashable sketch: the speed in, the current command out |
| [`scheduled_speed_sil.cpp`](scheduled_speed_sil.cpp) | The motor under the sketch's tick across its speed range, checked |
| [`scheduled_speed_report.cpp`](scheduled_speed_report.cpp) | The design report: the loop's poles and margins at each speed of the table, 62° of phase margin and 15.9 dB at all four |

Related examples: [`../pid/`](../pid/) (one SIMC PI per hardware variant), [`../servo_cascade/`](../servo_cascade/). The design note: [`docs/design/gain_scheduling.md`](../../../docs/design/gain_scheduling.md).

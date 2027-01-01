# Level of a conical tank by an MPC scheduled on the level: the model and the table

Teaching notes for [`scheduled_mpc_controller.hpp`](scheduled_mpc_controller.hpp) / [`scheduled_mpc_sil.cpp`](scheduled_mpc_sil.cpp).
Code numbers match the equations here.

A cone on its tip is filled through a valve and drains through an orifice. The surface grows with the level, so the same inflow raises a high level far more slowly than a low one. One `design::mpc` per level of a table, `design::schedule`, deployed as `static constinit Law<level_table, float> law;` and ticked with `law.set_schedule(level)`, then `law.step(level_ref, level)`.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`s`$ | `slope` | $`0.4`$ m/m | The cone's radius per height |
| $`c`$ | `drain` | $`0.02`$ m³/s per √m | The orifice |
| $`q_{max}`$ | `inflow_max` | $`0.06`$ m³/s | The valve fully open |
| $`\dot q_{max}`$ | `inflow_slew` | $`0.005`$ m³/s² | The valve's rate: its stroke takes 12 s |
| $`T_s`$ | `Ts` | $`1`$ s | Control period |

---

## Model

```math
\dot h = \frac{q - c\sqrt{h}}{\pi s^2 h^2}
```

The level $`h_0`$ rests under the inflow $`q_0 = c\sqrt{h_0}`$, `rest_at(h)`. The model linearized there, by `design::linearize`, is a first-order lag with

```math
B = \frac{1}{\pi s^2 h_0^2}, \qquad \tau = \frac{2\sqrt{h_0}}{c\,B}
```

| Level [m] | $`q_0`$ [l/s] | $`B`$ [m/s per m³/s] | $`\tau`$ [s] |
| --------- | ------------- | -------------------- | ------------ |
| 0.5 | 14.1 | 7.96 | 8.9 |
| 0.8 | 17.9 | 3.11 | 28.8 |
| 1.3 | 22.8 | 1.18 | 96.9 |
| 2.0 | 28.3 | 0.50 | 284 |

From the top of the table to the bottom the gain $`B`$ grows sixteenfold.

---

## The table

`level_mpc_at(h)` is `design::mpc<20, 4>` on the linearization at $`h`$. The valve's travel and rate are the plan's limits. A Kalman filter estimates a load on the inflow (`InputDisturbance`), so the level is held without offset, also where the linearization is not exact.

Each design is about its own point, and works in absolute units. The points, the weights' effect on each loop, and the filters differ from design to design. The limits and the period are the same, as the table requires.

The law runs the design of the grid point nearest the level. It switches at 0.65, 1.05, and 1.65 m, 30 mm past them in either direction (`SwitchHysteresis`), which is more than the waves on the reading. On a switch the input applied and the limits stay, so the next move starts from where the valve is. The estimate of the load moves onto the next design's model, so a level at rest stays there.

---

## SIL

[`scheduled_mpc_sil.cpp`](scheduled_mpc_sil.cpp) integrates the tank with RK4 at 10 Hz under `sim::simulate_sampled`, and calls the sketch's tick, `level_tick`, every second.

1. **A step of 20 mm at seven levels**, on and between the grid points, against the lowest and the highest grid point's design alone:

   | Law | Result | Checked |
   | --- | ------ | ------- |
   | The table, at every level | overshoot up to 17 %, settled within 42 s | under 20 %, within 60 s, and held to 0.1 mm |
   | The design at 0.5 m, from 1 m up | overshoot from 37 % to 64 % | over 30 % |
   | The design at 2 m, at 0.8 m and below | the valve swings at its rate limit, and the level is 10 mm or more off at the end | over 0.5 mm off |

   The design at 2 m plans on a sixteenth of the gain that the tank has at 0.5 m.

2. **From 0.5 to 2 m and back**, with a stop at the first boundary and waves of 4 mm on the reading. The SIL checks that the design switches 6 times, once each way at each boundary (with no margin it switches 128 times), that the inflow stays inside its travel, that it moves by at most 5 l/s in every tick, the switches included, and that the level is held at the end.

It fails `make` when any of those leaves its band.

---

## Deploy

```cpp
static constinit Law<level_table, float> law; // the four designs' QPs in flash, the one in force in RAM
write_inflow(level_tick(law, level_target, read_level())); // set_schedule(level), then step
```

---

## Files

| File | Role |
| ---- | ---- |
| [`scheduled_mpc_derivation.md`](scheduled_mpc_derivation.md) | This note |
| [`scheduled_mpc_controller.hpp`](scheduled_mpc_controller.hpp) | The tank, its linearization, the table, and the tick |
| [`scheduled_mpc_sketch.cpp`](scheduled_mpc_sketch.cpp) | Flashable sketch: the level in, the inflow out |
| [`scheduled_mpc_sil.cpp`](scheduled_mpc_sil.cpp) | The tank under the sketch's tick over its range, checked |

Related examples: [`../scheduled_speed/`](../scheduled_speed/) (a PI's gains interpolated over the speed), [`../heater_mpc/`](../heater_mpc/) (one MPC with a dead time). The design note: [`docs/design/gain_scheduling.md`](../../../docs/design/gain_scheduling.md#a-table-of-mpc-designs).

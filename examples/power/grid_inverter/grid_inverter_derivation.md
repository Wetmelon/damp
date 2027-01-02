# Three-level grid inverter — model note

Teaching notes for [`grid_inverter_controller.hpp`](grid_inverter_controller.hpp) and [`grid_inverter_sil.cpp`](grid_inverter_sil.cpp): a three-phase T-type inverter that puts a current into the grid.

[`control/grid_sync`](../../control/grid_sync/) has the same PLL and the same loop on each axis, on an ideal bridge that makes any voltage it is asked for. Its [note](../../control/grid_sync/grid_sync_derivation.md) derives the plant in the grid's frame, the coupling of the axes, and the angle that a command acts at. This one goes on from the voltage to the switches.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Bus $`V_{dc}`$, split by two capacitors of 1 mF | `kVdc` | 800 V |
| Grid | `kGridHz` | 400 V between phases (325 V peak to neutral), 50 Hz |
| Filter inductance $`L`$ and resistance $`R`$ | `kL`, `kR` | 2 mH, 50 mΩ a phase |
| Largest current, peak | `kAmps` | 40 A |
| PWM and sample period $`T_s`$ | `kTs` | 50 µs (20 kHz) |
| Dead time $`T_d`$ | `kLegs.dead_time` | 1 µs |
| Junction to case | `kNetwork` | 0.3 K/W at 5 ms, and 0.5 K/W at 50 ms |

---

## Three levels

A T-type leg ties its output to the positive rail (P), to the midpoint of the bus (O), or to the negative rail (N), and in a period uses O and one rail. So it switches half the bus, which halves the ripple and the switching loss of a two-level leg. `power::ThreeLevelLegs<3>` gives two duties for each leg, and `power::modulation_zero_sequence` adds the voltage common to the three that lets a phase reach $`V_{dc}/\sqrt 3`$, 462 V.

The loops command a voltage in the grid's frame. What the legs apply comes back from `pwm.v_sat` through the same transforms, and goes to each loop's `back_calculate`, so that neither winds up on a bus too low for the grid.

## The midpoint

In O a leg takes its current from between the two capacitors. Over a cycle these currents nearly cancel, but a load on one half of the bus does not, and the current loops do not put it right: they take the midpoint's error out of the currents, not out of the midpoint. `NeutralPointBalance{.gain = 2}` adds an offset to all three legs that moves the currents from O to a rail or back.

The simulated bus starts 20 V off, with an auxiliary supply that draws 0.5 A from the lower half:

- Without a current into the grid the offset has nothing to move, and the midpoint goes on down, to −36 V after 0.1 s.
- With 10 A it is back to −5 V after 0.1 s, and with 30 A to −2 V. What is left is what a gain of 2 needs to carry the 0.5 A.
- Without the balancing it is 69 V off at the end and still going, and the switches of one half then block 469 V in place of 400 V.

A reactive current moves the midpoint at three times the grid's frequency, ±5 V at 20 A. That ripple is the topology's, and the capacitors are sized for it.

## The dead time

Between two switches of a leg the gate driver waits 1 µs, and for that time the sign of the current chooses the level. Averaged over a period the leg loses

```math
\Delta v = \frac{V_{dc}}{2}\,\frac{T_d}{T_s}\,\mathrm{sign}(i) = 8\ \text{V}\cdot\mathrm{sign}(i),
```

a square wave at the grid's frequency, so mostly a fifth and a seventh harmonic of the current. `DeadTime` gives the duty back by the measured current's sign. Within the ripple, ±1.5 A, the sign is not known, and the correction goes through 0 on a ramp.

The same run with and without it, each period's average:

| Distortion of a phase's current | at 10 A | at 30 A |
| ------------------------------- | ------- | ------- |
| Corrected | 1.24 % | 0.25 % |
| Not corrected | 2.08 % | 0.71 % |

`grid_inverter_dead_time.html` shows what is left at 10 A, around each crossing of a phase's current.

## The junction's temperature

No sensor reads a junction. `thermal::JunctionEstimator` adds to the case's reading the rise that the losses make in the module's thermal network:

```math
P = I_{rms}^2\,R_{on}\,(1 + \alpha\,(T_j - 25)) + f\,E_{sw}\,\frac{V_{dc}/2}{400\ \text{V}}\,\frac{I_{rms}}{30\ \text{A}}.
```

At 30 A that is 42 W in a leg, and 33 K over the case. The switches turn off half the bus, so the estimator is given $`V_{dc}/2`$. `thermal::Derating` turns the estimate into a share of the largest current: all of it up to 125 °C, and none at 150 °C.

In the SIL the fan stops, and the case goes from 80 to 115 °C, in 0.1 s where a heatsink takes minutes. The current comes down to 21.6 A, where the junction holds at 139 °C. The simulated module loses 10 % more than the model says, and the estimate is then 5 K low at most. Leave room for that between the window's end and what the switches stand.

---

## The SIL

The circuit is integrated from one edge of the PWM to the next (`sim::simulate_pwm_period`), the grid at 50.1 Hz. In the dead time a leg follows the sign of its current: of the pair at the midpoint, S2 takes a current out of the leg and S3 one into it, and where that switch is off the diode of a rail's switch takes the current. Each period samples at its start, through a 12-bit ADC, and runs the duties that the tick before gave.

| Time | Event |
| ---- | ----- |
| 0 | No current asked, the midpoint 20 V low |
| 0.1 s and 0.2 s | 10 A, then 30 A of active current |
| 0.3 to 0.4 s | 20 A of reactive current as well |
| 0.4 s | The fan stops |
| 0.8 s | End |

The bus is stiff: the source that feeds it holds its voltage. An inverter that holds the bus itself has a loop around the active current, as the bus loop of [`power/totem_pole_pfc`](../totem_pole_pfc/) has, without its notch.

## NPC and ANPC

An NPC and an ANPC leg take the same two duties. Only the switches they drive differ, and `three_level.hpp` has the table. In the SIL, `leg_level` is the T-type's.

## Files

| File | What it holds |
| ---- | ------------- |
| `inc/damp/power/three_level.hpp`, `inc/damp/power/dead_time.hpp` | `ThreeLevelLegs`, `NeutralPointBalance`, `DeadTime` |
| `inc/damp/thermal/` | `foster_network`, `JunctionEstimator`, `Derating` |
| `inc/damp/filters/pll.hpp`, `inc/damp/design/pid_design.hpp` | `design::pll`, `design::pid` |
| `inc/damp/simulation/pwm_period.hpp` | `sim::simulate_pwm_period` |

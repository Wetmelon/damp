# Servo drive — model note

Teaching notes for [`servo_drive_controller.hpp`](servo_drive_controller.hpp) and [`servo_drive_sil.cpp`](servo_drive_sil.cpp): a synchronous motor with an encoder that goes where a host sends it, from the target to the duties of the inverter's legs.

[`motor/foc`](../foc/) has the current loops alone, and its [note](../foc/foc_derivation.md) derives them. [`control/servo_cascade`](../../control/servo_cascade/) designs a position law on a closed current loop, for a DC motor and without a planned move. This example puts the loops, the move, and the field weakening into one tick, and runs it on switched legs.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Resistance, $`L_d`$, and $`L_q`$ of a phase | `kMotor` | 0.12 Ω, 0.14 mH, and 0.20 mH |
| Magnets' flux linkage $`\lambda`$, and pole pairs $`p`$ | `kMotor` | 10.5 mWb, and 4 |
| Inertia $`J`$ of the rotor and the load | `kMotor.J` | 2·10⁻⁴ kg·m² |
| Bus, and the largest current, peak of a phase | `kVdc`, `kAmps` | 48 V, and 25 A |
| Encoder, absolute on a turn | `kCount` | 14 bits: 6.1·10⁻⁵ turns (0.022°) |
| PWM period, and the current loops' | `kTs` | 50 µs (20 kHz) |
| Position law's period | `kTsPosition` | 500 µs (2 kHz) |

---

## The tick

Every PWM period samples the currents and the encoder, and gives the duties of the next period. Every 10th period runs the position law first:

1. The plan moves on by a period. It gives a position, a speed, and an acceleration.
2. The position law turns the distance from the plan into a torque, with the torque that the acceleration needs ahead of it.
3. `current_reference(torque, speed, limit)` of the motor's model gives the currents $`i_d`$ and $`i_q`$ that make the torque.
4. The current loops hold those currents, and the inverter turns their voltage into duties.

## The position law

The plant is the inertia alone, `motor::RigidLoad`, with the position in turns and the torque as its input:

```math
2\pi J\,\ddot x = T + d .
```

The torque comes late. The timer loads the duties a period after the sample, and the current loop takes $`1/\omega_{bw}`$ to follow, 103 µs at its 9700 rad/s. Both together are `kLag`, 153 µs, which the design takes as an `InputDelay`. The sample and hold of the 500 µs is in every design of Damp, and is not part of it.

$`d`$ is the torque that the model leaves out: the load, the friction, and the error of the inertia. The law's filter estimates it from the encoder, and the law takes it off its command. That brings the shaft back to its target under a steady load, as an integrator would. The loop has a phase margin of 45°, a gain margin of 10.1 dB, and a crossover of 423 rad/s.

The plan's torque goes ahead by `kLag` too: it is the one that the plan needs when the torque arrives.

## The position over many turns

In `float` a position of 100 turns moves in steps of 7.6·10⁻⁶ turns, and of 10⁵ turns in steps of 1/128. So nothing in the drive holds the position as a `float` but the distance from the last one. `shaft_` is a `MultiTurn`, which counts in steps of 2⁻³² turns. The filter measures from it, and after each tick `motor::take_position` moves what the filter found into it. The plan starts from `origin_`, a `MultiTurn` too.

## A new target on the way

`move_to(target)` plans from the state of the last plan, its speed and its acceleration included, with the same `design::trajectory` that plans a move from rest. So the host may send a target at any time. In the SIL one comes at 110 turns/s, 8 turns past the new target. The plan brakes, turns back, and stops on it, inside the same limits.

## The speed past the bus

At 110 turns/s the magnets alone make

```math
\omega_e\lambda = 2\pi \cdot 4 \cdot 110 \cdot 0.0105 = 29.0\ \text{V},
```

and the inverter gives $`48/\sqrt 3 = 27.7`$ V. `current_reference` makes $`i_d`$ negative there, which takes $`L_d i_d`$ off the magnets' flux. It plans with 93 % of the voltage, and the current loops have the rest. At the end of the acceleration, where the torque and the speed are both high, $`i_d`$ goes down to −17 A, and at a steady 110 turns/s it is −10 A.

Where the limits leave less torque than the law asked for, `back_calculate` tells the law what it got, so the filter does not take the rest for a load.

---

## What the SIL shows

The simulated motor has 15 % more inertia than the design's, a viscous friction, and 0.03 N·m of dry friction. Its legs have 300 ns of dead time, in which a leg follows the sign of its current.

| | |
| --- | --- |
| Off the plan while it moves | 0.00037 turns (0.13°) at most |
| On the target, to two counts of the encoder | at 702 ms, where the plan ends at 694 ms |
| A load of 0.6 N·m at standstill | 0.0015 turns (0.56°) off at most, and back after 22 ms |
| The same load, as the drive estimates it | 0.60 N·m |

The ripple of $`i_q`$ is the encoder's: one of its steps, seen over 500 µs, is 0.12 turns/s. The filter takes most of it out. A finer encoder, or a smaller noise `.Q` in the filter and a slower loop with it, takes out more.

# CoreXY printer: the least-time lap, on belts that stretch

A CoreXY machine moves its head in the plane with two motors that stand still, each on a long belt. This one prints a vase, 30 laps of one wall, as fast as its motors allow. The belts are springs, so a head that starts and stops hard swings on them, and the wall shows it. Numbers match [`corexy_controller.hpp`](corexy_controller.hpp).

The SIL writes `plots/motion/corexy_3d.html`, a 3D animation of two machines that print the vase side by side: one with the firmware's laws, and one on plain steppers. Each wall is colored by how far the nozzle was off its path.

## The machine

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`m_h`$ | `kHead` | $`1`$ kg | The head, which moves along x and y |
| $`m_b`$ | `kBeam` | $`1.5`$ kg | The beam it rides on, which moves along y alone |
| $`m_r`$ | `kRotor` | $`0.3`$ kg | Each motor's rotor and pulley, as the belt feels them: $`J/r^2`$ |
| $`k`$, $`c`$ | `kBelt`, `kBeltDamping` | $`24`$ kN/m, $`20`$ N·s/m | Each belt |
| | `kForceMax` | $`80`$ N | Each motor's force at the belt |
| $`T_s`$ | `kTs` | $`1`$ ms | Control period |

With the motors' travel $`A`$ and $`B`$ as lengths of belt, the head of a stiff machine is at $`x = (A + B)/2`$ and $`y = (A - B)/2`$ (`kinematics::CoreXY`). Both motors turning alike move it along x, and turning against each other along y.

Two motors of one kind on two belts of one kind leave x and y apart. Along either axis there are two masses on one spring: the motors, $`2m_r`$, and what they move, $`m = m_h`$ along x and $`m = m_h + m_b`$ along y. With $`q`$ the motors' position along the axis and $`p`$ the head's:

```math
2m_r\,\ddot q = f - 2k(q - p) - 2c(\dot q - \dot p), \qquad m\,\ddot p = 2k(q - p) + 2c(\dot q - \dot p)
```

With the motors held, the head swings at $`\sqrt{2k/m}`$: 35 Hz along x and 22 Hz along y. At 14 m/s² the belts stretch by 0.3 mm along x and 0.7 mm along y.

## The lap

`design::topp` plans the lap in the least time that keeps each motor within 0.8 m/s and 14 m/s². The limits are the motors' and not the head's, so the head may go faster in the directions where both motors share the work. The wall is given by the angle round it, not by its length, which `design::topp` does not mind: its limits are on the motors alone.

The plan is made at compile time on 192 points, 4.6 kB of flash, and every lap plays it. The vase is widest in the middle: `waist` scales each lap about the vase's axis by 1 or less, so no lap asks more of a motor than the plan does. The nozzle climbs along the lap, and each lap starts and ends at rest.

The least time takes an acceleration that steps, as `design::topp` has no jerk limit, and the steps set the head swinging. On steppers, which turn exactly as planned, nothing stops it.

## The laws

Each axis has an LQG, one design call in `axis_law`:

- **The reading** is the motors' position, from their encoders. Nothing measures the head. The filter finds it from the motors, which the swinging head pulls on.
- **The cost** is on the head's position and speed, and not on the motors', which the law moves to hold the head still.
- **The friction** of the motors is an `InputDisturbance`. Without it, the filter would take the friction for a stretched belt, and place the head wrong.
- **The plan** goes in with `step(y_ref, x_ref, u_ref, y)`. The head needs the force $`m\ddot p`$, which stretches the belts by $`m\ddot p/2k`$, so the motors lead it by that much, and the motors' own inertia takes $`2m_r\ddot p`$ more.
- **The limit**: a motor gives half of what the two axes ask for together. With either axis held to one motor's force, neither motor is asked for more than it has.

Both laws and the lap take 7.5 kB of flash and 84 bytes of RAM on a Cortex-M7, with g++ 14 at `-O2`.

## What the SIL checks

The simulated belts are 10 % softer and the head 10 % heavier than the model. The motors have 2.5 N of friction each, and the rails 1 N and 2 N.

| | rms off the path | worst |
| --- | --- | --- |
| An LQG on each axis | 0.09 mm | 0.36 mm |
| Steppers, no feedback | 0.46 mm | 1.7 mm |

- The lap keeps both motors within their limits, and has one of them within a tenth of a limit for more than 90 % of the time.
- The laws keep the nozzle within 0.4 mm, and 0.12 mm rms, and at least three times closer than the steppers do.
- No motor is asked for more than 80 N.

A machine on steppers can also shape its path around the swing, which needs no encoder: see [`../input_shaper/`](../input_shaper/).

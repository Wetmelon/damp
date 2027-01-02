# Six-axis arm on a rail: who does the waves

A six-axis arm rides on a rail and lays a wavy bead of glue on a part 3 m long, more than the arm reaches from one place. The nozzle needs five coordinates, a point and a direction, and the machine has seven joints. Two are spare: the rail, and the nozzle's turn about itself. This example is about what to do with them. Numbers match [`arm_on_rail_controller.hpp`](arm_on_rail_controller.hpp).

The SIL writes `plots/motion/arm_on_rail_3d.html`, a 3D animation of two such machines that lay the same bead under the same limits. In front runs the firmware's plan. Behind, the rail follows the tool.

## The machine

| Joint | Speed | Acceleration |
| ----- | ----- | ------------ |
| The rail, ±1.8 m | 1.5 m/s | 2 m/s² |
| Base, shoulder, and elbow | 2.5, 2.5, and 3 rad/s | 12, 12, and 15 rad/s² |
| The wrist's three | 5, 5, and 6 rad/s | 40, 40, and 60 rad/s² |

`kinematics::mount(kRail, kSixAxis.chain)` makes one arm of the two. A joint slides along the z axis of the frame before it, so the arm's base frame has its z axis along the rail. `workshop(along, across, up)` writes a point in that frame.

## The bead

The bead goes along the part in ten waves of $`\lambda = 0.3`$ m (`kWave`), $`A = 0.08`$ m (`kHeight`) to each side:

```math
y(x) = A \sin\frac{2\pi x}{\lambda}
```

It is 4.54 m long. Glue comes out at an even rate, so the nozzle has to keep an even speed $`v`$ along it, 360 mm/s (`kSpeed`). Its speed along the rail is then not even: $`v`$ at the top of a wave, and $`v/\sqrt{1 + (2\pi A/\lambda)^2} = 0.51\,v`$ where it crosses the middle.

## Where the spare joints go

For each point of the bead, `SerialArm` finds the joints $`q`$ that solve

```math
\min_q \sum_i w_i\,(q_i - q_{ref,i})^2 \quad\text{s.t.}\quad \text{the nozzle is at its point, pointing down}, \quad q_{lower} \le q \le q_{upper}
```

The `Posture` holds $`q_{ref}`$ and $`w`$. Three choices of it:

- **None.** Each solve then takes the joints nearest the last ones. Nothing calls the spare joints back, and they drift: the way back along the bead gives other joints than the way out. `design::cartesian_move` solves the bead both ways, and refuses it.
- **One posture for the whole bead**, every weight 1. A meter of the rail then costs as much as a radian of a joint, which is cheap, so the rail does nearly all of the motion along the part, its changes of speed included. Those need up to 2 m/s², all that it has, and the whole bead has to slow down to 236 mm/s.
- **A posture that moves with the bead** (`JointsAt`), which the firmware uses. The rail's place goes evenly from −1.35 m to 1.35 m (`kRailTravel`) with the distance along the bead, and its weight of 1000 holds it there: 3 cm of the rail cost as much as 1 rad. The arm does the waves and the changes of speed, for which it has several times the acceleration, and the bead keeps its 360 mm/s.

The arm stays near `kWork`, with its elbow up and its wrist bent.

## The moves

| Move | Design | What it keeps |
| ---- | ------ | ------------- |
| To the bead, and home | `design::trajectory` between two sets of joints | Each joint's speed, acceleration, and jerk, and the seven start and arrive together |
| The bead | `design::cartesian_move` on 256 points | The nozzle on the bead at its speed, as an S-curve, and each joint's limits |

`begin()` plans them at start-up, as the inverse kinematics iterates. When a plan fails it returns false, and the sketch then sends nothing. The tick reads a position and a speed for each of the seven drives from the plans, and solves nothing.

## What the SIL checks

Each drive is a position loop of its own that lags: 5 Hz on the rail's rack, which carries the arm, and 20 Hz on the arm's gears.

| | The rail goes evenly | The rail follows the tool |
| --- | --- | --- |
| The speed along the bead | 360 mm/s | 236 mm/s |
| The time for it | 12.9 s | 19.8 s |
| The most the rail speeds up or brakes | 0.89 m/s², at the two ends | 1.99 m/s², on each wave |
| The nozzle off the bead, at most | 0.91 mm | 1.63 mm |

- The firmware's bead goes at the speed asked for, and the other one is more than 1.4 times slower.
- The nozzle stays within 2 mm of the bead. A soft drive is off by its acceleration over the square of its bandwidth, so a rail that goes evenly is the more accurate one too.
- With no posture the plan is refused.

The drives here know nothing of the arm's masses. For an arm whose joint torques are planned and corrected by a law, see [`../six_axis_arm/`](../six_axis_arm/).

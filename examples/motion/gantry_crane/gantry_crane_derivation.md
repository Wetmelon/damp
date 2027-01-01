# Gantry crane: a swing-free path with an LQR, and an MPC that takes only the target

A crane carries a load 8 m across while it hoists the load, which shortens the cable from 7 m to 4 m. The load swings on the cable, and the wind pushes it. Numbers match [`gantry_crane_controller.hpp`](gantry_crane_controller.hpp).

[`../input_shaper/`](../input_shaper/) stops the swing of the same kind of crane without a sensor on the load. Here the laws read the cable's angle, so they also stop a swing that the wind starts.

## The crane

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`L`$ | `kCables` | $`3.5`$ to $`7`$ m | The cable, from the trolley to the load |
| $`\zeta`$ | `kDamping` | $`0.01`$ | The swing's damping ratio |
| $`\tau`$ | `kDriveLag` | $`0.1`$ s | The trolley drive's speed loop |
| | `kSpeedMax`, `kAccelMax` | $`1`$ m/s, $`0.5`$ m/s² | The drive's speed and its ramp |
| | `kTrackEnd` | $`8.12`$ m | As far as the trolley should go |
| | `kAngleMax` | $`0.08`$ rad | The most the cable should lean in still air |
| $`T_s`$ | `kTs` | $`0.1`$ s | Control period |

With the trolley at $`p`$, its acceleration $`a = (u - \dot p)/\tau`$, the cable at an angle $`\theta`$ from vertical, and a wind that pushes the load at $`w`$ (its force over the load's mass):

```math
\ddot\theta = -\frac{g\sin\theta + (a - w)\cos\theta + 2\dot L\dot\theta}{L} - 2\zeta\omega\dot\theta, \qquad \omega = \sqrt{g/L}
```

The load is at $`z = p + L\sin\theta`$. The hoist pulls along the cable, so $`\ddot L`$ changes the cable's tension and not the swing. The SIL integrates this model. The designs take it linearized about $`\theta = 0`$ at a fixed length, `crane_at(L)`, and so leave out the hoist's term in $`\dot L`$ and the wind.

A swing takes 5.3 s on 7 m of cable and 4.0 s on 4 m. The load's mass does not matter.

## The planned path

Plan the load's path, not the trolley's. At small angles the load's acceleration comes from the cable's angle alone, $`\ddot z = -g\theta`$, whatever the cable's length does, but for the load's vertical acceleration. So the whole state follows from the path and its derivatives:

```math
\theta = -\frac{\ddot z}{g}, \qquad
p = z + \frac{L\ddot z}{g}, \qquad
\dot p = \dot z + \frac{L\dddot z + \dot L\ddot z}{g}, \qquad
a = \ddot z + \frac{L z^{(4)} + 2\dot L\dddot z + \ddot L\ddot z}{g}, \qquad
u = \dot p + \tau a
```

A path that ends at rest, with its derivatives at 0, ends with the cable vertical and still. The trolley's acceleration takes the path's fourth derivative, so the path has to be continuous up to that one. `LoadMove` joins two polynomials of degree 9, each `design::trajectory` with five values at its ends, by a cruise: 4 s to reach 0.9 m/s, the cruise, and 4 s to stop, 12.9 s in all. The drive's ramp peaks at 0.47 m/s².

$`\dot L`$ and $`\ddot L`$ are in the plan, so the hoist is no disturbance to it. The plan leaves out the load's vertical acceleration, up to 3 % of $`g`$ here. Run alone in the SIL, it leaves 0.6 cm of swing, which the LQR takes out.

`design::state_feedback` tracks the path: `law.step(x_ref, u_ref, y)`, with its gains interpolated over the cable's length.

## The MPC

The MPC gets the target and no path: `law.step(target, y)`. Its cost is on the load's distance from the target, and its limits are the drive's speed and ramp, the track, and the cable's angle. A move that leaves no swing is then the cheapest one it finds. A new target is a new argument on any tick.

- It plans 2.4 s ahead in 8 moves (`HoldSteps`), about half a swing.
- `design::schedule` runs the design of the nearest of the three cable lengths. It switches at 6 m and 4.25 m, 0.1 m past them.
- Shortening the cable makes a swing grow, by the term $`2\dot L\dot\theta`$, and a design at a fixed length does not see that coming. It plans to 0.064 rad, so that the cable leans by less than 0.08 rad.
- The limits on the track and on the angle are soft, as a gust can pass them whatever the trolley does.

## The filter

Both laws estimate the state from two encoders, on the trolley and the hoist, and a sensor of the cable's angle. `crane_reading` turns them into the reading $`[p,\ z]`$. `design::kalman` designs the filter's gain once per cable length, and both laws take it as an `ObserverGain`.

Each design is a constant of its own (`kFilter<I>`, `kTargetMpc<I>`), and the tables collect them. A table that designs its points itself takes more than clang's default constexpr budget.

## What the SIL shows

[`gantry_crane_sil.cpp`](gantry_crane_sil.cpp) does the job four ways, with 0.5 mm of noise on the trolley's position and 1 mrad on the angle. The gust pushes with 5 % of the load's weight from 9 s to 11 s, as the trolley slows down. The load is there once it stays within 5 cm of the target.

| | Still air: there at | Gust: there at | Gust: off after 30 s | Gust: trolley goes to | Gust: cable leans |
| --- | --- | --- | --- | --- | --- |
| S-curve | never | never | 34 cm | 8.00 m | 191 mrad |
| S-curve and an EI shaper | 13.2 s | never | 29 cm | 8.00 m | 120 mrad |
| Planned path and LQR | 11.6 s | 15.4 s | 0.1 cm | 8.17 m | 132 mrad |
| Target and MPC | 12.0 s | 14.2 s | 0.1 cm | 8.12 m | 90 mrad |

- To catch the load in the gust, the LQR runs the trolley 5 cm past the end of the track. The MPC stops at the end.
- In still air the planned path is the calmest of the fast moves: the cable leans by 49 mrad, against 76 under the MPC, which goes to its limit to save time.
- With its target moved back to 3 m at 5 s, the MPC has the load there at 13.2 s.

The SIL returns nonzero when a result leaves its band. Plots: `examples/plots/motion/gantry_crane.html`, and the four cranes side by side in the gust, animated, in `examples/plots/motion/gantry_crane_3d.html`.

## Files

| File | Role |
| ---- | ---- |
| [`gantry_crane_controller.hpp`](gantry_crane_controller.hpp) | The crane, the planned path, and the two laws |
| [`gantry_crane_sketch.cpp`](gantry_crane_sketch.cpp) | Flashable sketch of the MPC: the target and the sensors in, the drive's speed out |
| [`gantry_crane_sil.cpp`](gantry_crane_sil.cpp) | The four runs, checked |

The planned path rests on differential flatness: "Flatness and defect of non-linear systems: introductory theory and examples" (Fliess, Lévine, Martin & Rouchon, 1995), whose examples include this crane.

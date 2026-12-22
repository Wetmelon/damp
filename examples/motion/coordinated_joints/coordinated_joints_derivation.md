# Five-bar dispenser: two motors on one line

A five-bar linkage moves a tool in the plane with two motors. It goes from its park to the start of a line, then draws the line. Numbers match [`coordinated_joints_controller.hpp`](coordinated_joints_controller.hpp).

Each motor is held to 4 rad/s and 40 rad/s², and to 2000 rad/s³ on the way to the line.

## To the line: arrive together

The tool's path does not matter here, so each motor gets its own S-curve, `design::scurve`. The left motor has less to turn and would finish first, after $`T_1 = 0.25\,\mathrm{s}`$ against $`T_2 = 0.38\,\mathrm{s}`$. `TrajectoryBank` plays the shorter move slower, at $`k = T_1/T_2`$ of its speed:

```math
q_1(t) = q_1^\star(kt), \qquad \dot q_1 = k\,\dot q_1^\star, \qquad \ddot q_1 = k^2\,\ddot q_1^\star
```

As $`k \le 1`$, the limits still hold, and both motors start and stop together.

## Along the line: the least time

Now the tool has to stay on the line, so both motors follow one path coordinate $`s`$ with $`q(s)`$ from the inverse kinematics:

```math
\dot q = q'\dot s, \qquad \ddot q = q'\ddot s + q''\dot s^2
```

`design::topp` finds the fastest $`\dot s`$ that keeps both motors within their limits. It calls the inverse kinematics while planning, at 64 points along the line and between them, and the firmware plays the result. In the least time some motor is always at a limit, which the SIL checks.

The acceleration steps where the limit in charge changes, as `design::topp` does not limit the jerk. For a flexible machine, `design::cartesian_move` keeps an S-curve along the path, under limits of its own for the tool, and is slower.

## Compile time

Both moves are `constexpr`. The five-bar's inverse is in closed form, so planning the line fits clang's default budget. A `SerialArm`'s inverse iterates, and a line planned on it does not: plan that one at start-up.

The line's plan is 1.6 kB in float, for 64 points of two motors. `Law<kDraw, float>` keeps it in flash, with 8 bytes of RAM for its clock. The two S-curves to the line's start are in RAM, 0.6 kB, as `TrajectoryBank` plays axes of one type.

## What the SIL shows

- Both motors reach the line on the same tick, at 0.383 s.
- The 304 mm line takes 0.42 s, with a motor at a limit on every tick.
- The tool stays within 1 µm of the line.
- No motor passes a limit, and no position jumps between the two moves.

The SIL returns nonzero when a result leaves its band. Plot: `examples/plots/motion/coordinated_joints.html`.

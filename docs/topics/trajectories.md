A trajectory is a setpoint that moves within the limits of its axis. A planned move is a design, made at compile time or at start-up, and [`Trajectory`](runtime.Trajectory.html) plays it on a clock: `step(dt)` returns the position, velocity, acceleration, and jerk, the first for the law's reference and the rest for its feedforward. [`Law<kMove, float>`](runtime.Law.html) of a `constexpr` move plays it from flash, with only its clock in RAM.

[`design::trajectory`](design.trajectory.html) plans a move from a [`StartBoundary`](spec.StartBoundary.html) to an [`EndBoundary`](spec.EndBoundary.html), and what else you give picks the kind of move. Limits give the least time: a [`VelocityLimit`](option.VelocityLimit.html) and an [`AccelerationLimit`](option.AccelerationLimit.html) make it trapezoidal, and a [`JerkLimit`](option.JerkLimit.html) makes it an S-curve, which excites a flexible machine less. [`Times`](option.Times.html) of your own give the smoothest curve instead: `Times{0.8}` a polynomial that arrives at 0.8 s, and with [`Waypoints`](option.Waypoints.html), a time for each and then the end's, a spline through them.

To go through a list of points under limits, give them as `Waypoints` and no times. The tool goes from one to the next in straight lines, as fast as its limits allow, and stops at each corner. A [`CornerRadius`](option.CornerRadius.html) rounds the corners off, as the zones of an industrial robot do, and it passes them without a stop. The plan looks ahead over the whole list, so many short lines do not slow it down, and it brakes in time for a sharp corner after them.

For several axes, give each position as a `ColVec`. Which space you plan in decides what is straight:

| | A robot calls it | Here |
| --- | --- | --- |
| The joints start and finish together, wherever the tool goes | MoveJ | [`design::trajectory`](design.trajectory.html), one entry per joint, with a limit for each |
| The tool goes in a straight line, whatever the joints have to do | MoveL | [`design::cartesian_move`](design.cartesian_move.html) or [`design::topp`](design.topp.html), through your inverse kinematics |

On a gantry the two are the same, and a limit that is a number is then the tool's own, along the line.

To move a tool along a path under joint limits, give your inverse kinematics to [`design::topp`](design.topp.html), the least time, or to [`design::cartesian_move`](design.cartesian_move.html), which keeps an S-curve along the path. Both keep each joint within its [`JointLimits`](option.JointLimits.html), and call the inverse kinematics while planning only. Both refuse a path on which a joint jumps, such as an angle of yours that wraps at ±180°: add or take whole turns to keep it near the one before it. For an arm, give them `arm.follow(q_now)` of a [`SerialArm`](runtime.SerialArm.html), which does that and starts each solve from the last. An arm with spare joints, such as one on a rail, also needs a [`Posture`](block.arm-posture.html) there, `arm.follow(q_now, posture)`. On a planar machine, a `LinearPath` between two `Vec2` points gives your inverse kinematics a `Vec2`. With an inverse in closed form, such as `FiveBar`'s, the move can be `constexpr`. `SerialArm`'s iterates, and a move on it is past the compilers' default limits, g++'s at 32 points and clang's at 4: plan it at start-up, or raise the limit.

To weld, glue, or cut along a curve, describe the curve and the side of it that the tool is on, and a `ToolPath` holds the tool perpendicular to it:

```cpp
const auto seam = [](double u) { return Vec3<double>{…}; }; // the curve, as u goes from 0 to 1
const trajectory::ToolPath weld{seam, Vec3<double>{0.0, 0.0, 1.0}}; // from above
const auto move = design::cartesian_move<128>(weld, arm.follow(q_now), weld.length(), kSpeed, kAccel, kJerk, kJoints);
```

It goes along the curve at the speed you give, however you wrote the curve. The side can also be a function of the point, for a torch that leans out of a corner, as the [six-axis arm example](https://github.com/Wetmelon/damp/tree/main/examples/motion/six_axis_arm) does round two pipes. The tool's turn about itself is left to the arm.

When a new target comes while the axis moves, plan again from the state that it was commanded to last, `StartBoundary{ref}`, and give the move to `Trajectory::set_profile`. Under a jerk limit the position, velocity, and acceleration go on without a step. Several axes need a limit for each there, a `ColVec`: a limit that is a number keeps them on one line, which a new target is rarely on. To stop them, plan to the position they are at. When the target moves on every tick, [`JerkLimitedAxis`](runtime.JerkLimitedAxis.html) follows a velocity target tick by tick within the limits. [`CamFollower`](runtime.CamFollower.html) and [`ElectronicGear`](runtime.ElectronicGear.html) follow another axis. [`design::sample_rise_law`](design.sample_rise_law.html) samples a cam's whole cycle, a rise, a dwell, a return, and a dwell, for a [`design::periodic_spline`](design.periodic_spline.html).

For a machine that rings, [`design::input_shaper`](design.input_shaper.html) filters any command so that a lightly damped mode is left at rest, and deploys as its `Law`. [`design::fit_ring_down`](design.fit_ring_down.html) gives it that mode, from a record of the machine as it rings. A [`SnapLimit`](option.SnapLimit.html) is an extra for the few that need a smoother S-curve still, and it is not like the other limits: read its page first.

These headers are outside `control.hpp`. Include the one you use, `damp/trajectory/trajectory.hpp` for all of them, or `damp/motion_pack.hpp` with the kinematics.

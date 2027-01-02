# design::trajectory

Plans a move of one axis or of several, the simplest one that satisfies what you pass: limits give the least time, and a time of your own the smoothest curve.

Header <damp/trajectory/trajectory_design.hpp>, Category Trajectories

## Overview

A Trajectory plays it, or its Law.

## Example

```cpp
constexpr auto kMove = design::trajectory(
    design::StartBoundary{0.0}, design::EndBoundary{0.2}, design::VelocityLimit{0.5}, design::AccelerationLimit{2.0}, design::JerkLimit{40.0}
);

static constinit trajectory::Trajectory player{kMove.as<float>()};
const auto ref = player.step(dt); // each tick: the position, velocity, acceleration, and jerk to command
```

## Description

- `design::trajectory(start, end, opts...);`: Designs a move from one state to another, under limits in the least time, or in a time that you give.

```cpp
template<typename... S, typename... E, typename... Opts>
constexpr auto design::trajectory(const StartBoundary<S>& start,
                                  const EndBoundary<E>& end,
                                  const Opts&... opts);
```

The highest limit picks the profile:

| Limits | Move |
| --- | --- |
| `VelocityLimit`, `AccelerationLimit` | trapezoidal, whose acceleration steps |
| and a `JerkLimit` | an S-curve, whose acceleration ramps |
| and a `SnapLimit` | an S-curve smoothed further, which few machines need |

With Waypoints these limits give straight lines through the points, whose corners a `CornerRadius` rounds off.

With Times, what each end gives picks the curve: a position alone is a line, a velocity too a cubic, an acceleration too a quintic, which leaves and arrives smoothly, and a jerk too a septic. With Waypoints the same ends give a cubic or a quintic spline.

#### Several axes

Give each position as a `ColVec`. From rest to rest the move is a straight line, on which every axis starts and ends together. A limit that is a number is along that line, and one that is a `ColVec` holds each axis. For joints, that is a robot's MoveJ. A straight line of the tool through your inverse kinematics, a MoveL, is `design::cartesian_move` or `design::topp`.

#### Through a list of points

Under limits the tool goes in a straight line to each of the Waypoints, and with a `CornerRadius` it does not stop there:

```cpp
using Point = ColVec<2>; // [m]
const auto path = design::trajectory(
    design::StartBoundary{Point{0.0, 0.0}}, design::EndBoundary{Point{0.0, 0.2}}, design::Waypoints{Point{0.3, 0.0}, Point{0.3, 0.2}},
    design::CornerRadius{0.01}, design::VelocityLimit{0.5}, design::AccelerationLimit{2.0}, design::JerkLimit{40.0}
);
```

The limits are numbers, the tool's own along the path and round the corners, so every axis is in one unit. The move looks ahead over the whole list: it slows down in time for a corner that comes after several short lines.

#### A new target while the axis moves

Plan from the state that the player commanded last, and hand the move to it:

```cpp
if (!player.set_profile(design::trajectory(design::StartBoundary{ref}, design::EndBoundary{target}, kSpeed, kAccel, kJerk))) {
    // refused: the old move plays on
}
```

Under a `JerkLimit` the position, the velocity, and the acceleration go on without a step. Several axes that move toward another point than the new target need a `ColVec` limit, one for each, and then all arrive together, on a path that is not straight. Under limits along the line that call is refused, as no straight line leaves in another direction than the axes move in. To stop, give the position they are at as the target: they brake along the line they move on, and come back to it. Plan when the target changes, not on every tick: at a moving target, a move planned again on its way may miss it by rounding, and have to back up and come again.

In float on a Cortex-M4F an S-curve takes about 6,000 cycles to plan for one axis, and 9,200 at most in tests, 35 and 55 µs at 168 MHz: an estimate, from the instructions that it runs. The tick that plans pays for it. Where that is too long, plan in a slower task from the state that the axis will be commanded to some ticks from now, `player.eval(player.time() + (kAhead * dt))`, and hand the move over once those ticks have run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `start` | `StartBoundary<S>` | Where the move starts, and how fast: a position, under limits the velocity too, and with a `JerkLimit` the acceleration, that the axis has. One past a limit comes back under it first. |
| `end` | `EndBoundary<E>` | The target, inside the limits. Its velocity and acceleration are 0 where left out. |
| `opts` | `Opts...` | When: limits, or Times, and the Waypoints to go through, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits, for the least time

- `VelocityLimit`: Limits the velocity of a move, |v| ≤ max.
Read more about VelocityLimit →

- `AccelerationLimit`: Limits the acceleration of a move, |a| ≤ max, where it speeds up, and where it slows down unless a `DecelerationLimit` is there.
Read more about AccelerationLimit →

- `DecelerationLimit`: Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up.

#### On design::trajectory

The `AccelerationLimit`'s where left out.

Read more about DecelerationLimit →

- `JerkLimit`: Limits the jerk of a move, |j| ≤ max, which makes it an S-curve.
Read more about JerkLimit →

### Points on the way

- `Waypoints`: Lists the points that a move goes through between its two ends.

#### On design::trajectory

With Times, each passed at its own. Under limits, in straight lines from rest to rest, on two axes or more.

Read more about Waypoints →

- `CornerRadius`: Rounds the corners of a move through Waypoints, so that it passes them without a stop.

#### On design::trajectory

With Waypoints under limits alone.

Read more about CornerRadius →

### Or times of your own

- `Times`: Sets when a move passes each of its Waypoints and arrives at its end, in place of limits.
Read more about Times →

### Extra smoothing

- `SnapLimit`: Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps.
Read more about SnapLimit →

## Output arguments

The planned move, for a Trajectory to play. For one axis it is a `TrapezoidalResult`, a `ScurveResult`, a `SnapLimitedResult`, a `PolyTrajectoryResult`, or a `SplineResult`, and for several a `MoveGroupResult` of them. Through Waypoints under limits it is a `WaypointMoveResult`.

- `TrapezoidalResult`: Holds a planned trapezoidal move, its phases of constant acceleration, for a Trajectory to play.
Note

Compare with WPILib's ProfiledPIDController, which holds a trapezoidal profile and a PID controller in one class. Here they are two objects: a Trajectory's position is the setpoint of any law.

| Member | Meaning |
| --- | --- |
| `segments` | The phases that did not vanish, in order. |
| `count` | Segments in use. |
| `peak_velocity` | Between the ramp from the start and the ramp to the target, held through the cruise [LU/s], signed. |
| `accel_time` | Length of the ramp from the start velocity to the peak [s]. |
| `cruise_time` | Length of the cruise [s], 0 for a move too short to have one. |
| `decel_time` | Length of the ramp from the peak to the target velocity [s]. |
| `duration` | Length of the move [s]. |
| `start_position` | Start position [LU]. |
| `start_velocity` | Start velocity [LU/s]. |
| `end_position` | Target position [LU]. |
| `end_velocity` | Target velocity [LU/s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `eval(t);`: Returns the state at time t, held at the first or the last state outside [0, duration].

```cpp
constexpr TrajectoryState<T> eval(T t) const;
```

The acceleration is the running phase's, at t = 0 the first one's, and 0 outside the move. A failed design holds its start state. The phase is found by binary search over the phases' starts, at most 3 halvings.

- `as<U>();`: Converts the profile to another scalar type, to plan in double and run in float.

```cpp
template<typename U>
constexpr TrapezoidalResult<damp::remove_const_t<U>> as() const;
```

The result runs as `Trajectory`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A limit or a time that is not positive and finite, times that do not increase, an input that is not finite, two Waypoints at one place, a `CornerRadius` below 0, a target that the axis cannot reach or leave inside its limits, a start that speeds up or slows down under a `SnapLimit`, or, under limits along the line, a velocity or an acceleration that points off it. |
| `not_converged` | The phases end too far from the target, or a time is so short or so long that the scalar cannot hold the curve. |
| `singular` | The spline's system has no solution in the scalar. |

## Algorithm

A trapezoidal move's peak velocity comes in closed form, and an S-curve's from one equation, solved in a capped number of steps. For several axes at rest the line is one move of its length, under the least of the axes' limits over their shares of the line, and each axis is its share of it. For axes that move, each is planned on its own, and then again for the first time that all of them can take.

Through Waypoints under limits, a corner turns the velocity from one line's direction to the next at constant speed at its two ends, with an acceleration along the difference of the two: constant, or under a jerk limit a ramp up, a hold, and a ramp down. The time of that and the radius give the corner's greatest speed in closed form. One pass back from the end and one on from the start then lower the speeds that a line between two corners is too short for, and each line is a least-time move between the speeds at its ends. This is the fastest of the moves that turn so, and not of all moves within the radius.

## References

- "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §3 and §4
- "Jerk-limited Real-time Trajectory Generation with Arbitrary Target States" (Berscheid & Kröger, 2021), the S-curve's problem, and the times that the tests compare with
- "On-Line Planning of Time-Optimal, Jerk-Limited Trajectories" (Haschke, Weitnauer & Ritter, 2008), §III, one equation for the peak by which ramps hold their limit

## Examples

arm_on_rail

Six-axis arm on a rail that lays a wavy bead of glue, 3 m long: where its spare joints go, and its moves, as the firmware deploys them

coordinated_joints

Five-bar dispenser: two motors that arrive together, then draw a straight line in the least time, as the firmware deploys them

flight_simulator

Flight simulator on a Stewart platform: what the pilot should feel, the legs that give it, and one LQG for the six of them, as the firmware deploys them

gantry_crane

Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target

input_shaper

Overhead crane: the trolley's move and the shaper that leaves the load hanging still, as the firmware deploys them

six_axis_arm

Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them

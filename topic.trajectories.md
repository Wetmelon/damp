# Trajectories

Plan a move with trapezoidal or S-curve profiles or with splines, follow a moving target, gear or cam one axis to another, and shape a command so that a load does not swing.

## Overview

A trajectory is a setpoint that moves within the limits of its axis. A planned move is a design, made at compile time or at start-up, and `Trajectory` plays it on a clock: `step(dt)` returns the position, velocity, acceleration, and jerk, the first for the law's reference and the rest for its feedforward. `Law<kMove, float>` of a `constexpr` move plays it from flash, with only its clock in RAM.

`design::trajectory` plans a move from a `StartBoundary` to an `EndBoundary`, and what else you give picks the kind of move. Limits give the least time: a `VelocityLimit` and an `AccelerationLimit` make it trapezoidal, and a `JerkLimit` makes it an S-curve, which excites a flexible machine less. `Times` of your own give the smoothest curve instead: `Times{0.8}` a polynomial that arrives at 0.8 s, and with `Waypoints`, a time for each and then the end's, a spline through them.

To go through a list of points under limits, give them as `Waypoints` and no times. The tool goes from one to the next in straight lines, as fast as its limits allow, and stops at each corner. A `CornerRadius` rounds the corners off, as the zones of an industrial robot do, and it passes them without a stop. The plan looks ahead over the whole list, so many short lines do not slow it down, and it brakes in time for a sharp corner after them.

For several axes, give each position as a `ColVec`. Which space you plan in decides what is straight:

|  | A robot calls it | Here |
| --- | --- | --- |
| The joints start and finish together, wherever the tool goes | MoveJ | `design::trajectory`, one entry per joint, with a limit for each |
| The tool goes in a straight line, whatever the joints have to do | MoveL | `design::cartesian_move` or `design::topp`, through your inverse kinematics |

On a gantry the two are the same, and a limit that is a number is then the tool's own, along the line.

To move a tool along a path under joint limits, give your inverse kinematics to `design::topp`, the least time, or to `design::cartesian_move`, which keeps an S-curve along the path. Both keep each joint within its `JointLimits`, and call the inverse kinematics while planning only. Both refuse a path on which a joint jumps, such as an angle of yours that wraps at ±180°: add or take whole turns to keep it near the one before it. For an arm, give them `arm.follow(q_now)` of a `SerialArm`, which does that and starts each solve from the last. An arm with spare joints, such as one on a rail, also needs a `Posture` there, `arm.follow(q_now, posture)`. On a planar machine, a `LinearPath` between two `Vec2` points gives your inverse kinematics a `Vec2`. With an inverse in closed form, such as `FiveBar`'s, the move can be `constexpr`. `SerialArm`'s iterates, and a move on it is past the compilers' default limits, g++'s at 32 points and clang's at 4: plan it at start-up, or raise the limit.

To weld, glue, or cut along a curve, describe the curve and the side of it that the tool is on, and a `ToolPath` holds the tool perpendicular to it:

```cpp const auto seam = [](double u) { return Vec3<double>{…}; }; // the curve, as u goes from 0 to 1 const trajectory::ToolPath weld{seam, Vec3<double>{0.0, 0.0, 1.0}}; // from above const auto move = design::cartesian_move<128>(weld, arm.follow(q_now), weld.length(), kSpeed, kAccel, kJerk, kJoints); ```

It goes along the curve at the speed you give, however you wrote the curve. The side can also be a function of the point, for a torch that leans out of a corner, as the six-axis arm example does round two pipes. The tool's turn about itself is left to the arm.

When a new target comes while the axis moves, plan again from the state that it was commanded to last, `StartBoundary{ref}`, and give the move to `Trajectory::set_profile`. Under a jerk limit the position, velocity, and acceleration go on without a step. Several axes need a limit for each there, a `ColVec`: a limit that is a number keeps them on one line, which a new target is rarely on. To stop them, plan to the position they are at. When the target moves on every tick, `JerkLimitedAxis` follows a velocity target tick by tick within the limits. `CamFollower` and `ElectronicGear` follow another axis. `design::sample_rise_law` samples a cam's whole cycle, a rise, a dwell, a return, and a dwell, for a `design::periodic_spline`.

For a machine that rings, `design::input_shaper` filters any command so that a lightly damped mode is left at rest, and deploys as its `Law`. `design::fit_ring_down` gives it that mode, from a record of the machine as it rings. A `SnapLimit` is an extra for the few that need a smoother S-curve still, and it is not like the other limits: read its page first.

These headers are outside `control.hpp`. Include the one you use, `damp/trajectory/trajectory.hpp` for all of them, or `damp/motion_pack.hpp` with the kinematics.

## Example

```cpp
// #include "damp/motion_pack.hpp" beside control.hpp
constexpr double kTs = 1e-3; // [s]

// A linear stage: its limits in m and s
constexpr design::VelocityLimit     kSpeed{0.5};
constexpr design::AccelerationLimit kAccel{2.0};
constexpr design::JerkLimit         kJerk{40.0};

// From rest at 0 to rest at 0.2 m, in the least time those limits allow
constexpr auto kMove = design::trajectory(design::StartBoundary{0.0}, design::EndBoundary{0.2}, kSpeed, kAccel, kJerk);

// The position loop that follows it, and the stage's mass for the feedforward
constexpr double kMass = 3.0; // [kg]
constexpr auto   kPid = design::pid(design::Parallel{.Kp = 4000.0, .Ki = 20000.0, .Kd = 200.0}, kTs, design::DerivativeFilter{.Tf = 2e-3});

// On the target, in float: a move that failed to plan does not compile. In RAM, for go_to to replace it
constinit Trajectory       profile{kMove.as<float>()};
constinit Law<kPid, float> pid;

float force(float position) { // each tick
    const TrajectoryState<float> ref = profile.step(static_cast<float>(kTs));
    return pid.step(ref.position, position) + (static_cast<float>(kMass) * ref.acceleration);
}

// A new target on any tick, planned from the state the setpoint has, so its acceleration does not step: a position, or
// {position, velocity, acceleration}. False, the old move playing on, if the axis cannot reach it inside its limits
template<typename... Target>
bool go_to(Target... target) {
    const TrajectoryState<float> now = profile.eval(profile.time());
    return profile.set_profile(design::trajectory(design::StartBoundary{now}, design::EndBoundary{target...}, kSpeed, kAccel, kJerk));
}

// A move that stays as planned, back to 0, is its Law: the plan in flash, and only its clock in RAM
constexpr auto              kPark = design::trajectory(design::StartBoundary{0.2}, design::EndBoundary{0.0}, kSpeed, kAccel, kJerk);
constinit Law<kPark, float> park; // each tick: ref = park.step(dt)

// A target that moves as you go, such as a joystick's speed: one tick at a time, under the same limits
constinit JerkLimitedAxis jog{static_cast<float>(kTs), {.bandwidth = 20.0f}, kSpeed, kAccel, kJerk};

// A gantry in X, Y, and Z: a straight line from rest to rest, with a slower Z
constexpr auto kLift = design::trajectory(
    design::StartBoundary{ColVec{0.0, 0.0, 0.0}}, design::EndBoundary{ColVec{0.3, 0.4, 0.05}}, design::VelocityLimit{ColVec{0.5, 0.5, 0.1}},
    design::AccelerationLimit{ColVec{2.0, 2.0, 1.0}}, design::JerkLimit{ColVec{40.0, 40.0, 20.0}}
);
constinit Law<kLift, float> lift; // each tick: ref = lift.step(dt), and ref[2] is Z

// A payload that swings at 12 rad/s, a period of about half a second: the shaped command leaves it at rest
constexpr auto                kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, kTs, design::ZVD{});
constinit Law<kShaper, float> shaper;
```

## Designs

| Design | What it does |
| --- | --- |
| `trajectory` | Plans a move of one axis or of several, the simplest one that satisfies what you pass: limits give the least time, and a time of your own the smoothest curve. |
| `cartesian_move` | Plans a tool's move along a path through your inverse kinematics, slowed until every joint is within its limits. |
| `topp` | Plans the least-time move of a tool along a path through your inverse kinematics, under each joint's velocity and acceleration limits (TOPP). |
| `input_shaper` | Designs an input shaper, a feedforward filter on a command that leaves a lightly damped mode, such as a swinging payload or a flexible gantry, at rest at the end of a move. |
| `cam_profile` | Designs a cam table, a follower's position over one cycle of its leader, for `CamFollower` to run. |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `Trajectory` | Plays a planned move on a clock, one commanded state per tick. |
| `JerkLimitedAxis` | Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits. |
| `InputShaper` | Shapes a command stream so that a flexible mode is left at rest. |
| `CamFollower` | Follows a leader through a cam table. |
| `ElectronicGear` | Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does. |

## Blocks

| Block | What it does |
| --- | --- |
| Trajectory types | Defines the types the trajectory headers share: a commanded state, and a position with its derivatives. Defines the tool paths `LinearPath`, a straight line, and `ToolPath`, a curve with the tool perpendicular to it, and `JointPath`, the joints along a path as the path planners store them. Follows a moving velocity target online, under velocity, acceleration, and jerk limits: `JerkLimitedAxis`. |
| Cams and rise laws | Couples an axis to another: a cam table (`design::cam_profile`, `CamFollower`), a gear ratio (`ElectronicGear`), and the standard rises. |

## More functions

| Function | What it does |
| --- | --- |
| `periodic_spline` | Designs a spline that repeats, for a cycle such as a cam's: `design::periodic_spline<3>(times, points)` is the cubic one, and `<5>` the quintic. |
| `poly_rise` | Designs a polynomial rise for a cam or a shape of your own, with every derivative the order holds at 0 at both ends. |
| `sample_rise_law` | Samples a standard rise, or a law of your own, into waypoints for a cam's spline. |

## Options

| Option | What it does |
| --- | --- |
| `VelocityLimit` | Limits the velocity of a move, \|v\| ≤ max. |
| `AccelerationLimit` | Limits the acceleration of a move, \|a\| ≤ max, where it speeds up, and where it slows down unless a `DecelerationLimit` is there. |
| `DecelerationLimit` | Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up. |
| `JerkLimit` | Limits the jerk of a move, \|j\| ≤ max, which makes it an S-curve. |
| `JointLimits` | Limits the velocity and the acceleration of each joint that moves a tool along a path. |
| `Times` | Sets when a move passes each of its Waypoints and arrives at its end, in place of limits. |
| `Waypoints` | Lists the points that a move goes through between its two ends. |
| `CornerRadius` | Rounds the corners of a move through Waypoints, so that it passes them without a stop. |
| `PathSpeeds` | Sets the tool's speed along the path at each end of a `design::topp` move, at rest where left out. |
| `SnapLimit` | Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps. |

## Specs

| Spec | What it does |
| --- | --- |
| `StartBoundary` | Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order. |
| `EndBoundary` | Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order. |
| `FlexibleMode` | Describes a second-order mode that vibrates, by its natural frequency and its damping ratio. |
| `ZV` | Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency. |
| `ZVD` | Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too. |
| `ZVDD` | Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest. |
| `EI` | Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it. |

Its designs take others too, which several topics share: they are under options and specs.

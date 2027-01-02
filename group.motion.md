# Motion

Plan a move or follow a target, and turn a tool's position into joint angles. It is a pack of its own, `damp/motion_pack.hpp`, which `control.hpp` leaves out.

## Overview

A move starts as a plan and ends as a setpoint per tick. Trajectories holds the plans, from a point-to-point S-curve to a path under joint limits, the clock that plays one, and an axis that follows a target nobody knows ahead. Robot kinematics turns a tool's position into joint angles and back, and estimates an arm's joints from inertial sensors.

They are one pack, `damp/motion_pack.hpp`, which `control.hpp` leaves out: include it, or the one header you use. The types are in `damp::trajectory` and `damp::kinematics`, and the design calls in `damp::design`, as everywhere. The laws that follow the setpoints are under Control.

## Topics

- Trajectories: Plan a move with trapezoidal or S-curve profiles or with splines, follow a moving target, gear or cam one axis to another, and shape a command so that a load does not swing. (8 functions, 5 runtimes, 2 pages of blocks)

- Robot kinematics: Forward and inverse kinematics of robot arms, SCARAs, deltas, gantries, and Stewart platforms, and an arm's joint angles from an IMU on each link. (9 functions, 9 runtimes, 4 pages of blocks)

## Trajectories

Plan a move with trapezoidal or S-curve profiles or with splines, follow a moving target, gear or cam one axis to another, and shape a command so that a load does not swing.

Its example and every page of Trajectories are on its topic page.

## Robot kinematics

Forward and inverse kinematics of robot arms, SCARAs, deltas, gantries, and Stewart platforms, and an arm's joint angles from an IMU on each link.

Its example and every page of Robot kinematics are on its topic page.

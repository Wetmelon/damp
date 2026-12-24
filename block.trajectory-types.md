# Trajectory types

Defines the value type a motion profile is written in: its position, velocity, acceleration, and jerk at one time.

Header <damp/trajectory/trajectory_types.hpp>, Category Embedded toolbox

## Overview

Damp has no profile generator yet (no trapezoid, S-curve, or polynomial planner): a planner of your own fills a `TrajectoryState` per axis and sample, and the Actuators blocks read it: `ServoAxis` and `ServoBank` turn it into drive setpoints.

It is a `constexpr` aggregate in your own length unit (rad, m, or counts), with time in seconds.

## TrajectoryState

Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.

It is a time-domain servo command for the feedforward inputs, and it stops at jerk, which is enough for a trapezoidal profile, an S-curve, and cascade feedforward.

Units are the caller's length unit LU: position [LU], velocity [LU/s], acceleration [LU/s²], and jerk [LU/s³].

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Commanded position [LU]. |
| `velocity` | `T` | Commanded velocity [LU/s]. |
| `acceleration` | `T` | Commanded acceleration [LU/s²]. |
| `jerk` | `T` | Commanded jerk [LU/s³] (meaningful for poly / S-curve). |

## See also

- `ServoBank`, `ServoAxis`

# Control

Controllers for one loop or many: PID, state feedback, and MPC, cascades and adaptive control around them, and the stability margins of each.

## Overview

A law is designed by one call, `design::fn(plant, kTs, spec, options...)`, and deployed as `Law<kRes, T>`, which ticks with `step`. Its limits, integrators, delays, filter, and operating point are options of that call, and the law holds them: it clamps into its limits and its memory holds against the clamp. Laws and limits shows the three ways a law holds its design, and the limits every law shares.

Which law depends on the plant and on what you want from it:

| What you have | What to use | Topic |
| --- | --- | --- |
| One input and one reading, on a plant that a step test describes | A PID | Single-loop control |
| A sine to track, a loop to shape, a long dead time, or a periodic disturbance, on one input | A PR, a lead-lag, a Smith predictor, or a repetitive controller | Single-loop control |
| A plant known only by its order and its input's gain | ADRC | Single-loop control |
| Several states to feed back, inputs that move the same outputs, or an unstable plant such as a pendulum | An LQ law, with a Kalman filter where only some outputs are measured | State feedback |
| Limits on outputs or states that the law must plan around | MPC, which solves a QP each tick | MPC |
| A plant whose equations one linear model does not describe, such as a pendulum to swing up | Nonlinear MPC, which plans on the equations themselves each tick | MPC |
| Two loops, one inside the other, or a law with a filter, a feedforward, or an actuator map | A cascade, or another stage around the law, as one `Law` | Cascade control |
| A plant that a payload, a speed, or a temperature moves far from one model | A schedule of designs, or a design made again while the loop runs | Adaptive control |
| A loop to check, or to refuse where it is not robust | Its margins on the plant, and a `Require` on the design | Stability margins |
| A plant you model poorly, under a bounded disturbance | Sliding mode | Nonlinear control |
| A measured quantity to maximize or minimize | Extremum seeking | Nonlinear control |
| A set that the command must stay inside | A safety filter around any law | Nonlinear control |
| More actuators than motions to control, such as fourteen motors under a stage, or an arm on a rail | A law for the motions, and a `control_allocation` that shares the work | Overactuated systems |

The Guide covers what every law shares: limits and anti-windup, delays, who owns a law, and bumpless handover with `track`.

## Topics

- Laws and limits: How a design becomes the object your firmware ticks, with its gains fixed in flash, tuned in RAM, or designed on the target, and how its limits work. (1 runtime, 3 pages of blocks)

- Single-loop control: Controllers with one input and one reading: PID, PR for a sine, lead-lag, ADRC, the Smith predictor for a long dead time, and repetitive control. (10 functions, 6 runtimes)

- State feedback: LQR, LQI, LQG, and pole placement, for a plant with several states, inputs, or readings. Integral action, a Kalman filter, delays, and limits are options. (3 functions, 3 runtimes, 1 page of blocks)

- Model predictive control: MPC plans the command ahead, inside limits on inputs, outputs, and states. It solves a small optimization problem, a QP, on each tick, or looks up an answer worked out ahead of time. (9 functions, 7 runtimes, 2 pages of blocks)

- Cascade control: Run one loop inside another, such as a current loop inside a speed loop, as one controller. Add a feedforward, a setpoint filter, a notch, or a disturbance observer to a controller. (8 functions, 7 runtimes)

- Adaptive control: Controllers for a plant that changes: schedule the gains on a speed or a pressure you measure, or estimate the plant while it runs and design the controller again. (5 functions, 6 runtimes)

- Stability margins: The gain, phase, and delay margins of a controller on its plant, a design that fails when it misses them, and a report of the gains for a review. (1 function, 1 page of blocks)

- Nonlinear control: Sliding mode for a plant you model poorly, extremum seeking to find the best operating point, and safety filters that keep a command inside its constraints. (4 functions, 4 runtimes, 1 page of blocks)

- Overactuated systems: Machines with more actuators than motions to control: share a force among motors inside their limits, and place the spare joints of an arm on a rail or beside a rotating bed. (1 function, 1 runtime, 1 page of blocks)

## Laws and limits

How a design becomes the object your firmware ticks, with its gains fixed in flash, tuned in RAM, or designed on the target, and how its limits work.

Its example and every page of Laws and limits are on its topic page.

## Single-loop control

Controllers with one input and one reading: PID, PR for a sine, lead-lag, ADRC, the Smith predictor for a long dead time, and repetitive control.

Its example and every page of Single-loop control are on its topic page.

## State feedback

LQR, LQI, LQG, and pole placement, for a plant with several states, inputs, or readings. Integral action, a Kalman filter, delays, and limits are options.

Its example and every page of State feedback are on its topic page.

## Model predictive control

MPC plans the command ahead, inside limits on inputs, outputs, and states. It solves a small optimization problem, a QP, on each tick, or looks up an answer worked out ahead of time.

Its example and every page of Model predictive control are on its topic page.

## Cascade control

Run one loop inside another, such as a current loop inside a speed loop, as one controller. Add a feedforward, a setpoint filter, a notch, or a disturbance observer to a controller.

Its example and every page of Cascade control are on its topic page.

## Adaptive control

Controllers for a plant that changes: schedule the gains on a speed or a pressure you measure, or estimate the plant while it runs and design the controller again.

Its example and every page of Adaptive control are on its topic page.

## Stability margins

The gain, phase, and delay margins of a controller on its plant, a design that fails when it misses them, and a report of the gains for a review.

Its example and every page of Stability margins are on its topic page.

## Nonlinear control

Sliding mode for a plant you model poorly, extremum seeking to find the best operating point, and safety filters that keep a command inside its constraints.

Its example and every page of Nonlinear control are on its topic page.

## Overactuated systems

Machines with more actuators than motions to control: share a force among motors inside their limits, and place the spare joints of an arm on a rail or beside a rotating bed.

Its example and every page of Overactuated systems are on its topic page.

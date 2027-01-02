# Topics

The library by topic. Each has the design functions, which run at compile time or at start-up, and the runtimes and blocks that tick on the target.

### Linear algebra

- Matrices: Fixed-size matrices and vectors, and what you do with them: solve linear systems, find eigenvalues and singular values, take matrix functions, and solve the Riccati and Lyapunov equations. (3 types, 7 pages of blocks)

- Scalar math and rotations: Sine, square root, and the other math functions, with a choice of versions for your target, and angles, 3D rotations, and the Clarke and Park transforms. (3 pages of blocks)

### Plant models

- LTI models: Linear models as state space, a transfer function, or zeros and poles. Convert between them, connect them, and sample them for a digital controller. (3 types, 2 functions, 3 pages of blocks)

- Nonlinear models: Write a plant as its own equations, find where it rests, and linearize it there. Friction models are here too. (2 functions, 1 runtime, 1 page of blocks)

- Model checks and reduction: Check that a model is stable, controllable, and observable, and take out the states it does not need. (5 functions, 1 page of blocks)

### Control

- Laws and limits: How a design becomes the object your firmware ticks, with its gains fixed in flash, tuned in RAM, or designed on the target, and how its limits work. (1 runtime, 3 pages of blocks)

- Single-loop control: Controllers with one input and one reading: PID, PR for a sine, lead-lag, ADRC, the Smith predictor for a long dead time, and repetitive control. (10 functions, 6 runtimes)

- State feedback: LQR, LQI, LQG, and pole placement, for a plant with several states, inputs, or readings. Integral action, a Kalman filter, delays, and limits are options. (3 functions, 3 runtimes, 1 page of blocks)

- Model predictive control: MPC plans the command ahead, inside limits on inputs, outputs, and states. It solves a small optimization problem, a QP, on each tick, or looks up an answer worked out ahead of time. (9 functions, 7 runtimes, 2 pages of blocks)

- Cascade control: Run one loop inside another, such as a current loop inside a speed loop, as one controller. Add a feedforward, a setpoint filter, a notch, or a disturbance observer to a controller. (8 functions, 7 runtimes)

- Adaptive control: Controllers for a plant that changes: schedule the gains on a speed or a pressure you measure, or estimate the plant while it runs and design the controller again. (5 functions, 6 runtimes)

- Stability margins: The gain, phase, and delay margins of a controller on its plant, a design that fails when it misses them, and a report of the gains for a review. (1 function, 1 page of blocks)

- Nonlinear control: Sliding mode for a plant you model poorly, extremum seeking to find the best operating point, and safety filters that keep a command inside its constraints. (4 functions, 4 runtimes, 1 page of blocks)

- Overactuated systems: Machines with more actuators than motions to control: share a force among motors inside their limits, and place the spare joints of an arm on a rail or beside a rotating bed. (1 function, 1 runtime, 1 page of blocks)

### Estimation

- Kalman filters and observers: Estimate a plant's states and the load on it from noisy readings: Kalman filters for linear and nonlinear plants, observers, moving-horizon estimation, disturbance observers, and speed from an encoder. (8 functions, 12 runtimes, 2 pages of blocks)

- Attitude and navigation: Orientation from an IMU, with or without a magnetometer, and position and velocity from an IMU and GNSS. (6 functions, 6 runtimes, 2 pages of blocks)

### Filters

- First order: First-order low-pass and high-pass filters: an RC filter, an exponential average, or a DC block. (3 functions, 1 runtime)

- Biquads and cascades: Second-order filters, such as a notch, a band-pass, or an equalizer section, and steeper filters built from them. (11 functions, 3 runtimes)

- FIR and averages: FIR filters with linear phase or with weights that adapt, moving averages, medians, and delays. (1 function, 5 runtimes)

- PLLs and tones: Lock onto a sine, such as a grid's voltage, to get its phase and frequency, and measure a tone's amplitude and harmonics. (4 functions, 9 runtimes)

### Identification

- System identification: Fit a model to a step test, a relay test, or a frequency response, fit friction, and fit parameters by recursive least squares while the loop runs. (11 functions, 4 runtimes)

- Test signals: Steps, ramps, impulses, chirps, binary sequences, and sines to test a plant with. (10 functions, 8 runtimes)

### Motion

- Trajectories: Plan a move with trapezoidal or S-curve profiles or with splines, follow a moving target, gear or cam one axis to another, and shape a command so that a load does not swing. (8 functions, 5 runtimes, 2 pages of blocks)

- Robot kinematics: Forward and inverse kinematics of robot arms, SCARAs, deltas, gantries, and Stewart platforms, and an arm's joint angles from an IMU on each link. (9 functions, 9 runtimes, 4 pages of blocks)

### Analysis and simulation

- Analysis and simulation: On your PC: simulate a controller on its plant, with noise and with loops at several rates, and compute its Bode plot, its margins, and its step response. (6 pages of blocks)

### Embedded toolbox

- Embedded toolbox: The code around a controller: sensor scaling, lookup tables, thermistors, encoders, timers, and operator inputs. (2 functions, 9 pages of blocks)

Every design call, with its specs and its runtime, is on one page, the API at a glance. Every public name is in the reference, by domain, and in the reference index, from A to Z. The designs' arguments are under options and specs.

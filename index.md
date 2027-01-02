# Damp

Design MIMO controllers and estimators in the same C++ that runs them. Compile-time, header-only, C++20.

A MIMO controller usually means Python or MATLAB® for the gains, and then C written by hand for the tick, with the delays, the limits, and the anti-windup worked out twice. In Damp the design and the firmware are the same C++. Give it a model of your plant and what you want from it, and it gives you the controller or the estimator to call on every tick.

Get started Download GitHub

Alpha: the API can change between 0.x versions, so pin one. Boost Software License 1.0: free in commercial products, with no notice needed in a binary.

## Plant → law → tick

```cpp
#include "damp/control.hpp"
using namespace damp;

constexpr double g = 9.81, L = 1.0, m = 1.0, b_damp = 0.1, kTs = 0.01;

constexpr auto sys = StateSpace{
    .A = Matrix{{0.0, 1.0}, {g / L, -b_damp / (m * L * L)}},
    .B = Matrix{{0.0}, {1.0 / (m * L * L)}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto result = design::state_feedback(sys, kTs, design::LQRCost{.Q = diag(10.0, 10.0), .R = 1.0});

static constinit Law<result, float> pendulum; // the design's LQR, in float, in the file that ticks it

// ISR: measurement x at this sample, command u
ColVec x{0.1f, 0.0f};
float  u = pendulum.step(x); // one input: the command is a number
```

The compiler solves the discrete Riccati equation, and `Law<result, float>` holds the gain's nonzeros as constants of its type.

What you design is what you flashLQR, LQI, LQG, MPC, and Kalman filters, for as many inputs and outputs as your plant has. The simulation on your PC calls the same object as the firmware, with the same gains and limits.

Every design is `constexpr`The compiler solves for the gains and keeps them as constants, and a design that fails doesn't compile. The same call also runs at startup.

Pay for what you useAn option you leave out costs no code and no RAM. No heap, exceptions, or virtual functions, and every loop has a fixed bound.

Right on the host and on the target`damp::sin` is a series in the compiler, `<cmath>` on your PC, and a kernel you pick on the target. The containers are the standard library's or ETL's.

One set of optionsLimits, integral action, delays, disturbances, and filters are typed options, in any order, with the same name on every law that takes them. One that doesn't apply is a compile error that says why.

Your toolchainC++20 with GCC 13.3 or Clang 19 and newer, with the standard library, with ETL, or with no C++ standard headers.

## Get Damp

### Download

Version 0.8.0 as a .zip or a .tar.gz. Add its `inc/` folder to your include path. There is nothing to build or link. The latest release says what changed.

### CMake

With `FetchContent`:

```cpp
FetchContent_Declare(damp
    URL https://github.com/Wetmelon/damp/releases/download/v0.8.0/damp-library.tar.gz)
FetchContent_MakeAvailable(damp)
target_link_libraries(your_fw
    PRIVATE wetmelon::damp)
```

### PlatformIO

From the registry, in `platformio.ini`:

```cpp
lib_deps = wetmelon/damp@0.8.0
```

Flags, compilers, and ETL are under Build setup.

## What's in it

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

## Get help

- Find the right tool: Look up a task, or the name you know from MATLAB®. The search at the top left covers both.

- Ask a question: How to model a plant, which design to use, or why a law behaves as it does: ask in the Q&A on GitHub Discussions.

- Report a bug: Open a GitHub issue with the Damp version, the compiler and its flags, and the smallest code that shows it.

- Known issues: Compiler bugs that change results, and how to avoid them. What Damp doesn't do is under known limitations.

Writing code with an AI assistant? Give it llms.txt: the rules for writing Damp code, and every page as plain text.

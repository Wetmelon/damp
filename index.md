# Damp

Compile-time controls for embedded C++. Header-only, C++20.

Give Damp a model of your plant and what you want from it. It designs the controller or the estimator while your firmware compiles, and gives you a small object to call on every tick. Your simulation runs that same object.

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

Designed at compile timeThe compiler solves for the gains and keeps them as constants. A design that fails doesn't compile. The same calls also run at startup.

Small on the targetNo heap, exceptions, or virtual functions, and every loop has a fixed bound. An option you leave out costs no code and no RAM.

Simulate what you flashThe simulation on your PC calls the same object as the firmware, with the same gains and limits.

Your toolchainC++20 with GCC 13.3 or Clang 19 and newer, on the standard library, on ETL, or with no C++ standard headers.

## Get Damp

### Download

Version 0.7.1 as a .zip or a .tar.gz. Add its `inc/` folder to your include path. There is nothing to build or link. The latest release says what changed.

### CMake

With `FetchContent`:

```cpp
FetchContent_Declare(damp
    URL https://github.com/Wetmelon/damp/releases/download/v0.7.1/damp-library.tar.gz)
FetchContent_MakeAvailable(damp)
target_link_libraries(your_fw
    PRIVATE wetmelon::damp)
```

### PlatformIO

From the registry, in `platformio.ini`:

```cpp
lib_deps = wetmelon/damp@0.7.1
```

Flags, compilers, and ETL are under Build setup.

## What's in it

### Linear algebra

- Matrices and matrix operations: Fixed-size matrices and vectors, linear solves and the factorizations under them, eigenvalues and singular values, matrix functions, the Riccati and Lyapunov equations, and sparse and constant matrices. The ODE solvers of a simulation are under Analysis and simulation. (3 types, 7 pages of blocks)

- Scalar math and rotations: Scalar math in designs and ticks, complex numbers, angles in turns, 3D rotations, and the three-phase transforms. (3 pages of blocks)

### Models

- LTI models: State-space, transfer-function, and zero-pole-gain models, the conversions between them, connections in series, in parallel, and in feedback, discretization, realizations and zeros, and Padé delays. (3 types, 2 functions, 3 pages of blocks)

- Nonlinear models: Plants written as their equations, in a lambda or a struct, with their Jacobians or without, friction, equilibrium (trim) finding, and linearization at an operating point. (2 functions, 1 runtime, 1 page of blocks)

- Model checks and reduction: Stability, controllability, and observability tests, Gramians, minimal realizations, balanced reduction, and the elimination of chosen states. (5 functions, 1 page of blocks)

### Control

- Laws and limits: How every design deploys, as a Law whose gains and limits are constants of its type, members you retune, or the runtime of a design made at start-up, the Bounds every limit is, and the shapes every law and estimator follows. (1 runtime, 3 pages of blocks)

- Classical SISO: PID and PR controllers, lead-lag compensators, ADRC, Smith predictors, repetitive control, and cascades of them. (10 functions, 8 runtimes)

- State feedback (MIMO): LQ controllers on every state, with tracking, integrators, filters, delays, and limits, model inverses for feedforward, and inner loops closed for a cascade. (5 functions, 3 runtimes, 1 page of blocks)

- MPC: Model-predictive control and the QP solvers it runs on, continuous and mixed-integer. (7 functions, 5 runtimes, 2 pages of blocks)

- Nonlinear: Sliding mode, extremum-seeking control, and the safety filters that project a command onto its constraints. (4 functions, 4 runtimes, 1 page of blocks)

### Estimation

- Kalman filters and observers: Kalman filters, linear, extended, and unscented, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, encoder velocity tracking, and exact differentiation. (9 functions, 11 runtimes, 2 pages of blocks)

- Attitude and navigation: Orientation from an IMU with or without a magnetometer, strapdown inertial navigation with aiding, and the navigation frames, a heading, an initial orientation, and GNSS coordinates in them. (6 functions, 5 runtimes, 2 pages of blocks)

### Filters

- First order: First-order low-pass and high-pass sections, and the conversion of a first-order model of your own. (3 functions, 1 runtime)

- Biquads and cascades: Second-order low-pass, high-pass, band-pass, notch, peaking, shelving, and all-pass sections, and the cascades of higher-order designs. (11 functions, 3 runtimes)

- FIR and averages: FIR designs, adaptive FIR, moving averages, medians, and delays. (1 function, 5 runtimes)

- PLLs and tones: Phase- and frequency-locked loops, quadrature generators (SOGI), and the amplitude and harmonics of a tone. (4 functions, 9 runtimes)

### Identification

- Identification and adaptation: Recursive least squares, first-order plants, friction, the derivatives of a signal for a regression, drift monitoring, relay autotuning, and frequency-response measurement. (12 functions, 7 runtimes)

- Test signals: Steps, ramps, impulses, chirps, binary sequences, and sine sweeps to excite a plant with. (10 functions, 8 runtimes)

### Analysis and simulation

- Analysis and simulation: On the host: frequency responses, margins, and norms, step and run metrics, simulations of a law on its plant, single- or multi-rate, with noise and quantization, smoothing, and recording and export. (6 pages of blocks)

### Embedded toolbox

- Embedded toolbox: Signal conditioning, scaling, lookup tables, timers and logic, operator inputs, actuators, thermistors, and encoder decoding. (2 functions, 10 pages of blocks)

Every public name is in the reference, by domain, and in the reference index, from A to Z. The designs' arguments are under options and specs.

## Get help

- Find the right tool: Look up a task, or the name you know from MATLAB®. The search at the top left covers both.

- Ask a question: How to model a plant, which design to use, or why a law behaves as it does: ask in the Q&A on GitHub Discussions.

- Report a bug: Open a GitHub issue with the Damp version, the compiler and its flags, and the smallest code that shows it.

- Known issues: Compiler bugs that change results, and how to avoid them. What Damp doesn't do is under known limitations.

Writing code with an AI assistant? Give it llms.txt: the rules for writing Damp code, and every page as plain text.

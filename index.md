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

Version 0.6.1 as a .zip or a .tar.gz. Add its `inc/` folder to your include path. There is nothing to build or link. The latest release says what changed.

### CMake

With `FetchContent`:

```cpp
FetchContent_Declare(damp
    URL https://github.com/Wetmelon/damp/releases/download/v0.6.1/damp-library.tar.gz)
FetchContent_MakeAvailable(damp)
target_link_libraries(your_fw
    PRIVATE wetmelon::damp)
```

### PlatformIO

From the registry, in `platformio.ini`:

```cpp
lib_deps = wetmelon/damp@0.6.1
```

Flags, compilers, and ETL are under Build setup.

## What's in it

State feedback and MPCLQ controllers, model-predictive control, model inverses for reference trajectory generation, and inner loops closed for a cascade.8 functions, 5 runtimesPID and single-loop controlPID and PR controllers, lead-lag compensators, sliding mode, ADRC, Smith predictors, repetitive control, and extremum-seeking control.16 functions, 11 runtimesEstimationKalman filters, fixed-gain observers, moving-horizon estimation, extended-state and disturbance observers, and encoder velocity tracking.9 functions, 11 runtimesAttitude and navigationOrientation from an IMU with or without a magnetometer, and strapdown inertial navigation with aiding.6 functions, 5 runtimes, 1 page of blocksFiltersIIR and FIR low-pass, high-pass, band-pass, notch, and shelving designs, and the sections, averages, and delays that run them.16 functions, 9 runtimesPLLs and signal analysisPhase- and frequency-locked loops, quadrature generators, exact differentiation, and the amplitude and harmonics of a tone.5 functions, 10 runtimesIdentificationRecursive least squares, first-order plants, friction, relay autotuning, and frequency-response measurement.9 functions, 7 runtimesTest signalsSteps, ramps, impulses, chirps, binary sequences, and sine sweeps to excite a plant with.10 functions, 8 runtimesModelsLinearization at an operating point, equilibrium (trim) finding, model reduction, and Padé delays.10 functionsQP solvers and safety filtersQuadratic programs, continuous and mixed-integer, and the projection of a command onto constraints.7 functions, 5 runtimesToolboxSignal conditioning, scaling, lookup tables, timers and logic, operator inputs, thermistors, and encoder decoding.2 functions, 11 pages of blocks

Every public name is in the reference, by domain, and in the reference index, from A to Z. The designs' arguments are under options and specs.

## Get help

Find the right toolLook up a task, or the name you know from MATLAB®. The search at the top left covers both.Ask a questionHow to model a plant, which design to use, or why a law behaves as it does: ask in the Q&A on GitHub Discussions.Report a bugOpen a GitHub issue with the Damp version, the compiler and its flags, and the smallest code that shows it.Known issuesCompiler bugs that change results, and how to avoid them. What Damp doesn't do is under known limitations.

Writing code with an AI assistant? Give it llms.txt: the rules for writing Damp code, and every page as plain text.

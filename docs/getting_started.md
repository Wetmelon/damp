# Getting started

Damp designs a control law or an estimator from a model of your plant, at compile time or at startup. The result is a small object that you call on every tick.

The *plant* is the physical process under control (a motor, heater, or pendulum). Damp holds a model of it, with the command $`u`$ in and the measurement $`y`$ (and often the state $`x`$) out: a `StateSpace`, a `TransferFunction`, or a `Dynamics`.

Damp is header-only. Take `damp-library` from the [latest release](https://github.com/Wetmelon/damp/releases/latest), add its `inc/` to your compiler's include path, and include one header. There is nothing to link:

```bash
g++ -std=c++20 -I path/to/inc your_firmware.cpp
```

For CMake, PlatformIO, the supported compilers, flags, and ETL, see [Build setup](#build-setup).

## A first law

A PI on a motor's speed, tuned from a step test and ready for the interrupt:

```cpp
#include "damp/control.hpp"
using namespace damp;

static float read_speed() { return 0.0f; } // your encoder [rad/s]
static void  write_volts(float /*u*/) {}   // your PWM [V]

// A motor's speed from its voltage, as a step test fits it: 20 rad/s per volt, 20 ms of dead time, and a 0.2 s time constant
constexpr double        kTs = 0.01; // [s] the time between two ticks
constexpr design::FOPDT motor{.K = 20.0, .L = 0.02, .tau = 0.2};

// A PI by the SIMC rule, its command clamped to the 12 V supply
static constexpr auto kPi = design::pid(motor, kTs, design::SIMC{}, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
static constinit Law<kPi, float> pi;

// Call it every kTs, from a timer interrupt, with the speed you want
void speed_tick(float speed_ref) { write_volts(pi.step(speed_ref, read_speed())); }
```

- `design::pid` runs in the compiler. It takes the model, the sample time, a tuning rule, and then the options, in any order.
- `Law<kPi, float>` holds the gains and the limits as constants, in flash. A design that fails does not compile.
- `pi.step(r, y)` is the whole tick. It returns a voltage inside the limits, and its integral does not wind up while the command is clamped.

Replace the three numbers of `motor` with your own step test's, or give the test's log to `design::fit_fopdt`. [`examples/control/pid/`](../examples/control/pid/) has this law with a simulation that checks it. The [`design::pid`](https://wetmelon.github.io/damp/design.pid.html) page has the other rules, for a relay test or a plant model, and the gains you already have.

## State feedback

Every design has the same shape. With a model of the plant's states, `design::state_feedback` takes the place of `design::pid`, and `step` takes the state.

[`examples/control/lqi/`](../examples/control/lqi/) is the example to copy. It starts from a continuous `StateSpace` in the coordinates you measure and a sample time `kTs`. `design::state_feedback` designs the law, with an `IntegralAction{.Q}` and `ActuatorLimits`. The law deploys as `Law<kRes, float>`, ticks with `law.step(y_ref, x)`, and is checked by a host SIL that runs the same law.

```cpp
#include "damp/control.hpp"
using namespace damp;

// Fake function representing some PWM/DAC/comms
static void write_force(float /*u*/) {}

namespace {
constexpr double kTs = 0.01; // [s] Controller sample time

constexpr double m = 1.0; // kg
constexpr double k = 1.0; // N/m
constexpr double c = 0.5; // N·s/m

// x = [position, speed], u = force, y = position. G(s) = 1 / (m s² + c s + k)
constexpr auto plant = StateSpace{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
};
} // namespace

// The LQ cost: weights on position and speed, and on the force
constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};

// Discretize the plant and the cost, add an integrator on the position, and clamp the force to ±1.2 N.
// SetpointWeights{.b = 0} leaves out the y_ref feedforward: its step would ask for more than 1.2 N.
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.Q = 80.0},
    design::SetpointWeights{.b = 0.0},
    design::ActuatorLimits{.lower = -1.2, .upper = 1.2}
);

// The LQI in single precision, its gains and limits constants of the type. A failed design does not compile.
// static keeps the design and its law in the file that ticks them (the guide, "Sharing a design between files").
static constinit Law<kRes, float> law;

int main() {
    const ColVec x{0.0f, 0.0f}; // position, speed from sensors
    const ColVec y_ref{1.0f};   // target position

    // One tick: the force, clamped into the ActuatorLimits. The integrator holds while the clamp is active.
    write_force(law.step(y_ref, x));
}
```

The SIL in that folder runs this law next to the same LQI designed without `ActuatorLimits` and clamped after the law. The second law's integrator winds up on the force it asked for, and a 1 m step overshoots by 24%. With the limits in the design, the integrator holds while the command is clamped, and the step overshoots by less than 1%. If a clamp has to come after the law (a motor driver's own, for example), report it with `law.back_calculate(u_sat)` before the next tick, to the same effect.

## Two headers

| Include              | Role                                                                             |
| -------------------- | -------------------------------------------------------------------------------- |
| `damp/control.hpp`   | Firmware and SIL ticks. Heap-free.                                               |
| `damp/workbench.hpp` | Host only: Bode plots, margins, `simulate`, `matlab::c2d` / `lqr` / `pidtune` / `bode` |

`damp/control.hpp` is the heap-free embeddable core. `damp/workbench.hpp` adds host-side analysis and simulation and stays out of firmware. Opt-in modules are outside `control.hpp`, and you include them by name: `damp/motion_pack.hpp` for motion profiles (`damp/trajectory/`) and robot kinematics (`damp/kinematics/`), `damp/power_pack.hpp` for DC-DC converter models, the PWM of two-level and three-level inverters, and their switches' temperature (`damp/power/` and `damp/thermal/`), and `damp/motor_pack.hpp` for motor models, estimators, currents, and FOC (`damp/motor/`).

The `matlab::` namespace gives familiar MATLAB®-style names, not a drop-in Control System Toolbox. Argument order, defaults, and return types follow Damp's own functions. Design and conversion aliases (`lqr`, `c2d`, `place`, …) return the Damp result (`success`, `status`, `.as<float>()`). `pid` and `pidstd` return the continuous `design::PIDGains`, and `pidtune` an optional of it; `c2d(gains, Ts)` deploys them. `ss`, `tf`, and `zpk` return Damp's system types, and `bode` and the other frequency functions return analysis grids. In new code, use `design::` and `discretize`.

## Where to go next

- [Find a tool](find_a_tool.md): the design or the block for a task, and what Damp calls the functions you know from MATLAB®.
- [Guide](guide.md): where a design runs, delays, limits and anti-windup, who owns a law, bumpless transfer, and the order of a tick.
- [Examples](../examples/README.md): folders to copy, each with a deploy header, a sketch, and a simulation that runs the same law.
- [Configuration](configuration.md): the profile header, ETL instead of the standard library, and the math backends, your own included.
- [MATLAB® names](https://wetmelon.github.io/damp/matlab.html): the `matlab::` aliases by group, with what each returns.
- [API at a glance](https://wetmelon.github.io/damp/at-a-glance.html): every design function with its specs and its runtime, the main options, and the calls you make while a law runs, on one page.
- [REFERENCE.md](../REFERENCE.md): every public name, and [design_calls.md](design_calls.md): the options each design takes.
- [Known limitations](known_limitations.md) and [known issues](known_issues.md), compiler bugs included.
- [API stability](stability.md): what a version number promises, from 1.0 on.
- Upgrading: [from 0.7](migrating_0.8.md), [from 0.6](migrating_0.7.md), and [from 0.5](migrating_0.6.md). The notes for older versions are in [the 0.7.1 docs](https://github.com/Wetmelon/damp/tree/v0.7.1/docs).

## Build setup

### CMake

`FetchContent` downloads a release's `damp-library`, the headers without the tests and examples:

```cmake
include(FetchContent)
FetchContent_Declare(damp  # 0.x: pin a version; the API can move
    URL https://github.com/Wetmelon/damp/releases/download/v0.7.1/damp-library.tar.gz
)
FetchContent_MakeAvailable(damp)
target_link_libraries(your_fw PRIVATE wetmelon::damp)
```

With `cmake_minimum_required` below 3.24, newer CMake versions warn about policy CMP0135 here, which is harmless. `add_subdirectory` on the unpacked folder and `find_package(damp)` after an install give the same target. For a commit between releases, replace the `URL` line with `GIT_REPOSITORY https://github.com/Wetmelon/damp.git`, `GIT_TAG <commit>`, and `GIT_SUBMODULES ""`, since `libs/` is only for this repository's own tests and examples.

### PlatformIO

Adding `lib_deps = wetmelon/damp@0.7.1` installs Damp from the registry and puts `inc/` on the include path. Pin an exact version just as with CMake: during 0.x, even patch releases may break the API, and a version range like `@^0.6.0` would pull them in automatically. The registry package includes the headers, docs, and license, with no submodules. Enable C++20 for C++ sources only, because adding `-std=gnu++20` to `build_flags` also passes it to the framework's C files: append it to `CXXFLAGS` via a `pre:` script (see [targets/pio_cxx_flags.py](../targets/pio_cxx_flags.py)) and remove the platform's older `-std` flag with `build_unflags`. On platforms whose default toolchain predates GCC 13.3, override it via `platform_packages` (for ARM, use `toolchain-gccarmnoneeabi@~1.140201.0`, which provides GCC 14.2).

### Compilers

GCC 13.3+ (tested with 14) and Clang 19+. MSVC is not supported. On Windows, Clang requires `--target=x86_64-w64-mingw32` and a MinGW GCC installation for its `libstdc++`. See [Known issues](known_issues.md) for compiler bugs that affect numerical results, including GCC 15 miscompiling `pow(0, y)` under `-ffast-math`.

### Flags

`-O3 -ffast-math -fno-associative-math` keeps everything that `-ffast-math` gives a Damp tick. On Cortex-M4F and M7, the PID, PI, and LQG ticks compile to the same instruction count with or without `-fno-associative-math`, with both GCC and Clang. The flags that help are `-ffinite-math-only` and `-fno-signed-zeros`, which let a clamp compile to `vminnm`/`vmaxnm`, and the contraction of a product and a sum into a fused multiply-add. Reciprocal math also stays on, so a division by a constant still becomes a multiplication. Reassociation, which `-fno-associative-math` turns off, lets GCC carry two copies of a value through an inlined loop, each summed in its own order. Damp fences its filters' estimates against that ([#183](https://github.com/Wetmelon/damp/issues/183)), but nothing fences your own loops.

### ETL instead of the standard library

Damp includes ETL as `<etl/...>`, so ETL can live anywhere. Put ETL's `include/` directory on the include path, and add a `damp_profile.hpp` to a directory on the include path too:

```cpp
#pragma once
#define DAMP_BACKEND_ETL
#define DAMP_MATH_BACKEND_FREESTANDING // constexpr series math at run time; no libm
```

```bash
g++ -std=c++20 -I. -Ipath/to/damp/inc -isystem path/to/etl/include main.cpp
```

With CMake, call `add_subdirectory` on both trees, then `target_link_libraries(your_fw PRIVATE wetmelon::damp etl::etl)`.

If your toolchain ships no C++ standard headers at all, also place an `etl_profile.h` in the same directory:

```cpp
#pragma once
#define ETL_NO_STL
#define ETL_NO_CPP_NAN_SUPPORT // quiet_NaN() from the NAN macro, never libm's nanf()
```

ETL reads `etl_profile.h` itself, so these macros apply even if a file includes `<etl/...>` before Damp. In `damp_profile.hpp` they can arrive too late, and ETL then uses the standard library without a warning. On Clang 19 and 20 without C++ standard headers, include Damp before ETL: `etl/tuple.h` needs two declarations that Damp provides.

Prefer `damp_profile.hpp` over `-DDAMP_BACKEND_ETL` on the command line: every translation unit in a program must use the same backend, and Damp warns if it sees a backend macro without a profile header. On toolchains without C++ standard headers, both the default math backend and `DAMP_MATH_BACKEND_DAMP` are unavailable because they include `<cmath>`; use `DAMP_MATH_BACKEND_FREESTANDING` or supply a custom `DAMP_MATH_BACKEND_HEADER`. The host-only `damp/workbench.hpp` always requires the standard library. See [Known limitations](known_limitations.md) for the tested freestanding configurations.

On TI's C29, `#define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"` runs the `float` versions of `sin`, `cos`, `tan`, `sincos`, `sincos_turns`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `abs`, `log`, `log10`, `exp`, `floor`, `ceil`, and `fmod` on the CPU's TMU and fast-math instructions. The trigonometric instructions work in turns, so `sincos_turns` is the shortest call. TI publishes no error bound for these instructions and Damp has not measured one on a board, so check them against your error budget. With any other compiler the same line gives the `DAMP_MATH_BACKEND_DAMP` functions, so a host SIL can share the profile.

Build C29 firmware with `-ffast-math`, or at least `-fapprox-func`. Without either, `c29clang` turns every `float` division, in Damp's ticks and in your own code, into a call to `__divsf3` instead of one `DIVF` instruction. `DIVF` multiplies by an estimate of the reciprocal (SPRUJG0, §2.1.3), and TI publishes no error bound for it. TI's startup code sets the CPU's float rounding bit, `ESTS.RNDF32`, and `c29clang` does not set it again in an `RTINT` handler. The control tick usually runs in one, so check on your board that the bit is still set there.

# Using Damp

Short paths from a plant model to a firmware tick.
For related docs, see [REFERENCE.md](../REFERENCE.md) (complete symbol list), [AGENTS.md](../AGENTS.md) (contributor rules), [known_limitations.md](known_limitations.md) (library scope and limits), [known_issues.md](known_issues.md) (compiler bugs), [design_calls.md](design_calls.md) (per-design call signatures and option matrices), and [architecture.md](architecture.md) (API design rationale).
Upgrading from an earlier version? See the migration guides: [from 0.5](migrating_0.6.md), [from 0.4](migrating_0.5.md), and [from 0.3](migrating_0.4.md).

The *plant* is the physical process under control (a motor, heater, or pendulum). Damp holds a model of it, with the command $`u`$ in and the measurement $`y`$ (and often the state $`x`$) out: a `StateSpace`, a `TransferFunction`, or a `Dynamics`.

## Add the library

Damp is header-only: add `inc/` to your compiler's include path and `#include "damp/control.hpp"`. There is nothing to link for the core library.

```bash
g++ -std=c++20 -I path/to/inc your_firmware.cpp
```

```cpp
#include "damp/control.hpp"      // MCU path
// #include "damp/workbench.hpp" // host only (Bode, ODE, simulate, matlab::)
```

`damp/control.hpp` is the heap-free embeddable core. `damp/workbench.hpp` adds host-side analysis and simulation and stays out of firmware. Opt-in modules such as motor FOC (`damp/motor/`) and 3D poses (`damp/kinematics/`) are outside `control.hpp`: include them by name.

**CMake** (`FetchContent` or `find_package`, with the same target):

```cmake
include(FetchContent)
FetchContent_Declare(damp
    GIT_REPOSITORY https://github.com/Wetmelon/damp.git
    GIT_TAG v0.6.0     # 0.x: pin a commit or tag; the API can move
    GIT_SUBMODULES ""  # libs/ is only for this repo's own tests and examples
)
FetchContent_MakeAvailable(damp)
target_link_libraries(your_fw PRIVATE wetmelon::damp)
```

**PlatformIO** (from the registry): adding `lib_deps = wetmelon/damp@0.6.0` puts `inc/` on the include path. Pin an exact version just as with CMake: during 0.x, even patch releases may break the API, and a version range like `@^0.6.0` would pull them in automatically. The registry package includes the headers, docs, and license, with no submodules. Enable C++20 for C++ sources only, because adding `-std=gnu++20` to `build_flags` also passes it to the framework's C files: append it to `CXXFLAGS` via a `pre:` script (see [targets/pio_cxx_flags.py](../targets/pio_cxx_flags.py)) and remove the platform's older `-std` flag with `build_unflags`. On platforms whose default toolchain predates GCC 13.3, override it via `platform_packages` (for ARM, use `toolchain-gccarmnoneeabi@~1.140201.0`, which provides GCC 14.2).

**Compilers:** GCC 13.3+ (tested with 14) and Clang 19+. MSVC is not supported. On Windows, Clang requires `--target=x86_64-w64-mingw32` and a MinGW GCC installation for its `libstdc++`. See [Known issues](known_issues.md) for compiler bugs that affect numerical results, including GCC 15 miscompiling `pow(0, y)` under `-ffast-math`.

**Flags:** `-O3 -ffast-math -fno-associative-math` keeps everything that `-ffast-math` gives a Damp tick. On Cortex-M4F and M7, the PID, PI, and LQG ticks compile to the same instruction count with or without `-fno-associative-math`, with both GCC and Clang. The flags that help are `-ffinite-math-only` and `-fno-signed-zeros`, which let a clamp compile to `vminnm`/`vmaxnm`, and the contraction of a product and a sum into a fused multiply-add. Reciprocal math also stays on, so a division by a constant still becomes a multiplication. Reassociation, which `-fno-associative-math` turns off, lets GCC carry two copies of a value through an inlined loop, each summed in its own order. Damp fences its filters' estimates against that ([#183](https://github.com/Wetmelon/damp/issues/183)), but nothing fences your own loops.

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

## Canonical path

[`examples/control/lqi/`](../examples/control/lqi/) is the example to copy first. It starts from a continuous `StateSpace` in the coordinates you measure and a sample time `kTs`. `design::state_feedback` designs the law, with an `IntegralAction{.Q}` and `ActuatorLimits`. The law deploys as `Law<kRes, float>`, ticks with `law.step(y_ref, x)`, and is checked by a host SIL that runs the same law.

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
// reference_weight = 0 leaves out the y_ref feedforward: its step would ask for more than 1.2 N.
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.Q = 80.0, .reference_weight = 0.0},
    design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}
);

// The LQI in single precision, its gains and limits constants of the type. A failed design does not compile.
// static keeps the design and its law in the file that ticks them (see "Sharing a design between files").
static constinit Law<kRes, float> law;

int main() {
    const ColVec x{0.0f, 0.0f}; // position, speed from sensors
    const ColVec y_ref{1.0f};   // target position

    // One tick: the force, clamped into the ActuatorLimits. The integrator holds while the clamp is active.
    write_force(law.step(y_ref, x));
}
```

The SIL in that folder runs this law next to the same LQI designed without `ActuatorLimits` and clamped after the law. The second law's integrator winds up on the force it asked for, and a 1 m step overshoots by 24%. With the limits in the design, the integrator holds while the command is clamped, and the step overshoots by less than 1%. If a clamp has to come after the law (a motor driver's own, for example), report it with `law.back_calculate(u_sat)` before the next tick, to the same effect.

## Where the design runs

You call the same `design::` functions in every case. The line that declares the law decides where the design runs and where its gains and limits live.

| Declaration | Where the design runs | Where the gains live | A failed design | Tick cost |
| ----------- | --------------------- | -------------------- | --------------- | --------- |
| `constinit Law<kRes, float> law;` | In the compiler | Constants of the type, in flash: the design's terms and its matrices' nonzeros only | Does not compile | The design's terms and nonzeros only. A gain of 1 costs no multiplication |
| `constinit Law<kRes, float>::Tunable law;` | In the compiler | Members, in RAM: the same terms and nonzeros | Does not compile | The design's terms and nonzeros only |
| `constinit Law<kRes, float>::Dense law{kRes.as<float>()};` | In the compiler | Members, in RAM: dense matrices | Does not compile | Dense matrix arithmetic |
| `LQR law{design::state_feedback(plant, Ts, cost).as<float>()};` | On the MCU, at startup | Members, in RAM: dense matrices | The result's `success` is `false`, and the law keeps zero gains | Dense matrix arithmetic, plus the design at startup |

- **`Law<kRes, float>`, the default: constants of the type.** Use it for a design known at build time.
  - `kRes` is a named `constexpr` result with static storage duration (at namespace scope, or a `static` member or local variable).
  - The law has only the structure of the design: a PID design with `Kd = 0` runs as a PI, and a PR design with three harmonics has three resonators.
  - A matrix entry that is exactly 0 in the design (a delay state's, decoupled axes, a chain of integrators, a measurement of one state) costs no code and no RAM.
  - The gains and limits are constants of the type. They take no RAM, a gain of 1 costs no multiplication, and there is no `set_gains()` or `set_limits()`.
  - The constants sit in flash. On a part with flash wait states and no cache, run the tick from RAM or tightly coupled memory (TCM).
- **`Law<kRes, float>::Tunable`: retuned at run time.** It has the same structure, with the values as members in RAM.
  - `set_gains()` changes the values within that structure. It refuses a gain outside it (a `Kd` on a PI's law, a nonzero where the design's `K` is 0): it returns `false` and changes nothing.
  - An LQ law takes `set_gains(K)`, which also recomputes what is derived from `K` (the integrators' back-calculation map), or `set_gains(res)`, a redesign of the same shape, its filter included.
  - An observer takes `set_gains(M)` or `set_gains(res)`. An ESO and a model inverse take `set_gains(res)`.
  - Retune an `MPC`'s filter through `law.estimator`.
  - A zero that comes from the model stays a zero in any redesign on that model. A zero that one choice of weights happened to give may not. If a retune can make that entry nonzero, use `::Dense`.
- **`Law<kRes, float>::Dense`: any design of the same shape.** It is the family's runtime class with dense members (`PIDController<float>`, `StateFeedback`, `FixedGainObserver`, `MPC`), with its type taken from `kRes`.
  - Use it for a retune that changes the structure (a PI becomes a PID, an entry of `K` becomes nonzero), for a member that a redesign assigns, or for an array of laws.
  - A `constexpr` design is still checked when the program is built, and every tick pays for the dense matrices.
- **Designed on the MCU at startup.** Use this for a plant that is measured or identified at startup.
  - Every design caps its iterations and reports `success` and a `DesignStatus`. Check `success` before the first tick, and keep `design::` calls out of the ISR.
  - A design made at run time has no constants to fold, so its `Law<kRes, float>` does not compile. The message names the runtime it deploys as, `Law<kRes, float>::Dense law{kRes.as<float>()};`. The runtime's own name works too, `LQR law{res.as<float>()};`.
  - You can assign a new design of the same shape to that law. [`examples/control/pendulum/`](../examples/control/pendulum/) starts upright and redesigns at startup for an angle it learns then.
  - A repetitive controller's design takes its buffer size as a template argument, `design::repetitive<MaxPeriod>(spec, Ts)`.

An exact 0 costs nothing by construction, not because of compiler flags. On a `Law` or a `::Tunable`, every product with a matrix of the design is expanded at compile time over the design's nonzero entries, so the term of a zero is never in the code. In a dense product, the compiler can drop a multiplication by a constant 0 only under `-ffinite-math-only -fno-signed-zeros`, because 0·∞ is NaN. The expanded product needs neither flag, and it also holds under strict IEEE arithmetic.

For example, take a two-axis LQR with decoupled axes, `K = [[k₀₀, k₀₁, 0, 0], [0, 0, k₁₂, k₁₃]]`. Its `Law` holds no gains in RAM and does 4 multiply-adds per tick. Its `::Tunable` holds 4 floats and does 4, and its `::Dense` holds 8 floats and does 8.

### Sharing a design between files

Keep a design and its law in the `.cpp` that ticks them, both `static`, and have other files call that file's functions:

```cpp
// axis.cpp
static constexpr auto kRes = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0});
static constinit Law<kRes, float> law;

float axis_tick(float y_ref, const ColVec<2, float>& x) { return law.step(y_ref, x); } // one input: the command is a number
```

When several files must name the same design, as an example's sketch and its SIL do, declare the design `inline constexpr` in a header and define the law in one `.cpp` file:

```cpp
// axis.hpp
inline constexpr auto kRes = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0});
extern constinit Law<kRes, float> law;

// axis.cpp
constinit Law<kRes, float> law;

// isr.cpp includes axis.hpp and ticks law
```

The `inline` matters. `Law` takes `kRes` by reference, as a template argument. Without `inline`, a `constexpr` variable at namespace scope has internal linkage, so each file has its own `kRes`, and each file's `Law<kRes, float>` is a different type. Clang then gives `law` internal linkage too and does not emit it for the other files. It warns that `law` has internal linkage but is not defined (`-Wundefined-internal`), and the link fails with an undefined symbol. GCC links it.

## Two headers

| Include              | Role                                                                             |
| -------------------- | -------------------------------------------------------------------------------- |
| `damp/control.hpp`   | Firmware and SIL ticks. Heap-free.                                               |
| `damp/workbench.hpp` | Host only: Bode plots, margins, `simulate`, `matlab::c2d` / `lqr` / `pidtune` / `bode` |

The `matlab::` namespace gives familiar MATLAB®-style names, not a drop-in Control System Toolbox. Argument order, defaults, and return types follow Damp's own functions. Design and conversion aliases (`lqr`, `c2d`, `place`, …) return the Damp result (`success`, `status`, `.as<float>()`). `pid` and `pidstd` return the continuous `design::PIDGains`, and `pidtune` an optional of it; `c2d(gains, Ts)` deploys them. `ss`, `tf`, and `zpk` return Damp's system types, and `bode` and the other frequency functions return analysis grids. In new code, use `design::` and `discretize`.

## I searched for…

| If you are looking for…                 | Use this in Damp                                                                                                 |
| --------------------------------------- | ---------------------------------------------------------------------------------------------------------------- |
| `ss`, `tf`, `zpk`                       | `StateSpace`, `TransferFunction`, `ZPK`; or `matlab::ss` / `tf` / `zpk` on the host                              |
| `c2d`, `d2c`, `d2d`                     | `discretize` / `c2d` / `d2d`; or `matlab::c2d`                                                                   |
| `InputDelay`, dead time                 | Pass `design::InputDelay<N>{θ}` as an option to a continuous-plant design with `Ts` (e.g., `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})`), rather than setting a delay on the runtime: see [Delays](#delays) |
| `OutputDelay`, delayed sensor           | Pass `design::OutputDelay<N>{θ}` as an option to a continuous-plant filter design with `Ts` (e.g., `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})`): see [Delays](#delays) |
| A tick that costs only its nonzero terms | Deploy a `constexpr` design as `static constinit Law<kRes, float> law;`. It ticks with the same calls as the dense runtime. Every matrix it multiplies by is held as its nonzeros, constants of the type, so an exact 0 has no code under any floating-point flags. An MPC and an MHE keep their QP data in RAM, and an MPC's filter runs on its nonzeros. `Law<kRes, float>::Tunable` holds the same nonzeros in RAM, and `set_gains()` retunes them within that structure. For a member that a redesign assigns, use `Law<kRes, float>::Dense`. On a filter designed from a noise (`design::observer` with a `KalmanNoise`, or its alias `design::kalman`), `Law<kRes, float>::Recursive` is the recursive `KalmanFilter` on the design's constants. A filter whose gain is placed or given has no noise to propagate: its `::Recursive` does not compile, and the message says so. |
| Fixed-sparsity Jacobians in a filter    | Use a `SparsityPattern` and `PatternMatrix<kPattern, float>` with `eskf.predict(F, dt)`, `eskf.update_innovation(nu, H, R)`, `kf.update(y, C, R)`, or an EKF measurement whose `jacobian(x, u)` returns one. Its zeros and ones are known at compile time and cost nothing. Its other entries stay run-time values. |
| `lqr`, `dlqr`, `lqrd`                   | `design::state_feedback(sys, …)` or `design::state_feedback(sys, Ts, …)` for a law. `matlab::lqr`, `dlqr`, and `lqry` return MATLAB®'s bare gain, `[K, S, e]` (`LQRResult`), through `design::state_feedback`. `matlab::lqrd` is `design::state_feedback(sys, Ts, …)`. |
| `care`, `dare`, `icare`, `idare`        | `damp::care` / `damp::dare` return the stabilizing Riccati solution `X` alone, certified. For an LQ law and its gain, use `design::state_feedback`. |
| `lqi`, `lqg`, `lqgtrack`                | `design::state_feedback` with an `IntegralAction`, a `KalmanNoise`, or both. `matlab::lqi`, `lqg`, and `lqgtrack` call it with MATLAB®'s `Q` on `[x; xi]`. |
| `place`, `acker`                        | `matlab::place` / `acker` return MATLAB®'s bare gain (`PlaceResult`). For a law, use `design::state_feedback(sys, [Ts,] design::Poles{…}, …)` → `StateFeedback`. It places the gain with the same algorithm and takes every option of the LQ design (a target, limits, integrators, a filter, delays). |
| `reg`, `lqgreg` with a `K` you have     | `design::state_feedback(sys, [Ts,] design::Gain{.K}, …)` makes a law of a gain from MATLAB®, a tuning tool, or another design, with every option of the LQ design. `K` has a column for each state of the law's model, the delay states and the integrators included, and the design checks that it stabilizes that model. `matlab::lqgreg(kest, K)` takes a bare `K` the same way. |
| `estim`, `reg` with placed gains        | `design::observer(sys, [Ts,] design::ObserverPoles{p, …}, …)` → `FixedGainObserver` places the filter's error poles on the model that the options build (a disturbance model, a measured disturbance, delays). They are `eig((I − MC)A)`, the error poles of the current-form filter it runs. For a gain you have, pass `design::ObserverGain{.M}` instead, and the design checks that it is stable on that model. Among the options of `state_feedback` or `mpc`, `ObserverPoles` or `ObserverGain` takes the place of a `KalmanNoise` and gives the law's filter that gain. With `Poles` as the spec, the regulator is placed too. `matlab::estim` / `reg` build the state-space block from gains you have. |
| `pidtune`, `pid`, `pidstd`, `c2d` of a PID | `design::pid(plant, Ts, design::LoopShape{.wc, .phase_margin})` → `PIDController`. The design certifies that the closed loop is stable. For gains you have, call `design::pid(design::Parallel{…}, Ts)`, or give `design::Standard{…}`. `matlab::pidtune` / `pid` / `pidstd` return continuous `PIDGains`, deployed with `matlab::c2d(gains, Ts)`. |
| SIMC, AMIGO, IMC, relay autotune, PI pole placement | Give the model, `Ts`, and the rule, in that order: `design::pid(design::FOPDT{.K, .L, .tau}, Ts, design::SIMC{.tau_c})` or `design::AMIGO{}`; relay-test data `design::Ultimate{.Ku, .Tu}` with `design::LoopShape{.phase_margin}` (or `AMIGO` when `.K` is given); a first- or second-order plant with `design::PolePlacement{.omega, .zeta, .omega_i}`; or a first-order plant with `design::Poles{…}`, placed exactly at `Ts`. The options set the rest: `ActuatorLimits`, `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}`, and `AntiWindup{.tracking_time, .limits}`. |
| `kalman`, `lqe`, `dlqe`, `kalmd`        | `design::kalman` is `design::observer` with a noise, under its usual name. It deploys as a `FixedGainObserver` (a fixed gain) or a `KalmanFilter` (which propagates `P` each tick). The noise is `design::KalmanNoise{.Q, .R}`, both fields required. On a continuous plant they are two different kinds of number, a density and a variance, as in the continuous-discrete Kalman filter ([why](architecture.md#noise)). `.Q` is a density that the design integrates over the period (Van Loan; `design::discretize_process_noise` is that step on its own). `.R` is the variance of each reading: it is not a density, and no design scales it by `Ts`. From a datasheet's noise density and the noise bandwidth of the sensor's filter, it is `damp::reading_variance(asd, B)`. `matlab::kalmd` keeps MATLAB®'s `Rn/Ts`. |
| `estim` with an offset model, `setEstimator` | Pass a disturbance model (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or `CustomDisturbance`) to `design::kalman`, `state_feedback`, or `mpc` to estimate an unmeasured input or offset as a random-walk state. Its `.walk` is the covariance of that walk, which a Kalman filter reads. On a continuous plant it is a density in (units of d)²/s, so `d` drifts by `σ = √(q·τ)` in `τ` seconds. |
| Observer, `FixedGainObserver`           | `FixedGainObserver{design::observer(plant, Ts, spec, …)}` is one call for every way to get the gain. The spec is a noise, `design::KalmanNoise{.Q, .R}` (the Kalman gain), error poles, `design::ObserverPoles{p, …}` (placed), or a gain, `design::ObserverGain{.M}` (given). For an encoder sampled slower than the control tick, see [An encoder at a fraction of the tick rate](#an-encoder-at-a-fraction-of-the-tick-rate). |
| ESO, ADRC                               | `design::eso` → `ESO` (observer only); `design::adrc` → `ADRCController` (ESO + PD controller).                  |
| Anti-windup, saturation, `umax`         | Give any law's design a `design::ActuatorLimits`. The law clamps its command to it and holds its memory against the clamp, with nothing else to set. If a stage after the law clamps the command, call `back_calculate(u_sat)`. See [Limits and anti-windup](#limits-and-anti-windup). |
| Bumpless transfer, manual mode, takeover | Call `law.track(u, …)` in place of `law.step(…)` on an LQ law, an MPC, or a SISO law while another source drives the plant. The next `step()` then starts from `u`. An LQR or an LQG has nothing to preload: add `design::Handover{.fade_time}` to `state_feedback`'s options to start it from `u`. See [Bumpless transfer](#bumpless-transfer). |
| `mpcmove`, MPC constraints              | `design::mpc` → `MPC`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`). With `TrackedOutputs{}` (every output), a list of them, or a disturbance model among its options, it holds outputs at `y_ref` and ticks with `step(y_ref, m)`. A disturbance model, which needs a filter, also takes out the offset. With neither `TrackedOutputs` nor a disturbance model, it is a regulator, as `lqr` and `lqg` are: it ticks with `step(m)` and takes no `y_ref`. |
| `ManipulatedVariables` Min/Max, RateMin/RateMax | Min/Max are `design::ActuatorLimits{.lower = {…}, .upper = {…}}`, and RateMin/RateMax are `design::ActuatorRateLimits{.lower = {…}, .upper = {…}}`, per second: MATLAB®'s per-sample RateMax divided by `Ts`. On `mpc` they are hard constraints on `u` and on `Δu` (the rate times `Ts`), and the QP has `Δu` rows only with an `ActuatorRateLimits`. On `state_feedback` they clamp the command and its change from the input applied last tick. A limit left out is unbounded. |
| `OutputVariables` Min/Max, MinECR/MaxECR | Pass `design::OutputLimits{.outputs = {i, …}, .lower = {…}, .upper = {…}}` to `design::mpc`. The QP has rows only for the plant outputs you list, soft by default. `.softness` sets how soft, and 0 makes an end hard. |
| `Weights.OV`, a reference on some outputs | `MPCCost::Qy` weights every output of the plant. `y_ref` is only on the outputs that the target holds: those in a `TrackedOutputs{i, …}`, or in a disturbance model's `.outputs`. The others are weighted toward their values at that steady state. `TrackedOutputs{}` holds every output. With neither a `TrackedOutputs` nor a disturbance model, the MPC is a regulator with no `y_ref`. The target holds at most one output per input. With more references than inputs, MATLAB® settles at a weighted least-squares compromise that holds none of them. Damp asks which outputs `y_ref` holds, so on a plant with more outputs than inputs you list them. A longer list, or `TrackedOutputs{}`, does not compile there. |
| `setterminal`, `Optimizer.MaxIterations` | The terminal cost is the default: the DARE solution for the MPC's own stage cost, which `design::DareCost{}` spells. `design::InvariantSet<NT_max>{.target_margin}` adds its terminal set, with room for `NT_max` rows. `design::TerminalCost{.Qy = …}` opts out to MATLAB®'s default before `setterminal`: the last step is weighted (by `MPCCost::Qy` with `TerminalCost{}`), and nothing past it. Every design certifies that its unconstrained loop is stable (`not_stabilizable` otherwise). `design::QPIterations{n}` sets the solver's iteration limit. |
| `ManipulatedVariables` Target           | `Ru` weights the input's distance from the steady-state target's input by default. `set_input_target(u)` on the runtime replaces that target, and `clear_input_target()` returns to it. |
| `setmpcsignals` MD, measured disturbance | Pass `design::MeasuredDisturbance{.Bd = Bd}` to `mpc`, `state_feedback` (any LQ law), `kalman`, `observer`, or `mhe`, with a continuous `Bd` when the design takes `Ts`. The target is then the steady state under `d` (`target_d` per unit `[d̂; d]`). The tick takes `d` after the reference and its feedforward: `step(y_ref, d, y)`. A filter takes `d` as a known input after `u`, so a disturbance model beside it estimates only the part you do not measure. A regulator holds every output at 0 under `d`, so on a plant with more outputs than inputs it does not compile. List the outputs to hold with `TrackedOutputs{i, …}`, at most one per input, and tick with `y_ref = 0`. |
| `ss(mpcobj)`, the MPC as an LTI block   | `res.to_state_space()` on `design::mpc`'s result is the law while no limit is active, as a block from `[y_ref; y]` to `u` with its filter in it (on a measured state, `y` is `x`). Close it around the plant to get the loop's poles, margins, and DC gain. `res.unconstrained_law()` is the QP's own part, from `[y_ref; d; x]` to `u`. |
| `recursiveLS`, `ForgettingFactor`       | `design::rls<NP>({.memory = τ, .p0}, Ts, …)` → `RLS`. The forgetting is a memory `τ` in seconds, which gives MATLAB®'s factor `λ = e^(−Ts/τ)` per update (`RLSResult::lambda`). With `τ` left out, it never forgets. `design::ParameterLimits` projects `θ` into a box, and `design::InitialEstimate{θ₀, …}` starts it. For a first-order plant's `K` and `τ`, use `design::first_order_plant_estimator({.memory, .p0}, Ts)` → `FirstOrderPlantEstimator`. |
| `fir1`                                  | `design::fir<MaxTaps>({.taps, .cutoff, .type, .window}, Ts)` → `FirFilter` (cutoff in Hz). On the host, `matlab::fir1<MaxTaps>(n, Wn)` accepts MATLAB®'s filter order (`n_taps − 1`) and normalized cutoff `Wn` (`1` = Nyquist). |
| `bode`, `nyquist`, `margin`, `rlocus`   | Include `damp/workbench.hpp` and use `analysis::` or `matlab::bode`.                                            |
| `lsim`, `step`, `forced_response`       | Use `sim::simulate*` on the host.                                                                                |
| `linearize`, `linmod`, `findop`, `operspec`, trim | `design::linearize(f, h, design::OperatingPoint{.x = {…}, .u = {…}})`, or `matlab::linmod(f, h, x, u)`. Without an `OperatingPoint` it linearizes at the origin and about no point: a design on that result is the plain design, and it refuses a model whose output at the origin is not 0. To find a point where the model rests, use `design::trim(f, [h,] design::OperatingPoint{…}, design::FixedStates{i, …}, …)`. An operspec's Known states and inputs are `FixedStates` and `FixedInputs`, and its output targets go in the point's `.y`. `linearize` succeeds at any point and keeps the model's `ẋ` there as the result's `drift` (`linmod` drops it, and MATLAB®'s `linearize` keeps it with `StoreOffsets`). A design that takes the linearization as its plant refuses a point that is not at rest (`DesignStatus::not_at_rest`). You can linearize at the point a converged `trim` found. Where terms that cancel at the point round past the default bound, give `linearize` and `trim` a `design::RestTolerance{.drift = {…}}` (like Drake's `equilibrium_check_tolerance`, but per state). Or pass `lin.to_state_space()` with an `OperatingPoint` option, and state the point yourself. |
| ISR, `float`, no `malloc`               | Include `damp/control.hpp`, deploy with `Law<kRes, float>` or `.as<float>()`, declare the law `constinit`, and call `step()` in the interrupt. To retune from another task, see [Who owns a law](#who-owns-a-law). |

## Coming from MATLAB®

Keep the plant as a `StateSpace` (or `matlab::ss` / `tf`), and discretize it with `discretize` or `matlab::c2d`. Design the law with `design::state_feedback`. `matlab::lqr` and `dlqr` return a bare gain, as MATLAB®'s do, and no runtime takes one (`design::Gain{.K}` makes a law of it). Deploy with `Law<kRes, float>`, or with `LQR law{res.as<float>()}` for a design made at startup, and tick with `law.step(x)`. There is no `lsim` of a gain matrix on the MCU.

`[K,S,e] = lqr(sys,Q,R)` is `design::state_feedback(sys, design::LQRCost{.Q, .R})`. On a discrete plant it solves the DARE. On a continuous plant, with no options, it solves the CARE, and the result is a gain for analysis that no runtime runs. The law for a continuous plant is the sampled-data one, as `lqrd` designs it: `design::state_feedback(sys, Ts, design::LQRCost{.Q, .R})`.

- For integral action, add `design::IntegralAction{.Q}`, with its own weight on the integrators. The design builds the augmented plant.
- For actuator saturation, add `design::ActuatorLimits{.lower, .upper}`, and for a slew limit `design::ActuatorRateLimits{.lower, .upper}`.
- The law clamps to these limits and holds its integrators against them. With a `.tracking_time` in the `IntegralAction`, the integrators unwind by back-calculation instead.
- If a stage after the law clamps the command, report it with `back_calculate()`.
- The same options bound an MPC's `u` and `Δu` over its horizon, beside its `OutputLimits` and `StateLimits`.

A design's options come last in its call, in any order, and are recognized by their type.

## Coming from firmware

One object, one tick. Run the design at compile time or at startup. Do not solve a Riccati equation in the PWM interrupt.

```cpp
#include "damp/control.hpp"
constinit Law<kRes, float> law; // kRes from design::state_feedback with an IntegralAction
// ISR:
auto u = law.step(y_ref, x);    // or update / control / back_calculate / predict
write_pwm(u);                   // one input: a number
```

**PID:** call `design::pid(model, Ts, rule, opts...)` → `PIDController`. The model is an `FOPDT`, a relay test's `Ultimate`, or a continuous plant, and the rule is `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles{…}`. A discrete plant has its own period, so its call leaves out `Ts`: `design::pid(plant, rule, opts...)`, with `LoopShape`, or `Poles{…}` on a plant of one state. For gains you have, call `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`.

The limits are an option of the call, `design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}`, not extra ISR code. Only when a stage after the law clamps the command do you call `back_calculate()`. The actuator limits are all the anti-windup a PID needs: the integral holds against them, or unwinds over an `AntiWindup{.tracking_time}`. On a `::Tunable` or `::Dense` law, you can change gains and limits at run time, between ticks ([Who owns a law](#who-owns-a-law)). Read them, change them, and set them: `auto g = pid.gains(); g.Kp = 2.5f; if (!pid.set_gains(g)) { … }`.

## Coming from Python Control / SciPy

`control.ss`, `control.lqr`, and `control.c2d` map as in the MATLAB® table above. The frequency-domain helpers allocate (`std::vector`), so they are in the host-only `damp/workbench.hpp`. There is no Python runtime: you compile C++ and flash the tick.

## I want to…

| Goal                                         | Start with                                                        | Example                                                                                               |
| -------------------------------------------- | ----------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------- |
| Regulate a plant whose state is measured     | `design::state_feedback` → `StateFeedback` (an `LQR`), `step(x)`  | [`examples/control/pendulum/`](../examples/control/pendulum/)                                         |
| Hold chosen outputs at `y_ref`, trusting the model | `design::state_feedback` or `design::mpc` with `TrackedOutputs` | [`examples/control/cart_pole/`](../examples/control/cart_pole/)                                       |
| Reject a constant disturbance or model offset | `design::state_feedback` with an `IntegralAction`, or with a `KalmanNoise` and a disturbance model | [`examples/control/lqi/`](../examples/control/lqi/), [`heater_lqg/`](../examples/control/heater_lqg/) |
| Feed forward a measured load                 | `design::state_feedback` or `design::mpc` with a `MeasuredDisturbance`; add a disturbance model for the part you do not measure | [`tests/test_measured_disturbance.cpp`](../tests/test_measured_disturbance.cpp) |
| Estimate the state from the readings `y`     | `design::observer(plant, Ts, spec)` → `FixedGainObserver` / `KalmanFilter`. The spec is a noise, error poles, or a gain. For a law, give `design::state_feedback` the same spec among its options | [`tests/test_observer_design.cpp`](../tests/test_observer_design.cpp); for a law, [`examples/control/cart_pole/`](../examples/control/cart_pole/) |
| Estimate `ω` (and a load) from an encoder read slower than the tick | `design::observer` with its gain designed for the reading interval. Call `predict()` every tick and `update()` per reading: [below](#an-encoder-at-a-fraction-of-the-tick-rate) | [`tests/test_observer_design.cpp`](../tests/test_observer_design.cpp) |
| Estimate shaft speed from encoder counts     | `design::encoder_tracker({.bandwidth}, kTs)` → `EncoderTracker` (`predict(dt)` each tick, `update(counts, dt)` per reading; add `design::InterpolatePosition` for sub-count position) | [`examples/estimation/encoder_velocity/`](../examples/estimation/encoder_velocity/) |
| Estimate the state within limits             | `design::mhe` with `StateLimits` → `MHE` (a level ≥ 0, for example, soft or hard). It takes the same delays, measured disturbances, and disturbance models as `kalman`. A disturbance model makes it offset-free, with `d̂` in the window, and a `DisturbanceLimits` bounds `d̂`. `predict(u)` / `update(y)` is the low-latency tick. A `RecursiveArrival` propagates the arrival weight from a `P₀` | [`tests/test_mhe.cpp`](../tests/test_mhe.cpp) |
| Estimate a lumped disturbance from `y` and `u` | `design::eso` → `ESO` (no plant `A`, `B`, `C`)                  | [`inc/damp/estimation/eso.hpp`](../inc/damp/estimation/eso.hpp)                                       |
| Estimate an input disturbance using a plant model | `design::dob({.bandwidth, .leak_time}, Ts)` → `DOB`, or `design::classical_dob<NQ>(plant, Ts, design::ClassicalDOBSpec{.q_bandwidth})` (`Pₙ⁻¹·Q`) → `ClassicalDOB`; a `DisturbanceLimits` bounds `d̂` | [`tests/test_dob.cpp`](../tests/test_dob.cpp) |
| Lock to a grid or a tone (phase and frequency) | `design::pll({.frequency, .bandwidth, .damping}, Ts)` → `ThreePhasePLL`. `design::SinglePhase{}` or `design::PositiveSequence{}` among the options gives a `SinglePhasePLL` or a `DSOGIPLL`, and a `FrequencyLimits` sets the band it stays in | [`tests/test_pll.cpp`](../tests/test_pll.cpp); [`inc/damp/filters/pll.hpp`](../inc/damp/filters/pll.hpp) |
| Track a tone's frequency without a nominal one | `design::sogi_fll({.frequency}, Ts)` → `SOGIFLL`; a `FrequencyLimits` sets the band it stays in | [`tests/test_sogi.cpp`](../tests/test_sogi.cpp); [`inc/damp/filters/sogi.hpp`](../inc/damp/filters/sogi.hpp) |
| Differentiate a noisy signal                 | `design::exact_differentiator({.second_derivative}, Ts)` → `RobustExactDifferentiator`, from a bound on the second derivative | [`tests/test_differentiator.cpp`](../tests/test_differentiator.cpp); [`inc/damp/filters/differentiator.hpp`](../inc/damp/filters/differentiator.hpp) |
| Estimate a nonlinear plant's state from `y`  | `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0, P0}` or `UnscentedKalmanFilter`, on the plant's `Dynamics` `f`. `.Q` is a density, as `design::kalman` reads it. Each reading gives its `Measurement` `h` and its `R`: `update(h, y, R)`. Both carry the factor of `P`, as `KalmanFilter` does | [`tests/test_dynamics_model.cpp`](../tests/test_dynamics_model.cpp) |
| Estimate attitude from an IMU                | `design::eskf_imu` / `design::eskf_marg` with a `design::AttitudeNoise{.gyro_density, .gyro_bias_walk, .accel_std, .mag_std}` → `ESKFOrientationFilter`, which integrates the densities over each step's `dt`. With a gain alone: `design::complementary({.tau})` → `ComplementaryFilter<T>`, `design::mahony({.Kp, .Ki})` → `MahonyFilter`, or `design::madgwick({.gyro_error})` (or `{.beta}`) → `MadgwickFilter` | [`examples/estimation/eskf/`](../examples/estimation/eskf/) |
| Navigate using IMU, GPS, and heading fixes   | `design::ins_eskf` with `design::InsNoise{…}` → `InsNavigator`. Call `predict(imu, dt)` on every IMU sample, and `update_position` / `update_heading` on each fix | [`examples/estimation/ins_navigator/`](../examples/estimation/ins_navigator/) |
| Fuse one reading with its rate               | `design::complementary({.tau}, design::ScalarEstimate{})` → `ComplementaryFilter<T, T>`, `step(measurement, rate, dt)` | [`tests/test_simple_filters.cpp`](../tests/test_simple_filters.cpp) |
| Identify plant parameters online             | `design::rls<NP>({.memory = τ, .p0}, Ts, …)` → `RLS`, its memory in seconds, with a `ParameterLimits` box and an `InitialEstimate` among its options. `design::state_variable_filter({.corner}, Ts)` → `StateVariableFilter`. For a first-order plant's `K` and `τ`, `design::first_order_plant_estimator` → `FirstOrderPlantEstimator`. For drift of its residual, `design::parameter_drift_monitor({.fast_time, .slow_time}, Ts)` → `ParameterDriftMonitor`. For a test signal, `design::prbs({.amplitude, .lfsr_order, .clock_period_s}, Ts)` → `PRBS` | [`examples/estimation/fo_plant_inertia/`](../examples/estimation/fo_plant_inertia/) |
| Run a SISO loop with ADRC (ESO + PD)         | `design::adrc` → `ADRCController`                                 | [`examples/control/adrc/`](../examples/control/adrc/)                                                 |
| Enforce actuator, output, or state limits    | Give any law's design an `ActuatorLimits`: the law clamps to it, and its memory holds against the clamp. For outputs and states, `design::mpc` with `OutputLimits` / `StateLimits`. For a clamp after the law, call `back_calculate()` | [`examples/control/heater_mpc/`](../examples/control/heater_mpc/), [`heater_lqg/`](../examples/control/heater_lqg/) |
| Run a SISO PID loop                          | `design::pid(model, Ts, rule)` → `PIDController`                  | [`examples/control/pid/`](../examples/control/pid/)                                                   |
| Control a nonlinear plant                    | Write it as a `Dynamics` and a `Measurement`. `design::trim` finds the point where it rests, and `design::linearize` linearizes it there (or at the origin). The linearization is the linear design's plant, and a point that is not at rest is refused (`not_at_rest`; see `LinearizationResult::drift`). An EKF or a UKF estimates on the nonlinear model itself | [`examples/control/cart_pole/`](../examples/control/cart_pole/) SIL; [`pendulum/`](../examples/control/pendulum/) trims and linearizes again at startup |
| Compute frequency response, Bode plots, and margins | Include `damp/workbench.hpp` and call `analysis::loop_response` and `analysis::disk_margin` on the loop closed from a design's `to_state_space()` | [`examples/control/workflow_end_to_end/`](../examples/control/workflow_end_to_end/) |

Start by copying an example folder. Its SIL calls the same tick as its sketch.

### Filters, signals, and I/O

| Goal | Start with | Example |
| --- | --- | --- |
| Filter a noisy reading | `design::lowpass<N>({.cutoff}, Ts)` → `LowPass`, a Butterworth of order `N` (1 to 4), its cutoff in Hz. `design::lowpass_sections<N>` → `BiquadCascade` takes any order, and `design::lowpass_1st` → `FirstOrderSection` is the first-order section | [`examples/control/lpf/`](../examples/control/lpf/); [`inc/damp/filters/lowpass.hpp`](../inc/damp/filters/lowpass.hpp), [`inc/damp/filters/first_order_section.hpp`](../inc/damp/filters/first_order_section.hpp), [`inc/damp/filters/filters.hpp`](../inc/damp/filters/filters.hpp) (a table of every filter) |
| Notch out one frequency, or shape a band | `design::notch({.center, .Q}, Ts)` or `design::bandpass` → `Biquad`. `design::highpass_1st`, `highpass_2nd`, and `highpass_sections<N>` remove a slow drift, and `design::peaking({.frequency, .gain_db, .Q}, Ts)`, `lowshelf`, and `highshelf` boost or cut a band | [`inc/damp/filters/iir_design.hpp`](../inc/damp/filters/iir_design.hpp), [`inc/damp/filters/biquad.hpp`](../inc/damp/filters/biquad.hpp) |
| Run a filter you have as a transfer function | `design::second_order_sections(tf, Ts)` → `BiquadCascade`, from a `TransferFunction` or a `ZPK` in z | [`inc/damp/filters/second_order_sections.hpp`](../inc/damp/filters/second_order_sections.hpp) |
| Filter with linear phase, or with weights that adapt | `design::fir<MaxTaps>({.taps, .cutoff, .type, .window}, Ts)` → `FirFilter`. `NlmsFilter<MaxTaps>` learns its weights from a desired signal, `step(x, d)` | [`inc/damp/filters/fir.hpp`](../inc/damp/filters/fir.hpp) |
| Average out a ripple and its harmonics | `MovingAverage<MaxN> avg{comb_notch_window(f, Ts)}`: the window nulls `f` and its harmonics and keeps the average. `MovingAverage<MaxN>{n}` averages any `n` samples | [`inc/damp/filters/moving_average.hpp`](../inc/damp/filters/moving_average.hpp) |
| Drop a spike | `MedianFilter<MaxN>{n}`, the median of the last `n` samples (`MaxN` of them when `n` is left out) | [`inc/damp/filters/median.hpp`](../inc/damp/filters/median.hpp) |
| Delay a signal, or model a delay | `Delay<MaxDelay>` holds whole samples, set with `set_delay(samples)` or `set_delay(seconds, Ts)`. `design::pade_delay_1st({.delay})` and `pade_delay_2nd` approximate e^(−sT) as a transfer function. For a delay in the plant, see [Delays](#delays) | [`inc/damp/filters/delay.hpp`](../inc/damp/filters/delay.hpp), [`inc/damp/filters/pade.hpp`](../inc/damp/filters/pade.hpp) |
| Get a sine wave's quadrature signal | `SOGI` or `MSTOGI`, `step(v, {.frequency, .gain}, Ts)`: the band-passed signal and the same signal 90° behind. `MSTOGI` also takes a DC offset out of the second one | [`tests/test_sogi.cpp`](../tests/test_sogi.cpp); [`inc/damp/filters/sogi.hpp`](../inc/damp/filters/sogi.hpp) |
| Measure one frequency, or a signal's harmonics and THD | `Goertzel{f, Ts, block_size}` gives the amplitude and phase at `f`. `HarmonicAnalyzer<K>{f0, Ts, block_size}` gives them for the fundamental and its harmonics up to `K`, with the fundamental's `rms()` and the `thd()`. Both take one sample at a time with `push(x)`, which returns true when a block is complete | [`inc/damp/filters/spectral.hpp`](../inc/damp/filters/spectral.hpp) |
| Limit how fast a command moves | `SlewLimiter{rate}` or `SlewLimiter{rate_up, rate_down}`, in units per second, `limiter(target, dt)`. On a law's own command, give its design an `ActuatorRateLimits`, so that the law's memory holds against the limit | [`inc/damp/toolbox/conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Ignore noise around zero, or compensate an actuator's dead zone | `deadband(x, band)` gives 0 inside the band. `inverse_deadband(x, lower, upper, threshold)` adds the offset that moves the actuator, and `inverse_deadband_soft` and `inverse_deadband_sine` add it smoothly | [`inc/damp/toolbox/conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Switch on a noisy threshold without chatter | `Hysteresis{low, high}`: true above `high`, until the input falls below `low` | [`inc/damp/toolbox/conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Turn ADC counts into units and catch a broken wire | `io::AnalogInput<float>{two_point_cal(raw0, eng0, raw1, eng1), RangeMonitor<float>{…}}`: `step(raw)` returns the value in units, and `faulted()` says that the raw reading is in a wire-fault band. `io::RedundantAnalogPair` cross-checks two channels | [`inc/damp/toolbox/io.hpp`](../inc/damp/toolbox/io.hpp), [`inc/damp/toolbox/scaling.hpp`](../inc/damp/toolbox/scaling.hpp), [`inc/damp/toolbox/conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Linearize a sensor or an actuator from a table | `Lut1D`, `Lut2D`, or `Lut3D`, interpolated between breakpoints. `AdaptiveLut1D` and `AdaptiveLut2D` also learn: `observe(x, measured)` updates the nearest cell | [`inc/damp/toolbox/lookup.hpp`](../inc/damp/toolbox/lookup.hpp) |
| Read an NTC thermistor | `design::thermistor_beta(r0, t0_K, beta)` or `design::steinhart_hart(p1, p2, p3)` → `Thermistor`, `celsius(ohms)` | [`inc/damp/toolbox/thermistor.hpp`](../inc/damp/toolbox/thermistor.hpp) |
| Debounce an input, time a fault | `Debounce{stable_time}` and `OnDelayTimer{delay}`, both ticked with `(in, dt)`. The same header has off-delay and pulse timers, edges, a latch, a toggle, and a counter. `io::Button` is a debounced push-button with its edges and a hold | [`inc/damp/toolbox/logic.hpp`](../inc/damp/toolbox/logic.hpp), [`inc/damp/toolbox/io.hpp`](../inc/damp/toolbox/io.hpp) |
| Run a task every so often, or time out | `Periodic{period}` is true once per period, `Timeout{duration}` expires unless it is reset, and `Stopwatch` measures elapsed time. Each takes the time since its last call | [`inc/damp/toolbox/timing.hpp`](../inc/damp/toolbox/timing.hpp) |
| Port IEC 61131-3 logic | `plc::TON`, `TOF`, `TP`, `CTU`, `SR`, `R_TRIG`, and the other standard blocks, with their PLC names and outputs | [`inc/damp/toolbox/iec61131.hpp`](../inc/damp/toolbox/iec61131.hpp) |
| Turn a joystick into a command | `io::AxisInput{cal, deadzone, expo}`: calibration, center dead zone, and response curve. `io::differential_drive(throttle, turn)` mixes two axes into left and right tracks | [`inc/damp/toolbox/io.hpp`](../inc/damp/toolbox/io.hpp) |
| Clamp a vector channel by channel | `Bounds<N>{.lower = {…}, .upper = {…}}`, `saturate(x)`, and `contains(x)`. It is the type of every law's limits | [`inc/damp/toolbox/bounds.hpp`](../inc/damp/toolbox/bounds.hpp) |
| Send a motion profile to a servo drive | `rotary_gearbox(ratio)` or `linear_screw(lead)` → `ServoAxis`, from joint units to motor turns and torque. `ServoBank<NAxes>` does it for several axes, with a `ConstantInertiaFeedforward` for the torque | [`inc/damp/toolbox/actuator.hpp`](../inc/damp/toolbox/actuator.hpp) |

## Delays

A delay is an option of a design on the continuous plant with `Ts`, not a parameter of the law's tick.

**Input delay (`InputDelay`):**

- `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})` takes it, and so do `kalman`, `observer`, `mhe`, and `mpc`.
- The delay is `θ ≤ N·Ts`, held in `N` delay states per input. `InputDelay{θ}` is `N = 1`, and `InputDelay<N, ColVec<NU>>{{θ₁, θ₂}}` gives each input its own delay.
- Give the design the plant's own cost and noise. The cost is discretized exactly on the delayed model.
- The delay states are the commands still on their way to the plant. A law on the measured state holds them itself, so its `update(x)` takes the plant's state alone. A law with a filter carries them in the filter.
- An `MHE` holds them too, and its window reads them as known inputs, so its QP is the plant's size.
- With an `InputDisturbance`, the disturbance adds to `u` on its way through the delay states, so the `MHE`'s window estimates the delay states too.
- For a delay of many samples, use a slower `Ts` or a `SmithPredictor`.
- You can also build the delay into a discrete model, `discretize(sys, Ts, design::InputDelay<N>{θ})`, and design on it as on any plant. Its delay states are then part of the measured state, and its noise names `G`, because no noise drives the delay states.

**Measurement delay (`OutputDelay`):**

- `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})` takes it. So do `observer` (its gain from a noise, placed, or given), `mhe` (its window reads each late reading at the state it was taken at), and `state_feedback` or `mpc` with a filter.
- The reading that arrives now was taken `θ` ago.
- The filter holds the readings on their way in `N` delay states per output, and estimates the current state.
- The law's gain and the MPC's QP read none of these delay states.
- `OutputDelay<N, ColVec<NY>>{{θ₁, θ₂}}` gives each output its own delay. One design can take both an `InputDelay` and an `OutputDelay`.
- `discretize(sys, Ts, design::InputDelay{θu}, design::OutputDelay{θy})` gives a discrete model with both built in, to design on as on any plant.

## An encoder at a fraction of the tick rate

The encoder gives an angle `θ`, and the law needs the speed `ω` and perhaps a load `d`. A full-order filter on `[θ, ω]` (with an `InputDisturbance`, on `d` too) carries `θ̂ += ω̂·Ts` through each `predict()`, so `θ̂` moves with `ω̂` on every control tick. A reading then corrects `θ̂`, `ω̂`, and `d̂` together through the gain. Call `predict()` every tick, and `update()` only when a reading arrives. Design the gain for the reading interval, `N·Ts`, and run it on the model of the tick:

```cpp
constexpr double Ts = 1e-3; // the control tick
constexpr int    N = 8;     // an encoder reading every 8 ticks
constexpr auto at_reading = design::observer(axis, N * Ts, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});
constexpr auto encoder = design::observer(axis, Ts, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{});
static constinit Law<encoder, float> enc;

// each tick:
if (reading_ready) {
    enc.update(ColVec{theta});
}
const float u = law(enc.state_estimate(), enc.disturbance_estimate());
enc.predict(ColVec{u});
```

Between readings the model runs `N` ticks, and `A_Ts^N = A_{N·Ts}`. From one reading to the next, the error therefore contracts by `(I − M·C)·A_{N·Ts}`, whose eigenvalues are the poles you placed. A gain designed at `Ts` and updated every `N` ticks gives `(I − M·C)·A_Ts^N` instead, whose eigenvalues are not the poles you placed. With a reading every tick (`N = 1`) and two poles at `−bw` on the double integrator, the gain is that of ODrive's encoder PLL (`kp ≈ 2·bw`, `ki ≈ bw²`).

- A reduced-order observer estimates only the unread states and takes `θ` from the reading as it is. It has no `θ̂` to carry between readings.
- It holds the last `θ`, which lags by `ω` times the time since the reading, up to `N − 1` ticks, and it jumps at the next reading.
- The full-order filter's `θ̂` follows `θ` at every tick, and a reading's correction is small once the estimate has settled (`tests/test_observer_design.cpp`).

When readings arrive at no fixed interval, the right gain depends on the time since the last one. Design the filter from a noise, `design::observer(axis, Ts, design::KalmanNoise{.Q = Qc, .R = sigma2}, design::InputDisturbance{.walk = q_d})`, and run it as `Law<kRes, float>::Recursive`, the `KalmanFilter`. Its covariance grows on each tick without a reading, and the next update sizes its gain from it.

## LQR with TrackedOutputs, or LQI

Both can hold an output at `y_ref`. They differ in what a load or a model error does to it.

- **TrackedOutputs + LQR / LQG / MPC** uses the model's steady-state maps $`x^* = N_x y_{\mathrm{ref}}`$ and $`u^* = N_u y_{\mathrm{ref}}`$, the design's target (`res.target`). It is offset-free only if the model is right and there is no unmodeled load. An MPC weights every output, and pulls the ones that `y_ref` does not name toward $`C x^*`$.
- **LQI / LQGI** adds an integrator on $`y_{\mathrm{ref}} - C_i y`$ beside the same feedforward. `.reference_weight` scales the feedforward: 1 by default, 0 for the integrators alone (MATLAB®'s `lqi`), or a value between for a softer step. The output settles at `y_ref` at any weight. The integrator takes out a constant disturbance and a constant model error. Use this when the plant will not match the design model.
- **LQG / MPC with a disturbance model** estimates a disturbance, and moves the steady-state target with the estimate to hold `y_ref`. It does the same job as LQI when a disturbance model fits the plant. Use the MPC when the actuator or output limits are active.
- **Some of each:** `TrackedOutputs{{0, 1}}` names the outputs that `y_ref` holds, at most one per input. An `IntegralAction` or a disturbance model beside it acts on all of them, or on the ones in its own `.outputs`:

```cpp
// An integrator takes out output 0's offset, and the estimated load takes out output 1's.
design::state_feedback(plant, kTs, cost, noise,
    design::TrackedOutputs{{0, 1}},
    design::IntegralAction{.Q = 5.0, .outputs = {0}},
    design::InputDisturbance{.outputs = {1}, .walk = walk});
```

Without the `InputDisturbance`, output 1 has the feedforward alone, and a load leaves an offset on it.

## The laws at a glance

The tables below list what each runtime measures, the references and limits it takes, and what it does when its command is clamped, by its own limits or after the law (`back_calculate`). Every runtime has `valid()`. One built from a design that failed sends 0 (an MPC holds its input), and it does not compile when it is constant-evaluated. Nothing faults at run time. A NaN or ±Inf parameter is refused, as any other parameter out of its domain is. A reading is not checked on the tick: a NaN measurement gives a NaN command, so check readings with `damp::isfinite` before the tick ([known limitations](known_limitations.md)).

### State-space laws

- The five LQ rows are one runtime, `StateFeedback`. It deduces from any LQ design (`StateFeedback law{res}`, or `Law<kRes, T>`) and has the members that its design needs.
- `LQR`, `LQG`, `LQI`, and `LQGI` name what the options produce. Each is an alias of `StateFeedback` that refuses another kind's design. `LQG law{res}` on an LQI's design does not compile, and the message lists the options that an LQG's design has.
- The two MPC rows are also one runtime, `MPC`. It deduces from any `design::mpc`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`).

| Runtime | Measures | References | Limits | Saturation & `back_calculate` |
|---|---|---|---|---|
| `LQR` | State `x`: `update(x)` | None (a regulator), or `y_ref` on the outputs of a `TrackedOutputs`; optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `demand` | `back_calculate()`; `predict()` shifts the `InputDelay`'s delay states |
| `LQG` | Output `y`, through a filter: `update(y)` | None (a regulator), or `y_ref` on the outputs of a `TrackedOutputs`; optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `demand` | `back_calculate()`; the filter runs on the applied input |
| `LQI` | State `x`: `update(x)` | `y_ref` on the integrated outputs, or on the `TrackedOutputs` beside them; optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `integral`, `demand` | `ξ` holds against the actuator and move clamps by itself, or unwinds over `tracking_time`; `back_calculate()` |
| `LQGI` | Output `y`, through a filter (on `[x; d]` with a disturbance model): `update(y)` | `y_ref` on the integrated outputs, or on the `TrackedOutputs` beside them; optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `integral`, `demand` (`disturbance` with a disturbance model) | `ξ` holds against the actuator and move clamps by itself, or unwinds over `tracking_time`; `back_calculate()`; the filter runs on the applied input |
| `LQG` with a disturbance model | Output `y`, through a filter on `[x; d]`: `update(y)` | `y_ref` on the controlled outputs; optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `demand`, `disturbance` | `back_calculate()`; the filter runs on the applied input |
| `MPC` | State `x`: `update(x)`, or output `y` through a filter: `update(y)` | None (a regulator), or `y_ref`, held or previewed, on the outputs of a `TrackedOutputs`; optional `x_ref`/`u_ref`; measured disturbance `d`; input target | `actuator`, `actuator_rate`, `output`, `state` | `back_calculate()`; `last_qp_status()`; a filter runs on the applied input |
| `MPC` with a disturbance model | Output `y`, through a filter on `[x; d]`: `update(y)` | `y_ref`, held or previewed, on the outputs that a `TrackedOutputs` or the disturbance model lists (every output where neither lists any); optional `x_ref`/`u_ref`; measured disturbance `d`; input target | `actuator`, `actuator_rate`, `output`, `state`, `disturbance` | `back_calculate()`; `last_qp_status()`; the filter runs on the applied input |

- Every law in this table reads its run-time limits with `limits()` and sets them with `set_limits()`. The **Limits** column lists its fields.
- An LQ law's limits are a `StateFeedbackLimits` (`actuator`, `actuator_rate`, `integral`, `demand`, `disturbance`), and an MPC's an `MPCLimits` (`actuator`, `actuator_rate`, `output`, `state`, `disturbance`).
- A field the law does not have is empty: `actuator_rate` without an `ActuatorRateLimits`, `integral` without integrators, `disturbance` without a disturbance model.
- A design's result holds the limits its law starts with in the same struct, `res.limits`.
- At run time: `auto lim = mpc.limits(); lim.output.upper(0) = v_max; mpc.set_limits(lim);`.
- On an `MPC`, the QP weights every output of the plant. `output` and `state` bound only the outputs that an `OutputLimits` lists and the states that a `StateLimits` lists, soft by default.
- The terminal ingredient (the DARE cost by default, an `InvariantSet`, or a `TerminalCost`) is part of the design.
- With an `InvariantSet`, `set_limits()` refuses a change of `actuator`, `actuator_rate`, or `output`, because the set was built for those limits.

### SISO laws

| Runtime | Tick | Reference | Limits | Saturation & `back_calculate` |
|---|---|---|---|---|
| `PIDController` (PID), `PIController` | `step(r, y)` at design `Ts`, or `step(r, y, dt)` at measured period | `r`, with setpoint weights `b`, `c` | `actuator`, `actuator_rate`, `integral` | The integral holds (`tracking_time = 0`) or unwinds over `tracking_time`; `back_calculate()`; `track(u, r, y)` |
| `PDController` | `step(r, y)` or `step(r, y, dt)` | `r`, with setpoint weights `b`, `c` | `actuator`, `actuator_rate` | `back_calculate()` only sets the input the next move starts from; `track(u, r, y)` |
| `PController` | `step(r, y)` or `step(r, y, dt)` | `r`, with setpoint weight `b` | `actuator`, `actuator_rate` | `back_calculate()` only sets the input the next move starts from; `track(u, r, y)` |
| `LeadLagController` (1 section), `LeadLagController<T, 2>` (`lead_lag`: lead then lag) | `step(e)` or `step(r, y)` | Error `e` or `(r, y)` | `actuator`, `actuator_rate` | The last section's recursion runs on the clamped output; `back_calculate()`; `track(u, r, y)`, `track(u, e)` |
| `PRController` (1 resonance), `PRController<T, NH>` (`Harmonics{1, 5, 7}`) | `step(e)` or `step(r, y)` | Error `e` or `(r, y)` | `actuator`, `actuator_rate`, `resonant` | Resonant terms hold (`tracking_time = 0`) in listed order, or unwind over `AntiWindup{.tracking_time}`, with their sum bounded by `AntiWindup{.limits}`; `back_calculate()`; `track(u, r, y)`, `track(u, e)`; `set_frequency()` |
| `RepetitiveController` | `step(e)` | Error `e` | None (it adds to another law's command: the clamp is on the sum) | `back_calculate()`; `track(u, e)` |
| `SmithPredictor` | `step(r, y)` | `r` | The primary law's: `limits()` and `set_limits()` forward to it | `back_calculate()` reaches the internal models and the primary law; `track(u, r, y)` |
| `ADRCController` | `step(r, y)` | `r` | `actuator`, `actuator_rate` | The observer runs on the clamped command; `back_calculate()`; `track(u, r, y)` runs the observer on `u` |
| `SMCController` | `step(r, y)` | `r` | `actuator`, `actuator_rate` (the output is also within `±k/b₀`) | `back_calculate()` only sets the input the next move starts from; `track(u, r, y)` |
| `STSMCController` | `step(r, y)` or `step_sliding(s)` | `r`, or sliding variable `s` | `actuator`, `actuator_rate` | The integral state `v` holds against the clamp; `back_calculate()`; `track(u, r, y)`, `track_sliding(u, s)` |
| `ExtremumSeekingController` | `step(J, valid)` | None | `actuator` (`û + dither`), `operating_point` (`û`) | `back_calculate()`; `track(u)` starts `û` from `u` |

**PID runtimes:**

- The PID rows are one runtime, `PIDController<T, Mode>`, and aliases name its narrower modes (`PIController`, `PDController`, `PController`).
- `PIDController pid{res}` deduces a PID from a design.
- `Law<kRes, T>` of a `constexpr` design is the narrowest mode its gains need, with only the terms they hold: a `Kp`, `b`, `c`, `Tf`, or `tracking_time` at an exact 0 or 1 is no member and no code.
- That `Law` holds its gains and limits as constants of the type. `::Tunable` holds them as members in the same structure, and its `set_gains()` refuses a gain that needs a term the design left out. `::Dense` is the full PID.
- Read its limits with `limits()` and set them with `set_limits()`. They are a `design::PIDLimits` (`actuator`, `actuator_rate`, `integral`), which starts from the design's `ActuatorLimits`, `ActuatorRateLimits`, and `AntiWindup{.limits}`.
- Read its gains with `gains()` and set them with `set_gains()`. They are the continuous `design::PIDGains` (`Kp`, `Ki`, `Kd`, `Tf`, `b`, `c`, `tracking_time`).
- Both setters refuse a value that is not finite or not in range: they return `false` and change nothing.
- The integral is stored as the I term, in `u`'s units, so a new `Ki` does not bump the command.

**Other SISO runtimes:**

- `PRController` and `LeadLagController` read and set their limits the same way, as a `design::PRLimits` or a `design::LeadLagLimits`. Both hold `actuator` and `actuator_rate`, from the design's `ActuatorLimits` and `ActuatorRateLimits`. `PRLimits` also holds `resonant`, the limit on the sum of the resonant terms, from `AntiWindup{.limits}`.
- They read and set their gains with `gains()` and `set_gains()`: a `design::PRGains`, or a `design::LeadLagGains` per section. A `PRGains` carries the `tracking_time` of the design's `AntiWindup`, as a `PIDGains` does. `set_frequency()` sets a PR law's ω₀ alone.
- `SMCController`, `STSMCController`, `ADRCController`, and `ExtremumSeekingController` read and set their limits the same way. SMC, STSMC, and ADRC have `actuator` and `actuator_rate`, and ESC has `actuator` and `operating_point` (the limit on `û`). ESC takes no move limit, because one would clip its dither. SMC, STSMC, and ADRC also have `gains()` and `set_gains()`.
- A `SmithPredictor`'s limits are its primary law's, and a `Cascade`'s are its inner law's.

### Composition and safety filter

| Runtime | Tick | Limits | Saturation & `back_calculate` |
|---|---|---|---|
| `Cascade` | `step(r, y_outer, y_inner)` | The inner law's (`limits()`, `set_limits()`); the outer law's are its own | `back_calculate()`; the outer law holds while the inner command is on its actuator limit or its move limit; `track(u, r, y_outer, y_inner)` |
| `SwitchedController` | `set_mode()`, `step(r, y)`, `inject(u)` | `actuator`: the active law's, and `set_limits()` sets it on every law | `back_calculate()` goes to the active law. A law switched in tracks the last applied command, and its first step returns that command where the law has the memory to (a PID's integral, a super-twisting law's `v`); `track(u, r, y)` |
| `ActionGovernor` | `filter(u_des)` | `A·u ≤ b` (box, affine, or CBF rows); `set_limits(b)` each tick | If the projection fails, it sends the last safe `u` |

## Limits and anti-windup

Every law follows the same contract:

- **The actuator limit** is a `Bounds` (`{.lower = -12.0, .upper = 12.0}`), unbounded by default. Every law that has one takes it among its design's options, as `design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}`.
  - A limit that is not a box (an end not finite, or lower above upper) is refused.
  - To move a limit at run time, read the limits with `limits()` and set them with `set_limits(lim)`: `auto l = law.limits(); l.actuator = {…}; law.set_limits(l);`. `set_limits()` refuses a limit that is not a box: it returns `false` and changes nothing.
  - An experiment takes the limit the same way: `design::relay_test`'s `ActuatorLimits`, which `RelayAutotuner::limits()`/`set_limits()` read and move.
  - So does a PLL: `design::pll`'s `FrequencyLimits` bounds the frequency it tracks, in Hz, which `pll.limits()`/`set_limits()` read and move. Left out, it is half the nominal frequency on either side.
- **The tick returns a command inside its limits**, and the law's memory holds against that clamp with nothing else to set.
  - An integral does not run on behind the clamp.
  - An observer or an internal model takes the clamped command as the input applied.
- **A clamp after the law** is reported with `back_calculate(u_sat, u_ff = {})`. `u_sat` is what the plant received, and `u_ff` is what was added to the law's command before the clamp. The law's memory holds against that clamp the same way.
- **The move limit** is a `design::ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}}`, a rate in `u`'s units per second. The LQ laws, the MPC, and every SISO law take one, except the ESC and the `RepetitiveController`.
  - The move from the input applied last tick is clamped to the rate times the tick's period: ±0.2 a tick at `Ts = 0.01`.
  - The input applied last tick is the last command, `u_sat − u_ff` after a `back_calculate()`, or the `u` of a `track()`. It is 0 after construction and after `reset()`.
  - The command is then clamped into the actuator limit, which wins where the two do not meet. An MPC has both as rows of its QP instead.
  - Read it and set it per second, as `limits().actuator_rate`. The law's memory holds against it as against the actuator limit.
  - A PID's `step(r, y, dt)` multiplies the rate by that measured `dt`.
- **A limit the design leaves out costs nothing** on a `constexpr` design's `Law<kRes, T>` and its `::Tunable`: no clamp in the tick and no RAM.
  - `limits()` reads it back unbounded, and the `::Tunable`'s `set_limits()` refuses to add it: it returns `false` and changes nothing.
  - That holds for the actuator limit, the move limit, a PID's integral limit, a PR's resonant limit, an LQ law's integrator and demand limits, the `DisturbanceLimits` of an LQG or MPC with a disturbance model, and an ESC's `OperatingPointLimits`.
  - The `Law` holds the limits it has as constants of the type, with no `set_limits()`. An MPC's `Law` keeps them in RAM with its QP data.
  - For a law that must gain a limit at run time, use `::Dense`. It holds every limit, unbounded until set. A design made at startup deploys as `::Dense` too.

| Law | Limit options | Anti-windup behavior |
| --- | --- | --- |
| `PIDController`, `PIController` | On `design::pid`: `ActuatorLimits`, `ActuatorRateLimits`, `AntiWindup{.limits}`; runtime `set_limits()` | The integral gives back what the tick added, up to what the clamp cut off (conditional integration). With an `AntiWindup{.tracking_time}` it unwinds by back-calculation instead |
| `LQR`, `LQI`, `LQG`, `LQGI` | `ActuatorLimits`, `ActuatorRateLimits`, `IntegralAction::limits`, `DemandLimit`, `DisturbanceLimits`; runtime `set_limits()` | The integrators take only the part of their step that leaves the command on the clamp (conditional integration). With a `tracking_time` in the `IntegralAction` they unwind by back-calculation instead. The filter and the delay states move on the clamped command. With a disturbance model, `d̂` stays in `limits().disturbance` |
| `MPC` | `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `DisturbanceLimits`; runtime `set_limits()` | By construction: the limits are constraints of the QP. With a disturbance model, `d̂` stays in `limits().disturbance` |
| `ADRCController` | On `design::adrc`: `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | The ESO runs on the clamped command |
| `STSMCController` | On `design::stsmc`: `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | The integral state `v` holds against the clamp |
| `LeadLagController` | `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | The last section's recursion runs on the clamped output |
| `PRController` | On `design::pr`: `ActuatorLimits`, `ActuatorRateLimits`, `AntiWindup{.limits}`; runtime `set_limits()` | The resonant terms give back what the tick added (`tracking_time = 0`), in the order listed and never more in all than the clamp cut off. With an `AntiWindup{.tracking_time}` they unwind instead |
| `SMCController` | On `design::smc`: `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | Nothing to hold: it keeps only the last error |
| `ExtremumSeekingController` | On `design::esc`: `ActuatorLimits` (on `û + dither` and `û`), `OperatingPointLimits` (on `û` alone); runtime `set_limits()`. No `ActuatorRateLimits`: it would clip the dither | The operating point `û` stays inside its limits, and follows a clamp reported with `back_calculate()` |
| `SmithPredictor` | Forwards `limits()` and `set_limits()` to the primary law | The primary law's memory; the internal models run on the input reported |
| `RepetitiveController` | None (returns an additive correction) | A sample that the clamp cut off is not learned |
| `ClassicalDOB` | `DisturbanceLimits`, on `d̂` alone; the command it returns is not clamped | The estimate takes the input reported |
| `Cascade` | Inner law's limits (`limits()`, `set_limits()`); outer law keeps its own | The outer law holds at the last command the inner loop could follow, while the inner command is on its actuator limit or its move limit |

A limit on a law's memory is in that memory's units. `PIDLimits::integral` bounds a PID's I term, in output units. `IntegralAction::limits` (`limits().integral` at run time) bounds `ξ ≈ ∫e·dt` on the LQ laws. `DisturbanceLimits` (`limits().disturbance`) bounds `d̂`, in `d`'s units, on an LQG, an MPC, or an MHE with a disturbance model, and on a DOB. An `ActuatorRateLimits` is a rate per second on every law that takes one, as a `SlewLimiter`'s rates are, and each runtime multiplies it by its period.

A limit on a **state** or an **output** needs a prediction:

- `design::mpc` takes an `OutputLimits` on any output and a `StateLimits` on any state, soft or hard.
- `design::mhe` takes a `StateLimits` on any of the plant's states, soft or hard, which `set_limits()` moves at run time.
- An `ActionGovernor` goes around any law.

A `DemandLimit` among an LQ design's options is not one of these:

- It bounds what the gain's outer terms ask of a state, with the gain read as a cascade. An example is the lean that a balancing robot's position and integral terms ask for.
- The integrators hold against it as against the `ActuatorLimits`, or unwind with a `tracking_time`.
- It is a heuristic on the gain: nothing certifies the loop while this clamp is active.
- [demand_lim.md](demand_lim.md) derives it, with its limits and the published work nearest to it.

**References and feedforward** are also the same across laws:

- A SISO law takes its reference as `r`. A state-feedback law or an MPC takes `y_ref`, one entry per tracked output. A regulator takes no `y_ref`.
- The state-feedback laws and the MPC also take a reference state and input, `control(y_ref, x_ref, u_ref)` and `step(y_ref, x_ref, u_ref, y)`. The law's clamp covers the whole command.
- With a `MeasuredDisturbance`, `d` comes after the reference and its feedforward: `control(y_ref, x_ref, u_ref, d)` and `step(y_ref, x_ref, u_ref, d, x)`. A regulator, which has no `y_ref`, takes `control(d)` and `step(d, x)`.
- An MPC poses its QP about `(x_ref, u_ref)` and carries that point on the model over the horizon, as the LQ gain does. Its `output` and `state` limits stay on the absolute outputs and states. If a limit should move with the reference, move it at run time with `set_limits()`.
- A feedforward added *outside* the law is `u_ff`. Pass it to `back_calculate(u_sat, u_ff)`, so that the law does not take it for saturation.
- An MPC takes a constant `y_ref` or a `Preview` of it, with a target for each step, and `Ru` weights the input from the target's. `set_input_target()` replaces the target's input, and `clear_input_target()` restores it.

Not covered yet: `STSMCController`'s integral state has no limit of its own. `SwitchedController` starts a law without `track(u, r, y)` (a `SisoController` that is not a `SisoLaw`) from its reset state.

## Who owns a law

- A tick works on one consistent snapshot of its inputs and of the law's state.
- `step(r, y)` takes its inputs by value, so consistent inputs are the caller's job.
- The gains, the limits, and the memory belong to the law.
- A `set_gains()` or `set_limits()` called from a background task while the control ISR runs `step()` can tear. Some gains are then new and the rest old, and the tick runs with a mix that no design produced.

**The rule:** one context owns a law, and a retune happens between ticks, in that context. Damp adds no lock and no pending buffer, which would cost RAM and a flag check on every tick of every law. A read from another context, for telemetry, follows the same rule: the owner copies out what it publishes.

The usual pattern: the background task fills a second gains struct and hands it over with a single flag write, and the ISR applies it at the start of a tick.

```cpp
static constinit Law<kPid, float>::Tunable pid; // the ISR owns it
static design::PIDGains<float> pending{};       // the background task writes it while the flag is clear
static std::atomic<bool>       pending_ready{false};

void retune(const design::PIDGains<float>& g) { // background task
    if (pending_ready.load(std::memory_order_acquire)) {
        return; // the ISR has not applied the last one yet
    }
    pending = g;
    pending_ready.store(true, std::memory_order_release); // the one write that hands it over
}

void control_isr() {
    if (pending_ready.load(std::memory_order_acquire)) {
        if (!pid.set_gains(pending)) {
            // refused: nothing changed
        }
        pending_ready.store(false, std::memory_order_release);
    }
    write_pwm(pid.step(r, y));
}
```

Limits go the same way: a second limits struct, applied with `set_limits()`. So does a redesign of the same shape, applied with `set_gains(res)` on the laws that take one (the LQ laws, the observers, the ESO, the model inverses). If `set_gains()` refuses the redesign because it changes the structure, fill a second `Law<kRes, T>::Dense` the same way, and have the ISR assign it to the `::Dense` law it ticks. That assignment replaces the law's memory too.

## Bumpless transfer

While another source drives the plant (an operator, another law), call the law's `track(u, …)` in place of `step(…)`. Each `step()` overload has a matching `track()`, with the applied input `u` first and then the arguments of `step()`. `track()` predicts and updates as `step()` does. It then sets the law's memory so that the command at this state, with these arguments, would be `u`. There is no mode flag: the law tracks for as long as you call `track()`, and the first `step()` after it starts from `u`.

```cpp
law.track(u_applied, r, y); // in place of step(r, y) while another source drives
u = law.step(r, y);         // handover: the first command starts from u_applied
```

| Law | What `track()` leaves |
| --- | --- |
| `LQI`, `LQGI` | `ξ`, preloaded through `(∂u/∂ξ)⁺`, the back-calculation map. It is exact with as many integrators as inputs, and the least-squares `ξ` with fewer. It is then clamped into `IntegralAction::limits` |
| `LQG`, `LQGI`, an `MPC` through a filter | The filter predicts with `u`, and with the measured `d`. With a disturbance model it learns the load, so at a steady state the first command is `u` |
| Any law with an `InputDelay` | The delay states hold `u` |
| Any law with an `ActuatorRateLimits` | The next move starts from `u`, so the first command is at most one tick's rate away from `u` |
| `MPC` | `u_prev = u`, so `Rdu` and, with an `ActuatorRateLimits`, the `Δu` limits shape the first moves. No QP is solved while tracking, and the solver's warm start stays as the last solve left it |
| An `LQR` or `LQG` (with a disturbance model, only away from a steady state) | There is nothing to preload: the first step is the law's own command. With a `design::Handover{.fade_time}` among the design's options it is `u`, and the mismatch `e = u − u_law` decays by `exp(−Ts/fade_time)` each tick, within the actuator limits. Any integrators take `e` as a feedforward |
| `PIDController`, `PIController` | `track(u, r, y)` (or `track(u, r, y, dt)`): the integral, preloaded so that `step(r, y)` at this `r` and `y` returns `u` clamped into the actuator limits, the setpoint weight `b` included. It is then clamped into the integral limits. The derivative memory follows the measurement |
| `PDController`, `PController` | There is nothing to preload. The derivative memory follows the measurement, so the first step is the law's own command without a derivative kick |
| `LeadLagController` | `track(u, r, y)` or `track(u, e)`: the last section's memory, preloaded so that `step()` at this error returns `u` clamped into the actuator limits. The sections before it run on the error |
| `PRController` | `track(u, r, y)` or `track(u, e)`: the resonators run on the error, then the first one's output is shifted so that the tracked tick's command is `u` clamped into the actuator limits. A resonator holds no constant: a `u` at the resonance continues on the first step, and a constant `u` comes back short by `κ·u`, with `κ ≈ (ω₀·Ts)²` |
| `RepetitiveController` | `track(u, e)`: the internal model, held and kept in phase with the period. The error is not learned |

The law cannot emit a `u` outside its actuator limits. An LQ law then hands over from `u` clamped into them, while its filter and its delay states take the `u` that the plant received. `track()` adds nothing to `step()`, and a law without a `Handover` pays nothing for one. If you split the tick for low latency, call `predict()` once after the last `track()`, as `step()` does at its start.

## Tick

`step(y_ref, m)` (`step(m)` on a regulator) is `predict()`, then `update(m)`, then `control(y_ref)`. For the lowest latency from reading to command, split the tick in the ISR: `update(m)`, `control(y_ref)`, write the command, `back_calculate()`, `predict()`. If a stage after the law clamps the command, pass the input applied to `back_calculate(u_sat, u_ff)`. While another source drives the plant, `track(u, y_ref, m)` takes the place of `step(y_ref, m)` ([Bumpless transfer](#bumpless-transfer)).

Checking readings, references, and reported inputs is the application's job. Use `damp::isfinite`, which tests the bits and so holds under `-ffast-math`. Only the application knows whether a failed sensor should stop the plant, hold the last command, or switch to a backup. A NaN or ±Inf that reaches a law stays in its memory until you reset it: `reset()` clears the integrators, `estimator.reset(x0)` restarts a filter, and `law = decltype(law){}` starts the whole law over.

Check the readings, not the command. Under `-ffast-math` a clamp can turn a NaN command into one of its limits, so a test on `u` before the PWM write never fires while the law's memory holds the NaN.

A state filter's `update()` skips a reading that is not finite by itself: the estimate keeps its prediction for that tick, and `last_status()` returns `UpdateStatus::refused`. The orientation filters and `InsNavigator` predict on a reading, the gyro's or the IMU's. If it or its `dt` is not finite, the estimate stays where it was, and `last_status()` is `refused` too.

## Habits that pay off

| Habit | What it does |
| ----- | ------------ |
| Mark designs `constexpr` | Plants, gains, and `design::` results evaluate at compile time. A runtime built from a failed `constexpr` design does not compile, so a failed design fails the build instead of giving a wrong gain. For a design made at startup, check `result.success`. |
| Deploy as `Law<kRes, float>` or `.as<float>()` | The design stays in `double` for its numerics, and the MCU runs `float`. You convert once, at the boundary, instead of mixing precisions on every tick. |
| Declare runtime objects `constinit` | Controllers and estimators in static storage are initialized in the load image, not by a constructor at startup. There is no heap, and nothing to set up in the interrupt on first use. |
| Use `StateSpace`, `TransferFunction`, and `ZPK` | Plants and their interconnections (series `*`, parallel `+`, `feedback`, `discretize`, …) share the LTI types, instead of `A`/`B` arrays local to one module. |
| Use `damp::` math, not `std::`, on the target | `damp::sin`, `sqrt`, `exp`, and the others go through `MathBackend<T>`, which is `constexpr` at design time and swappable on the target. `damp::array`, `optional`, and `clamp` are aliases of the same kind. Raw `std::` skips that path and breaks freestanding builds. |

Also keep `design::` calls out of the PWM ISR, and prefer `mat::solve` to forming an inverse. Runtime types default to `float`, and designs to `double`.

# Using Damp

Short paths from a plant to a tick. Exhaustive names: [REFERENCE.md](../REFERENCE.md).
Contributor rules: [AGENTS.md](../AGENTS.md). Limits: [known_limitations.md](known_limitations.md).
Compiler bugs: [known_issues.md](known_issues.md). Each design's call, runtime and options: [design_calls.md](design_calls.md).
Why the API is shaped as it is, the rationale behind those rules: [architecture.md](architecture.md).
From 0.6: [migrating_0.7.md](migrating_0.7.md). From 0.5: [migrating_0.6.md](migrating_0.6.md). From 0.4: [migrating_0.5.md](migrating_0.5.md). From 0.3: [migrating_0.4.md](migrating_0.4.md).

The plant is the process under control (motor, heater, pendulum). Damp holds a
model of it: command $`u`$ in, measurement $`y`$ (and often state $`x`$) out —
`StateSpace`, a transfer function, or `Dynamics`.

## Add the library

Headers only: point the compiler at `inc/` and include `damp/control.hpp`. Nothing to link for the core.

```bash
g++ -std=c++20 -I path/to/inc your_firmware.cpp
```

```cpp
#include "damp/control.hpp"      // MCU path
// #include "damp/workbench.hpp" // host only (Bode, ODE, simulate, matlab::)
```

`damp/control.hpp` is the embeddable core, heap-free; `damp/workbench.hpp` adds host analysis and simulation and stays out of firmware. Motor FOC (`damp/motor/`), power electronics (`damp/power/`), thermal networks (`damp/thermal/`), motion profiles (`damp/trajectory/`) and robot kinematics (`damp/kinematics/`: poses, serial and SCARA arms and their pose from link IMUs, the Stewart platform, gantry and delta maps) are outside `control.hpp`: include them by name, or `damp/motion_pack.hpp` for the kinematics and the profiles together.

**CMake,** FetchContent or `find_package`, the same target:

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

**PlatformIO,** from the registry: `lib_deps = wetmelon/damp@0.6.0` puts `inc/` on the include path. Pin the exact version, as with CMake: in 0.x a patch release may break the API, and a range such as `@^0.6.0` takes it. The package holds the headers, the docs and the license, no submodules. C++20 has to be on for C++ only, since `-std=gnu++20` in `build_flags` also reaches every C file of the framework: append it to `CXXFLAGS` from a `pre:` script, as [targets/pio_cxx_flags.py](../targets/pio_cxx_flags.py) does, and `build_unflags` the platform's older `-std`. On a platform whose toolchain predates GCC 13.3, swap one in with `platform_packages`, for ARM `toolchain-gccarmnoneeabi@~1.140201.0` (GCC 14.2).

**Compilers:** GCC 13.3+ (tested with 14) and Clang 19+. MSVC is not supported. On Windows, Clang needs `--target=x86_64-w64-mingw32` and a MinGW GCC installed for its libstdc++. [Known issues](known_issues.md) lists the compiler bugs that change results, among them GCC 15's `pow(0, y)` under `-ffast-math`.

**Flags:** `-O3 -ffast-math -fno-associative-math` keeps everything `-ffast-math` gives a Damp tick. The PID, PI and LQG ticks compile to the same instruction count with or without the last flag on Cortex-M4F and M7, with g++ and Clang. What helps is `-ffinite-math-only` and `-fno-signed-zeros`, which let a clamp become `vminnm`/`vmaxnm`, and contraction into fused multiply-adds. Reciprocal math stays on, so a division by a constant still becomes a multiply. Reassociation lets g++ carry two copies of a value through an inlined loop, each summed in its own order. Damp fences its filters' estimates against that ([#183](https://github.com/Wetmelon/damp/issues/183)), but nothing fences your own loops.

### ETL instead of the standard library

Damp includes ETL as `<etl/...>`, so ETL can live anywhere. Put ETL's `include/` folder on the include path, and add a `damp_profile.hpp` to a folder on the include path too:

```cpp
#pragma once
#define DAMP_BACKEND_ETL
#define DAMP_MATH_BACKEND_FREESTANDING // constexpr series math at run time; no libm
```

```bash
g++ -std=c++20 -I. -Ipath/to/damp/inc -isystem path/to/etl/include main.cpp
```

With CMake, `add_subdirectory` both trees and `target_link_libraries(your_fw PRIVATE wetmelon::damp etl::etl)`.

If the toolchain has no C++ standard headers, add an `etl_profile.h` to the same folder:

```cpp
#pragma once
#define ETL_NO_STL
#define ETL_NO_CPP_NAN_SUPPORT // quiet_NaN() from the NAN macro, never libm's nanf()
```

ETL reads this file itself, so these apply even if a file includes `<etl/...>` before Damp. In `damp_profile.hpp` they can arrive too late, and ETL then silently uses the standard library. On Clang 19 and 20, include Damp before ETL: with no C++ headers, `etl/tuple.h` needs two declarations that Damp provides.

Use the profile rather than `-DDAMP_BACKEND_ETL`: every file in the program must agree on the backend, and Damp warns when it sees a backend macro but no profile. Without a C++ header on the toolchain, `DAMP_MATH_BACKEND_DAMP` and the default math backend are out, because they need `<cmath>`: use `DAMP_MATH_BACKEND_FREESTANDING` or your own `DAMP_MATH_BACKEND_HEADER`. The host-only `damp/workbench.hpp` still needs the standard library. [Known limitations](known_limitations.md) has what is tested.

On TI's C29, `#define DAMP_MATH_BACKEND_HEADER "damp/math/c29_backend.hpp"` runs float `sin`, `cos`, `tan`, `sincos`, `sincos_turns`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `abs`, `log`, `log10`, `exp`, `floor`, `ceil` and `fmod` on the CPU's trig and fast-math instructions. The trig ones work in turns, so `sincos_turns` is the shortest call. TI publishes no error bound for them and Damp has not measured one on a board, so check them against your error budget. Any other compiler gets the `DAMP_MATH_BACKEND_DAMP` functions from the same line, so a host SIL can share the profile. Build with `-ffast-math` there, or at least `-fapprox-func`: without either, c29clang turns every float division, in Damp's ticks and in your code, into a call to `__divsf3`, where they give one `DIVF` instruction. `DIVF` multiplies by an estimate of the reciprocal (SPRUJG0, §2.1.3), and TI gives no error bound for it. TI's startup code sets the CPU's float rounding bit, `ESTS.RNDF32`, and c29clang does not set it again in an `RTINT` handler; check on your board that it is still set there, where the control tick usually runs.

## Canonical path

[`examples/control/lqi/`](../examples/control/lqi/) is the one to copy first:
the continuous `StateSpace` in the coordinates you measure and the sample time → `design::state_feedback` with an
`IntegralAction{.Q}` and `ActuatorLimits` → `Law<kRes, float>` → `law.step(y_ref, x)` → SIL on the same law.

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

// The LQ cost of an LQI: its weights on position and speed, and on the force
constexpr auto cost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};

// Discretize the plant and the cost, add an integrator on the position, clamp the force to ±1.2 N.
// No feedforward of y_ref (reference_weight 0): its step would ask for more force than there is
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    cost,
    design::IntegralAction{.Q = 80.0, .reference_weight = 0.0},
    design::ActuatorLimits{.lower = {-1.2}, .upper = {1.2}}
);

// The design's LQI in single precision, its gains and limits constants of the type; a failed design does not compile.
// static: the design and its law stay in the file that ticks them (see "Sharing a design between files")
static constinit Law<kRes, float> law;

int main() {
    const ColVec x{0.0f, 0.0f}; // position, speed from sensors
    const ColVec y_ref{1.0f};   // where the mass should be

    // One tick: the force, clamped into the ActuatorLimits, the integrator held while the clamp is against it
    write_force(law.step(y_ref, x));
}
```

The SIL in that folder runs this law next to the same LQI designed without `ActuatorLimits` and
clamped after it. That one's integrator charges on the force it asked for, and a 1 m step
overshoots 24 %; with the limit in the design the integrator holds while the clamp is against it,
and the step overshoots under 1 %. A clamp that has to sit after the law (a driver's own) is
reported with `law.back_calculate(u_sat)` before the next tick, to the same effect.

## Where the design runs

The design functions are the same in every case; the line that deploys the law decides where the design runs and where its numbers live.

| You write | The design runs | The gains live | A failed design | Tick cost |
| --------- | --------------- | -------------- | --------------- | --------- |
| `constinit Law<kRes, float> law;` | In the compiler | Constants of the type, in flash, in the design's structure: its terms, and its matrices' nonzeros | Does not compile | The design's terms and nonzeros only, a 1 no multiply |
| `constinit Law<kRes, float>::Tunable law;` | In the compiler | Members, in RAM, in the design's structure | Does not compile | The design's terms and nonzeros only |
| `constinit Law<kRes, float>::Dense law{kRes.as<float>()};` | In the compiler | Members, in RAM | Does not compile | Dense |
| `LQR law{design::state_feedback(plant, Ts, cost).as<float>()};` | On the MCU, at init | Members, in RAM | The result's `success` is false, and the law keeps zero gains | Dense, plus the design at init |

- **`Law<kRes, float>`, the default: const.** For a design known at build time.
  - `kRes` is a named `constexpr` result with static storage (namespace scope, or a `static` member or local).
  - The structure is the design's: a PID design with `Kd = 0` runs as a PI, and a PR design with three harmonics has three resonators.
  - A matrix entry that is exactly 0 in the design (a delay state's, decoupled axes, a chain of integrators, a measurement of one state) is no code and no RAM.
  - The values, gains and limits, are constants of the type: they take no RAM, a 1 is no multiply, and there is no `set_gains` or `set_limits`.
  - The constants sit in flash, so on a part with flash wait states and no cache, run the tick from RAM or tightly coupled memory.
- **`Law<kRes, float>::Tunable`, retuned at run time.** The same structure, with the values as members.
  - `set_gains` retunes them at run time within that structure. It refuses a gain outside it (a `Kd` on a PI's Law, a nonzero where the design's K is 0) and changes nothing.
  - An LQ law takes `set_gains(K)`, which recomputes what is derived from K (the integrators' back-calculation map), or `set_gains(res)`, a redesign of the same shape, its filter included.
  - An observer takes `set_gains(M)` or `set_gains(res)`, and an ESO and a model inverse take `set_gains(res)`.
  - An MPC's filter is retuned through `law.estimator`.
  - A zero that comes from the model stays a zero on any redesign on that model. One that a weight happened to produce may not, and a gain that needs it is `::Dense`'s.
- **`Law<kRes, float>::Dense`, any design of the shape.** The family's runtime class on dense members (`PIDController<float>`, the LQ law's `StateFeedback`, `FixedGainObserver`, `MPC`), named from the design.
  - It is for a retune that changes the structure (a PI becoming a PID, a new nonzero in K), a member a redesign assigns, or an array of laws.
  - The design is still checked when the program is built, and every tick pays for the dense matrices.

An exact 0 costs nothing by construction, not by compiler flags. Every product with a matrix of a `constexpr` design's Law or `::Tunable` is one masked product, expanded at compile time over the design's nonzeros, so the term of a zero is never in the code. A dense product with a zero constant drops 0·x only under `-ffinite-math-only -fno-signed-zeros`, since 0·∞ is NaN; the masked one needs neither, and holds under strict IEEE too. A two-axis LQR with decoupled axes, K = [[k₀₀, k₀₁, 0, 0], [0, 0, k₁₂, k₁₃]], holds none of K and does 4 multiply-adds on its `Law`, 4 floats and 4 on its `::Tunable`, 8 and 8 on its `::Dense`.
- **Designed on the MCU at init.** For a plant measured or identified at start-up. The design's iterations are capped and it reports `success` and a `DesignStatus`; check them before the first tick. Keep `design::…` out of the ISR. It has no constants to fold, so its `Law<kRes, float>` is refused, with a message naming the runtime it deploys as: `Law<kRes, float>::Dense law{kRes.as<float>()};`, which takes one of the same shape assigned: [`examples/control/pendulum/`](../examples/control/pendulum/) starts upright and redesigns at start-up for an angle it learns then. A repetitive design names its buffer in the call, `design::repetitive<MaxPeriod>(spec, Ts)`.

### Sharing a design between files

Keep a design and its law in the `.cpp` that ticks them, both `static`, and have other files call that file's functions:

```cpp
// axis.cpp
static constexpr auto kRes = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0});
static constinit Law<kRes, float> law;

float axis_tick(float y_ref, const ColVec<2, float>& x) { return law.step(y_ref, x); } // one input: the command is a number
```

When several files must name the same design, as an example's sketch and SIL do, the design goes in a header as `inline constexpr`, and one file defines the law:

```cpp
// axis.hpp
inline constexpr auto kRes = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0});
extern constinit Law<kRes, float> law;

// axis.cpp
constinit Law<kRes, float> law;

// isr.cpp includes axis.hpp and ticks law
```

The `inline` matters. `Law` names its design by reference, and a plain `constexpr` at namespace scope has internal linkage, so each file has its own `kRes`, and each file's `Law<kRes, float>` is a different type. Clang then gives `law` internal linkage and does not emit it for the other files: it warns that `law` has internal linkage but is not defined (`-Wundefined-internal`), and the link fails with an undefined symbol. GCC links it.

## Two headers

| Include              | When                                                                             |
| -------------------- | -------------------------------------------------------------------------------- |
| `damp/control.hpp`   | Firmware and SIL ticks. No heap.                                                 |
| `damp/workbench.hpp` | Host only: Bode, margins, `simulate`, `matlab::c2d` / `lqr` / `pidtune` / `bode` |

`matlab::` is MATLAB-inspired spelling, not a drop-in Control System Toolbox.
Argument order, defaults, and return types follow the Damp primary. Design and
conversion aliases (`lqr`, `c2d`, `place`, …) return that primary's
Result (`success`, `status`, `.as<float>()`); `pidtune` returns an optional of the
continuous `design::PIDGains`, as `pid` and `pidstd` return them, and `c2d(gains, Ts)`
deploys them. `ss` / `tf` / `zpk` return system types. Bode and friends return analysis grids. New code uses `design::` and
`discretize`.

## I searched for…

| I typed                               | Use                                                                                                              |
| ------------------------------------- | ---------------------------------------------------------------------------------------------------------------- |
| `ss`, `tf`, `zpk`                     | `StateSpace`, `TransferFunction`, `ZPK`; `matlab::ss` / `tf` / `zpk` on the host                                 |
| `c2d`, `d2c`, `d2d`                   | `discretize` / `c2d` / `d2d`; `matlab::c2d`                                                                      |
| `InputDelay`, dead time               | An option of the design on the continuous plant with `Ts`, `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})`, not a field on the law: [Delays](#delays) |
| `OutputDelay`, a late sensor          | An option of the filter's design on the continuous plant with `Ts`, `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})`: [Delays](#delays) |
| A tick that costs only its nonzero terms | `static constinit Law<kRes, float> law;` on a `constexpr` design. The ticks are the same, and every matrix the tick multiplies by is held as its nonzeros, constants of the type, with no code for an exact 0 under any floating-point flags. MPC and MHE keep their QP data in members, and an MPC's filter is on its nonzeros. `Law<kRes, float>::Tunable` holds the same nonzeros as members, which `set_gains` retunes within that structure. A member a redesign assigns is `Law<kRes, float>::Dense`. On a filter designed from a noise (`design::observer` with a `KalmanNoise`, or its alias `design::kalman`), `Law<kRes, float>::Recursive` is the recursive `KalmanFilter` on the design's constants. A gain placed or given has no noise to propagate: its `::Recursive` does not compile, and says so. |
| A Jacobian with a fixed shape, in a filter | `SparsityPattern` + `PatternMatrix<kPattern, float>`: `eskf.predict(F, dt)`, `eskf.update_innovation(nu, H, R)`, `kf.update(y, C, R)`, or an EKF measurement whose `jacobian(x, u)` returns one. The zeros and ones are known at compile time, so they cost nothing; the values stay runtime. |
| `lqr`, `dlqr`, `lqrd`                 | `design::state_feedback(sys, …)` or `design::state_feedback(sys, Ts, …)` for a law; `matlab::lqr` / `dlqr` / `lqry` for MATLAB®'s bare gain [K, S, e] (`LQRResult`), through `design::state_feedback`; `matlab::lqrd` is `design::state_feedback(sys, Ts, …)` |
| `care`, `dare`, `icare`, `idare`      | `damp::care` / `damp::dare`: the stabilizing Riccati solution X alone, certified, a math tool; the LQ law and its gain are `design::state_feedback` |
| `lqi`, `lqg`, `lqgtrack`              | `design::state_feedback` with an `IntegralAction`, a `KalmanNoise`, or both; `matlab::lqi` / `lqg` / `lqgtrack` call it with MATLAB®'s Q on [x; xi] |
| `place`, `acker`                      | `matlab::place` / `acker` for MATLAB®'s bare gain (`PlaceResult`), on the placement kernel `design::state_feedback`'s `Poles` use. For a law, `design::state_feedback(sys, [Ts,] design::Poles{…}, …)`: the gain placed, with every option of the LQ design (a target, limits, integrators, a filter, delays), on `StateFeedback`, the LQ runtime |
| `reg`, `lqgreg` with a K you hold     | `design::state_feedback(sys, [Ts,] design::Gain{.K}, …)`: the law of a gain from MATLAB®, a tuning tool or another design, with every option of the LQ design. K is sized from the plant, the delay states' and integrators' columns too, and checked stable on the law's model. `matlab::lqgreg(kest, K)` takes a bare K the same way |
| `estim`, `reg` with placed gains      | `design::observer(sys, [Ts,] design::ObserverPoles{p, …}, …)` → `FixedGainObserver`: the filter placed on the model the options build (a disturbance model, a measured d, delays). Its error poles are eig((I − MC)A), of the current form it runs. A gain you hold is `design::observer(sys, [Ts,] design::ObserverGain{.M}, …)`, checked stable on that model. `design::ObserverPoles{…}` or `design::ObserverGain{.M}` in place of a `KalmanNoise` among `state_feedback`'s or `mpc`'s options gives a law's filter that gain, with `Poles` too for the regulator. `matlab::estim` / `reg` build the block from gains you hold |
| `pidtune`, `pid`, `pidstd`, `c2d` of a pid | `design::pid(plant, Ts, design::LoopShape{.wc, .phase_margin})` → `PIDController`, the loop certified; gains you have: `design::pid(design::Parallel{…}, Ts)` or `design::Standard{…}`; `matlab::pidtune` / `pid` / `pidstd` return continuous `PIDGains`, `matlab::c2d(gains, Ts)` deploys them |
| SIMC, AMIGO, IMC, relay autotune, pole placement for a PI | One call, the rule positional after `Ts`: `design::pid(design::FOPDT{.K, .L, .tau}, Ts, design::SIMC{.tau_c})` or `design::AMIGO{}`; a relay test's `design::Ultimate{.Ku, .Tu}` with `design::LoopShape{.phase_margin}` (or `AMIGO` with `.K`); a first- or second-order plant with `design::PolePlacement{.omega, .zeta, .omega_i}`, or `design::Poles{…}` exact at Ts on a first-order one. The options set the rest: `ActuatorLimits`, `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}`, `AntiWindup{.tracking_time, .limits}` |
| `kalman`, `lqe`, `dlqe`, `kalmd`      | `design::kalman`, `design::observer` with a noise under its searchable name → `FixedGainObserver` (fixed gain on the law) or `KalmanFilter` (P each tick). The noise is `design::KalmanNoise{.Q, .R}`, both required, and on a continuous plant the two are different kinds of number, a density and a variance (the continuous-discrete filter: [why](architecture.md#noise)): `.Q` is a density that the design integrates over the period (Van Loan; `design::discretize_process_noise` is that step on its own), and `.R` is each reading's variance, not a density and never scaled by Ts (`damp::reading_variance(asd, B)` from a datasheet's noise density and the sensor filter's noise bandwidth). `matlab::kalmd` keeps MATLAB®'s Rn/Ts |
| `estim` with an offset model, `setEstimator` | A disturbance model among `design::kalman`'s, `state_feedback`'s or `mpc`'s options (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`): an unmeasured input or offset, estimated as a random-walk state. Its `.walk` is the walk's covariance, which a Kalman filter reads: on a continuous plant a density in (units of d)²/s, so d drifts σ = √(q·τ) in τ seconds |
| observer, FixedGainObserver                  | `FixedGainObserver{design::observer(plant, Ts, spec, …)}`, one call whatever the gain, its spec spelled: a noise `design::KalmanNoise{.Q, .R}` (the Kalman gain), error poles `design::ObserverPoles{p, …}` (placed) or `design::ObserverGain{.M}` (given). An encoder read slower than the tick: [An encoder at a fraction of the tick rate](#an-encoder-at-a-fraction-of-the-tick-rate) |
| ESO, ADRC                             | `design::eso` → `ESO` (observer only); `design::adrc` → `ADRCController` (ESO + PD)                              |
| anti-windup, sat, `umax`              | An `ActuatorLimits` among the design's options, on every law: the law clamps to it and holds its memory against that clamp, with nothing else to set. `back_calculate(u_sat)` after a clamp downstream of the law. See [Limits and anti-windup](#limits-and-anti-windup) |
| bumpless transfer, manual mode, takeover | `law.track(u, …)` in place of `law.step(…)` on every LQ law and MPC while another source drives the plant, then `step` hands over from u; `design::Handover{.fade_time}` among `state_feedback`'s options for a law with nothing to preload. See [Bumpless handover](#bumpless-transfer) |
| `mpcmove`, constraints                | `design::mpc` → `MPC`, on the state or through a filter with a `KalmanNoise` (or `ObserverPoles`, the filter placed, or `ObserverGain`, its gain given); with a disturbance model too it holds y_ref without offset. `MPC.step(y_ref, m)` with a `TrackedOutputs{}` (every output) or a list; with neither a regulator, as `lqr` and `lqg`: `MPC.step(m)`, no y_ref |
| `ManipulatedVariables` Min/Max, RateMin/RateMax | Min/Max → `design::ActuatorLimits{.lower = {…}, .upper = {…}}`; RateMin/RateMax → `design::ActuatorRateLimits{.lower = {…}, .upper = {…}}`, per second: MATLAB®'s per-sample RateMax divided by Ts. Among `mpc`'s options, hard rows on u and on Δu (the rate times Ts), the Δu rows only with an `ActuatorRateLimits`; among `state_feedback`'s, a clamp on the command and on its move about the input applied last tick. Left out, unbounded |
| `OutputVariables` Min/Max, MinECR/MaxECR | `design::OutputLimits{.outputs = {i, …}, .lower = {…}, .upper = {…}}` among `mpc`'s options, the plant's outputs: rows for the ones it lists alone, soft by default (`.softness`; 0 is hard) |
| `Weights.OV`, a reference on some outputs | `MPCCost::Qy` on every output of the plant. y_ref is on the outputs the target holds: a `TrackedOutputs{i, …}` among `mpc`'s options, or with a disturbance model its `.outputs`. The others are weighed toward that steady state's values. `TrackedOutputs{}` holds every output, and with neither the MPC is a regulator with no y_ref. At most one output per input: with more references than inputs, MATLAB® settles at a weighted least-squares compromise that holds none of them. Damp asks which outputs y_ref holds, so a plant with more outputs than inputs lists them; a longer list, or `TrackedOutputs{}`, does not compile |
| `setterminal`, `Optimizer.MaxIterations` | The terminal cost is the default: the DARE of the MPC's own stage cost, `design::DareCost{}` spelled. `design::InvariantSet<NT_max>{.target_margin}` adds its terminal set, room for NT_max rows; `design::TerminalCost{.Qy = …}` opts out to MATLAB®'s default before `setterminal`, the last step weighed (`TerminalCost{}`: by `Qy`) and nothing past it. Every design certifies its unconstrained loop (`not_stabilizable` otherwise). `design::QPIterations{n}` |
| `ManipulatedVariables` Target         | `Ru` weighs the input from the steady-state target's by default; `set_input_target(u)` on the runtime replaces it, `clear_input_target()` returns to it |
| `setmpcsignals` MD, a measured disturbance | `design::MeasuredDisturbance{.Bd = Bd}` among the options of `mpc`, `state_feedback` (every LQ law), `kalman`, `observer` and `mhe`, B_d continuous with `Ts`. The target is the steady state under d, `target_d` per unit [d̂; d]. The runtime takes d after the reference and its feedforward, `step(y_ref, d, y)`. A filter takes d as a known input after u, so beside a disturbance model d̂ estimates only the part it does not measure. A regulator holds every output at 0 under d, so on a plant with more outputs than inputs it does not compile: list the outputs with `TrackedOutputs{i, …}`, at most one per input, with y_ref = 0 |
| `ss(mpcobj)`, the MPC as an LTI block | `res.to_state_space()` on `design::mpc`'s result: the law while no limit is active, inputs [y_ref; y], its filter in it (on the measured state y is x). Closed around the plant it gives the loop's poles, margins and DC gain. `res.unconstrained_law()` is the QP's own part, inputs [y_ref; d; x] |
| `recursiveLS`, `ForgettingFactor`     | `design::rls<NP>({.memory = τ, .p0}, Ts, …)` → `RLS`: the forgetting a memory τ in seconds, λ = e^{−Ts/τ} per update (MATLAB®'s factor, `RLSResult::lambda`), τ left out never forgets; `design::ParameterLimits` projects θ into a box, `design::InitialEstimate{θ₀, …}` starts it. A first-order plant's K and τ: `design::first_order_plant_estimator({.memory, .p0}, Ts)` → `FirstOrderPlantEstimator` |
| `fir1`                                | `design::fir<MaxTaps>({.taps, .cutoff, .type, .window}, Ts)` → `FirFilter`, the cutoff in Hz; `matlab::fir1<MaxTaps>(n, Wn)` on the host takes MATLAB®'s order (n_taps − 1) and Wn (1 = Nyquist) |
| `bode`, `nyquist`, `margin`, `rlocus` | `workbench.hpp`; `analysis::` or `matlab::bode`                                                                  |
| `lsim`, `step`, `forced_response`     | `sim::simulate*` on the host                                                                                     |
| `linearize`, `linmod`, `findop`, `operspec`, trim | `design::linearize(f, h, design::OperatingPoint{.x = {…}, .u = {…}})`, at the origin and about no point without one (a design on it is the plain design, and refuses an output that is not 0 there); `matlab::linmod(f, h, x, u)`. The point a model rests at: `design::trim(f, [h,] design::OperatingPoint{…}, design::FixedStates{i, …}, …)`, an operspec's Known states and inputs as `FixedStates` and `FixedInputs` and its output targets in the point's `.y`. `linearize` succeeds at any point and keeps the model's ẋ there as the result's `drift` (`linmod` drops it, and MATLAB®'s `linearize` keeps it with `StoreOffsets`). A design given the linearization as its plant refuses one that is not at rest (`DesignStatus::not_at_rest`): linearize at the point a converged `trim` found, give `linearize` and `trim` a `design::RestTolerance{.drift = {…}}` where terms that cancel at the point round past the bound (Drake's `equilibrium_check_tolerance`, per state), or pass `lin.to_state_space()` with an `OperatingPoint` option to state the point yourself |
| ISR, float, no malloc                 | `control.hpp`, `.as<float>()`, `constinit`, `step` in the interrupt; a retune from another task: [Who owns a law](#who-owns-a-law) |

## Coming from MATLAB®

Keep the plant as `StateSpace` (or `matlab::ss` / `tf`). Discretize with `discretize` or `matlab::c2d`. Design the law with `design::state_feedback` (`matlab::lqr` and `dlqr` give the bare gain, as MATLAB®'s do, which no runtime takes); deploy with `Law<kRes, float>` (designed at start-up, `LQR law{res.as<float>()}`) and `law.step(x)` — there is no `lsim` of a gain matrix on the MCU.

`[K,S,e] = lqr(sys,Q,R)` is `design::state_feedback(sys, design::LQRCost{.Q, .R})` (DARE if discrete; CARE if continuous, with no option, a gain for analysis that no runtime runs). Sampled-data (`lqrd`), the law for a continuous plant, is `design::state_feedback(sys, Ts, design::LQRCost{.Q, .R})`.

- Integral action is `design::state_feedback` with an `IntegralAction{.Q}`, its own cost on the integrators; it builds the augmented plant.
- Actuator saturation on that law is an `ActuatorLimits{.lower, .upper}` among its options, and a slew limit is an `ActuatorRateLimits{.lower, .upper}`.
- The law clamps to them and holds its integrators against them; a `tracking_time` in the `IntegralAction` unwinds them instead.
- A clamp downstream of the law is reported with `back_calculate`.
- The same options bound an MPC's u and Δu, there over a horizon, with its output and state limits.

A design's options trail its call in any order, recognized by their type.

## Coming from firmware

One object, one tick. Design at compile time or init. Do not run Riccati in the PWM interrupt.

```cpp
#include "damp/control.hpp"
constinit Law<kRes, float> law; // kRes from design::state_feedback with an IntegralAction
// ISR:
auto u = law.step(y_ref, x);           // or update / control / back_calculate / predict
write_pwm(u);                          // one input: a number
```

PID: `design::pid(model, Ts, rule, opts...)` → `PIDController`, the model an `FOPDT`, a relay test's `Ultimate` or a continuous plant, the rule `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement` or `Poles{…}`; gains you have are `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`. The limits are an option of the call, `design::ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}`, not extra ISR code, unless a downstream stage clamps — then `back_calculate`. The output limit is all the anti-windup a PID needs: the integral holds against it, or unwinds over an `AntiWindup{.tracking_time}`. On a `::Tunable` or `::Dense` law, gains and limits change at run time, get-modify-set, between ticks ([Who owns a law](#who-owns-a-law)): `auto g = pid.gains(); g.Kp = 2.5f; if (!pid.set_gains(g)) { … }`.

## Coming from Python Control / SciPy

`control.ss`, `control.lqr`, `control.c2d` map as in the MATLAB table. Frequency-domain helpers allocate (`std::vector`) and live in `workbench.hpp`. There is no Python runtime; you generate C++ and flash the tick.

## I want to…

| I want to                                    | Start with                                                        | Example                                                                                               |
| -------------------------------------------- | ----------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------- |
| Regulate a fully measured plant              | `design::state_feedback` → `StateFeedback` (an `LQR`), `step(x)`             | [`examples/control/pendulum/`](../examples/control/pendulum/)                                         |
| Hold listed outputs at y_ref, trusting the model | `design::state_feedback` or `design::mpc` with `TrackedOutputs`    | [`examples/control/cart_pole/`](../examples/control/cart_pole/)                                       |
| Reject a constant disturbance / model offset | `design::state_feedback` with an `IntegralAction`, or a `KalmanNoise` and a disturbance model | [`examples/control/lqi/`](../examples/control/lqi/), [`heater_lqg/`](../examples/control/heater_lqg/) |
| Feed a measured load forward                 | `design::state_feedback` or `design::mpc` with a `MeasuredDisturbance`, a disturbance model beside it for the part it does not measure | [`tests/test_measured_disturbance.cpp`](../tests/test_measured_disturbance.cpp) |
| Estimate the state from y                    | `design::observer(plant, Ts, spec)` → `FixedGainObserver` / `KalmanFilter`, the spec a noise, error poles or a gain; `design::state_feedback` with the same spec among its options for a law | [`tests/test_observer_design.cpp`](../tests/test_observer_design.cpp); for a law, [`examples/control/cart_pole/`](../examples/control/cart_pole/) |
| Estimate ω (and a load) from an encoder read slower than the tick | `design::observer` with the gain for the reading interval, `predict()` every tick, `update()` per reading: [below](#an-encoder-at-a-fraction-of-the-tick-rate) | [`tests/test_observer_design.cpp`](../tests/test_observer_design.cpp) |
| Estimate a shaft's speed from encoder counts | `design::encoder_tracker({.bandwidth}, kTs)` → `EncoderTracker`, `predict(dt)` every tick and `update(counts, dt)` per reading; `design::InterpolatePosition` for a sub-count position | [`examples/estimation/encoder_velocity/`](../examples/estimation/encoder_velocity/) |
| Estimate the state from y within limits      | `design::mhe` with a `StateLimits` → `MHE` (a level ≥ 0, soft or hard). It takes `kalman`'s delays, measured d and disturbance models (offset-free: d̂ in the window, bounded by a `DisturbanceLimits`). `predict(u)` / `update(y)` is the low-latency tick, and a `RecursiveArrival` propagates the arrival weight from a P₀ | [`tests/test_mhe.cpp`](../tests/test_mhe.cpp)                                        |
| Estimate a lumped disturbance from y, u      | `design::eso` → `ESO` (no plant A, B, C)                          | [`inc/damp/estimation/eso.hpp`](../inc/damp/estimation/eso.hpp)                                       |
| Estimate an input disturbance on a model     | `design::dob({.bandwidth, .leak_time}, Ts)` → `DOB`, or `design::classical_dob<NQ>(plant, Ts, design::ClassicalDOBSpec{.q_bandwidth})` (Pₙ⁻¹·Q) → `ClassicalDOB`; a `DisturbanceLimits` bounds d̂ | [`tests/test_dob.cpp`](../tests/test_dob.cpp)                                        |
| Lock to a grid or a tone (phase, frequency) | `design::pll({.frequency, .bandwidth, .damping}, Ts)` → `ThreePhasePLL`; `design::SinglePhase{}` or `design::PositiveSequence{}` among the options → `SinglePhasePLL` or `DSOGIPLL`; a `FrequencyLimits` is the band it stays in | [`tests/test_pll.cpp`](../tests/test_pll.cpp) |
| Track a tone's frequency without a nominal one | `design::sogi_fll({.frequency}, Ts)` → `SOGIFLL`; a `FrequencyLimits` is the band it stays in | [`tests/test_sogi.cpp`](../tests/test_sogi.cpp) |
| Differentiate a noisy signal | `design::exact_differentiator({.second_derivative}, Ts)` → `RobustExactDifferentiator`, from a bound on the second derivative | [`tests/test_differentiator.cpp`](../tests/test_differentiator.cpp) |
| Estimate a nonlinear plant's state from y    | `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0, P0}` or `UnscentedKalmanFilter`: the `Dynamics` f, a `KalmanNoise` density as `design::kalman` reads it, and each reading's `Measurement` h with its R, `update(h, y, R)`; both carry the factor of P, as `KalmanFilter` does | [`tests/test_dynamics_model.cpp`](../tests/test_dynamics_model.cpp)                  |
| Estimate attitude from an IMU                | `design::eskf_imu` / `design::eskf_marg` with a `design::AttitudeNoise{.gyro_density, .gyro_bias_walk, .accel_std, .mag_std}` → `ESKFOrientationFilter`, the densities integrated over each step's dt; with a gain alone `design::complementary({.tau})` → `ComplementaryFilter<T>`, `design::mahony({.Kp, .Ki})` → `MahonyFilter`, `design::madgwick({.gyro_error})` (or `{.beta}`) → `MadgwickFilter` | [`examples/estimation/eskf/`](../examples/estimation/eskf/)                          |
| Navigate from an IMU with GPS and heading fixes | `design::ins_eskf` with a `design::InsNoise{…}` → `InsNavigator`, `predict(imu, dt)` every sample, `update_position` / `update_heading` per fix | [`examples/estimation/ins_navigator/`](../examples/estimation/ins_navigator/)                         |
| Fuse one reading with its rate               | `design::complementary({.tau}, design::ScalarEstimate{})` → `ComplementaryFilter<T, T>`, `step(measurement, rate, dt)` | [`tests/test_simple_filters.cpp`](../tests/test_simple_filters.cpp)                                  |
| Identify parameters online                   | `design::rls<NP>({.memory = τ, .p0}, Ts, …)` → `RLS`, the memory in seconds, a `ParameterLimits` box and an `InitialEstimate` among its options; `design::state_variable_filter({.corner}, Ts)` → `StateVariableFilter`; a first-order plant's K and τ with `design::first_order_plant_estimator` → `FirstOrderPlantEstimator`; drift of its residual with `design::parameter_drift_monitor({.fast_time, .slow_time}, Ts)` → `ParameterDriftMonitor`; a test signal with `design::prbs({.amplitude, .lfsr_order, .clock_period_s}, Ts)` → `PRBS` | [`examples/estimation/fo_plant_inertia/`](../examples/estimation/fo_plant_inertia/) |
| A SISO loop with ADRC (ESO + PD)             | `design::adrc` → `ADRCController`                                 | [`examples/control/adrc/`](../examples/control/adrc/)                                                 |
| Enforce input or output limits               | `ActuatorLimits` among any law's design options (it clamps, and its memory holds against the clamp); `design::mpc` with `OutputLimits` / `StateLimits` for outputs and states; `back_calculate` after a clamp outside the law | [`examples/control/heater_mpc/`](../examples/control/heater_mpc/), [`heater_lqg/`](../examples/control/heater_lqg/) |
| A SISO loop with a PID                       | `design::pid(model, Ts, rule)` → `PIDController`                  | [`examples/control/pid/`](../examples/control/pid/)                                                   |
| Move an axis along a motion profile          | `design::trapezoidal` or `design::scurve` → `Trajectory`, `step(dt)`: [below](#motion-profiles) | [`checks/guide_motion_profile.cpp`](../checks/guide_motion_profile.cpp) |
| A nonlinear plant                            | `Dynamics` / `Measurement`, `design::linearize` (at the origin, or at an `OperatingPoint{.x, .u}`), `design::trim` for the point where it rests, EKF/UKF. The linearization is the design's plant, and a point that is not at rest is refused (`not_at_rest`, `LinearizationResult::drift`) | [`examples/control/cart_pole/`](../examples/control/cart_pole/) SIL; [`pendulum/`](../examples/control/pendulum/) trims and linearizes again at start-up |
| Frequency response, Bode, margins            | `workbench.hpp`: `analysis::loop_response`, `analysis::disk_margin` on the loop closed from a design's `to_state_space()` | [`examples/control/workflow_end_to_end/`](../examples/control/workflow_end_to_end/)                   |

Copy an example folder. SIL calls the same tick as the sketch.

## Delays

A delay is an option of the design on the continuous plant with `Ts`, not a field on the law.

On the input:

- `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})` takes it, and so do `kalman`, `observer`, `mhe` and `mpc`.
- The delay is θ ≤ N·Ts, in N delay states per input. `InputDelay{θ}` is N = 1, and `InputDelay<N, ColVec<NU>>{{θ₁, θ₂}}` gives one delay per input.
- The design takes the plant's cost and noise, and its cost is exact on the delayed model.
- The delay states are the commands still on their way. A law holds them itself (its `update(x)` takes the plant's state) or carries them in its filter.
- An `MHE` holds them and its window reads them as inputs, so its QP is the plant's size.
- With an `InputDisturbance`, which rides u through the delay states, the `MHE`'s window estimates them.
- Many samples of delay call for a slower Ts or a `SmithPredictor`.
- A discrete model with the delay built in, `discretize(sys, Ts, design::InputDelay<N>{θ})`, is designed on like any plant: its delay states are part of the measured state, and its noise names `G`.

On the measurement:

- `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})` takes it, and so do `observer` (the gain placed or given too), `mhe` (its window reads each late reading at the state it was taken at), `state_feedback` with a filter (LQG, LQGI) and `mpc` (an `MPC` through its filter).
- The reading that arrives now was taken θ ago.
- The filter holds the readings on their way in N delay states per output, and estimates the current state.
- The gain or the QP reads none of the delay states.
- `OutputDelay<N, ColVec<NY>>{{θ₁, θ₂}}` gives one delay per output, and with an `InputDelay` too the design takes both options.
- A discrete model with both built in, `discretize(sys, Ts, design::InputDelay{θu}, design::OutputDelay{θy})`, is designed on like any plant.

## An encoder at a fraction of the tick rate

The encoder gives θ; the law wants ω, and a load. A full-order filter on [θ, ω] (with an `InputDisturbance`, a load d too) carries θ̂ += ω̂·Ts through each `predict()`, so θ̂ moves with ω̂ every control tick, and a reading corrects θ̂, ω̂ and d̂ together through the gain. Run `predict()` every tick and `update()` only when a reading arrives. The gain is designed for the reading interval, N·Ts, and run on the tick's model:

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

Between readings the model runs N ticks, and A_Ts^N = A_{N·Ts}, so the error from reading to reading contracts as (I − M·C)·A_{N·Ts}, at the poles placed. A gain designed at Ts and updated every N ticks contracts as (I − M·C)·A_Ts^N instead, which is not where its poles were placed. With a reading every tick (N = 1) and two poles at −bw on the double integrator, the gain is ODrive's encoder PLL (kp ≈ 2·bw, ki ≈ bw²).

- A filter that only estimates the unread states and takes θ from the reading as it is, a reduced-order observer, has no θ̂ to carry between readings.
- It holds the last θ, which lags by ω over up to N − 1 ticks, and jumps at the next reading.
- The full-order filter's θ̂ follows θ at every tick, and a reading's correction is small once the estimate has settled (`tests/test_observer_design.cpp`).

When readings arrive at no fixed interval, the right gain depends on the time since the last one. Design the filter from a noise, `design::observer(axis, Ts, design::KalmanNoise{.Q = Qc, .R = sigma2}, design::InputDisturbance{.walk = q_d})`, and run `Law<kRes, float>::Recursive`, the `KalmanFilter`: its covariance grows on each predict-only tick, and the next update's gain is sized from it.

## Motion profiles

The trajectory generators are in `damp/trajectory/`, outside `control.hpp`: include the one you use, or `damp/trajectory/trajectory.hpp` for all of them. A planned profile is a `design::` value, made at compile time or at run time, and `Trajectory` plays it on a clock. The runtimes and the shared types are in `damp::trajectory`:

```cpp
#include "damp/control.hpp"
#include "damp/trajectory/scurve.hpp"
using namespace damp;
using namespace damp::trajectory;

// Fake functions representing an encoder and a drive
static float read_position() {
    return 0.0f;
}
static void write_force(float /*u*/) {}

constexpr double kTs = 1e-3; // [s] Controller sample time

// From rest at 0 to rest at 0.2 m
constexpr auto kMove = design::scurve(0.0, 0.2, TrajectoryLimits<double>{.max_velocity = 0.5, .max_acceleration = 2.0, .max_deceleration = 2.0, .max_jerk = 40.0});
constexpr auto kPid = design::pid(design::Parallel{.Kp = 400.0, .Ki = 2000.0, .Kd = 40.0}, kTs, design::DerivativeFilter{.Tf = 2e-3});

// A move or a design that failed does not compile
static constinit Trajectory       profile{kMove.as<float>()};
static constinit Law<kPid, float> pid;

int main() {
    // One tick: the setpoint moves along the profile, and holds its end once it is done()
    const TrajectoryState<float> ref = profile.step(static_cast<float>(kTs));
    write_force(pid.step(ref.position, read_position()));
}
```

| The move | Start with |
| -------- | ---------- |
| Point to point in the least time | `design::trapezoidal` (velocity and acceleration limits), `design::scurve` (jerk too) |
| Point to point in a given time | `design::min_jerk`, `design::min_accel`, `design::min_snap`, `design::poly_trajectory` |
| Through waypoints at given times | `design::cubic_spline`, `design::quintic_spline`, and the periodic ones for a cycle |
| Several axes that start and finish together | `TrajectoryBank` over one `Trajectory` per axis |
| A tool along a path, under joint limits | `design::cartesian_move` (the whole move slowed until every joint is within its limits), `design::topp` (the least time, each point of the path at a limit) |
| A target that moves as you go | `JerkLimitedAxis axis{limits, Ts, {.wc = …}}`, one for each axis: a vehicle driven by its sticks is [`examples/motion/vehicle_teleop/`](../examples/motion/vehicle_teleop/) |
| A follower of another axis | `design::cam_profile` → `CamFollower`, `ElectronicGear` |
| A command that leaves a flexible mode at rest | `design::input_shaper` → `Law<kRes, T>`, or `InputShaper` |

- Profiles are in the caller's length unit and seconds. A profile's velocity and acceleration are there for feedforward.
- `set_profile` starts a new move and refuses a failed one, so the old move plays on. Plan the new one from the commanded state, `design::scurve({.position = ref.position, .velocity = ref.velocity}, {.position = goal}, limits)`; it starts at zero acceleration.
- `design::cartesian_move<64>` and `design::topp<64>` call your inverse kinematics while planning only, and store the joints at 64 points of the path: about 3.5 kB in float for six joints. `joints.position_error` is how far the joints are off it between those points, and a path it does not reach is refused.

## LQR with TrackedOutputs, or LQI

Both can hold an output at y_ref.

- **TrackedOutputs + LQR / LQG / MPC** uses the model's steady-state maps $`x^* = N_x y_{\mathrm{ref}}`$, $`u^* = N_u y_{\mathrm{ref}}`$, the design's steady-state target, `res.target`. Offset-free only if the model is right and there is no unmatched load. An MPC weighs every output and pulls the ones y_ref does not name toward $`C x^*`$.
- **LQI / LQGI** adds an integrator on $`y_{\mathrm{ref}} - C_i y`$ beside the same feedforward. `.reference_weight` scales the feedforward: 1 by default, 0 for the integrators alone (MATLAB®'s `lqi`), a value between for a softer step. The output settles at y_ref at any weight. It rejects a constant disturbance and a constant model error. Use this when the plant will not match the design model.
- **LQG / MPC with a disturbance model** estimate a disturbance and hold y_ref through a steady-state target. Same job as LQI when a disturbance model fits; MPC when the actuator or output limits bind.
- **Some of each**: `TrackedOutputs{{0, 1}}` names the outputs y_ref holds, at most one per input, and an `IntegralAction` or a disturbance model beside it acts on every one, or on the ones its own `.outputs` lists.

```cpp
// output 0 without offset by an integrator, output 1 by the estimated load
design::state_feedback(plant, kTs, cost, noise,
    design::TrackedOutputs{{0, 1}},
    design::IntegralAction{.Q = 5.0, .outputs = {0}},
    design::InputDisturbance{.outputs = {1}, .walk = walk});
```

Without the `InputDisturbance`, output 1 is in feedforward alone and a load leaves an offset on it.

## The laws at a glance

What each runtime measures, the references and limits it takes, and what it does with a clamp after it (`back_calculate`). Every runtime has `valid()`: one built from a design it refuses sends 0 (an MPC holds its input), and when constant-evaluated it does not compile. Nothing faults at run time. A NaN or ±Inf parameter is refused like any other out of its domain, but a reading is not checked on the tick: a NaN measurement gives a NaN command, so check readings with `damp::isfinite` before the tick ([known limitations](known_limitations.md)).

### State-space laws

- The five LQ rows are one runtime, `StateFeedback`, which deduces from any LQ design (`StateFeedback law{res}`, or `Law<kRes, T>`) and has the members its design carries.
- `LQR`, `LQG`, `LQI` and `LQGI` name what the options produce. Each is an alias of it that refuses another kind's design, so `LQG law{res}` of an LQI's does not compile, and its error names the options an LQG's design has.
- The two MPC rows are one runtime too, `MPC`, which deduces from any `design::mpc`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles` or an `ObserverGain`).

| Runtime | Measures | References | Limits | Clamp after the law |
|---|---|---|---|---|
| `LQR` | state x: `update(x)` | none (regulator); `x_ref`/`u_ref`; `y_ref` on tracked outputs (`TrackedOutputs`); measured disturbance `d` | `actuator`, `actuator_rate`, `demand` | `back_calculate`; `predict` shifts the `InputDelay`'s delay states |
| `LQG` | y, through a filter: `update(y)` | none (regulator); `x_ref`/`u_ref`; `y_ref` on tracked outputs (`TrackedOutputs`); measured disturbance `d` | `actuator`, `actuator_rate`, `demand` | `back_calculate`; the filter runs on the applied input |
| `LQI` | state x: `update(x)` | `y_ref` on the integrated outputs, or on the `TrackedOutputs` beside them, plus optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `integral`, `demand` | ξ holds against the input and move clamps by itself, or unwinds over `tracking_time`; `back_calculate` |
| `LQGI` | y, through a filter, on [x; d] with a disturbance model: `update(y)` | `y_ref` on the integrated outputs, or on the `TrackedOutputs` beside them, plus optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `integral`, `demand` | ξ holds against the input and move clamps by itself, or unwinds over `tracking_time`; `back_calculate`; the filter runs on the applied input |
| `LQG` with a disturbance model | y, through a filter on [x; d]: `update(y)` | `y_ref` on the controlled outputs, plus optional `x_ref`/`u_ref`; measured disturbance `d` | `actuator`, `actuator_rate`, `demand`, `disturbance` | `back_calculate`; the filter runs on the applied input |
| `MPC` | state x: `update(x)`; or y, through a filter, Kalman with a `KalmanNoise`, placed at `ObserverPoles` or given an `ObserverGain`: `update(y)` | `y_ref` held or previewed, on the outputs the target holds (`TrackedOutputs`, else every output), plus optional `x_ref`/`u_ref`; measured disturbance `d`; input target | `actuator`, `actuator_rate`, `output`, `state` | `back_calculate`; `last_qp_status()`; a filter runs on the applied input |
| `MPC` with a disturbance model | y, through a filter on [x; d]: `update(y)` | `y_ref` held or previewed, on the outputs a `TrackedOutputs` or the disturbance model lists (else every output), plus optional `x_ref`/`u_ref`; measured disturbance `d`; input target | `actuator`, `actuator_rate`, `output`, `state`, `disturbance` | `back_calculate`; `last_qp_status()`; the filter runs on the applied input |

- Every law in this table reads its run-time limits with `limits()` and sets them with `set_limits()`, the fields its Limits column lists.
- An LQ law's are a `StateFeedbackLimits` (`actuator`, `actuator_rate`, `integral`, `demand`, `disturbance`), and an MPC's an `MPCLimits` (`actuator`, `actuator_rate`, `output`, `state`, `disturbance`).
- A field the law does not have is empty: `actuator_rate` without an `ActuatorRateLimits`, `integral` without integrators, `disturbance` without a disturbance model.
- A design's result holds the limits its law starts with in the same struct, `res.limits`.
- At run time: `auto lim = mpc.limits(); lim.output.upper(0) = v_max; mpc.set_limits(lim);`.
- On `MPC`, the QP weighs every output of the plant.
- `output` and `state` bound the outputs an `OutputLimits` option lists and the states a `StateLimits` lists, soft by default.
- The terminal ingredient (the DARE cost by default, an `InvariantSet` or a `TerminalCost`) is part of the design.
- With an `InvariantSet`, `set_limits()` refuses a change of `actuator`, `actuator_rate` or `output`, which the set was built for.

### SISO laws

| Runtime | Tick | Reference | Limits | Clamp after the law |
|---|---|---|---|---|
| `PIDController` (PID), `PIController` | `step(r, y)` at the design's Ts, or `step(r, y, dt)` at a measured period | `r`, with setpoint weights `b`, `c` | `actuator`, `actuator_rate`, `integral` | I holds (`tracking_time` = 0) or unwinds over `tracking_time`; `back_calculate`; `track(u, r, y)` |
| `PDController` | `step(r, y)` or `step(r, y, dt)` | `r`, with setpoint weights `b`, `c` | `actuator`, `actuator_rate` | `back_calculate` (the next move's base alone); `track(u, r, y)` |
| `PController` | `step(r, y)` or `step(r, y, dt)` | `r`, with setpoint weight `b` | `actuator`, `actuator_rate` | `back_calculate` (the next move's base alone); `track(u, r, y)` |
| `LeadLagController` (a lead or a lag), `LeadLagController<T, 2>` (`lead_lag`'s lead, then lag) | `step(e)` or `step(r, y)` | error | `actuator`, `actuator_rate` | the last section's recursion runs on the clamped output; `back_calculate`; `track(u, r, y)`, `track(u, e)` |
| `PRController` (one resonance), `PRController<T, NH>` (a bank: `Harmonics{1, 5, 7}`) | `step(e)` or `step(r, y)` | error | `actuator`, `actuator_rate`, `resonant` | resonant terms hold (`tracking_time` = 0), in the order listed, or unwind over `AntiWindup{.tracking_time}`, their sum within `AntiWindup{.limits}`; `back_calculate`; `track(u, r, y)`, `track(u, e)`; `set_frequency` |
| `RepetitiveController` | `step(e)` | error | none (an add-on: the clamp is on the sum) | `back_calculate`; `track(u, e)` |
| `SmithPredictor` | `step(r, y)` | `r` | the primary law's: `limits()` and `set_limits()` forward to it | `back_calculate` (the models and the primary law); `track(u, r, y)` |
| `ADRCController` | `step(r, y)` | `r` | `actuator`, `actuator_rate` | the observer runs on the clamped command; `back_calculate`; `track(u, r, y)` runs the observer on u |
| `SMCController` | `step(r, y)` | `r` | `actuator`, `actuator_rate` (output also within ±k/b₀) | `back_calculate` (the next move's base alone); `track(u, r, y)` |
| `STSMCController` | `step(r, y)` or `step_sliding(s)` | `r`, or the sliding variable s | `actuator`, `actuator_rate` | v holds against the clamp; `back_calculate`; `track(u, r, y)`, `track_sliding(u, s)` |
| `ExtremumSeekingController` | `step(J, valid)` | none | `actuator` (û + dither), `operating_point` (û) | `back_calculate`; `track(u)` starts û from u |

The PID laws:

- The PID rows are one runtime, `PIDController<T, Mode>`, and the aliases name its narrower modes.
- `PIDController pid{res}` deduces a PID from a design.
- `Law<kRes, T>` of a `constexpr` design is the narrowest mode its gains need, with only the terms they hold: K_p, b, c, T_f and T_t at an exact 0 or 1 are no member and no code.
- That `Law`'s gains and limits are constants folded into the tick.
- `::Tunable` holds them as members, and its `set_gains` refuses a gain that needs a term the design left out.
- `::Dense` is the full PID.
- A PID law reads its run-time limits with `limits()` and sets them with `set_limits()`, as the LQ laws and the MPCs do.
- Its limits are a `design::PIDLimits` (`actuator`, `actuator_rate`, `integral`), which `design::pid`'s `ActuatorLimits`, `ActuatorRateLimits` and `AntiWindup{.limits}` give the law to start with.
- It reads its gains with `gains()` and sets them with `set_gains()`: the continuous `design::PIDGains` (`Kp`, `Ki`, `Kd`, `Tf`, `b`, `c`, `tracking_time`).
- Both setters refuse a value that is not finite or not in range, and change nothing.
- The integral is the I term, in u's units, so a new `Ki` does not bump the command.

The other SISO laws:

- `PRController` and `LeadLagController` read and set their limits the same way: a `design::PRLimits` or a `design::LeadLagLimits` (`actuator`, `actuator_rate`, and a PR's `resonant`, its resonant terms' sum, from `AntiWindup{.limits}`).
- An `ActuatorLimits` and an `ActuatorRateLimits` among their designs' options give them their limits to start with.
- They read and set their gains with `gains()` and `set_gains()`: a `design::PRGains`, or each section's `design::LeadLagGains`.
- A `PRGains` carries the `tracking_time` of `design::pr`'s `AntiWindup`, as a `PIDGains` carries `design::pid`'s.
- A PR law sets its ω₀ alone with `set_frequency()`.
- SMC, STSMC, ADRC and ESC read and set their limits the same way: SMC's, STSMC's and ADRC's `actuator` and `actuator_rate`, and ESC's `actuator` and `operating_point`, û's.
- ESC takes no move limit, which would clip its dither.
- SMC, STSMC and ADRC read and set their gains too.
- A Smith predictor's limits are its primary's, and a `Cascade`'s are its inner law's.

### Composition and safety filter

| Runtime | Tick | Limits | Clamp after the law |
|---|---|---|---|
| `Cascade` | `step(r, y_outer, y_inner)` | the inner law's (`limits()`, `set_limits()`); the outer law's are its own | `back_calculate`; the outer law holds while the inner command is clamped (its `limits().actuator`); `track(u, r, y_outer, y_inner)` |
| `SwitchedController` | `set_mode`, `step(r, y)`, `inject(u)` | `actuator`: the active law's, and `set_limits()` sets it on every law | `back_calculate` goes to the active law; a law switched in tracks the last applied command, and its first step returns it where the law has the memory to (a PID's integral, a super-twisting law's v); `track(u, r, y)` |
| `ActionGovernor` | `filter(u_des)` | A·u ≤ b (box, affine or CBF rows); `set_limits(b)` each tick | if the projection fails it sends the last safe u |

## Limits and anti-windup

One contract for every law:

- **The output limit** is a `Bounds` (`{.lower = -12.0, .upper = 12.0}`), unbounded by default.
  - It is an `ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}` among the design's options, on every law.
  - A limit that is not a box (an end not finite, or lower above upper) is refused.
  - A rail that moves is set per tick: every law reads its run-time limits with `limits()` and sets them with `set_limits(lim)` (`auto l = law.limits(); l.actuator = {…}; law.set_limits(l);`).
  - `set_limits` refuses a limit that is not a box, and changes nothing.
  - An experiment takes it the same way: `design::relay_test`'s `ActuatorLimits`, which `RelayAutotuner::limits()`/`set_limits()` read and move.
  - So does a PLL: `design::pll`'s `FrequencyLimits` bounds the frequency it tracks, in Hz (half the nominal one either side without one), which `pll.limits()`/`set_limits()` read and move.
- **The tick returns a command inside its limits**, and the law's memory holds against that clamp with nothing else to set.
  - An integral does not run on behind it.
  - An observer or internal model takes the clamped command as the input applied.
- **`back_calculate(u_sat, u_ff = {})`** reports a clamp after the law: `u_sat` is what the plant received, `u_ff` what was added to the law's command before the clamp. The law's memory holds against it the same way.
- **The move limit** is an `ActuatorRateLimits{.lower = {-20.0}, .upper = {20.0}}`, a rate in u's units per second, on an LQ law, an MPC and every SISO law but the ESC.
  - The move from the input applied last tick is clamped to the rate times the tick's period: 0.2 a tick at Ts = 0.01.
  - The input applied last tick is the last command, `u_sat − u_ff` after a `back_calculate`, or the `u` of a `track`, and 0 after construction and `reset()`.
  - The command is then clamped into the output limit, which wins where the two do not meet.
  - It is `limits().actuator_rate`, read and set per second.
  - The memory holds against it as against the output limit.
  - A PID's measured `step(r, y, dt)` takes it times that dt.
- **A limit the design leaves out costs nothing** on a `constexpr` design's `Law<kRes, T>` and its `::Tunable`: no clamp in the tick and no RAM.
  - `limits()` reads it back unbounded.
  - The `::Tunable`'s `set_limits()` refuses to add it: false, and nothing changed.
  - That holds for the output limit, the move limit, a PID's integral limit, a PR's resonant limit, an LQ law's integrator and demand limits, the `DisturbanceLimits` of an LQG or MPC with a disturbance model and an ESC's `OperatingPointLimits`.
  - The `Law` holds the limits it has as constants of the type, with no `set_limits`; an MPC's keeps them in members, with its QP data.
  - A law that must gain a limit at run time is the family's `::Dense`, which holds every limit, unbounded until set.
  - A design made at start-up deploys as its `::Dense` too.

| Law | Output limit | What holds against the clamp |
| --- | --- | --- |
| `PIDController`, `PIController` | An `ActuatorLimits` and an `ActuatorRateLimits` among `design::pid`'s options; at run time `set_limits()` | The integral: it gives back what the tick added, up to what the clamp cut off. With an `AntiWindup{.tracking_time}` it unwinds by back-calculation instead |
| `LQR`, `LQI`, `LQG`, `LQGI` | An `ActuatorLimits` and an `ActuatorRateLimits`, `limits` in the `IntegralAction` and a `DemandLimit`; at run time `set_limits()` | The integrators: they take only the part of their step that leaves the command on the clamp (conditional integration), or with a `tracking_time` in the `IntegralAction` unwind by back-calculation; the filter and the delay states move on the clamped command; with a disturbance model, d̂ stays in `limits().disturbance` |
| `MPC` | An `ActuatorLimits`, an `ActuatorRateLimits`, an `OutputLimits` and a `StateLimits`; at run time `set_limits()` | By construction: the limits are constraints of the QP; with a disturbance model, d̂ stays in `limits().disturbance` |
| `ADRCController` | An `ActuatorLimits` and an `ActuatorRateLimits` among `design::adrc`'s options; at run time `set_limits()` | The ESO runs on the clamped command |
| `STSMCController` | An `ActuatorLimits` and an `ActuatorRateLimits` among `design::stsmc`'s options; at run time `set_limits()` | The integral state |
| `LeadLagController` | An `ActuatorLimits` and an `ActuatorRateLimits` among the design's options; at run time `set_limits()` | The last section's recursion runs on the clamped output |
| `PRController` | An `ActuatorLimits` and an `ActuatorRateLimits` among `design::pr`'s options; at run time `set_limits()` | The resonant terms give back what the tick added (`tracking_time` = 0), in the order listed and never more in all than the clamp cut, or unwind over an `AntiWindup{.tracking_time}` |
| `SMCController` | An `ActuatorLimits` and an `ActuatorRateLimits` among `design::smc`'s options; at run time `set_limits()` | Nothing to hold: it keeps only the last error |
| `ExtremumSeekingController` | An `ActuatorLimits` among `design::esc`'s options, on û + dither and on û, and an `OperatingPointLimits` on û alone; at run time `set_limits()`. No `ActuatorRateLimits`: it would clip the dither | The operating point stays inside, and follows a clamp reported to it |
| `SmithPredictor` | its primary's: `limits()` and `set_limits()` forward to it | The primary's memory; the internal models run on the input reported |
| `RepetitiveController` | none: it returns a correction | A sample the clamp cut off is not learned |
| `ClassicalDOB` | none: it returns the corrected command | The estimate takes the input reported |
| `Cascade` | the inner law's (`limits()`, `set_limits()`); the outer law's are its own | The outer law holds at the last command the inner loop could follow, while the inner command is on its output limit or its move limit |

The integrators' limit bounds the integral a law stores, so its unit is that law's: the I term in output units on a PID (`PIDLimits::integral`), ξ ≈ ∫e·dt on the LQ laws (`IntegralAction::limits`, at run time `integral`). `disturbance` does the same for the d̂ of an LQG, an MPC or an MHE with a disturbance model, in d's units, from a `DisturbanceLimits` among the design's options (a `constexpr` design's `Law` holds no box without one). A move limit, an `ActuatorRateLimits`, is a rate per second on every law that takes one, as a `SlewLimiter`'s rates are: each runtime multiplies it by its period.

A limit on a state or an output needs a prediction:

- `design::mpc` takes an `OutputLimits` on any output and a `StateLimits` on any state, soft or hard.
- `design::mhe` takes a `StateLimits` on any of the plant's states, soft or hard as the MPC's, moved at run time with `set_limits()`.
- An `ActionGovernor` goes around any law.

A `DemandLimit` among an LQ design's options is not one:

- It bounds what the gain's outer terms ask of a state, read as a cascade inside one gain (the lean a balancing robot's position and integral ask for).
- The integrators hold against it as against the actuator limits, or unwind with a `tracking_time`.
- It is a heuristic on the gain: nothing certifies the loop while the clamp binds.
- [demand_lim.md](demand_lim.md) derives it from first principles, with its limits and the published work nearest to it.

References follow the same split:

- Every SISO law takes its reference as `r`, and every state-feedback law and MPC as `y_ref`, one entry per tracked output.
- The state-feedback laws and the MPCs also take a reference point inside the law, `control(y_ref, x_ref, u_ref)` and `step(y_ref, x_ref, u_ref, y)`, which the clamp covers.
- With a measured disturbance they take `control(y_ref, x_ref, u_ref, d)` and `step(y_ref, x_ref, u_ref, d, x)`: the reference and its feedforward first, then what was read.
- A regulator, which has no y_ref, takes `control(d)` and `step(d, x)`.
- An MPC poses its QP about that point and carries it on the model over the horizon, as the LQ gain does.
- Its output and state limits stay on the absolute outputs and states: a limit that should ride the reference is moved at run time with `set_limits()`.
- A feedforward added outside any law is `u_ff`, passed to `back_calculate` so it is not taken for saturation.
- An MPC takes `y_ref` or a `Preview` of it, each step's target from it, and weighs the input from the target's.
- An input preference replaces the target's input through `set_input_target`, and `clear_input_target` restores it.

Not covered yet: `STSMCController`'s integral state has no limit of its own, and `SwitchedController` starts a law without `track(u, r, y)` (a `SisoController` that is not a `SisoLaw`) from its reset state.

## Who owns a law

- A tick works on one consistent snapshot of its inputs and of the law's state.
- `step(r, y)` takes its inputs by value, so the inputs are the caller's job.
- The law's gains, limits and memory are the law's.
- A `set_gains` or `set_limits` called from a background task while the control ISR runs `step` can tear: some gains new and the rest old, and the tick runs with a mix no design produced.

The contract: one context owns a law, and a retune happens between ticks, in that context. Damp adds no lock and no pending buffer, which would cost RAM and a flag check on every tick of every law. A read from another context, for telemetry, follows the same rule: the owner copies out what it publishes.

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

Limits go the same way, a second limits struct applied with `set_limits`, and so does a redesign of the same shape, applied with `set_gains(res)` on the laws that take one (the LQ laws, the observers, the ESO, the model inverses). A change of structure that `set_gains` refuses goes through a second `Law<kRes, T>::Dense`, filled the same way and assigned by the ISR to the `::Dense` law it ticks; the assignment replaces the law's memory too.

## Bumpless transfer

While another source drives the plant (an operator, another law), call the law's `track(u, …)` in place of `step(…)`: each `step` overload has a twin with step's arguments and the applied input first. It predicts and updates as `step` does, then sets the law's memory so that its command at this state, with these arguments, would be u. There is no mode flag: the law tracks for as long as `track` is called, and the first `step` after it starts from u.

```cpp
law.track(u_applied, r, y); // in place of step(r, y) while another source drives
u = law.step(r, y);         // handover: the first command starts from u_applied
```

| Law | What `track` leaves |
| --- | --- |
| `LQI`, `LQGI` | ξ preloaded through (∂u/∂ξ)⁺, back-calculation's map: exact with as many integrators as inputs, the least-squares ξ with fewer, then clamped into the integrators' limits (`IntegralAction::limits`) |
| `LQG`, `LQGI`, an `MPC` through a filter | the filter predicts with u, and the measured d: with a disturbance model the filter learns the load, so at a steady state the first command is u |
| any law with an `InputDelay` | the delay states hold u |
| any law with an `ActuatorRateLimits` | the move's base is u: the first command moves at most the rate from u, on an LQ law, an MPC and a SISO law alike |
| `MPC` | u_prev = u: `Rdu` and, with an `ActuatorRateLimits`, the Δu box shape the first moves. No QP is solved while tracking, and the solver's warm start stays as the last solve left it |
| `LQR`, `LQG` (with a disturbance model, away from a steady state) | nothing to preload: the first step is the law's own command. With `design::Handover{.fade_time}` among the design's options it is u, and the mismatch e = u − u_law decays by exp(−Ts/fade_time) each tick, within the actuator limits; the integrators take e as a feedforward |
| `PIDController`, `PIController` | `track(u, r, y)` (or `track(u, r, y, dt)`): the integral preloaded so that `step(r, y)` at this r and y returns u clamped into the actuator limits, the setpoint weight b included, then clamped into the integral limits; the derivative memory follows the measurement |
| `PDController`, `PController` | nothing to preload: the derivative memory follows the measurement, so the first step is the law's own command without a kick |
| `LeadLagController` | `track(u, r, y)` or `track(u, e)`: the last section's memory preloaded so that `step` at this error returns u clamped into the actuator limits; the sections before it run on the error |
| `PRController` | `track(u, r, y)` or `track(u, e)`: the resonators run on the error, then the first one's output is shifted so that the tracked tick's command is u clamped into the actuator limits, so the resonant memory is the applied input's history. A resonator holds no constant: a u at the resonance continues on the first step, a constant u comes back short by κ·u, κ ≈ (ω₀Ts)² |
| `RepetitiveController` | `track(u, e)`: the internal model held and kept in phase with the period, the error not learned |

A u outside the actuator limits is one the law cannot emit: an LQ law hands over from u clamped into them, while the filter and the delay states take the u the plant received. `track` adds nothing to `step`, and a law without a `Handover` is the type and size it was. A law on the low-latency tick calls `predict()` once after the last `track`, as `step` does at its start.

## Tick

`step(y_ref, m)` is predict, then update(m), then control. Low-latency ISR: update → control → write → `back_calculate` → predict. After a clamp, pass the applied input to `back_calculate(u_sat, u_ff)`. While another source drives the plant, `track(u, y_ref, m)` takes the place of `step(y_ref, m)` ([Bumpless transfer](#bumpless-transfer)).

Readings, references and reported inputs are the application's to check, with `damp::isfinite` (on the bits, so it holds under `-ffast-math`): what to do when a sensor fails, stop, hold or switch to a backup, is the application's call. A NaN or ±Inf that reaches a law stays in its memory until that is reset: `reset()` clears the integrators, a filter restarts with `estimator.reset(x0)`, and `law = decltype(law){}` starts the whole law over.

Check the readings, not the command. Under `-ffast-math` a clamp turns a NaN command into one of its limits, so a test on u right before the PWM write never fires while the law's memory holds the NaN. A filter's update skips a reading that is not finite by itself: the estimate keeps its prediction for that tick, and `last_status()` says `refused`. The orientation filters and `InsNavigator` predict on a reading, the gyro or the IMU sample: one that is not finite, or such a dt, leaves the estimate where it was, `refused` too.

## Habits that pay off

| Habit | What it does |
| ----- | ------------ |
| `constexpr` on design | Plants, gains, and `design::…` results evaluate at compile time (or init). A runtime built from a `constexpr` result refuses a failed one, so a failed design is a build failure, not a silent wrong gain. At init, check `result.success`. |
| `Law<result, float>` or `.as<float>()` | Design stays in `double` for numerics; deploy is `float` for the MCU. Convert once at the boundary instead of mixing precisions on every tick. |
| `constinit` on the runtime object | Controllers and estimators in static storage with constant initialization: state lands in the load image, not via a dynamic constructor during start-up. No heap and no first-use setup in the interrupt. |
| `StateSpace` / `TransferFunction` / `ZPK` | Shared LTI types for plants and interconnections (series `*`, parallel `+`, `feedback`, `discretize`, …), not ad-hoc `A`/`B` arrays local to one module. |
| `damp::` math, not `std::` on target | `damp::sin` / `sqrt` / `exp` / … go through `MathBackend<T>` (constexpr at design time, swappable on target). Same for `damp::array`, `optional`, `clamp` and the other backed aliases: raw `std::` skips that path and freestanding builds. |

Also: keep `design::…` out of the PWM ISR; prefer `mat::solve` over forming inverses; runtime types default to `float`, design to `double`.

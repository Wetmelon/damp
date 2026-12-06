# `Law`

The runtime a design result deploys as, named by the result.

Header: [`damp/controllers/law.hpp`](../../inc/damp/controllers/law.hpp), specialized in each runtime's header. Include `damp/control.hpp`.

[Syntax](#syntax) · [Description](#description) · [Example](#example) · [Required inputs](#required-inputs) · [Spellings](#spellings) · [Where the design lives](#where-the-design-lives) · [Object functions](#object-functions) · [Families](#families) · [Deployment](#deployment) · [See also](#see-also) · [Version history](#version-history)

## Syntax

| Form | Holds |
| --- | --- |
| [`Law<kRes, T> law;`](#default) | The design's structure, its gains and limits constants of the type |
| [`Law<kRes, T>::Tunable law;`](#tunable) | The design's structure, its gains and limits members |
| [`Law<kRes, T>::Dense law{kRes.as<T>()};`](#dense) | The family's runtime on dense members |
| [`Law<kRes, T>::Recursive filter;`](#recursive) | A filter designed from a noise, as its recursive `KalmanFilter` |

In firmware each one is `static constinit`, beside its design: [Where the design lives](#where-the-design-lives).

## Description

`Law<kRes, T>` is the object that ticks a design: `kRes` is the result of a `design::` call, and `T` is the scalar the tick runs in.

The type is named by the result, not by sizes, so a static or a struct member holds a law without spelling a size, and the design's structure becomes part of the type: which terms exist, the sizes, which matrix entries are exactly 0, and which limits the design gives.

Each family's runtime header defines it: an LQ design's `Law` is a `StateFeedback`, a PID design's a `PIDController`, and so on ([Families](#families)). The ticks are the family's, the same on every spelling, and the spelling decides where the gains and limits live.

A `constexpr` design is checked where its `Law` is declared: a failed one does not compile, and the message names its `DesignStatus`. So a `Law` that compiles has a working design, and its `valid()` is true with no flag and no branch in the tick.

## Example

An LQI on a mass-spring position, designed by the compiler and ticked from the control ISR. The design and the law are `static` in the file that ticks them.

```cpp
// axis.cpp: the design, its law, and the function the control ISR calls
#include "damp/control.hpp"
using namespace damp;

static constexpr double kTs = 0.01; // [s] the control ISR's period

static constexpr double m = 1.0; // [kg]
static constexpr double k = 1.0; // [N/m]
static constexpr double c = 0.5; // [N·s/m]

// x = [position, speed], u = force, y = position
static constexpr auto plant = StateSpace{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
};

// An LQI on the position, the force clamped to ±1.2 N; a failed design does not compile
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1},
    design::IntegralAction{.Q = 80.0},
    design::InputLimits{.lower = {-1.2}, .upper = {1.2}}
);

// The law in float: gains and limits are constants of the type, the integrator and the last command are members
static constinit Law<kRes, float> law;

// The force [N] for this tick, clamped into the InputLimits, the integrator held while it is clamped
float axis_tick(float position_target, float position, float speed) {
    return law.step(ColVec{position_target}, ColVec{position, speed})(0);
}
```

The [LQI example](../../examples/control/lqi/) runs this law in a SIL next to the same LQI clamped outside its design, whose integrator winds up.

## Required inputs

<details>
<summary><code>kRes</code>: the design result</summary>

- `kRes` is the result of a `design::` call of a family with a `Law` ([Families](#families)), such as `design::state_feedback`, `design::pid`, `design::observer` or `design::mpc`.
- It is a named object with static storage: at namespace scope, or a `static` member or local. `Law` takes it by reference (`template<const auto& Res, typename T>`), so a temporary or a local that is not `static` does not compile.
- When `kRes` is `constexpr`, the design runs in the compiler and the `Law` takes its structure and its values from it.
- A failed `constexpr` design does not compile where its `Law` is declared, and the message names its status. A continuous design, one with no `Ts`, is refused the same way.
- A design made at start-up (`static const auto kRes = design::…;` on values measured at init) has no structure to fold. Its `Law` does not compile, and the message names `::Dense`, the spelling it deploys as.
- A design of a family with no `Law` (an ESKF, a PLL, an RLS, …) does not compile either, and the message says to build its runtime from the result.
- Read more: [The three spellings of a law](../architecture.md#the-three-spellings-of-a-law) and [Errors](../architecture.md#errors) in architecture.md.
- Examples: [`lqi/`](../../examples/control/lqi/) and [`pid/`](../../examples/control/pid/) deploy a `constexpr` design, [`pendulum/`](../../examples/control/pendulum/) one made at start-up.

</details>

<details>
<summary><code>T</code>: the runtime scalar</summary>

- `T` is a floating-point type: `float` on a microcontroller with a single-precision FPU, `double` on a host SIL or a part with a double-precision FPU.
- The design runs in its own scalar, `double` by default, and the `Law` converts its values to `T` once, at compile time, as `kRes.as<T>()` does.
- An unbounded limit stays unbounded in `T`: an end at `numeric_limits<double>::max()` becomes `numeric_limits<float>::max()`, never ±Inf.
- Read more: [Floats and `-ffast-math`](../../AGENTS.md#numerical---ffast-math) in AGENTS.md.

</details>

## Spellings

A `constexpr` design's `Law` has three spellings, and a filter designed from a noise has a fourth. The ticks are the same on each.

| Spelling | Structure | Gains and limits | `set_gains`, `set_limits` | Assigned from |
| --- | --- | --- | --- | --- |
| `Law<kRes, T>` | The design's | Constants of the type, in flash | None | Its own type only |
| `::Tunable` | The design's | Members, in RAM, only the design's terms and nonzeros | Within the structure | Its own type only |
| `::Dense` | The family's runtime, every entry | Members, in RAM | Any gain or limit | A result or a runtime of the same shape |
| `::Recursive` | `KalmanFilter` on the design's model and noise | The model and noise constants of the type, P a member | None: its gain comes from P each tick | Its own type only |

<details>
<summary><code>Law&lt;kRes, T&gt;</code>: the default</summary>

<a id="default"></a>

- The structure is the design's: a PID design with `Kd = 0` runs as a PI, and a PR design with three harmonics has three resonators.
- The gains and the limits are constants of the type. They take no RAM, a gain of exactly 1 is no multiply, and a term the design does not have is no code.
- A matrix entry that is exactly 0 in the design (a delay state's, a decoupled axis's, a chain of integrators', a measurement of one state) is no code and no RAM, under any floating-point flags.
- `limits()` and `gains()` read the constants. There is no `set_gains` or `set_limits`, and assigning anything but its own type does not compile, with a message that names `set_gains` and `::Dense`.
- The constants sit in flash: on a part with flash wait states and no cache, run the tick from RAM or tightly coupled memory.
- Use it for a design fixed at build time.
- Read more: [Where the design runs](../guide.md#where-the-design-runs) in the guide.
- Examples: [`lqi/`](../../examples/control/lqi/), [`pid/`](../../examples/control/pid/), [`adrc/`](../../examples/control/adrc/), [`cart_pole/`](../../examples/control/cart_pole/), [`heater_lqg/`](../../examples/control/heater_lqg/), [`heater_ofmpc/`](../../examples/control/heater_ofmpc/) and [`reaction_wheel/`](../../examples/control/reaction_wheel/).

</details>

<details>
<summary><code>Law&lt;kRes, T&gt;::Tunable</code>: retuned within the design's structure</summary>

<a id="tunable"></a>

- It has the `Law`'s structure, with the gains and limits as members.
- `set_gains` and `set_limits` retune them at run time within that structure. Each refuses a value that needs a term, a nonzero or a limit the design left out: it returns false and changes nothing.
- A limit the design left out reads back unbounded from `limits()`, and `set_limits` takes it unbounded again.
- An LQ law takes `set_gains(K)`, which recomputes what is derived from K, or `set_gains(res)`, a redesign of the same shape. An observer takes `set_gain(M)` or `set_gains(res)`. An MPC's filter is retuned through `law.estimator`.
- A zero that comes from the model stays a zero on any redesign on that model. A zero that a weight happened to produce may not, and a gain that needs it is `::Dense`'s.
- Use it for gains or limits that move at run time, retuned between ticks in the context that ticks the law ([Who owns a law](../guide.md#who-owns-a-law)).

```cpp
static constexpr double kTs = 0.001; // [s]

// A PI on a motor's speed, the voltage clamped to ±12 V: no D term, so ::Tunable holds none
static constexpr auto kPid = design::pid(design::Parallel{.Kp = 0.5, .Ki = 20.0}, kTs, design::InputLimits{.lower = {-12.0}, .upper = {12.0}});

static constinit Law<kPid, float>::Tunable pid;

float speed_tick(float target, float speed) {
    return pid.step(target, speed);
}

// Between ticks, in the context that ticks pid. A Kd is refused: false, and nothing changed.
bool set_speed_gains(float kp, float ki) {
    auto g = pid.gains();
    g.Kp = kp;
    g.Ki = ki;
    return pid.set_gains(g);
}
```

- Read more: [Reading and setting them](../architecture.md#reading-and-setting-them) in architecture.md.

</details>

<details>
<summary><code>Law&lt;kRes, T&gt;::Dense</code>: any design of the same shape</summary>

<a id="dense"></a>

- It is the family's runtime class on dense members (`StateFeedback`, `PIDController<T>`, `FixedGainObserver`, `MPC`, …), named from the design instead of from its sizes.
- Any design of the same shape fits it: a retune that changes the structure (a PI becoming a PID, a new nonzero in K, a limit the design left out), a member a redesign assigns, an array of laws.
- A design made at start-up deploys as `::Dense`, constructed from the result: `Law<kRes, T>::Dense law{kRes.as<T>()};`.
- Assigning a result of the same shape replaces the gains, the limits and the law's memory.
- Every tick pays for the dense matrices, zeros included.
- On a design made at start-up, `valid()` reports whether the result it was built from succeeded, and a failed one keeps zero gains. Check `res.success` before assigning.

```cpp
static constexpr auto kWeights = design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1};
static constexpr auto kNominal = design::state_feedback(plant, kTs, kWeights);

// Every entry of K a member: the nominal design until a redesign replaces it
static constinit Law<kNominal, float>::Dense regulator{kNominal.as<float>()};

// At start-up, before the first tick: the stiffness measured, the law redesigned for it
void on_stiffness_measured(double k_measured) {
    auto measured = plant;
    measured.A(1, 0) = -k_measured / m;
    const auto res = design::state_feedback(measured, kTs, kWeights);
    if (res.success) {
        regulator = res.as<float>();
    }
}
```

- Keep `design::…` out of the ISR: a design at start-up runs its solver's iterations, capped, on the MCU.
- Read more: [Where the design runs](../guide.md#where-the-design-runs) in the guide.
- Example: [`pendulum/`](../../examples/control/pendulum/) starts upright and redesigns at start-up for an angle it learns then.

</details>

<details>
<summary><code>Law&lt;kRes, T&gt;::Recursive</code>: the recursive Kalman filter</summary>

<a id="recursive"></a>

- On a filter designed from a noise (`design::kalman`, or `design::observer` with a `KalmanNoise`), it is the `KalmanFilter` of the same model and noise, its model and noise constants of the type, its products masked by the model's zeros, its covariance P dense.
- P propagates every tick from the design's steady state, so the gain follows a reading of another `C` and `R`, a reading skipped, or a reset.
- It has no `set_gains` and nothing that sets its model, so `::Tunable::Recursive` is the same type.
- On a gain placed or given (`ObserverPoles`, `ObserverGain`) there is no noise to propagate: `::Recursive` does not compile, and says so.

```cpp
// Process noise density on [position, speed], and the position reading's variance
static constexpr auto kFilter = design::kalman(plant, kTs, design::KalmanNoise{.Q = diag(1e-6, 1e-2), .R = 1e-6});

// The KalmanFilter of the same model and noise: P propagates every tick, from the design's steady state
static constinit Law<kFilter, float>::Recursive filter;

ColVec<2, float> filter_tick(float force_applied, float position) {
    filter.predict(ColVec{force_applied});
    static_cast<void>(filter.update(ColVec{position}));
    return filter.state();
}
```

- Read more: the `KalmanFilter` Doxygen in [`estimation/kalman.hpp`](../../inc/damp/estimation/kalman.hpp).

</details>

## Where the design lives

A `design::` call belongs in the .cpp that ticks its law, `static`, as in the [Example](#example):

- `static constexpr auto kRes = design::…;` and `static constinit Law<kRes, float> law;` sit in the same file.
- Other files call that file's functions (`axis_tick` above), never the law itself.
- Nothing outside the file names `kRes`, so its linkage never matters.

Where several files must name the same design, as a struct with a `Law` member or a function that takes a `Law&` does, a header holds it as `inline constexpr`, and what it is designed from too. The examples' deploy headers, which the sketch and the SIL share, are written this way:

```cpp
// axis_design.hpp: one design that several files of the program name, and what it is designed from
inline constexpr double kTs = 0.01; // [s]
inline constexpr auto   plant = StateSpace{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
inline constexpr auto   kAxis = design::state_feedback(plant, kTs, design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1}, design::IntegralAction{.Q = 80.0});

extern constinit Law<kAxis, float> axis_law;

// axis.cpp
constinit Law<kAxis, float> axis_law;

// isr.cpp includes axis_design.hpp and ticks axis_law
```

Why `inline`: `Law` takes `kRes` by reference, so the type is keyed on the object, not on its value. A plain `constexpr` at namespace scope has internal linkage, so each file that includes the header has its own `kRes`, and each file's `Law<kRes, float>` is a different type. Clang then gives `axis_law` internal linkage and does not emit it for the other files: it warns that the variable has internal linkage but is not defined (`-Wundefined-internal`), and the link fails with an undefined symbol. GCC links it ([#244](https://github.com/Wetmelon/damp/issues/244)). `inline constexpr` is one object for the whole program, so every file names the same type.

## Object functions

The ticks are the family's runtime's. Each spelling has the same ticks; they differ in what sets their values.

| Function | What it does | Spellings | Families |
| --- | --- | --- | --- |
| `step(…)` | The whole tick: predict, update, then control, the command returned inside the limits | All | Every law and estimator. A SISO law's `step(r, y)` is its whole tick, an LQ law's `step(r, m)` is `step(m)` on a regulator, and an observer's `step(y, u)` returns x̂ |
| `update(m)`, `control(…)`, `predict()` | The tick split, for a low-latency ISR: update, control, write the command, `back_calculate`, then predict | All | The LQ laws and MPC. An observer, the ESO and the MHE take `predict(u)` and `update(y)` |
| `back_calculate(u_sat, u_ff = {})` | Records the input the plant received after a clamp downstream of the law, so that the law's memory holds against it | All | Every law, and the ESO |
| `track(u, …)` | Replaces `step` while another source drives the plant, so that the first `step` after it starts from u | All | The LQ laws, MPC and the SISO laws ([Bumpless handover](../guide.md#bumpless-handover)) |
| `limits()` | Reads the limits | All | Every law, and the MHE |
| `set_limits(lim)` | Sets the limits. It returns false and changes nothing for a limit that is not a box, and on `::Tunable` for one the design left out | `::Tunable` and `::Dense`, and every spelling of an MPC | Every law but the repetitive law's `::Tunable`, and the MHE |
| `gains()` | Reads the gains | All | The LQ laws and the SISO laws but the repetitive law. The Smith predictor's are its primary's, `law.primary().gains()` |
| `set_gains(g)` | Sets the gains, or with `set_gains(res)` installs a redesign of the same shape. It returns false and changes nothing for a gain it refuses | `::Tunable`, `::Dense` | The families in [Families](#families) whose last column names a gain |
| `valid()` | Whether the law was built from a design that succeeded | All. On a `constexpr` design's `Law` and `::Tunable` it is true with no flag | Every family |
| `reset()` | Clears the law's memory: integrators, filter state, last command | All | Every family |

Assigning `law = decltype(law){};` starts the whole law over on every spelling. The readings, references and reported inputs are the application's to check with `damp::isfinite` before the tick: [Tick](../guide.md#tick) in the guide.

## Families

| Family | Design | `::Dense` | What `set_gains` takes on `::Tunable` |
| --- | --- | --- | --- |
| LQ laws | `design::state_feedback` | `StateFeedback` (`LQR`, `LQI`, `LQG`, `LQGI`, `OFLQG`) | K, with the integrators' back-calculation map recomputed, or a redesign |
| Observers | `design::observer`, `design::kalman` | `FixedGainObserver`, and `::Recursive` a `KalmanFilter` | M with `set_gain(M)`, or a redesign |
| ESO | `design::eso` | `ESO` | A redesign |
| Model inverses | `design::state_feedforward`, `design::output_inverse` | `StateFeedforward`, `OutputInverse` | A redesign |
| MPC | `design::mpc` | `MPC` (`OFMPC`) | None: its filter's gains go through `law.estimator`, and its QP data are members on every spelling |
| MHE | `design::mhe` | `MHE` | None: there is no `::Tunable` yet, and the `Law` is the `MHE` with members |
| PID | `design::pid` | `PIDController<T>`, the full PID | `PIDGains`, within the design's terms |
| PR | `design::pr` | `PRController` | `PRGains` |
| Lead-lag | `design::lead`, `lag`, `lead_lag`, `lead_lag_direct` | `LeadLagController` | One `LeadLagGains` per section |
| Repetitive | `design::repetitive` | `RepetitiveController` | None: a new period is a new buffer |
| SMC, STSMC | `design::smc`, `design::stsmc` | `SMCController`, `STSMCController` | `SMCGains`, `STSMCGains` |
| ADRC | `design::adrc` | `ADRCController` | `ADRCGains` (ω_c, ω_o, b₀) |
| ESC | `design::esc` | `ExtremumSeekingController` | `ESCGains` |
| Smith predictor | `design::smith_predictor` | `SmithPredictor`, its primary a full PID | None of its own: the primary's, through `law.primary().set_gains(g)` |

An MPC on the measured state has no filter to fold, so its `Law` and `::Tunable` are its `::Dense`, and it keeps the `valid()` flag. The MHE keeps it too.

The other families have no `Law`: the ESKFs and the INS, RLS, the orientation filters, the DOBs, the PLLs, the encoder tracker and the relay test. Each deploys as its runtime built from the result, `EncoderTracker<float> tracker{kRes.as<float>()};`.

## Deployment

- **Constant evaluation.** The design runs in the compiler. GCC needs `-fconstexpr-ops-limit` raised for designs of about 10 states or more, and the examples' designs fit clang's default budget, which `make` checks.
- **Static storage.** `Law` and `::Tunable` construct as `constexpr`, so `constinit` puts the law in the load image, with no constructor at start-up and no guard on first use. `::Dense` does the same from a `constexpr` result.
- **Freestanding.** `Law` and `::Tunable` build and tick with no C++ standard headers, on the ETL backend: [`checks/nostd/nostd_check.cpp`](../../checks/nostd/nostd_check.cpp) runs under `make`.
- **RAM.** `Law` holds only the law's memory. `::Tunable` adds the design's gains and limits, its nonzeros only, and `::Dense` every entry. An option a design leaves out costs `Law` and `::Tunable` no code ([`checks/pay_for_use.cpp`](../../checks/pay_for_use.cpp)) and no RAM (the tests compare sizes).
- **Floating-point flags.** Every product with a matrix of a `constexpr` design's `Law` or `::Tunable` is expanded at compile time over the design's nonzeros, so an exact 0 is no code under strict IEEE too. The ticks hold under `-ffast-math`.
- **Concurrency.** One context owns a law, and a retune happens between ticks in that context. Damp adds no lock: [Who owns a law](../guide.md#who-owns-a-law).
- **Toolchains.** g++ 11.3+ and clang++ 19+, C++20. MSVC is not supported.

Cost of the reference ticks, `Law<kRes, float>` at arm-none-eabi-g++ -O2 on a Cortex-M4F, from [`checks/codegen/budget.txt`](../../checks/codegen/budget.txt) at 0.4.1. The cycles are `cycle_guesser.py`'s static estimate, with a loop's body counted once, not a measurement on hardware. `make` fails when a tick grows more than 2% past its row, and the table holds the current numbers on every core and compiler.

| Tick | Instructions | Cycles (estimate) |
| --- | --- | --- |
| PID, input limits and a filtered derivative | 69 | 102 |
| LQI, 4 states and 3 delay states, a `DemandLimit` | 95 | 159 |
| OFLQG, a 9-state filter on 4 readings | 397 | 784 |
| `::Recursive` measurement update, 9 states on 4 readings | 322 | 559 |

## See also

- Designs: each family's call in [design_calls.md](../design_calls.md#the-designs), with its option matrix.
- Composition: `Cascade<Law<kOuter, float>, Law<kInner, float>>` and `SmithPredictor` hold laws and forward to them, and `SwitchedController` sets every law's limits. The [reaction-wheel example](../../examples/control/reaction_wheel/) runs a cascade of two PI `Law`s.
- Contracts: `SisoLaw` and `FeedbackLaw` in [`concepts.hpp`](../../inc/damp/concepts.hpp).
- Narrative: [The three spellings of a law](../architecture.md#the-three-spellings-of-a-law) in architecture.md; [Where the design runs](../guide.md#where-the-design-runs), [Who owns a law](../guide.md#who-owns-a-law) and [Bumpless handover](../guide.md#bumpless-handover) in the guide.
- MATLAB® equivalent: none as an object. A gain from `lqr` or a `pid` object is data, and the deployed code comes from Simulink® Coder™. Its Default parameter behavior is the closest knob: Inlined folds the gains into the code, as `Law` does, and Tunable keeps them in RAM, as `::Tunable` does.

## Version history

| Version | Change |
| --- | --- |
| 0.2.0 | `Law<kRes, T>` added: a `constexpr` design runs on its constants, for the LQ family, the observers, ESO, ADRC, the model inverses and OFMPC's filter, and `design::kalman` through `::Recursive`. |
| 0.4.0 | Breaking: `Law` is constant by default, `::Tunable` holds the values as members, `::Dense` replaces `::Runtime`, and `::Constant` is gone. |
| 0.4.0 | Breaking: a design made at start-up has no `Law`, and the message names `::Dense`. |
| 0.4.0 | Every family's design deploys as a `Law`: PID, PR, lead-lag, repetitive, SMC, STSMC, ESC, Smith predictor and MHE join. |
| 0.4.0 | Breaking: an option or term a design leaves out, and an exact 0, cost `Law` and `::Tunable` no code and no RAM ([#221](https://github.com/Wetmelon/damp/issues/221)). |
| 0.4.0 | Breaking: a filter's `Law` and `::Tunable` keep the last innovation only with `design::InnovationRecord{}`, and `::Recursive` of a gain placed or given does not compile. |
| 0.4.1 | A continuous or failed design's `Law` names its status, and a family with no `Law` says to build its runtime ([#257](https://github.com/Wetmelon/damp/issues/257)). |
| 0.4.1 | The LQ, PID and super-twisting `Law` ticks cost about what careful hand-written C does. |

From the [CHANGELOG](../../CHANGELOG.md).

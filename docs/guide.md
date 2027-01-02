# Guide

How a design runs on the target: where its gains live, how it handles delays and limits, who may change it, and the order of a tick. New to Damp? Begin with [Getting started](getting_started.md). For the right design for a task, see [Find a tool](find_a_tool.md).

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
  - An LQ law takes `set_gains(K)`, which also recomputes what is derived from `K` (the integrators' back-calculation map), or `set_gains(res)`, a redesign of the same shape and sample period, its filter included.
  - An observer takes `set_gains(M)` or `set_gains(res)`, and one of a Kalman design, which reports the NIS, `set_gains(res)` alone: its innovation covariance follows the gain. An ESO, an MHE, and a model inverse take `set_gains(res)`.
  - Retune an `MPC`'s filter through `law.estimator`.
  - A zero that comes from the model stays a zero in any redesign on that model. A zero that one choice of weights happened to give may not. If a retune can make that entry nonzero, use `::Dense`.
- **`Law<kRes, float>::Dense`: any design of the same shape.** It is the family's runtime class with dense members (`PIDController<float>`, `StateFeedback`, `FixedGainObserver`, `MPC`), with its type taken from `kRes`.
  - Use it for a retune that changes the structure (a PI becomes a PID, an entry of `K` becomes nonzero), for a member that a redesign assigns, or for an array of laws.
  - A `constexpr` design is still checked when the program is built, and every tick pays for the dense matrices.
- **Designed on the MCU at startup.** Use this for a plant that is measured or identified at startup.
  - Every design caps its iterations and reports `success` and a `DesignStatus`. Check `success` before the first tick, and keep `design::` calls out of the ISR. [Errors](https://wetmelon.github.io/damp/errors.html) lists every status, and every call that Damp refuses at compile time with the call put right.
  - A design made at run time has no constants to fold, so its `Law<kRes, float>` does not compile. The message names the runtime it deploys as, `Law<kRes, float>::Dense law{kRes.as<float>()};`. The runtime's own name works too, `LQR law{res.as<float>()};`.
  - You can assign a new design of the same shape to that law. [`examples/control/pendulum/`](../examples/control/pendulum/) starts upright and redesigns at startup for an angle it learns then.
  - A repetitive controller's design takes its buffer size as a template argument, `design::repetitive<MaxPeriod>(spec, Ts)`. A `constexpr` design that names one gives its `Law` that buffer too, so `set_frequency()` can lengthen its period.

An exact 0 costs nothing by construction, not because of compiler flags. On a `Law` or a `::Tunable`, every product with a matrix of the design is expanded at compile time over the design's nonzero entries, so the term of a zero is never in the code. In a dense product, the compiler can drop a multiplication by a constant 0 only under `-ffinite-math-only -fno-signed-zeros`, because 0·∞ is NaN. The expanded product needs neither flag, and it also holds under strict IEEE arithmetic.

For example, take a two-axis LQR with decoupled axes, `K = [[k₀₀, k₀₁, 0, 0], [0, 0, k₁₂, k₁₃]]`. Its `Law` holds no gains in RAM and does 4 multiply-adds per tick. Its `::Tunable` holds 4 floats and does 4, and its `::Dense` holds 8 floats and does 8.

### Sharing a design between files

Keep a design and its law in the `.cpp` that ticks them, both `static`, and have other files call that file's functions:

```cpp
// axis.cpp
static constexpr auto kRes = design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0});
static constinit Law<kRes, float> law;

// one input: the command is a number
float axis_tick(float y_ref, const ColVec<2, float>& x) { return law.step(y_ref, x); }
```

Two files may each name their design `kRes`: each law runs its own file's. With g++ 14, that needs Damp 0.7.1 or later ([known issues](known_issues.md#two-files-constants-of-one-name)).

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

## Delays

A delay is an option of a design on the continuous plant with `Ts`, not a parameter of the law's tick.

**Passing `Ts` means a sample and hold at `Ts`.** Every design, `design::pid` included, works on the plant sampled that way, so the hold is already counted. Give only the delay that comes on top of it. `Ts` is the execution period, how often the law ticks.

For a loop ticked in a PWM interrupt, the papers' 1.5 `Ts` splits in two:

| Part | Delay | Where it goes |
| --- | --- | --- |
| Sample, compute, and wait for the timer to load the new duty | 1 `Ts` | You give it: `design::InputDelay{kTs}` |
| The duty held until the next load, half a period on average | 0.5 `Ts` | In the design, from `Ts` |

An up/down counter that samples and loads at both its peak and its valley has `Ts` at half the PWM period, and the same `InputDelay{kTs}`. A loop that samples at one end of the carrier and loads at the other, once per PWM period, waits half a `Ts`: `design::InputDelay{0.5 * kTs}`. A loop that writes its command in the tick that read the sensor, much faster than `Ts`, needs no `InputDelay`.

**Input delay (`InputDelay`):**

- `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})` takes it, and so do `kalman`, `observer`, `mhe`, and `mpc`.
- The delay is `θ ≤ N·Ts`, held in `N` delay states per input. `InputDelay{θ}` is `N = 1`, and `InputDelay<N, ColVec<NU>>{{θ₁, θ₂}}` gives each input its own delay.
- Give the design the plant's own cost and noise. The cost is discretized exactly on the delayed model.
- The delay states are the commands still on their way to the plant. A law on the measured state holds them itself, so its `update(x)` takes the plant's state alone. A law with a filter carries them in the filter.
- An `MHE` holds them too, and its window reads them as known inputs, so its QP is the plant's size.
- With an `InputDisturbance`, the disturbance adds to `u` on its way through the delay states, so the `MHE`'s window estimates the delay states too.
- For a delay of many samples, use a slower `Ts` or a `SmithPredictor`.
- `design::pid` takes it as the loop's delay, and its law holds no delay states: `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`, and `LoopShape` fits and certifies the loop with it, sampled at `Ts`.
- You can also build the delay into a discrete model, `discretize(sys, Ts, design::InputDelay<N>{θ})`, and design on it as on any plant. Its delay states are then part of the measured state, and its noise names `G`, because no noise drives the delay states.

**Measurement delay (`OutputDelay`):**

- `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})` takes it. So do `observer` (its gain from a noise, placed, or given), `mhe` (its window reads each late reading at the state it was taken at), and `state_feedback` or `mpc` with a filter.
- The reading that arrives now was taken `θ` ago.
- The filter holds the readings on their way in `N` delay states per output, and estimates the current state.
- The law's gain and the MPC's QP read none of these delay states.
- `OutputDelay<N, ColVec<NY>>{{θ₁, θ₂}}` gives each output its own delay. One design can take both an `InputDelay` and an `OutputDelay`.
- `discretize(sys, Ts, design::InputDelay{θu}, design::OutputDelay{θy})` gives a discrete model with both built in, to design on as on any plant.

**A filter on the reading (`MeasurementFilter`):**

- A filter ahead of a law is part of its loop: a first-order low-pass at `fc` takes `atan(ωc/(2π·fc))` of phase at the crossover `ωc`.
- `design::pid(model, Ts, rule, design::MeasurementFilter{kLpf})` takes the filter's design result, the one its `Law` runs, so the cutoff is written once. The law does not run the filter: `u = pi.step(r, lpf.step(y))`.
- `SIMC` and `AMIGO` take its low-frequency delay as dead time, and `LoopShape` fits and certifies the loop with the filter in it. A `Require` measures the loop with it, and so does `design::loop_margins(plant, res, design::MeasurementFilter{kLpf})`.
- `design::lead`, `lag`, and `lead_lag` on a plant take it too, and set the gain so that the loop crosses at `ωc` through the filter. The phase it takes there comes out of the margin.
- `design::smith_predictor` adds the filter's low-frequency delay to its delayed model, which the reading is compared with. Its `InputDelay<N>` needs an `N` that holds both.
- It also takes a model, for a filter that is not in the firmware, such as an anti-alias RC: `design::MeasurementFilter{design::lowpass_1st({.cutoff = 1e3})}`, without `Ts`.
- An estimator's design does not take it. Give the estimator the raw reading, not the output of a filter that the firmware runs: `KalmanNoise`'s `R` is the raw reading's variance, and the estimator does the smoothing. With such a filter's states in its model, the best it can do is undo the filter.
- An analog filter ahead of the ADC goes in the estimator's plant, `series(plant, filter)`, whose states the estimator then estimates. Give the filter's states no noise and no weight: `R` stays the variance of what the ADC gives, and an LQR's gain on them comes out 0.

## An encoder at a fraction of the tick rate

The encoder gives an angle `θ`, and the law needs the speed `ω` and perhaps a load `d`. A full-order filter on `[θ, ω]` (with an `InputDisturbance`, on `d` too) carries `θ̂ += ω̂·Ts` through each `predict()`, so `θ̂` moves with `ω̂` on every control tick. A reading then corrects `θ̂`, `ω̂`, and `d̂` together through the gain. Call `predict()` every tick, and `update()` only when a reading arrives. Design the gain for the reading interval, `N·Ts`, and run it on the model of the tick:

```cpp
constexpr double Ts = 1e-3; // the control tick
constexpr int    N = 8;     // an encoder reading every 8 ticks
constexpr auto at_reading =
    design::observer(axis, N * Ts, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});

constexpr auto encoder =
    design::observer(axis, Ts, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{});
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
- **LQI / LQGI** adds an integrator on $`y_{\mathrm{ref}} - C_i y`$ beside the same feedforward. A `SetpointWeights{.b}` scales the feedforward: 1 by default, 0 for the integrators alone (MATLAB®'s `lqi`), or a value between for a softer step. The output settles at `y_ref` at any weight. The integrator takes out a constant disturbance and a constant model error. Use this when the plant will not match the design model.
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

The tables below list what each runtime measures, the references and limits it takes, and what it does when its command is clamped, by its own limits or after the law (`back_calculate`). Every runtime has `valid()`. One built from a design that failed sends 0 (an MPC holds its input), and it does not compile when it is constant-evaluated. Nothing faults at run time. A NaN or ±Inf parameter is refused, as any other parameter out of its domain is. A reading is not checked on the tick: a NaN measurement gives a NaN command, so check readings with `damp::isfinite` before the tick ([Tick](#tick)).

Every law in these tables takes an `ActuatorLimits` and an `ActuatorRateLimits`, except where its row says otherwise, and a clamp after it is reported with `back_calculate()`. The tables list the limits beyond those two. [Limits and anti-windup](#limits-and-anti-windup) says what each one bounds and which option sets it.

### State-space laws

- The five LQ rows are one runtime, `StateFeedback`. It deduces from any LQ design (`StateFeedback law{res}`, or `Law<kRes, T>`) and has the members that its design needs.
- `LQR`, `LQG`, `LQI`, and `LQGI` name what the options produce. Each is an alias of `StateFeedback` that refuses another kind's design. `LQG law{res}` on an LQI's design does not compile, and the message lists the options that an LQG's design has.
- The two MPC rows are also one runtime, `MPC`. It deduces from any `design::mpc`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`).
- Every law here also takes an optional reference state and input, `x_ref` and `u_ref`, and a measured disturbance `d`.

| Runtime | Measures | `y_ref` | Other limits | When the command is clamped |
| --- | --- | --- | --- | --- |
| `LQR` | State `x` | None (a regulator), or on the outputs of a `TrackedOutputs` | `StateLimits` | Nothing to hold but an `InputDelay`'s delay states, which take the clamped command |
| `LQG` | Output `y`, through a filter | None (a regulator), or on the outputs of a `TrackedOutputs` | `StateLimits` | The filter and the delay states run on the clamped command |
| `LQG` with a disturbance model | Output `y`, through a filter on `[x; d]` | On the controlled outputs | `StateLimits`, `DisturbanceLimits` | As the `LQG` |
| `LQI` | State `x` | On the integrated outputs, or on the `TrackedOutputs` beside them | `IntegralLimits`, `StateLimits` | The integrators `ξ` take only the part of their step that leaves the command on the clamp (conditional integration), or unwind over an `AntiWindup`'s `.tracking_time` |
| `LQGI` | Output `y`, through a filter, on `[x; d]` with a disturbance model | As the `LQI` | `IntegralLimits`, `StateLimits`, and `DisturbanceLimits` with a disturbance model | As the `LQI`, and the filter runs on the clamped command |
| `MPC` | State `x`, or output `y` through a filter | None (a regulator), or on the outputs of a `TrackedOutputs`, held or previewed | `OutputLimits`, `StateLimits`, `CoupledLimits` | The limits are constraints of its QP, so it plans inside them. A filter runs on the applied input |
| `MPC` with a disturbance model | Output `y`, through a filter on `[x; d]` | On the outputs that a `TrackedOutputs` or the disturbance model lists (every output where neither lists any), held or previewed | The `MPC`'s, and `DisturbanceLimits` | As the `MPC` |

- Each law sets a limit as the option of its name in the table, and a law without integrators or without a disturbance model has no such limit ([Limits and anti-windup](#limits-and-anti-windup)).
- `IntegralLimits` on an LQ law bounds the integrators' share of the command, $`-K_\xi \xi`$, one entry per input, as it bounds a PID's I term. With fewer integrators than inputs a share can stay past its range.
- `law.set_limits(design::StateLimits{.states = {2}})`, with neither `.outer` nor an end, turns an LQ law's limit on a state off.
- With several inputs, `IntegralAction::paired_inputs` pairs each integrator with one input, so a clamp, or a share at its limit, holds its own integrator alone and a free channel settles with no error.
- On an `MPC`, the QP weights every output of the plant. An `OutputLimits` and a `StateLimits` bound only the outputs and the states that they list, soft by default. A `CoupledLimits` bounds combinations, one for each of its rows. `last_qp_status()` says how the last QP ended.
- An MPC's terminal ingredient (the DARE cost by default, an `InvariantSet`, or a `TerminalCost`) is part of the design. With an `InvariantSet`, `set_limits()` refuses a change of its `ActuatorLimits`, `ActuatorRateLimits`, or `OutputLimits`, because the set was built for those limits.

### SISO laws

| Runtime | Tick | Other limits | When the command is clamped |
| --- | --- | --- | --- |
| `PIDController`, `PIController` | `step(r, y)`, or `step(r, y, dt)` at a measured period | `IntegralLimits`, on the I term | The integral gives back what the tick added, up to what the clamp cut off (conditional integration). With an `AntiWindup{.tracking_time}` it unwinds by back-calculation instead |
| `PDController`, `PController` | `step(r, y)` or `step(r, y, dt)` | None | Nothing to hold |
| `LeadLagController` (one section), `LeadLagController<T, 2>` (`lead_lag`: lead, then lag) | `step(r, y)`, or `step(e)` on the error | None | The last section's recursion runs on the clamped output |
| `PRController` (one resonance), `PRController<T, NH>` (`Harmonics{1, 5, 7}`) | `step(r, y)` or `step(e)` | `IntegralLimits`, on the sum of the resonant terms | The resonant terms give back what the tick added, in the order listed and never more in all than the clamp cut off. With an `AntiWindup{.tracking_time}` they unwind instead |
| `RepetitiveController` | `step(e)` | No limits at all: it adds to another law's command, and the clamp is on the sum | A sample that the clamp cut off is not learned |
| `SmithPredictor` | `step(r, y)` | Its primary law's: the getters and `set_limits()` forward to it | The primary law's memory holds, and the internal models run on the input reported |
| `ADRC` (the `StateFeedback` of `design::adrc`) | `step(r, y)` | `DisturbanceLimits` | The observer runs on the clamped command, so f̂ does not take the clamp for a load |
| `SMCController` | `step(r, y)` | None (its output is also within `±k/b₀`) | Nothing to hold: it keeps only the last error |
| `STSMCController` | `step(r, y)`, or `step_sliding(s)` on a sliding variable | None | The integral state `v` holds |
| `ExtremumSeekingController` | `step(J, valid)` | `OptimumLimits`, on `û` alone. Its `ActuatorLimits` is on `û + dither`, and it takes no `ActuatorRateLimits`, which would clip the dither | `û` stays inside its limits, and follows a clamp reported with `back_calculate()` |

Where there is nothing to hold, `back_calculate()` only sets the input that the next move limit starts from.

**PID runtimes:**

- The PID rows are one runtime, `PIDController<T, Mode>`, and aliases name its narrower modes (`PIController`, `PDController`, `PController`).
- `PIDController pid{res}` deduces a PID from a design.
- `Law<kRes, T>` of a `constexpr` design is the narrowest mode its gains need, with only the terms they hold: a `Kp`, `b`, `c`, `Tf`, or `tracking_time` at an exact 0 or 1 is no member and no code.
- The reference has the setpoint weights `b` on the proportional term and `c` on the derivative.
- The integral is stored as the I term, in `u`'s units, so a new `Ki` does not bump the command.

**Gains at run time:** on a `::Tunable` or a `::Dense`, read them with `gains()` and set them with `set_gains()`, which refuses a value that is not finite or not in range: it returns `false` and changes nothing. `set_gains(res)` installs another design of the same structure and sample period, and keeps the limits and the memory. A runtime with no design yet, such as a default-constructed `::Dense`, starts on it with the design's limits. The rule is the same on every law, observer, and scheduled table.

| Runtime | `gains()` |
| --- | --- |
| PID | The continuous `design::PIDGains` (`Kp`, `Ki`, `Kd`, `Tf`, `b`, `c`, `tracking_time`) |
| `PRController` | `design::PRGains`, which carries the `tracking_time` too. `set_frequency()` sets the resonant frequency alone, in Hz |
| `LeadLagController` | A `design::LeadLagGains` per section |
| `SMCController`, `STSMCController` | `design::SMCGains`, `design::STSMCGains` |
| `RepetitiveController` | `design::RepetitiveGains`. `set_frequency()` moves its period to a fundamental that drifts, within its buffer: name one with room, `design::repetitive<MaxPeriod>(spec, Ts)`, to follow a frequency that drops |
| `ExtremumSeekingController` | `design::ESCGains` |
| `ADRC` | A redesign at new bandwidths: `set_gains(design::adrc(…))` |

### Composition and safety filter

| Runtime | Tick | Limits | When the command is clamped |
| --- | --- | --- | --- |
| A cascade (`design::cascade`) | `step(r, m_outer, m_inner)`, at the inner law's rate; the outer law on one tick in `InnerTicks` | The inner law's: the getters and `set_limits()` forward to it; the outer law keeps its own, on the references it drives | While an inner command is on its actuator limit or its move limit, or a limit on a state or an output inside the inner law is active, the outer law holds where the inner loop is |
| `SwitchedController` | `set_mode()`, `step(r, y)`, `inject(u)` | `ActuatorLimits`, `ActuatorRateLimits`: the active law's, and `set_limits()` sets them on every law | `back_calculate()` goes to the active law |
| `ActionGovernor` | `filter(u_des)` | `A·u ≤ b` (box, affine, or CBF rows); `set_limits(b)` each tick | If the projection fails, it sends the last safe `u` |

### Estimators

| Runtime | Limits | What they bound |
| --- | --- | --- |
| `MHE` | `StateLimits`, `DisturbanceLimits` | The states its `StateLimits` lists, soft or hard, and `d̂` as hard rows of the window |
| `FixedGainObserver`, `KalmanFilter` with a disturbance model | `DisturbanceLimits` | `d̂`, clamped after each update |
| `DOB`, `InnovationDOB` | `DisturbanceLimits` | `d̂` alone: the command a `DOB` returns is not clamped, and its estimate takes the input reported |
| `RLS`, `FirstOrderPlantEstimator`, `PlantParameterEstimator` | `ParameterLimits` | The parameters |
| `PlantParameterEstimator` with a disturbance model | `DisturbanceLimits` too | `d̂`, clamped with the parameters after each reading taken |

## Limits and anti-windup

Every law follows the same contract:

- **The actuator limit** is a `Bounds` (`{.lower = -12.0, .upper = 12.0}`), unbounded by default. Every law that has one takes it among its design's options, as `design::ActuatorLimits{.lower = -12.0, .upper = 12.0}`. A limit that is not a box (an end not finite, or lower above upper) is refused.
- **The tick returns a command inside its limits**, and the law's memory holds against that clamp with nothing else to set.
  - An integral does not run on behind the clamp. By default it takes only the part of its step that leaves the command at the clamp. With a `design::AntiWindup{.tracking_time}`, on a PID, a PR, and an LQ law with integrators, it unwinds by back-calculation instead.
  - An observer or an internal model takes the clamped command as the input applied.
- **A clamp after the law** is reported with `back_calculate(u_sat, u_ff = {})`. `u_sat` is what the plant received, and `u_ff` is what was added to the law's command before the clamp. The law's memory holds against that clamp the same way. With a filter between the law and the clamp, `design::series` does the reporting, with other controllers added to the command, `design::augment` does, and with a feedforward of the reference, `design::feedforward` does, on a law with several inputs too (`design::per_channel`). Where the clamp is in another unit, behind an actuator's dead zone or curve, `design::actuator_map` does.
- **The move limit** is a `design::ActuatorRateLimits{.lower = -20.0, .upper = 20.0}`, a rate in `u`'s units per second.
  - The move from the input applied last tick is clamped to the rate times the tick's period: ±0.2 a tick at `Ts = 0.01`. A PID's `step(r, y, dt)` multiplies the rate by that measured `dt`.
  - The input applied last tick is the last command, `u_sat − u_ff` after a `back_calculate()`, or the `u` of a `track()`. After construction and after `reset()` it is 0, or the point's `u` on a design about an operating point.
  - The command is then clamped into the actuator limit, which wins where the two do not meet. An MPC has both as rows of its QP instead.
  - The law's memory holds against it as against the actuator limit.
- **`saturated()`** says whether the last command is at a limit, so that code around the law can hold its own integral or an adaptation.
  - At a limit is at an end of the `ActuatorLimits`, whether the clamp put the command there or it landed there, or a move that the `ActuatorRateLimits` cut. On a law with several inputs, one of them is enough. A law whose range ends at its rest command, such as a heater's `{.lower = 0.0, .upper = 1.0}`, reads true at rest.
  - It says so of what `last_command()` reads. After a `track(u, …)` that is `u`. After a `back_calculate(u_sat)` it is still the command on a SISO law and an ADRC, and `u_sat` on an LQ law and an MPC.
  - A move limit's base is overwritten with the command, so a law with an `ActuatorRateLimits` keeps a flag for whether it cut the last command, one more word of RAM at most. A law without one keeps nothing more.
  - An LQR on the measured state without a move limit keeps no command, and has neither `last_command()` nor `saturated()`.
- **`i_term()`** is the integral's share of the command, in its units, on a PID and on an LQ law with integrators: what the `IntegralLimits` bound.
- **At run time**, set a limit with the option its design takes: `law.set_limits(design::ActuatorLimits{.lower = -0.8f, .upper = 0.8f});`. Every law and estimator does.
  - It takes one option or several, in any order, and keeps the limits that the call leaves out. An end left out is unbounded.
  - It refuses a limit that is not a box: it returns `false`, and of several options it takes none.
  - A getter for each kind returns the limit in force as that option. To move one end, change it there: `auto lim = law.actuator_limits(); lim.upper = 0.5f; law.set_limits(lim);`.
  - An option of an MPC's or an MHE's that holds more than its ends (the list and the softness of an `OutputLimits` or a `StateLimits`, the matrices of a `CoupledLimits`) keeps the rest as designed. Its getter returns the whole option, and `set_limits()` returns `false` for one with another list, softness, or matrix.
  - A design's result holds the limits its law starts with, `res.limits`.
  - A `constexpr` design's `Law<kRes, T>` holds its limits as constants of the type, with no `set_limits()`. The `Law` of an MPC and of an MHE keeps them in RAM, where its `set_limits()` moves them, and the rest of its QP in flash.
- **A limit the design leaves out costs nothing** on a `constexpr` design's `Law<kRes, T>` and its `::Tunable`: no clamp in the tick and no RAM.
  - Its getter reads it back unbounded, and the `::Tunable`'s `set_limits()` of it does not compile.
  - For a law that must gain a limit at run time, use `::Dense`. It holds every limit that its design takes, unbounded until set. An LQ law's move limit is part of its design, and so are an MPC's and an MHE's limits but those on `u` and `d̂`: give the option where a retune may need one, its ends left out. A design made at startup deploys as `::Dense` too.

A limit is in the units of what it bounds. A getter returns it:

| Getter | Option | What it bounds |
| --- | --- | --- |
| `actuator_limits()` | `ActuatorLimits` | The command `u` |
| `actuator_rate_limits()` | `ActuatorRateLimits` | The rate of `u`, per second |
| `integral_limits()` | `IntegralLimits` | The integral's own share of `u`, per input: a PID's I term, the sum of a PR's resonant terms, or $`-K_\xi \xi`$ on an LQI or an LQGI. About an operating point it is without `u_op` |
| `disturbance_limits()` | `DisturbanceLimits` | The estimate `d̂`, in `d`'s units |
| `state_limits()` | `StateLimits` | The states an MPC's plan or an MHE's window holds, or the reference of one state on an LQ law |
| `output_limits()` | `OutputLimits` | The outputs an MPC's plan holds |
| `coupled_limits()` | `CoupledLimits` | Linear combinations of an MPC's signals |
| `optimum_limits()` | `OptimumLimits` | An extremum seeker's estimate `û` of its optimum |

Two blocks that are not laws take limits the same way. `design::relay_test` takes an `ActuatorLimits`, which `RelayAutotuner` reads and sets with `actuator_limits()` and `set_limits()`. `design::pll` takes a `FrequencyLimits`, the band in Hz of the frequency it tracks, half the nominal frequency on either side when left out, read with `frequency_limits()`.

A limit on a **state** or an **output**, or one that several inputs share, needs a prediction:

- `design::mpc` takes an `OutputLimits` on any output and a `StateLimits` on any state, soft or hard. Its `CoupledLimits` limits combinations: a budget that two actuators share, or the circle of a two-axis current as an octagon.
- `design::mhe` takes a `StateLimits` on any of the plant's states, soft or hard, which `set_limits()` moves at run time.
- An `ActionGovernor` goes around any law.

A `StateLimits` on `design::state_feedback` does less, as an LQ law has no prediction:

- It clamps the state's reference, with the gain read as a cascade, and `.outer` lists the terms that ask for the state. An example is the lean that a balancing robot's position and integral terms ask for: `design::StateLimits{.states = {2}, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}`.
- The law never asks for more than the limits, and a reference of the state's own (a target, an `x_ref`) counts. The state can overshoot its reference and pass them.
- To hold the integral to a share of that reference, give an `IntegralLimits` of the gain on the state times the share.
- The integrators hold against it as against the `ActuatorLimits`, or unwind with an `AntiWindup`.
- It is a heuristic on the gain: nothing certifies the loop while this clamp is active.
- [lq_state_limits.md](lq_state_limits.md) derives it, with its limits and the published work nearest to it.

**References and feedforward** are also the same across laws:

- A SISO law takes its reference as `r`. A state-feedback law or an MPC takes `y_ref`, one entry per tracked output. A regulator takes no `y_ref`.
- The state-feedback laws and the MPC also take a reference state and input, `control(y_ref, x_ref, u_ref)` and `step(y_ref, x_ref, u_ref, y)`. The law's clamp covers the whole command.
- With an `InputDelay`, `x_ref` may also be the whole delayed model's: the plant's states, then the inputs of the last `N` ticks, newest first. A `StateFeedforward` or an `OutputInverse` designed with the same delay works on that state, and the law then follows a moving trajectory exactly. With the plant's states alone, the law takes `u_ref` for each input still on its way, which is exact only at a steady state.
- With a `MeasuredDisturbance`, `d` comes after the reference and its feedforward: `control(y_ref, x_ref, u_ref, d)` and `step(y_ref, x_ref, u_ref, d, x)`. A regulator, which has no `y_ref`, takes `control(d)` and `step(d, x)`. An MPC designed with a `DisturbancePreview` also takes `d` at each period of its horizon in the same place.
- An MPC poses its QP about `(x_ref, u_ref)` and carries that point on the model over the horizon, as the LQ gain does. Its limits on outputs and states stay on the absolute outputs and states. If a limit should move with the reference, move it at run time with `set_limits()`.
- A feedforward added *outside* the law is `u_ff`. Pass it to `back_calculate(u_sat, u_ff)`, so that the law does not take it for saturation.
- An MPC takes a constant `y_ref` or a `Preview` of it, with a target for each step, and `Ru` weights the input from the target's. `set_input_target()` replaces the target's input, and `clear_input_target()` restores it.

Not covered yet: `STSMCController`'s integral state has no limit of its own. `SwitchedController` starts a law without `track(u, r, y)` (a `SISOController` that is not a `SISOLaw`) from its reset state.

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

Limits go the same way: a second set of limits, applied with `set_limits()`. So does a redesign of the same shape, applied with `set_gains(res)` on the laws that take one (a PID, a PR, a lead-lag, SMC, STSMC, ESC, a repetitive controller, the LQ laws, an MPC, the observers, an MHE, the ESO, the model inverses). A law of `design::adaptive` makes the redesign itself, from the plant: `set_plant(plant)`. If `set_gains()` refuses the redesign because it changes the structure, fill a second `Law<kRes, T>::Dense` the same way, and have the ISR assign it to the `::Dense` law it ticks. That assignment replaces the law's memory too.

A redesign on the device can take far longer than a tick, so run it in the background task and hand over its result. [What it costs on the device](../examples/control/relay_autotune/relay_autotune_derivation.md#what-it-costs-on-the-device) estimates the flash, the stack, and the instructions of a PID's redesign on a Cortex-M4F, with and without a `Require`. The table at `MPC::set_gains` in [mpc.hpp](../inc/damp/controllers/mpc.hpp) gives those of an MPC's.

## Bumpless transfer

While another source drives the plant (an operator, another law), call the law's `track(u, …)` in place of `step(…)`. Each `step()` overload has a matching `track()`, with the applied input `u` first and then the arguments of `step()`. `track()` predicts and updates as `step()` does, then sets the law's memory to give `u` at this state, with these arguments, as far as that memory can. There is no mode flag: the law tracks for as long as you call `track()`.

```cpp
law.track(u_applied, r, y); // in place of step(r, y) while another source drives
u = law.step(r, y);         // handover: a PI's first command is u_applied
```

Whether the first `step()` after it returns `u` depends on the law. One with an integral does. One with nothing to preload, such as an LQR, a P, or an ADRC, returns its own command, unless its design has a `design::Handover`.

| Law | What `track()` leaves | The first `step()` |
| --- | --- | --- |
| `PIDController`, `PIController` | The integral, preloaded at this `r` and `y`, the setpoint weight `b` included, then clamped into the integral limits | `u` |
| `STSMCController` | The integral state `v`, preloaded by `track(u, r, y)` or `track_sliding(u, s)` | `u` |
| `LQI`, `LQGI` | `ξ`, preloaded through `(∂u/∂ξ)⁺`, the back-calculation map, then their share held in the `IntegralLimits` | `u` with as many integrators as inputs, and the least-squares nearest with fewer |
| `LeadLagController` | The last section's memory, preloaded by `track(u, r, y)` or `track(u, e)`. The sections before it run on the error | `u`. A last section with its pole at `z = 0` (`p = 2/Ts`) has no memory to preload, and returns its own output, or `u` with a `Handover` |
| `PRController` | The resonators run on the error, then the first one's output is shifted to give `u` | Continues a `u` at the resonance. A resonator holds no constant: a constant `u` comes back short by `κ·u`, with `κ ≈ (ω₀·Ts)²`, or exactly with a `Handover` |
| `SmithPredictor` | Both models run on `u`, and the primary law tracks `u` at the prediction | As its primary law |
| `ExtremumSeekingController` | `track(u)`: `û` follows `u` inside its limits, the gradient's filters restart, and the dither holds its phase | `u` plus the dither |
| `ADRC` | The observer runs on `u`, so f̂ follows the plant | Its own command, or `u` with a `Handover` |
| `LQR`, `LQG` | An `LQG`'s filter predicts with `u`, and with the measured `d` | Its own command, or `u` with a `Handover` |
| `LQG` with a disturbance model | The filter predicts with `u` and learns the load | `u` at a steady state. Away from one, its own command, or `u` with a `Handover` |
| `MPC` | `u_prev = u`. A filter predicts with `u`. No QP is solved while tracking, and the solver's warm start stays as the last solve left it | A move from `u`, weighted by `Rdu` and held to the `Δu` limits of an `ActuatorRateLimits`. With a disturbance model it is `u` at a steady state |
| `PDController`, `PController` | The derivative memory follows the measurement | Its own command without a derivative kick, or `u` with a `Handover` |
| `SMCController` | The last error | Its own command, or with an `ActuatorRateLimits` a move from `u` at that rate. It takes no `Handover` |
| `RepetitiveController` | `track(u, e)`: the internal model, held and kept in phase with the period. The error is not learned | Its correction, as before |
| A cascade (`design::cascade`) | `track(u, r, m_outer, m_inner)`: the inner law tracks `u`, and the outer law tracks the outputs its references hold | `u` where both laws have an integral |
| `SwitchedController` | `track(u, r, y)` goes to the active law. A law switched in first tracks the last applied command by itself | As the active law |

- **`Handover`:** with a `design::Handover{.fade_time}` among the design's options, the first `step()` is `u`, and the mismatch `e = u − u_law` decays by `exp(−Ts/fade_time)` each tick (`exp(−dt/fade_time)` on a PID's `step(r, y, dt)`), within the actuator limits.
  - `state_feedback`, `pid`, `smith_predictor`, `pr`, and `adrc` take it, and a lead-lag design only where its last section's pole is at `z = 0`.
  - A law with integrators takes `e` as a feedforward, and the option fades what their preload leaves: an integral held at its limit, or fewer integrators than inputs.
- **Limits:** the law cannot emit a `u` outside its actuator limits, so it hands over from `u` clamped into them. The filter and the delay states of an LQ law still take the `u` that the plant received.
- **Any law with an `InputDelay`:** the delay states hold `u`.
- **Any law with an `ActuatorRateLimits`:** the next move starts from `u`, so the first command is at most one tick's rate away from `u`.
- **Cost:** `track()` adds nothing to `step()`, and a law without a `Handover` pays nothing for one.
- **A split tick:** call `predict()` once after the last `track()`, as `step()` does at its start.

## Tick

`step(y_ref, m)` (`step(m)` on a regulator) is `predict()`, then `update(m)`, then `control(y_ref)`. For the lowest latency from reading to command, split the tick in the ISR: `update(m)`, `control(y_ref)`, write the command, `back_calculate()`, `predict()`. If a stage after the law clamps the command, pass the input applied to `back_calculate(u_sat, u_ff)`. While another source drives the plant, `track(u, y_ref, m)` takes the place of `step(y_ref, m)` ([Bumpless transfer](#bumpless-transfer)).

Checking readings, references, and reported inputs is the application's job. Use `damp::isfinite`, which tests the bits and so holds under `-ffast-math`. Only the application knows whether a failed sensor should stop the plant, hold the last command, or switch to a backup. A NaN or ±Inf that reaches a law stays in its memory until you reset it: `reset()` clears the integrators and returns a filter to its start (its design's `InitialEstimate`, else 0 or the operating point), `estimator.reset(x0)` restarts a filter elsewhere, and `law = decltype(law){}` starts the whole law over.

Check the readings, not the command. Under `-ffast-math` a clamp can turn a NaN command into one of its limits, so a test on `u` before the PWM write never fires while the law's memory holds the NaN.

A law on a filter keeps commanding through a bad reading. The filter refuses it and predicts, the delay states move on, and the command comes from the prediction. An LQGI's integrators hold for that tick. A glitch, a finite reading far from the prediction, is taken like any other unless the design has a gate: with `InnovationGate{.max_nis = 6.63}` among its options, beside the `KalmanNoise`, the filter rejects it, `last_status()` is `rejected`, and the law goes on the same way. `last_status()`, on every law with a filter, is `refused` until the next reading it takes, so count the refusals: the prediction drifts from the plant while they last. A reference or a reported input is not tested there either.

A state filter's `update()` skips a reading that is not finite by itself: the estimate keeps its prediction for that tick, and `last_status()` returns `UpdateStatus::refused`. The orientation filters and `INSNavigator` predict on a reading, the gyro's or the IMU's. If it or its `dt` is not finite, the estimate stays where it was, and `last_status()` is `refused` too.

## What a tick costs

What a law computes per tick is fixed when you design it, but for an MPC or an MHE, whose QP takes more iterations at a limit. These are the instructions that a Cortex-M4F executes for one tick, on code from g++ 14:

| Law or filter | `-O2` | `-O3` | Stack [bytes] | RAM [bytes] |
| --- | --- | --- | --- | --- |
| A PID with limits and a filtered derivative | 41, 50 at most | 41, 50 at most | 0 | 24 |
| A cascade of two PIs, the outer on one tick in 10 | 58, 124 at most | 54, 118 at most | 8 | 48 |
| An LQR on 4 states, with limits | 28 | 28 | 0 | 0 |
| An LQI on 4 states, with limits and 3 periods of input delay | 74 | 74 | 0 | 44 |
| An LQG with a disturbance model: 9 states in its filter, 4 readings, and limits | 236 | 237 | 32 | 64 |
| An update of a recursive Kalman filter: 9 states, 4 readings | 3,074 | 3,109 | 476 | 396 |
| An update of a 15-state INS filter by a position, with its lever arm | 11,013 | 4,408 | 1,928 | 1,876 |
| An MPC on that LQG's filter: 10 steps, 5 moves, and two outputs limited | 22,000, 33,200 at most | 11,300, 19,300 at most | 1,568 | 424 |
| An MHE over 10 steps: 4 states, 4 readings, and a state limited | 15,400, 71,200 at most | 9,800, 50,100 at most | 10,420 | 608 |
| A nonlinear MPC of a cart-pole over 10 steps, its force and its track limited | 226,000, 275,000 at most | 114,000, 141,000 at most | 2,812 | 2,324 |

- The first number is the median over a few hundred ticks on inputs that move and jump, and "at most" the largest of them.
- The stack is the larger of the two levels'. The RAM is what the law keeps from tick to tick. The gains of a `Law<kRes, float>` are constants in flash, and take none.
- A processor at 168 MHz executes at most 168 instructions in a microsecond. It executes fewer where flash has wait states, and a division takes 14 cycles. So read the table as a lower bound on the time, and measure your own tick on your board.
- `-O3` pays for the laws that loop over matrices, an MPC, an MHE, and a large filter. The others are straight-line code at either level.

`python tools/run_ticks.py mine.cpp` counts a tick of your own, in an emulator: a file with one `extern "C" float tick__mine(const float* x)`. It also [compares the commands](#checks-by-other-tools) with the same tick built for your PC.

## A design report for review

A `constexpr` design folds into the firmware as constants, so a changed gain is a changed binary with no changed line a reviewer reads. A design report puts those numbers in a file under review. The product lists the laws it deploys in one host program built beside its SIL, a call each, and commits the program's output:

```cpp
#include "damp/workbench.hpp"

int main(int argc, char** argv) {
    std::ostringstream report;
    bool ok = analysis::write_report<float>(report, "balance", lqg, upright, design::Require{.phase_margin = 30, .gain_margin_db = 3});
    ok = analysis::write_report<float>(report, "notch", kNotch) && ok;
    if (argc > 1 && std::string_view(argv[1]) == "--write") {
        std::ofstream("product_report.txt", std::ios::binary) << report.str();
        return ok ? 0 : 1;
    }
    return (analysis::matches_golden(report.str(), "product_report.txt", std::cerr) && ok) ? 0 : 1;
}
```

Run it in the build. A change of a design fails it until the committed copy is rewritten with `--write`, and that file's diff is the review. [`examples/control/cart_pole/cart_pole_report.cpp`](../examples/control/cart_pole/cart_pole_report.cpp) is such a program, and `make reports` rewrites its [`cart_pole_report.txt`](../examples/control/cart_pole/cart_pole_report.txt). For a gain schedule, give a function in place of the plant, the plant at each value of the scheduling variable: the report then has the loop at every point, and halfway between each two, on the gains the law blends there (an MPC's law switches designs, and each is checked as far as it runs), as in [`scheduled_speed_report.cpp`](../examples/control/scheduled_speed/scheduled_speed_report.cpp).

For each law the report gives:

- the design's family and kind (`design::state_feedback, LQG`), its status, its sample time, and its sizes;
- its values as the `Law` holds them, in the scalar it deploys in: a PID's gains, an LQ law's `K` and its target's maps, a filter's model with `L` and `M`, an MPC's QP sizes, iteration budget, and unconstrained law, a filter's coefficients, each grid point of a schedule, each part of a composite (a cascade's two laws, or a law and its prefilter), and an explicit MPC's table with the MPC it solves;
- its limits and its operating point;
- given the plant, for a linear law: the closed loop's poles on that plant at the law's period, and the margins of `design::loop_margins`. Without one, a filter's or an estimator's own poles;
- a `PASS` or `FAIL` line per check: the design succeeded, the poles are inside the unit circle, the margins meet the `design::Require` given to the report, and the margins a design given a `Require` carries agree with the report's. The report recomputes each check from the plant rather than reading it from the result, and returns false when one fails.

A deployed value is written with as many digits as read back to the same `float` or `double` (`%.9g`, `%.17g`): exact, and readable in a diff, where a hex-float would be exact but not readable. A pole or a margin is written to six digits, since the host computes it at run time and may round its last bits differently. A family the report does not name yet still gets its status, its sample time, and its checksum.

### Checks by other tools

The report checks a design with Damp's own code. Three more checks do not rely on it:

- **The loop, in python-control.** Under each loop's margins the report has the plant and the law as matrices. `python tools/check_report.py product_report.txt` reads them, closes the loop again, and compares the poles, the gain, phase, and delay margins at each input, Ms, the disk margin, and the bandwidth. It needs `pip install control`.
- **The command, as your target computes it.** `python tools/run_ticks.py mine.cpp` builds a tick with `arm-none-eabi-g++` and runs it in an emulator of a Cortex-M4F. It builds the same tick with your PC's g++, calls both on the same inputs, and prints how far the two commands are apart, relative to the largest. On the laws of [the table above](#what-a-tick-costs) that is 2e-6 at most.
- **What your tests run, in gcov.** The compiler runs a `constexpr` design, so the program holds only the law's tick, and gcov counts which of its lines and branches your test ran. Put the law and its test in a file of their own, and build it without optimization:

```bash
g++ -std=c++20 -O0 -fno-inline --coverage -Iinc law_test.cpp -o law_test
./law_test
gcov -b -c *.gcda
```

gcov prints the share for each header, and writes a copy of each header with the count beside its lines, `#####` where none of your tests went. Lines that often show up there are the filter's refusal of a reading that is not finite, and a limit that the test never reached.

### The checksum

`damp::law_crc<float>(kRes)` is the CRC-32 (zlib's) of the design's values in `float`, every number of the result, each in little-endian order, so a big-endian target gets the same value. The report prints it, and the firmware computes the same constant from the same design:

```cpp
static constexpr uint32_t law_checksum = law_crc<float>(lqg); // log it at boot
static_assert(law_checksum == 0x9E1CE819U);                   // or pin the value in the report: a changed gain fails the build
```

Either way, the binary on the bench names the design a review signed off. The checksum is computed from the design, not read back from flash, so it doesn't check the memory the constants sit in. `law_crc`'s reference page lists the bytes it covers.

MATLAB®'s Simulink Report Generator writes a model's parameters to a document, and the IEC Certification Kit checks a model's checksum against its generated code. Here the design and the firmware are the same source, so the report and the checksum stand in for both.

## Recommended habits

| Habit | What it does |
| ----- | ------------ |
| Mark designs `constexpr` | Plants, gains, and `design::` results evaluate at compile time. A runtime built from a failed `constexpr` design does not compile, so a failed design fails the build instead of giving a wrong gain. For a design made at startup, check `result.success`. |
| Deploy as `Law<kRes, float>` or `.as<float>()` | The design stays in `double` for its numerics, and the MCU runs `float`. You convert once, at the boundary, instead of mixing precisions on every tick. |
| Declare runtime objects `constinit` | Controllers and estimators in static storage are initialized in the load image, not by a constructor at startup. There is no heap, and nothing to set up in the interrupt on first use. |
| Use `StateSpace`, `TransferFunction`, and `ZPK` | Plants and their interconnections (series `*`, parallel `+`, `feedback`, `discretize`, …) share the LTI types, instead of `A`/`B` arrays local to one module. |
| Use `damp::` math, not `std::`, on the target | `damp::sin`, `sqrt`, `exp`, and the others go through `MathBackend<T>`, which is `constexpr` at design time and swappable on the target. `damp::array`, `optional`, and `clamp` are aliases of the same kind. Raw `std::` skips that path and breaks freestanding builds. |

Also keep `design::` calls out of the PWM ISR, and prefer `mat::solve` to forming an inverse. Runtime types default to `float`, and designs to `double`.

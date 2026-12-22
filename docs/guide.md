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
  - An LQ law takes `set_gains(K)`, which also recomputes what is derived from `K` (the integrators' back-calculation map), or `set_gains(res)`, a redesign of the same shape, its filter included.
  - An observer takes `set_gains(M)` or `set_gains(res)`, and one of a Kalman design, which reports the NIS, `set_gains(res)` alone: its innovation covariance follows the gain. An ESO and a model inverse take `set_gains(res)`.
  - Retune an `MPC`'s filter through `law.estimator`.
  - A zero that comes from the model stays a zero in any redesign on that model. A zero that one choice of weights happened to give may not. If a retune can make that entry nonzero, use `::Dense`.
- **`Law<kRes, float>::Dense`: any design of the same shape.** It is the family's runtime class with dense members (`PIDController<float>`, `StateFeedback`, `FixedGainObserver`, `MPC`), with its type taken from `kRes`.
  - Use it for a retune that changes the structure (a PI becomes a PID, an entry of `K` becomes nonzero), for a member that a redesign assigns, or for an array of laws.
  - A `constexpr` design is still checked when the program is built, and every tick pays for the dense matrices.
- **Designed on the MCU at startup.** Use this for a plant that is measured or identified at startup.
  - Every design caps its iterations and reports `success` and a `DesignStatus`. Check `success` before the first tick, and keep `design::` calls out of the ISR.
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

The tables below list what each runtime measures, the references and limits it takes, and what it does when its command is clamped, by its own limits or after the law (`back_calculate`). Every runtime has `valid()`. One built from a design that failed sends 0 (an MPC holds its input), and it does not compile when it is constant-evaluated. Nothing faults at run time. A NaN or ±Inf parameter is refused, as any other parameter out of its domain is. A single-loop law refuses a tick with a NaN or ±Inf argument and sends its last command ([Tick](#tick)). An LQ law and an MPC do not check theirs: check them with `damp::isfinite` before the tick ([known limitations](known_limitations.md)).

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
| `RepetitiveController` | `step(e)` | Error `e` | None (it adds to another law's command: the clamp is on the sum) | `back_calculate()`; `track(u, e)`; `set_frequency()` |
| `SmithPredictor` | `step(r, y)` | `r` | The primary law's: `limits()` and `set_limits()` forward to it | `back_calculate()` reaches the internal models and the primary law; `track(u, r, y)` |
| `ADRC` (`StateFeedback` of `design::adrc`) | `step(r, y)` | `r` | `actuator`, `actuator_rate`, `disturbance` (`design::StateFeedbackLimits`) | The observer runs on the clamped command; `back_calculate()`; `track(u, r, y)` runs the observer on `u` |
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

- `PRController` and `LeadLagController` read and set their limits the same way, as a `design::PRLimits` or a `design::CommandLimits`. Both hold `actuator` and `actuator_rate`, from the design's `ActuatorLimits` and `ActuatorRateLimits`. `PRLimits` also holds `resonant`, the limit on the sum of the resonant terms, from `AntiWindup{.limits}`.
- They read and set their gains with `gains()` and `set_gains()`: a `design::PRGains`, or a `design::LeadLagGains` per section. A `PRGains` carries the `tracking_time` of the design's `AntiWindup`, as a `PIDGains` does. `set_frequency()` sets a PR law's ω₀ alone.
- `SMCController`, `STSMCController`, and `ExtremumSeekingController` read and set their limits the same way. SMC and STSMC have a `design::CommandLimits` too, and ESC has `actuator` and `operating_point` (the limit on `û`). ESC takes no move limit, because one would clip its dither. SMC and STSMC also have `gains()` and `set_gains()`. An `ADRC` is a `StateFeedback`: its limits are a `design::StateFeedbackLimits`, and it retunes with `set_gains(design::adrc(…))`, a redesign at new bandwidths.
- `RepetitiveController` has no limits, and reads and sets its gains with `gains()` and `set_gains()`, a `design::RepetitiveGains`. `set_frequency()` moves its period to a fundamental that drifts, within its buffer: name one with room, `design::repetitive<MaxPeriod>(spec, Ts)`, to follow a frequency that drops.
- A `SmithPredictor`'s limits are its primary law's, and a `Cascade`'s are its inner law's.

### Composition and safety filter

| Runtime | Tick | Limits | Saturation & `back_calculate` |
|---|---|---|---|
| `Cascade` | `step(r, y_outer, y_inner)`, at the inner law's rate; the outer law on one tick in N with `design::InnerTicks{N}` | The inner law's (`limits()`, `set_limits()`); the outer law's are its own | `back_calculate()`; the outer law holds while the inner command is on its actuator limit or its move limit; `track(u, r, y_outer, y_inner)` |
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
  - The input applied last tick is the last command, `u_sat − u_ff` after a `back_calculate()`, or the `u` of a `track()`. After construction and after `reset()` it is 0, or the point's `u` on a design about an operating point.
  - The command is then clamped into the actuator limit, which wins where the two do not meet. An MPC has both as rows of its QP instead.
  - Read it and set it per second, as `limits().actuator_rate`. The law's memory holds against it as against the actuator limit.
  - A PID's `step(r, y, dt)` multiplies the rate by that measured `dt`.
- **A limit the design leaves out costs nothing** on a `constexpr` design's `Law<kRes, T>` and its `::Tunable`: no clamp in the tick and no RAM.
  - `limits()` reads it back unbounded, and the `::Tunable`'s `set_limits()` refuses to add it: it returns `false` and changes nothing.
  - That holds for the actuator limit, the move limit, a PID's integral limit, a PR's resonant limit, an LQ law's integrator and demand limits, the `DisturbanceLimits` of an LQG, an MPC, or a filter with a disturbance model, and an ESC's `OperatingPointLimits`.
  - The `Law` holds the limits it has as constants of the type, with no `set_limits()`. An MPC's `Law` keeps them in RAM with its QP data.
  - For a law that must gain a limit at run time, use `::Dense`. It holds every limit its limits struct has, unbounded until set. An LQ law's move limit is part of its design: give an `ActuatorRateLimits` where a retune may need one. A design made at startup deploys as `::Dense` too.

| Law | Limit options | Anti-windup behavior |
| --- | --- | --- |
| `PIDController`, `PIController` | On `design::pid`: `ActuatorLimits`, `ActuatorRateLimits`, `AntiWindup{.limits}`; runtime `set_limits()` | The integral gives back what the tick added, up to what the clamp cut off (conditional integration). With an `AntiWindup{.tracking_time}` it unwinds by back-calculation instead |
| `LQR`, `LQI`, `LQG`, `LQGI` | `ActuatorLimits`, `ActuatorRateLimits`, `IntegralAction::limits`, `DemandLimit`, `DisturbanceLimits`; runtime `set_limits()` | The integrators take only the part of their step that leaves the command on the clamp (conditional integration). With a `tracking_time` in the `IntegralAction` they unwind by back-calculation instead. With several inputs, `IntegralAction::paired_inputs` pairs each integrator with one input, so a clamp holds its own integrator alone and a free channel settles with no error. The filter and the delay states move on the clamped command. With a disturbance model, `d̂` stays in `limits().disturbance` |
| `MPC` | `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `DisturbanceLimits`; runtime `set_limits()` | By construction: the limits are constraints of the QP. With a disturbance model, `d̂` stays in `limits().disturbance` |
| `ADRC` | On `design::adrc`: `ActuatorLimits`, `ActuatorRateLimits`, `DisturbanceLimits`; runtime `set_limits()` | The observer runs on the clamped command, so f̂ does not take the clamp for a load |
| `STSMCController` | On `design::stsmc`: `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | The integral state `v` holds against the clamp |
| `LeadLagController` | `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | The last section's recursion runs on the clamped output |
| `PRController` | On `design::pr`: `ActuatorLimits`, `ActuatorRateLimits`, `AntiWindup{.limits}`; runtime `set_limits()` | The resonant terms give back what the tick added (`tracking_time = 0`), in the order listed and never more in all than the clamp cut off. With an `AntiWindup{.tracking_time}` they unwind instead |
| `SMCController` | On `design::smc`: `ActuatorLimits`, `ActuatorRateLimits`; runtime `set_limits()` | Nothing to hold: it keeps only the last error |
| `ExtremumSeekingController` | On `design::esc`: `ActuatorLimits` (on `û + dither` and `û`), `OperatingPointLimits` (on `û` alone); runtime `set_limits()`. No `ActuatorRateLimits`: it would clip the dither | The operating point `û` stays inside its limits, and follows a clamp reported with `back_calculate()` |
| `SmithPredictor` | Forwards `limits()` and `set_limits()` to the primary law | The primary law's memory; the internal models run on the input reported |
| `RepetitiveController` | None (returns an additive correction) | A sample that the clamp cut off is not learned |
| `DOB` | `DisturbanceLimits`, on `d̂` alone; the command it returns is not clamped | The estimate takes the input reported |
| `Cascade` | Inner law's limits (`limits()`, `set_limits()`); outer law keeps its own | The outer law holds at the last command the inner loop could follow, while the inner command is on its actuator limit or its move limit |

A limit on a law's memory is in that memory's units. `PIDLimits::integral` bounds a PID's I term, in output units. `IntegralAction::limits` (`limits().integral` at run time) bounds `ξ ≈ ∫e·dt` on the LQ laws. `DisturbanceLimits` (`limits().disturbance`) bounds `d̂`, in `d`'s units, on an LQG, an MPC, or an MHE with a disturbance model, on a `FixedGainObserver` or a `KalmanFilter` of a filter design with one, and on a DOB or an InnovationDOB. An `ActuatorRateLimits` is a rate per second on every law that takes one, as a `SlewLimiter`'s rates are, and each runtime multiplies it by its period.

A limit on a **state** or an **output** needs a prediction:

- `design::mpc` takes an `OutputLimits` on any output and a `StateLimits` on any state, soft or hard.
- `design::mhe` takes a `StateLimits` on any of the plant's states, soft or hard, which `set_limits()` moves at run time.
- An `ActionGovernor` goes around any law.

A `DemandLimit` among an LQ design's options is not one of these:

- It bounds what the gain's outer terms ask of a state, with the gain read as a cascade. An example is the lean that a balancing robot's position and integral terms ask for.
- `DemandLimits` nests several caps on that state, the integral's share of the lean inside the whole for example.
- The integrators hold against it as against the `ActuatorLimits`, or unwind with a `tracking_time`.
- It is a heuristic on the gain: nothing certifies the loop while this clamp is active.
- [demand_lim.md](demand_lim.md) derives it, with its limits and the published work nearest to it.

**References and feedforward** are also the same across laws:

- A SISO law takes its reference as `r`. A state-feedback law or an MPC takes `y_ref`, one entry per tracked output. A regulator takes no `y_ref`.
- The state-feedback laws and the MPC also take a reference state and input, `control(y_ref, x_ref, u_ref)` and `step(y_ref, x_ref, u_ref, y)`. The law's clamp covers the whole command.
- With an `InputDelay`, `x_ref` may also be the whole delayed model's: the plant's states, then the inputs of the last `N` ticks, newest first. A `StateFeedforward` or an `OutputInverse` designed with the same delay works on that state, and the law then follows a moving trajectory exactly. With the plant's states alone, the law takes `u_ref` for each input still on its way, which is exact only at a steady state.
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

Limits go the same way: a second limits struct, applied with `set_limits()`. So does a redesign of the same shape, applied with `set_gains(res)` on the laws that take one (a PID, a PR, a lead-lag, SMC, STSMC, ESC, a repetitive controller, the LQ laws, the observers, the ESO, the model inverses). If `set_gains()` refuses the redesign because it changes the structure, fill a second `Law<kRes, T>::Dense` the same way, and have the ISR assign it to the `::Dense` law it ticks. That assignment replaces the law's memory too.

A redesign on the device can take far longer than a tick, so run it in the background task and hand over its result. [What it costs on the device](../examples/control/relay_autotune/relay_autotune_derivation.md#what-it-costs-on-the-device) estimates the flash, the stack, and the instructions of a PID's redesign on a Cortex-M4F, with and without a `Require`.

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
| `PIDController`, `PIController` | `track(u, r, y)` (or `track(u, r, y, dt)`): the integral, preloaded so that `step(r, y)` at this `r` and `y` returns `u` clamped into the actuator limits, the setpoint weight `b` included. It is then clamped into the integral limits. The derivative memory follows the measurement. With a `design::Handover{.fade_time}` among `design::pid`'s options, what an integral limit leaves fades as an LQR's mismatch does |
| `PDController`, `PController` | There is nothing to preload. The derivative memory follows the measurement, so the first step is the law's own command without a derivative kick. With a `design::Handover{.fade_time}` among `design::pid`'s options it is `u` clamped into the actuator limits, and the mismatch `e = u − u_law` decays by `exp(−Ts/fade_time)` each tick (`exp(−dt/fade_time)` on `step(r, y, dt)`) |
| `LeadLagController` | `track(u, r, y)` or `track(u, e)`: the last section's memory, preloaded so that `step()` at this error returns `u` clamped into the actuator limits. The sections before it run on the error. A last section with its pole at `z = 0` (`p = 2/Ts`) has no memory to preload, and its first step is the law's own output: with a `design::Handover{.fade_time}` among the design's options it is `u` clamped into the actuator limits, and the mismatch decays by `exp(−Ts/fade_time)` each tick. The design refuses the option on any other last section |
| `PRController` | `track(u, r, y)` or `track(u, e)`: the resonators run on the error, then the first one's output is shifted so that the tracked tick's command is `u` clamped into the actuator limits. A resonator holds no constant: a `u` at the resonance continues on the first step, and a constant `u` comes back short by `κ·u`, with `κ ≈ (ω₀·Ts)²`. With a `design::Handover{.fade_time}` among `design::pr`'s options the first step is `u` clamped into the actuator limits, and the mismatch decays by `exp(−Ts/fade_time)` each tick |
| `RepetitiveController` | `track(u, e)`: the internal model, held and kept in phase with the period. The error is not learned |

The law cannot emit a `u` outside its actuator limits. An LQ law then hands over from `u` clamped into them, while its filter and its delay states take the `u` that the plant received. `track()` adds nothing to `step()`, and a law without a `Handover` pays nothing for one. If you split the tick for low latency, call `predict()` once after the last `track()`, as `step()` does at its start.

## Tick

`step(y_ref, m)` (`step(m)` on a regulator) is `predict()`, then `update(m)`, then `control(y_ref)`. For the lowest latency from reading to command, split the tick in the ISR: `update(m)`, `control(y_ref)`, write the command, `back_calculate()`, `predict()`. If a stage after the law clamps the command, pass the input applied to `back_calculate(u_sat, u_ff)`. While another source drives the plant, `track(u, y_ref, m)` takes the place of `step(y_ref, m)` ([Bumpless transfer](#bumpless-transfer)).

A single-loop law (a PID, PR, lead-lag, sliding-mode, extremum-seeking, or repetitive law, a `SmithPredictor`, a `Cascade`, or a `SwitchedController`) refuses a tick (`step`, `track`, or `back_calculate`) with a NaN or ±Inf argument. Nothing in the law changes, `step` returns the last command inside the limits in force, and `last_status()` is `UpdateStatus::refused` until the next `step` or `track` it takes. A `back_calculate` after a refused tick records nothing. Holding the last command suits one lost sample. Only the application knows whether a failed sensor should stop the plant or switch to a backup, so count the refusals.

An LQ law and an MPC do not check their references, a measured state, or a reported input. Check those with `damp::isfinite`, which tests the bits and so holds under `-ffast-math`. A NaN or ±Inf that reaches such a law stays in its memory until you reset it: `reset()` clears the integrators and returns a filter to its start (its design's `InitialEstimate`, else 0 or the operating point), `estimator.reset(x0)` restarts a filter elsewhere, and `law = decltype(law){}` starts the whole law over.

There, check the readings, not the command. Under `-ffast-math` a clamp can turn a NaN command into one of its limits, so a test on `u` before the PWM write never fires while the law's memory holds the NaN.

A state filter's `update()` skips a reading that is not finite by itself: the estimate keeps its prediction for that tick, and `last_status()` returns `UpdateStatus::refused`. The orientation filters and `InsNavigator` predict on a reading, the gyro's or the IMU's. If it or its `dt` is not finite, the estimate stays where it was, and `last_status()` is `refused` too.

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

Run it in the build. A change of a design fails it until the committed copy is rewritten with `--write`, and that file's diff is the review. [`examples/control/cart_pole/cart_pole_report.cpp`](../examples/control/cart_pole/cart_pole_report.cpp) is the whole program, and `make reports` rewrites its [`cart_pole_report.txt`](../examples/control/cart_pole/cart_pole_report.txt).

For each law the report gives:

- the design's family and kind (`design::state_feedback, LQG`), its status, its sample time, and its sizes;
- its values as the `Law` holds them, in the scalar it deploys in: a PID's gains, an LQ law's `K` and its target's maps, a filter's model with `L` and `M`, an MPC's QP sizes, iteration budget, and unconstrained law, a filter's coefficients, and each grid point of a schedule;
- its limits and its operating point;
- given the plant, for a linear law: the closed loop's poles on that plant at the law's period, and the margins of `design::loop_margins`. Without one, a filter's or an estimator's own poles;
- a `PASS` or `FAIL` line per check: the design succeeded, the poles are inside the unit circle, the margins meet the `design::Require` given to the report, and the margins a design given a `Require` carries agree with the report's. The report recomputes each check from the plant rather than reading it from the result, and returns false when one fails.

A deployed value is written with as many digits as read back to the same `float` or `double` (`%.9g`, `%.17g`): exact, and readable in a diff, where a hex-float would be exact but not readable. A pole or a margin is written to six digits, since the host computes it at run time and may round its last bits differently. A family the report does not name yet still gets its status, its sample time, and its checksum.

### The checksum

`damp::law_crc<float>(kRes)` is the CRC-32 (zlib's) of the design's values in `float`, every number of the result, each in little-endian order, so a big-endian target gets the same value. The report prints it, and the firmware computes the same constant from the same design:

```cpp
static constexpr uint32_t law_checksum = law_crc<float>(lqg); // log it at boot
static_assert(law_checksum == 0xB981F119U);                   // or pin the reviewed value: a changed gain fails the build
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

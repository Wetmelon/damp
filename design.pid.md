# design::pid

Designs a PID controller from what you know of the plant, or from gains you already have, deployed at `Ts`.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Overview

It is the law for most single loops, a temperature, a speed, a pressure, or a level. The model is a first-order-plus-dead-time fit (`FOPDT`), a relay test's ultimate point (`Ultimate`), or a `StateSpace` or `TransferFunction`. The rule after it turns the model into gains: `SIMC` or `AMIGO` on an `FOPDT`, `LoopShape` or `AMIGO` on an `Ultimate`, and `LoopShape`, `PolePlacement`, or `Poles` on a plant. In place of the model and the rule, `Parallel{.Kp, .Ki, .Kd}` or `Standard{.Kp, .Ti, .Td}` gives the gains. The options set what the rule does not: the limits, the derivative filter, the setpoint weights, the anti-windup, the loop's delay, the filter on the reading, the plant's operating point, and the fade after a handover. The scalar type is the model's or the gains', and `Ts` converts to it. Deploy a `constexpr` design as `Law<kRes, T>`, and one made at start-up as a `PIDController`.

## Example

```cpp
constexpr double kTs = 0.5;
// A heater: 2.5 °C per % of power, a 4 s dead time, and a 30 s lag, the power clamped to 0–100 %.
// design::AMIGO{} in place of SIMC gives a robust PI with no number to choose.
constexpr auto kTemp = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = 0.0, .upper = 100.0});
static constinit Law<kTemp, float> heater; // each tick: u = heater.step(r, y);
```

## Description

- `design::pid(fopdt, Ts, rule, opts...);`: Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts.

```cpp
template<typename T, typename Rule, typename... Opts>
constexpr auto design::pid(const FOPDT<T>& model, T Ts, const Rule& rule, const Opts&... opts);
```

A rule that cannot use the model, an option given twice or of another design, and a rule among the options do not compile.

This overload tunes an `FOPDT`, $K e^{-L s} / (\tau s + 1)$, the model a step test fits. The rule is `SIMC`, from the closed-loop time constant $\tau_c$, the loop's dead time where you leave it out, or `AMIGO`, which gives a PI.

- `design::pid(ultimate, Ts, rule, opts...);`: Tunes a PID from a relay test's ultimate point by `LoopShape` or `AMIGO`, deployed at Ts.

```cpp
template<typename T, typename Rule, typename... Opts>
constexpr auto design::pid(const Ultimate<T>& model, T Ts, const Rule& rule, const Opts&... opts);
```

`LoopShape` moves the measured point $P(j\omega_u) = -1/K_u$ onto the unit circle at $-180^\circ + \text{PM}$ with a PD or a PID. The crossover is the ultimate frequency, so `.crossover` stays 0. The loop is not certified, because one point is all of the plant the design has. `AMIGO` recovers the `FOPDT` with that ultimate point and the static gain `.K` (> 0), then applies its PI rule.

```cpp
constexpr float kTs = 0.02f;
// tuner: a RelayAutotuner of design::relay_test, ticked in the loop in place of the law
const RelayAutotuneOutput<float> out = tuner.step(y);
if (out.status == RelayAutotuneStatus::Done) {
const auto res = design::pid(
    design::Ultimate{.Ku = out.Ku, .Tu = out.Tu}, kTs, design::LoopShape{.phase_margin = 45.0f});

if (!pid.set_gains(res)) { } // pid: the loop's PIDController<float>; refused, it keeps its gains
}
```

- `design::pid(response, Ts, rule, opts...);`: Tunes a PID by `LoopShape` on a frequency response measured on the plant, for a crossover inside the table, deployed at Ts.

```cpp
template<size_t N, typename T, typename Rule, typename... Opts>
constexpr auto design::pid(const damp::array<FRFPoint<T>, N>& response,
                           T Ts,
                           const Rule& rule,
                           const Opts&... opts);
```

It takes the table of a `FrequencyResponseEstimator`, so a plant needs no model. It reads the plant at the crossover, between the two valid points next to it, and fits the law to the margin there, as it does on a model. The estimator measures from the command to the reading, so the table already has the hold, the loop's delay, and a filter on the reading in it.

The loop is not certified: the points say nothing of the frequencies between and beyond them. Measure the loop again with the law in it, as `FrequencyResponseEstimator` says, and read its margins with `design::margins_from_frf`. The plant is taken as direct-acting, its output rising with its input. For one that acts in reverse, push the input to the estimator with its sign changed, and negate the gains.

```cpp
constexpr float kTs = 1e-3f;
// frf: a FrequencyResponseEstimator whose table holds the plant, from the command to the reading
if (frf.done()) {
const auto res = design::pid(frf.table(), kTs, design::LoopShape{.crossover = 60.0f, .phase_margin = 50.0f});

if (!pid.set_gains(res)) { } // pid: the loop's PIDController<float>; refused, it keeps its gains
}
```

- `design::pid(plant, [Ts,] rule, opts...);`: Tunes a PID by `LoopShape`, `PolePlacement`, or `Poles` on a continuous state-space plant, deployed at Ts.

```cpp
template<PlantModel P, typename Rule, typename... Opts>
constexpr auto design::pid(const P& plant, auto Ts, const Rule& rule, const Opts&... opts);

template<PlantModel P, typename Rule, typename... Opts>
    requires(!damp::is_arithmetic_v<Rule>)
constexpr auto design::pid(const P& plant, const Rule& rule, const Opts&... opts);
```

Every rule designs on the plant sampled at `Ts` by a zero-order hold, as `state_feedback` does, so the margin and the poles come out as asked at that `Ts`. `LoopShape` fits its frequency response, behind the delay of an `InputDelay`, and certifies the closed loop. `PolePlacement` and `Poles` take a plant of the order they place, with no finite zero and `D = 0`. For these two, a plant of another order does not compile. The plant's noise channels (`G`, `H`) are not read.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kLoop = design::pid(plant, kTs, design::LoopShape{.crossover = 200.0});        // certified closed loop
// the loop's delay
constexpr auto kPwm = design::pid(plant, kTs, design::LoopShape{.crossover = 200.0}, design::InputDelay{kTs});
constexpr auto kPair = design::pid(plant, kTs, design::PolePlacement{.omega_n = 200.0}); // 1st- or 2nd-order plant
constexpr auto kZ = design::pid(plant, kTs, design::Poles{-200.0, -200.0});            // 1st-order plant, exact at Ts
```

#### Without `Ts`

Tunes a PID by `LoopShape` or `Poles` on a discrete plant, deployed at the plant's sample period.

The plant of an outer loop is one: the closed inner loop that `design::close_loop` gives, at the outer loop's period. The design is on the runtime's own sampled law, its backward-Euler integral and backward-difference derivative. So `LoopShape`'s crossover and phase margin are the sampled loop's, the delay of the hold included, and the closed loop is certified at that period. `Poles` still takes s-plane poles, as with `Ts`, and places them on a plant of one state. `SIMC`, `AMIGO`, and `PolePlacement` take a continuous model and do not compile here.

```cpp
constexpr auto kInner = design::close_loop(
    motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});

constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
```

- `design::pid(tf, Ts, rule, opts...);`: Tunes a PID by `LoopShape`, `PolePlacement`, or `Poles` on a continuous transfer function, deployed at Ts.

```cpp
template<size_t NN, size_t ND, typename T, typename Rule, typename... Opts>
constexpr auto design::pid(const TransferFunction<NN, ND, T>& tf,
                           T Ts,
                           const Rule& rule,
                           const Opts&... opts);
```

This is the continuous state-space overload for a transfer function. `LoopShape` takes any proper transfer function with a pole, through its controllable realization. `PolePlacement` takes `{.num = {b₀}, .den = {a₁, a₀}}` or `{.num = {b₀}, .den = {a₂, a₁, a₀}}`, and `Poles` the first of these. A `TransferFunction` has no sample time, so it is read as continuous. It is refused as the state-space overload is, and also where the leading denominator coefficient is 0.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kInertia = design::pid(TransferFunction{.num = {1.0}, .den = {0.05, 0.0, 0.0}}, kTs,
                                      design::PolePlacement{.omega_n = 8.0, .omega_i = 1.0});
```

- `design::pid(parallel, Ts, opts...);`: Builds a PID from gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr auto design::pid(const Parallel<T>& gains, T Ts, const Opts&... opts);
```

The law's gains are the ones you give. The options add the derivative filter, the setpoint weights, the anti-windup, and the limits. As on every overload, a gain that is not finite, or one whose per-tick coefficient overflows at `Ts`, is refused with `DesignStatus::invalid_parameter`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSpeed = design::pid(
    design::Parallel{.Kp = 4.0, .Ki = 8.0, .Kd = 0.02}, kTs,
    design::DerivativeFilter{.Tf = 1e-3},
    design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
static constinit Law<kSpeed, float> speed;
```

- `design::pid(standard, Ts, opts...);`: Builds a PID from gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), deployed at Ts.

```cpp
template<typename T, typename... Opts>
constexpr auto design::pid(const Standard<T>& gains, T Ts, const Opts&... opts);
```

The parallel gains are $K_i = K_p / T_i$ (0 when $T_i = 0$) and $K_d = K_p T_d$. The rest is as on the `Parallel` overload.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSpeed = design::pid(design::Standard{.Kp = 4.0, .Ti = 0.5, .Td = 0.0025}, kTs);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `fopdt` | `FOPDT<T>` | First-order-plus-dead-time plant K·exp(−Ls)/(τs + 1). |
| `ultimate` | `Ultimate<T>` | Relay test's ultimate point K_u and T_u, and the static gain .K for `AMIGO`. |
| `response` | `damp::array<FRFPoint<T>, N>` | The plant's measured response, `frf.table()`: an array of `FRFPoint`, in any order. A point that is not `valid` is left out. |
| `plant` | `P` | With `Ts`: Continuous plant with one input and one output: a `StateSpace` or a linearization. About a point, a linearization's or an `OperatingPoint` option's, the law takes and returns absolute values. Without `Ts`: Discrete plant with one input and one output: a `StateSpace` with its Ts, or a `ClosedLoopModel`. |
| `tf` | `TransferFunction<NN, ND, T>` | Continuous plant transfer function num(s)/den(s). |
| `parallel` | `Parallel<T>` | Gains Kp, Kᵢ, and K_d. |
| `standard` | `Standard<T>` | Gain Kp, integral time Tᵢ, and derivative time T_d. |
| `Ts` | `T` or the plant's scalar | `pid(fopdt, Ts, rule, opts...)`, `pid(ultimate, Ts, rule, opts...)`, With `Ts`, `pid(tf, Ts, rule, opts...)`, `pid(parallel, Ts, opts...)`, `pid(standard, Ts, opts...)`: Controller sample period [s], finite and positive. `pid(response, Ts, rule, opts...)`: Controller sample period [s], finite and positive: the one the response was measured at. |
| `rule` | `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles` | `pid(fopdt, Ts, rule, opts...)`: Tuning rule, `SIMC` or `AMIGO`. `pid(ultimate, Ts, rule, opts...)`: Tuning rule, `LoopShape` or `AMIGO`. `pid(response, Ts, rule, opts...)`: `LoopShape`. Its `.crossover` may stay 0 on a table of one point, which is then the crossover. With `Ts`, `pid(tf, Ts, rule, opts...)`: Tuning rule, `LoopShape`, `PolePlacement`, or `Poles`. Without `Ts`: Tuning rule, `LoopShape` or `Poles`. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::pid

Clamps the command `step()` returns, and the integral holds against that clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::pid

Limits the command's rate, and the integral holds against that clamp too.

Read more about ActuatorRateLimits →

- `IntegralLimits`: Bounds the integral's own share of the command, per input, in the command's units.

#### On design::pid

Clamps the integral term I, in u's units. On a design about an operating point it bounds I alone, without `u_op`. A P and a PD have no such term and hold no limits.

Read more about IntegralLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::pid

Available only with `Ts`: delays are discretized together with the continuous plant.

The loop's delay θ in seconds, the design's alone: the law holds no delay states and costs nothing more. `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`. `LoopShape` fits and certifies the loop on the plant sampled with the delay. Give what comes on top of the hold, which the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt, whose command takes effect at the next period. A relay test's `Ultimate`, which was measured through the delay, `PolePlacement`, and `Poles` refuse it at compile time, and so does an `OutputDelay`, with a message that names `InputDelay`.

Read more about InputDelay →

- `MeasurementFilter`: Puts the filter that runs on the reading in the loop the design tunes and checks.

#### On design::pid

The filter on the reading, in the loop the rule tunes. `SIMC` and `AMIGO` take it as a dead time, its low-frequency delay added to the `FOPDT`'s `L`: 1/(2π·fc) for a first-order low-pass, and its gain at DC multiplies `K`. `LoopShape` fits the loop on the plant's response times the filter's and certifies it with the filter's states, and a `Require` measures it so. A relay test's `Ultimate`, measured with the filter in the loop, `PolePlacement`, `Poles`, and gains you have refuse it at compile time.

Read more about MeasurementFilter →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::pid

On a `StateSpace` plant, the point its deviation model is about; a linearization carries its own. The law reads the point's u and y, the loop's, and none of its x: `step(r, y)` takes r and y in y's units and returns u in u's, the command's limits are absolute, and the terms read `r − y_op` and `y − y_op`. At the point the command is `u_op`, so a P or a PD holds the plant there, and a PI or a PID starts from it with its integral at 0. Setpoint weights act on the deviation, `b·(r − y_op) − (y − y_op)`. An `FOPDT`, an `Ultimate`, or a `TransferFunction` from a step or relay test is a deviation model with no states: it takes the loop's point where the test ran, `OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}`, `.u` 0 where left out, `.y` required, and an `.x` refused at compile time. Gains have no plant, and refuse a point at compile time.

Read more about OperatingPoint →

### More

- `DerivativeFilter`: Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s).

#### On design::pid

The law's filter with `SIMC`, `Parallel`, and `Standard`. `LoopShape` fits the law with the filter in it, so the delivered loop meets the crossover and the phase margin. `AMIGO` (a PI), `PolePlacement` (which places its own filter pole), and `Poles` (exact for an unfiltered derivative) refuse it at compile time.

Read more about DerivativeFilter →

- `SetpointWeights`: Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward.

#### On design::pid

Both weights replace the rule's, so `PolePlacement`'s `c = 0` becomes the `c` you give, or 1 if you leave it out. On a plant, `LoopShape` raises the crossover so that the reference response keeps the bandwidth of the 1-DOF design. On an `Ultimate` the weights do not move the crossover.

Read more about SetpointWeights →

- `AntiWindup`: Sets how fast a law's integral term unwinds after a clamp.

#### On design::pid

Acts on the integral term I. Its tracking time is `PIDGains::tracking_time`, which `set_gains()` retunes.

Read more about AntiWindup →

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::pid

After a `track(u, r, y)`, the first command is `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A P or a PD has nothing else to hand over from; a PI or a PID preloads its integral first, and the fade takes what an integral limit leaves.

Read more about Handover →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

#### On design::pid

On a plant or a `TransferFunction`, the plant sampled at `Ts` with the `InputDelay`'s states. On an `FOPDT`, its dead time L and the `InputDelay` are exact, the fraction of a period as `InputDelay` samples it and the whole periods a factor of the loop, not states, as `design::loop_margins` on an `FOPDT` measures it. On an `Ultimate`, `AMIGO` checks it on the `FOPDT` through the point that the rule assumes, a model and not the plant, and `LoopShape` refuses it at compile time, as gains you have do.

Read more about Require →

## Output arguments

Design result (`PIDResult`) holding the gains, initial limits, and sample period Ts.

- `PIDResult`: Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts.

Produced by `design::pid`, and by `matlab::c2d` of continuous `PIDGains`. The runtime computes its per-tick coefficients from the continuous gains and T_s (backward-Euler integral, filtered derivative):

- $I \leftarrow I + K_i T_s\,e$, $u_I = I$ (same units as $u$), clamped into limits.integral

- $D \leftarrow a_d D + b_d\,\Delta(c r - y)$ with $a_d = T_f/(T_s+T_f)$, $b_d = K_d/(T_s+T_f)$ ($T_f=0$ ⇒ raw $K_d/T_s$ difference)

- Back-calculation: $\Delta I = \min(T_s/T_t, 1)\,(u_{\mathrm{sat}}-u_{\mathrm{unsat}})$

A design about an operating point (`Holds::point`) holds the loop's `u_op` and `y_op`, and one with a `design::Handover` (`Holds::handover`) its fade time; without either the result holds nothing for it.

| Member | Meaning |
| --- | --- |
| `gains` | The continuous gains: Kp, Kᵢ, K_d, the filter's T_f, the setpoint weights b and c, and the tracking time T_t. |
| `limits` | Initial limits on the command, its rate, and the integral term. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |
| `operating_point` | The loop's input and output at the plant's operating point, `u_op` and `y_op`, on a design about one (a linearization as the plant, or an `OperatingPoint` option). |
| `fade_time` | [s] `Handover::fade_time`, on a design that took a Handover. |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr PIDResult<U, Parts> as() const;
```

- `to_state_space();`: The law as a discrete state-space block from [r; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr StateSpace<2, 2, 1, T> to_state_space() const;
```

The runtime's tick, after its first, which takes no derivative. States: the integral term I, and $a_d D - b_d (c r - y)$, what the next tick's D adds to. An unfiltered derivative is the runtime's difference over Ts, so the block exists for any T_f, where the continuous `PIDGains::to_continuous_state_space` needs a filter. The state of a term the gains leave out (Kᵢ = 0, K_d = 0) sits at a pole of 0. The limits are not part of it. A failed design is the zero system.

The result runs as `PIDController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | `pid(fopdt, Ts, rule)` | `Ts` is not finite and positive. Also a `MeasurementFilter` designed at another period than `Ts`, or a continuous one on a discrete plant. One whose own design failed gives its status. |
| `invalid_sample_time` | `pid(plant, Ts, rule)` | The plant is discrete, or `Ts` is not finite and positive. |
| `invalid_sample_time` | `pid(plant, rule)` | The plant is continuous, and needs the overload that takes `Ts`. |
| `invalid_parameter` | `pid(fopdt, Ts, rule)` | An `FOPDT` with `K = 0`, `L < 0`, or `tau ≤ 0`, or a rule's number outside its domain. Also an option's number outside its domain: a delay that is negative, not finite, or longer than its `N * Ts`, a `Tf` or a tracking time that is negative or not finite, a setpoint weight that is not finite, or a limit that is not a box. Also a gain that is not finite, or one whose per-tick coefficient (`Ki * Ts`, `Kd / (Ts + Tf)`, `1 / T_t`) overflows. Also an operating point with an entry that is not finite, or a `Handover` whose `fade_time` is not finite and positive. |
| `invalid_parameter` | `pid(ultimate, Ts, rule)` | An `Ultimate` whose `Ku` or `Tu` is not finite and positive, a nonzero `LoopShape` `.crossover` on it, or `AMIGO` on one without `K` or with `K * Ku ≤ 1`. |
| `invalid_parameter` | `pid(response, Ts, rule)` | A `.crossover` that is not finite and positive, that is above 0.99 of the Nyquist frequency, or that has no valid point of the table on each side of it: the design does not extrapolate. |
| `invalid_parameter` | `pid(plant, Ts, rule)` | Under `PolePlacement` or `Poles`, a plant with a finite zero, with `D` not 0, or with no path from u to y. Also a rule's number outside its domain: a `LoopShape` `crossover ≤ 0` or a phase margin outside (0°, 180°), a `LoopShape` `crossover` above 0.99 of the Nyquist frequency, a `PolePlacement` `omega_n ≤ 0`, `damping_ratio ≤ 0`, or a pair that oscillates at or above it, or a `Poles` pole with Re(s) ≥ 0 or a complex one without its conjugate. An `InputDelay` that is negative, not finite, or longer than its `N * Ts`. |
| `invalid_parameter` | `pid(plant, rule)` | A `LoopShape` `crossover` above 0.99 of the Nyquist frequency π/Ts. |
| `invalid_parameter` | `pid(tf, Ts, rule)` | A transfer function whose leading denominator coefficient is 0. |
| `invalid_parameter` | `pid(standard, Ts)` | `Ti` or `Td` is negative, or a number is not finite. |
| `bad_filter` |  | A `MeasurementFilter` that is not stable, blocks DC (a high-pass), or leads at low frequency: no dead time stands for it. |
| `margins_not_met` | `pid(fopdt, Ts, rule)` | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`, a loop the law does not hold `not_stabilizable`, and a count of its encirclements that did not finish `not_converged`. |
| `margins_not_met` | `pid(ultimate, Ts, rule)` | With a `Require` on `AMIGO`, the loop on the `FOPDT` through the point misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |
| `margins_not_met` | `pid(plant, [Ts,] rule)` `pid(tf, Ts, rule)` | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |
| `not_placeable` | `pid(ultimate, Ts, rule)` | A PI under `LoopShape` at an `Ultimate`, as it cannot add the phase lead the point needs. |
| `not_placeable` | `pid(response, Ts, rule)` | The law cannot add the phase that the margin asks for at that crossover. |
| `not_placeable` | `pid(plant, [Ts,] rule)` | `LoopShape` cannot reach the crossover with gains of one sign, or `PolePlacement` needs `Kp ≤ 0` or `Kd < 0` (the plant is already faster or more damped than the poles you ask for, or a second-order plant's pair is too fast for `Ts`). |
| `not_stabilizable` | `pid(ultimate, Ts, rule)` | A P under `LoopShape` at an `Ultimate`. It is K_u itself, which puts the loop on the stability boundary. |
| `not_stabilizable` | `pid(plant, Ts, rule)` | The loop `LoopShape` fits, sampled at `Ts` with the `InputDelay`, is not stable on the modes the plant's output shows, or a mode the output does not show grows. A hidden mode that only integrates is not refused, such as the angle behind a speed reading, because the law does not move it. |
| `not_stabilizable` | `pid(plant, rule)` | The loop `LoopShape` fits is not stable on the modes the plant's output shows, or a mode the output does not show grows. A hidden mode that only integrates is not refused, such as a motor's angle behind a closed current loop whose outer law reads the speed. |
| `non_finite_model` | `pid(plant, [Ts,] rule)` | An entry of the plant is not finite. |
| `non_finite_model` | `pid(tf, Ts, rule)` | A coefficient is not finite. |
| `not_at_rest` | `pid(plant, [Ts,] rule)` | A linearization at a point where its model is not at rest. |
| `output_offset` | `pid(plant, [Ts,] rule)` | A linearization about no operating point whose output at the origin is not 0. |
| `singular` | `pid(plant, [Ts,] rule)` | Under `LoopShape`, the plant's response at `crossover` does not exist or is 0. Under `Poles`, the sampled plant's gain is 0. |

## Algorithm

`SIMC` sets

$$
K_p = \frac{\tau}{K(\tau_c + L)},\qquad T_i = \min\big(\tau,\, 4(\tau_c + L)\big) .
$$

$L$ is the loop's whole dead time: the model's, the hold's half period, an `InputDelay`'s, and a `MeasurementFilter`'s. $\tau_c$ left out is that $L$, Skogestad's own choice (§3.4), so $K_p = \tau / (2 K L)$ and $T_i = \min(\tau, 8L)$. A larger $\tau_c$ is slower and more robust. The derivative of its PD or PID, $K_d = K_p L / 2$, is a dead-time heuristic and not part of `SIMC`. `AMIGO` is the PI that Åström and Hägglund fitted to designs which maximize the integral gain under a robustness constraint, $M_s \approx 1.4$:

$$
K_p = \frac{0.15}{K} + \Big(0.35 - \frac{L\tau}{(L + \tau)^2}\Big)\frac{\tau}{K L},\qquad
   T_i = 0.35 L + \frac{13 L \tau^2}{\tau^2 + 12 L\tau + 7 L^2} .
$$

A `MeasurementFilter` $F(s)$ enters both rules as the dead time it is well below its cutoff,

$$
F(s) \approx F(0)\,e^{-\theta_f s},\qquad \theta_f = -F'(0)/F(0),
$$

Skogestad's approximation of a small lag by a delay (§2.1). It is conservative, because a delay costs a loop more than a lag of the same size. His half rule would move half of a first-order filter's lag into $\tau$. Here the whole lag is dead time, so that the rule holds for any filter, a FIR's pure delay included.

At the ultimate point, `LoopShape` is the phase-margin design of Åström and Hägglund's relay autotuner. It takes the plant as direct-acting, because a relay test measures only the size of the plant's response. `AMIGO` first recovers the `FOPDT` with the same static gain and ultimate point:

$$
\omega_u = \frac{2\pi}{T_u},\qquad \tau = \frac{\sqrt{(K K_u)^2 - 1}}{\omega_u},\qquad
   L = \frac{\pi - \arctan(\omega_u \tau)}{\omega_u} .
$$

Between two points the magnitude is interpolated as a power of the frequency and the phase by the logarithm of the frequency. The fit is that of the other forms of `LoopShape`, at the one point.

`LoopShape` chooses the law's response at the crossover, with the derivative filter inside the fit:

$$
|C P|(e^{j\omega_c T_s}) = 1,\qquad \arg (C P)(e^{j\omega_c T_s}) = -180^\circ + \text{PM} .
$$

A PID has $T_i = 4 T_d$. With setpoint weights other than 1, it raises the crossover so that the reference response keeps the −3 dB bandwidth of the 1-DOF design. The gains share one sign, and the sign of the plant's low-frequency gain is tried first. The plant is the one that `discretize(sys, Ts, InputDelay<N>{θ})` gives, with the delay's states and a `MeasurementFilter`'s, and the law is the runtime's own, its backward-Euler integral and backward-difference derivative, in the fit and in the certificate alike. Every eigenvalue of that loop that the output shows is checked to be inside the unit circle.

`PolePlacement` and `Poles` map their s-plane poles to the z-plane,

$$
z = e^{s T_s},
$$

and match the closed loop to them, on the same sampled plant and law, so the placement is exact at `Ts`. `PolePlacement`'s are the roots of $s^2 + 2\zeta\omega_n s + \omega_n^2$. On a first-order plant that is a PI. On a second-order plant it is a PD or a PID, with the derivative filter's pole at $-10\omega_n$ and the integrator's at $-\omega_i$.

`LoopShape`'s fit is the same, with the law and the plant on the unit circle,

$$
z = e^{j\omega T_s} .
$$

There the integral is $T_s / (1 - z^{-1})$ and the derivative $(1 - z^{-1}) / (T_s + T_f(1 - z^{-1}))$, and a PID keeps $T_i = 4 T_d$. Every eigenvalue of the closed loop that the output shows is checked to be inside the unit circle. A reading is taken before the tick's command, so a feedthrough `D` acts on the command of the tick before.

## Compare with MATLAB®

Compare with MATLAB®'s pidtune on an frd model.

Compare with MATLAB®'s pidtune(sys, type, wc) for `LoopShape` (`matlab::pidtune`).

Compare with MATLAB®'s c2d(pid(Kp, Ki, Kd, Tf), Ts) (`matlab::pid`, `matlab::c2d`).

Compare with MATLAB®'s c2d(pidstd(Kp, Ti, Td), Ts) (`matlab::pidstd`, `matlab::c2d`).

## References

- "Simple analytic rules for model reduction and PID controller tuning" (Skogestad, 2003), J. Process Control 13(4)
- "Revisiting the Ziegler–Nichols step response method for PID control" (Åström & Hägglund, 2004), J. Process Control 14(6)
- "Advanced PID Control" (Åström & Hägglund, 2006), §7.6 (`AMIGO` PI)
- "Automatic tuning of simple regulators with specifications on phase and amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5)
- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), PD on 1/s²

## See also

- `design::state_feedback` for a plant with several states to feed back, several inputs, or an unstable plant, which one PID per loop does not hold (State feedback)

## Examples

adrc

Position ADRC — the nameplate, the ADRC design the firmware deploys, and the PI-D design the SIL compares it with

grid_sync

Grid-tied converter — the grid and filter nameplate, the PLL and current-loop designs, and the float tick the firmware deploys

pid

Motor speed PI — an FOPDT model from a bump test for each hardware variant, and the SIMC design the firmware deploys

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque

relay_autotune

Relay autotune into a PI — the nameplate, one design call for the datasheet and for the unit, and the loop that retunes itself (single source of truth)

scheduled_speed

Spindle speed PI scheduled on the measured speed: a SIMC design at each speed of a table, the

servo_cascade

Motor position cascade: a current PI at 10 kHz, and an LQGI on the angle designed on the closed current loop at 1 kHz

signal_chain

Pressure loop from ADC counts to a valve command — scaling and wire-break detection, a low-pass, a PI, its slew limit, and the valve's dead zone

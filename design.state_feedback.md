# design::state_feedback

Designs an LQR, LQI, LQG, or LQGI, or a state-feedback law whose gain is placed or given, that regulates the plant to zero or holds its outputs at `y_ref`.

Header <damp/controllers/state_feedback.hpp>, Category State feedback

## Overview

The law is `u = u* − K·(x − x*)`, where `(x*, u*)` is zero for a regulator, and the steady state that holds `y_ref` otherwise. The options pick its kind: an LQR on the measured state, an LQI with an `IntegralAction`, an LQG or LQGI with a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), and an LQG with a filter and a disturbance model, which holds `y_ref` without offset. Every kind deploys as `StateFeedback`: `Law<kRes, T>` or `StateFeedback law{res}`. The aliases `LQR`, `LQI`, `LQG`, and `LQGI` each take only their own kind's design, as in `LQI law{res}`. The guide compares the ways to hold `y_ref` (Guide: LQR with TrackedOutputs, or LQI).

## Example

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
constexpr auto cost = design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1};

// One call per kind of law, from the continuous plant at kTs: the options pick the kind
constexpr auto kLqr = design::state_feedback(motor, kTs, cost, design::TrackedOutputs{{0}});
constexpr auto kLqi = design::state_feedback(
    motor, kTs, cost, design::IntegralAction{.Q = 1000.0},
    design::ActuatorLimits{.lower = -12.0, .upper = 12.0});

constexpr auto kLqg = design::state_feedback(
    motor, kTs, cost, design::KalmanNoise{.Q = diag(0.0, 10.0), .R = 1e-6},
    design::InputDisturbance{.walk = 1.0});

constexpr auto kPlaced = design::state_feedback(motor, kTs, design::Poles{-30.0, -40.0}, design::TrackedOutputs{{0}});

// The LQI in float: each tick, the angle held at angle_ref, the voltage inside ±12 V
static constinit Law<kLqi, float> law;
float motor_tick(float angle_ref, const ColVec<2, float>& x) {
    return law.step(angle_ref, x);
}
// The LQG reads the angle alone: law.step(angle_ref, angle)
```

## Description

- `design::state_feedback(sys, [Ts,] spec, opts...);`: Designs a sampled-data state-feedback law at Ts from a continuous plant, a continuous cost, and noise densities.

```cpp
template<PlantModel P, typename Spec, typename... Opts>
constexpr auto design::state_feedback(const P& sys,
                                      auto Ts,
                                      const Spec& spec = Spec{},
                                      const Opts&... opts);

template<PlantModel P, typename Spec, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
constexpr auto design::state_feedback(const P& sys, const Spec& spec = Spec{}, const Opts&... opts);
```

The plant is discretized with a zero-order hold, and the cost and the process noise with Van Loan's method, so the LQ gain is the exact sampled-data LQ gain at `Ts`. Here an `LQRCost` weights the integral $\int (x^\top Q x + u^\top R u + 2 x^\top N u)\, dt$. The same cost on a discrete plant is a cost per sample, about the continuous one times `Ts`. The specs and the options are those of `state_feedback(sys, spec, opts…)` and mean the same.

Poles are placed on the law's discrete model, with its integrators and the delay states of an `InputDelay`. The delay states only hold the commands still on their way. They take their poles at 0 (deadbeat), in addition to the ones you list, as Jordan chains where there are more delay states than inputs.

```cpp
// motor, cost, and kTs as in the first example
// An LQI on the motor whose voltage arrives 2.5 ms late, held as 3 delay states
constexpr auto kLate = design::state_feedback(
    motor, kTs, cost, design::IntegralAction{.Q = 1000.0}, design::InputDelay<3>{0.0025});

// The same law from its gain, as from another tool: K's columns are the states, the delay states, then the integrator
constexpr auto kSame = design::state_feedback(
    motor, kTs, design::Gain{.K = kLate.K}, design::IntegralAction{.Q = 1000.0}, design::InputDelay<3>{0.0025});

// Poles in the s-plane [rad/s]: one per plant state, then one per integrator
constexpr auto kPlacedI = design::state_feedback(
    motor, kTs, design::Poles{-30.0, -40.0, -20.0}, design::IntegralAction{.Q = 1000.0});

// As an ADRC does: a placed filter on the angle alone, which estimates the load and takes it off
constexpr auto kAdrcLike = design::state_feedback(
    motor, kTs, design::Poles{-30.0, -40.0}, design::ObserverPoles{-200.0, -200.0, -200.0},
    design::InputDisturbance{});
```

#### Without `Ts`

Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given.

This form takes the plant as it is. On a discrete plant an `LQRCost` is a cost per sample, $\sum_k x_k^\top Q x_k + u_k^\top R u_k + 2 x_k^\top N u_k$, and the gain solves the DARE at the plant's sample period. On a continuous plant this form gives the continuous gain alone, for analysis (the CARE gain, for a cost). `StateFeedback` refuses a continuous design, and an option that needs a sampled model is refused with `DesignStatus::invalid_sample_time`. To design a law for a continuous plant, call `state_feedback(plant, Ts, spec, opts…)`.

The spec is the argument after the plant, recognized by its type:

- `LQRCost`: the LQ gain of that cost. The cost is the same with or without integral action, which brings its own.

- `BrysonWeights`: the LQ gain of the cost its tolerances stand for, the same design as that `LQRCost`'s.

- `Poles`: the gain that places `eig(A − B·K)` at the listed poles. List one per plant state, then one per integrator of an `IntegralAction`. A wrong count does not compile. A disturbance model's states take none, since the target cancels them.

- `JordanPoles`: the same poles as Jordan blocks, with the structure given and the freedom of several inputs spent on a chosen objective.

- `Gain`: the gain you give, from MATLAB®, a tuning tool, or another design. An `IntegralAction`'s anti-windup map is formed from it.

Bare braces do not compile in the spec's place, and neither does any other type. A placed or given gain takes the same options as an LQ gain, with the same meaning. The result has the same type, with `S` zero, and runs on the same runtime.

The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating point. About a point, from the linearization or from an `OperatingPoint` option, the gain, the filter, and the target are designed on the deviation model, and the law runs in absolute units. `update()` takes the absolute state or reading, and `y_ref` is in the units of `y`. The command, its limits, the estimate, and the target are absolute too, and so is a planned trajectory given without `y_ref`. Beside `y_ref`, `x_ref` and `u_ref` are a difference from the target. A linearization that failed is refused with its own status.

```cpp
// The motor of the first example, sampled at kTs: this form takes it as it is, its poles in the z-plane
constexpr auto sampled = discretize(motor, kTs).value();
constexpr auto kPlacedZ = design::state_feedback(sampled, design::Poles{0.97, 0.96});
constexpr auto kGiven = design::state_feedback(
    sampled, design::Gain{.K = Matrix{{12.5, 0.4}}}, design::TrackedOutputs{{0}});

// On the continuous plant: the CARE gain alone, for analysis
constexpr auto kAnalysis = design::state_feedback(motor, cost);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `P` | Without `Ts`: Discrete plant, or a continuous one for the gain alone: a `StateSpace`, or a linearization, which carries its operating point. With `Ts`: Continuous plant: a `StateSpace`, or a linearization, which carries its operating point. |
| `Ts` | the plant's scalar | Sample period of the law [s], finite and positive. |
| `spec` | `LQRCost`, `Poles`, `JordanPoles`, `Gain`, or `BrysonWeights` | Without `Ts`: Gain spec, in the plant's time domain: an `LQRCost` or `BrysonWeights` (per sample on a discrete plant), `Poles` or `JordanPoles` (in the z-plane on a discrete plant), or a `Gain`. With `Ts`: Gain spec: an `LQRCost` or `BrysonWeights` (the weights of the continuous integral), `Poles` or `JordanPoles` in the s-plane [rad/s], or a `Gain`, the sampled law's gain at Ts. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `IntegralAction`: Adds an integrator on each tracked output's error, with its own cost.

#### On design::state_feedback

Adds an integrator on each output it lists, `ξ += Ts·(y_ref − Ci·y)` with `y = C·x + D·u`. The law is then an LQI, or an LQGI with a filter. Its list is some of the tracked outputs, or every one when left out. Without a `TrackedOutputs` or a disturbance model, its list is itself the tracked outputs, with `y_ref` in that order (every output when left out). A tracked output that it leaves out gets no integrator, and settles at `y_ref` at any weight of `SetpointWeights` when there is no load. It carries the integrators' cost `.Q` (a matrix with a row and a column per integrator, or a scalar for one), so the `LQRCost` is the same with or without it. With `Poles` or a `Gain`, `.Q` is not read: it only sizes the integrators. The guide says when to use it in place of a `TrackedOutputs` alone (Guide: LQR with TrackedOutputs, or LQI).

Read more about IntegralAction →

- `TrackedOutputs`: Makes a controller follow a reference `y_ref` without integral action, or picks which outputs follow it.

#### On design::state_feedback

Holds the listed outputs at `y_ref` through the model's steady-state target (`x* = Nₓ·y_ref`, `u* = Nᵤ·y_ref`), ticked as `step(y_ref, x)`. More tracked outputs than inputs do not compile, since no steady state holds them all. An `IntegralAction` or a disturbance model beside it acts on every tracked output, or on the ones in its own `.outputs`. An output that neither acts on is tracked in feedforward alone, so a load leaves an offset on it.

Read more about TrackedOutputs →

### Estimator (pick one)

`ObserverPoles` and `ObserverJordanPoles`: in place of a `KalmanNoise`, the same filter on the same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state. The delay states take theirs at 0. It goes with any spec of the law's gain.

- `KalmanNoise`: Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts.

#### On design::state_feedback

Runs the law on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it. The law is an LQG, or an LQGI with an `IntegralAction`. The noise is sized to the plant: `Q` has a row and a column per state, or per column of `G` when the plant names one, and `R` per reading, or per column of `H`. Another size does not compile.

Read more about KalmanNoise →

- `ObserverPoles`: Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain.
Read more about ObserverPoles →

- `ObserverJordanPoles`: Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.
Read more about ObserverJordanPoles →

- `ObserverGain`: Gives a filter's innovation gain M directly, in place of a noise or poles.

#### On design::state_feedback

In place of a `KalmanNoise`, the same filter on the same model with its innovation gain `M` given. `M` has one row per state of the filter's model (the plant's, the delay states, the disturbance's) and one column per reading.

Read more about ObserverGain →

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::state_feedback

x̂₀ of the law's filter, which the law's `reset()` returns to, as `estimator.reset(x0)` takes it. Only a law with a filter spec takes it.

Read more about InitialEstimate →

### Disturbance model (pick one)

`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, and `CustomDisturbance`: with a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). More disturbance states than readings do not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.
Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).
Read more about CustomDisturbance →

### Limits

- `IntegralLimits`: Bounds the integral's own share of the command, per input, in the command's units.

#### On design::state_feedback

Limits the integrators' share of the command, `−K_ξ·ξ`, one range per input, beside an `IntegralAction`. The gain is the same without it. With fewer integrators than inputs a share can stay past its range.

Read more about IntegralLimits →

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::state_feedback

Clamps the command `control()` returns, per input. The integrators hold against that clamp, and the filter and the delay states run on the clamped command. The gain is the same without it (Guide: Limits and anti-windup).

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::state_feedback

Clamps the command's move from `u_prev`, the law's share of the input applied last tick. That is `u_sat − u_ff` from `back_calculate()`, else the last command.

Read more about ActuatorRateLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.
Read more about DisturbanceLimits →

- `StateLimits`: Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.

#### On design::state_feedback

Clamps the reference of one state, `x*` and what the gain's outer terms ask for on top of it. `.outer` lists those terms by index, the plant states and then the integrators, and is needed. The state can overshoot its reference and pass the limits. The gain is the same without it.

Read more about StateLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::state_feedback

Available only with `Ts`: delays are discretized together with the continuous plant.

The cost is discretized exactly on the delayed model. A law on the measured state holds the commands still on their way. A filter carries them in its model (Guide: Delays).

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::state_feedback

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is that of `design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})`. The gain is the plant's (the input-delayed plant's with an `InputDelay` too) and reads none of the late readings' delay states. The target holds those states at the steady output. The integrators of an LQGI integrate the late reading, so they agree with the gain's model at a steady state and not in a transient.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::state_feedback

Moves the steady-state target with the `d` read each tick, and leaves the gain as it is. For a constant `d`, this is the LQ-optimal law in the deviation from the steady state under `d`. An LQI or LQGI takes the steady state under `d` that holds its integrated outputs, so `d` is fed forward and the integrators take up what the model leaves.

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::state_feedback

The law runs about the point in absolute units, as about a linearization's, and the result carries it (`StateFeedbackResult::operating_point`).

Read more about OperatingPoint →

### More

- `AntiWindup`: Sets how fast a law's integral term unwinds after a clamp.

#### On design::state_feedback

Sets the tracking time the integrators unwind over after a clamp, beside an `IntegralAction`. Without it they hold against the clamp by conditional integration.

Read more about AntiWindup →

- `SetpointWeights`: Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward.

#### On design::state_feedback

`.b` is the share of `y_ref`'s steady-state feedforward in the command, beside an `IntegralAction`. The integrators supply the rest. A `.c` other than 1 is refused, since the law has no derivative of `y_ref`.

Read more about SetpointWeights →

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::state_feedback

Fades the difference between the input given to `track()` and the law's own command, after the integrators of an LQI or LQGI have taken what they can. An LQR, or an LQG without a disturbance model, has nothing to preload, and starts from the input applied this way alone (Guide: Bumpless transfer).

Read more about Handover →

- `InnovationGate`: Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold.

#### On design::state_feedback

The largest normalized innovation squared of a reading that the law's filter takes, with a `KalmanNoise`. A reading past it is rejected: the law commands from the prediction, its integrators hold for that tick, and `last_status()` says so.

Read more about InnovationGate →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.
Read more about Require →

## Output arguments

A `StateFeedbackResult` with the gain, the closed-loop poles, the status, and the filter, integrators, and target its options add.

- `StateFeedbackResult`: Holds a state-feedback design: the gain, and the parts the law's options add.

Its shape (`LQShape`) and scalar are the runtime's: `StateFeedback` deduces them from it, and so does the name of its kind, LQR, LQI, LQG, LQGI, or ADRC for `design::adrc`'s (its shape's family, `LQFamily::adrc`), which refuses another kind's. The gain is on the law's state [x; xi]: the plant, then the integrators (NI > 0).

With an operating point (a linearization as the plant, or an `OperatingPoint` option) the gain, the filter, and the target are the deviation model's, and the law works in absolute units: x, y, and `y_ref` in, u out, x − `x_op`, y − `y_op`, and `u_op` + δu formed inside (`StateFeedback`).

With a `MeasuredDisturbance` (NM > 0) the target is the steady state under it: target_d is [x_t; u_t] per unit [d̂; d], the filter's disturbance then the measured one. A regulator's (NZ = 0) holds every output at 0 under d and has no `target_y_ref`. The filter takes d as a known input after u: its model's B is [B, B_d].

A design on a plant whose input arrives late (an `InputDelay`) is on the law's model [x; v(k−1); …; v(k−NID)]: K, S, e, the integrated outputs, the filter's model, and the target cover the delay states. A measured-state runtime holds them, a filter carries them.

| Member | Meaning |
| --- | --- |
| `K` | Feedback gain u = −K·[x; v; ξ] (plant, delay states, integrators): optimal for `LQRCost`, placed for Poles, or a Gain's own. |
| `S` | Riccati solution, positive semidefinite (zero for Poles or a Gain). |
| `e` | Closed-loop poles of the controller model (z-plane when Ts > 0, s-plane when Ts = 0). |
| `success` | True when status is `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the first failure encountered (gain, limits, observer, or target). |
| `Ts` | Sample period [s]: 0 for continuous-time analysis (e in s-plane), > 0 for discrete-time. |
| `estimator` | Observer design result (`ObserverResult`) when `KalmanNoise`, `ObserverPoles`, or `ObserverGain` is provided, else empty `NoEstimator`. |
| `integral` | Integral-action matrices (Ci, Ci·C, Ci·D, step, anti-windup maps), with an `IntegralAction`. |
| `target` | Steady-state target maps from `y_ref` and d to [x_t; u_t], with tracked outputs or a `MeasuredDisturbance` (absolute around an operating point). |
| `tracking_time` | Back-calculation tracking time of the integrators [s], from `AntiWindup::tracking_time` (with an `IntegralAction`; default 0). |
| `fade_time` | Handover fade time constant [s] from `Handover::fade_time` (when Handover is provided). |
| `operating_point` | Operating point (x, u, y) of a design about one (y defaults to C·x + D·u if omitted); the runtime operates in absolute units around it. |
| `reference_map` | Map from y to `y_ref`'s outputs (the target's, or the integrated ones on a measured state): `y_ref` at the point, on a law with `y_ref`. |
| `tracked_map` | Map from what the law reads to the outputs `y_ref` holds: from y through a filter, or from [x; u] on a measured state (E·C and E·D); on a law with `y_ref`. |
| `integrated_entries` | Index into `y_ref` read by each integrator in order (present when `IntegralAction` covers a strict subset of tracked outputs). |
| `adrc_spec` | `design::adrc`'s ωc, ωo, and b₀ as designed, b₀ the plant's where it was left at 0 (an ADRC's result alone). |
| `limits` | Initial runtime limits (actuator, `actuator_rate`, integral, demand, disturbance; default unbounded, the one on a state off). |

#### Functions

- `as<U>();`: Returns the same design in the scalar `U`: `res.as<float>()` for the embedded runtime.

```cpp
template<typename U>
constexpr StateFeedbackResult<Shape, U, Observer::as_t<U>> as() const;
```

- `state_gain();`: Returns K's columns on the plant's states x (NU × NX): u = −`state_gain()`·x − ….

```cpp
constexpr Matrix<NU, NX, T> state_gain() const;
```

- `delay_gain();`: Returns K's columns on the delay states v(k−1) … v(k−NID) of a plant whose input arrives late (an `InputDelay`): the commands sent that have not reached it yet (NU × NID·NU; NID > 0).

```cpp
constexpr Matrix<NU, NID * NU, T> delay_gain() const;
```

- `integral_gain();`: Returns K's columns on the integrators ξ (NU × NI; NI > 0).

```cpp
constexpr Matrix<NU, NI, T> integral_gain() const;
```

- `reference_gain();`: Returns the gain on `y_ref` the target gives, F = T_ur + K·T_xr (no column where the target holds no `y_ref`).

```cpp
constexpr Matrix<NU, NZ, T> reference_gain() const;
```

- `is_stable();`: Returns whether the closed loop is stable: every pole strictly inside the unit circle (Ts > 0), or strictly in the left half plane (Ts = 0). False for a failed design.

```cpp
constexpr bool is_stable() const;
```

- `to_state_space();`: The law as a discrete state-space block from [`y_ref`; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr auto to_state_space() const;
```

The realization of the runtime's tick, by the law's features, `y_ref` the references it takes (kReferences of them, none for a regulator) and y what it reads:

| Law | State | Inputs | Output |
| --- | --- | --- | --- |
| measured state | none | [`y_ref`; x] | u = F `y_ref` − Kx |
| measured state, integrators | ξ | [`y_ref`; x] | u |
| filter | x̂(k\|k) − M·y | [`y_ref`; y] | u |
| filter, disturbance model | [x̂(k\|k); d̂(k\|k)] − M·y | [`y_ref`; y] | u |
| filter, integrators | [x̂(k\|k−1); ξ; `u_prev`] | [`y_ref`; y] | u |
| filter, integrators, disturbance model | [x̂(k\|k−1); d̂(k\|k−1); ξ; `u_prev`] | [`y_ref`; y] | u |

With input delay states, x is the law's model [x; v(k−1); …], the state of the delayed plant the loop closes on. With late readings (an `OutputDelay`) x̂ is the filter's model, their delay states after the law's: the filter carries them and the gain reads none of them, as the runtime's.

With integrators, $u = -K_x x - K_i \xi$ reads the current ξ, then $\xi \leftarrow \xi + h(y_{\mathrm{ref}} - C_i (C x + D u))$ (h = integral.step), the measurement less the feedthrough of the input it was taken under standing in for C x with a filter, and `y_ref` its integrated entries. With a filter it is the current estimator: predict with the last command, the measurement update with the innovation gain M (`ObserverResult::M`), then the law.

A steady-state target folds into the gains. For the outputs it holds at `y_ref` (a `TrackedOutputs`'s, or a disturbance model's) and the estimate d̂ it is $x_t = T_{xr} y_{\mathrm{ref}} + T_{xd} \hat d$ and $u_t = T_{ur} y_{\mathrm{ref}} + T_{ud} \hat d$ (`SteadyStateTargetResult::target_y_ref`, target_d), so the law $u = u_t - K (\hat x - x_t)$ has the reference gain $F = T_{ur} + K T_{xr}$ and, on [x̂; d̂], the gain $[K,\; -(T_{ud} + K T_{xd})] $. The block closes on any plant its y is read from, one with another delay among them. It is the law within its limits: the limits on the command, its move, the integrators, and a state's reference, are not part of it. A measured disturbance (NM > 0) is a feedforward outside it: the block is the law at d = 0, its filter on the plant's inputs alone. About an operating point it is the law in deviations from it: u − `u_op` from `y_ref` and y less their values there.

The result runs as `StateFeedback`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `bad_weights` | Without `Ts` | `R` has an entry that is not finite or is not positive semidefinite, `Q` or the joint cost `[Q, N; Nᵀ, R]` is not positive semidefinite, or the cost does not see a mode on the stability boundary. A singular `R`, `R = 0` for cheap control included, is taken on a discrete plant where `R + BᵀSB` is positive definite; the gain alone of a continuous plant divides by `R` and needs it positive definite. Also an input with no weight in `R` that moves no state, and a cross term `N` on a delayed input (it pairs `x(t)` with a delay state that carries no input cost). `N` on an input with no delay is exact. |
| `bad_weights` | With `Ts` | The weights, sampled with the plant, as on a discrete plant. A singular `R`, `R = 0` included, is taken: the sampled cost weighs the input through `Q` over the period. |
| `non_finite_model` | Without `Ts` | An entry of `A`, `B`, `C`, `D`, `G`, or `H` is not finite on a discrete plant, or of a disturbance model's or a `MeasuredDisturbance`'s `B_d` or `C_d`. |
| `non_finite_model` | With `Ts` | An entry of `A`, `B`, `C`, `D`, `G`, or `H` is not finite. |
| `bad_index_lists` |  | An option lists an output out of range or twice, an `IntegralAction` or a disturbance model lists one that the `TrackedOutputs` does not, both list the same one, or an `IntegralAction` lists every tracked output in another order than that of `y_ref`, or pairs an integrator with an input out of range, listed twice, or that it does not move. |
| `not_stabilizable` |  | `(A, B)` is not stabilizable, the loop `A − B·K` of a `Gain`, integrators included, is not Schur stable (Hurwitz for the continuous gain), or the error dynamics `(I − M·C)·A` of an `ObserverGain` are not Schur stable. |
| `not_converged` | Without `Ts` | The Riccati solve or a target's least-squares solve does not converge, or rounding keeps the gain from settling, as it can in `float` where an input barely reaches a slow mode. |
| `not_converged` | With `Ts` | The model overflows within one sample period. |
| `singular` |  | `R + BᵀSB` is not positive definite (the discrete LQ gain), the target's steady state is not unique (as many tracked outputs as inputs), or none holds every `y_ref` (fewer tracked outputs than inputs). Also a rank-deficient `B` under `Poles`, and a rank-deficient `C` under `ObserverPoles`. |
| `not_detectable` |  | The readings do not detect the disturbance model's augmented states, with a `KalmanNoise`. |
| `not_placeable` |  | `Poles` on a mode the input does not reach, or a complex pole without its conjugate. `JordanPoles` that ask for more blocks at a pole than inputs, or a structure the plant does not admit. `ObserverPoles` whose placement fails, as it does when the readings do not detect a disturbance model's states. Also `Poles`, `JordanPoles`, or `ObserverPoles` that the gain misses by more than 5 % for rounding, as it can where the plant's modes are many decades apart or an input barely reaches one: leave the fast modes out of the model, or design in double. |
| `invalid_parameter` |  | An entry of `Poles`, `ObserverPoles`, a `Gain`, or an `ObserverGain` that is not finite. `JordanPoles` or `ObserverJordanPoles` whose blocks do not add up to the poles placed, whose `.objective_weight` is outside `[0, 1]`, or whose weight is below 1 with the objective `Separated`, which has no search to weight. A limit that is not a box. An `AntiWindup::tracking_time` that is negative or not finite. A `SetpointWeights` with a `.b` that is not finite or a `.c` other than 1. A `Handover::fade_time` that is not finite and positive. An operating point or an `InitialEstimate` with an entry that is not finite. An `InnovationGate::max_nis` that is not finite and positive. |
| `invalid_sample_time` | Without `Ts` | An option that needs a sampled model, on a continuous plant without `Ts`. |
| `invalid_sample_time` | With `Ts` | `sys` is already discrete, or `Ts` is not finite and positive. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The law would hold `x_op` with `u_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation. |
| `margins_not_met` |  | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The LQ gain solves the algebraic Riccati equation on the law's model: the plant, then the delay states of an `InputDelay`, then the integrators. With several states of very different cost the solution is right only relative to its largest entry, so on a sampled plant it is then refined as the cost of its own gain, which keeps the digits of the others, in `float` too. Poles are placed through their eigenvectors. With several inputs the eigenvectors are turned apart, which lowers the condition number of the eigenvector matrix, and so how far the poles move when the plant differs from the model. A pole repeated more times than there are inputs takes Jordan chains. Clustered poles on one input take Ackermann's formula. A `Gain` is checked as `design::observer` checks an `ObserverGain`: its entries, then the eigenvalues of the loop it closes on the law's model.

With a disturbance model, the filter's model is

$$
x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad y_k = C x_k + C_d d_k + D u_k ,
$$

and the steady-state target solves

$$
\begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
   =
   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
$$

so the law is $u = u_t - K(\hat x - x_t)$, with the same gain as without the disturbance model.

## Compare with MATLAB®

Compare with MATLAB®'s `lqr(sys, Q, R, N)`, `lqi`, `lqg(sys, QXU, QWV)`, and `lqgtrack` (the `matlab::` aliases), `place(A, B, p)` and `acker`, and `reg(sys, K, L)` or `lqgreg(kest, K)` for a `K` of any origin. The offset-free LQG has no MATLAB® equivalent.

Compare with MATLAB®'s `lqrd(sys, Q, R, Ts)` (`matlab::lqrd`), `place(A, B, exp(p·Ts))` on `c2d(sys, Ts)`, and `lqgreg(kest, K)` on `c2d(sys, Ts)`.

## References

- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Offset-free reference tracking with model predictive control" (Maeder, Borrelli & Morari, 2009), Automatica 45(9)

## Examples

adaptive_cart

Cart that picks up a payload — an LQGI that designs itself again on the mass and the friction that an estimator finds beside it

cart_pole

Cart-pole LQG — the nonlinear model, its linearization and design at compile time, and the law the firmware deploys

heater_lqg

Heater with dead time — an LQG with a disturbance model, the dead time held as one delay state, in few lines

lqi

Position LQI with a force limit — the plant, the cost, and the design that the firmware and the SIL share

pendulum

Pendulum LQR — the model, the design at any angle the pendulum can be held at, and the law the firmware deploys

proportional_valve

Hydraulic cylinder on a proportional valve — an LQGI that asks for a flow, then the inverse of the valve's dead zone and curve, within the coil's current limit

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque

servo_cascade

Motor position cascade: a current PI at 10 kHz, and an LQGI on the angle designed on the closed current loop at 1 kHz

trajectory_feedforward

Linear axis following a planned move: the model's inverse feeds the move's force forward into an LQR's x_ref and u_ref

workflow_end_to_end

Linearize → LQGI → deploy, end to end — the nonlinear model, its LQGI design at compile time, and the law the firmware deploys

corexy

CoreXY printer on springy belts: the least-time lap around a vase's wall, and an LQG for each axis, as the firmware deploys them

flight_simulator

Flight simulator on a Stewart platform: what the pilot should feel, the legs that give it, and one LQG for the six of them, as the firmware deploys them

gantry_crane

Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target

six_axis_arm

Six-axis arm that welds the seam between two pipes: its moves, and one LQG for its six joints, as the firmware deploys them

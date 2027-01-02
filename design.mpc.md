# design::mpc

Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant.

Header <damp/controllers/mpc.hpp>, Category Model predictive control

## Overview

The plan covers a prediction horizon of `NP` steps and a control horizon of `NC` moves: the template arguments of `design::mpc<NP, NC>`. The limits on `u` and `Δu` are hard, and the limits on outputs and states are soft by default. The options pick the kind of law: an MPC on the measured state, an MPC through a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), or an MPC with a filter and a disturbance model, which holds `y_ref` without offset. Every kind deploys as `MPC`: `Law<kRes, T>` or `MPC law{res}`.

## Example

```cpp
// A double integrator sampled at kTs: x = [position, speed], y = the position
constexpr double     kTs = 0.1; // [s]
constexpr StateSpace sys{
    .A = Matrix{{1.0, kTs}, {0.0, 1.0}},
    .B = Matrix{{0.005}, {0.1}},
    .C = Matrix{{1.0, 0.0}},
    .Ts = kTs,
};
constexpr design::ActuatorLimits     limits{.lower = -0.5, .upper = 0.5};
constexpr design::ActuatorRateLimits moves{.lower = -2.0, .upper = 2.0}; // per second

// On the measured state: the position held at y_ref, |u| ≤ 0.5 and |u̇| ≤ 2 /s, both hard
constexpr auto kRes = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{});
static constinit MPC controller{kRes.as<float>()}; // a failed design does not compile
// each tick, x the measured state: u = controller.step(y_ref, x);

// From the position read alone, offset-free under a load at the input: a filter and a disturbance model
constexpr auto kOffsetFree = design::mpc<15, 5>(sys, design::MPCCost{}, limits, design::TrackedOutputs{},
                                                design::KalmanNoise{.Q = diag(1e-4, 1e-4), .R = 1e-4},
                                                design::InputDisturbance{.walk = 1e-2});
static constinit MPC offset_free{kOffsetFree.as<float>()};
// each tick, y the position read: u = offset_free.step(y_ref, y);
```

## Description

- `design::mpc<NP, NC>(sys, [Ts,] cost, opts...);`: Designs a constrained linear MPC from a continuous plant and a continuous cost, its QP on the ZOH model at Ts and its weights per second.

```cpp
template<size_t NP, size_t NC, PlantModel P, typename Cost, typename... Opts>
constexpr auto design::mpc(const P& plant, auto Ts, const Cost& cost = Cost{}, const Opts&... opts);

template<size_t NP, size_t NC, PlantModel P, typename Cost, typename... Opts>
    requires(!damp::is_arithmetic_v<Cost>)
constexpr auto design::mpc(const P& sys, const Cost& cost = Cost{}, const Opts&... opts);
```

The QP is that of `design::mpc(discretize(plant, Ts), …)`, with the cost in continuous time, as in the sampled-data LQ designs, `state_feedback(plant, Ts, …)`. `Qy` weights the output error integrated over each period, exactly, under the held input, and the `Qy` of a `TerminalCost` weights the last period's. `Ru` weights the input's deviation integrated over the period. `Rdu` weights the input rate `Δu / Ts`, so a move costs `Δuᵀ·Rdu·Δu / Ts`. A DARE terminal cost (the default, and that of an `InvariantSet`) is the cost-to-go of that period cost. The same weights at a shorter `Ts`, with `NP` and `NC` rescaled to the same time in seconds, give nearly the same loop.

The options are those of `mpc(sys, cost, opts…)` and mean the same. The design is refused as the discrete form is, and as below.

#### Without `Ts`

Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step.

This form takes a discrete plant, and the cost's weights are per prediction step. The plant and the cost are positional, and the options follow in any order, at most one of each kind. The cost is an `MPCCost`, which names no size, or a `BrysonWeights`, its weights from a tolerance per output and input: the design checks it against the plant, and bare braces do not compile. The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating point. An `OperatingPoint` option names one for a `StateSpace`. On either form, the options say what the law does and how it ticks:

- No filter, `TrackedOutputs`, or `MeasuredDisturbance`: a regulator on the measured state, as an LQR is. It takes no `y_ref`: `control()`, `step(x)`.

- `TrackedOutputs{}`: every output is held at `y_ref`, `step(y_ref, x)`. With a list, `TrackedOutputs{{0}}`, the listed ones are.

- `MeasuredDisturbance{Bd}`: a regulator under a known disturbance, given each tick, `step(d, x)`.

- `KalmanNoise`: a regulator through a Kalman filter on the outputs, `step(y)`. With a `TrackedOutputs{}` too, `step(y_ref, y)`.

- `KalmanNoise` and a disturbance model: the filter estimates `[x; d]`, and the law holds `y_ref` without offset under a constant load.

- `KalmanNoise`, a disturbance model, and a `MeasuredDisturbance{Bd}`: the same, with the measured `d` given each tick and `d̂` estimating the rest.

- `ObserverPoles{…}`, `ObserverJordanPoles{…}`, or `ObserverGain{.M}` in place of the `KalmanNoise`: the same, with the filter's gain placed or given.

The QP predicts and weights every output of the plant, the rows of `C`, and bounds the ones an `OutputLimits` lists. `Qy` is `NY × NY`, and an `OutputLimits` index is a row of `C`. The outputs it weights or bounds must have `D = 0`: feedthrough is not supported. To weight a state, make it a row of `C`. On the measured state, `update(x)` takes the plant's state, and `C` only names the outputs, `y = C·x`. With a filter, `C` and `D` are the measured outputs, from which the filter estimates the state.

The runtime poses the QP about the steady state `(x_t, u_t)` of the reference, the result's steady-state target (`res.target`), as the LQ laws do. When the target holds every output, the QP's reference at each step is `y_ref` itself. Otherwise it is that steady state's output, so an output that `y_ref` does not cover settles where the target puts it, such as the lean at which gravity balances a load. `Ru` weights the input's deviation from the target's input, so it leaves no offset, and `set_input_target()` replaces that input. The target is an equilibrium, so this QP is the same as one in absolute coordinates. Only the terminal cost and set are on the deviation from the target.

With neither a `TrackedOutputs` nor a disturbance model, the law is a regulator and takes no `y_ref`: `control()`, `step(x)`, `control(d)`, `step(d, x)`. Its QP is posed about `x = 0`, `u = 0`, or under a `MeasuredDisturbance` about the steady state that holds every output at 0.

About an operating point, from a linearization or from an `OperatingPoint` option, the model is the deviation from the point. The runtime forms the deviations itself, and everything the law takes or reports is absolute: the state or the readings, `y_ref` and a `Preview`, the command, the limits (the options, their getters, and `set_limits()`), the target, the input target, and `back_calculate()`. A planned trajectory `(x_ref, u_ref)` is a difference from the target beside `y_ref`, and absolute on a regulator. A regulator holds the point itself, and a disturbance model estimates what the model about the point leaves out. A linearization that failed is refused with its own status.

After the `NC` moves the input is held, and a `HoldSteps` spreads the moves over the horizon. With a `TerminalCost`, each input's first move has to reach a predicted output within `NP` steps, or the law would never use that input. A shorter horizon is refused (`invalid_parameter`), such as `NP = 1` on a model with a one-sample delay. An input with an `Ru` weight is exempt, since `Ru` steers it to its input target, as long as some input reaches an output. The units of `x`, `u`, and `y` and the model's basis do not change the test. The DARE terminal cost weights the state at `NP`, delay states included, so it sees past the horizon and needs no such test. `suggest_mpc_horizon(sys)` counts the dead time into the horizon it suggests.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NP` | template argument, `size_t` | Prediction horizon in steps (NP ≥ 1; 0 does not compile). |
| `NC` | template argument, `size_t` | Control horizon in moves (1 ≤ NC ≤ NP, else it does not compile; equal to NP with an `InvariantSet`). |
| `sys` | `P` | Without `Ts`: Discrete plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds. With `Ts`: Continuous plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds. |
| `Ts` | the plant's scalar | Sample period of the law [s], finite and positive. |
| `cost` | `MPCCost` or `BrysonWeights` | Without `Ts`: Cost weights, per prediction step: an `MPCCost` or a `BrysonWeights`. With `Ts`: Continuous-time cost, its weights per second: an `MPCCost` or a `BrysonWeights`, whose `.du_max` is a rate. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `TrackedOutputs`: Makes a controller follow a reference `y_ref` without integral action, or picks which outputs follow it.

#### On design::mpc

The outputs `y_ref` holds through the target, in the listed order. `TrackedOutputs{}` is every output, and `TrackedOutputs{{0}}` on a plant with four outputs takes a scalar `y_ref`. Without it or a disturbance model the law is a regulator and takes no `y_ref`. The QP still weights every output, and pulls the ones not listed toward `C·x*`. A list of every output has to be in the plant's order (`bad_index_lists` otherwise), since the runtime then reads `y_ref` as the QP's reference on each. With as many outputs as inputs the steady state must be unique. With fewer it is the minimum-norm one that holds every `y_ref`. The design is refused with `singular` when there is none. More outputs than inputs do not compile, since no steady state holds them all. A disturbance model beside it takes the offset off every tracked output, or off the ones in its own `.outputs`, and the others are then in feedforward alone.

Read more about TrackedOutputs →

### Estimator (pick one)

`ObserverPoles` and `ObserverJordanPoles`: in place of a `KalmanNoise`, the same filter on the same model with its gain placed. List one error pole per plant state and per disturbance state. The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for its size.

- `KalmanNoise`: Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts.

#### On design::mpc

The law runs on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it with the same options, and takes the outputs, `update(y)`. With a disturbance model the filter estimates `d` too.

Read more about KalmanNoise →

- `ObserverPoles`: Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain.
Read more about ObserverPoles →

- `ObserverJordanPoles`: Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.
Read more about ObserverJordanPoles →

- `ObserverGain`: Gives a filter's innovation gain M directly, in place of a noise or poles.

#### On design::mpc

In place of a `KalmanNoise`, the same filter on the same model with its gain `M` given, one row per state of the filter's model and one column per reading. The design checks it as `design::observer` does: finite, with Schur stable error dynamics. A disturbance model's `.walk` is not read, only checked for its size.

Read more about ObserverGain →

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::mpc

x̂₀ of the MPC's filter, which the law's `reset()` returns to, as `estimator.reset(x0)` takes it. Only an MPC with a filter spec takes it.

Read more about InitialEstimate →

### Disturbance model (pick one)

`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, and `CustomDisturbance`: with a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). More disturbance states than outputs do not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.
Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).
Read more about CustomDisturbance →

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::mpc

Hard limits on `u` over the control horizon, as MATLAB®'s are by default. Left out, `u` is unbounded.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::mpc

Hard limits `Δu ∈ [lower, upper]·Ts` over the control horizon, so the plan is one a slew-limited actuator can follow, and a clamp on the move applied. The first move is from the held input `u_prev`. `set_limits()` changes them the same way.

Read more about ActuatorRateLimits →

- `OutputLimits`: Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default.

#### On design::mpc

Without `Ts`: Limits on the listed outputs over the whole prediction horizon, soft by default. They are on the absolute outputs the QP predicts, as MATLAB®'s are on the plant's. A limit that should follow the reference (a speed window around the commanded speed) is moved at run time with `set_limits()`. With a disturbance model the predicted outputs carry `d̂` through `C_d`.

With `Ts`: Holds at the samples. Nothing bounds the output between them.

Read more about OutputLimits →

- `StateLimits`: Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.

#### On design::mpc

Limits on the listed predicted states over the whole prediction horizon, soft by default: a lean, a speed, or a temperature the law must keep within bounds without tracking it. A soft limit gives by its softness times `ε`, in the state's own units. They share the slack of the output limits and its price, a `SlackWeight`, and `set_limits()` moves them at run time. Beside an `InvariantSet`, whose rows do not cover the states, they do not compile.

Read more about StateLimits →

- `CoupledLimits`: Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle.

#### On design::mpc

Limits on combinations of the inputs, the moves, and the outputs, such as a budget that two actuators share. They are rows of the QP, hard where a row reads inputs and moves alone and soft where it reads an output, and `set_limits()` moves them at run time. They are on `u` as the command and `y` as the QP predicts it, with `d̂` through `C_d`. Beside an `InvariantSet`, whose rows do not cover them, they do not compile.

Read more about CoupledLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::mpc

Clamps `d̂` before the target and the QP read it. `set_limits()` moves it at run time, with an `InvariantSet` too.

Read more about DisturbanceLimits →

### Terminal cost (pick one)

`DARECost`, `InvariantSet`, and `TerminalCost`: the terminal option, at most one. Left out, it is `DARECost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP`, no `StateLimits`, and no `CoupledLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).

- `DARECost`: Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default).
Read more about DARECost →

- `InvariantSet`: Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows.
Read more about InvariantSet →

- `TerminalCost`: Ends an MPC's horizon with a plain output weight on the last step, and no cost past it.
Read more about TerminalCost →

### Plant

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::mpc

A regulator ticks `control(d)` and `step(d, m)`. Beside a disturbance model, the channels of `d` follow the estimated ones in the QP and the target, `[d̂; d]`.

Read more about MeasuredDisturbance →

- `DisturbancePreview`: Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load.

#### On design::mpc

With a `MeasuredDisturbance`, which it needs, a tick also takes `d` at each of the `NP` periods of the horizon, `step(y_ref, d_ahead, m)`. It goes with every other option. Give it a move at every period, or a `HoldSteps`.

Read more about DisturbancePreview →

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::mpc

Available only with `Ts`: delays are discretized together with the continuous plant.

The output cost is integrated exactly over each period, with the plant holding the older command until each input's switch. An MPC on the measured state takes the plant's state, `update(x)`, and holds the delay states itself, from the input `back_calculate()` recorded or else its own command. A filter carries them, as `design::kalman` with the same delay does. No decision can change the first outputs of the horizon, so a longer delay needs a longer `NP`.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::mpc

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter and the target are those of `design::observer` (`design::kalman` for a noise) on the same delays. The late readings' delay states are in the filter alone, and the QP's model and weights are the same as without the delay.

Read more about OutputDelay →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::mpc

The QP's rows are the limits less the point, each input delay state is at `u_op`, and the filter and the target carry the point, so the law works in absolute units.

Read more about OperatingPoint →

### More

- `SlackWeight`: Prices the violation of an MPC's soft limits against the rest of its cost.
Read more about SlackWeight →

- `QPIterations`: Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

#### On design::mpc

The QP's iteration budget each tick. Left out, it is ten times the sum of the moves, both ends of every limit over the horizon, the terminal rows, and two for the slack where there are output, state, or coupled limits. With an `IntegerInputs` it counts what the search visits, and is 16 relaxations for each integer move, or with every input an integer 256 nodes.

Read more about QPIterations →

- `IntegerInputs`: Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque.

#### On design::mpc

The listed inputs take integer values, and each tick searches the integer plans, by a sphere decoder where every input is listed and by branch and bound where one is not. It goes with every other option but an `InvariantSet`, which does not compile beside it. The steady state of `y_ref` that the plan is posed about, and an operating point's `u`, need not be integers.

Read more about IntegerInputs →

- `HoldSteps`: Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon.

#### On design::mpc

The periods each of the `NC` planned moves is held, `NP` together: a long horizon with few moves (move blocking). It goes with every other option. With an `InvariantSet`, which needs `NC = NP`, every hold is 1.

Read more about HoldSteps →

- `InnovationGate`: Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold.

#### On design::mpc

The largest normalized innovation squared of a reading that the MPC's filter takes, with a `KalmanNoise`. A reading past it is rejected: the law commands from the prediction, and `last_status()` says so.

Read more about InnovationGate →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.
Read more about Require →

## Output arguments

An `MPCResult` with the condensed QP, the filter, the target, and the limits the law starts with. Deploy it with `MPC law{res}` or `Law<kRes, T>`.

- `MPCResult`: Holds an MPC design, which `damp::MPC` runs: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with.

The runtime starts from `limits`, as an LQ law starts from `StateFeedbackResult::limits`. Limits edited on the result before it is deployed rewrite the QP's bounds as `set_limits()` does. Limits that are not boxes, or on a design with an `InvariantSet` any other than the design's, leave the law invalid (and do not compile when constant-evaluated). `mpc.constraints.limits` is the QP's own copy.

About an operating point (a linearization as the plant, or an `OperatingPoint` option), the QP, the filter, and the target are the deviation model's, and the law works in absolute units. The QP's rows are the limits less the point. `limits`, the target (through its offset), and the filter's readings and estimate are absolute; the runtime reads the target's maps alone and takes the target's move from the point. `operating_point` holds the point, and `reference_map` the map to the outputs `y_ref` covers, which the runtime's `set_operating_point()` reads.

The law's sizes and parts are its QP's shape (`MPCArtifacts::shape`): the input delay states per input (`nid`, which the runtime holds on the measured state and a filter carries), the outputs held at `y_ref` (`nz`: those a `TrackedOutputs` or the disturbance model lists, every output when it lists none; 0: a regulator, which takes no `y_ref`), and whether it runs about an operating point.

| Member | Meaning |
| --- | --- |
| `mpc` | The condensed Δu QP on the law's model (`MPCArtifacts`), its rows built for the limits (less the operating point about one). |
| `estimator` | Observer design result (`ObserverResult`) matching the selected filter option, or empty `NoEstimator` for measured states. |
| `target` | Steady-state target maps from `y_ref` and d to (x_t, u_t), absolute about an operating point through its offset. |
| `limits` | The limits the law starts with, in physical units: actuator, `actuator_rate`, output, state, coupled, and disturbance (unbounded on a failed design). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | The plant's operating point, about which the runtime works in absolute units (on a design about an operating point). |
| `reference_map` | Map from y to the outputs `y_ref` covers, which moves the target's offset with the point (about a point, with `y_ref`). |
| `tracked_map` | Map from what the law reads to the outputs `y_ref` covers: from y through a filter, or from [x; u] on a measured state (with `y_ref`). |

#### Functions

- `as<U>();`: The design in another scalar; refused when the QP's Hessian does not factor in it.

```cpp
template<typename U>
constexpr auto as() const;
```

- `unconstrained_law();`: Returns the unconstrained receding-horizon law as a discrete controller block: state `u_prev`, inputs [`y_ref`; d; x], output u.

```cpp
constexpr StateSpace<shape.nu, NZ + Law::NDM + Law::NXL, shape.nu, T> unconstrained_law() const;
```

While no row of the QP is active its minimizer is linear in its data, and the runtime poses it about the steady-state target (x_t, u_t) of `y_ref` and d: with `y_ref` held over the horizon the reference, the input target Ru pulls toward, and the disturbance sit at the target's, so the first move is the deviation's alone, $\Delta u = -K_x (x - x_t) - K_u (u_{prev} - u_t)$ (K the first move's gain, `design::detail::mpc_first_move_gain`, in physical units). The target is linear in `y_ref` and d, $x_t = T_{x,r} y_{\mathrm{ref}} + T_{x,d} d$ and $u_t = T_{u,r} y_{\mathrm{ref}} + T_{u,d} d$ (the maps the result holds in `target`, x_t on the law's model), and the runtime applies $u = u_{prev} + \Delta u$ and holds it as the next $u_{prev}$:

$$
A_c = I - K_u,\quad
   B_c = [K_x T_{x,r} + K_u T_{u,r}\;\;\; K_x T_{x,d} + K_u T_{u,d}\;\;\; -K_x],\quad
   C_c = A_c,\quad D_c = B_c .
$$

The terminal cost (the default, and an `InvariantSet`'s) and Ru are posed about the target, and its maps carry their pull toward it: the block is the runtime's law for every terminal option, with or without Ru, and closed around the plant its DC gain holds the target's outputs at `y_ref`.

The inputs are the tick's, in its order: `y_ref` on the NZ outputs the target holds (none for a regulator), d the disturbance channels [d̂; d], the estimate of a disturbance model's states (the `disturbance_estimate()` of an MPC with a disturbance model) then a `MeasuredDisturbance`'s inputs (none without either), and x the state of the law's model the QP is solved from: the plant's state with an `InputDelay`'s delay states after it (on the measured state, the delayed model's state), or the filter's estimate of it (`state_estimate()`). Close it around a plant that reports [0; d; x] (`y_ref` and a measured d entering through the first rows) for the loop's poles, margins, and DC gain; through a filter, x and d̂ are the filter's (the observer's model and gain, outside this block). The block is the law with no limit active, `y_ref` held (no Preview), Ru toward the target's input (no `set_input_target`), and no planned trajectory (`x_ref`, `u_ref`): its poles are those `design::mpc` certified. A failed design gives the zero block. About an operating point it is the law in deviations from it: u − `u_op` from [`y_ref` − `y_op`; d; x − `x_op`].

Returns: `StateSpace` with NU states (`u_prev`), NZ + NDM + NX inputs ([`y_ref`; d̂; d; x]: the held outputs' references, the NDM disturbance channels, the law's model), NU outputs (u).

Note

Compare with MATLAB®'s ss(mpcobj): the controller while no constraint is active, here without its estimator.

- `to_state_space();`: The unconstrained law as a discrete state-space block from [`y_ref`; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr auto to_state_space() const;
```

The law of `unconstrained_law` at a measured d of 0, exact while no constraint binds. On the measured state y is the state x of the law's model, an `InputDelay`'s delay states after the plant's, and the block's state is `u_prev`. With a filter y is the plant's outputs, and the block runs the filter as the tick does (predict with the last command, update, then the law): its state is x̂(k|k) − M·y on the filter's model, then `u_prev`. A failed design is the zero system.

Returns: `StateSpace` with NZ references then what the law reads as inputs, and NU outputs (u).

The result runs as `MPC`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | Without `Ts` | The plant is not discrete. For a continuous plant, call `mpc(plant, Ts, …)`. |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or `Ts` is not finite and positive. |
| `bad_index_lists` |  | A `TrackedOutputs`, a disturbance model, an `OutputLimits`, or a `StateLimits` lists an index out of range or twice, a list of every output is not in the plant's order, or a disturbance model lists an output that the `TrackedOutputs` beside it does not. An `IntegerInputs` lists an input out of range or twice. |
| `non_finite_model` | Without `Ts` | An entry of the plant, of `B_d`, or of `C_d` that is not finite. |
| `non_finite_model` | With `Ts` | An entry of the plant that is not finite. |
| `bad_weights` | Without `Ts` | Feedthrough on an output the QP weights or bounds, or that a `CoupledLimits` reads. A weight (an `MPCCost`'s, or the `Qy` of a `TerminalCost`) that is not finite, symmetric, and positive semidefinite, a tolerance of a `BrysonWeights` that is neither finite and positive nor +∞, or a `SlackWeight` that is not finite and positive. `Rdu + Ru` not positive definite under the DARE cost, or a mode on the unit circle that no weight sees. A negative or non-finite softness. A noise or a `.walk` that `design::kalman` refuses. |
| `bad_weights` | With `Ts` | A weight that is not finite once the plant is sampled. |
| `invalid_parameter` | Without `Ts` | An `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `CoupledLimits`, or `DisturbanceLimits` that is not a box (an end that is not finite, or a lower end above its upper one). A matrix of a `CoupledLimits` with an entry that is not finite, or a row of it that is 0 in all three. Hard rows of a `CoupledLimits` on the inputs alone that no input inside the `ActuatorLimits` meets, one alone or all together. A limit that leaves an input of an `IntegerInputs` no integer, or a rate limit there that allows less than a step a tick. A `HoldSteps` with a hold of 0, or whose holds are not `NP` together. `QPIterations{0}`. An `InvariantSet::target_margin` outside `(0, 1)`. With a `TerminalCost`, an input with no `Ru` whose first move reaches no output within `NP` steps. A pole of `ObserverPoles` or an entry of an `ObserverGain` that is not finite. An operating point or an `InitialEstimate` with an entry that is not finite. An `InnovationGate::max_nis` that is not finite and positive. |
| `invalid_parameter` | With `Ts` | An `InputDelay` or an `OutputDelay` that is negative, not finite, or longer than its `N·Ts`. |
| `singular` |  | The QP's Hessian is not positive definite, which `Rdu ≻ 0` or `Ru ≻ 0` rules out (`as<U>()` checks it again in the scalar `U`, and where it refuses the design, `Law<kRes, U>` does not compile). The target's steady state is not unique (`NZ = NU`), or none holds every `y_ref` (`NZ < NU`). `ObserverPoles` on a plant whose `C` is rank-deficient. |
| `not_stabilizable` |  | The loop the law closes while no limit is active is not Schur stable. A mode on or outside the unit circle that the move cannot reach. An `ObserverGain` whose error dynamics are not Schur stable. |
| `not_detectable` |  | The readings do not detect the disturbance model's augmented states, with a `KalmanNoise`. |
| `not_placeable` |  | `ObserverPoles` whose placement fails, as it does when the readings do not detect a disturbance model's states, or that the gain misses by more than 5 % for rounding. |
| `not_converged` | Without `Ts` | The terminal cost's DARE does not converge. The set of an `InvariantSet` does not fit its `NT_max` rows, is not closed within 32 iterations, or is empty. The target's least-squares solve does not converge. The eigenvalues of an `ObserverGain`'s error dynamics do not converge. |
| `not_converged` | With `Ts` | The plant does not discretize, since the model overflows within one period. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The QP's deviation model would rest at `x_op` under `u_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation. |
| `margins_not_met` |  | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The QP is condensed on the model augmented with the held input and the disturbance, the state the runtime solves from:

$$
\tilde A = \begin{bmatrix} A & B' & B_d \\ 0 & I & 0 \\ 0 & 0 & I \end{bmatrix},\quad
   \tilde B = \begin{bmatrix} B' \\ I \\ 0 \end{bmatrix},\quad
   \tilde C = [\,C' \;\; 0 \;\; 0\,],
$$

where the primes denote the scaled `B` and `C`. The design scales each input and output by the range of its limits, and each row of a `CoupledLimits` by its own: the upper end less the lower where both are finite and 1 otherwise (and 1 on an input of an `IntegerInputs`), so the QP's conditioning does not depend on the units. The weights are carried onto the scaled signals with the scales, so the cost is on the signals in their own units, and a limit that does not bind leaves the law as it was. The slack is in those units too, and a disturbance is not scaled. The horizon cost condenses into $\tfrac{1}{2} \zeta^\top H \zeta + f^\top \zeta$ over $\zeta = [Z; \varepsilon] $, with $Z = [\Delta u_0; \dots; \Delta u_{NC-1}] $ and $f = [F_x \tilde x_0 - F_r y'_r - F_{ut} u'_t;\; 0] $. The hard limits on `u` and `Δu` and the limits on outputs, states, and combinations stack as two-sided rows, one per limit: $A_{con} \zeta$ between $b_{lower} + B_{map}\tilde x_0$ and $b_{upper} + B_{map}\tilde x_0$, each end with its own softness on `ε`. After the `NC` moves the input is held (`Δu = 0`), which the augmented model carries. With a `HoldSteps`, each move enters the predictions at the period where the holds before it end. A `DisturbancePreview` adds to `f` a map of `d`'s moves over the horizon, and to both bounds the free response to them, which the tick simulates. Each tick the runtime solves the QP with the Goldfarb–Idnani active-set solver under its iteration budget. `MPC law{res, ADMMSolver{}}` names another solver.

Without a terminal option, the last step's output weight is replaced by the cost-to-go of the stage cost itself, $V_f = z_N^\top P z_N$ on $z = [x - x_t;\, u'_{prev} - u'_t] $, from a DARE on the Δu form solved once at design time. An `InvariantSet` adds the maximal positively invariant set of its terminal law, augmented with the constant target, as hard rows on $z_N$.

The design certifies the loop. With no limit active the law is linear, `Δu′₀ = −K·z` plus the terms of the reference and the disturbance. The design checks the poles of the loop it closes on its model, `eig(A_z − B_z·K)` in the Δu form, as it checks a given gain's: each must be inside the unit circle. The weights of a `TerminalCost` are tested first, as the DARE tests those of the terminal cost: if they do not see a mode on the unit circle, the law would leave that mode where it is, and the design is refused with `bad_weights`. With the DARE cost and `NC = NP`, the loop is the terminal LQR's. The check also covers `NC < NP`, where the terminal cost's argument does not hold, and a `TerminalCost`. With a filter, the loop checked is the law's, and the filter's poles are certified by its own design (separation). The certificate does not cover a limit that becomes active. An `InvariantSet` is what keeps the constrained loop stable and feasible.

With a disturbance model, the filter's model is augmented with `ND` integrating disturbances,

$$
x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad
   y_k = C x_k + C_d d_k + D u_k ,
$$

which the readings detect when they detect the plant's own states, $(C, A)$, and

$$
\operatorname{rank} \begin{bmatrix} A - I & B_d \\ C & C_d \end{bmatrix} = NX + ND .
$$

Each tick the steady-state target holds the outputs the model lists, $z = C_z x + C_{d,z} \hat d$, at `y_ref` under the estimate:

$$
\begin{bmatrix} A-I & B \\ C_z & 0 \end{bmatrix}
   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
   =
   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
$$

solved once at design time for unit `d` and `y_ref` (the result's `target`). The QP is posed in deviations from $(x_t, u_t)$. At a steady state of the closed loop the innovation is zero, so the readings match the model with `d̂`, and `z = y_ref` whatever the true disturbance or model error. The law then has no offset under constant disturbances and plant/model mismatch. The filter holds deviations from the target, so the QP's gradient stays a sum of small terms however far the plant is from zero (a temperature at 200 °C, a position in metres at micrometre precision).

Each period's integral is a quadratic form in the state, the input, the disturbance, and the reference, cross terms included. One Van Loan exponential computes it exactly, as the sampled-data LQ designs discretize their cost. The cost is

$$
J = \sum_{k=0}^{NP-1} \int_{kT_s}^{(k+1)T_s} \lVert y(t) - y_{r,k} \rVert^2_{Q_y} dt + V_f
     + \sum_{k=0}^{NC-1} T_s \Bigl( \bigl\lVert \tfrac{\Delta u_k}{T_s} \bigr\rVert^2_{R_{\Delta u}}
     + \lVert u_k - u_{t,k} \rVert^2_{R_u} \Bigr) + \rho_\varepsilon\, \varepsilon^2,
$$

with $y(t) = C x(t) + D u_k$ under the held input. $R_{\Delta u}$ is on the rate $\Delta u/T_s$ (the Riemann sum of $\int \dot u^\top R_{\Delta u} \dot u\, dt$). $V_f$ is the cost-to-go of this period cost from $z_{NP}$. With a `TerminalCost` there is no $V_f$, and $Q_{y,N}$ weights the last period.

## Compare with MATLAB®

Compare with MATLAB®'s `mpc(plant, Ts, p, m)`, with `p = NP` and `m = NC`, its built-in estimator (`setindist`, `setoutdist`, `getEstimator`) and `mpcmove(mpcobj, xc, ym, r)`.

## References

- "Predictive Control with Constraints" (Maciejowski, 2002), ch. 2–3: the condensed Δu formulation
- "Disturbance modeling for offset-free linear model predictive control" (Muske & Badgwell, 2002), Journal of Process Control 12(5)
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Offset-free reference tracking with model predictive control" (Maeder, Borrelli & Morari, 2009), Automatica 45(9)
- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)

## See also

- `damp::MPC`, `design::suggest_mpc_horizon()`, `design::observer()`, `design::kalman()`, `design::solve_qp()`
- `state_feedback(plant, Ts, …)` for the same discretization of an LQ cost

## Examples

current_loop

Current loop at 20 kHz: an explicit MPC, the online MPC's QP solved offline into a lookup

heater_mpc

Heater with dead time — an MPC with a disturbance model, the dead time held as one delay state

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque

scheduled_mpc

Level of a conical tank by an MPC scheduled on the level: a design at each of four levels, each on

gantry_crane

Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target

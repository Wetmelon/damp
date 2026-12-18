# design::mpc

Designs a model-predictive controller (MPC), which plans the moves `Δu` each tick by solving a quadratic program (QP) within the limits on the plant. The plan covers a prediction horizon of `NP` steps and a control horizon of `NC` moves: the template arguments of `design::mpc<NP, NC>`. The limits on `u` and `Δu` are hard, and the limits on outputs and states are soft by default. The options pick the kind of law: an MPC on the measured state, an MPC through a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), or an MPC with a filter and a disturbance model, which holds `y_ref` without offset. Every kind deploys as `MPC`: `Law<kRes, T>` or `MPC law{res}`.

Header <damp/controllers/mpc.hpp>, Category State feedback and MPC

## Description

- `design::mpc<NP, NC>(sys, [Ts,] cost, opts...);`: Designs a constrained linear MPC from a continuous plant and a continuous cost, its QP on the ZOH model at Ts and its weights per second.

```cpp
template<size_t NP, size_t NC, class P, typename Cost = detail::Unspelled, typename... Opts>
constexpr auto design::mpc(const P& plant,
                           detail::plant_scalar_t<P> Ts,
                           const Cost& cost = Cost{},
                           const Opts&... opts);

template<size_t NP, size_t NC, class P, typename Cost = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Cost>)
constexpr auto design::mpc(const P& sys, const Cost& cost = Cost{}, const Opts&... opts);
```

The QP is that of `design::mpc(discretize(plant, Ts), …)`, with the cost in continuous time, as in the sampled-data LQ designs, `state_feedback(plant, Ts, …)`. `Qy` weights the output error integrated over each period, exactly, under the held input, and the `Qy` of a `TerminalCost` weights the last period's. `Ru` weights the input's deviation integrated over the period. `Rdu` weights the input rate `Δu / Ts`, so a move costs `Δuᵀ·Rdu·Δu / Ts`. A DARE terminal cost (the default, and that of an `InvariantSet`) is the cost-to-go of that period cost. The same weights at a shorter `Ts`, with `NP` and `NC` rescaled to the same time in seconds, give nearly the same loop.

The options are those of `mpc(sys, cost, opts…)` and mean the same. The design is refused as the discrete form is, and as below.

#### Without `Ts`

Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step.

This form takes a discrete plant, and the cost's weights are per prediction step. The plant and the cost are positional, and the options follow in any order, at most one of each kind. The cost is an `MPCCost`, which names no size: the design checks it against the plant, and bare braces do not compile. The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating point. An `OperatingPoint` option names one for a `StateSpace`. On either form, the options say what the law does and how it ticks:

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

About an operating point, from a linearization or from an `OperatingPoint` option, the model is the deviation from the point. The runtime forms the deviations itself, and everything the law takes or reports is absolute: the state or the readings, `y_ref` and a `Preview`, the command, the limits (the options, `limits()` and `set_limits()`), the target, the input target, and `back_calculate()`. A planned trajectory `(x_ref, u_ref)` is a difference from the target beside `y_ref`, and absolute on a regulator. A regulator holds the point itself, and a disturbance model estimates what the model about the point leaves out. A linearization that failed is refused with its own status.

After the `NC` moves the input is held. With a `TerminalCost`, each input's first move has to reach a predicted output within `NP` steps, or the law would never use that input. A shorter horizon is refused (`invalid_parameter`), such as `NP = 1` on a model with a one-sample delay. An input with an `Ru` weight is exempt, since `Ru` steers it to its input target, as long as some input reaches an output. The units of `x`, `u`, and `y` and the model's basis do not change the test. The DARE terminal cost weights the state at `NP`, delay states included, so it sees past the horizon and needs no such test. `suggest_mpc_horizon(sys)` counts the dead time into the horizon it suggests.

```cpp
constexpr design::ActuatorLimits     limits{.lower = {-0.5}, .upper = {0.5}};
constexpr design::ActuatorRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second
constexpr auto art = design::mpc<15, 5>(sys, design::MPCCost{}, limits, moves, design::TrackedOutputs{}); // sys discrete, Ts = 0.1
static constinit MPC controller{art.as<float>()}; // a failed design does not compile
// each tick: u = controller.step(ColVec<1, float>{y_ref}, x); controller.back_calculate(u_applied);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NP` | template argument, `size_t` | Prediction horizon in steps (NP ≥ 1; 0 does not compile). |
| `NC` | template argument, `size_t` | Control horizon in moves (1 ≤ NC ≤ NP, else it does not compile; equal to NP with an `InvariantSet`). |
| `sys` | `P` | Without `Ts`: Discrete plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds. With `Ts`: Continuous plant: a `StateSpace`, or a linearization, which carries its operating point. `C` gives its outputs, with `D = 0` on those the QP weights or bounds. |
| `Ts` | the plant's scalar | Sample period of the law [s], finite and positive. |
| `cost` | `MPCCost` | Without `Ts`: Cost weights, per prediction step. With `Ts`: Continuous-time cost, its weights per second. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `TrackedOutputs`: Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers.

#### On design::mpc

The outputs `y_ref` holds through the target, in the listed order. `TrackedOutputs{}` is every output, and `TrackedOutputs{{0}}` on a plant with four outputs takes a scalar `y_ref`. Without it or a disturbance model the law is a regulator and takes no `y_ref`. The QP still weights every output, and pulls the ones not listed toward `C·x*`. A list of every output has to be in the plant's order (`bad_output_lists` otherwise), since the runtime then reads `y_ref` as the QP's reference on each. With as many outputs as inputs the steady state must be unique. With fewer it is the minimum-norm one that holds every `y_ref`. The design is refused with `singular` when there is none. More outputs than inputs do not compile, since no steady state holds them all. A disturbance model beside it takes the offset off every tracked output, or off the ones in its own `.outputs`, and the others are then in feedforward alone.

Read more about TrackedOutputs →

### Disturbance modelpick one

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D).

#### On design::mpc

With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). `ND > NY` does not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I).

#### On design::mpc

With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). `ND > NY` does not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.

#### On design::mpc

With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). `ND > NY` does not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

#### On design::mpc

With a filter, which it needs, the law holds `y_ref` without offset. This is the disturbance model of Muske and Badgwell, and of Pannocchia and Rawlings. The filter estimates `[x; d]`, and `d̂` enters the QP through `B_d` and `C_d`, so the predictions and the output limits carry it. Each tick the target holds the outputs in the model's `.outputs` at `y_ref` under `d̂`, or every output when it lists none. `Qy` and an `OutputLimits` still cover every output: `CustomDisturbance{.Bd = …, .outputs = {0}}` on a plant with four outputs weights all four, holds the first at a scalar `y_ref`, and pulls the others to the target's values. More held outputs than inputs do not compile, and neither does an empty list on a plant with more outputs than inputs. With as many as inputs the target must be unique (`singular` otherwise). `ND > NY` does not compile, and the readings must detect the augmented model (`not_detectable` otherwise, with a `KalmanNoise`). They do not detect an output disturbance on a plant with a pole at `z = 1`: use an `InputDisturbance` there, as MATLAB® does on integrating plants.

Read more about CustomDisturbance →

### Estimatorpick one

- `KalmanNoise`: Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts.

#### On design::mpc

The law runs on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it with the same options, and takes the outputs, `update(y)`. With a disturbance model the filter estimates `d` too.

Read more about KalmanNoise →

- `ObserverPoles`: Places a filter's error poles, in place of a `KalmanNoise`'s Kalman gain.

#### On design::mpc

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. List one error pole per plant state and per disturbance state. The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for its size.

Read more about ObserverPoles →

- `ObserverJordanPoles`: Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.

#### On design::mpc

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. List one error pole per plant state and per disturbance state. The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for its size.

Read more about ObserverJordanPoles →

- `ObserverGain`: Gives a filter's innovation gain M directly, in place of a noise or poles.

#### On design::mpc

In place of a `KalmanNoise`, the same filter on the same model with its gain `M` given, one row per state of the filter's model and one column per reading. The design checks it as `design::observer` does: finite, with Schur stable error dynamics. A disturbance model's `.walk` is not read, only checked for its size.

Read more about ObserverGain →

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::mpc

Hard limits on `u` over the control horizon, as MATLAB®'s are by default. Left out, `u` is unbounded.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::mpc

Hard limits `Δu ∈ [lower, upper]·Ts` over the control horizon, so the plan is one a slew-limited actuator can follow, and a clamp on the move applied. The first move is from the held input `u_prev`. `set_limits()` changes them the same way (`MPCLimits::actuator_rate`).

Read more about ActuatorRateLimits →

- `OutputLimits`: Bounds the listed plant outputs over the whole prediction horizon, soft by default.

#### On design::mpc

Limits on the listed outputs over the whole prediction horizon, soft by default. They are on the absolute outputs the QP predicts, as MATLAB®'s are on the plant's. A limit that should follow the reference (a speed window around the commanded speed) is moved at run time with `set_limits()` (`MPCLimits::output`). With a disturbance model the predicted outputs carry `d̂` through `C_d`.

Holds at the samples. Nothing bounds the output between them.

Read more about OutputLimits →

- `StateLimits`: Bounds the listed states over an MPC's horizon or an MHE's window, soft by default.

#### On design::mpc

Limits on the listed predicted states over the whole prediction horizon, soft by default: a lean, a speed, or a temperature the law must keep within bounds without tracking it. A soft limit gives by its softness times `ε`, in the state's own units. They share the slack of the output limits and its penalty, `MPCCost::slack_weight`, and `set_limits()` moves them at run time (`MPCLimits::state`). Beside an `InvariantSet`, whose rows do not cover the states, they do not compile.

Read more about StateLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::mpc

Clamps `d̂` before the target and the QP read it. `set_limits()` moves it at run time, with an `InvariantSet` too.

Read more about DisturbanceLimits →

### Terminal costpick one

- `DareCost`: Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default).

#### On design::mpc

The terminal option, at most one. Left out, it is `DareCost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP` and no `StateLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).

Read more about DareCost →

- `InvariantSet`: Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows.

#### On design::mpc

The terminal option, at most one. Left out, it is `DareCost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP` and no `StateLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).

Read more about InvariantSet →

- `TerminalCost`: Ends an MPC's horizon with a plain output weight on the last step, and no cost past it.

#### On design::mpc

The terminal option, at most one. Left out, it is `DareCost{}`. That replaces the last step's output weight with the infinite-horizon cost-to-go of the Δu stage cost, from a DARE solved once at design time, and adds nothing to the tick. It needs `Rdu + Ru ≻ 0`, and weights that see every mode on the unit circle (`bad_weights` otherwise). For example, with `Ru = 0` they do not see an input combination that moves no weighted output at steady state. An `InvariantSet` adds that cost's terminal set as hard rows, in room for `NT_max` of them, and needs `NC = NP` and no `StateLimits`. A `TerminalCost` opts out, which is MATLAB®'s default: its `Qy` (`MPCCost::Qy` when left out) weights the last step and nothing is weighted past it, so the loop is stable only if the horizon covers its settling. With any of them, the design certifies the loop the law closes while no limit is active (see Algorithm).

Read more about TerminalCost →

### Plant

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::mpc

A regulator ticks `control(d)` and `step(d, m)`. Beside a disturbance model, the channels of `d` follow the estimated ones in the QP and the target, `[d̂; d]`.

Read more about MeasuredDisturbance →

- `InputDelay`: Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

#### On design::mpc

Available only with `Ts`: delays are discretized together with the continuous plant.

The output cost is integrated exactly over each period, with the plant holding the older command until each input's switch. An MPC on the measured state takes the plant's state, `update(x)`, and holds the delay states itself, from the input `back_calculate()` recorded or else its own command. A filter carries them, as `design::kalman` with the same delay does. No decision can change the first outputs of the horizon, so a longer delay needs a longer `NP`.

Read more about InputDelay →

- `OutputDelay`: Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ).

#### On design::mpc

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter and the target are those of `design::observer` (`design::kalman` for a noise) on the same delays. The late readings' delay states are in the filter alone, and the QP's model and weights are the same as without the delay.

Read more about OutputDelay →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::mpc

The QP's rows are the limits less the point, each input delay state is at `u_op`, and the filter and the target carry the point, so the law works in absolute units.

Read more about OperatingPoint →

### More

- `QPIterations`: Caps the number of QP solver iterations per tick.

#### On design::mpc

The QP's iteration budget each tick. Left out, it is ten times the sum of the moves, both ends of every limit over the horizon, the terminal rows, and two for the slack where there are output or state limits.

Read more about QPIterations →

## Output arguments

An `MPCResult` with the condensed QP, the filter, the target, and the limits the law starts with. Deploy it with `MPC law{res}` or `Law<kRes, T>`.

| Member | Meaning |
| --- | --- |
| `mpc` | The condensed Δu QP on the law's model (`MPCArtifacts`), its rows built for the limits (less the operating point about one). |
| `observer` | Observer design result (`ObserverResult`) matching the selected filter option, or empty `NoEstimator` for measured states. |
| `target` | Steady-state target maps from `y_ref` and d to (x_t, u_t), absolute about an operating point through its offset (the runtime reads the maps alone and takes the target's move from the point). |
| `limits` | Initial runtime limits: actuator, `actuator_rate`, output, state, and disturbance in physical units (unbounded on a failed design). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | Operating point around which the runtime operates in absolute units (present when NYP > 0). |
| `reference_map` | Map from y to the outputs `y_ref` covers, which moves the target's offset with the operating point (present when NYP > 0 and NH > 0). |

The result runs as `MPC`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | The plant is not discrete. For a continuous plant, call `mpc(plant, Ts, …)`. With `Ts`: The plant is already discrete, or `Ts` is not finite and positive. |
| `bad_output_lists` | a `TrackedOutputs` or a disturbance model lists an output out of range or twice, a list of every output is not in the plant's order, or a disturbance model lists an output that the `TrackedOutputs` beside it does not. |
| `bad_weights` | An entry of the plant, of `B_d`, or of `C_d` that is not finite. Feedthrough on an output the QP weights or bounds. A weight (an `MPCCost`'s, or the `Qy` of a `TerminalCost`) that is not finite, symmetric, and positive semidefinite, or a `slack_weight` that is not finite and positive. `Rdu + Ru` not positive definite under the DARE cost, or a mode on the unit circle that no weight sees. A negative or non-finite softness. A noise or a `.walk` that `design::kalman` refuses. With `Ts`: A weight that is not finite once the plant is sampled. |
| `invalid_parameter` | An `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, or `DisturbanceLimits` that is not a box (an end that is not finite, or a lower end above its upper one). An `OutputLimits` or `StateLimits` index out of range or listed twice. `QPIterations{0}`. An `InvariantSet::target_margin` outside `(0, 1)`. With a `TerminalCost`, an input with no `Ru` whose first move reaches no output within `NP` steps. A pole of `ObserverPoles` or an entry of an `ObserverGain` that is not finite. An operating point with an entry that is not finite. With `Ts`: An `InputDelay` or an `OutputDelay` that is negative, not finite, or longer than its `N·Ts`. |
| `singular` | The QP's Hessian is not positive definite, which `Rdu ≻ 0` or `Ru ≻ 0` rules out (`as<U>()` checks it again in the scalar `U`). The target's steady state is not unique (`NZ = NU`), or none holds every `y_ref` (`NZ < NU`). `ObserverPoles` on a plant whose `C` is rank-deficient. |
| `not_stabilizable` | The loop the law closes while no limit is active is not Schur stable. A mode on or outside the unit circle that the move cannot reach. An `ObserverGain` whose error dynamics are not Schur stable. |
| `not_detectable` | The readings do not detect the disturbance model's augmented states, with a `KalmanNoise`. |
| `not_placeable` | `ObserverPoles` whose placement fails, as it does when the readings do not detect a disturbance model's states. |
| `not_converged` | The terminal cost's DARE does not converge. The set of an `InvariantSet` does not fit its `NT_max` rows, is not closed within 32 iterations, or is empty. The target's least-squares solve does not converge. The eigenvalues of an `ObserverGain`'s error dynamics do not converge. With `Ts`: The plant does not discretize, since the model overflows within one period. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The QP's deviation model would rest at `x_op` under `u_op`, where the model moves. |
| `output_offset` | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation. |

## Algorithm

The QP is condensed on the model augmented with the held input and the disturbance, the state the runtime solves from:

$$
\tilde A = \begin{bmatrix} A & B' & B_d \\ 0 & I & 0 \\ 0 & 0 & I \end{bmatrix},\quad
   \tilde B = \begin{bmatrix} B' \\ I \\ 0 \end{bmatrix},\quad
   \tilde C = [\,C' \;\; 0 \;\; 0\,],
$$

where the primes denote the internally scaled `B` and `C`. The horizon cost condenses into $\tfrac{1}{2} \zeta^\top H \zeta + f^\top \zeta$ over $\zeta = [Z; \varepsilon] $, with $Z = [\Delta u_0; \dots; \Delta u_{NC-1}] $ and $f = [F_x \tilde x_0 - F_r y'_r - F_{ut} u'_t;\; 0] $. The hard limits on `u` and `Δu` and the soft limits on outputs and states stack as two-sided rows, one per limit: $A_{con} \zeta$ between $b_{lower} + B_{map}\tilde x_0$ and $b_{upper} + B_{map}\tilde x_0$, each end with its own softness on `ε`. After the `NC` moves the input is held (`Δu = 0`), which the augmented model carries. Each tick the runtime solves the QP with the Goldfarb–Idnani active-set solver under its iteration budget. `MPC law{res, AdmmSolver{}}` names another solver.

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

- `damp::MPC`, `design::observer` and `design::kalman`
- `state_feedback(plant, Ts, …)` for the same discretization of an LQ cost

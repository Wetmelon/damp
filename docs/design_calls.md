# Design calls

This page holds what no single header does: the shape every `design::` call shares, and the option matrices. [API at a glance](https://wetmelon.github.io/damp/at-a-glance.html) has each design's call, its specs, and its runtime, and each design's inputs, refusals, and result are in its header's Doxygen, which [REFERENCE.md](../REFERENCE.md) indexes.

- [Design calls](#design-calls)
  - [The shape](#the-shape)
    - [Positional arguments](#positional-arguments)
    - [Trailing options](#trailing-options)
    - [Refusals](#refusals)
    - [Scalar](#scalar)
    - [Law spellings](#law-spellings)
  - [Option matrices](#option-matrices)
    - [SISO laws](#siso-laws)
    - [LQ and MPC](#lq-and-mpc)
    - [Model inverses](#model-inverses)
    - [Estimators](#estimators)
    - [Robotics](#robotics)
    - [Nonlinear models](#nonlinear-models)

## The shape

Every law goes through three steps, with the same objects at design time and on the target:

```cpp
static constexpr auto kRes = design::fn(plant, kTs, spec, opts...); // the result: gains, success, status, .as<U>()
static constinit Law<kRes, float> law;                         // the runtime, built from the result
u = law.step(r, y);                                            // the tick
```

### Positional arguments

- What every call needs is positional: the plant or model, `Ts` for a continuous one, and the spec: a cost, a gain spec, or a rule.
- The spec after a plant (and `Ts`) names its type, from the kinds its slot takes, with no default:
  - `state_feedback`: `LQRCost{.Q, .R}`, `BrysonWeights{.x_max or .y_max, .u_max}`, `Poles{…}`, `JordanPoles{.blocks, .objective, .objective_weight}`, or `Gain{.K}`.
  - `observer`: `KalmanNoise{.Q, .R}`, `ObserverPoles{…}`, `ObserverJordanPoles{.blocks, …}`, or `ObserverGain{.M}`; `kalman` and `mhe`: `KalmanNoise`.
  - `mpc`: `MPCCost{.Qy, .Rdu, .Ru}`, `MPCCost{}` for its defaults, or `BrysonWeights{.y_max, .u_max, .du_max}`. A weight left out ahead of another is written `{}`.
  - `pid`: a rule, `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles`; `dob`: `DOBSpec`; `serial_arm_pose`, after the arm's chain: `ArmPoseNoise`.
- Bare braces there name no type and do not compile, and the refusal names the kinds the slot takes ([#343](https://github.com/Wetmelon/damp/issues/343)).
- A spec takes its sizes and scalar from its fields, so it names no size, and the design converts the scalar to the plant's, as it converts an option's. A disturbance model and a `MeasuredDisturbance` are the exceptions: they take the plant's scalar, and another does not compile.
- A design with no plant whose spec comes first, before `Ts`, takes its one spec type in bare braces, its scalar from `Ts`: `design::innovation_dob({.bandwidth = 50.0}, kTs)`, and so `adrc`, `pr`, `lead_lag`, `smc`, `esc`, `repetitive`, and the other designs called as `fn(spec, kTs, opts...)`.
- `Ts` stays positional ([#149](https://github.com/Wetmelon/damp/issues/149)).
- A design on a plant has two overloads: `fn(plant, kTs, …, opts...)` samples a continuous plant at `Ts`, and `fn(sys_d, …, opts...)` takes a discrete one.
- The spec is never an option. Among `state_feedback`'s options it is a spec given twice and does not compile; `pid` says the same of a rule, and the other calls refuse it with a message that names the call that takes it.
- A filter's gain spec is never an option either: among the options of `observer`, `kalman`, or `mhe` it does not compile, with a message of its own.

### Trailing options

- Everything else is a trailing option.
- Each option type names its kind, `using option_kind = design::kind::…;`, and the tags are in [design/options.hpp](../inc/damp/design/options.hpp).
- Every option is in `damp::design`, as the spec and the result are: `design::ActuatorLimits{…}`, `design::InputDelay{θ}`, `design::OperatingPoint{…}` ([architecture.md](architecture.md#how-an-option-is-spelled)).
- Options are recognized by type, at most one of each kind, in any order.
- An option of a kind the call does not list does not compile. Its first error names the option given and the designs that take it, and the error's requirement, `option_of_kinds<the option given, kind::…>`, names the kinds the call takes.
- A kind given twice does not compile either, with its own message.
- A bare integer does not compile, with a message that names `QPIterations{n}` and `InvariantSet<N>{…}`.
- A delay, `InputDelay` or `OutputDelay`, is an option of the `(plant, kTs, …)` form only, because it is sampled with the plant.

### Refusals

- What the types decide (sizes, kinds, combinations) is a compile-time `static_assert`, whose message says what to write instead. `checks/refusals/` holds a case per kind of refusal, which `make` compiles to check that message.
- The rest is a `DesignStatus` in the result, with `success == (status == DesignStatus::ok)` and an `explicit operator bool()` that reads `success`.
- [design/status.hpp](../inc/damp/design/status.hpp) says what each status means.
- Most designs return a refused result default-built, its gains zero and its `Ts` 0; some keep what they computed.
- No runtime runs a refused result: built from one, it does not compile when constant-evaluated (`constinit`, `constexpr`), and at run time `valid()` is false and it sends 0 (an MPC holds its input).
- A runtime default-constructed is not `valid()` and sends 0 too, until a design is assigned or a `set_gains` installs the whole law (a PID's gains, an LQR's K).
- Nothing traps at run time.

### Scalar

- A result is in its design's scalar, `double` by default, and `.as<U>()` converts it.
- Most runtimes convert a result in another scalar when they are built from it.
- An `MPC` and an `MHE` take a result in their own scalar only: `MPC law{res.as<float>()};`.

### Law spellings

- `Law<kRes, T>` names the runtime of a result with static storage.
- A `constexpr` design's `Law` takes its structure from the design and holds its gains and limits as constants of the type, with no `set_gains` or `set_limits`.
- `Law<kRes, T>::Tunable` has the same structure with its values as members, which `set_gains` and `set_limits` retune within it.
- `Law<kRes, T>::Dense` is the family's runtime on dense members, which any design of the same shape fits.
- A design made at start-up deploys as `Law<kRes, T>::Dense law{kRes.as<T>()};`, and its `Law` is refused, with a message that names `::Dense`.
- The `Law` of an MPC and of an MHE holds its QP's data as constants of the type, and in RAM the limits in force, which its `set_limits` moves. With an `InvariantSet` or an explicit MPC's regions, built for the design's limits, those are constants too. The `Law` of either has the QP's rows for the limits its design gave: without an `ActuatorLimits` an MPC's has none for u, and without a `DisturbanceLimits` an MHE's has none for d̂, and its `set_limits` with one does not compile ([#227](https://github.com/Wetmelon/damp/issues/227)).
- [law.hpp](../inc/damp/law.hpp) lists each family's structure, and each runtime's header documents its own `Law`.

## Option matrices

One matrix per family, printed from each design's option list by [tools/option_table.py](../tools/option_table.py):

- The list is `using <design>_options = option_set<…>;` in the design's header, the one its call checks and its refusal names, and [tests/test_option_table.cpp](../tests/test_option_table.cpp) pins it.
- `make` fails when a matrix differs from the headers, and `make option-table` rewrites them.
- ✓ means accepted as a trailing option, and a blank does not compile.
- Each row names its option types bare: every one is `design::`, and the tool fails on one declared outside `damp::design`.
- Rows with the same superscript exclude each other: a call gives at most one of them, and the line under the matrix names the group. The list spells it `one_of<kind::…>`.
- An option that needs another does not compile without it, and a line under the matrix says what it needs. The list spells it `needs<kind::…>`, the option's kind first.
- A column is the design whose list it is: `lead_lag` is `lead`, `lag`, and `lead_lag`, `esc` also `esc_mppt`, and `simulate_sampled` every sampled simulation.
- An option that crosses families (`ActuatorLimits`, the delays, `MeasuredDisturbance`, the disturbance models) appears in each family it applies to.

### SISO laws

<!-- option-matrix: pid pr lead_lag repetitive smc stsmc adrc esc smith_predictor series augment feedforward actuator_map -->
| Option | `pid` | `pr` | `lead_lag` | `repetitive` | `smc` | `stsmc` | `adrc` | `esc` | `smith_predictor` | `series` | `augment` | `feedforward` | `actuator_map` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ActuatorLimits` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| `ActuatorRateLimits` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ | ✓ | ✓ |
| `ActuatorCurve` |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |
| `DeadZone` |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |
| `IntegralLimits` | ✓ | ✓ |  |  |  |  |  |  | ✓ |  |  |  |  |
| `DisturbanceLimits` |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |
| `OptimumLimits` |  |  |  |  |  |  |  | ✓ |  |  |  |  |  |
| `MeasuredDisturbance` |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |
| `InputDelay` | ✓ |  | ✓ |  |  |  | ✓ |  |  |  |  |  |  |
| `OutputDelay` |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |
| `MeasurementFilter` | ✓ |  | ✓ |  |  |  |  |  | ✓ |  |  |  |  |
| `Handover` | ✓ | ✓ | ✓ |  |  |  | ✓ |  | ✓ |  |  |  |  |
| `DerivativeFilter` | ✓ |  |  |  |  |  |  |  | ✓ |  |  |  |  |
| `SetpointWeights` | ✓ |  |  |  |  |  |  |  | ✓ |  |  |  |  |
| `AntiWindup` | ✓ | ✓ |  |  |  |  |  |  | ✓ |  |  |  |  |
| `Harmonics` |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |
| `BinomialFilter` |  |  |  | ✓ |  |  |  |  |  |  |  |  |  |
| `InitialEstimate` |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |
| `OperatingPoint` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ |  | ✓ |  |  |  |  |
| `Require` | ✓ |  | ✓ |  |  |  | ✓ |  | ✓ |  |  |  |  |
<!-- /option-matrix -->

- `smith_predictor`'s column is the list of its primary's `design::pid` but the `InputDelay`, which is its own positional argument; its four-argument form forwards the rest to `design::pid`. Its `OperatingPoint` is the `FOPDT`'s, `{.u, .y}`, which a primary given as gains runs about too. Its `Require` and its `MeasurementFilter` are its own and not forwarded to the primary: the first is checked on the loop it runs, and the second goes in its delayed model.
- `pid`'s `InputDelay` is the loop's delay: `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`, and `LoopShape` fits and certifies the loop behind it. Its `MeasurementFilter` is the filter on the reading, in the same loop, as it is on `lead`, `lag`, and `lead_lag` on a plant; those from a spec or gains alone refuse it.
- The `OperatingPoint` of `pr`, `smc`, `stsmc`, and the lead-lag designs is the loop's, `{.x = {}, .u, .y}`: the command is `u_op` plus the law's own terms, and y_op cancels in r − y. `lead`, `lag`, `lead_lag`, and `adrc` also take the point of a `StateSpace`, or a linearization as the plant. `pid` takes none with gains given as `Parallel` or `Standard`, and an ESC finds its own.
- `repetitive` adds its correction to a law, which has the point and the `Handover`; `augment` clamps the two together.
- `smc` takes no `Handover`, as the offset that fades would be a disturbance to it, and `stsmc` none, as its integral holds all of the input tracked.
- `actuator_map` on a law with several commands takes an `ActuatorCurve`, a `DeadZone`, or both as a `per_channel` of them, an option of the same kind, and `series` and `prefilter` take their filter so. Every limit has an entry for each command.
- `adrc` takes no `MeasurementFilter`, as its observer filters the reading: `loop_margins(plant, res, MeasurementFilter{filter})` measures it behind one.
- `series`, `augment`, `feedforward`, and `actuator_map` have no plant to check a `Require` on. One on the law's own design covers the loop that runs under a `feedforward`, and under an `actuator_map` whose curve is the actuator's. It does not cover a `series`' filter, unless the law's design has it as its `MeasurementFilter`, nor the terms of an `augment`. `loop_margins(plant, res.law, MeasurementFilter{res.filter})` measures a `series`, and `loop_margins(plant, res)` an `augment` without a repetitive controller.

### LQ and MPC

<!-- option-matrix: state_feedback mpc -->
| Option | `state_feedback` | `mpc` |
| --- | --- | --- |
| `ActuatorLimits` | ✓ | ✓ |
| `ActuatorRateLimits` | ✓ | ✓ |
| `IntegralLimits` | ✓ |  |
| `DisturbanceLimits` | ✓ | ✓ |
| `IntegralAction` | ✓ |  |
| `TrackedOutputs` | ✓ | ✓ |
| `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or `CustomDisturbance` | ✓ | ✓ |
| `MeasuredDisturbance` | ✓ | ✓ |
| `KalmanNoise` ¹ | ✓ | ✓ |
| `ObserverPoles` or `ObserverJordanPoles` ¹ | ✓ | ✓ |
| `ObserverGain` ¹ | ✓ | ✓ |
| `InputDelay` | ✓ | ✓ |
| `OutputDelay` | ✓ | ✓ |
| `Handover` | ✓ |  |
| `OutputLimits` |  | ✓ |
| `StateLimits` | ✓ | ✓ |
| `CoupledLimits` |  | ✓ |
| `DARECost`, `InvariantSet`, or `TerminalCost` |  | ✓ |
| `IntegerInputs` |  | ✓ |
| `HoldSteps` |  | ✓ |
| `DisturbancePreview` |  | ✓ |
| `SlackWeight` |  | ✓ |
| `QPIterations` |  | ✓ |
| `SetpointWeights` | ✓ |  |
| `AntiWindup` | ✓ |  |
| `InitialEstimate` | ✓ | ✓ |
| `InnovationGate` | ✓ | ✓ |
| `OperatingPoint` | ✓ | ✓ |
| `Require` | ✓ | ✓ |

- ¹ At most one of `KalmanNoise`, a pole-placed filter's error poles, and `ObserverGain` per call.
- `IntegralLimits`, `SetpointWeights`, and `AntiWindup` each need `IntegralAction`.
- `DisturbanceLimits` needs a model of an unmeasured disturbance.
- A model of an unmeasured disturbance, `OutputDelay`, and `InitialEstimate` each need `KalmanNoise`, a pole-placed filter's error poles, or `ObserverGain`.
- `DisturbancePreview` needs `MeasuredDisturbance`.
- `InnovationGate` needs `KalmanNoise`.
<!-- /option-matrix -->

- A disturbance model's `.walk`, d's random walk, is read by a Kalman filter (a `KalmanNoise`, `kalman`, `mhe`): there a disturbance model without one does not compile. `ObserverPoles` and an `ObserverGain` do not read it, and check only its size when it is given.

### Nonlinear MPC

<!-- option-matrix: nmpc -->
| Option | `nmpc` |
| --- | --- |
| `ActuatorLimits` | ✓ |
| `ActuatorRateLimits` | ✓ |
| `StateLimits` | ✓ |
| `QPIterations` | ✓ |
| `OperatingPoint` | ✓ |
| `RestTolerance` | ✓ |
<!-- /option-matrix -->

- The first argument is the model itself, ẋ = f(x, u), and not a linearization of it: a struct with a call operator, or a lambda. Then come `Ts` and the cost, an `LQRCost` or `BrysonWeights`.
- The `OperatingPoint` is not optional: it is the point that the law brings the plant to, and the model has to be at rest there.

### Schedules

<!-- option-matrix: schedule -->
| Option | `schedule` |
| --- | --- |
| `SwitchHysteresis` | ✓ |
<!-- /option-matrix -->

- The form is `schedule(points, design_fn, opts...)`: no plant and no `Ts`, which each point's design takes. The option is for a table of `design::mpc` designs, whose law switches from one to the next: with a table whose gains are interpolated it does not compile.
- `adaptive(plant, design_at)` takes no option: a design's are in `design_at`, which returns it.

### Closed inner loops and cascades

<!-- option-matrix: close_loop cascade -->
| Option | `close_loop` | `cascade` |
| --- | --- | --- |
| `InputDelay` | ✓ |  |
| `OutputDelay` | ✓ |  |
| `DrivenReferences` | ✓ | ✓ |
| `InnerOutputs` | ✓ |  |
| `OuterOutputs` | ✓ |  |
| `InnerTicks` | ✓ | ✓ |
| `Separation` |  | ✓ |
<!-- /option-matrix -->

- `close_loop(plant, inner, opts...)` takes no `Ts`: the period is the inner law's, and the model's that times the `InnerTicks`, a count.
- The model it returns is a discrete plant: the outer design takes it without a `Ts`, `pid(model, rule, opts...)`, `state_feedback(model, spec, opts...)`, or `mpc<NP, NC>(model, cost, opts...)`.
- `cascade(outer, inner, opts...)` takes no `Ts` either, and its `DrivenReferences` and `InnerTicks` only with the inner law's own design: with the model `close_loop` returns, `cascade(outer, model)`, the inner law, the references driven, and the ticks come from it, and either of the two does not compile. A `Separation` takes the model, as it measures both loops, and with the inner law's own design does not compile.
- `TrackedOutputs` names the output a single-loop inner law (a PID, a PR, a lead-lag, an ADRC, a Smith predictor) reads on a plant with several. A law on the measured state takes none.

### Loop margins

<!-- option-matrix: loop_margins -->
| Option | `loop_margins` |
| --- | --- |
| `InputDelay` | ✓ |
| `OutputDelay` | ✓ |
| `MeasurementFilter` | ✓ |
<!-- /option-matrix -->

- `loop_margins(plant, res, opts...)` takes no `Ts`: the period is the law's. Give it the delays the law's design took; a law on the measured state that misses an `InputDelay` does not compile.
- `Require` is an option of the designs above (`pid` on a plant, a transfer function, an `FOPDT`, or an `Ultimate` by `AMIGO`, `lead`, `lag`, and `lead_lag` on a plant, `smith_predictor`, `state_feedback`, `adrc` on a plant, `mpc`), which return their result with its `margins` (`WithMargins`); `pid` on gains given or by `LoopShape` at an `Ultimate`, a lead-lag design from its spec, `pr`, and `adrc` without a plant refuse it at compile time.
- `loop_margins(FOPDT{…}, res, opts...)` measures a SISO law on a step test's model, its dead time and the delays among `opts` exact, the whole periods no states.

### Model inverses

<!-- option-matrix: state_feedforward output_inverse -->
| Option | `state_feedforward` | `output_inverse` |
| --- | --- | --- |
| `TrackedOutputs` |  | ✓ |
| `InputDelay` | ✓ | ✓ |
| `OperatingPoint` | ✓ | ✓ |
<!-- /option-matrix -->

### Overactuated systems

<!-- option-matrix: control_allocation -->
| Option | `control_allocation` |
| --- | --- |
| `ActuatorLimits` | ✓ |
| `AllocationCost` | ✓ |
| `QPIterations` | ✓ |
<!-- /option-matrix -->

- The first argument is the matrix from the actuators' commands to the axes' forces, a row per axis. There is no plant and no `Ts`.
- The `ActuatorLimits` are not optional: a call without them, or with an end left out, is refused.

### Estimators

<!-- option-matrix: observer kalman mhe eso rls first_order_plant_estimator parameter_estimator parameter_drift_monitor dob innovation_dob pll sogi_fll exact_differentiator encoder_tracker complementary madgwick mahony relay_test -->
| Option | `observer` | `kalman` | `mhe` | `eso` | `rls` | `first_order_plant_estimator` | `parameter_estimator` | `parameter_drift_monitor` | `dob` | `innovation_dob` | `pll` | `sogi_fll` | `exact_differentiator` | `encoder_tracker` | `complementary` | `madgwick` | `mahony` | `relay_test` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ActuatorLimits` |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |
| `DisturbanceLimits` | ✓ | ✓ | ✓ |  |  |  | ✓ |  | ✓ | ✓ |  |  |  |  |  |  |  |  |
| `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or `CustomDisturbance` | ✓ | ✓ | ✓ |  |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |
| `MeasuredDisturbance` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `InputDelay` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `OutputDelay` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `StateLimits` |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `QPIterations` |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `RecursiveArrival` |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `ParameterLimits` |  |  |  |  | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |  |  |  |
| `ParameterWalk` |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |
| `InitialEstimate` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ |  |  |  |  |  |  | ✓ |  |  |  |  |
| `InitialCovariance` | ✓ | ✓ | ✓ |  |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |
| `InnovationGate` |  |  | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |
| `InnovationDeadband` |  |  |  |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |  |  |
| `OrientationEstimate` or `ScalarEstimate` |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |  |  |  |
| `ReferenceFrame` |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ | ✓ | ✓ |  |
| `FrequencyLimits` |  |  |  |  |  |  |  |  |  |  | ✓ | ✓ |  |  |  |  |  |  |
| `ThreePhase`, `SinglePhase`, or `PositiveSequence` |  |  |  |  |  |  |  |  |  |  | ✓ |  |  |  |  |  |  |  |
| `InterpolatePosition` |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |  |  |  |  |
| `OperatingPoint` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |
| `LimitCycle` |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |
| `Timeout` |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  |  | ✓ |

- On `observer`, `kalman`, `mhe`, and `parameter_estimator`, `DisturbanceLimits` needs a model of an unmeasured disturbance.
- On `mhe`, `InitialCovariance` needs `RecursiveArrival`.
- `InnovationGate` needs `RecursiveArrival`.
<!-- /option-matrix -->

- The gain spec is the argument after the plant, never an option: a noise for `observer`, `kalman`, and `mhe`, and error poles or an `ObserverGain` for `observer`.
- `parameter_estimator` takes the function from the parameters to the plant in the plant's place, then the nominal parameters, `Ts`, and the noise. Its `InitialEstimate` is the plant's state alone or with d̂₀, and its `InitialCovariance` is on the state, the disturbances, and then the parameters. It reads where a disturbance enters from that function, so it takes every disturbance model but a `CustomDisturbance`: a `PlantDisturbance` on the G and H of the function's model is that.

A filter built from its model takes options too, in its constructor, after the model and its noise (a `FixedGainObserver`'s gain, and an `ErrorStateKalmanFilter`'s noise alone). A start left out is 0 and the identity:

<!-- option-matrix: kalman_filter extended_kalman_filter unscented_kalman_filter error_state_kalman_filter fixed_gain_observer -->
| Option | `KalmanFilter` | `ExtendedKalmanFilter` | `UnscentedKalmanFilter` | `ErrorStateKalmanFilter` | `FixedGainObserver` |
| --- | --- | --- | --- | --- | --- |
| `InitialEstimate` | ✓ | ✓ | ✓ |  | ✓ |
| `InitialCovariance` | ✓ | ✓ | ✓ | ✓ |  |
| `SigmaPoints` |  |  | ✓ |  |  |
<!-- /option-matrix -->

### Robotics

<!-- option-matrix: serial_arm_pose -->
| Option | `serial_arm_pose` |
| --- | --- |
| `LinkAttitude` | ✓ |
| `LinkLevels` | ✓ |
| `IMUMounts` | ✓ |
<!-- /option-matrix -->

- The noise is the argument after the chain, never an option: `ArmPoseNoise{.angle_walk, .angle_std, …}`, angles and lengths in fields of their own.

### Trajectories

<!-- option-matrix: trajectory cartesian_move topp jerk_limited_axis -->
| Option | `trajectory` | `cartesian_move` | `topp` | `JerkLimitedAxis` |
| --- | --- | --- | --- | --- |
| `CornerRadius` | ✓ |  |  |  |
| `Waypoints` | ✓ |  |  |  |
| `VelocityLimit` ¹ | ✓ | ✓ |  | ✓ |
| `AccelerationLimit` | ✓ | ✓ |  | ✓ |
| `DecelerationLimit` | ✓ | ✓ |  | ✓ |
| `JerkLimit` | ✓ | ✓ |  | ✓ |
| `SnapLimit` | ✓ |  |  |  |
| `Times` ¹ | ✓ |  |  |  |
| `JointLimits` |  | ✓ | ✓ |  |
| `PathSpeeds` |  |  | ✓ |  |

- ¹ At most one of `VelocityLimit` and `Times` per call.
- `CornerRadius` needs `Waypoints`, `VelocityLimit`, and `AccelerationLimit`.
- On `trajectory`, `VelocityLimit` needs `AccelerationLimit`.
- On `trajectory`, `AccelerationLimit` needs `VelocityLimit`.
- On `trajectory`, `DecelerationLimit` and `JerkLimit` each need `VelocityLimit` and `AccelerationLimit`.
- `SnapLimit` needs `JerkLimit`.
<!-- /option-matrix -->

- The move's two ends are the first two arguments, a `StartBoundary` and an `EndBoundary`. What else is given picks the move, and a set that no planner takes does not compile:

| Given | Each end holds up to | Move |
| --- | --- | --- |
| `VelocityLimit`, `AccelerationLimit` | a velocity | trapezoidal |
| and a `JerkLimit` | an acceleration | S-curve |
| and a `SnapLimit` | a velocity | S-curve, smoothed |
| `Times`, the end's alone | five derivatives, the same at both ends | polynomial of order 1, 3, 5, 7, 9, or 11 |
| `Waypoints`, a `VelocityLimit`, and an `AccelerationLimit`, with or without a `JerkLimit` | a position alone, at rest | straight lines, whose corners a `CornerRadius` rounds |
| `Waypoints`, and `Times` for each and the end | a velocity, or an acceleration too, the same at both ends | cubic or quintic spline |

- A limit left out would be no limit at all, so the ones above it need it.
- `design::cartesian_move` needs the tool's `VelocityLimit`, `AccelerationLimit`, and `JerkLimit`, each a number along the path, and the `JointLimits`. `design::topp` needs the `JointLimits`.
- `JerkLimitedAxis{kTs, gains, opts...}` has no design call. It needs a `VelocityLimit`, an `AccelerationLimit`, and a `JerkLimit`, each a number, and `set_limits(opts...)` takes any of its limits.
- An entry is a number for one axis, or a `ColVec` for several. A limit that is a number is then along the line, and one that is a `ColVec` holds each axis.
- Under limits, a derivative left out at an end is 0. A `StartBoundary{ref}` of the state commanded last gives as many as the move holds.

### Motor control

<!-- option-matrix: foc -->
| Option | `foc` |
| --- | --- |
| `SetpointWeights` | ✓ |
<!-- /option-matrix -->

- `foc` takes the motor's model, `Ts`, and its `{.bandwidth}`. The longest voltage is no option of it but an argument of the tick, as the bus moves.

### Nonlinear models

<!-- option-matrix: linearize trim -->
| Option | `linearize` | `trim` |
| --- | --- | --- |
| `TrackedOutputs` |  | ✓ |
| `OperatingPoint` | ✓ | ✓ |
| `JacobianStep` | ✓ | ✓ |
| `RestTolerance` | ✓ | ✓ |
| `FixedStates` |  | ✓ |
| `FixedInputs` |  | ✓ |
| `StateDerivative` |  | ✓ |
<!-- /option-matrix -->

- The model is positional, `fn(f, [h,] opts...)`, a continuous `Dynamics` f and a `Measurement` h; there is no `Ts` and no discrete form.
- The `OperatingPoint{.x, .u, .y}` is where: left out, the origin, its sizes from the model's parameter types; a generic model, whose call names no sizes, takes them from the point.
- `trim` is square: the states held (`FixedStates`), the inputs held (`FixedInputs`), and the outputs held at the point's `.y` (every output with a `.y`, or a `TrackedOutputs`) number the model's inputs, or it does not compile.
- `RestTolerance{.drift, .output}` is how much drift is rest and how far an output may be from 0 or its target, absolute, one entry per state and per output, each field left out 0: the rounding bound of ẋ's terms alone. Give `linearize` the one `trim` took.

### Sampled simulations

<!-- option-matrix: simulate_sampled -->
| Option | `simulate_sampled` |
| --- | --- |
| `InputDelay` | ✓ |
| `OperatingPoint` | ✓ |
| `LogStride` | ✓ |
| `TickJitter` | ✓ |
<!-- /option-matrix -->

- `simulate_lti_siso`, `simulate_multirate`, `simulate_two_rate`, and `simulate_two_rate_lti`, in `damp::sim`, take the same options, after the time span. The `InputDelay` is the plant's: what the law's design models is its own. The `OperatingPoint`'s `.u` is the input the plant holds until the first command arrives, 0 left out: pass the point the law's design took.

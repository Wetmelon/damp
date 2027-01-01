# Design calls

This page holds what no single header does: the shape every `design::` call shares, the option matrices, and one line per design. Each design's inputs, refusals, result, and runtime are in its header's Doxygen, which [REFERENCE.md](../REFERENCE.md) indexes.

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
  - [The designs](#the-designs)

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
- A design with no plant whose spec comes first, before `Ts`, takes its one spec type in bare braces, its scalar from `Ts`: `design::innovation_dob({.bandwidth = 50.0}, kTs)`, and so `adrc`, `pr`, `lead_lag`, `smc`, `esc`, `repetitive`, and the other `fn(spec, kTs, opts...)` rows below.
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
| `IMUMounts` | ✓ |
<!-- /option-matrix -->

- The noise is the argument after the chain, never an option: `ArmPoseNoise{.angle_walk, .angle_std, …}`, angles and lengths in fields of their own.

### Trajectories

<!-- option-matrix: trajectory cartesian_move topp jerk_limited_axis -->
| Option | `trajectory` | `cartesian_move` | `topp` | `JerkLimitedAxis` |
| --- | --- | --- | --- | --- |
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
- `Waypoints` needs `Times`.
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
| `Waypoints`, and `Times` for each and the end | a velocity, or an acceleration too, the same at both ends | cubic or quintic spline |

- A limit left out would be no limit at all, so the ones above it need it.
- `design::cartesian_move` needs the tool's `VelocityLimit`, `AccelerationLimit`, and `JerkLimit`, each a number along the path, and the `JointLimits`. `design::topp` needs the `JointLimits`.
- `JerkLimitedAxis{kTs, gains, opts...}` has no design call. It needs a `VelocityLimit`, an `AccelerationLimit`, and a `JerkLimit`, each a number, and `set_limits(opts...)` takes any of its limits.
- An entry is a number for one axis, or a `ColVec` for several. A limit that is a number is then along the line, and one that is a `ColVec` holds each axis.
- Under limits, a derivative left out at an end is 0. A `StartBoundary{ref}` of the state commanded last gives as many as the move holds.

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

## The designs

Each design links to its section of [REFERENCE.md](../REFERENCE.md), and its header's Doxygen documents the call, the result, and the runtime.

| Design | Call | Runtime | Header |
| --- | --- | --- | --- |
| [`design::pid`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `pid(model, kTs, rule, opts...)`, `pid(discrete_plant, rule, opts...)`, `pid(gains, kTs, opts...)` | `PIDController` (`PController`, `PIController`, `PDController`) | [design/pid_design.hpp](../inc/damp/design/pid_design.hpp), [controllers/pid.hpp](../inc/damp/controllers/pid.hpp) |
| [`design::pr`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `pr(spec, kTs, opts...)` | `PRController` | [controllers/pr.hpp](../inc/damp/controllers/pr.hpp) |
| [`design::lead`, `lag`, `lead_lag`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `lead(plant, kTs, LeadSpec{…}, opts...)`, `lead(discrete_plant, LeadSpec{…}, opts...)`, `lead(spec, kTs, opts...)`, `lead_lag(gains, kTs, opts...)` | `LeadLagController` | [controllers/lead_lag.hpp](../inc/damp/controllers/lead_lag.hpp) |
| [`design::repetitive`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `repetitive<MaxPeriod>(spec, kTs, opts...)` | `RepetitiveController` | [controllers/repetitive.hpp](../inc/damp/controllers/repetitive.hpp) |
| [`design::smc`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `smc(gains, kTs, opts...)` | `SMCController` | [controllers/smc.hpp](../inc/damp/controllers/smc.hpp) |
| [`design::stsmc`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `stsmc(spec, kTs, opts...)`, `stsmc(gains, kTs, opts...)` | `STSMCController` | [controllers/stsmc.hpp](../inc/damp/controllers/stsmc.hpp) |
| [`design::adrc`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `adrc(plant, kTs, ADRCSpec{…}, opts...)`, `adrc<NX>(spec, kTs, opts...)` | `ADRC` (`StateFeedback`) | [controllers/adrc.hpp](../inc/damp/controllers/adrc.hpp) |
| [`design::esc`, `esc_mppt`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `esc(spec, kTs, opts...)` | `ExtremumSeekingController` | [controllers/esc.hpp](../inc/damp/controllers/esc.hpp) |
| [`design::smith_predictor`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `smith_predictor(model, kTs, InputDelay<N>{θ}, primary, opts...)` | `SmithPredictor` | [controllers/smith_predictor.hpp](../inc/damp/controllers/smith_predictor.hpp) |
| [`design::prefilter`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `prefilter(law, filter)` | `Prefilter` | [controllers/prefilter.hpp](../inc/damp/controllers/prefilter.hpp) |
| [`design::per_channel`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `per_channel(part, part, ...)`, in place of the filter, the `ActuatorCurve`, or the `DeadZone` on a law with several channels | `PerChannel`, of filters | [controllers/per_channel.hpp](../inc/damp/controllers/per_channel.hpp) |
| [`design::series`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `series(law, filter, opts...)` | `Series` | [controllers/series.hpp](../inc/damp/controllers/series.hpp) |
| [`design::augment`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `augment(law, terms..., opts...)` | `Sum` | [controllers/sum.hpp](../inc/damp/controllers/sum.hpp) |
| [`design::feedforward`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `feedforward(law, ff, opts...)`, `feedforward(law, Matrix{…}, opts...)` | `Sum`, `Feedforward` | [controllers/sum.hpp](../inc/damp/controllers/sum.hpp) |
| [`design::actuator_map`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `actuator_map(law, opts...)` | `ActuatorMap` | [controllers/actuator_map.hpp](../inc/damp/controllers/actuator_map.hpp) |
| [`design::adaptive`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `adaptive(plant, design_at)` | `Adaptive` | [controllers/adaptive.hpp](../inc/damp/controllers/adaptive.hpp) |
| [`design::cascade`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `cascade(outer, inner, opts...)` | `Cascade` | [controllers/cascade.hpp](../inc/damp/controllers/cascade.hpp) |
| [`design::state_feedback`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `state_feedback(plant, kTs, spec, opts...)` | `StateFeedback` (`LQR`, `LQI`, `LQG`, `LQGI`) | [controllers/state_feedback.hpp](../inc/damp/controllers/state_feedback.hpp), [controllers/state_feedback_runtime.hpp](../inc/damp/controllers/state_feedback_runtime.hpp) |
| [`design::mpc`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `mpc<NP, NC>(plant, kTs, cost, opts...)` | `MPC` | [controllers/mpc.hpp](../inc/damp/controllers/mpc.hpp) |
| [`design::close_loop`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `close_loop(plant, inner, opts...)` | none: a `ClosedLoopModel`, the plant of an outer design | [design/close_loop.hpp](../inc/damp/design/close_loop.hpp) |
| [`design::loop_margins`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `loop_margins(plant, res, opts...)` | none: a `LoopMarginsResult`, the margins at each plant input | [design/margins.hpp](../inc/damp/design/margins.hpp) |
| [`design::state_feedforward`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `state_feedforward(plant, kTs, opts...)` | `StateFeedforward` | [design/model_inverse.hpp](../inc/damp/design/model_inverse.hpp) |
| [`design::output_inverse`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `output_inverse<NP>(plant, kTs, opts...)` | `OutputInverse` | [design/model_inverse.hpp](../inc/damp/design/model_inverse.hpp) |
| [`design::observer`](../REFERENCE.md#observers--estimators) | `observer(plant, kTs, spec, opts...)` | `FixedGainObserver`; with a noise also `KalmanFilter` (`Law<kRes, T>::Recursive`) | [estimation/observer.hpp](../inc/damp/estimation/observer.hpp), [estimation/fixed_gain_observer.hpp](../inc/damp/estimation/fixed_gain_observer.hpp) |
| [`design::kalman`](../REFERENCE.md#observers--estimators) | `kalman(plant, kTs, noise, opts...)` | `FixedGainObserver`, `KalmanFilter` | [estimation/kalman.hpp](../inc/damp/estimation/kalman.hpp) |
| [`design::mhe`](../REFERENCE.md#observers--estimators) | `mhe<NH>(plant, kTs, noise, opts...)` | `MHE` | [estimation/mhe.hpp](../inc/damp/estimation/mhe.hpp) |
| [`design::eso`](../REFERENCE.md#observers--estimators) | `eso(plant, kTs, ESOSpec{…})`, `eso<NX>(spec, kTs)` | `ESO` | [estimation/eso.hpp](../inc/damp/estimation/eso.hpp) |
| [`design::rls`](../REFERENCE.md#observers--estimators) | `rls<NP>(gains, kTs, opts...)` | `RLS` | [identification/rls.hpp](../inc/damp/identification/rls.hpp) |
| [`design::first_order_plant_estimator`](../REFERENCE.md#observers--estimators) | `first_order_plant_estimator(spec, kTs, opts...)` | `FirstOrderPlantEstimator` | [identification/parameter_estimation.hpp](../inc/damp/identification/parameter_estimation.hpp) |
| [`design::parameter_estimator`](../REFERENCE.md#observers--estimators) | `parameter_estimator(model, nominal, kTs, noise, opts...)` | `PlantParameterEstimator` | [identification/parameter_estimator.hpp](../inc/damp/identification/parameter_estimator.hpp) |
| [`design::dob`](../REFERENCE.md#observers--estimators) | `dob<NQ>(plant, kTs, spec, opts...)` | `DOB` | [estimation/dob.hpp](../inc/damp/estimation/dob.hpp) |
| [`design::innovation_dob`](../REFERENCE.md#observers--estimators) | `innovation_dob(spec, kTs, opts...)` | `InnovationDOB` | [estimation/dob.hpp](../inc/damp/estimation/dob.hpp) |
| [`design::pll`](../REFERENCE.md#filters--signal-conditioning) | `pll(spec, kTs, opts...)` | `SinglePhasePLL`, `ThreePhasePLL`, `DSOGIPLL` | [filters/pll.hpp](../inc/damp/filters/pll.hpp) |
| [`design::sogi_fll`](../REFERENCE.md#filters--signal-conditioning) | `sogi_fll(spec, kTs, opts...)` | `SOGIFLL` | [filters/sogi.hpp](../inc/damp/filters/sogi.hpp) |
| [`design::exact_differentiator`](../REFERENCE.md#filters--signal-conditioning) | `exact_differentiator(spec, kTs)` | `ExactDifferentiator` | [filters/differentiator.hpp](../inc/damp/filters/differentiator.hpp) |
| [`design::encoder_tracker`](../REFERENCE.md#embedded-helpers-controls-adjacent-utilities) | `encoder_tracker(spec, kTs, opts...)` | `EncoderTracker` | [encoder/tracker.hpp](../inc/damp/encoder/tracker.hpp) |
| [`design::relay_test`](../REFERENCE.md#observers--estimators) | `relay_test(spec, kTs, opts...)` | `RelayAutotuner` | [identification/relay_autotune.hpp](../inc/damp/identification/relay_autotune.hpp) |
| [`design::frequency_response_estimator`](../REFERENCE.md#observers--estimators) | `frequency_response_estimator(stepped_sine_spec, kTs)`, `frequency_response_estimator(multi_sine_spec, kTs)` | `FrequencyResponseEstimator` | [identification/frequency_response.hpp](../inc/damp/identification/frequency_response.hpp) |
| [`design::linearize`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `linearize(f, h, opts...)`, `linearize(f, opts...)` (y = x) | none: the result is itself the plant of `state_feedback`, `observer`, and `kalman`, whose laws then run about its point in absolute units | [design/linearization.hpp](../inc/damp/design/linearization.hpp) |
| [`design::trim`](../REFERENCE.md#design-time-synthesis-not-pwm-rate) | `trim(f, h, opts...)`, `trim(f, opts...)` | none: its `operating_point` is the point `linearize` takes | [design/trim.hpp](../inc/damp/design/trim.hpp) |
| [`design::eskf_imu`, `eskf_marg`](../REFERENCE.md#observers--estimators) | `eskf_imu(noise)`, `eskf_marg(noise)` | `ErrorStateKalmanFilter`, `ESKFOrientationFilter` | [estimation/eskf.hpp](../inc/damp/estimation/eskf.hpp), [estimation/sensor_fusion.hpp](../inc/damp/estimation/sensor_fusion.hpp) |
| [`design::ins_eskf`](../REFERENCE.md#observers--estimators) | `ins_eskf(noise)` | `INSNavigator` | [estimation/ins_eskf.hpp](../inc/damp/estimation/ins_eskf.hpp) |
| [`design::complementary`, `madgwick`, `mahony`](../REFERENCE.md#observers--estimators) | `complementary(spec, opts...)`, `madgwick(spec, opts...)`, `mahony(gains, opts...)` | `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter` | [estimation/sensor_fusion.hpp](../inc/damp/estimation/sensor_fusion.hpp) |
| [`design::serial_arm_pose`](../REFERENCE.md#robot-kinematics-motion-pack-opt-in) | `serial_arm_pose(chain, noise, opts...)` | `kinematics::SerialArmPoseFilter` | [kinematics/serial_arm_pose.hpp](../inc/damp/kinematics/serial_arm_pose.hpp) |
| `design::serial_arm`, `arm_spherical_wrist`, `scara_arm` | `serial_arm(chain)`, `arm_spherical_wrist(links)`, `scara_arm(links)` | `kinematics::SerialArm` | [kinematics/serial_arm.hpp](../inc/damp/kinematics/serial_arm.hpp), [kinematics/scara.hpp](../inc/damp/kinematics/scara.hpp) |
| `design::five_bar`, `rotary_delta`, `linear_delta`, `stewart`, `stewart_symmetric` | `fn(geometry)` | `kinematics::FiveBar`, `RotaryDelta`, `LinearDelta`, `StewartPlatform` | [kinematics/five_bar.hpp](../inc/damp/kinematics/five_bar.hpp), [kinematics/delta.hpp](../inc/damp/kinematics/delta.hpp), [kinematics/stewart.hpp](../inc/damp/kinematics/stewart.hpp) |
| `design::trajectory` | `trajectory(StartBoundary{…}, EndBoundary{…}, opts...)` | `trajectory::Trajectory` | [trajectory/trajectory_design.hpp](../inc/damp/trajectory/trajectory_design.hpp) |
| `design::cartesian_move`, `topp` | `cartesian_move<NGrid>(path, ik, length, opts...)`, `topp<NGrid>(path, ik, length, opts...)` | `trajectory::Trajectory` | [trajectory/cartesian_move.hpp](../inc/damp/trajectory/cartesian_move.hpp), [trajectory/topp.hpp](../inc/damp/trajectory/topp.hpp) |
| `design::input_shaper` | `input_shaper(mode, Ts, shaper)` | `trajectory::InputShaper`, its `Law` | [trajectory/input_shaper.hpp](../inc/damp/trajectory/input_shaper.hpp) |

- The EKF and the UKF have no design call, because the model is the design: `ExtendedKalmanFilter{model, kTs, {.Q = Qc}, opts...}` and `UnscentedKalmanFilter{model, kTs, {.Q = Qc}, opts...}`, with [their options](#estimators) ([estimation/ekf.hpp](../inc/damp/estimation/ekf.hpp), [estimation/ukf.hpp](../inc/damp/estimation/ukf.hpp)).
- [matlab.hpp](../inc/damp/matlab.hpp) lists the `matlab::` aliases, host only, and the design each one calls.

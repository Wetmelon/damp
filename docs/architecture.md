# Architecture

How Damp's public API is shaped: the design calls, the ticks, the limits, the errors, delays, the noise, and the three spellings of a deployed law. [AGENTS.md](../AGENTS.md) holds the rules a change must keep, and this page is the context for them. Each design's own detail is in its header's Doxygen, indexed by [REFERENCE.md](../REFERENCE.md), the option matrices are in [design_calls.md](design_calls.md), and the runtimes' internal layout (one shape value per family, and the parts a runtime composes) is in [design/runtime_shapes.md](design/runtime_shapes.md).

- [Architecture](#architecture)
  - [Design to deploy](#design-to-deploy)
    - [A design call, step by step](#a-design-call-step-by-step)
  - [Core and domain packs](#core-and-domain-packs)
  - [Vocabulary](#vocabulary)
  - [Design calls](#design-calls)
    - [Positional arguments](#positional-arguments)
    - [The trailing pack](#the-trailing-pack)
    - [Options, not costs](#options-not-costs)
    - [The reference and the target](#the-reference-and-the-target)
    - [Which law the options pick](#which-law-the-options-pick)
    - [The PID's call](#the-pids-call)
    - [How an option is spelled](#how-an-option-is-spelled)
    - [Why a pack](#why-a-pack)
  - [Delays](#delays)
  - [Noise](#noise)
  - [Ticks](#ticks)
    - [The forms of an LQ law's and an MPC's tick](#the-forms-of-an-lq-laws-and-an-mpcs-tick)
    - [Handing over](#handing-over)
  - [Limits](#limits)
    - [Reading and setting them](#reading-and-setting-them)
    - [The limits structs](#the-limits-structs)
    - [The clamp and the law's memory](#the-clamp-and-the-laws-memory)
    - [Move limits](#move-limits)
    - [State and output limits](#state-and-output-limits)
  - [Operating point](#operating-point)
    - [The frames](#the-frames)
    - [Why each difference is formed once](#why-each-difference-is-formed-once)
    - [The test](#the-test)
    - [Moving the point](#moving-the-point)
    - [A point that is not at rest](#a-point-that-is-not-at-rest)
  - [Closed inner loops](#closed-inner-loops)
  - [Errors](#errors)
  - [The three spellings of a law](#the-three-spellings-of-a-law)

## Design to deploy

Every law climbs the same ladder, with the same objects at design time and on the target:

```text
design::fn(...)  →  Result { gains, success, .as<U>() }  →  Runtime.tick(...)
```

- `damp::design::` holds the heavy synthesis, run at compile time or at start-up, never at the PWM rate.
- A result carries `.as<U>()`, `success`, a `DesignStatus`, and an `explicit operator bool()`.
- Plant builders and the host simulation are not this ladder.

### A design call, step by step

One `design::state_feedback(plant, kTs, spec, opts...)` call, from the call site to the tick. Every LQ design takes this path. The other families share the first three stages (the spec slot, the option checks, reading options by kind) and the last three (`Law`, `law_family`, the runtime). The stages outlined in red refuse a call at compile time.

```mermaid
flowchart TD
    subgraph design["Design time: at compile time or start-up"]
        call["design::state_feedback(plant, kTs, spec, opts...)"] --> slot
        slot["Spec slot<br/>state_feedback_spec_of · spec_set&lt;kind::GainSpec, kind::BrysonWeights&gt;"]
        slot --> checks["Option checks<br/>state_feedback_design_of · option_set::check"]
        checks --> read["Options read by kind<br/>state_feedback_counted · option&lt;kind::X&gt;(fallback, opts...)"]
        read --> model["Model, sampled once<br/>designed → sampled_model: ZOH and the delay states"]
        model --> parts["Filter, gain, and target<br/>filter_design · gain_design · target_design"]
        parts --> res["StateFeedbackResult&lt;Shape, T, Observer&gt;"]
    end
    subgraph deploy["On the target"]
        law["Law&lt;kRes, T&gt; · ::Tunable · ::Dense<br/>runtime_t&lt;decltype(res), T&gt;"] --> family
        family["law_family&lt;StateFeedbackResult&lt;…&gt;&gt;<br/>constant · tunable · dense"]
        family --> runtime["StateFeedback&lt;S, Est, T, Store&gt;<br/>LQR · LQI · LQG · LQGI"]
        runtime --> core["StateFeedbackCore&lt;S, Est, T, Store&gt;<br/>LqIntegrators · LqDemand · the handover fade"]
        core --> tick["time_update · update · control_at → command → record"]
    end
    res --> law
    classDef refuses stroke:#c81d12,stroke-width:2px
    class slot,checks,law,runtime refuses
```

| Stage | Where | What it does | Refuses, or reports |
| --- | --- | --- | --- |
| The call | `design::state_feedback`, two overloads (`controllers/state_feedback.hpp`) | Without `Ts`, designs in the plant's own domain (`Domain::plant`); with `Ts`, samples a continuous plant (`Domain::sampled`). The spec defaults to `detail::Unspelled`. | |
| Spec slot | `detail::state_feedback_spec_of`, `state_feedback_spec = spec_set<kind::GainSpec, kind::BrysonWeights>` | Sizes an `LQRCost` to the plant (`lq_cost_size`), forms one from `BrysonWeights` (`bryson_cost`), or passes `Poles`, `JordanPoles`, or a `Gain` on as the gain spec. | An argument of no listed kind, bare braces included; a cost of the wrong size. |
| Option checks | `detail::state_feedback_design_of`, `state_feedback_options = option_set<…>` | Checks the pack as a set, then against the model: `check_delays`, `check_disturbance`, `check_point`, `check_integrated`, `check_held_outputs`, `gain_spec_sized`, and `filter_spec_sized`. | A spec given again among the options, a number, a kind not listed (`refuse_option` names it), a kind given twice, two of a `one_of` group, an option without one that it `needs`, a size that does not fit. A refused call returns an empty result after its `static_assert`, so a misuse prints one error. |
| Options read by kind | `detail::state_feedback_counted` | Finds each option by its kind, `option<kind::X>(fallback, opts...)` and `the<kind::X>(opts...)`, so the pack's order does not matter. Counts `NI`, `NDU`, and `NC`, collects one `detail::StateFeedbackLimits`, and turns an `IntegralAction` into `Integrators`. | `bad_index_lists` for an integrated output out of range or listed twice. |
| Model | `detail::designed` → `sampled_model` (`design/detail/sampled_model.hpp`) | Samples the plant at `Ts` with a zero-order hold (`discretize`) and appends the delay states, once: the law, the filter, and the target use the same model. | `invalid_sample_time`; `not_converged` for a model that overflows within one period. |
| Filter | `designed_filter` → `filter_design<D>` (`estimation/observer.hpp`), `with_measured_inputs`, `with_operating_point`, `with_start` | The Kalman gain (a continuous `KalmanNoise::Q` integrated over the period), the gain placed at `ObserverPoles`, or the `ObserverGain` given. `designed` then forms the `LQShape` from the counts and names `Result` before computing anything else. | The filter's status. |
| Gain | `gain_design` → `law_design` (`discrete_lqr` → `solve_dare`, `design/detail/riccati_design.hpp`), `delayed_law_design`, or `placed_or_given_law_design` (`controllers/detail/placed_design.hpp`); then `with_limits` | The LQ gain on the sampled model with the integrators; `continuous_lqr` for a continuous plant with no `Ts` and no integrators; or the gain placed or given. Installs the limits, the tracking time, and a `Handover`'s fade time. | The solver's status, `singular` for R + BᵀSB not positive definite, `invalid_parameter` for limits that are not a box. |
| Target and point | `designed_target` → `target_design` (`design/detail/target_design.hpp`) or `measured_target`, `integrators_share`, `target_at_point` | The steady-state target for y_ref and d, the integrators' share of the feedforward, and the offset that makes the target absolute about a point. | The target's status, then `invalid_parameter` for a point that is not finite; `model_status` refuses a linearization not at rest (`not_at_rest`). |
| Result | `StateFeedbackResult<Shape, T, Observer>` (`controllers/state_feedback_types.hpp`) | The design's outputs, then its parts (each empty where the options leave it out), then the runtime's starting limits, a `detail::StateFeedbackLimits` on the limits' sizes alone (`LQShape{.nx = 2, .nu = 1}` for an LQR on two states). Its shape names the filter's disturbance states (`LQShape::nd`), which it checks against `Observer`'s. `.as<U>()` converts it member by member (`detail::convert`). | `status`, the first failure. |
| `Law` | `law.hpp`, `detail::law_family` registered in `controllers/state_feedback_runtime.hpp` | `Law<kRes, T>` runs `StateFeedback` on `LqStore<Res, T, Storage::constants>`, `::Tunable` on `LqStore<Res, T, Storage::members>`, and `::Dense` on `held_gains_t<S.nc>`. | A failed or continuous `constexpr` design, where the `Law` is declared; a design made at start-up has no `Law` (`detail::StartUpLaw`) and deploys as `::Dense`. |
| Runtime | `StateFeedback<S, Est, T, Store>`, its guides, and `detail::StateFeedbackCore` | Deduces everything from the result. The core holds the gain, the filter, the target, and the point, and composes its parts; `detail::TickForms` gives the tick forms. | `LQR`, `LQI`, `LQG`, and `LQGI` refuse another kind's design (`lq_design_of`); constructing from a failed design under constant evaluation (`refuse_failed_design`). |
| Tick | `controllers/detail/state_feedback_core.hpp` | `time_update` (the integrators integrate, the filter predicts), `update(m)`, then `control_at`: the law u = u_a − K·z, the limit on a state's reference (`LqDemand::command`), the handover's mismatch, the move clamp, the actuator clamp, and the record of the input applied (`emit`). | `valid()`: a refused design commands 0. |

## Core and domain packs

A header's folder says whether a user has to ask for it.

- **The core** is every folder that `control.hpp` draws on. `control.hpp` exports each public header in them, and their names are in `damp::` and `damp::design::`.
- **A domain pack** serves one field, and nothing in it is in `control.hpp`, so a firmware that does not include it pays no compile time for it. There are three: the motion pack, `damp/motion_pack.hpp`, in the folders `trajectory/` and `kinematics/`, the power pack, `damp/power_pack.hpp`, in `power/` and `thermal/`, and the motor pack, `damp/motor_pack.hpp`, in `motor/`.
- **The host side** (`analysis/`, `simulation/`, `matlab.hpp`) comes with `workbench.hpp`.

A pack keeps to one layout:

- A folder, its include path, and its namespace have one name: `damp/trajectory/trajectory_player.hpp`, `damp::trajectory`. The runtimes and the types are there, and the internals in its `detail`.
- The design calls, their results, options, and specs are in `damp::design::`, as the core's are. They take the same slots and options, and their results deploy the same way.
- A pack calls down into the core, never the other way. `tools/detail_namespace_check.py` holds its layer.
- A generic model or method is core even when a pack asked for it first: the friction models are in `systems/`. An estimator for one field, such as the arm-pose filter, is in its pack.
- A type that the core also uses stays in `damp::`, even when its header is in a pack's folder: `Pose` and `TrajectoryState`.

## Vocabulary

- The matrices are `Matrix`, `ColVec`, `RowVec`, and their views. `matrix.hpp` is the type: it includes `block`, `colvec`, `concat`, `const_matrix`, `core`, `matrix_traits`, `pattern_matrix`, `rowvec`, and `views`, in any order. The linear algebra is in `linalg.hpp`, which includes `matrix.hpp` and the modules `decomposition`, `eigen`, `functions`, `generalized_eigen`, `solve`, and `svd`; a header includes the module it calls.
- A plant is a `StateSpace`.
- The geometry types are `DCM`, `Quaternion`, and `Euler`: `EulerZYX` is aerospace yaw-pitch-roll, and `EulerXYZ` robotics roll-pitch-yaw.

## Design calls

### Positional arguments

- What every call needs is positional: the plant, `Ts` for a continuous one, and the spec.
- The spec after a plant (and `Ts`) names its type, one of the kinds its slot takes, with no default; bare braces do not compile, and the refusal names the kinds.
  - Each design lists its slot's kinds once, `using fn_spec = spec_set<kind::…>;`, beside its `option_set`, and bare braces reach the slot as `detail::Unspelled`, its default, which the check refuses.
  - A design with no plant whose spec comes first, before `Ts` (`innovation_dob`, `adrc`, `pr`, `lead_lag`, `smc`, `esc`, `repetitive`, …), takes its one spec type in bare braces, its scalar from `Ts`: `design::innovation_dob({.bandwidth = 50.0}, kTs)`.
  - A design with no form without `Ts` has an overload that refuses a call without it, through `detail::refuse_without_ts`, so that the compiler says what is missing in place of `no matching function`.
- `state_feedback`'s spec is `LQRCost{.Q, .R, .N}`, the cost of the LQ gain, `Poles{…}` for the gain placed there (`JordanPoles{.blocks, .objective, .objective_weight}` with the Jordan structure and the objective given), or `Gain{.K}` for one given.
- A filter design's spec is its gain's, `observer(plant, kTs, spec)`:
  - `KalmanNoise{.Q, .R}` is a noise, and gives the Kalman gain.
  - `kalman(plant, kTs, noise)` is the same call, and `mhe` takes the noise too.
  - `ObserverPoles{p, …}` are the error poles, `ObserverJordanPoles{.blocks, …}` the same with the structure given.
  - `ObserverGain{.M}` is a gain given.
- `mpc`'s spec is its cost, `MPCCost{.Qy, .Rdu, .Ru}`, each weight left out its default, or `BrysonWeights{.y_max, .u_max, .du_max}`, the weights from tolerances.
  - It is the type `state_feedback` takes, of a kind of its own that both slots list. A list left out weighs nothing on either. Each design refuses the list its cost has no weight for: `.x_max` on `mpc`, and `.du_max` on `state_feedback`.
- A spec takes its sizes and scalar from its fields, and the design converts the scalar to the plant's, as it converts an option's.
- A filter's result is one template, `ObserverResult<S, T, Spec, Init>`, its sizes one `ObserverShape`, the spec's kind in its type, and `Init` the start its options give (`InitialEstimate`, `InitialCovariance`).
  - `KalmanResult` is the Kalman kind.
  - It is the only kind with Q, R, and P, and with a `Law<kRes, T>::Recursive`.
- An MPC's result is `MPCResult<Law, Estimator, Target>`: its QP `MPCArtifacts<S, T>` carries the law's sizes as one `MPCShape`, which `MPC<S, T, Estimator, Solver>` takes too, and its limits are stored in a `detail::MPCLimits` on the limits' sizes alone (`MPCShape{.nu = 1, .nyc = 1}`).
- An MHE's result is `MHEResult<S, T>`, its sizes one `MHEShape`, which `MHE<S, T, Solver>` takes too, and its limits are stored in a `detail::MHELimits` on the limits' sizes alone (`MHEShape{.nxc = 1}`).
- A design on a plant has two overloads, `fn(sys, …, opts...)` and `fn(plant, Ts, …, opts...)`.

### The trailing pack

- The rest is a trailing pack, recognized by type.
- A runtime that is built from its model, since the model is the design, takes options in its constructor by the same rules: an EKF's or a UKF's start and sigma points, and the start of a `KalmanFilter` or a `FixedGainObserver` built from a model. Its list is `<runtime>_options`, beside the designs'.
- The option types are in `design/options.hpp`: `KalmanNoise`, `ObserverPoles`, `ObserverGain`, `InputDelay`, `OutputDelay`, `IntegralAction`, `TrackedOutputs`, `ActuatorLimits`, `ActuatorRateLimits`, `OutputLimits`, `StateLimits`, `CoupledLimits`, `DARECost`, `InvariantSet`, `TerminalCost`, `QPIterations`, a disturbance model, `MeasuredDisturbance`, `DisturbancePreview`, `Handover`, an RLS's `ParameterLimits` and `InitialEstimate`, a parameter estimator's `ParameterWalk`, and others.
- A call takes at most one option of each kind, in any order, and refuses anything else at compile time.
- A design lists the kinds it takes once in its header, `using fn_options = option_set<kind::…>;`.
  - Kinds that exclude each other are a group on the list, `one_of<kind::…>`: a call gives one of them at most, and each pair has its own refusal (two filter specs).
  - A kind that needs others is listed with them, `needs<kind::OutputDelay, one_filter>`: a call that gives it gives one of each, of a group any one, and each relation has its own refusal, which says why (`detail::refuse_unmet`). A rule on a field, on the plant, or on the call's form is a check of the design's own.
  - Its call checks that list, and its refusal names it.
  - `tests/test_option_table.cpp` pins it.
  - `make` checks the matrices of [design_calls.md](design_calls.md) against it, with what an option needs under them, and `make option-table` rewrites them. The site's call builder reads it too.

### Options, not costs

What the gain does not depend on is an option, not part of the cost.

- The limits on u and on its rate (per second) are `ActuatorLimits{.lower, .upper}` and `ActuatorRateLimits{.lower, .upper}` in both families.
  - An LQ law clamps its command and its move.
  - An MPC's QP carries rows for each, and the Δu rows only with an `ActuatorRateLimits`.
- `StateLimits` keeps a state inside a range on every design that can. An LQ design clamps the state's reference, needs `.outer`, the terms that ask for the state, and takes one state. An MPC and an MHE hold the state itself, with a `.softness`, and refuse `.outer`.
- An MPC's output and state limits are `OutputLimits{.outputs, .lower, .upper}` and `StateLimits{.states, .lower, .upper}`, and its limits on combinations of signals are `CoupledLimits{.Eu, .Edu, .Ey, .lower, .upper}`, one per row.
- An MPC's terminal ingredient is an `InvariantSet` or a `TerminalCost{.Qy}`.
  - With none, it is the DARE terminal cost, which `DARECost` spells.
  - The unconstrained loop is certified Schur stable whichever it is.
- An MPC's QP budget is a `QPIterations`.
- An MPC's input target is the runtime's, `set_input_target`; otherwise Ru is measured from the target's input.
- An option carries its own numbers, so the cost is the same with or without it:
  - `IntegralAction{.Q, .outputs, .paired_inputs}` carries the integrators' cost, the outputs they integrate, and the input each one holds against. How much of `u` they may supply is an `IntegralLimits`, how they unwind an `AntiWindup`, and the share of y_ref they leave to the feedforward a `SetpointWeights`, each the option a PID takes for the same thing.
  - `KalmanNoise{.Q, .R}` carries the noise, Kalman's letters for the covariances: `.Q` the process noise's, a density on a continuous plant (the design integrates it over the period), and `.R` each sample's readings', a variance with no Ts scaling (`damp::reading_variance` from a noise density). The two are different kinds of number on a continuous plant: [Noise](#noise) gives the reasons. Both are required: no value stands for one left out.
  - A disturbance model carries d's random walk, `.walk`, which a Kalman filter reads, so the same noise passes to a design with a disturbance model or without one.
  - `InputDelay<N>{θ}` and `OutputDelay<M>{θ}` carry the delays.
  - `MeasurementFilter{kLpf}` carries the filter on a SISO law's reading, by its own design result, so that its cutoff is written once.

### The reference and the target

- Both families hold y_ref through one target, the design's `res.target`.
- The target holds the outputs a `TrackedOutputs` lists, y_ref in that order.
- An `IntegralAction` and a disturbance model beside it act on those outputs: every one, or the ones each lists in its own `.outputs`.
  - Given both, each lists its own and no output is in both. An output neither lists is tracked in feedforward alone.
  - d̂ moves the target to hold the modelled and the integrated outputs, so it reaches the integrators as no error and the loop's poles are the filter's and the LQI's.
  - The counts are checked at compile time. The indices are values, so one that is not tracked or that both list is `DesignStatus::bad_index_lists`.
- Without a `TrackedOutputs`, the tracked outputs are the ones the `IntegralAction` or the disturbance model lists, every output where it lists none. With both, every output is tracked, in y's order.
- The target is feedforward: u = u* − K·(x − x*). Integrators and a disturbance model add to it and take out what the model misses.
- A `SetpointWeights{.b}` beside an `IntegralAction` scales the feedforward, 1 by default. It is folded into the target's map at design time. At 0 the integrators hold y_ref alone (MATLAB®'s `lqi`), and a `constexpr` design's `Law` holds nothing for it. Where only some of the tracked outputs are integrated, what it leaves out is the share those integrators can supply, so every output still settles at y_ref. It is a PID's `b`: on a plant that is an integrator the two laws are the same at any weight, and on another the LQ law also adds `b` times the input that holds y_ref. Without an `IntegralAction` it does not compile, because only integrators take out the offset a weight other than 1 leaves, and a `.c` other than 1 is refused, because an LQ law has no derivative of y_ref.
- A target holds at most one output per input.
- With none of these, the law is a regulator and takes no y_ref, and an MPC runs as an LQR.
- An MPC's QP weighs every plant output: the held ones toward y_ref, the others toward the target's values.
- It bounds the outputs an `OutputLimits` lists.

### Which law the options pick

`state_feedback`'s runtime is `StateFeedback`. Four names name what the options produce, each an alias of it that refuses another kind's design:

| Name | Options |
| --- | --- |
| `LQR` | None of the below |
| `LQI` | An `IntegralAction` |
| `LQG` | A filter: a `KalmanNoise`, `ObserverPoles` (the filter placed), or an `ObserverGain` (its gain given), with or without a disturbance model |
| `LQGI` | A filter and an `IntegralAction` |

- Each takes `LQRCost`, `Poles`, or `Gain` as its spec, with the same result and runtime.
- `mpc` runs as one runtime, `MPC`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles`, or `ObserverGain`).
- With a filter and a disturbance model, an LQG or an MPC estimates d and holds y_ref without offset: the same name, and no alias of its own ([#271](https://github.com/Wetmelon/damp/issues/271)).
- A `MeasuredDisturbance` adds to any of them.
  - An LQI or an LQGI then takes at most one integrator per input.
  - The target is the steady state under d.
  - A filter takes d as a known input after u.

### The PID's call

- `pid(model, Ts, rule, opts...)` is the PID's one call, and its runtime is `PIDController`.
- The model is an `FOPDT`, a relay test's `Ultimate`, or a continuous `StateSpace` or `TransferFunction`. `pid(sys_d, rule, opts...)`, without `Ts`, takes a discrete `StateSpace` or a `ClosedLoopModel`.
- The rule sits in the spec's slot: `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles`.
- A rule on a model it cannot use is refused at compile time.
- Gains you have, `Parallel` or `Standard`, take the place of both the model and the rule.
- Its options are `ActuatorLimits` (one input), `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}`, `IntegralLimits`, and `AntiWindup{.tracking_time}`.
- `IntegralLimits` is the clamp on the integral's own share of u, one meaning on every law with an integral: a PID's I term, a PR's resonant sum, and −K_ξ·ξ on an LQ law, without u_op about an operating point. An LQ law holds it on ξ through the map its anti-windup has, (∂u/∂ξ)⁺, so a new gain needs nothing formed again.

### How an option is spelled

- Every option is `design::`, as the spec before it and the result after it: `design::ActuatorLimits{…}`, `design::InputDelay{θ}`, `design::OperatingPoint{…}`, `design::StateLimits{…}`.
  - A type is `design::` when it exists for a design call: its spec, its options, its result, and the limits structs a result hands its law. The plant (`StateSpace`, `TransferFunction`), the math it is written in (`Matrix`, `Bounds`), and the runtimes are `damp::`.
  - A type keeps its one name where something else takes it too: `discretize(sys, kTs, design::InputDelay{θ})`, `law.set_operating_point(design::OperatingPoint{…})`, `law.set_limits(design::StateLimits{…})`.
  - [tools/option_table.py](../tools/option_table.py) fails on an option type declared outside `damp::design`.
- A weight an option's size comes from is a value, a scalar or a `Matrix`.
- `KalmanNoise` deduces its sizes from its fields, and a disturbance model its walk's from `.walk`, beside its list.
- A limit option's ends are flat, `.lower` and `.upper`, each unbounded when left out, as a `Bounds`' are.
  - Each end is given by its name, and so are a `.softness`'s and a `Bounds`': `ActuatorLimits{12.0}` does not compile. Its first member, a `detail::NamedEnds`, refuses a value without a name, which would set the lower end alone (#823, #825, #827).
  - One entry is a bare number, `-0.5`, and several are a flat list, `{-0.5, -1.0}`.
- A box inside an option that is not a limit is `.limits`.
- A list of indices is a C array: `TrackedOutputs::outputs`, `OutputLimits::outputs`, `StateLimits::states`, `IntegralAction::outputs`, and the disturbance models' `outputs`.
  - Its length is deduced from bare braces, which no class member's is.
  - The type with none listed (NZ = 0) is a specialization without the array.
- A count is the number it says, and 0 never stands for every or for a default. A count that cannot be 0, `InnerTicks`, `QPIterations`, `LogStride`, and `LimitCycle`'s `.measure`, refuses it: a design with `invalid_parameter`, a simulation with `success` false (#555).
- A field with one entry per input, state, or output takes a bare number for one entry, `.upper = 24.0` or `.u = 2.0`, beside a braced list for several (#588).
  - The guides that read both, and the fields that hold them, are in `design/detail/field.hpp`. A guide reads the fields by position, so a type whose fields only their names tell apart (`BrysonWeights`' `.x_max` and `.y_max`) takes braced lists alone.
  - A list of indices stays in braces: `.outputs = {1}` is output 1, where `.outputs = 1` would read as one output.
- `ActuatorLimits`' and `ActuatorRateLimits`' ends are C arrays too, one entry per input, but for one input.
  - An end left out starts at the other end's unbounded value (`detail::end_left_out`).
- A design call in a Doxygen example or a doc passes the sample time as a named constant, `kTs`, never a bare literal between the plant and the spec.

### Why a pack

- The pack is the one spelling: there is no options or config struct.
- A named option in a pack is left out, combined, forwarded, and deduced inside a template.
- A designated-initializer aggregate's fields would carry the options' sizes, and clang does not deduce one inside a template ([llvm #114870](https://github.com/llvm/llvm-project/issues/114870)).
- A new option is a new type in the pack, which names its kind, `using option_kind = design::kind::…;`.
- A new kind is a tag in `design/options.hpp`.
- A new design adds no parameter list of its own.
  - Its design question is which shared options it takes, and what each means there.
  - It lists them once in its header, as `using fn_options = option_set<kind::…>;`.

## Delays

- The LTI path is a continuous state space, `discretize(..., ZOH)`, then the step matrices.
- Prefer ZOH to a hand-rolled Euler step when an LTI model exists.
- An input delay is `discretize(sys, Ts, design::InputDelay<N>{θ})`, with $`\theta \le N T_s`$, in N delay states of the plant.
  - `InputDelay{θ}` is N = 1.
  - A late reading is an `OutputDelay<N>{θ}`, the same way.
  - A `ColVec` of seconds gives one delay per channel.
- A delay is a model of the plant, never a parameter of a law's tick.
- `state_feedback` (every LQ law), `observer` (every filter), `mhe`, and `mpc` take the continuous plant and the delay as a trailing option, `fn(plant, Ts, config, …, InputDelay<N>{θ})`.
  - They design on that model, with the cost and the noise discretized exactly.
  - A filter's gain comes from a noise, from error poles, or is given; `kalman` is its name for a noise.
- A measured-state law holds the delay states, and its `update` takes the plant state.
- A filter carries the delay states.
- An `MHE` holds them, and its window reads them as inputs.
  - It estimates them instead when an `InputDisturbance` rides u through them.
- `observer` (and `kalman`), `mhe`, and a `state_feedback` or `mpc` with a filter take `OutputDelay<M>{θ}` the same way.
  - The filter carries the late readings' delay states.
  - The gain and the QP read none of them.
- A model with the delay built in is the plant route, for a model one holds.
- Many samples of dead time call for a slower sample or a `SmithPredictor`.

## Noise

A Kalman design on a continuous plant takes two numbers of different kinds: `KalmanNoise{.Q, .R}` is a density and a variance. This is the continuous-discrete Kalman filter (the sampled-data, or hybrid, filter): a continuous process read at instants.

```math
\dot x = A x + B u + G w,\quad E[w(t)\,w(\tau)^\top] = Q\,\delta(t - \tau)
\qquad
y_k = C x(t_k) + D u_k + H v_k,\quad E[v_k v_k^\top] = R
```

- `.Q` is a density, in (units of w)²·s, because the plant integrates w between readings.
  - White noise has no value at an instant, only an integral: over t seconds it has covariance Q·t.
  - The design integrates it over one period through the dynamics (Van Loan), so the same Q gives the same filter at any rate. The caller never multiplies it by Ts.
  - From a one-sided amplitude density N in units/√Hz, Q = N²/2.
- `.R` is a variance, in (units of y)², because a reading is one number taken at an instant.
  - Its noise has passed the sensor's own filter before the firmware gets it. A reading that scatters by 10 mV has R = 1e-4 V² at 1 kHz and at 10 kHz.
  - It is what a log of the sensor at rest shows, or `damp::reading_variance(asd, B)` from a datasheet's density and the sensor filter's noise bandwidth B.
  - It is the same on a continuous plant and on a discrete one, and no design scales it by Ts.
- On a discrete plant both are covariances per sample: `.Q` is the covariance added per step.

Neither field takes the other's kind, since each would need a model the design does not have.

- A density for R becomes a variance only through the sensor's noise bandwidth, which the design cannot see.
  - MATLAB®'s `kalmd` takes one and uses R/Ts. That is the variance of a reading averaged over exactly one period, an integrate-and-dump sampler.
  - A sensor with a filter or an output rate of its own keeps its variance when Ts changes, and an encoder's quantization (q²/12) has no density at all.
  - A reading that is such an average is `reading_variance(asd, 1 / (2 * kTs))`, and `matlab::kalmd` keeps MATLAB®'s convention.
- A covariance per step for Q on a continuous plant would be redone at each rate, and has the wrong shape.
  - What w adds to the state over a period is a full NX × NX covariance, not an NW × NW one on the inputs of G: the dynamics correlate the states within the period.
  - Q·Ts is only its first-order term. A double integrator's position takes Ts³/3 of the velocity's noise.
  - The continuous form also folds a delay and a disturbance's walk into the period's noise.

No design can check the kind of a number given to it.

- Q and R differ by a time in their units, so their sizes do not compare.
- A wrong kind is a factor of Ts, 1000 at 1 kHz, and the filter's bandwidth moves with a root of Q/R (the fourth root on a double integrator). The filter comes out a few times faster or slower, which is still a plausible filter.
- Check the noise against the sensor instead.
  - At rest, the variance of a log of the readings is R's diagonal.
  - Running, the innovations of a filter with the right noise are white, with the covariance S = CPCᵀ + HRHᵀ of its design. A variance well above S says Q or R was given too small, and one well below S too large.

## Ticks

- Estimators tick with `predict` and `update`, and controllers with `control`.
- An estimator's `predict` and `update` return nothing, and `last_status()` says what its last update did. Its `step` returns the estimate, a scalar by value (a `DOB`'s returns its command, as a law's does): by const reference where the estimator holds the estimate as it reports it, and by value where it stores a deviation and forms the estimate on the call ([Operating point](#operating-point)).
- A filter with a reading of its own keeps the innovation of the last such reading taken or rejected by its gate, the one `nis()` is of, for `innovation()`, on every `Law` spelling: `FixedGainObserver` (and so an LQG's or an MPC's filter), `ESO`, and `KalmanFilter`, whose readings of another C leave it as it was. The EKF, the UKF, and `ErrorStateKalmanFilter` keep none: each reading brings its own h and size. `INSNavigator` and `ESKFOrientationFilter`, whose readings have 3 entries at most, keep it too.
- A matrix a filter is given for one tick acts on the whole filter's states, a delay's and a disturbance's included: `KalmanFilter`'s C in `update(y, C, R)` and its Φ in `predict(u, Phi)`. The Φ is the discrete transition, and its Q the covariance per step that `set_process_noise` takes. One that is not finite is refused as a reading is, with nothing changed and `last_status()` `refused`.
- A setter of an estimator's state, covariance, or start (`set_state(x)`, `reset(x0)`, `reset(x0, P0)`, `set_covariance(P)`) returns a bool, false with nothing changed, `last_status()` included, for a value that is not finite or a covariance that is not one. `reset(x0)` on a `KalmanFilter`, an EKF, or a UKF takes the P₀ of the filter's start, and `reset()`, which takes no value, returns nothing. A filter that is not `valid()` for the start it was built with is valid after a `reset(x0, P0)` with a good one.
- `disturbance_estimate()` of a disturbance at the input is what adds to u, in u's units, on every estimator and law, so `u − d̂` cancels it: a number for one disturbance and a `ColVec` for several, and `ColVec{d̂}` is a vector for either. An `ESO`'s and an `ADRC`'s is f̂/b₀, which holds the plant's own dynamics beside the load, and an ESO keeps f̂ itself in `state()` ([#587](https://github.com/Wetmelon/damp/issues/587)).
- `step` is predict, then update, then control: m_k in, u_k out.
- A SISO law (PID, PR, lead-lag, SMC, ADRC, and the others) has no split: `step(r, y)` is its whole tick, and `SISOController` asks for it.
- A low-latency ISR runs update, control, write, `back_calculate`, then predict.
- `back_calculate(u_sat, u_ff = {})` records the input applied.

### The forms of an LQ law's and an MPC's tick

`StateFeedback` and `MPC` share one set of forms, spelled once (`detail::TickForms`):

| Takes | control | step | track |
| --- | --- | --- | --- |
| Nothing: the regulator | `control()` | `step(m)` | `track(u, m)` |
| A reference | `control(y_ref)` | `step(y_ref, m)` | `track(u, y_ref, m)` |
| A measured disturbance | `control(d)` | `step(d, m)` | `track(u, d, m)` |
| Both | `control(y_ref, d)` | `step(y_ref, d, m)` | `track(u, y_ref, d, m)` |

- A law takes y_ref when it holds outputs at a reference, and d when its design has a `MeasuredDisturbance`.
- Each form also takes a planned trajectory after y_ref, `control(y_ref, x_ref, u_ref)` and so on.
  - Without y_ref it is absolute: x* and u* themselves.
  - Beside y_ref it adds to the target's steady state.
  - With an `InputDelay`, x_ref is the plant's states or the whole model's, delay states included. It is the same argument of the same form: its type (`State` or `ModelState`) says which.
- The forms of one law differ in their number of arguments, so a call names one.
- A law with one input returns its command as a number, as a SISO law does: `float u = law.step(r, x);`.
  - `last_command()` reads a number too, and u, u_ref, and `back_calculate` take one.
  - A one-entry y_ref, d, or m takes a number, as a `ColVec<1>` does.
- An MPC takes a value for each period of its horizon in the place of a held one, a `Preview` of y_ref and, with a `DisturbancePreview` option, a `MeasuredPreview` of d. The first entry of a `Preview` is y_ref at sample 1, and that of a `MeasuredPreview` is d from now on. It is the same argument of the same form, and its type says which.
  - With more inputs the command is a `ColVec<NU, T>`.

### Handing over

- While another source drives the plant, every LQ law and MPC takes `track(u, …)` in place of `step(…)`.
  - It is a twin of each `step` overload, with the applied input first.
  - It returns void and takes no mode flag.
  - It runs predict, update, then the memory that makes `control` here return u.
  - That memory is u recorded as applied, an LQI's ξ preloaded through `unwind`, and an MPC's u_prev = u, with no QP solved.
- The PID laws take `track(u, r, y)`, their integral preloaded so that `step(r, y)` returns u.
- A law with nothing to preload takes `design::Handover{.fade_time}`, which fades the first command's mismatch.
- `track`, and a law without a `Handover`, cost `step` nothing.

## Limits

[The guide](guide.md#limits-and-anti-windup) has the contract every law follows, each law's limits and what it does behind a clamp, and the option each limit comes from. This section has the reasons, and what a new law owes.

- Every limit a law clamps into is a design option, so its `Law` holds only the ones given, and an option left out costs no code and no RAM.
- A limit is a `Bounds`, one type for every law, unbounded by default. One that is not a box is refused, by the design and by `set_limits` alike.
- A limit has one spelling, its option: the design call takes it, `set_limits(opts...)` takes it at run time, and a getter per kind returns it, `actuator_limits()` a `design::ActuatorLimits` ([#701](https://github.com/Wetmelon/damp/issues/701)).
  - A kind left out of `set_limits` stays, and the call is all or nothing.
  - The struct that stores a law's limits, and its result's `.limits`, is in a `detail` namespace (`detail::PIDLimits`). Another law of the library reads it whole through `detail::Access`, and `design/detail/limit_options.hpp` puts the options on it. `make option-table-check` fails on a public limits struct that is no option.
  - What an option of a QP's limits holds beside its ends is the design's: the list and the softness of an `OutputLimits` or a `StateLimits`, and the matrices and the softness of a `CoupledLimits`. The getter returns it, and `set_limits` refuses another (`same_rows`, private to `MPC` and `MHE`). An MPC and an MHE have rows for the limits their design gave alone, so on their `::Dense` too a kind left out does not compile, except on `u` and `d̂`.
- A new law with memory gets all of it: `tests/test_contract.cpp` checks every SISO runtime against `SISOLaw` (`concepts.hpp`) and lists the gaps each still has.

### Reading and setting them

- `set_limits` on a `constexpr` design's `::Tunable` does not compile for a limit its design left out, because that `::Tunable` holds no code and no RAM for it.
- `::Dense` takes any limit its design takes ([#221](https://github.com/Wetmelon/damp/issues/221)). An LQ law's move limit is part of its shape (`LQShape::ndu`): its `::Dense` holds one only where the design took an `ActuatorRateLimits`.
- A `constexpr` design's `Law` has no `set_limits`: its limits are constants of the type, as its gains are.
  - The concepts are `ReadsLimits`, a law with `actuator_limits()`, and `HoldsLimits`, one whose `set_limits` takes it back.
  - An MPC's `Law` keeps the limits in force in members, and so has a `set_limits`: its QP's data are constants of the type, with the limits too where an `InvariantSet` or an explicit law's regions were built for them.
- Laws whose gains a user retunes take them with `gains()` and `set_gains(g)`, and another design at the same sample period with `set_gains(res)`, which keeps the limits and the memory. An RLS retunes its memory τ so.
  - `detail::redesign_on` is the one rule of every `set_gains(res)`: a runtime that is not `valid()` starts on the design as one built from it, its limits included, and a running one refuses a design for another `sample_time()`.
  - `design::adaptive(plant, design_at)` is that on a plant in place of a design: its law's `set_plant(plant)` is `set_gains(design_at(plant))`, on every family with a `set_gains(res)` (#458). The function holds nothing, so it is in the type, and the law is the design's `::Dense` on every spelling, as another plant's design has any structure.
  - `design::parameter_estimator(model, nominal, Ts, noise)` finds the plant for it, on the same function from the parameters to the model (#813). It runs an `ExtendedKalmanFilter` on [x; θ], with ∂/∂θ by central differences scaled to the parameters, and a leak on θ's covariance that stops the walk at the prior. A disturbance model puts its states on the model function itself (`DisturbedModel`), so the filter runs on [x; d; θ] with the same code (#816), and an `AdaptationGate` between the two decides when an estimate reaches the law (#817). The filter's matrices move with θ, so every spelling holds them as members.
  - An MPC's `set_gains(res)` is adaptive MPC (#458): `design::mpc` on the new model, installed by `MPCCore::take_redesign`. The estimate stays, d̂ too, as on an LQG's: a table's switch moves it (`refit`), as there the model jumps and the plant does not. The solver factors the new H and keeps its last active set as a hint (`TickSolver::renew`). The outputs and states limited, the integer inputs, and the rows of a `CoupledLimits` are the design's, so another list is refused.
  - An MHE's `set_gains(res)` keeps the window's readings and inputs, and fits all of them on the new model, as every `set_gains(res)` puts one model in force (#810). A model per sample is a time-varying MHE, which holds a model per sample in RAM. The window's states and a `RecursiveArrival`'s covariance are held in the design's units, powers of two, and go into the new ones exactly.
  - A law's period is its filter's model's or its integrators' step where it has one. Only the `::Dense` of an LQ law on the measured state without integrators, and of an ESO, holds it for this alone, one scalar.
- A value that another estimator moves at run time, or that is model data and not a gain, has a named setter of its own, which refuses as `set_gains` does:
  - `PRController::set_frequency(f)` moves the resonance alone, and `gains()` reads it back. It takes Hz, as a PLL's `frequency()` gives it.
  - `set_process_noise(Q)` and `set_measurement_noise(R)` replace a recursive filter's noise, and `process_noise()` and `measurement_noise()` read it. A filter whose readings each bring their R has the first pair alone.
  - `ESKFOrientationFilter::set_accel_gate(gate)` and `set_covariance(P)` replace the accelerometer's magnitude gate and the error covariance. An `InnovationGate` is held by no recursive filter: each update or `step` takes its own. An `MHE` holds its design's, as a law's filter does.
- A primitive has no design and no `gains()`: `Delay`, `SOGI`, `MSTOGI`, `MedianFilter`, `MovingAverage`, `Goertzel`, and `HarmonicAnalyzer`. A `Delay` takes its delay and a window its length when constructed, `Delay<16> d{3}`, or later from `set_delay(…)` and `set_window(n)`. An `NLMSFilter` has no design either: it learns its weights, and `set_gains(spec)` takes their number and the step size.

### A reading that is not finite

- A law tests none of its arguments. Checking readings, references, and reported inputs is the application's job ([guide](guide.md#tick)): a test on every tick of every law costs each of them, a PID about 10 instructions of its 41 on a Cortex-M4F, for what only the application can answer.
- A state filter tests its own reading, by its bits, and refuses one that is not finite ([#187](https://github.com/Wetmelon/damp/issues/187)). `last_status()` says so on the filter, on a law that runs on one, and on a composite of such a law. A law without a filter has no `last_status()`.
- **Time goes on through a refused reading.** The period passed for the plant, so it passes in the law: the filter predicts, the delay states move, a `back_calculate` counts, and the command comes from the prediction. Only what would read the reading holds: an LQGI's integrators take no error over that period, whatever input was applied (`LqIntegrators::integrate`). An extremum seeker told that its objective is not valid moves its dither on in the same way.
- A PID's measured `dt` that is not finite and positive says that no known period passed, so that tick holds the state and returns the last command.

### Move limits

- A move limit is a rate per second, not per tick, so it means the same at any period. Each runtime multiplies it by its period: T_s, or a measured dt.
  - `detail::move_bound` does it, never overflowing, and keeps an unbounded end unbounded.
  - At T_s it is done once, where the limit or the period is set (`detail::MoveLimit`), never on a fixed-rate tick.
- The ESC takes none, because it would clip the dither.
- A SISO law's move clamp is `detail::SisoCommand`, which `back_calculate` and `track` move.

## Operating point

A design about an operating point takes a linearization as the plant, or a `design::OperatingPoint{.x, .u, .y}` option. Its gain, its filter, and its target's maps are the deviation model's. Its runtime works in deviations inside, and the user sees none of them.

- Everything a user passes in or reads out is absolute. A deviation is internal, under an internal name.
- A law takes x or y, y_ref, and a planned trajectory in absolute units and returns u, within the limits its design was given.
- A lead-lag, a PR, an SMC, and an STSMC read the error r − y alone, in which y_op cancels: they add u_op to their terms and hold y_op for `operating_point()`. The error form of a lead-lag and a PR, `step(e)` and `track(u, e)`, takes e as it is and u absolute. Every single-loop law but the ADRC, a PID included, holds its point in `detail::SisoCommand`, beside its limits.
- An estimator takes the absolute reading and input, and `state()`, `step()`, and every estimate are the estimate itself: at rest at x_op, `state()` is x_op.
- A limit is absolute in the design's options, in the getters, and in `set_limits`.
- `set_operating_point(op)` takes the plant's point on every runtime, the type the design took, and `operating_point()` returns it. A runtime that holds no y_op returns .x and .u alone: an LQ law on a measured state, and the model inverses.
- A design without a point is the type it was, with no storage and no work for one.
- The point is a rest point of the model. A design on a linearization refuses one that is not ([A point that is not at rest](#a-point-that-is-not-at-rest)).

### The frames

| What | The user sees | The runtime stores |
| --- | --- | --- |
| A measured state x | absolute | x as given; the law reads x − x_op entry by entry in K's product |
| A filter's estimate | `state()`, `step()`, `state_estimate()`: absolute, x_op added on the call | δx̂ = x̂ − x_op, less the anchor too with a disturbance model on a filter that holds one (an MPC's, or one alone), read in place as `at_command()`, private to the filter (`detail::Access`) |
| A reading y, an input u | absolute | y − y_op and u − u_op, formed once per tick |
| A reference y_ref | in y's units | y_ref − y_op, formed once, where a target or the integrators read an offset |
| A planned trajectory (x*, u*) | absolute | less the point, where the state is a filter's deviation |
| The command, `last_command()` | absolute | absolute: u_op + δu is formed once, as the command |
| `ActuatorLimits`, an MPC's `OutputLimits`, `StateLimits`, and `CoupledLimits`, an MHE's and an LQ law's `StateLimits` | absolute | the box as given, and where the tick or the QP reads a deviation the box less the point, formed where the limit or the point is set |
| A disturbance estimate d̂, a move limit, x_ref and u_ref beside y_ref | a difference, with no point in it | the same |
| A target's steady state | `equilibrium(y_ref, d)`: absolute, the offset added | nothing absolute: the tick takes its move from the point, `shift(y_ref − y_op, d)` |
| A disturbance model's anchor (an MPC's filter, or one alone; an LQ law's filter holds none) | `anchor_state()`, `anchor_input()`: absolute, the point added on the call | its move from the point, as `SteadyStateTarget::anchor` hands it over |
| An MPC's `Preview` and input target | in y's units at each step; `input_target()` absolute | the preview less y_op at each step, and the input target less u_op at each move, formed once |
| An MHE's readings, inputs, `reset(x0)`, `state()`, and `window_state(k)` | absolute | a window of deviations: each reading, input, and seed less the point, formed once, and the point added to what is read out |
| A model inverse's y*, x*, and u* | absolute | the point alone: the maps run on y* − y_op (`OutputInverse`) or x* − x_op (`StateFeedforward`), and x_op and u_op are added to what they give |
| The operating point | the plant's x, u, and y | on the runtime's model: u_op in each input delay state, y_op in each late reading's |

- The stored deviation has one internal name, `at_command()`, private to the filter. A law reads it in place, through `detail::Access`: an LQ law's K multiplies it, and an MPC's QP starts from it.
- No tick takes an estimate to absolute units and back. x_op + δx̂ rounds δx̂ at x_op's resolution, and K multiplies what is left.
- No tick forms a target absolute and takes the point off it again. An LQ law's and an MPC's target is its move from the point, target_d·d + target_y_ref·(y_ref − y_op) (`SteadyStateTarget::shift`). The absolute form, target_y_ref·y_ref + offset, rounds that move at x_op's resolution wherever the target is off the state's float grid, at any optimization level.
- An LQ law with a disturbance model reads its filter's δx̂ and d̂ as they are, and K multiplies δx̂ less the target's move, formed at K's columns from two deviations: its filter holds no anchor, and no tick moves one (#91). A `constexpr` design's Law folds the target, d̂ included, into one gain.
- An MPC's disturbance model anchors its filter on that move. `SteadyStateTarget::anchor(estimator, y_ref)` takes y_ref in y's units, forms y_ref − y_op (the target holds y_op, its `reference`), and hands the filter the move as it is (its private `anchor_from_point`). The law's gain multiplies the filter's deviation from the target itself. A law composed by hand from a target and an observer reads `state()` less `anchor_state()` instead, each read out absolute and rounded at x_op's resolution.
- `FixedGainObserver::anchor(x_t, u_t)` still takes an anchor absolute, for a target of your own. It carries the point's rounding: in float at x_op = 4096 the anchor is held to 2.4e-4.
- A map that would multiply a value of the point's size runs on the difference. `StateFeedforward` forms x* − x_op before B⁺(A − I) multiplies it, and `OutputInverse` forms y* − y_op before X_h and U_h do. B⁺(A − I)·x* and B⁺(A − I)·x_op taken apart each round at the point's size.
- `step()` and `state()` return by value where the stored state is a deviation (a point, or a disturbance model's anchor), and by const reference otherwise: an LQ law's filter on a disturbance model, with no point, returns by reference.
- With a disturbance model, `state()` is [x̂; d̂]: `state_estimate()`, then `disturbance_estimate()`, the anchor and the point added. It does not move when the anchor does. `MHE::state()` is the same vector.
- A limit the tick reads as a deviation is shifted once, where the limit or the point is set: the design's constants, the constructor, `set_limits`, `set_operating_point`, and `set_gains(res)`. `detail::bounds_less` shifts an MPC's and an MHE's boxes, and `detail::demand_box_about` an LQ law's `StateLimits`. An MPC's QP holds the shifted rows, and an MHE holds its shifted box beside the point.
- The ends of an LQ law's `StateLimits` are values of the state it limits, and the law holds them less x_op on that state. The clamp is on the whole reference of the state: a target or an `x_ref` that moves it is added as a deviation from the point.
- A `constexpr` design's `Law` holds the point, a target's offset, and a shifted box as constants of the type, and an entry at 0 is no code.

### Why each difference is formed once

A filter's innovation about a point is

```math
e = (y - y_{op}) - C\,\delta\hat{x} .
```

y and y_op are large and close, so their difference is exact or nearly so. Under `-ffast-math` the compiler may regroup the sum as

```math
e = y - (y_{op} + C\,\delta\hat{x}),
```

and the sum in brackets rounds C δx̂ at y_op's resolution. In float at y_op = 4096 that is 2.4e-4 on every tick, where C δx̂ carried 1e-8, and the gain feeds it back into the estimate. g++ did this at `-O3 -ffast-math` on an LQG with a disturbance model, which was 0.5 off on a command near 2, and with `-march=x86-64-v3` on the recursive Kalman filter, 6.8e-4 off on an estimate of order 1.

- Each difference from the point goes through `detail::formed` (`estimation/detail/estimate.hpp`): an empty `asm` that takes the value in a register, with no instruction, which the compiler cannot regroup across.
- That covers y − y_op, u − u_op, y_ref − y_op, a `Preview` less y_op at each step, a trajectory less the point, an input target less u_op, an anchor given absolute less the point, and y − C·x_op for a reading with a C of its own.
- The fence does not help where an absolute value was formed first. That is a rounding at any optimization level, and the cure is not to form it: see the target, the anchor, and the inverses above.
- A sum with the point is not a cancellation: an estimate read out, the command. It needs no fence.
- The point costs no precision beyond the reading's own: a float reading near y_op already carries half an ulp of y_op.
- A point that is large against the resolution the loop needs has lost it before the law sees the reading. Hand the law a reading taken relative to a nearby reference before it becomes a float, or deploy that law in double.

### The test

Every law and estimator about a point is checked against the hand-offset design: the same design without the point, ticked on the deviations, its command plus u_op.

- `tests/test_operating_point_design.cpp` holds the LQ laws and the filters, `tests/test_operating_point_qp.cpp` the MPC, `tests/test_operating_point_mhe.cpp` the MHE, and `tests/test_operating_point_inverse.cpp` the model inverses and linearizations.
- The far-point tests run in float at x_op = 4096 and compare to a few ulps.
- A far-point test needs a target off the state's float grid to catch a target or an anchor formed absolute. A reading y = x puts the target for y_ref on the grid, and the rounding is exactly 0. The tests gear the reading, y = 0.3·x.
- Every reading, input, and reference goes through `handed_over()`, a volatile, as a sensor's would.
- A test that forms y_op + δy where the compiler sees it gives fast-math the δy back for free. It then shows a precision no firmware gets and hides the regrouping, or it regroups the hand design's arithmetic and invents a difference.
- The runner builds at `-O3 -ffast-math`. A change to a difference from the point is also checked at `-O2` and at `-O3 -ffast-math -march=x86-64-v3`, where multiply-adds fuse.

### Moving the point

- `set_operating_point(op)` takes the plant's `design::OperatingPoint`, any scalar, on every runtime that holds its point in members (`::Dense` and `::Tunable`).
- `.x` and `.u` left out are 0. `.y` left out does not compile on a runtime that reads it: a filter's readings, y_ref in y's units, output limits.
- A runtime whose model holds more than the plant places the point on it: u_op in each input delay state, y_op in each late reading's state, 0 for a measured disturbance's input (`detail::filter_point`).
- The estimate, the limits, and the memory stay where they are. A target's offset moves with the point.
- A single-loop law, an `ADRC` included, takes the point's `.u` and `.y` and reads none of its `.x`: an ADRC's states are the output and its derivatives, `[y_op, 0, …, 0]` at the point (`detail::chain_point`).
- A point with an entry that is not finite is refused: false, nothing changed.
- A `constexpr` design's `Law` has no `set_operating_point`: its point is a constant of the type.
- A filter's sizes are its model's, which holds more than the plant with a delay or a measured disturbance. So its type names the plant its point is of: the `ObserverShape` of `design::ObserverResult` and of its runtimes holds the plant's states, inputs, and input delay states per input (`.nxp`, `.nup`, and `.nidp`), zeros for a design about none.
- `FixedGainObserver::operating_point()` and `KalmanFilter::operating_point()` return the plant's point, as an MPC's, an MHE's, and an LQ law's through a filter do. A point whose `.x` or `.u` is another size than the plant's does not compile.
- A law that holds a filter passes it the plant's point as it took it.
- The model inverses' `set_operating_point` places the plant's point on their model as their design does: the type names the plant (`detail::InversePlant`, the last parameter of `design::StateFeedforwardResult` and `design::OutputInverseResult`), and an `OutputInverse` keeps the controlled outputs' indices to read y_op. They hold no memory about the point; `set_gains(res)` also installs a redesign's.

### A point that is not at rest

A law or a filter about a point holds it as a rest point: at x_op it commands u_op, and its filter predicts no motion there. That is true only where the model's ẋ = f(x_op, u_op) is 0.

- `design::linearize` succeeds at any point where the model is finite. The Jacobians are valid there, and an analysis reads them.
- The result keeps what the linear model leaves out: `LinearizationResult::drift`, the model's ẋ at the point.
- A design given the linearization as its plant refuses one that is not at rest, with `DesignStatus::not_at_rest`. `model_status` in `design/plant_model.hpp` checks it, so every design on a `PlantModel` does: `state_feedback`, `observer`, `kalman`, `steady_state_target`, `mpc`, `mhe`, `state_feedforward`, and `output_inverse`.
- At rest means each |driftᵢ| ≤ 128·(NX + NU)·ε·sᵢ, with sᵢ = Σⱼ |Aᵢⱼ|·max(|xⱼ|, 1) + Σⱼ |Bᵢⱼ|·max(|uⱼ|, 1), the size of the terms of ẋᵢ at the point (`LinearizationResult::at_rest`). The bound is relative to the data, so the model's units do not change it.
- That is twice the bound `design::trim` certifies its answer to. The point a converged trim found passes, in float and in double.
- Terms of f that cancel at the point and depend on neither x nor u (two large constants, a function saturated there, a value rounded at a large offset's resolution) are not in sᵢ, and their rounding can pass the bound. A `design::RestTolerance` option of `linearize` and `trim` states how much drift is rest, per state, in ẋ's units: the test is then |driftᵢ| ≤ max(the bound, `drift[i]`) (#399). The tolerance only widens the bound, and it is used as given in both, so a point trim certified with it is at rest with it. The result keeps it (`LinearizationResult::rest_tolerance`), so every design on it makes the same decision; without one it holds zeros, the bound alone.
- `trim` does not stop at the tolerance: its search goes on to the rounding, and only where no step lowers the merit does it hold an equation within its tolerance and take the others on.
- Two trims give a point that is not at rest: one with a `StateDerivative`, on purpose, and one that did not converge, whose last iterate it is. `linearize` reads the model again there and does not carry the trim's status, so test the trim's own `success`.
- A `StateSpace` with an `OperatingPoint` option has no model to ask. The caller states that the StateSpace is the deviation's model about that point, and the design takes it.
- A linearization without an `OperatingPoint` is at the origin and about no point (`LinearizationResult::about_point`, #396): a design on it is the plain design on its Jacobians, and its `::Tunable` and `::Dense` hold no point. It still refuses an origin that is not at rest, and one where the output y = h(0, 0) is not 0 (`LinearizationResult::reads_zero`, the same bound on y as on the drift, and a `RestTolerance`'s `.output` as on the drift its `.drift`), an offset a law about no point would not subtract, with `DesignStatus::output_offset`. `OperatingPoint{}` names the origin as the point.

## Closed inner loops and cascades

- A linear law's result has `to_state_space()`: its discrete tick as a block from [r; y] to u, with no limit active. y is what the law reads, the model's state on a measured state. An estimator's is from [u; y] to its estimate, a disturbance observer's to d̂, and a digital filter's from its input to its output.
- A sum's (`design::augment`, `design::feedforward`) has the inputs of its law, and its parts' states one after the other. Each part's block is on its own command, with a column for the command the others add, which a filter in it predicts with (`detail::SummedPart`), so `close_loop`, `loop_margins`, and `cascade` take a sum as they take its law. Beside a law on the measured state the terms' y is C·x, and a plant with a feedthrough there is refused (#432).
- These have none: a repetitive controller, whose states are its period's samples; `design::innovation_dob`, which corrects a prediction of your own; and a model inverse, which reads no y and is outside every loop.
- The continuous compensator C(s) from the error, which such a design starts from, is `to_continuous_state_space()` and `to_continuous_transfer_function()`, on `PIDGains`, PR, and lead-lag; a Smith predictor's is its `primary_pid()`'s.
- A failed design's block is the zero system.
- `design::close_loop(plant, inner, opts...)` closes the inner law on its plant and returns a `ClosedLoopModel`, a `PlantModel` the outer design takes as a discrete plant, in its form without `Ts` (#431).
  - `DrivenReferences` names the inner references the outer command drives, `InnerOutputs` and `OuterOutputs` the plant outputs the inner and the outer law read, and `InnerTicks` how many inner ticks an outer one takes.
  - Each list names its loop: `InnerOutputs` maps the inner law's readings to the plant's outputs, and the outputs it holds at its r stay its own design's `TrackedOutputs`.
  - The resampling is exact for a command held over the inner ticks, Φ = Aᴺ and Γ = Σ Aᵏ B.
- The operators on a law's command or its reference take a law of any size (#809). On one with several channels, `design::per_channel(a, b, …)` stands where one part does, and `design::feedforward` takes a matrix.
  - A `PerChannelResult` of filters is a composite of its own, `PerChannel`, so an operator holds one part as before, on each store. One of `ActuatorCurve`s or `DeadZone`s is an option of their kind.
  - `ClampedComposite` holds a `SisoCommand` for each command (`detail/channels.hpp`), and `StagedComposite` runs each channel's stage, the filter of a `Series` and the inverse of an `ActuatorMap`. The law is told of every command by one `back_calculate(u_sat, u_ff)`, so what a cut on one input does to an integrator that several share is the law's own map. With one command the tick, the types, and the sizes are those of numbers.
  - A `Through` channel holds nothing: no filter, no gains, and no record.
  - `design::augment` stays on one command. A term on the error or a disturbance observer belongs to one loop, an input paired with an output, and on a coupled plant an `InputDisturbance` in the LQ law or the MPC is the observer.
- `design::cascade(outer, inner, opts...)` runs the outer law and the inner one as one law, `Law<kRes, T>`, each of any kind and size (#88). It is a composite: its parts are the two laws' results, on the machinery that `prefilter`, `series`, `augment`, and `actuator_map` use.
  - Given the `ClosedLoopModel`, it takes the inner law, the references driven, and the ticks from it, and refuses them as options. Given the inner law's own design, it takes `DrivenReferences` and `InnerTicks`. A model on a model gives three loops.
  - `Separation{.min_ratio}` refuses a cascade whose inner loop is not that many times faster, `margins_not_met`: the bandwidth of the slowest inner command that a driven reference reaches, over that of the fastest outer command, both `loop_margins`' ω_B. The model keeps the plant at the inner law's period for it (`ClosedLoopModel::inner_plant`), so nothing is said twice. The result carries the ratio and the two bandwidths (`WithSeparation`), and the `Law` none of them. The scan stops at the bandwidth, which takes a third off what the margins cost in constant evaluation.
  - The outer law runs on one inner tick in N, the timing the model has, and the design refuses an outer law whose period is not N times the inner law's (`invalid_sample_time`).
  - The inner references that the outer law does not drive are an argument of the tick, after r. Each law takes the rest of its own `step`'s arguments in its place: `step(r, m_outer, m_inner)`.
  - While an inner command is on a limit, the outer law is told by back-calculation, channel by channel, that its command was where the output it drives is, and no further back than its last command that went out with the inner law on no limit. Holding every channel instead stops the outer channels that a clamped input has little to do with, and picking the channels by the zeros of the inner law does so as soon as the axes couple a little.
  - A limit inside the inner law counts too: it says so through a private `reference_cut()`, read off what it holds already, so a law alone pays nothing. An LQ law compares the command its integrators asked for with the one that went out, and an MPC looks for a row of an output, a state, or a coupled limit in the last active set, at any period of the horizon: a plan at rest on a limit may have none active in its first periods.
  - An LQ law's and an MPC's result holds the map from what the law reads to the outputs its references hold, `tracked_map`: E on the readings of a filter, `[E·C, E·D]` on a measured state. It says where the inner loop is, for that rule and for `track`.
  - The two laws have a point each, so a cascade has no `set_operating_point`: `inner()` and `outer()` have theirs.
- The inner loop has to be stable on the part of the plant its law reads. A mode it does not read, the position outside a speed loop, stays for the outer law. `design::pid` on the model certifies the modes its own reading shows, and refuses one it does not show only where it grows.
- A reading is taken before the tick's command, so a feedthrough is of the command before it. `close_loop` refuses one on an output either law reads, and `design::pid` on a discrete plant counts it one tick late.
- About an operating point the model's point has the inner references' values as its `.u`, so an outer LQ law or MPC commands absolute references.

## Errors

- A refusal is reported through `optional`, `bool success`, `DesignStatus`, `valid()`, or a compile-time constraint.
- There are no exceptions, and no run-time faults anywhere.
- A refusal is a compile error only under constant evaluation.
- At run time it is reported through the result or `valid()`, and the application decides.

## The three spellings of a law

A `constexpr` design deploys as `Law<kRes, T>` in three spellings, const by default:

- `Law<kRes, T>` takes its structure from the design and holds its values as constants of the type.
  - The structure is which terms exist, the sizes, which matrix entries are exactly 0, and which options and limits the design gives.
  - The values are the gains and the limits.
  - It has no `set_gains` or `set_limits`.
  - The `Law` of an MPC and of an MHE holds the QP's matrices and their factors as constants, and an MPC's the target's maps too. The bounds and limits that `set_limits` moves are members ([#487](https://github.com/Wetmelon/damp/issues/487)).
  - Both have rows in the QP for the limits the design gave ([#227](https://github.com/Wetmelon/damp/issues/227)): the u rows of an MPC need an `ActuatorLimits`, an MHE's on d̂ a `DisturbanceLimits`.
- `Law<kRes, T>::Tunable` has the same structure, with its values as members.
  - `set_gains` and `set_limits` retune them within that structure.
  - They refuse a gain that needs a term or a nonzero the design does not have, and a limit it left out.
- `Law<kRes, T>::Dense` is the family's runtime class on dense members, which any design of the same shape fits.
- Assigning to the first two does not compile.

What a `constexpr` design leaves out, and what it checks:

- An option a design leaves out costs no code and no RAM.
  - `checks/pay_for_use.cpp` fails `make` where it costs code.
  - The tests fail where it costs RAM, each size a relation (`sizeof(Law<kWith, float>) == sizeof(Law<kBare, float>) + sizeof(float)`), never a byte count ([#274](https://github.com/Wetmelon/damp/issues/274)).
- The design is checked where it is declared, so `valid()` is true with no flag.

A design made at start-up:

- It has no structure and no constants.
- Its `Law` is refused where it is constructed, with a message naming `::Dense` (`detail::StartUpLaw`).
- It deploys as its runtime, `Law<kRes, T>::Dense law{kRes.as<T>()};`.
- A class member that holds a design made at run time names its type with `runtime_t<decltype(res), T>` (`law.hpp`): the result's `::Dense`, with no size spelled.
- So `Law` is constant wherever it compiles.

The masked product:

- Every product with a matrix of a `constexpr` design's `Law` goes through one masked product, `detail::sparse_mul` (`matrix/pattern_matrix.hpp`), the product of the matrix on its `SparsityPattern` (`PatternMatrix`) with a vector.
- It is expanded over the design's nonzeros, so an exact 0 is no code by construction, whatever the floating-point flags.
- Some stores are dense on purpose:
  - The QP data of an MPC and of an MHE: tables in flash on the `Law` (`detail::MpcConstants` and `detail::MheConstants`), whose dense matrices the solver reads in loops, and members on `::Tunable` and `::Dense`.
  - A `KalmanFilter`'s covariance, on a `PatternMatrix`.
  - An LQ `::Tunable`'s back-calculation map `Unwind`, which `set_gains` recomputes.
- A new runtime with a matrix gets the three stores through it: dense members, and one store template whose matrices are `detail::OnDesign<kM, Where>`, the nonzeros as members (`detail::MaskedOf`, `Where` `detail::Storage::members`) or as constants of the type (`ConstMatrix`, `detail::Storage::constants`).
- `Law<kRes, T>` names the design by its type and its numbers (`detail::named`, `detail/named_constant.hpp`), and forms everything below from that name. Two files' `kRes` then have two names on g++ 14 too, which otherwise links one file's gains into both ([known issues](known_issues.md#two-files-constants-of-one-name)).
- `Law<kRes, T>` is one pair of templates for every family. A family registers the runtime its result runs as on each store, `detail::law_family` (`detail/law_family.hpp`). A law that holds another (a Smith predictor's PID) takes its type from its own store, `Store::template sub<I, Dense>`: the part's own runtime on the same spelling. A composite law does too (`controllers/detail/composite.hpp`): its one set is the operator's own data, and `CompositeCore` holds its parts and gives what every composite shares, an all-or-nothing `set_gains(res)` among it.


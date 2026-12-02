# Design calls

The inputs, outputs and options of every `design::` call that builds a law or an estimator, as the code on `main` has them (d2e57f7). Starting point for the reference pages of [#102](https://github.com/Wetmelon/damp/issues/102). Where this page and a header's prose disagree, the code is what is written here.

- [Design calls](#design-calls)
  - [The shape](#the-shape)
    - [Law spellings](#law-spellings)
  - [Option matrices](#option-matrices)
    - [SISO laws](#siso-laws)
    - [LQ and MPC](#lq-and-mpc)
    - [Model inverses](#model-inverses)
    - [Estimators](#estimators)
  - [Shared options](#shared-options)
  - [SISO laws](#siso-laws-1)
    - [`design::pid`](#designpid)
    - [`design::pr`](#designpr)
    - [`design::lead`, `lag`, `lead_lag`, `lead_lag_direct`](#designlead-lag-lead_lag-lead_lag_direct)
    - [`design::repetitive`, `repetitive_binomial`](#designrepetitive-repetitive_binomial)
    - [`design::smc`](#designsmc)
    - [`design::stsmc`](#designstsmc)
    - [`design::adrc`](#designadrc)
    - [`design::esc`, `esc_mppt`](#designesc-esc_mppt)
    - [`design::smith_predictor`](#designsmith_predictor)
  - [LQ family](#lq-family)
    - [`design::state_feedback`](#designstate_feedback)
    - [`design::steady_state_target`](#designsteady_state_target)
  - [MPC](#mpc)
    - [`design::mpc`](#designmpc)
  - [Model inverses](#model-inverses-1)
    - [`design::state_feedforward`](#designstate_feedforward)
    - [`design::output_inverse`](#designoutput_inverse)
  - [Estimators](#estimators-1)
    - [`design::observer`](#designobserver)
    - [`design::kalman`](#designkalman)
    - [`design::mhe`](#designmhe)
    - [`design::eso`](#designeso)
    - [`design::rls`](#designrls)
    - [`design::first_order_plant_estimator`](#designfirst_order_plant_estimator)
    - [`design::dob`, `classical_dob`](#designdob-classical_dob)
    - [`design::pll`](#designpll)
    - [`design::encoder_tracker`](#designencoder_tracker)
    - [`design::relay_test`](#designrelay_test)
    - [Nonlinear filters](#nonlinear-filters)
    - [Orientation filters](#orientation-filters)
    - [Simple estimators](#simple-estimators)
  - [MATLAB® shims](#matlab-shims)
  - [Pending in v0.4](#pending-in-v04)


## The shape

Every law goes through three steps, the same objects at design time and on the target:

```cpp
constexpr auto kRes = design::fn(plant, Ts, weights_or_rule, opts...); // Result: gains, success, status, .as<U>()
static constinit Law<kRes, float> law;                               // Runtime, built from the result
u = law.step(r, y);                                                  // the tick
```

- **Positional:** what every call needs. The plant or model, `Ts` for a continuous one, and the weights or the rule (`LQRWeights`, `MPCWeights`, `Poles`, `Gain`, a PID rule, a spec struct, a filter's noise, poles or gain). `Ts` stays positional ([#149](https://github.com/Wetmelon/damp/issues/149)).
- **Trailing options:** everything else. Each option type names its kind (`using option_kind = design::kind::…;`, the tags are in [design/options.hpp](../inc/damp/design/options.hpp)). They are recognized by type, at most one of each kind, in any order. An option of a kind the call does not list, a kind given twice, or a bare number does not compile, each with its own message; the first names the kinds the call takes, `option_of_kinds<the option given, kind::…>` in the error's requirement (see [Option matrices](#option-matrices)).
- **Refusals:** a compile-time `static_assert` where the types decide (sizes, kinds, combinations). Otherwise a `DesignStatus` in the result, with `success == (status == DesignStatus::ok)` and `explicit operator bool()`. Most designs return a refused result default-built (gains zero, `Ts` 0); some keep what they computed, but no runtime runs a refused result. A runtime built from a failed result does not compile when constant-evaluated (`constinit`, `constexpr`), and at run time reports `valid() == false` and sends 0 (an MPC holds its input). Nothing traps at run time.
- **Scalar:** a result is in its design's scalar (`double` by default); `.as<U>()` converts it, and every runtime constructor converts a result in another scalar.

`DesignStatus` ([design/status.hpp](../inc/damp/design/status.hpp)):

| Status | Meaning |
| --- | --- |
| `ok` | The design's checks passed (not a robustness certificate) |
| `not_stabilizable` | (A, B) fails PBH, or the closed loop fails the design's Hurwitz/Schur test |
| `not_detectable` | (A, C) cannot be detected (estimators, through the dual), or an augmented [x; d] model is not |
| `not_converged` | Iteration cap reached, the Schur form did not split, or a result overflowed T |
| `singular` | Rank-deficient B, R + BᵀSB, an innovation covariance, a target with no unique steady state |
| `bad_weights` | A weight not symmetric, Q not PSD, R not PD, an unweighted boundary mode, an output index out of range, a model or noise entry not finite |
| `not_placeable` | Pole placement cannot assign the spectrum |
| `invalid_sample_time` | `Ts` ≤ 0 or not finite, `Ts` given for a discrete plant, or a continuous plant where a discrete one is needed |
| `invalid_parameter` | A scalar input outside its domain, a limit that is not a box |

### Law spellings

`Law<kRes, T>` names the runtime of a result with static storage ([controllers/law.hpp](../inc/damp/controllers/law.hpp)). What its spellings are depends on the family:

| Family | `Law<kRes, T>` of a `constexpr` kRes | `::Tunable` | `::Dense` | kRes made at start-up |
| --- | --- | --- | --- | --- |
| SISO laws (PID, PR, lead-lag, repetitive, SMC, STSMC, ADRC, ESC, Smith) | The design's structure (mode, resonators, sections, buffer, delay states, each term its gains leave out at an exact 0 or 1: a PID's K_p, b, c, T_f and T_t, an SMC's φ, an STSMC's k_lin and φ, a PR's T_t, an ESC's low-pass at `lp_omega` = 0, a Smith predictor's stale gain for a delay of whole samples; and each limit it leaves out: `InputLimits`, `InputRateLimits`, a PID's or PR's `AntiWindup::limits`, an ESC's `OperatingPointLimits`), gains and the limits it gives constants of the type, no `set_gains` or `set_limits` | Same structure, gains and limits members, `set_gains` and `set_limits` within that structure | The family's runtime, which any design of the same shape fits | `Law` refused, naming `::Dense`: `Law<kRes, T>::Dense law{kRes.as<T>()};`. Repetitive: the buffer its call names, `design::repetitive<MaxPeriod>` |
| LQ (`state_feedback`) | `StateFeedback` holding only the design's nonzeros (K, the integral maps, the target's maps, the demand terms) as constants of the type, each product skipping the exact zeros, and only the limits the design gives (`InputLimits`, `IntegralAction::limits`, `DemandLimit`, `DisturbanceLimits`; an `InputRateLimits` is in the type on every spelling), constants too; no `set_gains` or `set_limits` | The same pattern, the values and the limits members; `set_gains(K)`, `set_gains(res)` and `set_limits` within that structure | `StateFeedback` with dense members: any design of the same shape fits | `Law` refused, naming `::Dense`, the runtime with members |
| MPC | With a filter: the filter on constants, the QP data and the limits in members ([#227](https://github.com/Wetmelon/damp/issues/227)), a box on d̂ only with a `DisturbanceLimits`. On the measured state: members | With a filter: the filter's nonzeros as members (retuned through `law.estimator`), the QP data in members, a box on d̂ only with a `DisturbanceLimits`. On the measured state: the `Law` itself | `MPC` with members | `Law` refused, naming `::Dense` |
| Observers (`observer`, `kalman`, any gain spec), `eso`, the model inverses | The model's and the gain's nonzeros as constants of the type | The same pattern as members; `set_gains(res)` (and an observer's `set_gain(M)`) within it | The runtime with dense members | `Law` refused, naming `::Dense` |
| `observer` with a `KalmanNoise` (`kalman`) | also `::Recursive`, the `KalmanFilter` of the same model and noise, on constants (it has nothing to set) | `::Recursive` the same | | `::Recursive` on members |
| `observer` with `ObserverPoles` or an `ObserverGain` | `::Recursive` names a type that does not compile where it is used, and says why: a gain placed or given has no noise to propagate | the same | | the same |
| `mhe` | `MHE` with members | none yet (a follow-up to [#153](https://github.com/Wetmelon/damp/issues/153)) | `MHE` | members |

A `constexpr` design's `Law` is const by default: its gains and limits are constants of the type, folded into the tick, and it has no `set_gains` or `set_limits`. Its `::Tunable` holds the same structure as members, which `set_gains` and `set_limits` retune within it (`[[nodiscard]] bool`, false and nothing changed when refused). Both hold the design's structure in their type, so assigning another design to either does not compile: a member that a redesign assigns is `Law<kRes, T>::Dense law{kRes.as<T>()};`. Every product skips the design's exact zeros in the source, so a zero gain costs no multiply under any compiler flags.

An option a design leaves out costs its `Law` and `::Tunable` nothing ([#221](https://github.com/Wetmelon/damp/issues/221), [#228](https://github.com/Wetmelon/damp/issues/228)): no code in the tick and no RAM. That covers a limit (`InputLimits`, `InputRateLimits`, a PID's or PR's `AntiWindup::limits`, an LQ law's `IntegralAction::limits` and `DemandLimit`, an OFLQG's or OFMPC's `DisturbanceLimits`, an ESC's `OperatingPointLimits`) and a term (a PID's K_p, b, c, T_f and T_t, an SMC's φ, an STSMC's k_lin and φ, a PR's T_t, an ESC's low-pass at `lp_omega` = 0, a Smith predictor's stale gain for a delay of whole samples). A `::Tunable`'s `set_limits` and `set_gains` refuse to add one later, false and nothing changed: a limit left out reads back unbounded from `limits()`, and setting it unbounded again is taken. The `Law` holds the limits it gives as constants of the type, as its gains, and has no `set_limits` (an MPC's keeps its QP data and limits in members). `::Dense` holds every term and every limit, so a law that must gain a limit at run time is a `::Dense`. A design made at start-up has no structure and no constants: its `Law` is refused where it is constructed, with a message naming `::Dense`, the runtime it deploys as (`Law<kRes, T>::Dense law{kRes.as<T>()};`). The design of a `Law` and a `::Tunable` is checked where it is declared, so their `valid()` is true with no flag and no branch in the tick, on every family whose `Law` has a type of its own (not yet an MPC on the measured state, whose `Law` is its runtime, nor an `MHE`). `checks/pay_for_use.cpp` holds a tick of each family bare and with each option, and `make` fails when a bare tick is not strictly smaller than the same tick with the option.

## Option matrices

One matrix per family, printed from each design's option list by [tools/option_table.py](../tools/option_table.py): the list is `using <design>_options = option_set<…>;` in the design's header, the one its call checks and its refusal names, and [tests/test_option_table.cpp](../tests/test_option_table.cpp) pins it. `make` fails when a matrix differs from the headers, and `make option-table` rewrites them. ✓ means accepted as a trailing option; a blank does not compile. A column is the design whose list it is: `lead_lag` is `lead`, `lag`, `lead_lag` and `lead_lag_direct`, `repetitive` also `repetitive_binomial`, `esc` also `esc_mppt`. Options that cross families (`InputLimits`, the delays, `MeasuredDisturbance`, the disturbance models) appear in each family they apply to.

### SISO laws

<!-- option-matrix: pid pr lead_lag repetitive smc stsmc adrc esc smith_predictor -->
| Option | `pid` | `pr` | `lead_lag` | `repetitive` | `smc` | `stsmc` | `adrc` | `esc` | `smith_predictor` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `InputLimits` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ | ✓ | ✓ |
| `InputRateLimits` | ✓ | ✓ | ✓ |  | ✓ | ✓ | ✓ |  | ✓ |
| `OperatingPointLimits` |  |  |  |  |  |  |  | ✓ |  |
| `DerivativeFilter` | ✓ |  |  |  |  |  |  |  | ✓ |
| `SetpointWeights` | ✓ |  |  |  |  |  |  |  | ✓ |
| `AntiWindup` | ✓ | ✓ |  |  |  |  |  |  | ✓ |
| `Harmonics` |  | ✓ |  |  |  |  |  |  |  |
<!-- /option-matrix -->

- `repetitive`: a plug-in add-on, clamped together with the law it adds to, so it takes no options.
- `smith_predictor`: its four-argument form forwards its options to its primary's `design::pid`, whose list it is; its `InputDelay` is positional.

### LQ and MPC

<!-- option-matrix: state_feedback steady_state_target mpc -->
| Option | `state_feedback` | `steady_state_target` | `mpc` |
| --- | --- | --- | --- |
| `InputLimits` | ✓ | ✓ | ✓ |
| `InputRateLimits` | ✓ | ✓ | ✓ |
| `DisturbanceLimits` | ✓ | ✓ | ✓ |
| `DemandLimit` | ✓ | ✓ |  |
| `IntegralAction` | ✓ | ✓ |  |
| `TrackedOutputs` | ✓ | ✓ | ✓ |
| `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance` or `NoDisturbance` | ✓ | ✓ | ✓ |
| `MeasuredDisturbance` | ✓ | ✓ | ✓ |
| `KalmanNoise` | ✓ | ✓ | ✓ |
| `ObserverPoles` | ✓ | ✓ | ✓ |
| `ObserverGain` | ✓ | ✓ | ✓ |
| `InputDelay` | ✓ | ✓ | ✓ |
| `OutputDelay` | ✓ | ✓ | ✓ |
| `Handover` | ✓ | ✓ |  |
| `OutputLimits` |  | ✓ | ✓ |
| `StateLimits` |  | ✓ | ✓ |
| `DareCost`, `InvariantSet` or `TerminalWeight` |  | ✓ | ✓ |
| `QPIterations` |  | ✓ | ✓ |
| `InnovationRecord` | ✓ | ✓ | ✓ |
<!-- /option-matrix -->

- Positional, never options: `state_feedback`'s weights (`LQRWeights`, `Poles` or `Gain`) and `mpc`'s `MPCWeights`.
- A disturbance model on `state_feedback` and `mpc` needs a filter (`KalmanNoise`, `ObserverPoles` or `ObserverGain`).
- `steady_state_target` takes every option of `state_feedback` and `mpc`, so a law's pack fits its target and gives the target the law holds. An `IntegralAction` is read: an LQI's target under a `MeasuredDisturbance` holds the outputs it integrates at 0. The rest leave the target as it is and are ignored: a filter spec, the limits, `DemandLimit`, `Handover`, `InnovationRecord`, the terminal option and `QPIterations` (a limit bounds the command or the plan about the target, not the target).
- The delays are options of the `(plant, Ts, …)` form only. `OutputDelay` and `InnovationRecord` on `state_feedback` and `mpc` need a filter.
- `mpc` refuses a `Handover` with a message of its own: an MPC hands over from the input `track()` holds.

### Model inverses

<!-- option-matrix: state_feedforward output_inverse -->
| Option | `state_feedforward` | `output_inverse` |
| --- | --- | --- |
| `TrackedOutputs` |  | ✓ |
| `InputDelay` | ✓ | ✓ |
<!-- /option-matrix -->

- The delay is an option of the `(plant, Ts, …)` form only: the inverse is the delayed model's, its state the plant's then N delay states per input.
- `output_inverse`'s controlled outputs are a `TrackedOutputs`, one per input; left out, every output, on a plant with as many outputs as inputs.

### Estimators

<!-- option-matrix: observer kalman mhe eso rls first_order_plant_estimator dob classical_dob pll encoder_tracker relay_test -->
| Option | `observer` | `kalman` | `mhe` | `eso` | `rls` | `first_order_plant_estimator` | `dob` | `classical_dob` | `pll` | `encoder_tracker` | `relay_test` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `InputLimits` |  |  |  |  |  |  |  |  | ✓ |  | ✓ |
| `DisturbanceLimits` |  |  |  |  |  |  | ✓ | ✓ |  |  |  |
| `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance` or `NoDisturbance` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |
| `MeasuredDisturbance` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |
| `InputDelay` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |
| `OutputDelay` | ✓ | ✓ | ✓ |  |  |  |  |  |  |  |  |
| `StateLimits` |  |  | ✓ |  |  |  |  |  |  |  |  |
| `QPIterations` |  |  | ✓ |  |  |  |  |  |  |  |  |
| `RecursiveArrival` |  |  | ✓ |  |  |  |  |  |  |  |  |
| `ParameterLimits` |  |  |  |  | ✓ | ✓ |  |  |  |  |  |
| `InitialEstimate` |  |  |  |  | ✓ | ✓ |  |  |  | ✓ |  |
| `InnovationDeadband` |  |  |  |  |  |  | ✓ |  |  |  |  |
| `InnovationRecord` | ✓ | ✓ |  |  |  |  |  |  |  |  |  |
| `InterpolatePosition` |  |  |  |  |  |  |  |  |  | ✓ |  |
| `OperatingPoint` |  |  |  |  |  |  |  |  |  |  | ✓ |
| `LimitCycle` |  |  |  |  |  |  |  |  |  |  | ✓ |
| `Timeout` |  |  |  |  |  |  |  |  |  |  | ✓ |
<!-- /option-matrix -->

- Positional, never options: the gain spec, a `KalmanNoise` (`observer`, `kalman`, `mhe`), `ObserverPoles` or an `ObserverGain` (`observer`). Among the options it does not compile, with a message of its own.
- `kalman` is `observer` with a `KalmanNoise`, under its searchable name: `ObserverPoles` or an `ObserverGain` in its slot does not compile, and the message names `observer`.
- The delays are options of the `(plant, Ts, …)` form only.

The weights and rules are positional and never options (`kind::Weights`: `LQRWeights`, `Poles`, `Gain`; `kind::Rule`: `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`). Among `state_feedback`'s options they are "given twice" and do not compile; `pid` says the same of a rule, and the other calls refuse them as a type they do not take.

## Shared options

Each option's struct, as defined. The per-design sections say what each does in that design.

| Option | Header | Fields (default) | Constraints |
| --- | --- | --- | --- |
| `InputLimits<NU, T>` | [design/input_limits.hpp](../inc/damp/design/input_limits.hpp) | `T lower[NU]`, `T upper[NU]` (an end left out: unbounded) | Written flat, one entry per input: `InputLimits{.lower = {-12.0}, .upper = {12.0}}`. Entry count ≠ the plant's inputs: compile error. An end NaN or ±Inf, or lower > upper: `invalid_parameter` |
| `InputRateLimits<NU, T>` | same | `T lower[NU]`, `T upper[NU]`, per second (left out: unbounded) | As `InputLimits`. A rate in u's units per second: each tick's move is at most the rate times T_s, or times the measured dt on `PIDController::step(r, y, dt)`; an unbounded end stays unbounded over any period. A SISO law clamps its move from the input applied last tick (its last command, `u_sat − u_ff` after a `back_calculate`, the `u` of a `track`; 0 after construction and `reset`), then its command into the `InputLimits`, which win where the two do not meet, and its memory holds against both; `design::esc` refuses it (a move limit would clip the dither) |
| `DemandLimit<M, T>` | [toolbox/bounds.hpp](../inc/damp/toolbox/bounds.hpp) | `size_t state` (required), `size_t outer[M]`, `T lower` (−max), `T upper` (+max) | `.state` a plant state not among its own `.outer`; `.outer` indices < NX + NI, each once, M ≥ 1 (compile); box valid. Else `invalid_parameter` |
| `IntegralAction<TQ, T, NL>` | [controllers/state_feedback_types.hpp](../inc/damp/controllers/state_feedback_types.hpp) | `TQ Q` (required), `Bounds<NI, T> limits` (unbounded), `T tracking_time` (0), `size_t outputs[NL]` (last; left out, NL = 0: every output, which needs NI = NY) | No list with NI ≠ NY, or a list of other than NI: compile error. See `state_feedback`. Inside a template clang does not deduce `.Q` from a literal (llvm #114870): name the type, `IntegralAction<double>{.Q = 80.0}`, and with a list `IntegralAction<double, double, 1>{…}` |
| `TrackedOutputs<NZ>` | [design/steady_state_target.hpp](../inc/damp/design/steady_state_target.hpp) | `size_t outputs[NZ]`; `TrackedOutputs{}` (NZ = 0) lists none: every output | Each index < NY, once (`bad_weights`); NZ (or NY for none listed) ≤ NU (compile) |
| `InputDisturbance<NZ>` | [design/disturbance.hpp](../inc/damp/design/disturbance.hpp) | `size_t outputs[NZ]` (none: every measured output held) | d adds to u: B_d = B, C_d = D, one per input |
| `OutputDisturbance<NZ>` | same | as above | A bias on each reading: B_d = 0, C_d = I, one per output |
| `PlantDisturbance<NZ>` | same | as above | B_d = G, C_d = H, one per column of G; needs a plant that names both, NV == NW > 0 (compile) |
| `CustomDisturbance<NX, NY, ND, NZ, T>` | same | `Matrix<NX, ND> Bd`, `Matrix<NY, ND> Cd` (left out: NY = 0, C_d = 0), `size_t outputs[NZ]` | Sizes and scalar the plant's (compile); not finite: `bad_weights`. B_d in the plant's time domain |
| `NoDisturbance` | same | none | The default: the plain filter on x |
| `MeasuredDisturbance<NX, NM, T>` | same | `Matrix<NX, NM> Bd` | NX rows, the plant's scalar (compile); not finite: `bad_weights`. B_d in the plant's time domain; it enters the plant, not delay states or readings |
| `KalmanNoise<NW, NV, T, ND>` | [estimation/kalman.hpp](../inc/damp/estimation/kalman.hpp) | `process` (I), `measurement` (I), `disturbance` (I) | `process`: covariance per step on a discrete plant, PSD density on a continuous one (Van Loan over Ts). `measurement`: variance per reading, no Ts scaling, either plant. `disturbance`: d's random walk, plant's time domain. As an option its sizes come from its fields (a scalar is 1 × 1), so with a disturbance model it must carry `.disturbance`; as `observer`'s, `kalman`'s or `mhe`'s positional argument (designated braces) it is sized from the plant and options, and a field left out is the identity |
| `ObserverPoles<N, T>` | [estimation/observer.hpp](../inc/damp/estimation/observer.hpp) | `complex<T> poles[N]` | One per plant state and disturbance state (compile); conjugates adjacent. s-plane [rad/s] on the `Ts` form (mapped z = e^{sTs}), z-plane on a discrete plant. Not finite: `invalid_parameter`. As `observer`'s positional argument, plain braces `{p…}` |
| `ObserverGain<NX, NY, T>` | same | `Matrix<NX, NY, T> M` | The innovation gain on the filter's model: one row per plant state, delay state and disturbance state, one column per reading (compile). Not finite: `invalid_parameter`; (I − M·C)·A not Schur stable on the model: `not_stabilizable`. Its sizes come from M (a scalar is 1 × 1) |
| `InputDelay<N, S>` | [systems/discretization.hpp](../inc/damp/systems/discretization.hpp) | `S seconds` (0); `InputDelay{θ}` is N = 1 | 0 ≤ θ ≤ N·Ts, else `invalid_parameter`. `S` a scalar (every input) or `ColVec<NU>` (per input). N delay states per input |
| `OutputDelay<N, S>` | same | `S seconds` (0) | 0 ≤ θ ≤ N·Ts. `S` a scalar or `ColVec<NY>` |
| `Handover` | [controllers/state_feedback_types.hpp](../inc/damp/controllers/state_feedback_types.hpp) | `double fade_time` (0) | Finite and > 0, else `invalid_parameter` (so `Handover{}` is refused) |
| `OutputLimits<NYC, T>` | [controllers/mpc.hpp](../inc/damp/controllers/mpc.hpp) | `size_t outputs[NYC]`, `ColVec lower` (−max), `upper` (+max), `lower_ecr` (1), `upper_ecr` (1) | NYC ≥ 1 (compile). Index < NY, once; box valid: `invalid_parameter`. ECR finite ≥ 0: `bad_weights`. ECR 0 makes that side hard |
| `StateLimits<NXC, T>` | [design/state_limits.hpp](../inc/damp/design/state_limits.hpp) | `size_t states[NXC]`, `lower`, `upper`, `lower_ecr` (1), `upper_ecr` (1) | As `OutputLimits`, on states |
| `DareCost` | [controllers/mpc.hpp](../inc/damp/controllers/mpc.hpp) | none | Terminal kind: what no terminal option gives, spelled |
| `TerminalWeight<TQ>` | same | `TQ Qy` (left out: `MPCWeights::Qy`) | Terminal kind. A scalar on one output or NY × NY, from its value (compile); symmetric PSD, else `bad_weights` |
| `InvariantSet<NT_max, T>` | same | `T target_margin` (0.05) | NT_max ≥ 1 (compile): the room for the set's rows. 0 < margin < 1, else `invalid_parameter` |
| `QPIterations` | [design/qp.hpp](../inc/damp/design/qp.hpp) | `size_t budget` (0) | 0 (also `QPIterations{}`): `invalid_parameter` |
| `RecursiveArrival` | [estimation/mhe.hpp](../inc/damp/estimation/mhe.hpp) | none | Kind `kind::ArrivalCost` |
| `InnovationRecord` | [estimation/kalman.hpp](../inc/damp/estimation/kalman.hpp) | none | A filter's `constexpr` `Law` and `::Tunable` keep its last innovation for `innovation()`, which without it they hold none of and do not compile; `::Dense` always keeps it. On `state_feedback` and `mpc`, with a filter only (compile) |
| `DerivativeFilter<T>` | [design/pid_design.hpp](../inc/damp/design/pid_design.hpp) | `T Tf` (0: unfiltered) [s] | Finite ≥ 0, else `invalid_parameter` |
| `SetpointWeights<T>` | same | `T b` (1), `T c` (1) | Finite, else `invalid_parameter` |
| `AntiWindup<T>` | [design/anti_windup.hpp](../inc/damp/design/anti_windup.hpp) | `T tracking_time` (0: conditional integration) [s], `Bounds<1, T> limits` (unbounded), on the law's memory in u's units: a PID's I term, a PR's resonant sum | tracking_time finite ≥ 0; limits a box, on a PR one that holds 0. Else `invalid_parameter`. The LQ designs' tracking time is `IntegralAction`'s: there the integrators are the option |
| `ParameterLimits<NP, T>` | [estimation/rls.hpp](../inc/damp/estimation/rls.hpp) | `T lower[NP]`, `T upper[NP]` (an end left out: unbounded) | As `InputLimits`, one entry per parameter: `ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}}`. Entry count ≠ NP: compile error. An end NaN or ±Inf, or lower > upper: `invalid_parameter`. The box an RLS projects θ into (`RlsLimits::parameters` at run time) |
| `InitialEstimate<NP, T>` | [design/options.hpp](../inc/damp/design/options.hpp) | `T values[NP]` (0) | One entry per parameter, `InitialEstimate{{2.0, 0.1}}`; count ≠ NP: compile error. Not finite: `invalid_parameter`. Projected into the `ParameterLimits` |
| `DisturbanceLimits<ND, T>` | [design/input_limits.hpp](../inc/damp/design/input_limits.hpp) | `T lower[ND]`, `T upper[ND]` (an end left out: unbounded) | As `InputLimits`, one entry per disturbance (a DOB has one). An end NaN or ±Inf, or lower > upper: `invalid_parameter`. The box a DOB clamps d̂ into (`DOBLimits::disturbance` at run time) |
| `InnovationDeadband<T>` | [estimation/dob.hpp](../inc/damp/estimation/dob.hpp) | `T threshold` (0: none) | Finite ≥ 0, else `invalid_parameter`. An innovation smaller in magnitude is taken as 0 |
| `InterpolatePosition` | [encoder/tracker.hpp](../inc/damp/encoder/tracker.hpp) | none | An EncoderTracker's `position()` is its loop's sub-count estimate |
| `OperatingPoint<T>` | [estimation/relay_autotune.hpp](../inc/damp/estimation/relay_autotune.hpp) | `T setpoint` (0), `T bias` (0) | Finite, else `invalid_parameter` |
| `LimitCycle<T>` | same | `size_t warmup` (2), `size_t measure` (6), `T period_tolerance` (0.05) | measure ≥ 2, tolerance finite > 0, else `invalid_parameter` |
| `Timeout<T>` | same | `T seconds` (30) | Finite > 0, else `invalid_parameter` |
| `Harmonics<N>` | [controllers/pr.hpp](../inc/damp/controllers/pr.hpp) | `size_t orders[N]`, `Harmonics{{1, 5, 7}}` | N ≥ 1 (compile); an order 0, one listed twice or below the one before it (a set, increasing), or h·ω₀·Ts ≥ π: `invalid_parameter` |

A `Bounds<N, T>` ([toolbox/bounds.hpp](../inc/damp/toolbox/bounds.hpp)) is `{ColVec lower = −max, ColVec upper = +max}`: unbounded by default, `valid()` when both ends are finite and lower ≤ upper.

---

## SISO laws

Every SISO runtime is checked against the SISO runtime contract ([#157](https://github.com/Wetmelon/damp/pull/157), `tests/test_contract.cpp`): `limits()`/`set_limits()` refusing a bad box, `track(…)`, `last_command()`, `valid()`, built from its design's result. Every SISO law but the ESC and the repetitive add-on takes an `InputRateLimits`, its limits' `input_rate`, a rate per second: the move from the input applied last tick is clamped to the rate times the tick's period, then the command into the `InputLimits`, and the law's memory holds against both clamps as against one reported with `back_calculate`, which moves the next move's base to `u_sat − u_ff`, as `track(u, …)` moves it to `u`. The ESC tracks with `track(u)`, and the repetitive add-on holds no limits. `design::pid` and `design::smith_predictor` take `Ts` as `damp::type_identity_t<T>` (T from the model or gains); the others take a plain `T Ts`, so T is deduced from the spec and `Ts` together and a braced spec takes T from `Ts`.

### `design::pid`

[design/pid_design.hpp](../inc/damp/design/pid_design.hpp) · runtime [controllers/pid.hpp](../inc/damp/controllers/pid.hpp)

```cpp
design::pid(const FOPDT<T>& model, type_identity_t<T> Ts, const Rule& rule, opts...);               // SIMC, AMIGO
design::pid(const Ultimate<T>& model, type_identity_t<T> Ts, const Rule& rule, opts...);            // LoopShape, AMIGO
design::pid(const StateSpace<NX, 1, 1, T, NW, NV>& plant, type_identity_t<T> Ts, const Rule& rule, opts...); // LoopShape, PolePlacement, Poles
design::pid(const TransferFunction<NN, ND, T>& plant, type_identity_t<T> Ts, const Rule& rule, opts...);    // LoopShape, PolePlacement, Poles
design::pid(const Parallel<T>& gains, type_identity_t<T> Ts, opts...);                               // gains you have
design::pid(const Standard<T>& gains, type_identity_t<T> Ts, opts...);
```

```cpp
constexpr auto kTemp = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, 0.5, design::SIMC{.tau_c = 4.0},
                                   design::InputLimits{.lower = {0.0}, .upper = {100.0}});
static constinit Law<kTemp, float> heater; // each tick: u = heater.step(r, y);
```

The motor pack's current loop is this call: `motor::current_loop_pi(L, R, ω_c, Ts, opts...)` ([motor/foc.hpp](../inc/damp/motor/foc.hpp), opt-in) is `design::pid(Parallel{.Kp = ω_c·L, .Ki = ω_c·R}, Ts, opts...)`, the internal-model gains on 1/(L s + R) (ODrive's) at every bandwidth, its options `design::pid`'s, and `FOController` takes each axis's result.

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `model` | `FOPDT<T>{K, L, tau}` | K·e^{−Ls}/(τs + 1): K static gain, L [s] dead time, τ [s] | K, τ | K finite ≠ 0 (< 0 reverse-acting); L ≥ 0 (AMIGO: > 0); τ > 0 → `invalid_parameter` |
| | `Ultimate<T>{Ku, Tu, K}` | A relay test's ultimate gain, period [s], and static gain (AMIGO only; 0: unknown) | Ku, Tu | Ku, Tu finite > 0; AMIGO: K known and K·Ku > 1 → `invalid_parameter` |
| | `StateSpace<NX, 1, 1, T>` | A continuous SISO plant (`Ts == 0`) | | NU = NY = 1 (compile); a discrete plant → `invalid_sample_time` |
| | `TransferFunction<NN, ND, T>` | num(s)/den(s), read as continuous | | den[0] = 0 → `invalid_parameter` |
| `gains` | `Parallel<T>{Kp, Ki, Kd}` | Kp + Kᵢ/s + K_d s; Kᵢ [1/s], K_d [s] | Kp | Finite → `invalid_parameter` |
| | `Standard<T>{Kp, Ti, Td}` | Kp(1 + 1/(Tᵢs) + T_d s); Tᵢ = 0: no integral | Kp | Tᵢ, T_d finite ≥ 0 → `invalid_parameter` |
| `Ts` | `type_identity_t<T>` | [s] the law's sample period | ✓ | Finite > 0 → `invalid_sample_time` |
| `rule` | see below | The tuning rule | ✓ (with a model) | A rule that does not fit the model does not compile |

| Rule | Fields (default) | Models | Notes |
| --- | --- | --- | --- |
| `SIMC<T>` | `tau_c` [s], `mode` (`PIDMode::PI`) | `FOPDT` | Kp = τ/(K(τ_c + L)), Tᵢ = min(τ, 4(τ_c + L)); PD/PID derivative K_d = Kp·L/2 (a heuristic). τ_c + L > 0 |
| `AMIGO` | none | `FOPDT`; `Ultimate` with `.K` | A PI only; a `DerivativeFilter` does not compile |
| `LoopShape<T>` | `wc` [rad/s], `phase_margin` [deg] (60), `mode` (`PIDMode::PID`) | `StateSpace`/`TransferFunction` with a pole; `Ultimate` | On a plant: fit at ωc, closed loop certified (`not_stabilizable` otherwise). On an `Ultimate`: `.wc` stays 0 (else `invalid_parameter`), PD or PID; a PI → `not_placeable`, a P → `not_stabilizable`; not certified |
| `PolePlacement<T>` | `omega` [rad/s], `zeta` (1), `omega_i` [rad/s] (0) | All-pole 1st order (PI) or 2nd order (PD; PID with ωᵢ > 0) | Derivative filter pole at −10ω; a `DerivativeFilter` does not compile. D ≠ 0 or a finite zero → `invalid_parameter` |
| `Poles{p…}` | s-plane poles | All-pole 1st order | Two (PI) or three (PID), exact at Ts; a `DerivativeFilter` does not compile |

#### Options

| Option | Effect | Refusals |
| --- | --- | --- |
| `InputLimits` | The command's limits (`PIDLimits::input`); the integral holds against the clamp | One input (compile); not a box → `invalid_parameter` |
| `InputRateLimits` | The command's rate per second (`PIDLimits::input_rate`): its move is clamped to the rate times T_s, before the `InputLimits`; the integral holds against it too. Times the measured dt on `step(r, y, dt)` | As `InputLimits` |
| `DerivativeFilter{.Tf}` | K_d s/(1 + T_f s). With gains and SIMC it is the law's filter; LoopShape fits the law with it | Refused at compile time with AMIGO, PolePlacement, Poles |
| `SetpointWeights{.b, .c}` | u = Kp(b·r − y) + I + K_d d/dt(c·r − y). Replaces PolePlacement's c = 0; LoopShape raises ωc to keep the 1-DOF bandwidth | Not finite → `invalid_parameter` |
| `AntiWindup{.tracking_time, .limits}` | T_t > 0: back-calculation, min(T_s/T_t, 1) of the clamp's excess per tick; 0: conditional integration. `.limits` clamps the I term (`PIDLimits::integral`) | See above |

`IntegralAction` does not compile here ("This law's memory is a term of its command…"). With `Parallel` or `Standard`, a rule among the options does not compile.

#### Output

| Field | Type | Meaning |
| --- | --- | --- |
| `gains` | `PIDGains<T>{Kp, Ki, Kd, tracking_time = 0, b = 1, c = 1, Tf = 0}` | The continuous gains; `to_tf()`, `to_tf_ff()`, `eval_fb(w)`, `eval_ff(w)`, `to_ss()` |
| `limits` | `PIDLimits<T>{Bounds<1> input, Bounds<1> input_rate, Bounds<1> integral}` | The limits the law starts with |
| `Ts` | `T` | [s] |
| `success`, `status` | `bool`, `DesignStatus` | Plus `explicit operator bool()`, `.as<U>()` |

Refusals beyond the inputs: a gain not finite, or a per-tick coefficient (Kᵢ·Ts, K_d/(Ts + T_f), 1/T_t) that overflows → `invalid_parameter`; LoopShape and the placements add `singular`, `not_placeable`, `not_stabilizable`.

#### Runtime

`PIDController<T = float, PIDMode Mode = PIDMode::PID, Gains = void>`; aliases `PController<T>`, `PIController<T>`, `PDController<T>` (the mode). CTAD `PIDController pid{res}` is a PID; `PIController pi{res}` a PI. Non-explicit from `PIDResult<T>` or `PIDResult<U>`. A mode that cannot realize a gain (K_d ≠ 0 on a PI, Kᵢ ≠ 0 on a P or PD) does not compile when constant-evaluated.

- Ticks: `step(r, y)` at `Ts`; `step(r, y, dt)` at a measured period; `track(u, r, y)`, `track(u, r, y, dt)`; `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `integral()`, `set_integral(v)`, `derivative()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()`, `set_gains(g)` (gains as members), `limits()`, `set_limits(lim)`.

`Law<kRes, T>` of a `constexpr` design: `PIDController` of the narrowest mode (K_d = 0 a PI, Kᵢ = 0 a PD, both a P) and of the terms its gains hold, gains and limits constants of the type. A term the design leaves out is no member and no code: K_p = 0, a setpoint weight b or c at an exact 1 or 0, T_f = 0 (no filter pole), T_t = 0 (conditional integration alone). No `set_gains` or `set_limits`. `::Tunable`: the same structure, gains and limits members; its `set_gains` refuses a gain that leaves that structure, false and nothing changed. `::Dense`: `PIDController<T>`, the full PID, every gain settable.

### `design::pr`

[controllers/pr.hpp](../inc/damp/controllers/pr.hpp)

```cpp
design::pr(const PRSpec<T>& spec, T Ts, opts...); // → PRResult<T, NH>, NH the Harmonics' count, else 1
```

```cpp
constexpr auto kCurrent = design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, 1e-4,
                                     design::InputLimits{.lower = {-400.0}, .upper = {400.0}}, design::AntiWindup{.tracking_time = 2e-3});
constexpr auto kBank = design::pr({.Kp = 0.5, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 5.0}, 1e-4, design::Harmonics{{1, 5, 7}});
```

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `spec.Kp` | `T` | Proportional gain | ✓ | Finite → `invalid_parameter` |
| `spec.Ki` | `T` | Resonant gain at ω₀ | ✓ | Finite |
| `spec.w0` | `T` | [rad/s] Resonant frequency (the fundamental in a bank) | ✓ | > 0; h·ω₀·Ts < π for each harmonic h |
| `spec.wc` | `T` | [rad/s] Resonant bandwidth (0: ideal PR) | | ≥ 0 |
| `Ts` | `T` | [s] | ✓ | Finite > 0 → `invalid_sample_time` |

Coefficients not finite → `invalid_parameter`.

#### Options

| Option | Effect | Refusals |
| --- | --- | --- |
| `InputLimits` | `PRLimits::input` | One input (compile); not a box → `invalid_parameter` |
| `InputRateLimits` | `PRLimits::input_rate`: the command's rate per second, its move a tick at most the rate times T_s; the resonators hold against it | As `InputLimits` |
| `AntiWindup{.tracking_time, .limits}` | T_t > 0 (`PRGains::tracking_time`): back-calculation, min(T_s/T_t, 1) of a clamp's excess per tick; 0: the resonant terms hold. `.limits` clamps the resonant terms' sum, in u's units (`PRLimits::resonant`) | T_t not finite or < 0, `.limits` not a box or without 0 → `invalid_parameter` |
| `Harmonics{{h…}}` | A bank of resonators at h·ω₀, sizing NH | Order 0 or h·ω₀·Ts ≥ π → `invalid_parameter` |

#### Output

`PRResult<T = double, size_t NH = 1>`: `PRGains<T> gains{Kp, Ki, w0, wc, tracking_time}` (the spec's, and the `AntiWindup`'s T_t, 0 without one), `array<size_t, NH> harmonics` ({1} without `Harmonics`), `PRLimits<T> limits{Bounds<1> input, Bounds<1> input_rate, Bounds<1> resonant}`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`, `resonator(i)`, `to_ss()`, `to_tf()`, `to_discrete_ss()` (Tustin, pre-warped). `static constexpr size_t resonators = NH`.

#### Runtime

`PRController<T = float, size_t NH = 1, Gains = void>`, CTAD from the result.

- Ticks: `step(e)`, `step(r, y)`; `track(u, e)`, `track(u, r, y)`; `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `resonant()`, `harmonics()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()`, `set_gains(g)` (`PRGains`, its `tracking_time` too), `set_frequency(w0)`, `limits()`, `set_limits(lim)`.

`Law` spellings as the SISO row; the `Law` has no `set_gains` and no `set_frequency`, its `::Tunable` both.

### `design::lead`, `lag`, `lead_lag`, `lead_lag_direct`

[controllers/lead_lag.hpp](../inc/damp/controllers/lead_lag.hpp)

```cpp
design::lead(const LeadSpec<T>& spec, T Ts, opts...);                // → LeadLagResult<T, 1>
design::lag(const LagSpec<T>& spec, T Ts, opts...);                  // → LeadLagResult<T, 1>
design::lead_lag(const LeadLagSpec<T>& spec, T Ts, opts...);         // → LeadLagResult<T, 2>: the lead, then the lag
design::lead_lag_direct(const LeadLagGains<T>& gains, T Ts, opts...); // → LeadLagResult<T, 1>
```

```cpp
constexpr auto kLead = design::lead({.phase_max = 0.5, .wc = 100.0}, 1e-3);
constexpr auto kLeadLag = design::lead_lag({.phase_max = 0.6, .wc = 20.0, .dc_gain_boost = 10.0}, 1e-3);
```

#### Inputs

| Spec | Fields (default) | Meaning, units | Constraints → `invalid_parameter` |
| --- | --- | --- | --- |
| `LeadSpec<T>` | `phase_max`, `wc` | [rad] phase lead at ωc; [rad/s] | 0 < φ < π/2; ωc > 0. α = (1 − sin φ)/(1 + sin φ), z = ωc√α, p = ωc/√α, K = 1/√α |
| `LagSpec<T>` | `dc_gain_boost`, `wc`, `margin_factor` (10) | DC gain factor; [rad/s] crossover to stay below; how far below ωc the zero sits | boost > 1; ωc > 0; margin > 0. z = ωc/margin, p = z/boost, K = 1 |
| `LeadLagSpec<T>` | `phase_max`, `wc`, `dc_gain_boost`, `margin_factor` (10) | Both sections | Both rules |
| `LeadLagGains<T>` | `K`, `z`, `p` | K(s + z)/(s + p) with K the high-frequency gain; [rad/s] | K finite; z, p finite > 0 |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time` |

A section's coefficients not finite → `invalid_parameter`.

#### Options

| Option | Effect | Refusals |
| --- | --- | --- |
| `InputLimits` | `LeadLagLimits::input`, the law's output | One input (compile); not a box → `invalid_parameter` |
| `InputRateLimits` | `LeadLagLimits::input_rate`: the output's rate per second, its move a tick at most the rate times T_s; the last section runs on the clamped output | As `InputLimits` |

#### Output

`LeadLagResult<T = double, size_t NS = 1>`: `array<LeadLagGains<T>, NS> gains`, `LeadLagLimits<T> limits{Bounds<1> input, Bounds<1> input_rate}`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`, `to_tf()`, `to_ss()`, `to_discrete_ss(method = Tustin)`. `static constexpr size_t sections = NS`.

#### Runtime

`LeadLagController<T = float, size_t NS = 1, Gains = void>`, CTAD from the result; the sections in series.

- Ticks: `step(e)`, `step(r, y)`; `track(u, e)`, `track(u, r, y)`; `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()` and `set_gains(array)` (every section), `limits()`, `set_limits(lim)`.

### `design::repetitive`, `repetitive_binomial`

[controllers/repetitive.hpp](../inc/damp/controllers/repetitive.hpp)

```cpp
design::repetitive<MaxPeriod = 0>(const RepetitiveSpec<T>& spec, T Ts, opts...);              // → RepetitiveResult<T, 0, MaxPeriod>: scalar robustness filter
design::repetitive_binomial<M, MaxPeriod = 0>(const RepetitiveSpec<T>& spec, T Ts, opts...);  // → RepetitiveResult<T, M, MaxPeriod>: binomial filter, 2M + 1 taps
```

```cpp
constexpr auto kRep = design::repetitive({.w0 = 2.0 * pi * 50.0}, 1e-4); // 50 Hz at 10 kHz: N = 200
```

No trailing options: the law is a plug-in added to another law's command, clamped with it. An option does not compile, its list empty.

#### Inputs

| Parameter | Type (default) | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `spec.w0` | `T` (required) | [rad/s] Fundamental; N = round(2π/(ω₀·Ts)) samples per period | N ≥ 2 → else `invalid_parameter` |
| `spec.gain` | `T` (1) | k_rc, the learning gain | 0 < k ≤ 2 (how much of it is stable is the plant's) |
| `spec.q` | `T` (1) | The robustness filter's DC gain | 0 < q ≤ 1 (+ rounding slack) |
| `spec.lead` | `T` (0) | [s] Phase lead; m = round(lead/Ts) samples, a lead within roundoff of a whole number of samples read as that number (as `InputDelay`'s θ), reported as `config.lead_samples` | ≥ 0, finite, m + M < N → else `invalid_parameter` |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time` |
| `M` | template | Binomial half-width; taps q·C(2M, M + i)/4^M | |
| `MaxPeriod` | template (0) | The buffer a design made at start-up runs on, N + M at most | N + M > MaxPeriod (when > 0) → `invalid_parameter` |

#### Output

`RepetitiveResult<T = double, size_t MaxQHalf = 0, size_t MaxPeriod = 0>`: `RepetitiveConfig<T, MaxQHalf> config{period, gain, q_filter, lead_samples, q_half, q_side}` (the period N and the lead m in samples), `success`, `status`; `operator bool`, `.as<U>()`. No `Ts` field. `static constexpr size_t q_half_max = MaxQHalf`, `period_max = MaxPeriod`.

#### Runtime

`RepetitiveController<size_t MaxPeriod, T = float, size_t MaxQHalf = 0, Gains = void>` (MaxPeriod ≥ 2; no CTAD). `valid()` needs `period + q_half ≤ MaxPeriod`.

- Ticks: `step(e)`, `track(u, e)`, `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `config()`, `valid()`, `reset()`. No limits, no `gains()`/`set_gains()`.

`Law<kRes, T>` of a `constexpr` kRes: a `RepetitiveController<max(2, period + q_half), T, M>`; its tuning constants of the type; `::Tunable` and `::Dense` the same buffer with members. Of a design made at start-up: its `::Dense`, the `RepetitiveController<MaxPeriod, T, M>` its call names, `design::repetitive<MaxPeriod>(…)` (none named does not compile, and says so); its `Law` is refused.

### `design::smc`

[controllers/smc.hpp](../inc/damp/controllers/smc.hpp)

```cpp
design::smc(const SMCGains<T>& gains, T Ts, opts...); // → SMCResult<T>
```

```cpp
constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, 1e-3,
                                  design::InputLimits{.lower = {-2.0}, .upper = {2.0}});
```

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → `invalid_parameter` |
| --- | --- | --- | --- | --- |
| `gains.lambda` | `T` | [1/s] surface slope, s = λe + ė | ✓ | > 0 |
| `gains.k` | `T` | Switching gain, above the bound on the lumped disturbance on ÿ | ✓ | > 0 |
| `gains.b0` | `T` | Input gain of ÿ = f + b₀u (< 0: a reverse-acting plant, the relay k/b₀ turned around) | ✓ | Finite ≠ 0 |
| `gains.phi` | `T` | Boundary layer φ (0: sign(s), > 0: sat(s/φ)) | | ≥ 0 |
| `Ts` | `T` | [s] | ✓ | Finite > 0 → `invalid_sample_time` |

k/b₀, 1/Ts or 1/φ not finite → `invalid_parameter`.

#### Options

`InputLimits` (`SMCLimits::input`) and `InputRateLimits` (`SMCLimits::input_rate`, the rate per second, times T_s a tick: the relay's jumps become ramps), one input each. Anything else does not compile.

#### Output

`SMCResult<T = double>`: `SMCGains<T> gains`, `SMCLimits<T> limits{Bounds<1> input, Bounds<1> input_rate}`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`, `to_tf()` (boundary-layer linearization).

#### Runtime

`SMCController<T = float, Gains = void>`, CTAD from the result.

- Ticks: `step(r, y)`, `track(u, r, y)`, `back_calculate(u_sat, u_ff = 0)` (the law keeps only the last error, which no clamp winds up: it records the next move's base alone).
- State: `last_command()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()`, `set_gains(g)`, `limits()`, `set_limits(lim)`.

### `design::stsmc`

[controllers/stsmc.hpp](../inc/damp/controllers/stsmc.hpp)

```cpp
design::stsmc(const STSMCSpec<T>& spec, T Ts, opts...);   // gains from a disturbance bound
design::stsmc(const STSMCGains<T>& gains, T Ts, opts...); // gains you have
```

```cpp
constexpr auto kSt = design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, 1e-3, design::InputLimits{.lower = {-1.0}, .upper = {1.0}});
```

#### Inputs

| Struct | Fields (default) | Meaning, units | Constraints → `invalid_parameter` |
| --- | --- | --- | --- |
| `STSMCSpec<T>` | `disturbance_bound` (required), `lambda` (0), `k_lin` (0), `phi` (0), `gain_margin` (1) | L, the bound on the disturbance's rate; k₁ = m·1.5√L, k₂ = m·1.1·L | L > 0; margin finite ≥ 1 |
| `STSMCGains<T>` | `k1`, `k2` (required), `lambda` (0), `k_lin` (0), `phi` (0) | Gain on abs(s)^½·sign(s); on ∫sign(s); [1/s] slope of σ = −(λe + ė) (0 when you supply s); the generalized STA's linear gain; smoothed-sign half-width | k₁, k₂ > 0; λ, k_lin, φ ≥ 0 |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time` |

#### Options

`InputLimits` (`STSMCLimits::input`) and `InputRateLimits` (`STSMCLimits::input_rate`, the rate per second, times T_s a tick); the integral state holds against both. One input each.

#### Output

`STSMCResult<T = double>`: `STSMCGains<T> gains`, `STSMCLimits<T> limits{Bounds<1> input, Bounds<1> input_rate}`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`.

#### Runtime

`STSMCController<T = float, Gains = void>`, CTAD from the result.

- Ticks: `step(r, y)`, `step_sliding(s)`; `track(u, r, y)`, `track_sliding(u, s)`; `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `integral_state()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()`, `set_gains(g)`, `limits()`, `set_limits(lim)`.

### `design::adrc`

[controllers/adrc.hpp](../inc/damp/controllers/adrc.hpp)

```cpp
design::adrc<NX>(const ADRCGains<T>& gains, T Ts, opts...); // NX = 1 or 2 (compile) → ADRCResult<NX, T>
```

```cpp
constexpr auto kAdrc = design::adrc<2>({.wc = 10.0, .wo = 50.0, .b0 = 1.0}, 1e-3, design::InputLimits{.lower = {-2.5}, .upper = {2.5}});
```

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `NX` | template | Plant order | ✓ | 1 or 2 (compile) |
| `gains.wc` | `T` | [rad/s] Controller bandwidth: Kp = ωc (NX = 1) or ωc², K_d = 0 or 2ωc | ✓ | Finite > 0 → `invalid_parameter` |
| `gains.wo` | `T` | [rad/s] Observer bandwidth: every ESO pole at −ω_o | ✓ | Finite > 0 |
| `gains.b0` | `T` | b₀ in y⁽ⁿ⁾ = f + b₀u (< 0: a reverse-acting plant, as `design::eso` takes it) | ✓ | Finite ≠ 0 |
| `Ts` | `T` | [s] | ✓ | Finite > 0 → `invalid_sample_time` |

Then `design::eso`'s refusals of its observer (ω_o·Ts below eps, a β overflow, Φ, Γ or L not finite → `invalid_parameter`).

#### Options

`InputLimits` (`ADRCLimits::input`) and `InputRateLimits` (`ADRCLimits::input_rate`, the rate per second, times T_s a tick); the ESO runs on the command both clamp. One input each.

#### Output

`ADRCResult<size_t NX, T = double>`: `ADRCGains<T> gains`, `ColVec<NX+1> beta`, `T Kp`, `T Kd` (unscaled; the tick divides by b₀), `Matrix<NX+1, NX+1> Phi`, `ColVec<NX+1> Gamma`, `ColVec<NX+1> L`, `ADRCLimits<T> limits`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`, `as_eso()`, `to_ss()`, `to_ss_2dof()`, `to_tf()`.

#### Runtime

`ADRCController<size_t NX, T = float, Gains = void>`, CTAD from the result.

- Ticks: `step(r, y)`, `track(u, r, y)`, `back_calculate(u_sat, u_ff = 0)`.
- State: `observer()` (the ESO state), `last_command()`, `applied()`, `sample_time()`, `valid()`, `reset()`, `reset(z0)`.
- Tuning: `gains()`, `set_gains(g)` (reruns the design, shifts f̂ by −Δb₀·u), `limits()`, `set_limits(lim)`.

`Law<kRes, T>` holds the ESO's Φ, Γ, L as constants too, and `::Tunable` as members.

### `design::esc`, `esc_mppt`

[controllers/esc.hpp](../inc/damp/controllers/esc.hpp)

```cpp
design::esc(const ESCSpec<T>& spec, T Ts, opts...);      // → ESCResult<T>
design::esc_mppt(const ESCSpec<T>& spec, T Ts, opts...); // esc with type = Maximize, and lp_omega = dither_omega/5 when it is 0
```

```cpp
constexpr auto kMppt = design::esc({.dither_amplitude = 0.02, .dither_omega = 628.0, .gain = 200.0, .u_init = 0.5}, 1e-4,
                                   design::InputLimits{.lower = {0.2}, .upper = {0.8}});
static constinit Law<kMppt, float> mppt; // each tick: u = mppt.step(J);
```

#### Inputs

| Field | Type (default) | Meaning, units | Constraints → `invalid_parameter` |
| --- | --- | --- | --- |
| `dither_amplitude` | `T` (required) | a, in input units | > 0 |
| `dither_omega` | `T` (required) | [rad/s] ω | > 0, and ω·Ts ≤ π/4 (8 samples a period) |
| `gain` | `T` (required) | k, the adaptation gain | > 0 |
| `type` | `ExtremumType` (`Maximize`) | Climb or descend | |
| `hp_omega` | `T` (0: ω/5) | [rad/s] High-pass corner, below the dither | ≥ 0 |
| `lp_omega` | `T` (0: none) | [rad/s] Gradient low-pass corner | ≥ 0 |
| `u_init` | `T` (0) | Initial operating point û₀ | Finite |
| `demod_phase` | `T` (0) | [rad] Demodulation phase offset for plant lag | Finite |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time` |

#### Options

`InputLimits`: the limits on the applied input û + dither and on û (`ESCLimits::input`), one input. `OperatingPointLimits`: the limits on û alone (`ESCLimits::operating_point`), one input. A `lp_omega` of 0 is no low-pass: a `constexpr` design's `Law` holds no filter state, and its `set_gains` refuses a corner other than 0. An `InputRateLimits` does not compile, with its own message: the input moves by up to a·ω·Ts a tick for the dither alone, and a move limit would clip the ripple the gradient is read from; the gain k sets the seek's pace.

#### Output

`ESCResult<T = double>`: `ESCGains<T> gains{dither_amplitude, dither_omega, gain, hp_omega, lp_omega}`, `T demod_phase`, `T direction` (±1), `T u_init`, `ESCLimits<T> limits{Bounds<1> input, Bounds<1> operating_point}`, `T Ts`, `success`, `status`; `operator bool`, `.as<U>()`.

#### Runtime

`ExtremumSeekingController<T = float, Gains = void>`, CTAD from the result. An optimizer: no reference.

- Ticks: `step(J, measurement_valid = true)` (`step(T, T)` is deleted), `input()`, `track(u)`, `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `operating_point()`, `gradient()`, `sample_time()`, `valid()`, `reset()`.
- Tuning: `gains()`, `set_gains(g)`, `limits()`, `set_limits(lim)` (moves û inside the new limits).

### `design::smith_predictor`

[controllers/smith_predictor.hpp](../inc/damp/controllers/smith_predictor.hpp)

```cpp
design::smith_predictor(const FOPDT<T>& model, type_identity_t<T> Ts, const InputDelay<N, S>& delay, const Primary& primary, opts...);
design::smith_predictor(const FOPDT<T>& model, type_identity_t<T> Ts, const InputDelay<N, S>& delay); // primary SIMC{.tau_c = model.tau, .mode = PI}
```

```cpp
constexpr auto sp = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 5.0}, 0.1, InputDelay<20>{2.0}, design::SIMC{.tau_c = 2.0});
```

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `model` | `FOPDT<T>{K, L, tau}` | The delay-free plant K/(τs + 1); the dead time is `delay` | K, τ | K finite ≠ 0, τ > 0; L must be 0 → `invalid_parameter` |
| `Ts` | `type_identity_t<T>` | [s] | ✓ | Finite > 0 → `invalid_sample_time` |
| `delay` | `InputDelay<N, S>` | θ [s] in N delay states | ✓ | A scalar `S` (compile); 0 ≤ θ ≤ N·Ts → `invalid_parameter` |
| `primary` | `SIMC<T>`, `Parallel<T>` or `Standard<T>` | The primary law, designed by `design::pid` on FOPDT{K, 0, τ}, or the gains given | | `SIMC` (τ_c > 0 since L = 0); `AMIGO`, which needs L > 0, does not compile here, and says so; anything else in this place (an option given without a primary, a rule that does not tune an FOPDT) does not compile, and the message says what the place takes |

Model gains not finite or 0 → `invalid_parameter`; then the primary's `PIDResult::status`.

#### Options

The four-argument form forwards its options to `design::pid`: `InputLimits`, `InputRateLimits`, `DerivativeFilter`, `SetpointWeights`, `AntiWindup`, with `design::pid`'s checks; the models run on the command the primary clamps. The three-argument form takes none: with options, give the primary first.

#### Output

`SmithPredictorResult<T = double, size_t N = 1>`: `PIDResult<T> pid`, `T a`, `T b`, `T b_fresh`, `T b_stale` (the sampled model's pole and the delayed input's split gains), `size_t delay_samples`, `T Ts`, `T K`, `T tau`, `T delay`, `success`, `status`; `operator bool`, `.as<U>()`, `primary_pid()`, `to_tf()`, `to_ss()`, `plant_tf()`.

#### Runtime

`SmithPredictor<size_t N, T = float, Primary = PIController<T>, Gains = void>` (`Primary` a `SisoLaw`). CTAD from the result is a PI primary; `SmithPredictor(primary, result)` takes another primary.

- Ticks: `step(r, y)`, `track(u, r, y)`, `back_calculate(u_sat, u_ff = 0)`.
- State: `last_command()`, `model_output()`, `delayed_model_output()`, `model_pole()`, `model_gain()`, `model_gains()`, `delay_samples()`, `commands_in_flight()`, `ring_head()`, `valid()`, `reset()`.
- Limits and gains: `limits()`/`set_limits(lim)` forward to the primary; retune with `primary().set_gains(g)`. No `gains()`/`set_gains()` of its own.

`Law<kRes, T>` of a `constexpr` design: the primary a `PIDController` of the narrowest mode and the terms its gains need, as the PID's own `Law`, the primary's and the model's gains constants. `::Tunable`: the same, members. `::Dense`: a full PID primary, as is the start-up `Law`.

---

## LQ family

### `design::state_feedback`

[controllers/state_feedback.hpp](../inc/damp/controllers/state_feedback.hpp) · result [controllers/state_feedback_types.hpp](../inc/damp/controllers/state_feedback_types.hpp) · runtime [controllers/state_feedback_runtime.hpp](../inc/damp/controllers/state_feedback_runtime.hpp)

```cpp
design::state_feedback(plant, Ts, weights, opts...); // continuous plant, sampled at Ts: cost and noise discretized exactly
design::state_feedback(sys_d, weights, opts...);     // discrete plant
design::state_feedback(plant, Ts, Poles{p...}, opts...); // the gain placed, s-plane poles mapped z = e^{sTs}
design::state_feedback(sys_d, Poles{p...}, opts...);     // the gain placed, z-plane poles
design::state_feedback(plant, Ts, Gain{.K = K}, opts...); // the gain given: the sampled law's K at Ts, checked on the ZOH model
design::state_feedback(sys_d, Gain{.K = K}, opts...);     // the gain given: the discrete law's K
```

```cpp
constexpr auto lqi = design::state_feedback(plant, 0.01, {.Q = Q, .R = {R}}, IntegralAction{.Q = 80.0}, InputDelay<3>{0.022});
static constinit Law<lqi, float> law;
// each tick: law.update(x); u = law.control(r); write(sat(u)); law.back_calculate(sat(u)); law.predict();

constexpr auto lqg = design::state_feedback(plant, 0.01, {.Q = Q, .R = {R}}, KalmanNoise{.process = Qn, .measurement = 0.01}, OutputDelay<2>{0.015});
constexpr auto oflqg = design::state_feedback(plant, 0.01, {.Q = Q, .R = {R}},
                                              KalmanNoise{.process = Qn, .measurement = 0.01, .disturbance = 0.25}, InputDisturbance{});
```

The options pick the law: none an LQR; `IntegralAction` an LQI; a filter (`KalmanNoise`, `ObserverPoles` or `ObserverGain`) an LQG; both an LQGI; a filter and a disturbance model option an OFLQG. A `MeasuredDisturbance` adds to any of them, an LQI or LQGI with at most NU integrators (with more, no steady state holds them under d, and it does not compile). With no `TrackedOutputs`, disturbance model option or `IntegralAction`, the law is a regulator and takes no r.

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `plant` / `sys_d` | `StateSpace<NX, NU, NY, T, NW, NV>` | `Ts` form: continuous (`Ts == 0`). Discrete form: `sys.Ts` > 0 | ✓ | Wrong domain → `invalid_sample_time`; an entry of A, B, C, D, G, H not finite → `bad_weights`; a discretization overflow → `not_converged` |
| `Ts` | `type_identity_t<T>` | [s] Sample period | `Ts` form | Finite > 0 → `invalid_sample_time` (`{}` in this slot is 0) |
| `weights` | `LQRWeights<NX, NU, T>{Q, R, N}` | Plant cost: Q on x (NX × NX, PSD), R on u (NU × NU, PD), N the x–u cross term (0). On the `Ts` form a continuous cost, discretized by Van Loan | ✓ (or `Poles`, `Gain`) | Not deduced: bare braces are sized from the plant (`.R = {0.5}` or `.R = 0.5` for one input). R not PD, Q or the joint cost not PSD, an unweighted boundary mode → `bad_weights`; (A, B) not stabilizable → `not_stabilizable`; DARE fails → `not_converged`; R + BᵀSB not PD → `singular` |
| | `Poles<N, U>{p…}` | Closed-loop poles, conjugates adjacent; N = NX + NI (delay states not counted, compile) | | Not finite → `invalid_parameter`; `not_placeable`; rank-deficient B → `singular`. `IntegralAction::Q` is not read (it still sizes NI); S = 0 |
| | `Gain<NU, NK, U>{.K}` | The law's gain, u = −K·[x; v; ξ], in the law's domain (on the `Ts` form the sampled law's K at Ts). K is NU × NK, NK = NX + N·NU (an `InputDelay<N>`'s delay states) + NI, the columns of the LQ design's K and of `set_gains(K)`; a disturbance model's and an `OutputDelay`'s states take none (compile). Its size and scalar come from K (a scalar is 1 × 1) | | Not finite → `invalid_parameter`; A − B·K on the law's model (delay states and integrators included) not Schur stable, or not Hurwitz for the continuous gain → `not_stabilizable` (its poles in `e`). `IntegralAction::Q` is not read (it still sizes NI); the anti-windup map is formed from K; S = 0 |

The discrete form on a continuous plant: a bare LQR, placed or given gain (no option that samples) returns the continuous gain (CARE; the placement's; the given one checked Hurwitz), `Ts = 0` and `success`, which no runtime runs (`invalid_sample_time` when built); any other option gives `invalid_sample_time`. Status order: the gain, the limits, the filter, the target; the first failure wins.

#### Options

Accepted kinds: the [LQ and MPC matrix](#lq-and-mpc).

| Option | Effect | Compile-time refusals | `DesignStatus` refusals |
| --- | --- | --- | --- |
| `InputLimits` | The command is clamped into them per input; integrators, filter and delay states hold against or run on the clamped command. `limits.input` | NU entries per end | Not a box → `invalid_parameter` |
| `InputRateLimits` | A rate per second: the move is clamped to the rate times Ts about u_prev (back_calculate's u_sat − u_ff, else the last command), then into the `InputLimits`, which win where the boxes do not meet. `limits.input_rate` (NDU = NU), per second | NU entries per end | Not a box → `invalid_parameter` |
| `DemandLimit{.state, .outer, .lower, .upper}` | Clamps what the gain's outer terms (plant states 0…NX−1, then integrators NX…NX+NI−1) ask of x_state, as a deviation from the reference point. A heuristic: nothing certifies the loop while it binds. `limits.demand` | M ≥ 1 | Bad state, index, repeat or box → `invalid_parameter` |
| `IntegralAction{.Q, .limits, .tracking_time, .outputs}` | NI integrators on r − Cᵢy, y = Cx + Du, ξ += Ts·e; Q their cost (NI × NI, PD), stacked block-diagonally with the plant's. `tracking_time` 0: conditional integration; > 0: back-calculation through (∂u/∂ξ)⁺. `limits` on ξ (units of e·s), `limits.integral` | NI > 0; Q square; NI ≤ NY; not with a disturbance model option or `TrackedOutputs`; with a `MeasuredDisturbance`, NI ≤ NU | Q not PD, `.outputs` out of range or repeated → `bad_weights`; limits not a box, tracking_time < 0 or not finite → `invalid_parameter`; tracking_time > 0 and the SVD fails → `not_converged`. `.outputs` left out with NI ≠ NY, or listing other than NI, does not compile |
| `TrackedOutputs{{i…}}` | The target x* = N_x r, u* = N_u r on the listed outputs (none listed: every output); the law takes r | Not with `IntegralAction` or a disturbance model option; listed (or NY) ≤ NU | Index out of range or repeated → `bad_weights`; no unique steady state → `singular`; pseudo-inverse fails → `not_converged` |
| Disturbance model option | A filter on [x; d]; the target holds the option's `.outputs` (none: every output) at r, offset-free; an OFLQG | Needs a filter; not with `IntegralAction` or `TrackedOutputs`; ND ≤ NY; held outputs ≤ NU; `CustomDisturbance` sizes and scalar; the `KalmanNoise` must carry an ND × ND `.disturbance` | Augment not detectable → `not_detectable` (KalmanNoise) or `not_placeable`/`singular` (ObserverPoles), error dynamics not stable → `not_stabilizable` (ObserverGain); the target's statuses |
| `MeasuredDisturbance{.Bd}` | The target is the steady state under d; a filter takes d as a known input after u; the runtime takes d after r. The gain is unchanged | Bd NX × NM in the plant's scalar; a regulator with NY > NU needs a `TrackedOutputs` | Bd not finite → `bad_weights`; no unique steady state → `singular` |
| `KalmanNoise` | The Kalman filter of the plant (G = I, H = I when the plant names none), on the same discretized model; an LQG | One filter | Noise not finite or not PSD → `bad_weights`; `not_detectable`; `not_converged`; innovation covariance singular → `singular` |
| `ObserverPoles{p…}` | The filter placed, its error poles eig((I − MC)A); count NX + ND | One filter; the count | Not finite → `invalid_parameter`; `not_placeable`; `singular` |
| `ObserverGain{.M}` | The filter's gain given, on the same model; its error poles in the filter's `e` | One filter; M one row per state of the filter's model, one column per reading | Not finite → `invalid_parameter`; (I − MC)A not Schur stable → `not_stabilizable` |
| `InputDelay<N>{θ}` | Model with N delay states per input; the cost integrated exactly across the switch. A measured-state law holds the delay states (`update` takes the plant state); a filter carries them | `Ts` form only | θ out of range → `invalid_parameter`; a cross term N on a delayed input → `bad_weights`; `Poles` with N ≥ 2 on a multi-input plant → `not_placeable` |
| `OutputDelay<M>{θ}` | The filter carries the late readings' delay states; the gain reads none of them | `Ts` form only; needs a filter | θ out of range → `invalid_parameter` |
| `Handover{.fade_time}` | After `track()`, the first command is the tracked u, and the mismatch e = u − u_law decays by exp(−Ts/fade_time) per tick, within the input limits; integrators take e as a feedforward | | fade_time not finite > 0 → `invalid_parameter` |

#### Output

`StateFeedbackResult<NX, NU, T, NI, NY, Observer, NZ, NID, NM, NDU, HO>` (aliases `LQIResult`, `LQGResult`, `LQGIResult`):

| Field | Type | Meaning |
| --- | --- | --- |
| `K` | `Matrix<NU, NK, T>` | u = −K·[x; ξ], NK = NX + N·NU (delay states) + NI |
| `S` | `Matrix<NK, NK, T>` | Riccati solution (zero for a placed or given gain) |
| `e` | `array<complex<T>, NK>` | Closed-loop poles of the law's model |
| `Ts` | `T` | [s]; 0 for a continuous gain |
| `observer` | `ObserverResult` of the spec's kind, or empty | The filter (with a `KalmanNoise`, `ObserverPoles` or an `ObserverGain`): `design::observer`'s result on the same model |
| `integral` | `IntegralDesign{Ci, Ci_x, Ci_u, step, unwind}` or empty | With an `IntegralAction` |
| `target` | `SteadyStateTargetResult` or empty | With `TrackedOutputs`, a disturbance model option or a `MeasuredDisturbance` |
| `limits` | `StateFeedbackLimits<NX, NU, T, NI, ND, NDU>{input, input_rate, integral, demand, disturbance}` | The limits the law starts with; `disturbance` (on d̂) a `DisturbanceLimits`', unbounded without one |
| `tracking_time` | `T` or empty | With an `IntegralAction`; the runtime's `tracking_time()`, a new one through `set_gains(res)` |
| `fade_time` | `T` or empty | With a `Handover` |
| `success`, `status` | | Plus `operator bool`, `.as<U>()`, `state_gain()`, `delay_gain()`, `integral_gain()`, `is_stable()`, `to_ss()` |

Constants `kEstimated`, `kIntegral`, `kTarget`, `kHandover`.

#### Runtime

`StateFeedback<NX, NU, T = float, NI, NY, Est, NZ, Store, NID, NM, NDU, HO>`, CTAD from any LQ result; `explicit StateFeedback(K)` for a bare gain on the measured state. Five aliases name the kinds, each refusing another kind's design by its fixed arguments and `requires`:

| Alias | Kind |
| --- | --- |
| `LQR` | No integrators, no filter |
| `LQI` | Integrators (NI > 0), no filter |
| `LQG` | A filter without a disturbance, no integrators |
| `LQGI` | A filter without a disturbance, integrators |
| `OFLQG` | A filter that estimates a disturbance |

m is the plant state (with its input-delay states) on a measured-state law, y through a filter. The overloads by shape (NR = NI with integrators, else NZ):

| Shape | `control` | `step` | `track` |
| --- | --- | --- | --- |
| Regulator | `()`, `(x_ref, u_ref)` | `(m)`, `(x_ref, u_ref, m)` | `(u, m)`, `(u, x_ref, u_ref, m)` |
| Takes r | `(r)`, `(r, x_ref, u_ref)` | `(r, m)`, `(r, x_ref, u_ref, m)` | `(u, r, m)`, `(u, r, x_ref, u_ref, m)` |
| Regulator + measured d | `(d)`, `(x_ref, u_ref, d)` | `(d, m)`, `(x_ref, u_ref, d, m)` | `(u, d, m)`, `(u, x_ref, u_ref, d, m)` |
| r + measured d | `(r, d)`, `(r, x_ref, u_ref, d)` | `(r, d, m)`, `(r, x_ref, u_ref, d, m)` | `(u, r, d, m)`, `(u, r, x_ref, u_ref, d, m)` |

- Ticks: `update(m)`, `predict()`, `back_calculate(u_sat, u_ff = {})`. `step` is predict, update, control. `track` is void and solves the law's memory so that `control` here returns u.
- Limits: `limits()`, `set_limits(lim)` (false, nothing changed, for a box that is not one or an invalid demand limit; a `constexpr` design's `Law` refuses another demand limit).
- State: `applied()` (with integrators, a filter or an `InputDelay`: the last command, or `back_calculate`'s after it; no `last_command()`, which no tick reads), `state_estimate()` (filter), `disturbance_estimate()` (disturbance model option), `tracking_time()` (with integrators), `getK()` (by value), `valid()`, `reset()`; public members `estimator`, `integral`, `K`, `target`.
- Gains: `gains()`; `[[nodiscard]] bool set_gains(K)` (recomputes the integrators' unwind map from K) and `set_gains(res)` (a redesign of the same shape, its filter and tracking time included); false, nothing changed, for a failed design, a non-finite entry, a tracking time below 0 or not finite, an unwind map that cannot be formed, or on a `::Tunable` a nonzero where the design has an exact 0. The `Law` has no `set_gains`.
- `Law<kRes, T>` of a `constexpr` design: K, the integral maps, the target's maps and the demand terms hold only their nonzeros, as constants; `::Tunable` holds them as members; `::Dense` is this `StateFeedback` with dense members.

### `design::steady_state_target`

[design/steady_state_target.hpp](../inc/damp/design/steady_state_target.hpp)

```cpp
design::steady_state_target(sys_d, opts...);    // discrete plant
design::steady_state_target(plant, Ts, opts...); // continuous plant, sampled at Ts
```

```cpp
constexpr auto tgt = design::steady_state_target(kPlantD, design::InputDisturbance{});
constexpr auto tgt_delayed = design::steady_state_target(plant, kTs, design::TrackedOutputs{}, InputDelay<2>{kTheta});
```

The steady state [A − I, B; C_z, D_z]·[x_t; u_t] = [−B_d·d; r − C_{d,z}·d] that `state_feedback` and `mpc` hold with the same options. No weights and no runtime of its own.

#### Inputs

| Parameter | Type | Required | Constraints → refusal |
| --- | --- | --- | --- |
| `sys_d` / `plant` | `StateSpace` | ✓ | Discrete on the first form (a continuous one → `invalid_sample_time`), continuous on the second; entries finite → `bad_weights` |
| `Ts` | `type_identity_t<T>` | `Ts` form | Finite > 0 → `invalid_sample_time` |

#### Options

Accepted kinds: the [LQ and MPC matrix](#lq-and-mpc), every option of `state_feedback` and `mpc`, so a law's pack passes unchanged. The target reads the disturbance model, `TrackedOutputs`, `MeasuredDisturbance`, the delays and an `IntegralAction`'s outputs (an LQI's target under a measured d holds them at 0); it ignores the rest. At least one of a disturbance model option, `TrackedOutputs` or `MeasuredDisturbance` (compile). No filter is needed. The same compile-time and run-time refusals as in `state_feedback`: a `TrackedOutputs` beside a disturbance model option, an `IntegralAction` beside either, more held outputs than inputs, a delay on the discrete form; `bad_weights` (index, B_d/C_d not finite), `singular`, `not_converged`.

#### Output

`SteadyStateTargetResult<NX, NU, ND, NZ, T>` (NX counts the delay states, ND the estimated then the measured disturbances): `Matrix<NX + NU, ND> target_d` ([x_t; u_t] per unit [d̂; d]), `Matrix<NX + NU, NZ> target_r` (per unit r), `success`, `status`; `operator bool`, `.as<U>()`.

---

## MPC

### `design::mpc`

[controllers/mpc.hpp](../inc/damp/controllers/mpc.hpp)

```cpp
design::mpc<NP, NC>(plant, Ts, weights, opts...); // continuous plant, sampled at Ts
design::mpc<NP, NC>(sys_d, weights, opts...);     // discrete plant
```

```cpp
constexpr design::InputLimits     limits{.lower = {-0.5}, .upper = {0.5}};
constexpr design::InputRateLimits moves{.lower = {-2.0}, .upper = {2.0}}; // per second: 0.2 a tick at Ts = 0.1
constexpr auto art = design::mpc<15, 5>(sys, {}, limits, moves, design::TrackedOutputs{}); // r on every output
constexpr auto capped = design::mpc<15, 15>(sys, {}, limits, moves, design::TrackedOutputs{},
                                            design::OutputLimits{.outputs = {0}, .upper = {1.02}, .upper_ecr = {0.0}});
static constinit MPC controller{art.as<float>()}; // each tick: u = controller.step(ColVec<1, float>{r}, x);

constexpr auto of = design::mpc<15, 5>(plant, {}, design::InputLimits{.lower = {-0.5}, .upper = {0.5}},
                                       design::KalmanNoise{Qn, Rn, Qd}, design::InputDisturbance{});
static constinit OFMPC offset_free{of.as<float>()}; // each tick: u = offset_free.step(ColVec<1, float>{r}, ColVec<1, float>{y});
```

One runtime, `MPC`: on the measured state, or through a filter (`KalmanNoise`, `ObserverPoles` or `ObserverGain`); `OFMPC` names the offset-free one. With no `TrackedOutputs` or disturbance model option it is a regulator and takes no r.

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `NP`, `NC` | `size_t` template | Prediction and control horizons | ✓ | NP ≥ 1, 1 ≤ NC ≤ NP (compile); NC = NP with an `InvariantSet` |
| `plant` / `sys_d` | `StateSpace<NX, NU, NY, T, NW, NV>` | As `state_feedback` | ✓ | Wrong domain → `invalid_sample_time`; entries not finite → `bad_weights`; D ≠ 0 on an output the QP uses (weighted or bounded) → `bad_weights` |
| `Ts` | `type_identity_t<T>` | [s] | `Ts` form | Finite > 0 → `invalid_sample_time` |
| `weights` | `MPCWeights<NU, NY, T>` | See below. Not deduced: `{}` and `{.Qy = …}` are sized from the plant | ✓ | A weight not symmetric PSD, `ecr_weight` not finite > 0 → `bad_weights`; the Hessian does not factor → `singular`; the loop with no limit active not Schur stable → `not_stabilizable` |

| `MPCWeights` field | Default | Meaning |
| --- | --- | --- |
| `Qy` | I (NY × NY) | Output weight, steps 1…NP−1, and NP with a `TerminalWeight{}` (per second on a continuous plant, the period's integral) |
| `Rdu` | I (NU × NU) | Move weight on Δu (on Δu/Ts on a continuous plant) |
| `Ru` | 0 | Weight on u − u_t, the target's input or the runtime's input target |
| `ecr_weight` | 1e5 | Slack penalty ρ_ε of the soft rows (not rescaled on a continuous plant) |

With a `TerminalWeight`, an input with no `Ru` that reaches no output within NP steps → `invalid_parameter`. Every design certifies the loop it closes with no limit active, eig(A_z − B_z·K) on the law's model in the Δu form (the filter's poles its own): one not Schur stable → `not_stabilizable`.

#### Options

Accepted kinds: the [LQ and MPC matrix](#lq-and-mpc). A `Handover` does not compile ("Handover is an LQ law's…").

| Option | Effect | Compile-time refusals | `DesignStatus` refusals |
| --- | --- | --- | --- |
| `InputLimits` | 2·NC·NU hard rows on u (present, unbounded, without one); the input scaling; the runtime's clamp. `MPCLimits::input` | NU entries | Not a box → `invalid_parameter` |
| `InputRateLimits` | A rate per second: 2·NC·NU hard rows on Δu, the rate times Ts, and a clamp on the applied move; `set_limits` rewrites the rows the same way. Without it, `Rdu` alone shapes the moves. `MPCLimits::input_rate`, per second | NU entries | Not a box → `invalid_parameter` |
| `OutputLimits{.outputs, .lower, .upper, .lower_ecr, .upper_ecr}` | 2·NP·NYC rows on the listed outputs, soft through one slack (ECR 0: hard); only these outputs are bounded. `MPCLimits::output` | NYC ≥ 1 | Index, repeat, box → `invalid_parameter`; ECR → `bad_weights` |
| `StateLimits{.states, .lower, .upper, .lower_ecr, .upper_ecr}` | 2·NP·NXC rows on the law's model states (input-delay states indexable), soft as above. `MPCLimits::state` | NXC ≥ 1; not with an `InvariantSet` | As `OutputLimits` |
| none, or `DareCost{}` | Terminal cost z_NᵀPz_N from the DARE of the stage cost, the default; on a discrete plant the last step's output weight is dropped, on a continuous one the last period keeps `Qy` | | the DARE's status (a mode on the unit circle no weight sees → `bad_weights`); closed loop not stable → `not_stabilizable`; chol(Rdu + Ru) fails → `bad_weights` |
| `TerminalWeight{.Qy}` | The plain finite-horizon cost, MATLAB®'s default: the last step (period) weighed by `Qy`, left out `MPCWeights::Qy`, nothing past it | `Qy` NY × NY (a scalar on one output) | Not symmetric PSD, or a mode on the unit circle no weight sees → `bad_weights` |
| `InvariantSet<NT_max>{.target_margin}` | The DARE cost and the maximal positively invariant set of the terminal law (Gilbert–Tan, 32 steps), ≤ NT_max rows reserved; the target box tightened by the margin | NT_max ≥ 1; NC = NP; not with `StateLimits` | Margin outside (0, 1) → `invalid_parameter`; set not found, too many facets, empty → `not_converged` |
| `QPIterations{n}` | The QP's iteration budget; default 10·(NC·NU + 1 + rows + 1) | | n = 0 → `invalid_parameter` |
| `KalmanNoise` / `ObserverPoles` / `ObserverGain` | A filter on the plant (G = I, H = I when it names none); the runtime takes y | One filter; the poles' count, the gain's size | The filter's statuses (`observer`'s) |
| Disturbance model option | ND estimated channels in the QP model; the target holds the option's `.outputs` at r; with it the design runs as `OFMPC` | Needs a filter; `CustomDisturbance` sizes; held outputs ≤ NU; not with `TrackedOutputs` | The target's statuses |
| `MeasuredDisturbance{.Bd}` | The QP model and the target take d; held over the horizon | Bd NX × NM, plant scalar; a regulator with NY > NU needs `TrackedOutputs` | Bd not finite → `bad_weights` |
| `TrackedOutputs{{i…}}` | The outputs r holds; the others are weighted toward the target's values | Not with a disturbance model option; held ≤ NU | Index → `bad_weights`; `singular` |
| `InputDelay<N>{θ}` | N delay states per input; cost integrated across the switch; on the measured state the runtime holds them | `Ts` form only | θ → `invalid_parameter` |
| `OutputDelay<M>{θ}` | The filter carries the late readings; the QP model reads none of them | `Ts` form only; needs a filter | θ → `invalid_parameter` |

#### Output

`MPCResult<Law, Estimator, Target, NID, NH>`: `mpc` (`MPCArtifacts`: the QP data `H`, `F_x`, `F_r`, `F_ut`, `A_con`, `b_bound`, the scalings, `constraints`, `max_qp_iterations`, the terminal `P`, `K_terminal`, `G_terminal`, `n_terminal`, `Ts`, its own `success`/`status`), `observer` (the filter, `design::observer`'s result, or empty), `target`, `limits`, `success`, `status`; `operator bool`, `.as<U>()` (refuses with `singular` when H does not factor in U), `to_ss()`. `Ts` is `res.mpc.Ts`. `limits` is the `MPCLimits<NU, NXC, NYC, T, ND, NDU>{input, input_rate, output, state, disturbance}` the law starts with, as every result holds them (`disturbance` a `DisturbanceLimits`', unbounded without one; none on a refused design); limits edited there before deploying rewrite the QP's bounds as `set_limits` does, and ones it would refuse leave the law invalid. `res.mpc.constraints.limits` is the QP's own copy.

`to_ss()` is the law while no limit is active, MATLAB®'s `ss(mpcobj)` without its estimator: a block with state u_prev, inputs [r; d; x] in the tick's order (r on the held outputs, none for a regulator; d the channels [d̂; d], a disturbance model's estimate then a `MeasuredDisturbance`; x the law's model, its `InputDelay` states included, x̂ through a filter) and output u. The target's maps are folded into its r and d gains, so closed around the plant it is the runtime's loop for every terminal option and with `Ru`: the poles design::mpc certified, and the DC gain that holds the target's outputs at r. A preview, an input target set at run time and the limits are not in it; a failed design gives the zero block.

`design::suggest_mpc_horizon(sys, settle_time_constants = 4)` and `(settling_time, Ts)` give advisory NP and NC.

#### Runtime

`MPC<NX, NU, NY, NP, NC, ND, T = float, Solver, NT_max, NXC, NYC, NID, NH, NDU, Estimator>`, CTAD from the result (the solver sized to the design's rows). `OFMPC<…>` is the alias that requires a filter estimating a disturbance. The QP is solved by `WarmStartActiveSetSolver` (Goldfarb–Idnani), warm-started from the previous active set and the cached factor of H; a solve that does not finish applies its iterate when it is safe to, else holds the input, and the command is always clamped.

| Shape | `control` | `step` | `track` |
| --- | --- | --- | --- |
| Takes r | `(r)`, `(r, x_ref, u_ref)` | `(r, m)`, `(r, x_ref, u_ref, m)` | `(u, r, m)`, `(u, r, x_ref, u_ref, m)` |
| Takes r, measured d | `(r, d)`, `(r, x_ref, u_ref, d)` | `(r, d, m)`, `(r, x_ref, u_ref, d, m)` | `(u, r, d, m)`, `(u, r, x_ref, u_ref, d, m)` |
| Regulator | `()`, `(x_ref, u_ref)` | `(m)`, `(x_ref, u_ref, m)` | `(u, m)`, `(u, x_ref, u_ref, m)` |
| Regulator, measured d | `(d)`, `(x_ref, u_ref, d)` | `(d, m)`, `(x_ref, u_ref, d, m)` | `(u, d, m)`, `(u, x_ref, u_ref, d, m)` |

r is a `ColVec`, a scalar with one reference, or a `Preview` of NP of them; m is the plant state on the measured state, y through a filter.

- Ticks: `update(m)`, `predict()`, `back_calculate(u_sat, u_ff = {})`. `track` sets u_prev = u and solves no QP.
- Limits: `limits()`, `set_limits(lim)` (with an `InvariantSet`, refuses a change of the boxes the set was built for).
- Input target: `set_input_target(u_t)` (a `ColVec`, a scalar, or an `InputPreview` of NC), `clear_input_target()`, `input_target()`, `input_target_preview()`.
- State: `applied()` (the last command, or `back_calculate`'s after it; no `last_command()`), `last_status()`, `last_iterations()`, `last_slack()`, `last_cost()`, `qp_solver()`, `state_estimate()` (filter), `disturbance_estimate()`, public `estimator`, `valid()`, `reset()`.

---

## Model inverses

### `design::state_feedforward`

[design/model_inverse.hpp](../inc/damp/design/model_inverse.hpp)

```cpp
design::state_feedforward(sys_d, opts...);     // discrete model
design::state_feedforward(plant, Ts, opts...); // continuous plant, sampled at Ts (ZOH)
```

```cpp
constexpr auto ff = design::state_feedforward(plant, 0.01, InputDelay{0.004});
static constinit Law<ff, float> feedforward; // u* = feedforward.control(x_ref, x_ref_next)
```

The input that moves the model along a state reference, u*ₖ the least-squares solution of B·u = x*ₖ₊₁ − A·x*ₖ, from the QR of B. No weights.

#### Inputs

| Parameter | Type | Required | Constraints → refusal |
| --- | --- | --- | --- |
| `sys_d` / `plant` | `StateSpace<NX, NU, NY, T, NW, NV>` | ✓ | Discrete on the first form, continuous on the second (else `invalid_sample_time`); an entry not finite → `bad_weights`; NU ≤ the model's states (compile); B of the model not of full column rank → `singular` |
| `Ts` | `type_identity_t<T>` | `Ts` form | Finite > 0 → `invalid_sample_time` |

#### Options

Accepted kinds: the [model inverses' matrix](#model-inverses).

| Option | Effect | Compile-time refusals | `DesignStatus` refusals |
| --- | --- | --- | --- |
| `InputDelay<N>{θ}` | The model is `discretize(plant, Ts, InputDelay<N>{θ})`, its state [x; v(k−1); …; v(k−N)]: the reference carries the inputs on their way, and B has full column rank whatever the plant's | `Ts` form only | θ outside [0, N·Ts] → `invalid_parameter` |

#### Output and runtime

`StateFeedforwardResult<NX, NU, T>` (NX the model's states, delay states included): `B_pinv` (B⁺), `drift` (B⁺(A − I)), `success`, `status`; `operator bool`, `.as<U>()`. Runtime `StateFeedforward<NX, NU, T = float, Store>`, CTAD from the result: `control(x_ref, x_ref_next)`, two matrix–vector products, no state; `set_gains(res)`. `Law<kRes, T>`, `::Tunable` and `::Dense` as the observers'.

### `design::output_inverse`

[design/model_inverse.hpp](../inc/damp/design/model_inverse.hpp)

```cpp
design::output_inverse<NP>(sys_d, opts...);     // discrete model
design::output_inverse<NP>(plant, Ts, opts...); // continuous plant, sampled at Ts (ZOH)
```

```cpp
constexpr auto inv = design::output_inverse<14>(plant, 0.01, TrackedOutputs{{0, 1}}, InputDelay<2>{0.015});
static constinit Law<inv, float> reference;
// each tick: const auto p = reference.step(preview); u = law.control({}, p.x, p.u);
```

The stable inverse: the state and input of the model's trajectory through a reference y* on the controlled outputs, from a preview of NP samples y*ₖ … y*ₖ₊NP₋₁. Causal on the zeros inside the unit circle, anticausal over the preview on those outside; `truncation` reports how much the reference held past the preview weighs. No weights.

#### Inputs

| Parameter | Type | Required | Constraints → refusal |
| --- | --- | --- | --- |
| `NP` | `size_t` (template) | ✓ | ≥ 2 (compile); ≤ max rᵢ, the inputs' effect past the preview → `invalid_parameter` |
| `sys_d` / `plant` | `StateSpace<NX, NU, NY, T, NW, NV>` | ✓ | Discrete on the first form, continuous on the second (else `invalid_sample_time`); an entry not finite → `bad_weights`; an output no input reaches, a singular decoupling matrix or a zero within √ε of the unit circle → `singular`; the Schur form or the steady-state certificate fails → `not_converged` |
| `Ts` | `type_identity_t<T>` | `Ts` form | Finite > 0 → `invalid_sample_time` |

#### Options

Accepted kinds: the [model inverses' matrix](#model-inverses).

| Option | Effect | Compile-time refusals | `DesignStatus` refusals |
| --- | --- | --- | --- |
| `TrackedOutputs{{i…}}` | The controlled outputs, the rows of C and D the reference is on; left out, every output | One per input; none listed needs NY = NU | Index out of range or repeated → `bad_weights` |
| `InputDelay<N>{θ}` | The model is `discretize(plant, Ts, InputDelay<N>{θ})`: each relative degree grows by the delay's whole samples, a fraction moves the zeros (one may leave the unit circle, solved over the preview), and x* carries the inputs on their way | `Ts` form only | θ outside [0, N·Ts] → `invalid_parameter` |

#### Output and runtime

`OutputInverseResult<NX, NU, NP, T>` (NX the model's states, delay states included): the maps `x_hold`, `u_hold`, `x_preview`, `u_preview`, `zero_dynamics`, `zero_preview`, `u_zero`, and `relative_degree`, `unstable_zeros`, `truncation`, `success`, `status`; `operator bool`, `.as<U>()`. Runtime `OutputInverse<NX, NU, NP, T = float, Store>`, CTAD from the result: `step(preview)` returns the `TargetPoint{x, u}` now and advances the zero dynamics; `reset()`; `set_gains(res)`. `Law<kRes, T>`, `::Tunable` and `::Dense` as the observers'. An LQ law or an MPC takes the point as its reference, `control(r, x_ref, u_ref)`, `x_ref` on the plant's states: with an `InputDelay` the leading entries of `p.x`, the law putting `u_ref` in its own delay states, which is exact at a steady state and not in a transient.

---

## Estimators

### `design::observer`

[estimation/observer.hpp](../inc/damp/estimation/observer.hpp) · result and recursive filter [estimation/kalman.hpp](../inc/damp/estimation/kalman.hpp) · fixed-gain runtime [estimation/fixed_gain_observer.hpp](../inc/damp/estimation/fixed_gain_observer.hpp)

```cpp
design::observer(plant, Ts, spec, opts...); // continuous plant, sampled at Ts
design::observer(sys_d, spec, opts...);     // discrete plant
```

```cpp
constexpr auto kf = design::observer(plant, 0.01, {.process = Qc, .measurement = sigma2});                        // the steady-state Kalman gain
constexpr auto placed = design::observer(plant, 0.01, {-30.0, -35.0, -40.0}, design::InputDisturbance{});      // a gain placed at error poles
constexpr auto given = design::observer(plant, 0.01, design::ObserverGain{.M = M});                            // a gain given, checked
constexpr auto camera = design::observer(plant, 0.01, {.process = Qc, .measurement = sigma2}, OutputDelay<2>{0.015});
static constinit Law<placed, float> obs;               // the FixedGainObserver on the design's nonzeros, any kind
static constinit Law<kf, float>::Recursive recursive;  // the KalmanFilter, the Kalman kind only
```

One call for every filter gain. The spec is positional, sized from the plant and the options, and picks the gain; the options, the model, the result's shape and the runtime are the same for all three. The filter is the current estimator, x̂[k|k] = x̂[k|k−1] + M·(y − C·x̂[k|k−1] − D·u), on the model the options build: the plant, its delay states, then the disturbance's.

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `plant` / `sys_d` | `StateSpace<NX, NU, NY, T, NW, NV>` | G = I, H = I when the plant names none | ✓ | Wrong domain → `invalid_sample_time`; entries not finite → `bad_weights` |
| `Ts` | `type_identity_t<T>` | [s] | `Ts` form | Finite > 0 → `invalid_sample_time`; `observer(plant, Ts)` with no spec does not compile |
| `spec` | designated braces `{.process, .measurement[, .disturbance]}` or `KalmanNoise` | The steady-state Kalman gain: `process` covariance per step (discrete) or PSD density (continuous, Van Loan), `measurement` variance per reading, `disturbance` d's walk | one of the three | Not symmetric, Q not PSD → `bad_weights`; a unit-circle mode the noise does not reach → `bad_weights`; `not_detectable`; `not_converged`; CPCᵀ + R singular → `singular`. The wrong size does not compile |
| | plain braces `{p…}` or `ObserverPoles<N, U>` | The error poles eig((I − MC)A): NX + ND of them, s-plane [rad/s] on the `Ts` form (z = e^{sTs}), z-plane on a discrete plant; the delay states take theirs at 0 | | Count NX + ND (compile); not finite → `invalid_parameter` (checked first); `not_placeable`; rank C < NY → `singular` |
| | `ObserverGain<NXK, NY, U>{.M}` | The innovation gain given, on the filter's model | | M one row per state of the model, one column per reading (compile); not finite → `invalid_parameter`; (I − MC)A not Schur stable on the whole model → `not_stabilizable`; eigenvalues not converged → `not_converged` |

Designated braces are a noise and plain braces a list of poles, on any plant: a plain list never reads as a noise, even where a KalmanNoise of 1 × 1 fields would take it. Anything else in the spec's slot does not compile, and says what the slot takes.

#### Options

Accepted kinds: the [estimators matrix](#estimators). A spec (`KalmanNoise`, `ObserverPoles`, `ObserverGain`) among the options does not compile: it is the argument after the plant.

| Option | Effect | Refusals |
| --- | --- | --- |
| `InputDelay<N>{θ}` | The filter on the delayed model; the delay states take no noise; a Kalman or placed M has no rows on them | `Ts` form (compile); θ → `invalid_parameter` |
| `OutputDelay<M>{θ}` | M delay states per output; each late reading's noise exact; placed, their poles at 0 | `Ts` form (compile); θ → `invalid_parameter`; placed with two or more delay states per reading on several readings → `not_placeable` |
| Disturbance model option | A filter on [x; d]; Q = blkdiag(process, disturbance) (Van Loan on the `Ts` form) | ND ≤ NY (compile); a noise: rank [A − I, B_d; C, C_d] < NX + ND → `not_detectable`; poles: `not_placeable` |
| `MeasuredDisturbance{.Bd}` | d a known input after u: B = [B, B_d]; the gain the same | Bd not finite → `bad_weights` |
| `InnovationRecord{}` | The runtime keeps its last innovation for `innovation()`: a `constexpr` design's `Law` and `::Tunable` hold none without it | |

#### Output

`ObserverResult<NX, NU, NY, T, NW, NV, ND, Spec>` (NX counts the delay and disturbance states, NU the measured disturbances), `Spec` the kind of the gain spec: `kind::KalmanNoise` (the alias `KalmanResult<NX, NU, NY, T, NW, NV, ND>`), `kind::ObserverPoles` or `kind::ObserverGain`.

| Field | Type | Meaning | Kind |
| --- | --- | --- | --- |
| `sys` | `StateSpace` | The filter's model | every |
| `L`, `M` | `Matrix<NX, NY, T>` | Predictor gain A·M, innovation gain | every |
| `e` | `array<complex<T>, NX>` | Error poles eig((I − MC)A), z-plane | every |
| `innovation_record` | `bool` | The runtime keeps its last innovation (`InnovationRecord`) | every |
| `Q`, `R` | `Matrix` | The noise on the inputs of G and H, per step | Kalman (an empty slot otherwise) |
| `P` | `Matrix<NX, NX, T>` | The a priori steady-state covariance P[k\|k−1] | Kalman (an empty slot otherwise) |
| `success`, `status` | | Plus `operator bool`, `.as<U>()`, `is_stable()`, the constant `kKalman` | every |

`design::discretize_process_noise(A, G, Qc, Ts)` gives the Van Loan Q_d alone.

#### Runtime

- `FixedGainObserver<NX, NU, NY, T = float, ND = 0, Store>`, any kind: `predict(u)`, `update(y)`, `update(y, u)`, `step(y, u)`; `state()`, `state_estimate()`, `disturbance_estimate()`, `innovation()` (on a `constexpr` design's `Law` and `::Tunable`, with an `InnovationRecord` only), `model()`, `gain()`, `at_command()`, `last_status()` (a reading not finite, or an observer not `valid()`, refused: the estimate stays where predict left it); `anchor(x_t, u_t, …)` (ND > 0); `set_state`, `set_gain(M)`, `set_gains(res)` (a redesign of any kind of the same shape), `limit_disturbance(b)`, `reset()`, `reset(x0, d0)`, `valid()`.
- `KalmanFilter<NX, NU, NY, T = float, NW, NV, ND = 0, Store>`, the Kalman kind: the recursive, square-root filter, P from the design's P∞. `predict(u)`, `[[nodiscard]] bool update(y)` (and with C, D, R per call, or a `PatternMatrix`), `step(y, u)`; `state()`, `state_estimate()`, `disturbance_estimate()`, `covariance()`, `covariance_factor()`, `last_status()`, `set_state`, `reset()`, `reset(x0, P0)`, `valid()`. Also built from a model and a `KalmanNoise` directly.

`Law<kRes, T>` of a `constexpr` design, any kind: `FixedGainObserver` holding the model's and the gain's nonzeros as constants of the type; `::Tunable` the same pattern as members, retuned with `set_gains(res)` or `set_gain(M)` (bool, false and nothing changed outside the pattern); `::Dense` with dense members. `::Recursive` is the `KalmanFilter` on constants for the Kalman kind (default-constructible only, starting at x̂ = 0, P = P∞), the same under every spelling; for a placed or given gain it names a type that does not compile where it is used, and says why. `requires { typename Law<kRes, T>::Recursive; }` is true for every kind: test `decltype(kRes)::kKalman` instead. `gain()` and `model()` return by value.

#### An encoder read at a fraction of the tick rate

`predict()` runs every control tick and `update()` only when a reading arrives. The full-order filter on [θ, ω] (and a load, with an `InputDisturbance`) carries θ̂ += ω̂·Ts through each predict, so θ̂ moves with ω̂ every tick, and a reading corrects θ̂, ω̂ and the load together. Design the gain for the reading interval and run it on the tick's model:

```cpp
constexpr auto at_reading = design::observer(axis, N * Ts, {-40.0, -45.0, -50.0}, design::InputDisturbance{});           // the error poles, a reading every N ticks
constexpr auto encoder = design::observer(axis, Ts, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{}); // that gain on the tick's model
static constinit Law<encoder, float> enc;
// each tick: if (reading) { enc.update(ColVec{theta}); } u = law(enc.state_estimate()); enc.predict(ColVec{u});
```

Between readings the model runs N ticks, A_Ts^N = A_{N·Ts}, so the error from reading to reading contracts as (I − M·C)·A_{N·Ts}, at the poles placed. A gain designed at Ts and updated every N ticks contracts as (I − M·C)·A_Ts^N instead, which is not where its poles were placed. With a reading every tick (N = 1) and two poles at −bw, the gain is ODrive's encoder PLL (kp ≈ 2·bw, ki ≈ bw²). When readings arrive at no fixed interval, the gain should depend on the time since the last one: take a `KalmanNoise` and run `Law<kRes, T>::Recursive`, the `KalmanFilter`, whose P grows on each predict-only tick and sizes the next update's gain to match.

### `design::kalman`

[estimation/kalman.hpp](../inc/damp/estimation/kalman.hpp)

```cpp
design::kalman(plant, Ts, noise, opts...); // design::observer(plant, Ts, noise, opts...)
design::kalman(sys_d, noise, opts...);     // design::observer(sys_d, noise, opts...)
```

```cpp
constexpr auto res_c = design::kalman(sys_c, Ts, {.process = Qc, .measurement = sigma2});
constexpr auto res_d = design::kalman(sys, {.process = Qd, .measurement = sigma2, .disturbance = Qdd}, design::InputDisturbance{});
static constinit FixedGainObserver obs{res_c};
static constinit KalmanFilter filt{res_c};
```

`design::observer` with a `KalmanNoise`, under the name people search for: the same design, inputs, options and `KalmanResult`. It takes only a noise: `ObserverPoles` or an `ObserverGain` in its slot does not compile, and the message names `design::observer`. `matlab::dlqe` and `matlab::kalmd` call it.

### `design::mhe`

[estimation/mhe.hpp](../inc/damp/estimation/mhe.hpp)

```cpp
design::mhe<NH>(sys_d, noise, opts...);     // NH window steps, discrete plant
design::mhe<NH>(plant, Ts, noise, opts...); // continuous plant sampled at Ts
```

```cpp
constexpr design::StateLimits level{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}};
constexpr auto res = design::mhe<8>(tank, {.process = Q, .measurement = R}, level, design::QPIterations{20});
static constinit MHE estimator{res.as<float>()}; // x_hat = estimator.step(y, u_previous);
constexpr auto pump_late = design::mhe<8>(tank_c, 0.1, {.process = Qc, .measurement = R}, level, InputDelay{0.03});
constexpr auto leak = design::mhe<8>(tank_c, 0.1, {.process = Qc, .measurement = R, .disturbance = 1e-4}, level, design::InputDisturbance{}); // offset-free
```

Each tick solves a weighted least-squares problem over the last NH + 1 states, an arrival cost on the first, under the `StateLimits`; unconstrained, it agrees with the steady-state Kalman filter of the same model, noise and options, a disturbance model's [x; d] included.

#### Inputs

| Parameter | Type | Meaning, units | Required | Constraints → refusal |
| --- | --- | --- | --- | --- |
| `NH` | `size_t` template | Window steps: NH + 1 states and readings | ✓ | ≥ 1 (compile) |
| `sys_d` / `plant` | `StateSpace<NX, NU, NY, T, NW, NV>` | G and H carry the noise (G = I, H = I when the plant names none) | ✓ | Not discrete (first form) or not continuous (second) → `invalid_sample_time`; entries not finite or D ≠ 0 → `bad_weights` |
| `Ts` | `type_identity_t<T>` | [s] | `Ts` form | Finite > 0 → `invalid_sample_time`; Van Loan fails → `bad_weights` |
| `noise` | `KalmanNoise`, sized from the plant and the disturbance model, as `kalman`'s | `process`: covariance per step (discrete) or PSD density (continuous); `measurement`: variance per reading; `disturbance` (with a disturbance model): d's random walk, in the plant's time domain | ✓ | Another size, or an option in its place: compile error (`kalman`'s message, `mhe<NH>(…)` named); not finite → `bad_weights`; then the arrival filter's `kalman` status; P∞ or the window Hessian not positive definite → `singular` |

#### Options

Accepted kinds: the [estimators matrix](#estimators).

| Option | Effect | Refusals |
| --- | --- | --- |
| `StateLimits` | Box rows on the listed plant states at every window state, soft through one slack (ρ_ε = 1e5; ECR 0: hard, projected after the solve). `MHELimits::state` | An index past the plant's states (a delay state's or d's included), repeated, or a box that is not one → `invalid_parameter`; ECR → `bad_weights` |
| `QPIterations{n}` | The QP budget; default 10·(NZ + NI), the window QP's variables and rows | 0 → `invalid_parameter` |
| `InputDelay<N>{θ}` | The window on `kalman`'s delayed model; the runtime holds the N·NU delay states (the inputs applied) and the window reads them as inputs, so the QP stays the plant's size | `Ts` form (compile); θ → `invalid_parameter` |
| `OutputDelay<M>{θ}` | The window estimates M delay states per output; `update(y)` takes the reading as it arrives. A delay of a whole sample or more leaves a direction without noise, and `as<float>()` refuses it (`singular`) | `Ts` form (compile); θ → `invalid_parameter` |
| Disturbance model ⁵ | `kalman`'s: the window on [x; d], d last, a random walk of `noise.disturbance`, so unconstrained the estimate is `kalman`'s filter on [x; d] with the same options. Hard rows on d̂ at every window state, unbounded until `set_limits` bounds them (`MHELimits::disturbance`, the runtime's alone; an OFLQG or OFMPC takes a `DisturbanceLimits` among its options, which the MHE does not yet, [#227](https://github.com/Wetmelon/damp/issues/227)). An `InputDisturbance` with an `InputDelay` rides u through the delay states, which the window then estimates (`MHEResult::holds_input_delay` false; no float deployment); `CustomDisturbance{.Bd = B}` keeps them held | `kalman`'s checks and messages (compile: a `CustomDisturbance` of other sizes or scalar, two models, ND > NY, `PlantDisturbance` with NV ≠ NW); augment not detectable → `not_detectable`; walk not positive definite or not finite → `bad_weights` |
| `MeasuredDisturbance{.Bd}` | d a known input after u: `predict([u; d])`, `step(y, [u; d])`. Beside a disturbance model, d̂ estimates what it does not measure | Bd NX × NM, plant scalar (compile); not finite → `bad_weights` |
| `RecursiveArrival{}` | The arrival covariance propagated each tick by a factored Kalman step, from P∞ or `set_initial_state(x0, P0)`; without it the weight stays P∞⁻¹ and H is constant | |

#### Output

`MHEResult<NX, NU, NY, NH, T, NXC, NID, NOD, NM, ND, HoldsInputDelay>`: the window QP (`H`, `A_con`, `b_bound`: the state rows, d̂'s, then ε ≥ 0), the gradient and arrival maps (`M_a`, `M_cy`, `M_qu`, `M_aqu`, `Ap_x`, `Ap_y`, `Ap_u`), the window model `A`, `C`, `H_first`, the factors `arrival_factor`, `process_factor`, `reading_factor`, `MHELimits<NXC, T, ND> limits{Bounds<NXC> state, Bounds<ND> disturbance}`, `states`, `lower_ecr`, `upper_ecr`, `scale_x`, `max_qp_iterations`, `recursive_arrival`, `success`, `status`; `operator bool`, `.as<U>()` (refuses with `singular` when H does not factor in U).

#### Runtime

`MHE<NX, NU, NY, NH, T = float, NXC, NID, NOD, NM, ND, HoldsInputDelay, Solver>`, CTAD from the result (same scalar: `.as<float>()` first). The QP is the warm-started active-set solver's.

- Ticks: `predict(u)`, `[[nodiscard]] bool update(y)`, `step(y, u)` (predict then update), u being [u; d] with a measured disturbance. Low-latency order: update, control, write, predict.
- Estimate: `state()` (the model's state [x; v; late readings; d]: after `update` the window's last state, after `predict` its prediction), `state_estimate()` (`state()` without d, [x; v; late readings], as `FixedGainObserver`'s), `disturbance_estimate()` (d̂, the last ND entries of `state()`; none without a disturbance model), `window_state(k)` (the smoothed window state k on the whole model).
- Prior: `set_initial_state(x0)`; `[[nodiscard]] bool set_initial_state(x0, P0)` (with a `RecursiveArrival` only).
- Limits: `limits()`, `set_limits(lim)`: `MHELimits::state` and `::disturbance` (hard rows on d̂).
- Diagnostics: `last_status()`, `last_iterations()`, `last_slack()`, `last_arrival_status()`, `arrival_covariance()`, `qp_solver()`, `valid()`, `reset()`.

`Law<kRes, T>`: the `MHE` with members, from `Res.as<T>()`; `::Dense` names it.

### `design::eso`

[estimation/eso.hpp](../inc/damp/estimation/eso.hpp)

```cpp
design::eso<NX>(const ESOGains<T>& gains, T Ts, opts...); // NX = 1 or 2 (compile) → ESOResult<NX, T>; opts: none, an option does not compile
```

```cpp
constexpr auto res = design::eso<2>({.wo = 40.0, .b0 = 20.0}, 1e-3);
static constinit ESO obs{res.as<float>()}; // z = obs.step(y, u_applied); f̂ = obs.disturbance();
```

| Parameter | Type | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `gains.wo` | `T` | [rad/s] Observer bandwidth, every pole at −ω_o | Finite > 0 → `invalid_parameter` (checked before `Ts`) |
| `gains.b0` | `T` | b₀ in y⁽ⁿ⁾ = f + b₀u (< 0 reverse-acting) | Finite → `invalid_parameter` |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time`; ω_o·Ts below eps, β overflow, Φ, Γ, L not finite → `invalid_parameter` |

No plant, no options. Output `ESOResult<NX, T>`: `wo`, `b0`, `beta`, `Phi`, `Gamma`, `L`, `success`, `status`, `Ts`; `operator bool`, `.as<U>()`, `error_dynamics()`. Runtime `ESO<NX, T = float, Store>`: `predict(u)`, `predict()`, `update(y)`, `step(y, u)`, `back_calculate(u_sat, u_ff = 0)`; `state()`, `output()`, `disturbance()`, `last_command()`, `last_status()` (a reading not finite, or an ESO not `valid()`, refused: the state stays where predict left it), `reset()`, `reset(z0)`, `valid()`, `set_gains(res)`. `Law` the nonzeros of Φ, Γ, L as constants, `::Tunable` as members, `::Dense` dense members.

### `design::rls`

[estimation/rls.hpp](../inc/damp/estimation/rls.hpp)

```cpp
design::rls<NP>(const RlsGains<T>& gains, T Ts, opts...); // T real (deduced from Ts) → RlsResult<NP, T>; opts: ParameterLimits, InitialEstimate
```

```cpp
constexpr auto res = design::rls<2>({.memory = 0.5, .p0 = 1e4}, 1e-3, design::ParameterLimits{.lower = {0.0, -1.0}, .upper = {10.0, 1.0}});
static constinit RLS<2, float> rls{res}; // each sample: (void)rls.update(phi, y);
```

Recursive least squares on y = φᵀθ + e, NP parameters, one update per sample. Forgetting is a memory in seconds: each update weighs the past by λ = e^{−Ts/τ}, so a τ means the same memory at any sample rate; τ left out never forgets (λ = 1). The covariance is capped at tr P ≤ NP·p₀ (bounded trace).

| Parameter | Type (default) | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `gains.memory` | `T` (`max()`: never forgets) | [s] τ, λ = e^{−Ts/τ} | Finite > 0 (+Inf refused: unbounded is `max()`, λ = 1); a τ so short that λ underflows, or NP·p₀/λ overflows T → `invalid_parameter` |
| `gains.p0` | `T` (1) | Prior covariance P₀ = p₀·I, and the cap on tr P/NP | Finite > 0 → `invalid_parameter` |
| `Ts` | `T` | [s] The period between updates | Finite > 0 → `invalid_sample_time` |
| `NP` | template | Parameters | ≥ 1 (compile) |

#### Options

| Option | Effect | Default without | Refusal |
| --- | --- | --- | --- |
| `ParameterLimits{.lower, .upper}` | θ is projected into the box after each update, and θ₀ at construction and `reset` | Unbounded | One entry per parameter in each end given (compile); an end NaN or ±Inf, or lower > upper → `invalid_parameter` |
| `InitialEstimate{{θ₀, …}}` | The estimate the runtime starts from and `reset()` returns to | θ₀ = 0 | One entry per parameter (compile); an entry not finite → `invalid_parameter` |

#### Output

`RlsResult<NP, T = double>`: `gains` (`RlsGains`), `lambda` (λ = e^{−Ts/τ}, the factor the runtime uses), `Ts`, `theta0` (projected), `limits` (`RlsLimits{.parameters}`), `success`, `status`; `operator bool`, `.as<U>()`, which refuses (`invalid_parameter`) a tuning whose NP·p₀/λ overflows U. A complex regression (y = φᴴθ) runs on a real design converted, `RLS<NP, damp::complex<float>> rls{res};`; it projects nothing.

#### Runtime

`RLS<NP, T = float>` (CTAD from the result). `update(φ, y)` returns false and changes nothing on a failed design, a φ or y not finite, or λ + φᵀPφ degenerate; `last_status()` says which (`UpdateStatus`). `predict(φ)`, `state()` (θ, P, the last gain and residual), `reset()` (the design's θ₀, P = p₀·I), `reset(θ₀)`, `valid()`, `forgetting_factor()`, `sample_time()`. `gains()`/`set_gains(g)`: τ and p₀, λ recomputed at the design's Ts, θ and P kept, refused (false, nothing changed) as the design would refuse them. `limits()`/`set_limits(lim)` (real T): the box, from the next update, refused when not a box. No `Law` specialization.

### `design::first_order_plant_estimator`

[estimation/parameter_estimation.hpp](../inc/damp/estimation/parameter_estimation.hpp)

```cpp
design::first_order_plant_estimator(const FirstOrderPlantEstimatorConfig<T>& config, T Ts, opts...); // → FirstOrderPlantEstimatorResult<T>; opts: design::rls's, on θ = (a, b)
```

```cpp
constexpr auto res = design::first_order_plant_estimator({.memory = 10.0, .p0 = 1e4}, 0.01);
static constinit FirstOrderPlantEstimator<float> est{res}; // each tick: est.update(y, u); K = est.gain(), τ = est.time_constant()
```

`design::rls<2>` on the ZOH form y_k = a·y_{k−1} + b·u_{k−1}, then K = b/(1 − a), τ = −Ts/ln a.

| Parameter | Type (default) | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `config.memory` | `T` (`max()`: never forgets) | [s] The RLS's τ | As `design::rls`'s |
| `config.p0` | `T` (100) | The RLS's prior covariance | As `design::rls`'s |
| `config.confidence_scale` | `T` (10⁻³) | Covariance trace at which `confidence()` reads 0.5 | Finite > 0 → `invalid_parameter` |
| `Ts` | `T` | [s] | As `design::rls`'s |

Options: `design::rls`'s, on θ = (a, b): a `ParameterLimits` that keeps the pole a in (0, 1), an `InitialEstimate` from a nameplate (a = e^{−Ts/τ₀}, b = K₀(1 − a)). Output `FirstOrderPlantEstimatorResult<T>`: `rls` (`RlsResult<2, T>`), `confidence_scale`, `success`, `status`; `operator bool`, `.as<U>()`. Runtime `FirstOrderPlantEstimator<T = float>` (CTAD from the result): `update(y, u)` (a y or u not finite is refused and drops the pair), `last_status()`, `pole()`, `gain()`, `time_constant()`, `parameters()`, `valid()` (a successful design, data, and a pole in (0, 1)), `confidence()`, `residual()`, `reset()`; `gains()`/`set_gains()` and `limits()`/`set_limits()` are its RLS's.

### `design::dob`, `classical_dob`

[estimation/dob.hpp](../inc/damp/estimation/dob.hpp)

```cpp
design::dob(const DOBSpec<T>& spec, T Ts, opts...);                             // → DOBResult<T> → DOB<T>
design::classical_dob<NQ = 1>(plant, Ts, const ClassicalDobSpec<T>& spec, opts...); // continuous plant, sampled at Ts → ClassicalDobResult → ClassicalDOB
design::classical_dob<NQ = 1>(sys_d, const ClassicalDobSpec<T>& spec, opts...);     // discrete plant
```

```cpp
constexpr auto dob = design::dob({.bandwidth = 50.0, .leak_time = 2.0}, 1e-3, design::DisturbanceLimits{.lower = {-5.0}, .upper = {5.0}});
constexpr auto cdob = design::classical_dob<2>(plant, 1e-3, {.q_bandwidth = 200.0});
```

`dob`: d̂ ← (1 − leak)·d̂ + gain·ν, the innovation ν = y − ŷ the caller forms; gain = 1 − e^{−ω_b·Ts}, so with ŷ carrying d̂ it follows d as a first-order lag at ω_b, and leak = 1 − e^{−Ts/τ}. `classical_dob`: the Pₙ⁻¹·Q observer on the ZOH model with its one-sample delay removed, Q = ((1 − p)/(1 − p z⁻¹))^NQ, p = e^{−ω_q·Ts}.

| Parameter | Type | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `spec.bandwidth` | `T` | [rad/s] ω_b | Finite > 0 → `invalid_parameter` |
| `spec.leak_time` | `T` (0) | [s] τ; 0 or `max()`: no leak | Finite ≥ 0 → `invalid_parameter` |
| `Ts` | `T` | [s] | Finite > 0 → `invalid_sample_time` |
| `plant` / `sys_d` | `StateSpace<NX, 1, 1, T, NW, NV>` | The nominal plant, strictly proper | Wrong domain → `invalid_sample_time`; an entry not finite → `bad_weights`; D ≠ 0 → `invalid_parameter`; no causal inverse → `singular`; a sampled zero on or outside the unit circle → `not_stabilizable` |
| `spec.q_bandwidth` | `T` | [rad/s] ω_q, each section's corner | Finite > 0 → `invalid_parameter` |
| `NQ` | `size_t` (1) | Q's sections | ≥ 1 (compile) |

Options: the [estimators' matrix](#estimators). `DisturbanceLimits` (both) clamps d̂ after each update; `InnovationDeadband` (`dob`) takes a small ν as 0.

Output: `DOBResult<T>`: `gains` (`DOBSpec`), `gain`, `leak`, `Ts`, `deadband`, `limits` (`DOBLimits{.disturbance}`), `steady_state_gain` (gain/leak; 0 for an integrator), `success`, `status`; `ClassicalDobResult<NX, NX + 1, 1, NQ + 1, T>`: `fy_num`, `fy_den`, `fu_num`, `fu_den` (the filters as z⁻¹ polynomials, for analysis), `pn_num`, `pn_den` (the plant's, one delay removed) and `q_step` (1 − p, what `ClassicalDOB` runs: Pn⁻¹ then Q's NQ first-order sections, which keeps float's accuracy at a slow Q), `Ts`, `limits`, `success`, `status`, `q_tf()`, `fy_tf()`. Both `.as<U>()`.

Runtimes: `DOB<T>`: `update(ŷ, y)`, `compensate(u)`, `gains()`/`set_gains(spec)` (the per-sample gain and leak recomputed at the design's Ts, d̂ kept, refused as the design would), `limits()`/`set_limits(lim)` (d̂ clamped at once), `gain()`, `leak()`, `deadband()`, `sample_time()`, `state()`, `valid()`, `last_status()`, `reset()`. `ClassicalDOB<…>`: `step(y, u_command)`, `back_calculate(u_sat)`, `disturbance()`, `limits()`/`set_limits(lim)`, `valid()`, `last_status()`, `reset()`. No `Law` specialization.

### `design::pll`

[filters/pll.hpp](../inc/damp/filters/pll.hpp)

```cpp
design::pll(T f_nom, type_identity_t<T> Ts, const PLLSpec<T>& spec, opts...); // → PLLResult<T> → SinglePhasePLL, ThreePhasePLL, DsogiPll
```

```cpp
constexpr auto pll = design::pll(50.0, 1e-4, {.bandwidth = 2.0 * pi * 10.0, .damping = 0.707});
static constinit ThreePhasePLL<float> grid{pll.as<float>()}; // each tick: grid.step(v_abc, Ts);
```

The loop filter is a PI from the per-unit phase error sin(θ − θ̂) to the frequency offset [Hz] about f_nom; linearized, the phase loop is s² + 2ζω_n s + ω_n², so Kp = 2ζω_n/(2π) and Kᵢ = ω_n²/(2π), with the tracking time Kp/Kᵢ. A continuous design: it holds while ω_n·Ts is small. The three kinds take the same result; the SOGI and MSTOGI front ends keep their α.

| Parameter | Type | Meaning, units | Constraints → refusal |
| --- | --- | --- | --- |
| `f_nom` | `T` | [Hz] Nominal frequency | Finite > 0 → `invalid_parameter` |
| `Ts` | `type_identity_t<T>` | [s] The loop filter's period | Finite > 0 → `invalid_sample_time` |
| `spec.bandwidth` | `T` | [rad/s] ω_n | Finite > 0 → `invalid_parameter` |
| `spec.damping` | `T` (1) | ζ | Finite > 0 → `invalid_parameter` |

Options: an `InputLimits` on the frequency offset [Hz] (left out: ±f_nom/2), a box or `invalid_parameter`.

Output `PLLResult<T>`: `gains` (`PLLSpec`), `nominal_frequency`, `Ts`, `loop_filter` (the `design::pid` result of the PI, its limits and tracking time), `success`, `status`; `operator bool`, `.as<U>()`. Runtimes: `step(…, Ts)` at the measured period (nothing while not `valid()`), `frequency()`, `phase()`, `reset()`, `valid()`, `nominal_frequency()`, `gains()`/`set_gains(spec)` (Kp, Kᵢ and the tracking time from a new ω_n and ζ, the integral kept, refused as the design would), and the public `loop_filter` (a `PIController`, its `limits()`/`set_limits()`). `SinglePhasePLL` keeps `integrator_leak`, `DsogiPll` `sogi_gain` and the sequences. No `Law` specialization.

### `design::encoder_tracker`

[encoder/tracker.hpp](../inc/damp/encoder/tracker.hpp)

```cpp
design::encoder_tracker(const EncoderTrackerSpec<T>& spec, T Ts, opts...); // → EncoderTrackerResult<T> → EncoderTracker<T>
```

```cpp
constexpr auto trk = design::encoder_tracker({.bandwidth = 1000.0}, 1e-4, design::InitialEstimate{{0.0, 0.0}});
static constinit EncoderTracker<float> tracker{trk.as<float>()}; // tick: tracker.predict(Ts); reading: (void)tracker.update(counts, dt);
```

The encoder PLL: kₚ = 2ω_bw, kᵢ = ω_bw², critically damped. Refused with `invalid_sample_time` (Ts), `invalid_parameter` (ω_bw not finite > 0, a starting state not finite) and `not_stabilizable` for ω_bw·Ts ≥ 2√2 − 2 ≈ 0.83, where the loop with a reading every Ts goes unstable. Options: an `InitialEstimate{{p₀, ω₀}}` ([counts, counts/s]) and `InterpolatePosition`. Output `EncoderTrackerResult<T>`: `gains`, `kp`, `ki`, `Ts`, `x0`, `interpolate_position`, `success`, `status`; `.as<U>()`. Runtime: `predict(dt)`, `update(counts, dt)` (false, nothing changed, on a failed design, a reading not finite or a dt not finite and positive; `last_status()`), `position()`, `omega()`, `reset(…)`, `gains()`/`set_gains(spec)` (refused at the design's Ts as the design would), `sample_time()`, `valid()`. No `Law` specialization.

### `design::relay_test`

[estimation/relay_autotune.hpp](../inc/damp/estimation/relay_autotune.hpp)

```cpp
design::relay_test(const RelayTestSpec<T>& spec, T Ts, opts...); // → RelayTestResult<T> → RelayAutotuner<T>
```

```cpp
constexpr auto test = design::relay_test({.amplitude = 1.0, .hysteresis = 0.05}, 0.02, design::InputLimits{.lower = {-2.0}, .upper = {2.0}});
static constinit RelayAutotuner<float> tuner{test.as<float>()}; // tick: const auto out = tuner.step(y); apply out.u
```

The relay: `amplitude` d⁺ (> 0), `hysteresis` ε (≥ 0) and `amplitude_neg` d⁻ (≥ 0; 0: symmetric). Options: `InputLimits` (the command's box, which must hold both levels u_bias + d⁺ and u_bias − d⁻), `OperatingPoint{.setpoint, .bias}`, `LimitCycle{.warmup, .measure, .period_tolerance}` and `Timeout{.seconds}`. All refusals `invalid_parameter`, a Ts `invalid_sample_time`. Output `RelayTestResult<T>`: `relay`, `operating_point`, `cycle`, `timeout`, `limits` (`RelayLimits{.input}`), `Ts`, `success`, `status`; `.as<U>()`. Runtime: `step(y)` → `{u, status, Ku, Tu, Ks}`, `reset()`, `status()`, `Ku()`, `Tu()`, `Ks()`, `limits()`/`set_limits(lim)` (refused for a box that clips a level). Its result is `design::Ultimate{.Ku, .Tu[, .K = Ks]}` for `design::pid`.

### Nonlinear filters

The EKF and UKF are built from their model, with no `design::` call: the model is the design. The error-state filters take a design from their noise. No `Law` specialization. Every one reports `valid()` and `last_status()`, and refuses a non-finite reading or innovation.

#### `ExtendedKalmanFilter<Model, T>`

[estimation/ekf.hpp](../inc/damp/estimation/ekf.hpp) · `ExtendedKalmanFilter(model, Ts, noise, x0 = 0, P0 = I)`, CTAD from all of them.

| Input | Type (default) | Meaning, constraints |
| --- | --- | --- |
| `model` | `Dynamics` callable `f(x, u)` | Continuous ẋ = f(x, u); NX, NU from its call operator; an optional `jacobian(x, u)` (else central differences) |
| `Ts` | `T` | [s] predict's integration step, finite > 0 (else not `valid()`) |
| `noise` | `KalmanNoise{.process}` | Process noise, a density on ẋ (NX × NX, PSD), integrated over each step |
| `x0`, `P0` | `ColVec<NX>` (0), `Matrix<NX, NX>` (I) | Initial estimate and covariance, P₀ PSD |

Carries the covariance factor S (P = S Sᵀ). Ticks: `predict(u)`, `[[nodiscard]] bool update(h, y, R)` (`h` a `Measurement`, R PSD). A model or Jacobian that isn't finite at predict keeps the estimate and the factor, and the filter stops (not `valid()`).

#### `UnscentedKalmanFilter<Model, T>` (`UKF`)

[estimation/ukf.hpp](../inc/damp/estimation/ukf.hpp) · `UnscentedKalmanFilter(model, Ts, noise, x0 = 0, P0 = I, unscented = {})`.

| Input | Type (default) | Meaning, constraints |
| --- | --- | --- |
| `model`, `Ts`, `noise`, `x0`, `P0` | as the EKF | |
| `unscented.alpha` | `T` (0.5 in float, 1e-3 in double) | Sigma-point spread |
| `unscented.beta` | `T` (2) | Prior knowledge (2: Gaussian) |
| `unscented.kappa` | `T` (0) | Secondary scaling; λ = α²(n + κ) − n |

A square-root UKF: it carries the factor S. `covariance()` forms P from it, and `covariance_factor()` returns S. With β ≥ α² (the defaults) no step needs a downdate. Ticks: `predict(u)`, `[[nodiscard]] bool update(h, y, R)`. A model that isn't finite at a sigma point stops the filter (not `valid()`).

#### `ErrorStateKalmanFilter<NDX, T>`

[estimation/eskf.hpp](../inc/damp/estimation/eskf.hpp) · from a config `{.Qc, .P0}`, or from an `ESKFResult`.

| Input | Type (default) | Meaning, constraints |
| --- | --- | --- |
| `config.Qc` | `Matrix<NDX, NDX>` (I) | Process-noise density on δẋ, through G, PSD |
| `config.P0` | `Matrix<NDX, NDX>` (I) | Initial error covariance |
| `design::eskf_imu(AttitudeNoise{.gyro_density, .gyro_bias_walk, .accel_std, .initial_attitude_std, .initial_gyro_bias_std})` | → `ESKFResult<6, 3, T>{Qc, R, P0, success, status}` | Densities [rad/s/√Hz] and [rad/s/√s], the accelerometer as a 1σ per reading; no `Ts` |
| `design::eskf_marg(AttitudeNoise{…, .mag_std})` | → `ESKFResult<6, 6, T>` | As `eskf_imu`, plus the magnetometer's 1σ |

Both refuse only with `bad_weights`. Ticks: `predict(fn, dt)` or `predict(F, dt)`, integrating Q_c over the tick's dt by the trapezoidal rule (dt finite and > 0, else the tick is held); `[[nodiscard]] bool update_innovation(ν, H, R)`, which refuses a non-finite ν; `reset_error_state(G)`. `ESKFOrientationFilter<T, NY>` ([estimation/sensor_fusion.hpp](../inc/damp/estimation/sensor_fusion.hpp)) wraps it for IMU and MARG attitude; default-constructed, it is not `valid()` until assigned a design.

#### `InsNavigator<T>`

[estimation/ins_eskf.hpp](../inc/damp/estimation/ins_eskf.hpp) · from an `ESKFResult<15, 3>` or from `(ErrorStateKalmanFilterConfig{.Qc, .P0}, R_position, frame = NED, g = 9.80665)`.

| Input | Type (default) | Meaning, constraints |
| --- | --- | --- |
| `design::ins_eskf(InsNoise{.gyro_density, .accel_density, .gyro_bias_walk, .accel_bias_walk, .position_std, .initial_*_std})` | → `ESKFResult<15, 3, T>` | Q_c = diag(σ_g², σ_a², 0, σ_bg², σ_ba²); no `Ts` |
| `frame` | `NavFrame` (`NED`) | NED or ENU |
| `g` | `T` (9.80665) | [m/s²] |

Ticks: `predict(imu, dt)`, `update_position`, `update_velocity`, `update_zupt`, `update_heading(ψ, R_ψ)`, `update_orientation`, `update_pose`, `update_pose_heading`. Each update records `last_status()`, `refused` while not `valid()`.

### Orientation filters

[estimation/sensor_fusion.hpp](../inc/damp/estimation/sensor_fusion.hpp). Each takes a design call with a status and `.as<U>()`, and its runtime is built from the result. None takes options, a `Ts` or a `Law`: each step takes its own dt. A default-constructed filter is not `valid()` until assigned a design.

| Design | Result → runtime | Inputs, refusals |
| --- | --- | --- |
| `design::complementary(ComplementarySpec{.tau})` | `ComplementaryResult{tau}` → `ComplementaryFilter<T>`, `ComplementaryFilter<T, T>` | [s] the crossover time constant, > 0 |
| `design::madgwick(MadgwickSpec{.gyro_error})` | `MadgwickResult{gains}` → `MadgwickFilter` | [rad/s] the gyro's error ω̃; β = √(3/4)·ω̃ (Madgwick 2010, §3.6) |
| `design::madgwick(MadgwickGains{.beta})` | as above | [rad/s] a β you have |
| `design::mahony(MahonyGains{.Kp, .Ki})` | `MahonyResult{gains}` → `MahonyFilter` | Kp [rad/s] > 0, Ki [rad/s²] ≥ 0 |

All refuse with `invalid_parameter`.

### Simple estimators

- `StateVariableFilter` reports `last_status()`: a non-finite measurement (or any while not `valid()`) is refused and the state holds.

---

## MATLAB® shims

[matlab.hpp](../inc/damp/matlab.hpp), host only. Each line is what the shim calls.

- `matlab::pid(Kp, Ki, Kd, Tf)`, `pidstd(Kp, Ti, Td, N)`, `pidstd2`, `make1DOF`, `make2DOF` → no design call; continuous `design::PIDGains`.
- `matlab::pidtune(sys, wc)` → `design::detail::loop_shape` (LoopShape's fit, not `design::pid`); `optional<design::PIDGains>`.
- `matlab::c2d(gains, Ts)` → `design::pid(design::Parallel{…}, Ts, DerivativeFilter, SetpointWeights, AntiWindup)`.
- `matlab::lqr(A, B, Q, R, N)` → `design::state_feedback(StateSpace{A, B}, {Q, R, N})` on the continuous plant, the CARE's gain; `LQRResult`, the bare gain.
- `matlab::dlqr(A, B, Q, R, N)` → `design::state_feedback` on the discrete (A, B), the DARE's gain; `LQRResult`.
- `matlab::lqrd(A, B, Q, R, Ts, N)`, `lqrd(sys, Q, R, Ts, N)` → `design::state_feedback(plant, Ts, {Q, R, N})`.
- `matlab::lqry(A, B, C, D, Qy, R)` → `design::state_feedback` on the continuous plant with {CᵀQyC, R + DᵀQyD, CᵀQyD}; `lqry(sys, Qy, R)` → `design::state_feedback(sys, {Qx, Ru, N})`.
- `matlab::lqi(sys, Q, R[, Ci or {i…}])` → `design::state_feedback` with an `IntegralAction`, MATLAB®'s Q on [x; xi] split into the plant's and the integrators' (x–xi cross weights → `bad_weights`).
- `matlab::lqg(sys, Q, R, Qn, Rn, N)` → `design::state_feedback(sys, {Q, R, N}, design::KalmanNoise{Qn, Rn})`.
- `matlab::lqgreg(kest, reg)` → `design::state_feedback`'s own steps (`design::detail::with_gain`, `with_limits`) with the filter `kest`: the result of `design::state_feedback(plant, weights, KalmanNoise{…})`; `invalid_sample_time` for a continuous `reg` or one whose `Ts` is not the filter's.
- `matlab::lqgreg(kest, K)`, MATLAB®'s bare gain → `design::detail::given_gain_on` on the filter's model (the check `Gain{.K}` takes: `invalid_parameter`, `not_stabilizable`), then `lqgreg(kest, reg)`.
- `matlab::lqgtrack(sys, Q, R, Qn, Rn[, Ci or {i…}])` → `design::state_feedback` with an `IntegralAction` and a `KalmanNoise`.
- `matlab::dlqe(A, G, C, Q, R)` → `design::kalman(sys_d, KalmanNoise{Q, R})`.
- `matlab::kalmd(sys, Qn, Rn, Ts)` → `design::kalman(plant, Ts, KalmanNoise{Qn, Rn/Ts})`.
- `matlab::place(A, B, p)`, `acker(A, B, p)` → `design::detail::place`, the placement kernel `state_feedback`'s `Poles` and `observer`'s poles use; `PlaceResult`, the bare gain.

No shim maps onto `pr`, the lead-lag designs, `repetitive`, `smc`, `stsmc`, `adrc`, `esc`, `smith_predictor`, `steady_state_target`, `mpc`, `observer`, `mhe` or `eso`.

---

## Pending in v0.4

This page documents `main` with [#178](https://github.com/Wetmelon/damp/pull/178) (the second half of [#160](https://github.com/Wetmelon/damp/issues/160): every matrix family's `Law` tunable by default, `::Runtime` renamed `::Dense`), [#153](https://github.com/Wetmelon/damp/issues/153) (via [#168](https://github.com/Wetmelon/damp/pull/168): `design::mhe`'s delays, measured disturbance, predict/update split and `RecursiveArrival`), [#170](https://github.com/Wetmelon/damp/issues/170) (`design::mhe`'s disturbance models, offset-free), [#177](https://github.com/Wetmelon/damp/issues/177) and [#173](https://github.com/Wetmelon/damp/issues/173) (one filter design call, `design::observer`, its gain spec positional; `place_observer` and `reduced_order_observer` deleted), [#171](https://github.com/Wetmelon/damp/issues/171) (`Gain{.K}`, a given gain in `state_feedback`'s weights slot), and [#139](https://github.com/Wetmelon/damp/issues/139) (`design::mpc`'s DARE terminal cost by default, `TerminalWeight` for the plain cost, the unconstrained loop certified). Changes queued for v0.4.0 that will change it:

- [#152](https://github.com/Wetmelon/damp/issues/152): the nonlinear filters (EKF, UKF, ESKF, INS) move onto the design shape.
- MHE's `Law` gets the three spellings in a follow-up to [#153](https://github.com/Wetmelon/damp/issues/153).
- [#176](https://github.com/Wetmelon/damp/issues/176): the code and docs mismatches this page found.

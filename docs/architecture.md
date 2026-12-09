# Architecture

How Damp's public API is shaped: the design calls, the ticks, the limits, the errors, delays, the noise, and the three spellings of a deployed law. [AGENTS.md](../AGENTS.md) holds the rules a change must keep, and this page is the context for them. Each design's own detail is in its header's Doxygen, indexed by [REFERENCE.md](../REFERENCE.md), and the option matrices are in [design_calls.md](design_calls.md).

- [Architecture](#architecture)
  - [Design to deploy](#design-to-deploy)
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
  - [Errors](#errors)
  - [The three spellings of a law](#the-three-spellings-of-a-law)

## Design to deploy

Every law climbs the same ladder, with the same objects at design time and on the target:

```text
design::fn(...)  →  Result { gains, success, .as<U>() }  →  Runtime.tick(...)
```

- `damp::design::` holds the heavy synthesis, run at compile time or at start-up, never at the PWM rate.
- A result carries `.as<U>()`, `success`, a `DesignStatus` and an `explicit operator bool()`.
- Plant builders and the host simulation are not this ladder.

## Vocabulary

- The matrices are `Matrix`, `ColVec`, `RowVec` and their views; `matrix.hpp` includes `block`, `colvec`, `concat`, `const_matrix`, `core`, `decomposition`, `eigen`, `functions`, `generalized_eigen`, `pattern_matrix`, `rowvec`, `solve`, `svd` and `views`, in any order.
- A plant is a `StateSpace`.
- The geometry types are `DCM`, `Quaternion` and `Euler`: `EulerZYX` is aerospace yaw-pitch-roll, and `EulerXYZ` robotics roll-pitch-yaw.

## Design calls

### Positional arguments

- What every call needs is positional: the plant, `Ts` for a continuous one, and the spec.
- The spec after a plant (and `Ts`) names its type, one of the kinds its slot takes, with no default; bare braces do not compile, and the refusal names the kinds.
  - Each design lists its slot's kinds once, `using fn_spec = spec_set<kind::…>;`, beside its `option_set`, and bare braces reach the slot as `detail::Unspelled`, its default, which the check refuses.
  - A design with no plant whose spec comes first, before `Ts` (`dob`, `adrc`, `pr`, `lead_lag`, `smc`, `esc`, `repetitive`, …), takes its one spec type in bare braces, its scalar from `Ts`: `design::dob({.bandwidth = 50.0}, kTs)`.
- `state_feedback`'s spec is `LQRCost{.Q, .R, .N}`, the cost of the LQ gain, `Poles{…}` for the gain placed there, or `Gain{.K}` for one given.
- A filter design's spec is its gain's, `observer(plant, kTs, spec)`:
  - `KalmanNoise{.Q, .R}` is a noise, and gives the Kalman gain.
  - `kalman(plant, kTs, noise)` is the same call, and `mhe` takes the noise too.
  - `ObserverPoles{p, …}` are the error poles.
  - `ObserverGain{.M}` is a gain given.
- `mpc`'s spec is its cost, `MPCCost{.Qy, .Rdu, .Ru}`, each weight left out its default.
- A spec takes its sizes and scalar from its fields, and the design converts the scalar to the plant's, as it converts an option's.
- A filter's result is one template, `ObserverResult<…, Spec>`, with the spec's kind in its type.
  - `KalmanResult` is the Kalman kind.
  - It is the only kind with Q, R and P, and with a `Law<kRes, T>::Recursive`.
- A design on a plant has two overloads, `fn(sys, …, opts...)` and `fn(plant, Ts, …, opts...)`.

### The trailing pack

- The rest is a trailing pack, recognized by type.
- The option types are in `design/options.hpp`: `KalmanNoise`, `ObserverPoles`, `ObserverGain`, `InputDelay`, `OutputDelay`, `IntegralAction`, `TrackedOutputs`, `InputLimits`, `InputRateLimits`, `DemandLimit`, `OutputLimits`, `StateLimits`, `DareCost`, `InvariantSet`, `TerminalCost`, `QPIterations`, a disturbance model, `MeasuredDisturbance`, `Handover`, an RLS's `ParameterLimits` and `InitialEstimate`, and others.
- A call takes at most one option of each kind, in any order, and refuses anything else at compile time.
- A design lists the kinds it takes once in its header, `using fn_options = option_set<kind::…>;`.
  - Kinds that exclude each other are a group on the list, `one_of<kind::…>`: a call gives one of them at most, and each pair has its own refusal (an `IntegralAction` beside a `TrackedOutputs`, two filter specs).
  - Its call checks that list, and its refusal names it.
  - `tests/test_option_table.cpp` pins it.
  - `make` checks the matrices of [design_calls.md](design_calls.md) against it, and `make option-table` rewrites them.

### Options, not costs

What the gain does not depend on is an option, not part of the cost.

- The limits on u and on its rate (per second) are `InputLimits{.lower, .upper}` and `InputRateLimits{.lower, .upper}` in both families.
  - An LQ law clamps its command and its move.
  - An MPC's QP carries rows for each, and the Δu rows only with an `InputRateLimits`.
- An LQ design bounds what its outer terms ask of a state with a `DemandLimit{.state, .outer, .lower, .upper}`.
- An MPC's output and state limits are `OutputLimits{.outputs, .lower, .upper}` and `StateLimits{.states, .lower, .upper}`.
- An MPC's terminal ingredient is an `InvariantSet` or a `TerminalCost{.Qy}`.
  - With none, it is the DARE terminal cost, which `DareCost` spells.
  - The unconstrained loop is certified Schur stable whichever it is.
- An MPC's QP budget is a `QPIterations`.
- An operating point is the runtime's, `set_input_target`; otherwise Ru is measured from the target's input.
- An option carries its own numbers, so the cost is the same with or without it:
  - `IntegralAction{.Q, .limits, .tracking_time, .outputs}` carries the integrators' cost and limits.
  - `KalmanNoise{.Q, .R}` carries the noise, Kalman's letters for the covariances: `.Q` the process noise's, a density on a continuous plant (`design::discretize_process_noise` integrates one over a period), and `.R` each sample's readings', a variance with no Ts scaling (`damp::reading_variance` from a noise density). The two are different kinds of number on a continuous plant: [Noise](#noise) gives the reasons. Both are required: no value stands for one left out.
  - A disturbance model carries d's random walk, `.walk`, which a Kalman filter reads, so the same noise passes to a design with a disturbance model or without one.
  - `InputDelay<N>{θ}` and `OutputDelay<M>{θ}` carry the delays.

### The reference and the target

- Both families hold r through one target, the design's `res.target`.
- The target holds the outputs a disturbance model's `.outputs` lists.
- Without a disturbance model, it holds the outputs a `TrackedOutputs` lists, and every output when the one given lists none.
- A target holds at most one output per input.
- With neither, the law is a regulator and takes no r, and an MPC runs as an LQR.
- An MPC's QP weighs every plant output: the held ones toward r, the others toward the target's values.
- It bounds the outputs an `OutputLimits` lists.

### Which law the options pick

`state_feedback`'s runtime is `StateFeedback`. Four names name what the options produce, each an alias of it that refuses another kind's design:

| Name | Options |
| --- | --- |
| `LQR` | None of the below |
| `LQI` | An `IntegralAction` |
| `LQG` | A filter: a `KalmanNoise`, `ObserverPoles` (the filter placed) or an `ObserverGain` (its gain given), with or without a disturbance model |
| `LQGI` | A filter and an `IntegralAction` |

- Each takes `LQRCost`, `Poles` or `Gain` as its spec, with the same result and runtime.
- `mpc` runs as one runtime, `MPC`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles` or `ObserverGain`).
- With a filter and a disturbance model, an LQG or an MPC estimates d and holds r without offset: the same name, and no alias of its own ([#271](https://github.com/Wetmelon/damp/issues/271)).
- A `MeasuredDisturbance` adds to any of them.
  - An LQI or an LQGI then takes at most one integrator per input.
  - The target is the steady state under d.
  - A filter takes d as a known input after u.

### The PID's call

- `pid(model, Ts, rule, opts...)` is the PID's one call, and its runtime is `PIDController`.
- The model is an `FOPDT`, a relay test's `Ultimate`, or a continuous `StateSpace` or `TransferFunction`.
- The rule sits in the spec's slot: `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement` or `Poles`.
- A rule on a model it cannot use is refused at compile time.
- Gains you have, `Parallel` or `Standard`, take the place of both the model and the rule.
- Its options are `InputLimits` (one input), `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}` and `AntiWindup{.tracking_time, .limits}`.
- `AntiWindup`'s `.limits` is the integral term's clamp, in u's units.

### How an option is spelled

- Every option is `design::`, as the spec before it and the result after it: `design::InputLimits{…}`, `design::InputDelay{θ}`, `design::OperatingPoint{…}`, `design::DemandLimit{…}`.
  - A type is `design::` when it exists for a design call: its spec, its options, its result and the limits structs a result hands its law. The plant (`StateSpace`, `TransferFunction`), the math it is written in (`Matrix`, `Bounds`) and the runtimes are `damp::`.
  - A type keeps its one name where something else takes it too: `discretize(sys, kTs, design::InputDelay{θ})`, `law.set_operating_point(design::OperatingPoint{…})`, `l.demand = design::DemandLimit{…}`.
  - [tools/option_table.py](../tools/option_table.py) fails on an option type declared outside `damp::design`.
- A weight an option's size comes from is a value, a scalar or a `Matrix`.
- `KalmanNoise` deduces its sizes from its fields, and a disturbance model its walk's from `.walk`, beside its list.
- A limit option's ends are flat, `.lower` and `.upper`, each unbounded when left out, as a `Bounds`' are.
  - Vectors are written flat: `{-0.5}` for one channel.
  - A `DemandLimit`'s ends are scalars.
- A box inside an option that is not a limit is `.limits` (`IntegralAction`, `AntiWindup`).
- A list of indices is a C array: `DemandLimit::outer`, `TrackedOutputs::outputs`, `OutputLimits::outputs`, `StateLimits::states`, `IntegralAction::outputs`, and the disturbance models' `outputs`.
  - Its length is deduced from bare braces, which no class member's is.
  - The type with none listed (NZ = 0) is a specialization without the array.
- `InputLimits`' and `InputRateLimits`' ends are C arrays too, one entry per input.
  - An end left out starts at the other end's unbounded value (`detail::end_left_out`).
- A design call in a Doxygen example or a doc passes the sample time as a named constant, `kTs`, never a bare literal between the plant and the spec.

### Why a pack

- The pack is the one spelling: there is no options or config struct.
- A named option in a pack is left out, combined, forwarded and deduced inside a template.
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
- `state_feedback` (every LQ law), `observer` (every filter), `mhe` and `mpc` take the continuous plant and the delay as a trailing option, `fn(plant, Ts, config, …, InputDelay<N>{θ})`.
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
  - The design integrates it over one period through the dynamics (Van Loan, `design::discretize_process_noise`), so the same Q gives the same filter at any rate. The caller never multiplies it by Ts.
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
  - The two steps by hand are `discretize(plant, kTs)` and `design::discretize_process_noise`, then the discrete form. The continuous form also folds a delay and a disturbance's walk into the period's noise.

No design can check the kind of a number given to it.

- Q and R differ by a time in their units, so their sizes do not compare.
- A wrong kind is a factor of Ts, 1000 at 1 kHz, and the filter's bandwidth moves with a root of Q/R (the fourth root on a double integrator). The filter comes out a few times faster or slower, which is still a plausible filter.
- Check the noise against the sensor instead.
  - At rest, the variance of a log of the readings is R's diagonal.
  - Running, the innovations of a filter with the right noise are white, with the covariance S = CPCᵀ + HRHᵀ of its design. A variance well above S says Q or R was given too small, and one well below S too large.

## Ticks

- Estimators tick with `predict` and `update`, and controllers with `control`.
- An estimator's `predict` and `update` return nothing, and `last_status()` says what its last update did. Its `step` returns the estimate it holds, by const reference, a scalar by value (a `ClassicalDOB`'s returns its command, as a law's does).
- A fixed-gain observer (`FixedGainObserver`, and so an LQG's or an MPC's filter) keeps the last innovation its update took, for `innovation()`, on every `Law` spelling.
- `step` is predict, then update, then control: m_k in, u_k out.
- A SISO law (PID, PR, lead-lag, SMC, ADRC, and the others) has no split: `step(r, y)` is its whole tick, and `SisoController` asks for it.
- A low-latency ISR runs update, control, write, `back_calculate`, then predict.
- `back_calculate(u_sat, u_ff = {})` records the input applied.

### The forms of an LQ law's and an MPC's tick

`StateFeedback` and `MPC` share one set of forms, spelled once (`detail::TickForms`):

| Takes | control | step | track |
| --- | --- | --- | --- |
| Nothing: the regulator | `control()` | `step(m)` | `track(u, m)` |
| A reference | `control(r)` | `step(r, m)` | `track(u, r, m)` |
| A measured disturbance | `control(d)` | `step(d, m)` | `track(u, d, m)` |
| Both | `control(r, d)` | `step(r, d, m)` | `track(u, r, d, m)` |

- A law takes r when it holds outputs at a reference, and d when its design has a `MeasuredDisturbance`.
- Each form also takes a planned trajectory after r, `control(r, x_ref, u_ref)` and so on.
  - Without r it is absolute: x* and u* themselves.
  - Beside r it adds to the target's steady state.
- The forms of one law differ in their number of arguments, so a call names one.
- A law with one input returns its command as a number, as a SISO law does: `float u = law.step(r, x);`.
  - `applied()` reads a number too, and u, u_ref and `back_calculate` take one.
  - A one-entry r, d or m takes a number, as a `ColVec<1>` does.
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

- A law's output limit is a `Bounds`, unbounded by default.
- It is given as an `InputLimits` among its design's options, and refused when it is not a box.
- Every limit a law clamps into is a design option, so its `Law` holds only the ones given:
  - `InputLimits` and `InputRateLimits`.
  - An `IntegralAction`'s and an `AntiWindup`'s `.limits`.
  - A `DemandLimit`.
  - `DisturbanceLimits` on the d̂ of an LQG or MPC with a disturbance model, or a DOB's.
  - An ESC's `OperatingPointLimits` ([#228](https://github.com/Wetmelon/damp/issues/228)).

### Reading and setting them

- Every law (LQ, MPC, PID and the other SISO laws) reads its run-time limits with `limits()` and sets them with `set_limits(lim)`.
- `set_limits` refuses a limit that is not a box: it returns false and changes nothing.
- On a `constexpr` design's `::Tunable`, it also refuses a limit its design left out.
  - That `::Tunable` holds no code and no RAM for the limit, and reads it back unbounded.
  - `::Dense` takes any limit ([#221](https://github.com/Wetmelon/damp/issues/221)).
- A `constexpr` design's `Law` reads its limits and has no `set_limits`: they are constants of the type, as its gains are.
  - The concepts are `ReadsLimits` and `HoldsLimits`.
  - An MPC's `Law` keeps its QP data, and so its limits, in members.
- Laws whose gains a user retunes take them with `gains()` and `set_gains(g)`.
- `Cascade` and `SmithPredictor` forward to the law they hold, and `SwitchedController` sets every law's.

### The limits structs

A law's limits struct starts with `input`, and a design result holds the same struct as `limits`:

| Struct | Fields |
| --- | --- |
| `StateFeedbackLimits`, `MPCLimits` | `input`, then `input_rate`, …, `disturbance` (from `DisturbanceLimits`) |
| `design::PIDLimits` | `input`, `input_rate`, and `integral`, on the I term in u's units, from `AntiWindup` |
| One per SISO family | `input`, `input_rate` |
| PR's | Also `resonant`, its resonant sum in u's units, from `AntiWindup` |
| ESC's | `input`, `operating_point` (from `OperatingPointLimits`) |
| `MHELimits` | `state`, the bounds of the states its `StateLimits` lists, and `disturbance`, those of d̂ with a disturbance model, hard rows of the window |
| `RlsLimits` | `parameters`, the box its `ParameterLimits` gives |

- The MHE reads and sets its limits the same way; `design::mhe` takes `kalman`'s disturbance models.
- An RLS (`design::rls`) reads and sets its `RlsLimits` too, and retunes its memory τ with `gains()` and `set_gains(g)`.

### The clamp and the law's memory

- The tick returns a command inside its limits.
- With nothing else set, the law's memory holds against that clamp: conditional integration, or an observer or internal model on the clamped command.
- A clamp after the law is reported with `back_calculate`, to the same effect.
- A new law with memory gets all of it: `tests/test_contract.cpp` checks every SISO runtime against `SisoLaw` (`concepts.hpp`) and lists the gaps each still has.

### Move limits

- A move limit is an `InputRateLimits`, a rate in u's units per second.
- Each runtime multiplies it by its period: T_s, or a measured dt.
  - `detail::move_bound` does it, never overflowing, and keeps an unbounded end unbounded.
  - At T_s it is done once, where the limit or the period is set (`detail::MoveLimit`), never on a fixed-rate tick.
- On an MPC, a move limit is rows of the QP.
- On an LQ law and every SISO law but ESC, it is a clamp of the move from the input applied last tick, before the command's clamp.
  - The ESC takes none, because it would clip the dither.
  - The memory holds against the move clamp as against the command's.
  - A SISO law's is `detail::SisoCommand`, which `back_calculate` and `track` move.

### State and output limits

- State and output limits are `design::mpc`'s (`OutputLimits`, `StateLimits`).
- `design::mhe` takes a `StateLimits`, soft or hard as the MPC's.
- An `ActionGovernor` puts them around any law.

## Errors

- A refusal is reported through `optional`, `bool success`, `DesignStatus`, `valid()` or a compile-time constraint.
- There are no exceptions, and no run-time faults anywhere.
- A refusal is a compile error only under constant evaluation.
- At run time it is reported through the result or `valid()`, and the application decides.

## The three spellings of a law

A `constexpr` design deploys as `Law<kRes, T>` in three spellings, on every family but the MHE (a follow-up to [#153](https://github.com/Wetmelon/damp/issues/153)), const by default:

- `Law<kRes, T>` takes its structure from the design and holds its values as constants of the type.
  - The structure is which terms exist, the sizes, which matrix entries are exactly 0, and which options and limits the design gives.
  - The values are the gains and the limits.
  - It has no `set_gains` or `set_limits`.
  - An MPC keeps its QP data and limits in members ([#227](https://github.com/Wetmelon/damp/issues/227)).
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
- So `Law` is constant wherever it compiles.

The masked product:

- Every product with a matrix of a `constexpr` design's `Law` goes through one masked product, `detail::sparse_mul` (`controllers/detail/masked_gains.hpp`).
- It is expanded over the design's nonzeros, so an exact 0 is no code by construction, whatever the floating-point flags.
- Some stores are dense on purpose:
  - An MPC's QP data, in members ([#227](https://github.com/Wetmelon/damp/issues/227)).
  - A `KalmanFilter`'s covariance, on a `PatternMatrix`.
  - An LQ `::Tunable`'s back-calculation map `Unwind`, which `set_gains` recomputes.
  - The MHE, whose `Law` is its runtime with members.
- A new runtime with a matrix gets the three stores through it: dense members, `detail::MaskedOf<kM>` and `detail::ConstantMasked<kM>`.

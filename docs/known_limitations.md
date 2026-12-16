# Known limitations

0.x: breaking renames are allowed (no deprecation cycle). See [AGENTS.md](../AGENTS.md). Compiler bugs that change results are in [known_issues.md](known_issues.md).

| Topic | Status |
| ----- | ------ |
| API stability | 0.x — breaking renames allowed |
| Example coverage | Teaching demos for the main paths; not one example per REFERENCE row |
| H∞ synthesis / mixsyn, μ | Not implemented; `norm_hinf` and SISO / loop-at-a-time disk margins ship |
| Motor / power / motion packs | Not in this public tree; the FOC slice (`foc.hpp`, `modulation.hpp`, `spm.hpp`) is the exception |
| No C++ standard headers | The core builds without them; `damp/workbench.hpp` does not: [below](#no-c-standard-headers) |
| Delay in a design | An option of the sampled designs, with the gaps [below](#delay-in-a-design) |
| Limits and anti-windup | One contract, with the gaps [below](#limits-and-anti-windup) |
| A large operating point in float | A float reading far from 0 against the resolution the loop needs has lost it before the law sees it: [below](#a-large-operating-point-in-float) |
| NaN and ±Inf | A parameter is refused; on a tick, a filter refuses a reading that is not finite and a law checks nothing else: [below](#nan-and-inf) |
| A rest point's drift | Judged against the rounding of ẋ's terms, or a `RestTolerance` the caller states; terms that cancel at the point are not measured: [below](#a-rest-points-drift) |

## No C++ standard headers

- The core builds on ETL with `ETL_NO_STL`, math `FREESTANDING` or `HEADER` ([guide](guide.md#etl-instead-of-the-standard-library)).
- `make nostd-check` emulates this with `-nostdinc++` on GCC.
- It is also checked by hand on Clang 19 and 23 and arm-none-eabi.
- It is not tried on a toolchain that truly ships none, such as avr-gcc.
- `damp/workbench.hpp` still needs the standard library.

## Delay in a design

On the input, in the design:

- The sampled designs (`state_feedback`, `kalman`, `observer`, `mhe`, `mpc`) take the continuous plant and the `InputDelay`: `design::state_feedback(sys, Ts, cost, noise, design::InputDelay<N>{θ})`.
- The model has N·NU delay states after the plant's, one delay per channel or one for all.

On the measurement, in the filter's design:

- `kalman`, `observer` and `mhe`, and `state_feedback` and `mpc` with a filter (a `KalmanNoise`, `ObserverPoles` or an `ObserverGain`), take the `OutputDelay`.
- Its M·NY delay states are the filter's alone.
- The model, `discretize(sys, Ts, design::InputDelay<N>{θ}, design::OutputDelay<M>{θ})`, has NX + N·NU + M·NY states.
- An LQGI's integrators integrate the late reading: they agree with the gain's model at a steady state, not in a transient.

Disturbances:

- Every disturbance reaches a late reading exactly, as it was when the reading was taken.
- An estimated d reaches it as a state of the plant held over the period, through its B_d and C_d (an `InputDisturbance`'s through u).
- A `MeasuredDisturbance`'s reaches it as the plant moved under it.
- An `InputDisturbance` on a delayed plant reaches the plant through the delay states, and its walk moves x only through them.
- That is exact for a delay of a sample or more. After a shorter delay's switch, it leaves out the part of the last period.

The MHE:

- An `MHE`'s window reads the input's delay states as inputs, and each late reading at the window state it was taken at. A design with an `OutputDelay` of any length deploys in float.
- Readings with correlated noise that are taken at different samples and arrive together are weighed as independent.
- After a restart, the readings taken before the first sample are not used. The estimate then differs from a Kalman filter's started at the same state, and the difference decays as the filter's poles.
- With an `InputDisturbance`, the input's delay states hold u + d, so the window estimates them. Their shift holds no noise of its own, and the window weights it by 1/δ, δ = √ε of the window's noise.
- Its Hessian's condition then grows to about 1/√ε, so such a design in double does not deploy in float: `as<float>()` refuses it. `CustomDisturbance{.Bd = B}`, a load on the plant, keeps the delay states held.

Cost:

- A `constexpr` design's `Law` pays only for the delay states' nonzero terms.
- A runtime holding its matrices pays a dense square of the state per tick for a filter.
- Every channel gets the longest delay's delay states.

Other gaps:

- On a discrete model with the delay built in, a fraction of a sample on the measurement is exact for the noise held over each period (discretize's convention for G), not for white noise of a density. The design option's filter takes the density exactly.
- Many samples of dead time: sample slower, or use a `SmithPredictor`.
- A delay that changes from tick to tick is not modelled.
- An LQ design, and an MPC its Ru and RΔu, books the input cost on the command. That is exact for each input's own weight, not for an R that couples inputs of different delays.
- A cross term N on a delayed input is refused (`bad_weights`).

## Limits and anti-windup

One contract ([guide](guide.md#limits-and-anti-windup)), with these gaps:

- `SwitchedController` starts a law without `track(u, r, y)` (a `SisoController` that is not a `SisoLaw`) from its reset state.
- Of the disturbance estimates, an LQG's or an MPC's with a disturbance model and the DOBs' have a limit (`disturbance`, through `set_limits()`; a DOB's also a `DisturbanceLimits` among its design's options). `ESO`'s and `ADRCController`'s do not.
- `STSMCController`'s integral state holds against its `ActuatorLimits` and `ActuatorRateLimits`, but has no limit of its own.
- A `DemandLimit` is a heuristic on the gain, with no stability certificate while it binds.

Units:

- An integrator limit is the I term in output units on a PID (`PIDLimits::integral`), and ξ ≈ ∫e·dt on the LQ laws (`IntegralAction::limits`).
- An `ActuatorRateLimits` is a rate per second, as `SlewLimiter`'s rates are, on an MPC, an LQ law and every SISO law but the ESC (a move limit would clip its dither).
- It is applied times T_s a tick, or times the measured dt on `PIDController::step(r, y, dt)`.

## NaN and ±Inf

- A parameter (a gain, cutoff, time constant, sample time, limit or config field) that is NaN or ±Inf is refused, as each documents, under `-ffast-math` too.
- +Inf is refused wherever the value must be finite, and unbounded is `numeric_limits::max()`.
- A `StateSpace` whose `Ts` is NaN, ±Inf or negative is neither discrete nor continuous, and the designs refuse it (`invalid_sample_time`).
- A filter refuses a reading that is not finite and holds its estimate (#187), so a law through a filter keeps a finite command. Nothing else on a tick is checked: a NaN reference, measured state or input to a law without a filter gives a NaN command.
- So the firmware should check its readings (`damp::isfinite`, which holds under `-ffast-math`) before it ticks a law.

## A large operating point in float

A law or a filter designed about an operating point costs no precision beyond the reading's own: [`OperatingPoint`](../inc/damp/systems/operating_point.hpp) says how.

The limit is the reading itself. A `float` near y_op resolves about half an ulp of y_op before Damp sees it: at y_op = 300 that is 1.5e-5, harmless; for a raw encoder count near 1e7 it is 0.5 count, and for a timestamp in seconds since boot it grows by the hour. No subtraction recovers that. Take the reading relative to a nearby reference before it becomes a `float` (an integer count difference, the encoder tracker's wrap), or deploy that law in `double`.

## A rest point's drift

- A design on a linearization refuses a point whose drift ẋ passes the rounding of the terms that form it, 128·(NX + NU)·ε of their size (`LinearizationResult::at_rest`), and `design::trim` certifies its point to half that.
- Terms of f that cancel at the point and depend on neither x nor u are not in that bound. No design measures how much the model's evaluation rounds: the caller states it, a `design::RestTolerance` of `linearize` and `trim` (#399).
- In float the bound is about 1e-4 of the terms' size with a few states, the scalar's own resolution of them: a point a few ulps of large terms off its equilibrium passes. That is by design: the test guards against a wrong point, and a tighter one would refuse true equilibria for their rounding. Linearize in double and deploy in float for a check at double's resolution, or hold `LinearizationResult::drift` to a limit of your own (#429).

## Implementation notes

- Compile-time budget: a `constexpr` design counts against the compiler's constant-evaluation budget.
  - g++ 14's `-fconstexpr-ops-limit` defaults to 2^25 (33,554,432) operations, and clang's `-fconstexpr-steps` to 2^20 (1,048,576) steps.
  - Clang counts about 8 times fewer steps than g++ counts operations for the same design.
  - Every example sketch fits both defaults. The largest, cart_pole's LQG, needs 3.3 M operations on g++, and `make` checks each sketch against clang's default, and `tests/test_linearize_design.cpp` too, an LQG of that shape on a compile-time `design::linearize`.
  - A design past a default needs the flag raised to the next power of two above its count.
  - Damp's own build sets `-fconstexpr-ops-limit=67108864` (2^26) on g++, and `-fconstexpr-steps=100000000` for its tests on clang.
  - Measured with g++ 14.2 and clang 23 with `-ffast-math`, the smallest budget that compiles each design (#107, #342, #419, #452):

  | Design | g++ operations | clang steps |
  | --- | --- | --- |
  | PID by SIMC on an FOPDT | < 0.26 M | < 0.26 M |
  | LQR, 2 states | 0.41 M | < 0.26 M |
  | LQI, 4 states, with `InputDelay<3>` and a `DemandLimit`: 8 states with the integrator | 7.5 M | 0.82 M |
  | MHE, 4 states, a window of 10 | 3.2 M | 0.39 M |
  | LQG, 4 states, 2 readings | 3.5 M | 0.44 M |
  | LQG with an `InputDisturbance` and `InputDelay<3>`: 8 filter states | 15 M | 1.7 M |
  | `mpc<10, 5>` with a disturbance model, 4 states, 2 readings, 2 disturbance states, `InputDelay<3>`, `DareCost`: 9 filter states | 21 M | 2.4 M |
  | The same `mpc<10, 5>` with 4 readings, limits on 2 outputs and 40 QP iterations | 24 M | 2.8 M |
  | `mpc<8, 8>` with `InvariantSet<128>`, 2 states | 130 M | 19 M |

  - On g++ every design above fits the default but the last: the MPC with a disturbance model fits it with 4 readings too, with about 29% to spare.
  - The cost grows with the size of the model a design works on, the plant with its delay and disturbance states.
  - The integral that discretizes a continuous cost or noise is a series of products on the model with its held inputs, most of whose entries are zero, which constant evaluation skips. The DARE iterates on full matrices of the model's size, one LU factorization a step.
  - In the MPC with a disturbance model and 2 readings, the filter's design is done by about 10 M operations, on the model the MPC samples once for it and the QP; the MPC's period cost and terminal DARE take most of the rest.
  - An `InvariantSet` dominates its design: it solves a QP per candidate row.
- GCC older than 13.3, below the floor:
  - GCC 11 and 12 do not deduce a law through `LQR`, `LQI`, `LQG` or `LQGI` (`LQG law{res}`). `Law<kRes, T>` and `StateFeedback law{res}` deduce.
  - GCC 11 and 13.2 cannot constant-evaluate `std::bit_cast` of some float constants, which a float design does to test them (`damp::isfinite`): "cannot be encoded". GCC 13.3 can.
- Clang 18 to 23, inside a template: a function template, a member of a class template, or a generic lambda.
  - There, a type deduced from its fields without a deduction guide deduces nothing from a designated field set to a literal, or to a constant declared outside the template ([llvm/llvm-project#114870](https://github.com/llvm/llvm-project/issues/114870)).
  - `design::IntegralAction{.Q = 80.0}` there is `IntegralAction<>`, and the design does not compile.
  - `MPCCost` and `Bounds` fail alike: name the weights' types there, `MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.1}`. An `MPCCost` that does not deduce there is refused with a message that says so. It has no deduction guide: a guide reads the fields in order, not by name, and it could not tell `.Rdu = 0.1` from `.Qy = 0.1`.
  - So do `OutputLimits` and `StateLimits` with an end set to such a constant (a `ColVec` declared outside).
  - A `DemandLimit` whose ends are `float` literals stays `DemandLimit<M, double>`.
  - A field computed in the template (`diag(1.0, 2.0)`, `Matrix{{…}}`, `2.0 * q`, a `ColVec` local) or an index list in braces deduces. On clang, a field set to a `ColVec{…}` literal itself does not.
  - The types with deduction guides deduce: `KalmanNoise`, `LQRCost`, `Poles`, `ObserverPoles`, `ObserverGain`, `Gain`, `TerminalCost`, `ClassicalDOBSpec`, `PLLSpec`, `StateVariableFilterSpec`, `MeasuredDisturbance`, `StateSpace`, `InputDelay`, `OutputDelay`, the disturbance models with their `.walk` (`CustomDisturbance` too), and the lists `TrackedOutputs{0, 2}`, the disturbance models', `Harmonics` and `InitialEstimate`, in one pair of braces or two.
  - A `CustomDisturbance`'s guides read its fields in order, B_d, C_d, the outputs, the walk, not by name. With two or more disturbances, a square ND × ND matrix right after B_d is the walk and any other shape is C_d, so `{.Bd = Bd, .walk = q}` deduces. With one, a 1 × 1 matrix there is C_d (a SISO plant's D), and the walk is a scalar. A square C_d of two or more rows with neither a walk nor outputs (only a design without a Kalman filter takes one) names the type. A scalar walk deduces in every form.
  - An `LQRCost`'s guides read Q, R and N in order too, and tell them apart by their shapes. A lone `.Q` or `.R` is square either way, so it sizes both, NX = NU: on a plant with as many states as inputs, `LQRCost{.R = R}` is that cost, Q zero; on any other, give both or name the type, `LQRCost<3, 2>{.R = R}`.
  - `ActuatorLimits` and `ActuatorRateLimits` deduce everywhere, on both compilers: their ends are C arrays, so the braces give the count and the scalar, `ActuatorLimits{.upper = {kUpper, kUpper}}` included.
  - In a template, name the type of the others: `IntegralAction<double>{.Q = 80.0}`, with a list its length too, `IntegralAction<double, double, 1>{.Q = 80.0, .outputs = {1}}`, and `DemandLimit<2, float>{…}`.
  - GCC deduces all of them.
- Clang 23 with `-ffast-math` on x86: float `asin` and `acos` reach 1.4e-6 near |x| = 1. Clang 19 and non-fast-math builds hold the documented 3.1e-7 and 4.8e-7.
- Recursive filters, covariance in float:
  - `KalmanFilter`, `ExtendedKalmanFilter` and `UnscentedKalmanFilter` carry the triangular factor S of their covariance (P = S Sᵀ, `estimation/sqrt_covariance.hpp`), which holds a prior 10¹² times a reading's variance in float.
  - The others still store P itself, the form that lost it in `KalmanFilter` once cond(P) passed about 1/eps. In float, that was a prior about 10⁵ times a reading's variance on a state plus a sensor bias: P indefinite within a few ticks, and nearly every later update refused.
  - Those are `ErrorStateKalmanFilter` (Joseph form) and the INS filters built on it (`sensor_fusion.hpp`, `ins_eskf.hpp`).
  - The ESKF stays in that form by choice. What fails is a reading of a state plus its own sensor's bias (C = [1 1]), and the ESKF's IMU biases enter through the propagation while its aiding readings carry none.
  - The shipped INS and MARG filters tracked the double filter in float from priors up to 100 km.
  - A square-root draft cost 1.8 to 5.7 times the cycles on a Cortex-M4F. F mixes the bias rows into the dynamic ones, and the triangularization of [F S, Q½] is dense where F P Fᵀ runs on F's pattern.
  - MHE's arrival weight is the inverse of P∞, formed from P. With a `RecursiveArrival` it carries the factor S of the arrival covariance, propagated as `KalmanFilter`'s is, and forms the weight from S.
- Recursive filters, readings:
  - On the factor, a perfect measurement (R = 0, or a zero-variance row of R) leaves eps times its prior variance in what it reads, not zero.
  - One repeated with no process noise in between is refused once that is down to the rounding of the factor.
  - `KalmanFilter::step` returns the state, and a refusal of its update is in `last_status()`.
  - A filter that is not `valid()` (a failed design, a model with no sample time, a noise or P₀ that does not factor) returns the state unchanged.
  - A reading that is not finite is refused, the estimate and the covariance unchanged, as the fixed-gain filters refuse one (#187). A NaN in C or R is refused too.
  - `KalmanFilter` and a fixed-gain filter keep their last innovation for `innovation()`, the fixed-gain one on every store. The EKF, the UKF and the MHE have none.
  - No filter computes its NIS.
- Arduino: Damp's headers go before or after `Arduino.h`. After it, code outside Damp still reads `PIDMode::PI` as Arduino's `PI` macro (name the controller `PIController`), and a sketch's `abs()` is the standard library's, since Damp undefines Arduino's macro.
- ESKF: thin-H Joseph path. Kalman/ESKF: some large-Δt Φ assumptions (documented in headers).
- Host analysis: some FRF helpers continuous-only unless routed via discrete `StateSpace`.
- Model inverse (`design::output_inverse`): square only, with a vector relative degree. A zero within √ε of the unit circle is refused (the −1 sampling zero of a ZOH-sampled double integrator). A preview too short for a zero outside the circle is not: check the result's `output_miss`, what a step past the preview is missed by.
- MPC, state and output limits:
  - A `StateLimits` with an `InvariantSet` does not compile, since the set's rows do not cover the states.
  - On an estimated state (an MPC through a filter), the bound holds on the estimate's prediction: a load the filter has not caught yet carries the plant past it.
  - `set_limits` moves only the outputs and states the design's `OutputLimits` and `StateLimits` list. To move one at run time, list it; its `lim` may start unbounded.
  - A runtime spelled out by hand with either names their counts and needs its solver sized for the extra rows; `MPC law{res}` and `Law<kRes, T>` size it.
- MPC, outputs with feedthrough:
  - The QP weighs and predicts every output of the plant as y = C·x, so an output it weighs or bounds must have D = 0 (`bad_weights`).
  - A reading with feedthrough is measured but left out of the cost: a zero row and column of Qy (and of a `TerminalCost`'s), and no `OutputLimits` row.
  - `unconstrained_law()` is the law while no limit is active, y_ref held. A preview, an input target set at run time and the filter (its x and d are x̂ and d̂) are outside it; `to_state_space()` has the filter in it.
- Measured disturbance (`MeasuredDisturbance`):
  - d is held over each period, as the input is, and on an MPC over its horizon too.
  - A d known ahead has no preview, and the law is the steady state under the d it reads now.
  - A law whose y_ref is not its target's holds every output at 0 under d (a regulator) or its integrated outputs (an LQI).
  - So a regulator whose outputs no steady state can hold under d is refused (`singular`), and one with more outputs than inputs does not compile: list the ones to hold with `TrackedOutputs`, y_ref = 0.
- Steady-state target (every law that holds y_ref through one): at most one held output per input.
  - A design whose target would hold more does not compile: a `TrackedOutputs` or a disturbance model's `.outputs` longer than the inputs, or one that lists none on a plant with more outputs than inputs.
  - MATLAB® takes the weighted least-squares compromise, which holds none of them.
  - A regulator (no `TrackedOutputs`, no spec: an LQR, an MPC) holds nothing at y_ref and needs no list, until a `MeasuredDisturbance` has it hold every output at 0.
  - An MPC holding every output takes y_ref in the plant's order: a full list in another order is refused (`bad_output_lists`).
  - An MPC or an LQG with a disturbance model always takes y_ref (the model's outputs) and has no regulator form.
- MPC, the feedforward `x_ref`, `u_ref`:
  - It is one point, not a preview: the plan carries it on the model over the horizon.
  - So a planned trajectory that leaves the model's path (a stop the plan has not reached yet) is seen as it comes, tick by tick.
  - The output and state limits stay absolute. One that should ride the reference is moved with `set_limits()` each tick, which recomputes the QP's bound vector.
- MPC, stability:
  - The design certifies the loop with no limit active (`not_stabilizable` otherwise).
  - A limit that becomes active leaves that region, and on an unstable plant only an `InvariantSet` keeps the constrained loop stable and its QP feasible.
  - The DARE terminal cost, the default, needs RΔu + Ru positive definite and every mode on the unit circle weighed.
  - An input combination that moves no weighed output at steady state while Ru = 0 (a plant with more inputs than weighed outputs) is refused (`bad_weights`), where the plain cost left it to drift.
  - A `TerminalCost` design is refused the same way.
- MPC, an iterate that does not finish:
  - With a hard output row or a terminal set, a MaxIterations, Degenerate or Infeasible iterate that fails the primal row check is held (last applied input).
  - That hold does not restore output or terminal-set feasibility.
  - Soft-output ticks still apply the exhausted iterate, then the u box: `last_qp_status()` is the only sign of it.
- MPC in float:
  - The active set has a margin of about 100 in the slack weight `slack_weight` over its default of 1e5; past it, some ticks end Degenerate.
  - Soft limits in very different units share one slack: where a softness is below a thousandth of its signal's range, some ticks end Infeasible or Degenerate in float. Give each a softness about its range (`design::Softness`).
  - A hard output limit the plan rides at full input can read Infeasible on a tick in a hundred, the rounded state lying past what the input can still reach.
  - `as<float>()` refuses a design whose Hessian does not factor in float: a condition number of about 1e6 or more, from a long horizon on an integrating or unstable plant, or a small move weight.

## Stack

- Matrices are passed and returned by value, so a routine's peak stack is a multiple of the matrices it works on.
- A `constexpr` design costs the target nothing.
- A design run at start-up on the target needs the stack below, and so does a recursive filter's tick.
- The table gives the worst-case call chain in float on Cortex-M4F (arm-none-eabi-g++ 14.2, `-O2`), one input and one output, C library frames not counted:

| Call | 2 states | 4 states | 8 states | 12 states |
| ---- | -------- | -------- | -------- | --------- |
| `discretize(sys, Ts)` | 1.4 KB | 3.9 KB | 11.5 KB | 23.6 KB |
| `design::state_feedback(sys, Ts, config)` | 2.1 KB | 5.8 KB | 18.6 KB | 38.6 KB |
| `design::kalman(sys, Ts, noise)` | 2.0 KB | 6.6 KB | 22.6 KB | 48.6 KB |
| `mat::expm(A)` | 0.5 KB | 2.0 KB | 7.6 KB | 16.7 KB |
| `mat::solve(A, b)` | 0.3 KB | 0.8 KB | 2.1 KB | 4.5 KB |
| `KalmanFilter::update(y)` | 0.2 KB | 0.8 KB | 1.8 KB | 3.7 KB |
| `KalmanFilter::predict(u)` | under 0.1 KB | 0.3 KB | 0.8 KB | 1.8 KB |

- The sampled designs take most of theirs in the Riccati solution's certificate, the rank test of a pole near the stability boundary: a complex NX × 2·NX singular value decomposition.
- `KalmanFilter::update` holds about six NX×NX temporaries.
- A fixed-gain law or observer (`LQR`, `LQG`, `FixedGainObserver`) holds vectors only.

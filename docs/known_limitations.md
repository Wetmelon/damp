# Known limitations

During 0.x, a release may rename or change the API with no deprecation cycle. [API stability](stability.md) says what 1.0 will promise. Compiler bugs that change results are in [known_issues.md](known_issues.md).

| Topic | Status |
| ----- | ------ |
| API stability | 0.x: breaking renames allowed. From 1.0 [the policy](stability.md) covers everything but power electronics and motor control (FOC) |
| Example coverage | The demos teach the main paths. There is not one example per `REFERENCE.md` entry |
| H∞ synthesis / `mixsyn`, μ | Not implemented; `norm_hinf` and SISO / loop-at-a-time disk margins are included |
| Motor pack | Models, estimators, current references, and the current loop, without iron losses or saturation. `design::flux_observer` needs the motor to turn, and refuses a synchronous reluctance motor (#920). A whole drive is an example, `examples/motor/servo_drive/`, and not a class |
| No C++ standard headers | The core compiles without them; `damp/workbench.hpp` does not: [below](#no-c-standard-headers) |
| Delay in a design | An option of the sampled designs, with the gaps [below](#delay-in-a-design) |
| Limits and anti-windup | One contract for every law, with the gaps [below](#limits-and-anti-windup) |
| A large operating point in float | A `float` reading that is far from 0, compared with the resolution the loop needs, has lost that resolution before the law sees it: [below](#a-large-operating-point-in-float) |
| NaN and ±Inf | A parameter that is not finite is refused. On a tick, a filter refuses a reading that is not finite, and a law checks nothing else: [below](#nan-and-inf) |
| Loop margins | Read on a fixed grid, loop-at-a-time at the plant's inputs, with the device cost [below](#loop-margins) |
| A rest point's drift | Checked against the rounding of the terms of `ẋ`, or against a `RestTolerance` you state. Terms that cancel at the point are not measured: [below](#a-rest-points-drift) |

## No C++ standard headers

- The core compiles on ETL with `ETL_NO_STL`, and with `DAMP_MATH_BACKEND_FREESTANDING` or your own `DAMP_MATH_BACKEND_HEADER` for the math ([build setup](getting_started.md#etl-instead-of-the-standard-library)).
- `make nostd-check` emulates this with `-nostdinc++` on GCC.
- It has also been checked by hand on Clang 19, Clang 23, and `arm-none-eabi-g++`.
- It has not been tried on a toolchain that ships no C++ headers at all, such as `avr-gcc`.
- `damp/workbench.hpp` always needs the standard library.

## Delay in a design

**Input delay:**

- The sampled designs (`state_feedback`, `kalman`, `observer`, `mhe`, `mpc`) take the continuous plant and a `design::InputDelay<N>{θ}`, for example `design::state_feedback(sys, Ts, cost, noise, design::InputDelay<N>{θ})`.
- The model then has `N·NU` delay states after the plant's. Give one delay per input channel, or one for all of them.

**Measurement delay:**

- `kalman`, `observer`, and `mhe` take a `design::OutputDelay<M>{θ}`. So do `state_feedback` and `mpc` with a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`).
- Its `M·NY` delay states belong to the filter alone.
- `discretize(sys, Ts, design::InputDelay<N>{θ}, design::OutputDelay<M>{θ})` returns the model with both, which has `NX + N·NU + M·NY` states.
- The integrators of an LQGI integrate the late reading. They agree with the gain's model at steady state, but not in a transient.

**Disturbances with delays:**

- Every disturbance reaches a late reading exactly, with the value it had when the reading was taken.
- An estimated `d` reaches a late reading as a state of the plant held over each period, through its `B_d` and `C_d` (through `u` for an `InputDisturbance`).
- A `MeasuredDisturbance` reaches a late reading through the motion of the plant under `d`.
- On a plant with an input delay, an `InputDisturbance` enters through the delay states, so its random walk moves `x` only through them, and not within a period. This is an approximation, for a whole sample as for a fraction. On a servo axis read to 10⁻⁴ rad, the estimate's error is within 0.001 % of the best filter's. It matters where the sensor is far more precise than the load moves the plant in a period (24 % more error in the speed, read to 10⁻⁶ rad), or where the reading sees `u` directly (`D ≠ 0`).

**MHE with delays:**

- The window of an `MHE` reads the input delay states as known inputs, and each late reading at the window state it was taken at. A design with an `OutputDelay` of any length therefore deploys in `float`.
- Readings with correlated noise that are taken at different samples and arrive together are weighted as independent.
- After a restart, the readings taken before the first sample are not used. The estimate then differs from that of a Kalman filter started at the same state, and the difference decays with the filter's poles.
- An `InnovationGate` weighs a reading with the covariance of the estimate with no limit active. A limit that holds the estimate narrows it, so the gate is then wider than the true one.
- With an `InputDisturbance`, the input delay states hold `u + d`, so the window must estimate them, which makes the QP larger. `CustomDisturbance{.Bd = B}`, a load on the plant itself, keeps the delay states out of the QP.

**Runtime cost:**

- The `Law` of a `constexpr` design pays only for the nonzero terms of the delay states.
- A filter that holds its matrices at run time pays for a dense square of the state on every tick.
- Every channel gets as many delay states as the longest delay needs.

**Other gaps:**

- On a discrete model with the delay built in (`discretize(..., OutputDelay)`), a measurement delay with a fraction of a sample is exact for noise held over each period, which is `discretize`'s convention for `G`. It is not exact for white noise of a density. A filter designed on the continuous plant with the `OutputDelay` option treats the density exactly.
- For a dead time of many samples, sample more slowly or use a `SmithPredictor`.
- A delay that changes from tick to tick is not modeled in a design. On an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter`, `LateReadings` takes each reading at its own age in seconds, to the nearest predict. `DelayedINSNavigator` does the same for `INSNavigator`, at any age between two IMU samples. The `KalmanFilter`, the `MHE`, and the other error-state filters have no such form. For a linear model, wrap an `ExtendedKalmanFilter` on it.
- A `DelayedINSNavigator` applies every reading its whole lookback after the reading's epoch, one that arrived on time too, and gives the covariance at that time, not at the present.
- An LQ design applies its input cost to the command as it is sent, and an MPC does the same with `Ru` and `RΔu`. This is exact for each input's own weight, but not for an `R` that couples inputs with different delays.
- A cross term `N` on a delayed input is refused (`bad_weights`).

## Limits and anti-windup

All laws share one contract ([guide](guide.md#limits-and-anti-windup)), with these gaps:

- On a mode switch, `SwitchedController` starts a law that has no `track(u, r, y)` (a `SISOController` that is not a `SISOLaw`) from its reset state.
- The disturbance estimate has a limit on an LQG, an MPC, or a filter (`design::kalman`, `design::observer`) with a disturbance model, on an `MHE`, and on both DOBs: a `DisturbanceLimits` among the design's options, or `set_limits()` of one at run time. An `ESO`'s estimate has none.
- The integral state of `STSMCController` holds against its `ActuatorLimits` and `ActuatorRateLimits`, but has no limit of its own.
- A `StateLimits` on an LQ law clamps the state's reference, not the state, which can overshoot it. It has no stability certificate while it binds.
- Behind a filter that rings, such as a low-pass with a Q above 1, the input of a `design::series` swings off its limit for as long as the clamp lasts if the law's tracking time is short. Give the law a tracking time of `Q/(π·f_c)` or more, or none ([#720](https://github.com/Wetmelon/damp/issues/720)).

**Units:**

- An `IntegralLimits` is in the command's units on every law, one range per input. On an LQ law with fewer integrators than inputs, one integrator moves several inputs' shares together, so a share can stay past its range.
- An `ActuatorRateLimits` is a rate per second, like the rates of a `SlewLimiter`. An MPC, the LQ laws, and every SISO law but the ESC take one. On an ESC, a move limit would clip its dither.
- The law multiplies the rate by `Ts` for each tick, or by the measured `dt` on `PIDController::step(r, y, dt)`.

## NaN and ±Inf

- A parameter (a gain, cutoff, time constant, sample time, limit, or config field) that is NaN or ±Inf is refused, as each one documents. This holds under `-ffast-math` too.
- `+Inf` is refused wherever the value must be finite. An unbounded limit is `numeric_limits::max()`.
- A `StateSpace` whose `Ts` is NaN, ±Inf, or negative is neither discrete nor continuous, and the designs refuse it (`invalid_sample_time`).
- A filter refuses a reading that is not finite and holds its prediction ([#187](https://github.com/Wetmelon/damp/issues/187)), so a law that runs on a filter keeps a finite command, and `last_status()` says so on both. Nothing else on a tick is checked: a NaN reference, measured state, or input to a law without a filter gives a NaN command, or holds an integrator at a limit.
- Check your readings in firmware with `damp::isfinite`, which holds under `-ffast-math`, before you tick a law.

## A large operating point in float

A law or a filter designed about an operating point loses no precision beyond that of the reading itself. [`OperatingPoint`](../inc/damp/systems/operating_point.hpp) explains how.

The limit is the reading. A `float` near `y_op` has already lost about half an ulp of `y_op` before Damp sees it. At `y_op = 300` that is `1.5e-5`, which is harmless. For a raw encoder count near `1e7` it is `0.5` count, and for a timestamp in seconds since boot it grows with the uptime. No subtraction recovers it. Take the reading relative to a nearby reference before it becomes a `float` (an integer count difference, or the wrap of `EncoderTracker`), or deploy that law in `double`.

## Loop margins

`design::loop_margins` and `design::Require` read the margins on 256 frequencies over eight decades below the Nyquist frequency, each crossing and peak refined in at most 48 steps. A resonance narrower than the grid's spacing (32 points a decade, a mode damped below about 0.03) can hide between two points, so Ms can read low and the disk margin high there; on the host, `analysis::norm_hinf` and `analysis::disk_margin` find the peak to a tolerance. A MIMO law's margins are loop-at-a-time, each input with the others closed: the simultaneous margin, a μ problem, is not computed. A `Require` needs the plant: gains you give, a lead-lag design from its spec alone, a `design::pr` law, a `design::adrc` without a plant, and `LoopShape` at an `Ultimate` refuse it at compile time (`design::loop_margins` measures their loops on a plant). `AMIGO` at an `Ultimate` checks it on the FOPDT through the point that the rule assumes, a model and not the plant. On an `FOPDT`, the dead time's whole periods are no states, so stability is counted by the encirclements of −1, in at most 32768 evaluations of the loop, and a dead time of more than 2²⁰ periods is refused.

On the device, at -O2 for a Cortex-M4F (arm-none-eabi-g++ 14.2), a `loop_margins` of a PI on a two-state plant in `float` links about 13 KB of flash for the grid, the refinement, and the complex solves, and about 6 KB for the closed loop's stability check, which a design's certificate already links. In `double` that check solves for the loop's eigenvalues, which is about 35 KB. It evaluates the loop about 310 times, two small complex solves each: 53 µs on a desktop x86 core, an estimated few milliseconds on a 168 MHz Cortex-M4F (not measured on hardware). At compile time, a `Require` on a `constexpr` PID or LQR of three states adds under 0.1 s to g++ 14's time, and about 0.4 s on an LQG.

## A rest point's drift

- A design on a linearization refuses a point whose drift `ẋ` is larger than the rounding of the terms that form it: `128·(NX + NU)·ε` times their size (`LinearizationResult::at_rest`). `design::trim` certifies its point to half that bound.
- Terms of `f` that cancel at the point and depend on neither `x` nor `u` are not in that bound. No design can measure how much the evaluation of your model rounds, so you state it: give a `design::RestTolerance` to `linearize` and `trim` ([#399](https://github.com/Wetmelon/damp/issues/399)). The larger of the two bounds applies.
- In `float` with a few states, the bound is about `1e-4` of the size of the terms, which is about what `float` resolves of them. A point a few ulps of large terms away from its equilibrium therefore passes. This is intended: the test guards against a wrong point, and a tighter one would refuse true equilibria for their rounding.
- To check a point more finely, linearize in `double` and deploy in `float`, or hold `LinearizationResult::drift` to a limit of your own ([#429](https://github.com/Wetmelon/damp/issues/429)).

## Implementation notes

- **An ill-conditioned `mat::solve`:** `mat::solve`, `mat::lu`, and `mat::lu_solve` refuse a matrix whose pivot is lost in the rounding of the terms that formed it, 64·N·ε of them, and return an empty optional. Random matrices start to be refused at a condition number of about 1e5 in `float` (1 % at 1e5, and about 60 % at 1e6) and 1e14 in `double` (5 to 10 %). Scale the units of the unknowns first, or use `mat::pseudo_inverse`.
- **Compile-time budget:** a `constexpr` design counts against the compiler's limit on constant evaluation.
  - `-fconstexpr-ops-limit` defaults to 2²⁵ (33,554,432) operations on g++ 14, and `-fconstexpr-steps` to 2²⁰ (1,048,576) steps on clang.
  - For the same design, clang counts about 8 times fewer steps than g++ counts operations.
  - Every example sketch fits both defaults. The `Separation` of `servo_cascade` is past clang's, so its SIL checks it, and not its sketch. The largest, the LQG of `cart_pole`, needs 3.3 M operations on g++. `make` checks each sketch against clang's default, and also `tests/test_linearize_design.cpp`, an LQG of that size on a compile-time `design::linearize`.
  - A design past a default needs the flag raised to the next power of two above its count.
  - Damp's own build sets `-fconstexpr-ops-limit=67108864` (2²⁶) on g++, and its tests set `-fconstexpr-steps=100000000` on clang.
  - The table gives the smallest budget that compiles each design, measured with g++ 14.2 and clang 23 with `-ffast-math` ([#107](https://github.com/Wetmelon/damp/issues/107), [#342](https://github.com/Wetmelon/damp/issues/342), [#419](https://github.com/Wetmelon/damp/issues/419), [#452](https://github.com/Wetmelon/damp/issues/452), [#577](https://github.com/Wetmelon/damp/issues/577)):

  | Design | g++ operations | clang steps |
  | --- | --- | --- |
  | PID by SIMC on an FOPDT | < 0.26 M | < 0.26 M |
  | The same PID with a `Require` | 12 M | 1.9 M |
  | The same PID with a `Require` and a first-order `MeasurementFilter` | 17 M | 2.4 M |
  | `design::cascade` of a PID in a PID with a `Separation` | 10 M | 1.6 M |
  | The same with an LQGI (7 states) around the PID | 24 M | 3.2 M |
  | LQR, 2 states | 0.41 M | < 0.26 M |
  | LQI, 4 states, with `InputDelay<3>` and a `StateLimits` (8 states with the integrator) | 7.5 M | 0.82 M |
  | MHE, 4 states, a window of 10 | 3.2 M | 0.39 M |
  | LQG, 4 states, 2 readings | 3.5 M | 0.44 M |
  | LQG with an `InputDisturbance` and `InputDelay<3>` (8 filter states) | 15 M | 1.7 M |
  | `mpc<10, 5>` with a disturbance model, 4 states, 2 readings, 2 disturbance states, `InputDelay<3>`, `DARECost` (9 filter states) | 21 M | 2.4 M |
  | The same `mpc<10, 5>` with 4 readings, limits on 2 outputs, and 40 QP iterations | 24 M | 2.8 M |
  | `mpc<8, 8>` with `InvariantSet<128>`, 2 states | 130 M | 19 M |
  | `explicit_mpc` on 4 parameters, a control horizon of 2, 7 regions (`examples/control/current_loop`) | 2.5 M | 0.31 M |
  | The same with a control horizon of 3, 13 regions | 6.3 M | 0.75 M |
  | `explicit_mpc` of a double integrator's tracking law on 4 parameters, a control horizon of 3, 17 regions | 8.3 M | 1.01 M |
  | The same with a move limit and a control horizon of 2, 21 regions | 14 M | 1.7 M |
  | The same with a move limit and a control horizon of 3, 61 regions | 62 M | 7.1 M |
  | `explicit_mpc` with soft `OutputLimits`, a control horizon of 1, 39 regions | 44 M | 4.9 M |

  - On g++, every design above fits the default but the one with an `InvariantSet`, the explicit MPC of 61 regions, and the one with soft limits. The MPC with a disturbance model and 4 readings fits it with about 29% to spare.
  - The cost grows with the size of the model a design works on: the plant with its delay and disturbance states.
  - Constant evaluation skips the zero entries of the model with its held inputs when it discretizes a continuous cost or noise. The DARE iterates on full matrices of the model's size, with one LU factorization per step.
  - In the MPC with a disturbance model and 2 readings, the filter's design takes about 10 M operations. The MPC samples one model for the filter and the QP. The cost over a period and the terminal DARE take most of the rest.
  - An `InvariantSet` takes most of its design's budget, because it solves a QP for each candidate row.
- **GCC older than 13.3 (not supported):**
  - GCC 11 and 12 do not deduce a law through `LQR`, `LQI`, `LQG`, or `LQGI` (`LQG law{res}`). `Law<kRes, T>` and `StateFeedback law{res}` do deduce.
  - GCC 11 and 13.2 cannot constant-evaluate `std::bit_cast` of some `float` constants ("cannot be encoded"). A `float` design does this to test them with `damp::isfinite`. GCC 13.3 can.
- **Clang 18 to 23 inside a template** (a function template, a member of a class template, or a generic lambda):
  - There, a type without a deduction guide deduces nothing from a designated field set to a literal, or to a constant declared outside the template ([llvm/llvm-project#114870](https://github.com/llvm/llvm-project/issues/114870)).
  - A lambda with an `auto` parameter is a template too, such as the design function of `design::adaptive`, `[](const auto& plant) { … }`. Declare such an option as a constant beside it: `constexpr design::IntegralAction kIntegral{.Q = 80.0};`.
  - For example, `design::IntegralAction{.Q = 80.0}` there is `IntegralAction<>`, and the design does not compile.
  - `Bounds` fails in the same way. Name its type there.
  - `OutputLimits` and `StateLimits` fail in the same way when an end is set to a `ColVec` declared outside the template, and `CoupledLimits` when a matrix is set to one, or to a number. It is refused with a message that says so.
  - A field computed in the template (`diag(1.0, 2.0)`, `Matrix{{…}}`, `2.0 * q`, or a local `ColVec`) deduces, and so does an index list in braces. A field set directly to a `ColVec{…}` literal does not on clang.
  - The types with deduction guides deduce: `MPCCost`, `KalmanNoise`, `LQRCost`, `Poles`, `ObserverPoles`, `ObserverGain`, `Gain`, `TerminalCost`, `DOBSpec`, `PLLSpec`, `StateVariableFilterSpec`, `MeasuredDisturbance`, `StateSpace`, `InputDelay`, `OutputDelay`, and the disturbance models with their `.walk` (`CustomDisturbance` too). So do the lists `TrackedOutputs{0, 2}`, the `.outputs` of a disturbance model, `Harmonics`, and `InitialEstimate`, in one pair of braces or two, `ParameterWalk`, and `SigmaPoints`.
  - The guides of `CustomDisturbance` read its fields in order (`Bd`, `Cd`, `outputs`, `walk`), not by name. With two or more disturbances, a square `ND × ND` matrix right after `Bd` is the walk and any other shape is `Cd`, so `{.Bd = Bd, .walk = q}` deduces. With one disturbance, a `1 × 1` matrix there is `Cd` (the `D` of a SISO plant), and the walk is a scalar. A scalar walk deduces in every form. Name the type for a square `Cd` of two or more rows with neither a walk nor outputs, which only a design without a Kalman filter takes.
  - The guides of `MPCCost` read `Qy`, `Rdu`, and `Ru` in order. Write `{}` for one left out ahead of another, `MPCCost{.Qy = {}, .Rdu = 0.1}`. It does not compile without.
  - The guides of `LQRCost` also read `Q`, `R`, and `N` in order, and tell them apart by their shapes. A lone `.Q` or `.R` is square, so it sets both sizes, `NX = NU`. On a plant with as many states as inputs, `LQRCost{.R = R}` is therefore the cost with `Q` zero. On any other plant, give both or name the type: `LQRCost<3, 2>{.R = R}`.
  - `ActuatorLimits` and `ActuatorRateLimits` deduce everywhere on both compilers. Their ends are C arrays, so the braces give the count and the scalar, even in `ActuatorLimits{.upper = {kUpper, kUpper}}`.
  - In a template on clang, declare the others outside it and pass them in, which works with every field: `constexpr design::IntegralAction kIntegral{.Q = 80.0, .paired_inputs = {1}};`. Or name their types there: `IntegralAction<double>{.Q = 80.0}`, with a list of outputs its length too (`IntegralAction<double, 1>{.Q = 80.0, .outputs = {1}}`), or `IntegralAction<design::Unset, 0, double>{.integral_max = 0.004}`.
  - GCC deduces all of them.
- **Recursive filters, covariance in float:**
  - `KalmanFilter`, `ExtendedKalmanFilter`, and `UnscentedKalmanFilter` carry the triangular factor `S` of their covariance (`P = S Sᵀ`, `estimation/detail/sqrt_covariance.hpp`). In `float`, it holds a prior 10¹² times the variance of a reading.
  - `ErrorStateKalmanFilter` (Joseph form) and the INS filters built on it (`sensor_fusion.hpp`, `ins_eskf.hpp`) store `P` itself. This form fails in `float` once `cond(P)` passes about `1/ε`. When `KalmanFilter` still stored `P`, a prior about 10⁵ times the variance of a reading was enough, on a state plus its sensor's bias: `P` became indefinite within a few ticks, and nearly every later update was refused.
  - The ESKF keeps the Joseph form by choice. What fails is a reading of a state plus its own sensor's bias (`C = [1 1]`). The ESKF's IMU biases enter through the propagation, and its aiding readings carry none. In `float`, the shipped INS and MARG filters tracked the `double` filter from priors up to 100 km.
  - A square-root draft of the ESKF cost 1.8 to 5.7 times the cycles on a Cortex-M4F. `F` mixes the bias rows into the dynamic ones, so the triangularization of `[F S, Q½]` is dense, whereas `F P Fᵀ` runs on the pattern of `F`.
  - The arrival weight of an `MHE` is the inverse of `P∞`, formed from `P`. The design factors the window with it, for each length the window has while it fills. With a `RecursiveArrival`, the MHE carries the factor `S` of the arrival covariance instead, propagates it as `KalmanFilter` does, and factors the window's first block from `S` with no sum formed. The estimate is still solved from the readings' information, so in `float` a `P₀` above about 10⁷ times the variance of a reading of a mix of states is refused by `.as<float>()` where it is the design's `InitialCovariance`, and by `reset(x0, P0)`, where a `KalmanFilter` takes it.
- **Recursive filters, readings:**
  - In the factored form, a perfect measurement (`R = 0`, or a row of `R` with zero variance) leaves `ε` times the prior variance in what it reads, not zero. A perfect measurement repeated with no process noise in between is refused once that variance is down to the rounding of the factor.
  - `KalmanFilter::step` returns the state. `last_status()` says whether its update was refused.
  - A filter that is not `valid()` (a failed design, a model with no sample time, or a noise or `P₀` that does not factor) returns the state unchanged.
  - A reading that is not finite is refused with the estimate and the covariance unchanged, as on the fixed-gain filters ([#187](https://github.com/Wetmelon/damp/issues/187)). A NaN in `C` or `R` is refused too.
  - `KalmanFilter` and a `FixedGainObserver` keep the innovation of their last reading taken or rejected for `innovation()`, the fixed-gain one on every store of its `Law`. An MHE with an `InnovationGate` keeps it too. The EKF, the UKF, and an MHE without a gate have none.
- **Arduino:** you can include Damp's headers before or after `Arduino.h`. After it, code outside Damp still reads `PIDMode::PI` as Arduino's `PI` macro, so name the controller `PIController`. A sketch's `abs()` is then the standard library's, because Damp undefines Arduino's macro.
- **ESKF and Kalman, large Δt:** the ESKF uses a thin-`H` Joseph update. Some Kalman and ESKF transitions assume a small `Δt`; the headers say where.
- **IIR sections far below the sample rate, in float:**
  - `Biquad`, `BiquadCascade`, and `LowPass` settle to their design's gain at DC within a few ulps at fc = fs/10⁴, designed in float or in double, and keep their cutoff ([#519](https://github.com/Wetmelon/damp/issues/519), [#528](https://github.com/Wetmelon/damp/issues/528), [#531](https://github.com/Wetmelon/damp/issues/531), [#551](https://github.com/Wetmelon/damp/issues/551)). They run on the sums at z = 1 and the 1 − a2 that `BiquadResult` carries beside its taps; taps you change after the design without them run as the taps say.
  - Below about fc = 5e-5·fs, and within about 8e-5·fs of Nyquist, float no longer holds a second-order section's poles inside the unit circle: the design in float, or its `.as<float>()`, is refused. Run such a filter in double.
  - `FirstOrderSection`, and a first-order section in a `Biquad` or a cascade, settle to their gain at DC within a few ulps down to fc = fs/10⁷ ([#529](https://github.com/Wetmelon/damp/issues/529), [#531](https://github.com/Wetmelon/damp/issues/531)).
- **Host analysis:** some frequency-response helpers take continuous models only, unless you go through a discrete `StateSpace`.
- **Model inverse (`design::output_inverse`):**
  - It controls exactly as many outputs as the model has inputs, and the model needs a vector relative degree for them.
  - A zero within `√ε` of the unit circle is refused, such as the −1 sampling zero of a ZOH-sampled double integrator.
  - A preview that is too short for a zero outside the circle is not refused. Check the result's `output_miss`, the largest output error for a unit step that enters at the end of the preview.
  - A zero outside the circle that is many times faster than the model's other zeros costs digits. At 20 times, on a companion model of order 4 to 8, `x*` and `u*` were off by up to 4 % in `float`. Design in double there and deploy its `.as<float>()`.
- **MPC, state and output limits:**
  - A `StateLimits` or a `CoupledLimits` with an `InvariantSet` does not compile, because the rows of the set do not cover them.
  - In an MPC that runs on a filter, the bound holds on the prediction from the estimate. A load that the filter has not caught yet can carry the plant past it.
  - `set_limits` moves only the ends of the design's `OutputLimits`, `StateLimits`, and `CoupledLimits`. Another list, softness, or matrix is refused. To move a limit at run time, list it in the design. It may start unbounded.
  - A runtime type written by hand with either of these limits must give their counts and a solver sized for the extra rows. `MPC law{res}` and `Law<kRes, T>` size it for you.
- **Explicit MPC (`design::explicit_mpc`):**
  - The regions grow in number with the range's entries, the control horizon, and the limits: it suits a range of about 6 to 8 entries, a control horizon of 1 to 3, and a few limits.
  - A design that succeeds has proved that its regions cover the range, wherever its QP is feasible: past all of every region's facets lies another region, the end of the range, or the edge of the QP's feasible set. The proof leaves out a piece of a facet thinner than 2.4e-7 of the range's half-width, in double. A θ there, or one that rounding puts between two regions, takes the nearest region's move, and the law reports `QPStatus::BetweenRegions`.
  - Its law runs on the design's limits and point: `set_limits` refuses a change, and so does `set_operating_point`. It takes a held reference and Ru toward the target's input: a `Preview`, a `MeasuredPreview`, or a planned trajectory does not compile on it, and `set_input_target` refuses. `last_cost()` and `last_iterations()` read 0.
  - The regions set what a `constexpr` design costs to compile. Up to about 17 regions on a range of 4 entries, without soft limits, fit clang's default budget and g++'s: a control horizon of 3 with limits on `u` alone. The table under [Implementation notes](#implementation-notes) gives the counts. Past a default, set `-fconstexpr-steps=8388608` on clang, and `-fconstexpr-ops-limit=67108864` on g++: both take the design of 61 regions there. A larger design runs at start-up, where its table is a member (`Law<kRes, T>::Dense`).
  - `Law<kRes, T>` of a `constexpr` design holds its table as a constant of the type, in flash, sized on the design's own regions, facets, and hyperplanes (the 21-region design: 1.6 KB of flash in float), and what its tick reads of the QP with it, so its RAM is its filter and its memory; `::Tunable` holds the table and the QP's data in RAM, and `::Dense` the design's room.
  - The tick takes the same time for every θ, and it grows with the regions: a dot product of the range's size plus one for each distinct hyperplane (two regions that meet share one), then a lookup for each facet of each region. The 21-region design has 44 hyperplanes and 196 facets: its `Law<kRes, float>` tick runs about 4100 instructions on a Cortex-M4F (arm-none-eabi-g++ 14, -O2), about 6100 cycles. That is an estimate, `checks/cycle_guesser.py`'s costs over the instructions an emulator ran, loops included. A search tree (Tøndel, Johansen & Bemporad, 2003) would be faster for a θ inside a region, but not at worst: a θ in no region would still take this scan, after the tree (#564).
  - The tick keeps the hyperplanes' values on the stack, two scalars for each: 352 bytes for that design's `Law<kRes, float>`. `::Dense` keeps them for its room, `2 × NR_max × NF_max` scalars (4 KB in float for `explicit_mpc<32, 16>`), so size its room, or the task's stack, with care.
- **MPC, coupled limits (`CoupledLimits`):**
  - The rows are linear, so a circle is a polygon. An octagon inside it gives up as much as 7.6 % of its radius, at the middle of each side.
  - The QP holds them, and no clamp follows it as one follows an `ActuatorLimits`. A tick with no plan moves the input it holds onto the hard rows, as far as the `ActuatorRateLimits` allows in a tick, and `last_qp_status()` reports it. Until then the command is past the limit.
  - A row on an output holds on the prediction, at the samples, as an `OutputLimits` does.
  - The design refuses hard rows of inputs alone that no input inside the `ActuatorLimits` meets together. `set_limits()` tests each row alone, so it takes rows that conflict only with one another, and every tick's QP then reads `Infeasible`.
  - Both take an input of an `IntegerInputs` as continuous there, so a row that only values between two integers meet is accepted, and reads `Infeasible` on every tick.
  - Any `CoupledLimits` puts the slack in the QP, one variable more, also where every row is hard.
  - An explicit MPC holds them inside its range. Past it (`QPStatus::OutsideRange`), its command is clamped only to the limits on `u` and `Δu`.
- **MPC, integer inputs (`IntegerInputs`):**
  - The time of a tick varies with the search. With every input an integer, its worst case is one QP and `QPIterations` nodes, each a few products. Beside a continuous input it is `QPIterations` relaxations, each a whole QP of at most `10·(3n + 2m)` active-set changes for `n` variables and `m` rows: 25,600 changes for one integer input beside a valve over 4 moves, against 240 without the integer condition. A search that runs out applies the best plan it has found.
  - Each tick's search starts afresh: it does not reuse the last tick's plan.
  - An `ActuatorRateLimits` counts whole steps in one period, so it cannot say "one step in every five periods". A limit under one step a tick is refused. Plan with a longer `Ts`, or weigh the moves with `Rdu`.
  - The design's checks of stability and margins are those of the law without the integer condition. The loop may switch between two integers for good.
  - It does not go with an `InvariantSet`, another QP solver, or `design::explicit_mpc`.
- **MPC, held moves (`HoldSteps`):**
  - The holds start again from the present on every tick, so the last tick's plan moved on by one period is in general not a plan the next tick can make. With a hard output or state limit, a tick can then be `Infeasible` where a move at every period would not be. Keep those limits soft, the default.
  - The design's check of the poles is of the loop with no limit active, as it is for any `NC < NP`.
  - An `ActuatorRateLimits` allows each planned move one period's change, so the plan cannot ramp inside a hold, and with long holds it expects a slower actuator than the one it has.
- **MPC, scheduled (`design::schedule` on `design::mpc` designs):**
  - The law runs one design at a time: between grid points it is the nearest point's, not a blend. The remedy for a plant that changes fast is a denser grid, and each point costs the flash of its QP.
  - Each design's stability check is of its own loop. Nothing certifies the loop across switches, as with any gain schedule.
  - With an `InvariantSet`, a switch may leave the state outside the next design's set, and that tick's QP can be `Infeasible`.
  - With a disturbance model, a switch moves `d̂` onto the next model as if the plant had not changed. A plant that jumps with the variable, such as a gear shift, has its `d̂` learned again.
  - A table runs on the default QP solver, and takes no `design::explicit_mpc`.
  - `::Tunable` and `::Dense` hold every design's QP in RAM. `Law<kTable, T>` holds them in flash, and one in RAM.
- **MPC, outputs with feedthrough:**
  - The QP weights and predicts every output of the plant as `y = C·x`, so an output that it weights or bounds, or that a `CoupledLimits` reads, must have `D = 0` (`bad_weights` otherwise).
  - The filter can still read an output with feedthrough if the cost leaves it out: a zero row and column in `Qy` (and in the `Qy` of a `TerminalCost`), and no `OutputLimits` row.
  - `unconstrained_law()` is the law while no limit is active and `y_ref` is held. It leaves out a preview, an input target set at run time, and the filter, so its `x` and `d` are `x̂` and `d̂`. `to_state_space()` includes the filter.
- **Measured disturbance (`MeasuredDisturbance`):**
  - `d` is held over each period, as the input is.
  - An MPC holds the `d` of a tick over its horizon, unless its design has a `DisturbancePreview` and the tick gives `d` at each period. An LQ law and an explicit MPC take no preview: they use the steady state under the `d` they read now.
  - An MPC with a preview of `d` whose moves end before a change it sees can do worse than one that holds `d`. On the damped spring of `tests/test_mpc_disturbance_preview.cpp`, `mpc<20, 6>` doubles the peak that a load step causes, and `mpc<12, 12>` halves it. Use `NC = NP`, or a `HoldSteps`.
  - A regulator holds every output at 0 under `d`, and an LQI its integrated outputs.
  - A regulator whose outputs no steady state can hold under `d` is therefore refused (`singular`), and one with more outputs than inputs does not compile. List the outputs to hold with `TrackedOutputs`, and pass `y_ref = 0`.
- **Steady-state target:** a law that holds `y_ref` through a target holds at most one output per input.
  - A design whose target would hold more does not compile. That is a `TrackedOutputs` or a disturbance model's `.outputs` longer than the number of inputs, or one that lists nothing on a plant with more outputs than inputs. MATLAB® takes the weighted least-squares compromise there, which holds none of them.
  - A regulator (an LQR or an MPC with no `TrackedOutputs` and no disturbance model) holds nothing at `y_ref` and needs no list, unless a `MeasuredDisturbance` makes it hold every output at 0.
  - An MPC that holds every output takes `y_ref` in the plant's order. A full list in another order is refused (`bad_index_lists`).
  - An MPC or an LQG with a disturbance model always takes `y_ref`, on the model's outputs, and has no regulator form.
- **MPC, the feedforward `x_ref`, `u_ref`:**
  - It is one point, not a preview. The plan carries it forward on the model over the horizon. A planned trajectory that leaves the model's path, such as a stop the plan has not reached yet, is seen one tick at a time.
  - The output and state limits stay absolute. To make one follow the reference, move it with `set_limits()` each tick, which recomputes the bound vector of the QP.
- **MPC, stability:**
  - The design certifies the loop with no limit active (`not_stabilizable` otherwise). An active limit leaves that region. On an unstable plant, only an `InvariantSet` keeps the constrained loop stable and its QP feasible.
  - The default DARE terminal cost needs `RΔu + Ru` positive definite, and a cost that weights every mode on the unit circle. An input combination that moves no weighted output at steady state while `Ru = 0` (possible with more inputs than weighted outputs) is refused (`bad_weights`), because the cost would let it drift. A `TerminalCost` design is refused in the same way.
- **MPC, a QP that does not finish:**
  - With a hard output or state limit, or a terminal set, an iterate that ends `MaxIterations`, `Degenerate`, or `Infeasible` and is not primal feasible is not applied. The law holds the last applied input, which does not make the outputs or the terminal set feasible again.
  - With soft limits only, the law applies the unfinished iterate, clamped to the box on `u`. `last_qp_status()` is the only sign of it.
- **MPC in `float`:**
  - You can raise the `SlackWeight` to about 100 times its default of `1e5`. Above that, some ticks end `Degenerate`.
  - Soft limits on signals in very different units share one slack. Where a softness is below a thousandth of its signal's range, some ticks end `Infeasible` or `Degenerate`. Give each a softness of about its signal's range (`design::Softness`).
  - A hard output limit that the plan rides at full input can read `Infeasible` on about one tick in a hundred, because the rounded state lies past what the input can still reach.
  - `as<float>()` refuses a design whose Hessian does not factor in `float`, at a condition number of about `1e6` or more. A long horizon on an integrating or unstable plant causes this, and so does a small move weight.

- **An arm with spare joints (`kinematics::Posture`):**
  - The inverse finds the joints nearest the posture on the branch that the seed is on. Another elbow may be nearer, and it does not look for it.
  - Where a joint reaches its limit, the joints' path has a corner. `design::topp` and `design::cartesian_move` go through it on a spline, so the joints leave the inverse's answer there by up to `joints.position_error`. Use more points, or a heavier weight on that joint.
  - It costs about ten times the inverse without a posture, as each step solves two QPs. On a PC an answer in `float` takes about 0.1 ms.
  - The weights settle each point of a path on its own. Nothing searches for the spare joints' way along the whole path that takes the least time.

## Stack

- Matrices are passed and returned by value, so the peak stack of a routine is a multiple of the matrices it works on.
- A `constexpr` design uses no stack on the target.
- A design run at start-up on the target needs the stack below, and so does a tick of a recursive filter.
- The table gives the worst-case call chain in `float` on a Cortex-M4F (`arm-none-eabi-g++ 14.2`, `-O2`), with one input and one output. C library frames are not counted.

| Call | 2 states | 4 states | 8 states | 12 states |
| ---- | -------- | -------- | -------- | --------- |
| `discretize(sys, Ts)` | 0.4 KB | 1.3 KB | 3.9 KB | 8.2 KB |
| `design::state_feedback(sys, Ts, cost)` | 5.3 KB | 9.3 KB | 23.9 KB | 49.6 KB |
| `design::kalman(sys, Ts, noise)` | 5.4 KB | 10.0 KB | 27.4 KB | 58.0 KB |
| `mat::expm(A)` | 0.5 KB | 2.0 KB | 7.6 KB | 16.7 KB |
| `mat::solve(A, b)` | 0.3 KB | 0.8 KB | 2.1 KB | 4.5 KB |
| `KalmanFilter::update(y)` | 0.2 KB | 0.8 KB | 1.8 KB | 3.7 KB |
| `KalmanFilter::predict(u)` | under 0.1 KB | 0.3 KB | 0.8 KB | 1.8 KB |

- The sampled designs take most of their stack in the certificate of the Riccati solution, which tests the rank at a pole near the stability boundary: a complex `NX × 2·NX` singular value decomposition.
- `KalmanFilter::update` holds about six `NX × NX` temporaries.
- A fixed-gain law or observer (`LQR`, `LQG`, `FixedGainObserver`) holds vectors only.

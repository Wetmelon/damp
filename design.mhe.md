# design::mhe

Designs a moving-horizon estimator (MHE), which fits the last NH + 1 states to the readings and holds the estimate inside limits.

Header <damp/estimation/mhe.hpp>, Category Kalman filters and observers

## Overview

It is the estimation counterpart of MPC. Instead of the Kalman filter's recursive update, each tick solves a weighted least-squares problem over the last NH + 1 window states, subject to the limits on the states that a `StateLimits` lists and to those of a `DisturbanceLimits`. Unlike a Kalman filter, it can enforce limits on the estimate: a level, a pressure, or a state of charge that is never negative. With no limit active, the window's end agrees with the steady-state Kalman filter's estimate on the same noise. Use an MHE when those limits matter, and `design::kalman` when they do not. The result runs on MHE, `MHE estimator{res}`. Its QP is fixed-size and allocation-free, and the warm-started active-set solver solves it each tick.

## Example

```cpp
// A level estimator that never reports a negative level (a hard lower end), its QP capped at 20 iterations a tick:
constexpr design::StateLimits level{.states = {0}, .lower = 0.0, .softness = {.lower = {0.0}}};
constexpr auto res = design::mhe<8>(tank, design::KalmanNoise{.Q = Q, .R = R}, level, design::QPIterations{20});
static constinit MHE estimator{res.as<float>()}; // a failed design does not compile
// each tick: x_hat = estimator.step(y, u_previous);
// or, low latency: estimator.update(y); u = law.step(estimator.state()); write(u); estimator.predict(u);
```

## Description

- `design::mhe<NH>(plant, [Ts,] noise, opts...);`: Designs a moving-horizon estimator for a continuous plant sampled at Ts, its window on the plant's ZOH model with its delays.

```cpp
template<size_t NH, PlantModel P, typename Noise, typename... Opts>
constexpr auto design::mhe(const P& plant,
                           auto Ts,
                           const Noise& noise = Noise{},
                           const Opts&... opts);

template<size_t NH, PlantModel P, typename Noise, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
constexpr auto design::mhe(const P& plant, const Noise& noise = Noise{}, const Opts&... opts);
```

The window is that of `design::mhe` on `discretize(plant, Ts)`, with an `InputDelay`, an `OutputDelay`, or both, and it reads the noise as `design::kalman(plant, Ts, …)` does. The process noise Q is a power spectral density, the intensity of the white noise w in ẋ = Ax + Bu + Gw. The design integrates it over the period (Van Loan), so the same Q means the same at any rate. The measurement noise R is the variance of one reading, never scaled by Ts. With no limit active, the estimate is that of `design::kalman(plant, Ts, noise, …)`'s filter with the same delays and disturbance model, delay states included.

The other options are the discrete form's, with B_d continuous, and so are the errors past the discretization.

```cpp
constexpr double kTs = 0.1;
constexpr double kTsFast = 0.01;
constexpr auto pump_late = design::mhe<8>(
    tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDelay{0.03});

constexpr auto camera = design::mhe<10>(
    cart, kTsFast, design::KalmanNoise{.Q = Qc, .R = R}, design::OutputDelay<2>{0.015});

// Offset-free: a leak of unknown size on the inflow, d's walk a density of 1e-4:
constexpr auto leak = design::mhe<8>(
    tank_c, kTs, design::KalmanNoise{.Q = Qc, .R = R}, level, design::InputDisturbance{.walk = 1e-4});

// each tick: x_hat = estimator.step(y, u_previous); d_hat = estimator.disturbance_estimate();
```

#### Without `Ts`

Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step.

This form takes a discrete plant (Ts > 0), with Q the covariance added per step. The noise is the argument after the plant, a `KalmanNoise` spelled and sized to the plant: `mhe<4>(tank, KalmanNoise{.Q = 1e-4, .R = 1e-3})`. Bare braces do not compile, and neither does a `KalmanNoise` among the trailing options. Feedthrough is not supported (D = 0), as in `design::mpc`.

The plant is a `StateSpace` or a linearization, the result of `design::linearize`, which carries its operating point. An `OperatingPoint` option names one for a `StateSpace`. About a point the QP works in deviations, and its rows are the `StateLimits` less `x_op`. The estimator takes absolute readings and inputs, reports an absolute estimate, which a law on the measured state takes as it is, and keeps its limits absolute. A disturbance model's d has no point: d̂ estimates what the model about the point leaves. A linearization that failed is refused with its own status.

Q is the trust in the model (smaller: the dynamics are enforced harder), and R the trust in the sensor. They are the covariances a Kalman filter design uses: give both designs the same numbers.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NH` | template argument, `size_t` | Estimation horizon: the window covers NH + 1 states and measurements (≥ 1, else it does not compile). |
| `plant` | `P` | Without `Ts`: The discrete plant (D = 0), a `StateSpace` or a linearization that carries its operating point, with the noise entering through G and H. With `Ts`: The continuous plant (D = 0), a `StateSpace` or a linearization that carries its operating point, with the noise entering through G and H. |
| `Ts` | the plant's scalar | The window's sample period [s], finite and positive. |
| `noise` | `KalmanNoise` | Without `Ts`: The noise, a `KalmanNoise` sized to the plant: Q the process covariance per step, R the covariance of each sample's readings. With `Ts`: The noise, a `KalmanNoise` sized to the plant: Q the process-noise density, R the covariance of each sample's readings. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `RecursiveArrival`: Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹.
Read more about RecursiveArrival →

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::mhe

The state the estimator starts from and `MHE::reset()` returns to, the `x0` of `reset(x0)`: one entry per state of the design's model, as `state()` reports it, so the plant's states, then the input delay states, the late readings', and d. About an operating point it is absolute, and `set_operating_point` leaves it where it is. Left out, the estimate starts from 0, or the point about one, wherever it is.

Read more about InitialEstimate →

- `InitialCovariance`: Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.

#### On design::mhe

The covariance the arrival starts from in place of P∞, and `MHE::reset()` returns to: the `P0` of `reset(x0, P0)`, one row per state of the design's model, as in `InitialEstimate`. It needs a `RecursiveArrival`, else it does not compile: without one P∞ weights the arrival on every tick. With no limit active the estimate is then that of a `KalmanFilter` started from the same P₀. The rows of an `InputDelay`'s states are not read, since the inputs applied are known. √ε of each variance is added to it, as to the noise. A P₀ so large that its weight is lost in the rounding of what the first reading says (above about 1/ε of that reading's variance, 10¹⁵ in `double` and 10⁷ in `float`, where it reads a mix of states) is refused in the scalar that loses it: a `double` design can succeed and its `.as<float>()` fail.

Read more about InitialCovariance →

### Disturbance model (pick one)

Without `Ts`: Makes the estimate offset-free. The model is that of `design::kalman`, with the same checks and messages: each window state is [x; d], with d(k+1) = d(k) + w(k). The window weights a move of d by the inverse of the model's `walk`, and the arrival weight is the inverse of P∞ on [x; d]. With no limit active the estimate, d̂ included, is that filter's: an offset the plant's model does not explain goes to d̂ rather than to x̂. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The model is that of `design::kalman(plant, Ts, …)`, and `walk` is the density of d's walk. The noise on [x; d] is one period of ẋ = Ax + B_d d + Gw, ḋ = w_d (Van Loan, cross terms included). A late reading holds d as it was when the reading was taken.

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.

#### On design::mhe

With `Ts`: With an `InputDelay` it adds d to u on its way through the delay, so the delay states hold u + d and are not known. The window estimates them after the plant's states (`MHEShape::holds_input_delay()` is false), which makes the QP larger. A load on the plant itself, `CustomDisturbance{.Bd = plant.B}` or a `PlantDisturbance`, leaves the delay states out of it.

Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

#### On design::mhe

With `Ts`: Its B_d is continuous and discretized with the plant.

Read more about CustomDisturbance →

### Limits

- `StateLimits`: Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.

#### On design::mhe

Without `Ts`: Bounds the listed plant states, never d, at every window state. The bounds are soft by default; `.softness = {.lower = {0.0}}` makes a lower end hard, and the estimate then never leaves it. The slack's weight is 10⁵, the default of an MPC's `SlackWeight`, against a window cost whose residuals are counted in standard deviations of their noise. A violation of V/100 in the state's units, with V the end's softness, costs about as much as one reading 3σ off. A soft limit therefore holds against noise, but gives way to a run of readings that disagree with it (a sensor offset, or a limit set wrong). `MHE::set_limits()` moves the bounds at run time. Left out, the QP has no rows on the states.

With `Ts`: Indexes the plant's states only. The delay states are commands already sent or readings already taken, with no physical limits, and an index past the plant's states is refused (`invalid_parameter`).

Read more about StateLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::mhe

Holds d̂ inside hard rows at every window state. An LQG and an MPC clamp d̂ after the update; here the estimate of x is the one that fits the readings with d̂ inside its bounds. `MHE::set_limits()` moves them. Left out, the `Law<kRes, T>` of a `constexpr` design carries no rows for d̂, and its `::Dense` carries them unbounded until `set_limits` bounds them.

Read more about DisturbanceLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::mhe

Available only with `Ts`: delays are discretized together with the continuous plant.

The delay states v(k−1) … v(k−N) are the inputs applied over the last N periods, known exactly. The runtime holds them and shifts in the input of each predict. The window reads them as inputs and does not estimate them, so the QP has the size and the conditioning of the plant's without the delay, and deploys in float as that one does.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::mhe

Available only with `Ts`: delays are discretized together with the continuous plant.

The window reads each late reading at the window state it was taken at. A delay of any length therefore deploys in float, and one longer than a sample adds nothing more to the QP. The window must hold the delay, NH ≥ N, else it does not compile. Readings with correlated noise that are taken at different samples and arrive together are weighted as independent. After a restart the readings taken before the first sample are not used, so the estimate differs from that of a Kalman filter started at the same state. That transient decays with the filter's poles.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::mhe

The runtime takes the known d after u, `step(y, [u; d])`.

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::mhe

The window's rows are the `StateLimits` less `x_op`, and the estimator works in absolute units about the point, each input delay state at `u_op` and each late reading's at `y_op`.

Read more about OperatingPoint →

### More

- `QPIterations`: Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

#### On design::mhe

Left out, the budget is ten times the sum of the QP's variables and the ends of its rows.

Read more about QPIterations →

- `InnovationGate`: Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold.

#### On design::mhe

Puts every reading behind a threshold on its NIS, and gives the estimator `nis()`, `log_likelihood()`, and `innovation()`. It needs a `RecursiveArrival`, else it does not compile: a window without a reading leaves a covariance above P∞. A rejected reading, or one that is not finite, costs one tick, and the window goes on without it. The estimator then carries one more covariance, of its newest state, and a tick whose window misses a reading forms the window's factor again, a few n³ for each of its states.

Read more about InnovationGate →

## Output arguments

The design, an `MHEResult`, which holds the window QP's data: deploy it with `MHE estimator{res}`.

- `MHEResult`: Holds a moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on.

The factor of the Hessian (`window`) and the constraint rows are constant. Each tick the runtime forms only the gradient and the bounds, from its measurement and input ring buffers. `set_limits()` rewrites the bound vector, and `hessian()` forms the Hessian on the call. The QP's variables are the NH + 1 window states and, with a `StateLimits`, the slack ε of its soft rows. Use `.as<float>()` for embedded deployment: an unbounded end stays unbounded, and a full window whose first block, the arrival's weight with what the readings say, does not factor in float is refused (`singular`). The default solver runs on the design's factor and never forms H, so a design whose H does not factor in float can deploy; an MHE on `ActiveSetSolver` or `InteriorPointSolver`, which factor H alone, checks H in its own scalar where it is built, and is not `valid()` where H does not factor (a `constexpr` one does not compile). `ADMMSolver` factors H + σI + ρAᵀA, which holds there, and takes no such check.

The window is on the model the design is on. Each window sample has `NXW` states, which the window estimates: the plant's, then with an `OutputDelay` one delay state per output, then a disturbance model's d. A late reading's other delay states are the readings of earlier window states, so a longer delay adds nothing to the QP. The delay states v of an `InputDelay` are the inputs applied over the last NID periods, so they are known: the runtime holds them, the window reads them as inputs after u and the measured d (`NUW` inputs in all), and they cost the QP nothing. The exception is an `InputDisturbance`, which adds d to u on its way through the delay. The delay states are then not known, and the window estimates them after the plant's states (`InputDelayStates::estimated`). `MHE::state()` is the whole model's state, [x; v; late readings; d].

The window holds each of its states in a unit of its own, `scale_state`, the power of two at or below its standard deviation in P∞, and every matrix here is on those units: `A` is D⁻¹AD, `C` is CD, and `arrival_factor` the factor of D⁻¹P∞D⁻¹, D = diag(`scale_state`). The estimate then has the same digits whatever units the plant's states are in. Inputs, readings, `limits`, `softness`, and `initial_estimate` are in the plant's units, and so is all that the runtime takes and reports.

About an operating point (a linearization as the plant, or an `OperatingPoint` option) the window is the deviation model's: the QP works in deviations from the point, and its rows on the listed states are the `StateLimits` less `x_op`. The runtime takes absolute readings and inputs and reports an absolute estimate. `limits` and `initial_estimate` stay absolute, and `operating_point` holds the point. Without an `InitialEstimate` the estimator starts from the point, wherever `set_operating_point` puts it.

| Member | Meaning |
| --- | --- |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `limits` | The limits in force: the design's, or the last `set_limits`. |
| `operating_point` | The point the design runs about (`Holds::point`); the readings, the inputs, the estimate, and the limits are absolute. |

- 25 more fields: The data its runtime reads.

| Member | Meaning |
| --- | --- |
| `A_con` | Constraint rows: the listed states, with −V·`scale_slack`/`scale_state` on the scaled ε for each end, then d̂ (hard), then −ε ≤ 0. |
| `b_bound` | The rows' scaled bounds: the listed states', d̂'s, then 0 for the slack (an unbounded end is a sentinel). |
| `M_a` | Arrival weight 2·P∞⁻¹. |
| `M_q` | Process weight 2·Q⁻¹ (used by `hessian()`). |
| `M_cy` | Measurement gradient map 2·CᵀR⁻¹. |
| `Ap_x` | Arrival-prior update, prior term: A(I − M·C), M the innovation gain. |
| `Ap_y` | Arrival-prior update, measurement term: A·M, the Kalman predictor gain. |
| `Ap_u` | Arrival-prior update, input term: B, the window's input map (also the prediction's). |
| `A` | Window state transition matrix A (used for prediction and `RecursiveArrival` time updates). |
| `C` | Window output matrix C: each reading from the window state it is of (used for `RecursiveArrival` measurement updates and late readings). |
| `window` | The factor of the window's Hessian, by blocks: whole, or with a `RecursiveArrival` all but the first block, which its weight sets. |
| `arrival_factor` | Lower-triangular Cholesky factor S of the arrival's covariance S·Sᵀ, which a `RecursiveArrival` starts from: P∞, or an `InitialCovariance`'s P₀. |
| `process_factor` | Lower-triangular Cholesky factor of the window's process covariance Q (with a `RecursiveArrival`). |
| `reading_factor` | Lower-triangular Cholesky factor of the measurement covariance R (with a `RecursiveArrival`). |
| `gate` | The gate every reading passes, and what it takes (`Holds::innovation_gate`). |
| `states` | Constrained plant state indices (from `StateLimits::states`). |
| `softness` | Per-bound softness values for limits.state (0 = hard). |
| `scale_state` | Unit the window holds each of its states in, a power of two: physical x = `scale_state` × window x. |
| `scale_slack` | Slack variable scaling factor (physical ε = `scale_slack` × QP slack). |
| `max_iterations` | Per-tick QP iteration budget. |
| `reading_lag` | Samples from the window state a reading is of to its arrival (0 for one on time). |
| `part_period` | 1 for a reading taken within a period (it is of the window's late-reading state), 0 for one taken at a sample. |
| `initial_estimate` | Holds the state the estimator starts from and `reset()` returns to: the `InitialEstimate`, absolute on the model [x; v; late readings; d], else 0 (the point about one: `start_absolute`). |
| `start_absolute` | Says where the estimator starts about a point: true where `initial_estimate` is an `InitialEstimate`'s, which `set_operating_point` leaves where it is; false where it starts from the point, wherever it is. |
| `Ts` | Sample time of the design [s]: one reading, and one input held, per period. |

#### Functions

- `hessian();`: Returns the Hessian H of the window's QP, the window full and its arrival weighted by P∞⁻¹ (positive definite), 2ρ_ε·scale_slack² on the scaled ε: formed on the call, as the estimator holds its factor by blocks and never H.

```cpp
constexpr Matrix<NZ1, NZ1, T> hessian() const;
```

- `as<U>();`: The design in another scalar; refused (singular) when its window factor, or the weight of an `InitialCovariance`'s P₀, does not hold in that scalar (`detail::mhe_factor_holds`, `detail::mhe_start_holds`), and never in its own scalar, where the design certified it. The factors are converted, not refactored.

```cpp
template<typename U>
constexpr as_t<U> as() const;
```

The result runs as `MHE`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | Without `Ts` | The plant is not discrete. A continuous one takes `mhe<NH>(plant, Ts, …)`. |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or Ts is not finite and positive. |
| `non_finite_model` |  | An entry of the model or of a measured channel is not finite. |
| `bad_weights` |  | An entry of the noise is not finite; there is a feedthrough, D ≠ 0; a covariance is zero; a `StateLimits` softness is negative or not finite; or a disturbance model's `walk` is not positive definite. |
| `bad_index_lists` |  | An index in `StateLimits` is past the plant's states or listed twice. |
| `invalid_parameter` | Without `Ts` | An end of a `StateLimits` or a `DisturbanceLimits` is NaN or ±Inf, or a lower end is above its upper one; the budget is `QPIterations{0}`; the operating point or the `InitialEstimate` has an entry that is not finite; an `InnovationGate`'s `max_nis` is not finite and positive, in the scalar of `.as<U>()` too; or an `InitialCovariance` is not finite, not symmetric, not positive semidefinite, or 0 in every entry, which leaves the arrival no weight. |
| `invalid_parameter` | With `Ts` | `discretize` refuses the delay: it is negative, not finite, or longer than its delay states hold. |
| `not_detectable` |  | The readings do not detect the disturbance model's d: the rank of `[A − I, B_d; C, C_d]` is below NX + ND. |
| `singular` |  | P∞ or the window Hessian is not positive definite, the full window's or a shorter one's while the window fills; an `InitialCovariance` is so large that the design's scalar loses its weight; on `.as<U>()`, a window factor or an `InitialCovariance`'s weight that does not hold in U, as where the noise leaves two states known to be equal, and `Law<kRes, U>` then does not compile. |
| `not_converged` |  | The DARE of the arrival filter does not converge. That filter is the one `design::kalman` designs, and its other refusals come through as they are. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The window's deviation model would rest at `x_op` under `u_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint`, and its output at the origin, h(0, 0), is not 0. The estimator, about no point, would take that offset for a deviation. |

## Algorithm

Each tick minimizes, over the NH + 1 window states x₀ … x_NH, the cost

$$
J = \lVert x_0 - \bar x \rVert^2_{P^{-1}}
     + \sum_{k=0}^{NH-1} \lVert x_{k+1} - A x_k - B u_k \rVert^2_{Q^{-1}}
     + \sum_{k=0}^{NH} \lVert y_k - C x_k \rVert^2_{R^{-1}}
     + \rho_\varepsilon \varepsilon^2 ,
$$

where $\rho_\varepsilon$ is the weight of the soft rows' slack $\varepsilon$. The dynamics residuals are the process noises, and the measurement residuals the sensor noises. The arrival term anchors the window's start to the prior mean $\bar x$, weighted by the inverse of that prior's covariance P. By default P is the steady-state Kalman covariance on the same Q and R, so the unconstrained estimator agrees with that Kalman filter.

The noise enters through the plant's G and H, as in `design::kalman`. The window's weights are the inverses of $G Q G^\top$ and $H R H^\top$, each with a small variance added to its diagonal, about $\sqrt{\varepsilon_{\mathrm{mach}}}$ of the state's or the reading's own, with $\varepsilon_{\mathrm{mach}}$ the machine epsilon. The matrix $G Q G^\top$ is singular whenever the noise drives fewer channels than states: a G with fewer columns than rows, or the delay states of a model with its delay built in, which get no noise. What is added keeps the window solvable.

The window holds each state in a unit near its standard deviation in P∞ (`MHEResult::scale_state`), so the estimate does not depend on the units of the plant's states, in float either. The QP's unknowns are the moves of the window states from those the model reaches from the prior with no process noise.

The arrival mean is the a-priori prediction of the window's start. Each tick advances it by one Kalman step over the sample leaving the window, $\bar x \leftarrow A\bigl(\bar x + M(y_0 - C\bar x)\bigr) + B u_0$, with the innovation gain M (the filtering prior of Rao et al.). The previous solve's smoothed estimate in its place would count the measurements still inside the window twice.

One slack $\varepsilon \ge 0$, shared by every soft row, relaxes each to $x_i \le x_{\max,i} + V_i \varepsilon$, with $V_i$ the end's softness. A violation v costs $\rho_\varepsilon (v / V_i)^2$. The QP scales the slack to match the states' units, which leaves its minimizer where it was. The Hessian and the constraint rows are constant, and only the gradient and the bounds change with the data. At steady state the active set barely changes between ticks, so a solve takes a few iterations.

## Compare with MATLAB®

Compare with MATLAB®'s nlmhe / nlmheMultistage restricted to the linear case, with mhestate's bounds as a hard `StateLimits`.

## References

- "Constrained State Estimation for Nonlinear Discrete-Time Systems: Stability and Moving Horizon Approximations" (Rao, Rawlings & Mayne, 2003)
- "Predictive Control with Constraints" (Maciejowski, 2002), §3.4: the soft constraints
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Model Predictive Control: Theory, Computation, and Design" (Rawlings, Mayne & Diehl, 2017), §1.5.2: the disturbance model and its estimator for offset-free control
- "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978), IEEE TAC 23(3)

## See also

- `StateLimits`, `QPIterations`, `RecursiveArrival`, `InitialCovariance`, `damp::MHE`, `design::kalman`

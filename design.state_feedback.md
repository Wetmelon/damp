# design::state_feedback

Designs a linear state-feedback law, `u = u* − K·(x − x*)`, about zero or about a steady state that holds `y_ref`. The options pick its kind: an LQR on the measured state, an LQI with an `IntegralAction`, an LQG or LQGI with a filter (`KalmanNoise`, `ObserverPoles`, or `ObserverGain`), and an LQG with a filter and a disturbance model, which holds `y_ref` without offset. Every kind deploys as `StateFeedback`: `Law<kRes, T>` or `StateFeedback law{res}`. The aliases `LQR`, `LQI`, `LQG`, and `LQGI` each take only their own kind's design, as in `LQI law{res}`.

Header <damp/controllers/state_feedback.hpp>, Category State feedback and MPC

## Description

- `design::state_feedback(sys, [Ts,] spec, opts...);`: Designs a sampled-data state-feedback law at Ts from a continuous plant, a continuous cost, and noise densities.

```cpp
template<class P, typename Spec = detail::Unspelled, typename... Opts>
constexpr auto design::state_feedback(const P& sys,
                                      detail::plant_scalar_t<P> Ts,
                                      const Spec& spec = Spec{},
                                      const Opts&... opts);

template<class P, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
constexpr auto design::state_feedback(const P& sys, const Spec& spec = Spec{}, const Opts&... opts);
```

The plant is discretized with a zero-order hold, and the cost and the process noise with Van Loan's method, so the LQ gain is the exact sampled-data LQ gain at `Ts`. Here an `LQRCost` weights the integral $\int (x^\top Q x + u^\top R u + 2 x^\top N u)\, dt$. The same cost on a discrete plant is a cost per sample, about the continuous one times `Ts`. The specs and the options are those of `state_feedback(sys, spec, opts…)` and mean the same.

Poles are placed on the law's discrete model, with its integrators and the delay states of an `InputDelay`. The delay states only hold the commands still on their way. They take their poles at 0 (deadbeat), in addition to the ones you list, as Jordan chains where there are more delay states than inputs.

```cpp
constexpr double kTs = 0.01;
constexpr double kTsFast = 0.001;
constexpr auto lqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::IntegralAction{.Q = 80.0}, design::InputDelay<2>{0.015});
constexpr auto same = design::state_feedback(plant, kTs, design::Gain{.K = lqi.K}, design::IntegralAction{.Q = 80.0}, design::InputDelay<2>{0.015});
constexpr auto placed = design::state_feedback(plant, kTs, design::Poles{-8.0, -12.0, -4.0}, design::IntegralAction{.Q = 80.0});
constexpr auto adrc_like = design::state_feedback(chain, kTsFast, design::Poles{-8.0, -8.0}, design::ObserverPoles{-40.0, -40.0, -40.0}, design::InputDisturbance{});
```

#### Without `Ts`

Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given.

This form takes the plant as it is. On a discrete plant an `LQRCost` is a cost per sample, $\sum_k x_k^\top Q x_k + u_k^\top R u_k + 2 x_k^\top N u_k$, and the gain solves the DARE at the plant's sample period. On a continuous plant this form gives the continuous gain alone, for analysis (the CARE gain, for a cost). `StateFeedback` refuses a continuous design, and an option that needs a sampled model is refused with `DesignStatus::invalid_sample_time`. To design a law for a continuous plant, call `state_feedback(plant, Ts, spec, opts…)`.

The spec is the argument after the plant, recognized by its type:

- `LQRCost`: the LQ gain of that cost. The cost is the same with or without integral action, which brings its own.

- `Poles`: the gain that places `eig(A − B·K)` at the listed poles. List one per plant state, then one per integrator of an `IntegralAction`. A wrong count does not compile. A disturbance model's states take none, since the target cancels them.

- `JordanPoles`: the same poles as Jordan blocks, with the structure given and the freedom of several inputs spent on a chosen objective.

- `Gain`: the gain you give, from MATLAB®, a tuning tool, or another design. An `IntegralAction`'s anti-windup map is formed from it.

Bare braces do not compile in the spec's place, and neither does any other type. A placed or given gain takes the same options as an LQ gain, with the same meaning. The result has the same type, with `S` zero, and runs on the same runtime.

The plant is a `StateSpace`, or a `LinearizationResult`, which carries its operating point. About a point, from the linearization or from an `OperatingPoint` option, the gain, the filter, and the target are designed on the deviation model, and the law runs in absolute units. `update()` takes the absolute state or reading, and `y_ref` is in the units of `y`. The command, its limits, the estimate, and the target are absolute too, and so is a planned trajectory given without `y_ref`. Beside `y_ref`, `x_ref` and `u_ref` are a difference from the target. A linearization that failed is refused with its own status.

```cpp
constexpr double kTs = 0.01;
constexpr auto kLqi = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::IntegralAction{.Q = 80.0}, design::InputDelay<3>{0.022});
constexpr auto kLqg = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::KalmanNoise{.Q = Qn, .R = 0.01}, design::OutputDelay<2>{0.015});
constexpr auto kLqgLoad = design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, design::KalmanNoise{.Q = Qn, .R = 0.01}, design::InputDisturbance{.walk = 0.25});
constexpr auto kPlaced = design::state_feedback(discrete_plant, design::Poles{0.9, 0.95});
constexpr auto kGiven = design::state_feedback(discrete_plant, design::Gain{.K = Matrix{{12.5, 4.2}}}, design::TrackedOutputs{{0}});
static constinit Law<kLqi, float> law;
// each tick: law.update(x); u = law.control(y_ref); write(sat(u)); law.back_calculate(sat(u)); law.predict();
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `P` | Without `Ts`: Discrete plant, or a continuous one for the gain alone: a `StateSpace`, or a linearization, which carries its operating point. With `Ts`: Continuous plant: a `StateSpace`, or a linearization, which carries its operating point. |
| `Ts` | the plant's scalar | Sample period of the law [s], finite and positive. |
| `spec` | `LQRCost`, `Poles`, `JordanPoles`, or `Gain` | Without `Ts`: Gain spec, in the plant's time domain: an `LQRCost` (per sample on a discrete plant), `Poles` or `JordanPoles` (in the z-plane on a discrete plant), or a `Gain`. With `Ts`: Gain spec: an `LQRCost` (the weights of the continuous integral), `Poles` or `JordanPoles` in the s-plane [rad/s], or a `Gain`, the sampled law's gain at Ts. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `IntegralAction`: Adds integral action on `y_ref` − y, with its own cost, limits, and anti-windup.

#### On design::state_feedback

Adds an integrator on each output it lists, `ξ += Ts·(y_ref − Ci·y)` with `y = C·x + D·u`. The law is then an LQI, or an LQGI with a filter. Its list is some of the tracked outputs, or every one when left out. Without a `TrackedOutputs` or a disturbance model, its list is itself the tracked outputs, with `y_ref` in that order (every output when left out). A tracked output that it leaves out gets no integrator, and settles at `y_ref` at any `.reference_weight` when there is no load. It carries the integrators' cost `.Q` (`NI × NI`, or a scalar for one), their limits, and their tracking time, so the `LQRCost` is the same with or without it. With `Poles` or a `Gain`, `.Q` is not read: it only sizes the integrators.

Read more about IntegralAction →

- `TrackedOutputs`: Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers.

#### On design::state_feedback

Holds the listed outputs at `y_ref` through the model's steady-state target (`x* = Nₓ·y_ref`, `u* = Nᵤ·y_ref`), ticked as `step(y_ref, x)`. More tracked outputs than inputs do not compile, since no steady state holds them all. An `IntegralAction` or a disturbance model beside it acts on every tracked output, or on the ones in its own `.outputs`. An output that neither acts on is tracked in feedforward alone, so a load leaves an offset on it.

Read more about TrackedOutputs →

### Disturbance modelpick one

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D).

#### On design::state_feedback

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). `ND > NY` does not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I).

#### On design::state_feedback

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). `ND > NY` does not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.

#### On design::state_feedback

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). `ND > NY` does not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

#### On design::state_feedback

With a filter, which it needs, the law is an LQG whose filter estimates `[x; d]`. It holds `y_ref` at the target under `d̂`, `u = u_t − K·(x̂ − x_t)`, with the same gain (see Algorithm). `ND > NY` does not compile, and neither do more held outputs than inputs (a model that lists none, on a plant with more outputs than inputs). Beside a `TrackedOutputs`, `d̂` takes the offset off the outputs the model lists, or off every tracked one when it lists none. Beside an `IntegralAction`, each lists its own outputs, with none in both: the integrators take the offset off theirs, and `d̂` off its own. The target under `d̂` also holds the integrated outputs, so the two do not work against each other. Without a `TrackedOutputs` beside the two, every output is tracked, with `y_ref` in the order of `y`.

Read more about CustomDisturbance →

### Estimatorpick one

- `KalmanNoise`: Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts.

#### On design::state_feedback

Runs the law on a steady-state Kalman filter's estimate of the state, as `design::kalman` designs it. The law is an LQG, or an LQGI with an `IntegralAction`. The noise is sized to the plant: `Q` is `NX × NX`, or `NW × NW` when the plant names `G`, and `R` is `NY × NY`, or `NV × NV` when it names `H`. Another size does not compile.

Read more about KalmanNoise →

- `ObserverPoles`: Places a filter's error poles, in place of a `KalmanNoise`'s Kalman gain.

#### On design::state_feedback

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state. The delay states take theirs at 0. It goes with any spec of the law's gain.

Read more about ObserverPoles →

- `ObserverJordanPoles`: Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective.

#### On design::state_feedback

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state. The delay states take theirs at 0. It goes with any spec of the law's gain.

Read more about ObserverJordanPoles →

- `ObserverGain`: Gives a filter's innovation gain M directly, in place of a noise or poles.

#### On design::state_feedback

In place of a `KalmanNoise`, the same filter on the same model with its innovation gain `M` given. `M` has one row per state of the filter's model (the plant's, the delay states, the disturbance's) and one column per reading.

Read more about ObserverGain →

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::state_feedback

Clamps the command `control()` returns, per input. The integrators hold against that clamp, and the filter and the delay states run on the clamped command. The gain is the same without it.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, per input, in the input's units per second.

#### On design::state_feedback

Clamps the command's move from `u_prev`, the law's share of the input applied last tick. That is `u_sat − u_ff` from `back_calculate()`, else the last command.

Read more about ActuatorRateLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.
Read more about DisturbanceLimits →

- `DemandLimit`: Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade.

#### On design::state_feedback

Limits what the outer terms ask of one state. `.outer` lists those terms by index, the plant states and then the integrators. The ends are values of that state, absolute about an operating point as the `ActuatorLimits` are. The gain is the same without it.

Read more about DemandLimit →

### Plant

- `InputDelay`: Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

#### On design::state_feedback

Available only with `Ts`: delays are discretized together with the continuous plant.

The cost is discretized exactly on the delayed model. A law on the measured state holds the commands still on their way. A filter carries them in its model.

Read more about InputDelay →

- `OutputDelay`: Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ).

#### On design::state_feedback

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is that of `design::observer(plant, Ts, spec, …, design::OutputDelay<M>{θ})`. The gain is the plant's (the input-delayed plant's with an `InputDelay` too) and reads none of the late readings' delay states. The target holds those states at the steady output. The integrators of an LQGI integrate the late reading, so they agree with the gain's model at a steady state and not in a transient.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::state_feedback

Moves the steady-state target with the `d` read each tick, and leaves the gain as it is. For a constant `d`, this is the LQ-optimal law in the deviation from the steady state under `d`. An LQI or LQGI takes the steady state under `d` that holds its integrated outputs, so `d` is fed forward and the integrators take up what the model leaves.

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::state_feedback

The law runs about the point in absolute units, as about a linearization's, and the result carries it (`StateFeedbackResult::operating_point`).

Read more about OperatingPoint →

### More

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.
Read more about Handover →

## Output arguments

A `StateFeedbackResult` with the gain, the closed-loop poles, the status, and the filter, integrators, and target its options add.

| Member | Meaning |
| --- | --- |
| `K` | Feedback gain u = −K·[x; v; ξ] (plant states, delay states, then integrators; optimal for `LQRCost`, placed for Poles, or user-supplied for Gain). |
| `S` | Riccati solution, positive semidefinite (zero for Poles or a Gain). |
| `e` | Closed-loop poles of the controller model (z-plane when Ts > 0, s-plane when Ts = 0). |
| `success` | True when status is `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the first failure encountered (gain, limits, observer, or target). |
| `Ts` | Sample period [s]: 0 for continuous-time analysis (e in s-plane), > 0 for discrete-time. |
| `observer` | Observer design result (`ObserverResult`) when `KalmanNoise`, `ObserverPoles`, or `ObserverGain` is provided, else empty `NoEstimator`. |
| `integral` | Integral-action matrices (Ci, Ci·C, Ci·D, step, anti-windup maps) when NI > 0. |
| `target` | Steady-state target maps from `y_ref` and d to [x_t; u_t] when NZ > 0 or NM > 0 (absolute around an operating point). |
| `limits` | Initial runtime limits (actuator, `actuator_rate`, integral, demand, disturbance; default unbounded, demand limit off). |
| `tracking_time` | Back-calculation tracking time of the integrators [s], from `IntegralAction::tracking_time` (NI > 0; default 0). |
| `fade_time` | Handover fade time constant [s] from `Handover::fade_time` (when Handover is provided). |
| `operating_point` | Operating point (x, u, y) when NYP > 0 (y defaults to C·x + D·u if omitted); the runtime operates in absolute units around it. |
| `reference_map` | Map from y to the outputs `y_ref` covers, which gives `y_ref`'s value at the operating point: the target's outputs, or the integrated ones on a measured state (present when NYP > 0 and the law takes `y_ref`). |
| `integrated_entries` | Index into `y_ref` read by each integrator in order (present when `IntegralAction` covers a strict subset of tracked outputs). |

The result runs as `StateFeedback`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_weights` | `R` is not positive definite, `Q` or the joint cost `[Q, N; Nᵀ, R]` is not positive semidefinite, or the cost does not see a mode on the stability boundary. Also an entry of `A`, `B`, `C`, `D`, `G`, or `H` that is not finite on a discrete plant, and a cross term `N` on a delayed input (it pairs `x(t)` with a delay state that carries no input cost). `N` on an input with no delay is exact. With `Ts`: An entry of `A`, `B`, `C`, `D`, `G`, or `H` is not finite. |
| `bad_output_lists` | An option lists an output out of range or twice, an `IntegralAction` or a disturbance model lists one that the `TrackedOutputs` does not, both list the same one, or an `IntegralAction` lists every tracked output in another order than that of `y_ref`. |
| `not_stabilizable` | `(A, B)` is not stabilizable, the loop `A − B·K` of a `Gain`, integrators included, is not Schur stable (Hurwitz for the continuous gain), or the error dynamics `(I − M·C)·A` of an `ObserverGain` are not Schur stable. |
| `not_converged` | The Riccati solve or a target's least-squares solve does not converge. With `Ts`: The model overflows within one sample period. |
| `singular` | `R + BᵀSB` is not positive definite (the discrete LQ gain), the target's steady state is not unique (`NZ = NU`), or none holds every `y_ref` (`NZ < NU`). Also a rank-deficient `B` under `Poles`, and a rank-deficient `C` under `ObserverPoles`. |
| `not_detectable` | The readings do not detect the disturbance model's augmented states, with a `KalmanNoise`. |
| `not_placeable` | `Poles` on a mode the input does not reach, or a complex pole without its conjugate. `JordanPoles` that ask for more blocks at a pole than inputs, or a structure the plant does not admit. `ObserverPoles` whose placement fails, as it does when the readings do not detect a disturbance model's states. |
| `invalid_parameter` | An entry of `Poles`, `ObserverPoles`, a `Gain`, or an `ObserverGain` that is not finite. `JordanPoles` or `ObserverJordanPoles` whose blocks do not add up to the poles placed, whose `.objective_weight` is outside `[0, 1]`, or whose weight is below 1 with the objective `Separated`, which has no search to weight. A limit that is not a box. A `Handover::fade_time` that is not finite and positive. An operating point with an entry that is not finite. |
| `invalid_sample_time` | An option that needs a sampled model, on a continuous plant without `Ts`. With `Ts`: `sys` is already discrete, or `Ts` is not finite and positive. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The law would hold `x_op` with `u_op`, where the model moves. |
| `output_offset` | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. The law, about no point, would take that offset for a deviation. |

## Algorithm

The LQ gain solves the algebraic Riccati equation on the law's model: the plant, then the delay states of an `InputDelay`, then the integrators. Poles are placed through their eigenvectors. With several inputs the eigenvectors are turned apart, which lowers the condition number of the eigenvector matrix, and so how far the poles move when the plant differs from the model. A pole repeated more times than there are inputs takes Jordan chains. Clustered poles on one input take Ackermann's formula. A `Gain` is checked as `design::observer` checks an `ObserverGain`: its entries, then the eigenvalues of the loop it closes on the law's model.

With a disturbance model, the filter's model is

$$
x_{k+1} = A x_k + B u_k + B_d d_k,\qquad d_{k+1} = d_k,\qquad y_k = C x_k + C_d d_k + D u_k ,
$$

and the steady-state target solves

$$
\begin{bmatrix} A-I & B \\ C_z & D_z \end{bmatrix}
   \begin{bmatrix} x_t \\ u_t \end{bmatrix}
   =
   \begin{bmatrix} -B_d\hat d \\ y_{\mathrm{ref}} - C_{d,z}\hat d \end{bmatrix},
$$

so the law is $u = u_t - K(\hat x - x_t)$, with the same gain as without the disturbance model.

## Compare with MATLAB®

Compare with MATLAB®'s `lqr(sys, Q, R, N)`, `lqi`, `lqg(sys, QXU, QWV)`, and `lqgtrack` (the `matlab::` aliases), `place(A, B, p)` and `acker`, and `reg(sys, K, L)` or `lqgreg(kest, K)` for a `K` of any origin. The offset-free LQG has no MATLAB® equivalent.

Compare with MATLAB®'s `lqrd(sys, Q, R, Ts)` (`matlab::lqrd`), `place(A, B, exp(p·Ts))` on `c2d(sys, Ts)`, and `lqgreg(kest, K)` on `c2d(sys, Ts)`.

## References

- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Offset-free reference tracking with model predictive control" (Maeder, Borrelli & Morari, 2009), Automatica 45(9)

## Examples

cart_pole

Cart-pole LQG — the nonlinear model, its linearization and design at compile time, and the law the firmware deploys

heater_lqg

Heater with dead time — an LQG with a disturbance model, the dead time held as one delay state, in few lines

lqi

Position LQI with a force limit — the plant, the cost, and the design that the firmware and the SIL share

pendulum

Pendulum LQR — the model, the design at any angle the pendulum can be held at, and the law the firmware deploys

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque

workflow_end_to_end

Linearize → LQGI → deploy, end to end — the nonlinear model, its LQGI design at compile time, and the law the firmware deploys

# Options

Trailing options accepted by design functions, grouped by category. Options may appear in any order, with at most one option of each kind.

## Limits

Bounds on actuator commands and slew rates, outputs, states, disturbances, operating points, parameters, and inner-state demand.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ActuatorLimits` | Bounds the command u, per input. | `adrc`, `esc`, `esc_mppt`, `lag`, `lead`, `lead_lag`, `lead_lag_direct`, `mpc`, `pid`, `pr`, `relay_test`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `ActuatorRateLimits` | Bounds how fast the command moves, per input, in the input's units per second. | `adrc`, `lag`, `lead`, `lead_lag`, `lead_lag_direct`, `mpc`, `pid`, `pr`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `OutputLimits` | Bounds the listed plant outputs over the whole prediction horizon, soft by default. | `mpc` |
| `StateLimits` | Bounds the listed states over an MPC's horizon or an MHE's window, soft by default. | `mhe`, `mpc` |
| `DisturbanceLimits` | Bounds the disturbance estimate d̂, per disturbance state, in d's units. | `classical_dob`, `dob`, `mhe`, `mpc`, `state_feedback` |
| `OperatingPointLimits` | Bounds an extremum-seeking controller's operating point û. | `esc`, `esc_mppt` |
| `ParameterLimits` | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update. | `first_order_plant_estimator`, `rls` |
| `DemandLimit` | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade. | `state_feedback` |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz. | `pll`, `sogi_fll` |

## Reference and handover

Reference tracking (integral action, tracked outputs, setpoint weights) and bumpless handover after `track()`.

| Option | What it is | Taken by |
| --- | --- | --- |
| `IntegralAction` | Adds integral action on `y_ref` − y, with its own cost, limits, and anti-windup. | `state_feedback` |
| `TrackedOutputs` | Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers. | `close_loop`, `mpc`, `output_inverse`, `state_feedback`, `trim` |
| `SetpointWeights` | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y). | `pid`, `smith_predictor` |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. | `state_feedback` |

## Disturbances

Unmeasured disturbance models estimated by the filter, and measured disturbances fed forward directly.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDisturbance` | Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D). | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `OutputDisturbance` | Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I). | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `PlantDisturbance` | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `CustomDisturbance` | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements). | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `MeasuredDisturbance` | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |

## Estimators

Estimator gain selection (noise, poles, or direct gain), initial estimates, innovation deadbands, and MHE arrival-cost propagation.

| Option | What it is | Taken by |
| --- | --- | --- |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `ObserverPoles` | Places a filter's error poles, in place of a `KalmanNoise`'s Kalman gain. | `mpc`, `observer`, `state_feedback` |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective. | `mpc`, `observer`, `state_feedback` |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles. | `mpc`, `observer`, `state_feedback` |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter. | `encoder_tracker`, `first_order_plant_estimator`, `rls` |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold. | `dob` |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. | `mhe` |

## Delays

Input and measurement delays modeled directly in the sampled design.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDelay` | Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts). | `close_loop`, `kalman`, `mhe`, `mpc`, `observer`, `output_inverse`, `smith_predictor`, `state_feedback`, `state_feedforward` |
| `OutputDelay` | Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ). | `close_loop`, `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |

## Closed inner loops

Inner-loop reference channels driven by the outer command, plant outputs read by the outer law, and multi-rate tick ratios.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`. | `close_loop` |
| `MeasuredOutputs` | Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}`. | `close_loop` |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`. | `close_loop` |

## MPC

Terminal cost, maximal invariant terminal set, and QP iteration budget.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DareCost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). | `mpc` |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows. | `mpc` |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. | `mpc` |
| `QPIterations` | Caps the number of QP solver iterations per tick. | `mhe`, `mpc` |

## PID and PR

Derivative filtering, anti-windup tracking and limits, and harmonic resonators for PR control.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s). | `pid`, `smith_predictor` |
| `AntiWindup` | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them. | `pid`, `pr`, `smith_predictor` |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`. | `pr` |

## Operating point and trim

Operating point for linearization or trim, finite-difference step size, equilibrium tolerance, and trim constraints.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OperatingPoint` | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about. | `kalman`, `linearize`, `mhe`, `mpc`, `observer`, `output_inverse`, `relay_test`, `state_feedback`, `state_feedforward`, `trim` |
| `JacobianStep` | Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(\|pᵢ\|, 1). | `linearize`, `trim` |
| `RestTolerance` | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target. | `linearize`, `trim` |
| `FixedStates` | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}`. | `trim` |
| `FixedInputs` | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}`. | `trim` |
| `StateDerivative` | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0). | `trim` |

## Experiments

Limit-cycle detection settings and timeout for relay-feedback experiments.

| Option | What it is | Taken by |
| --- | --- | --- |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled. | `relay_test` |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing. | `relay_test` |

## Encoders

Sub-count position interpolation for the encoder tracker.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InterpolatePosition` | Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the speed. | `encoder_tracker` |

## PLL inputs

Input configuration for a PLL: balanced three-phase, single-phase, or unbalanced positive-sequence extraction.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c]. | `pll` |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis. | `pll` |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input. | `pll` |

## Complementary filters

Select between 3D orientation estimation and scalar measurement-plus-rate blending.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope. | `complementary` |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope. | `complementary` |

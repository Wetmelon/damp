# Options

Trailing options accepted by design functions, grouped by category. Options may appear in any order, with at most one option of each kind.

## Limits

Bounds on the command and its slew rate, an MPC's constraints on outputs and states, bounds on an estimate (a disturbance, an operating point, parameters, a frequency), and caps on what an LQ gain asks of one state.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ActuatorLimits` | Bounds the command u, per input. | `adrc`, `esc`, `esc_mppt`, `lag`, `lead`, `lead_lag`, `mpc`, `pid`, `pr`, `relay_test`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. | `adrc`, `lag`, `lead`, `lead_lag`, `mpc`, `pid`, `pr`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `OutputLimits` | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default. | `mpc` |
| `StateLimits` | Constrains the listed states over an MPC's horizon or an MHE's window, as soft constraints by default. | `mhe`, `mpc` |
| `DisturbanceLimits` | Bounds the disturbance estimate d̂, per disturbance state, in d's units. | `dob`, `innovation_dob`, `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `OperatingPointLimits` | Bounds an extremum-seeking controller's operating point û. | `esc`, `esc_mppt` |
| `ParameterLimits` | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update. | `first_order_plant_estimator`, `rls` |
| `DemandLimit` | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade. | `state_feedback` |
| `DemandLimits` | Nests several caps on what an LQ gain's terms ask of one state: each clamps the share of its own terms, and the clamped share feeds the cap around it. | `state_feedback` |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz. | `pll`, `sogi_fll` |

## Reference and handover

What a law holds at its reference (integral action, tracked outputs, a PID's setpoint weights), and the bumpless return after `track()`.

| Option | What it is | Taken by |
| --- | --- | --- |
| `IntegralAction` | Adds an integrator on each tracked output's error, with its own cost, limits, and anti-windup. | `state_feedback` |
| `TrackedOutputs` | Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers. | `mpc`, `output_inverse`, `state_feedback`, `trim` |
| `SetpointWeights` | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y). | `pid`, `smith_predictor` |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. | `lag`, `lead`, `lead_lag`, `pid`, `pr`, `state_feedback` |

## Disturbances

Models of an unmeasured disturbance that a filter estimates, one of four per design, and a measured disturbance fed forward.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDisturbance` | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `OutputDisturbance` | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `PlantDisturbance` | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `CustomDisturbance` | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements). | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `MeasuredDisturbance` | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |

## Estimators

A filter's gain, one of a noise, error poles, or a gain you give, an estimator's start and a Kalman filter's starting covariance, a DOB's deadband, and an MHE's arrival weight.

| Option | What it is | Taken by |
| --- | --- | --- |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts. | `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `ObserverPoles` | Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain. | `mpc`, `observer`, `state_feedback` |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective. | `mpc`, `observer`, `state_feedback` |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles. | `mpc`, `observer`, `state_feedback` |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter. | `encoder_tracker`, `first_order_plant_estimator`, `kalman`, `mhe`, `mpc`, `observer`, `rls`, `state_feedback` |
| `InitialCovariance` | Starts the recursive Kalman filter from the error covariance given. | `kalman`, `observer` |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold. | `innovation_dob` |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. | `mhe` |

## Delays

The time from a reading to its command reaching the plant, and the age of a late reading, modeled in the sampled design.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDelay` | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input. | `close_loop`, `kalman`, `lag`, `lead`, `lead_lag`, `mhe`, `mpc`, `observer`, `output_inverse`, `pid`, `smith_predictor`, `state_feedback`, `state_feedforward`, `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `OutputDelay` | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output. | `close_loop`, `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |

## Closed inner loops

In a cascade: the inner references the outer command drives, the plant outputs each law reads, and the inner ticks per outer tick.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`. | `close_loop` |
| `InnerOutputs` | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`. | `close_loop` |
| `OuterOutputs` | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`. | `close_loop` |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`. | `close_loop` |

## MPC terminal set and solver

How an MPC's horizon ends, one of the DARE cost, a terminal set, or an output weight, and the QP's iteration cap.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DareCost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). | `mpc` |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows. | `mpc` |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. | `mpc` |
| `QPIterations` | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time. | `mhe`, `mpc` |

## PID and PR

Derivative filtering, anti-windup tracking and limits, and harmonic resonators for PR control.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s). | `pid`, `smith_predictor` |
| `AntiWindup` | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them. | `pid`, `pr`, `smith_predictor` |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`. | `pr` |

## Repetitive control

The robustness filter that bounds what a repetitive controller learns above its harmonics.

| Option | What it is | Taken by |
| --- | --- | --- |
| `BinomialFilter` | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics. | `repetitive` |

## Operating point and trim

Operating point for linearization or trim, finite-difference step size, equilibrium tolerance, and trim constraints.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OperatingPoint` | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about. | `kalman`, `linearize`, `mhe`, `mpc`, `observer`, `output_inverse`, `pid`, `relay_test`, `smith_predictor`, `state_feedback`, `state_feedforward`, `trim`, `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `JacobianStep` | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian. | `linearize`, `trim` |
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

What a PLL locks to, one of a balanced three-phase input, a single phase, or an unbalanced input's positive sequence.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c]. | `pll` |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis. | `pll` |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input. | `pll` |

## Attitude filters

What a complementary filter estimates, an orientation or one scalar, and the navigation frame, NED or ENU, of the complementary, Madgwick, and Mahony filters.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope. | `complementary` |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope. | `complementary` |
| `ReferenceFrame` | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU. | `complementary`, `madgwick`, `mahony` |

## Simulation options

How often a sampled simulation logs, and how late its ticks run.

| Option | What it is | Taken by |
| --- | --- | --- |
| `LogStride` | Records every n-th integration step of a sampled simulation, and the last of each control period. | `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `TickJitter` | Fires each tick of a sampled simulation late, by a seeded random time up to a peak. | `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |

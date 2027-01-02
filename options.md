# Options

Trailing options accepted by design functions, grouped by category. Options may appear in any order, with at most one option of each kind.

## Limits

Limits on the command, on how fast it moves, and on the integral, on a plant's outputs and states, and on what an estimator or a PLL may estimate.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ActuatorLimits` | Bounds the command u, per input. | `actuator_map`, `adrc`, `augment`, `control_allocation`, `esc`, `esc_mppt`, `feedforward`, `lag`, `lead`, `lead_lag`, `mpc`, `nmpc`, `pid`, `pr`, `relay_test`, `series`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `ActuatorRateLimits` | Bounds how fast the command moves, its slew rate, per input, in the input's units per second. | `actuator_map`, `adrc`, `augment`, `feedforward`, `lag`, `lead`, `lead_lag`, `mpc`, `nmpc`, `pid`, `pr`, `series`, `smc`, `smith_predictor`, `state_feedback`, `stsmc` |
| `IntegralLimits` | Bounds the integral's own share of the command, per input, in the command's units. | `pid`, `pr`, `smith_predictor`, `state_feedback` |
| `OutputLimits` | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default. | `mpc` |
| `StateLimits` | Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law. | `mhe`, `mpc`, `nmpc`, `state_feedback` |
| `CoupledLimits` | Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle. | `mpc` |
| `DisturbanceLimits` | Bounds the disturbance estimate d̂, per disturbance state, in d's units. | `adrc`, `dob`, `innovation_dob`, `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `OptimumLimits` | Bounds an extremum-seeking controller's estimate û of the optimum. | `esc`, `esc_mppt` |
| `ParameterLimits` | Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update. | `first_order_plant_estimator`, `parameter_estimator`, `rls` |
| `FrequencyLimits` | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz. | `pll`, `sogi_fll` |

## Actuators

The gain curve and the dead zone of an actuator, which the controller then compensates.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ActuatorCurve` | Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands. | `actuator_map` |
| `DeadZone` | Gives the edges of an actuator's dead zone, the commands around 0 that do not move it. | `actuator_map` |

## Reference and handover

How a controller follows its reference: integral action, the outputs that follow it, and a PID's setpoint weights, and how it takes over without a bump.

| Option | What it is | Taken by |
| --- | --- | --- |
| `IntegralAction` | Adds an integrator on each tracked output's error, with its own cost. | `state_feedback` |
| `TrackedOutputs` | Makes a controller follow a reference `y_ref` without integral action, or picks which outputs follow it. | `mpc`, `output_inverse`, `state_feedback`, `trim` |
| `SetpointWeights` | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward. | `pid`, `smith_predictor`, `state_feedback` |
| `Handover` | Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`. | `adrc`, `lag`, `lead`, `lead_lag`, `pid`, `pr`, `smith_predictor`, `state_feedback` |

## Disturbances

A disturbance you do not measure, which the controller estimates and cancels, and one you do measure, which it feeds forward.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDisturbance` | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking. | `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `OutputDisturbance` | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings. | `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `PlantDisturbance` | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H. | `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `CustomDisturbance` | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements). | `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `MeasuredDisturbance` | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick. | `adrc`, `kalman`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `DisturbancePreview` | Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load. | `mpc` |

## Delays and filters in the loop

The delay from a reading to the command at the plant, a reading that arrives late, and a filter on the reading, all taken into account by the design.

| Option | What it is | Taken by |
| --- | --- | --- |
| `InputDelay` | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input. | `adrc`, `close_loop`, `kalman`, `lag`, `lead`, `lead_lag`, `loop_margins`, `mhe`, `mpc`, `observer`, `output_inverse`, `pid`, `smith_predictor`, `state_feedback`, `state_feedforward`, `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `OutputDelay` | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output. | `adrc`, `close_loop`, `kalman`, `loop_margins`, `mhe`, `mpc`, `observer`, `state_feedback` |
| `MeasurementFilter` | Puts the filter that runs on the reading in the loop the design tunes and checks. | `lag`, `lead`, `lead_lag`, `loop_margins`, `pid`, `smith_predictor` |

## Margins

The least margins a loop must have, and how much faster an inner loop must be than its outer one. A design that misses them fails.

| Option | What it is | Taken by |
| --- | --- | --- |
| `Require` | Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`. | `adrc`, `lag`, `lead`, `lead_lag`, `mpc`, `pid`, `smith_predictor`, `state_feedback` |
| `Separation` | Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop. | `cascade` |

## Closed inner loops

How two loops of a cascade connect: which references the outer loop drives, which outputs each loop reads, and how often each runs.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DrivenReferences` | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`. | `cascade`, `close_loop` |
| `InnerOutputs` | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`. | `close_loop` |
| `OuterOutputs` | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`. | `close_loop` |
| `InnerTicks` | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`. | `cascade`, `close_loop` |

## Operating point and trim

Operating point for linearization or trim, finite-difference step size, equilibrium tolerance, and trim constraints.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OperatingPoint` | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about. | `adrc`, `kalman`, `lag`, `lead`, `lead_lag`, `linearize`, `mhe`, `mpc`, `nmpc`, `observer`, `output_inverse`, `pid`, `pr`, `relay_test`, `smc`, `smith_predictor`, `state_feedback`, `state_feedforward`, `stsmc`, `trim`, `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `JacobianStep` | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian. | `linearize`, `trim` |
| `RestTolerance` | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target. | `linearize`, `nmpc`, `trim` |
| `FixedStates` | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}`. | `trim` |
| `FixedInputs` | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}`. | `trim` |
| `StateDerivative` | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0). | `trim` |

## Single-loop control

A PID's derivative filter, anti-windup tracking and limits, the harmonic resonators of PR control, and the robustness filter of a repetitive controller.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DerivativeFilter` | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s). | `pid`, `smith_predictor` |
| `AntiWindup` | Sets how fast a law's integral term unwinds after a clamp. | `pid`, `pr`, `smith_predictor`, `state_feedback` |
| `Harmonics` | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}`. | `pr` |
| `BinomialFilter` | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics. | `repetitive` |

## Model predictive control

How an MPC's horizon ends, one of the DARE cost, a terminal set, or an output weight, the periods each planned move is held, the inputs that take integer values, and the QP's iteration cap.

| Option | What it is | Taken by |
| --- | --- | --- |
| `DARECost` | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default). | `mpc` |
| `InvariantSet` | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows. | `mpc` |
| `TerminalCost` | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it. | `mpc` |
| `SlackWeight` | Prices the violation of an MPC's soft limits against the rest of its cost. | `mpc` |
| `HoldSteps` | Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon. | `mpc` |
| `IntegerInputs` | Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque. | `mpc` |
| `QPIterations` | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time. | `control_allocation`, `mhe`, `mpc`, `nmpc` |

## Adaptive control

The margin past which a table of MPCs switches, and how fast an estimated parameter may drift.

| Option | What it is | Taken by |
| --- | --- | --- |
| `SwitchHysteresis` | Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary. | `schedule` |
| `ParameterWalk` | Says how fast each estimated parameter may drift, as the density of a random walk. | `parameter_estimator` |

## Overactuated systems

Which axis gives way first when a machine's actuators run out, and how much of the work each of them takes.

| Option | What it is | Taken by |
| --- | --- | --- |
| `AllocationCost` | Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes. | `control_allocation` |

## Kalman filters and observers

A filter's gain, one of a noise, error poles, or a gain you give, an estimator's start and a Kalman filter's starting covariance, a DOB's deadband, an MHE's arrival weight, and an encoder tracker's position between counts.

| Option | What it is | Taken by |
| --- | --- | --- |
| `KalmanNoise` | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts. | `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `state_feedback` |
| `ObserverPoles` | Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain. | `mpc`, `observer`, `state_feedback` |
| `ObserverJordanPoles` | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective. | `mpc`, `observer`, `state_feedback` |
| `ObserverGain` | Gives a filter's innovation gain M directly, in place of a noise or poles. | `mpc`, `observer`, `state_feedback` |
| `InitialEstimate` | Starts a recursive estimator from the estimate given, one entry per state or parameter. | `adrc`, `encoder_tracker`, `first_order_plant_estimator`, `kalman`, `mhe`, `mpc`, `observer`, `parameter_estimator`, `rls`, `state_feedback`, `ExtendedKalmanFilter`, `FixedGainObserver`, `KalmanFilter`, `UnscentedKalmanFilter` |
| `InitialCovariance` | Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given. | `kalman`, `mhe`, `observer`, `parameter_estimator`, `ErrorStateKalmanFilter`, `ExtendedKalmanFilter`, `KalmanFilter`, `UnscentedKalmanFilter` |
| `SigmaPoints` | Sets where an `UnscentedKalmanFilter`'s sigma points lie, and how they are weighted. | `UnscentedKalmanFilter` |
| `InnovationGate` | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold. | `mhe`, `mpc`, `state_feedback` |
| `InnovationDeadband` | Makes a disturbance observer ignore an innovation smaller than the threshold. | `innovation_dob` |
| `RecursiveArrival` | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹. | `mhe` |
| `InterpolatePosition` | Makes an encoder tracker's `position()` return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity. | `encoder_tracker` |

## Attitude and navigation

What a complementary filter estimates, an orientation or one scalar, and the navigation frame, NED or ENU, of the complementary, Madgwick, and Mahony filters.

| Option | What it is | Taken by |
| --- | --- | --- |
| `OrientationEstimate` | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope. | `complementary` |
| `ScalarEstimate` | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope. | `complementary` |
| `ReferenceFrame` | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU. | `complementary`, `madgwick`, `mahony` |

## PLLs and tones

What a PLL locks to, one of a balanced three-phase input, a single phase, or an unbalanced input's positive sequence.

| Option | What it is | Taken by |
| --- | --- | --- |
| `ThreePhase` | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c]. | `pll` |
| `SinglePhase` | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis. | `pll` |
| `PositiveSequence` | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input. | `pll` |

## System identification

Limit-cycle detection settings and timeout for relay-feedback experiments.

| Option | What it is | Taken by |
| --- | --- | --- |
| `LimitCycle` | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled. | `relay_test` |
| `Timeout` | Sets the maximum duration a relay-feedback experiment may run before failing. | `relay_test` |

## Trajectories

The limits a move keeps in the least time, along a path the joints' too, or the times it passes its points at, the speeds at the ends of a path, and an extra limit on the snap.

| Option | What it is | Taken by |
| --- | --- | --- |
| `VelocityLimit` | Limits the velocity of a move, \|v\| ≤ max. | `cartesian_move`, `trajectory`, `JerkLimitedAxis` |
| `AccelerationLimit` | Limits the acceleration of a move, \|a\| ≤ max, where it speeds up, and where it slows down unless a `DecelerationLimit` is there. | `cartesian_move`, `trajectory`, `JerkLimitedAxis` |
| `DecelerationLimit` | Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up. | `cartesian_move`, `trajectory`, `JerkLimitedAxis` |
| `JerkLimit` | Limits the jerk of a move, \|j\| ≤ max, which makes it an S-curve. | `cartesian_move`, `trajectory`, `JerkLimitedAxis` |
| `JointLimits` | Limits the velocity and the acceleration of each joint that moves a tool along a path. | `cartesian_move`, `topp` |
| `Times` | Sets when a move passes each of its Waypoints and arrives at its end, in place of limits. | `trajectory` |
| `Waypoints` | Lists the points that a move goes through between its two ends. | `trajectory` |
| `CornerRadius` | Rounds the corners of a move through Waypoints, so that it passes them without a stop. | `trajectory` |
| `PathSpeeds` | Sets the tool's speed along the path at each end of a `design::topp` move, at rest where left out. | `topp` |
| `SnapLimit` | Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps. | `trajectory` |

## Robot kinematics

An attitude filter on one link of an arm, and how the IMUs sit on their links.

| Option | What it is | Taken by |
| --- | --- | --- |
| `LinkAttitude` | Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns. | `serial_arm_pose` |
| `LinkLevels` | Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor. | `serial_arm_pose` |
| `IMUMounts` | Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it. | `serial_arm_pose` |

## Analysis and simulation

How often a sampled simulation logs, and how late its ticks run.

| Option | What it is | Taken by |
| --- | --- | --- |
| `LogStride` | Records every n-th integration step of a sampled simulation, and the last of each control period. | `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |
| `TickJitter` | Fires each tick of a sampled simulation late, by a seeded random time up to a peak. | `sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti` |

# API at a glance

Every design function, and the calls you make while the controller runs, on one page.

## The shape

A controller, an estimator, or a filter takes three steps: design it, deploy it, and call it every sample.

```cpp
constexpr double     kTs = 0.01; // [s]
constexpr StateSpace plant{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

// 1. Design it, in the compiler
static constexpr auto kLqi = design::state_feedback(plant, kTs, // the plant and the sample time
    design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1},            // the spec
    design::IntegralAction{.Q = 80.0},                          // the options
    design::ActuatorLimits{.lower = -1.2, .upper = 1.2});

// 2. Deploy it: in float, with its gains in flash
static constinit Law<kLqi, float> lqi;

// 3. Call it every kTs, from a timer interrupt: u = lqi.step(y_ref, x);
```

- The plant comes first: a `StateSpace`, or your own equations through `design::linearize`. A PID also takes a `TransferFunction` or a step test's `FOPDT`, and some designs take no plant.

- `Ts` is the sample time in seconds. Give it with a continuous plant, and the design samples the plant, the cost, and the noise itself. A call with `[Ts,]` in brackets also takes a plant you have sampled, without it.

- The spec says what you want: a cost, poles, a tuning rule, a noise, or gains you already have.

- The options, `opts...`, are everything else, such as limits, integral action, and delays. Give them in any order, one of each kind at most. One that the design doesn't take is a compile error that names the designs that do. Each design's page lists the ones it takes, and Options has them all.

## Design functions

These are in `damp::design`, and the runtimes, the objects you call every sample, are in `damp`. They come with `damp/control.hpp`, all but the trajectories and the robot kinematics: those come with `damp/motion_pack.hpp`, and their runtimes are in `damp::trajectory` and `damp::kinematics`.

- `state_feedback` designs every LQ controller. On its own it is an LQR, with an `IntegralAction` an LQI, with a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`) an LQG, and with both an LQGI.

- The extended and the unscented Kalman filters have no design function. Build one from its model: `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, opts...};`.

### LTI models

Functions: `pade_delay_1st`, `pade_delay_2nd`.

### Nonlinear models

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `trim(dynamics, output, opts...)` `trim(dynamics, opts...)` | Finds the state and input at which a nonlinear model rests, as an operating point to linearize it about. | `TrimResult` |
| `linearize(dynamics, output, opts...)` `linearize(dynamics, opts...)` | Linearizes a nonlinear model about an operating point, to give a design its linear plant. | `LinearizationResult` |

### Model checks and reduction

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `minreal(state_space, tol)` `minreal(zpk, tol)` | Reduces a model to a minimal realization, without the modes that its inputs cannot move or its outputs do not show. | `MinimalRealizationResult` or `MinimalZPKResult` |
| `balanced_reduction<NR>(sys, method)` | Reduces a stable model to `NR` states, the ones that carry the most from input to output. | `BalancedReductionResult` |
| `eliminate_states<Elim>(sys, method)` | Eliminates chosen states of a model, such as a motor's fast electrical pole, and keeps the others physical. | The reduced model, a `StateSpace` in an optional. |

More functions: `balanced_realization`, `hankel_singular_values`.

### Single-loop control

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `pid(fopdt, Ts, rule, opts...)` `pid(ultimate, Ts, rule, opts...)` `pid(response, Ts, rule, opts...)` `pid(plant, [Ts,] rule, opts...)` `pid(tf, Ts, rule, opts...)` `pid(parallel, Ts, opts...)` `pid(standard, Ts, opts...)` | `FOPDT` `rule`: `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles` `Ultimate` `Parallel` `Standard` | `PIDController` |
| `pr(spec, Ts, opts...)` | `PRSpec` | `PRController` |
| `lead(spec, Ts, opts...)` `lead(plant, [Ts,] spec, opts...)` | `LeadSpec` | `LeadLagController` |
| `lag(spec, Ts, opts...)` `lag(plant, [Ts,] spec, opts...)` | `LagSpec` | `LeadLagController` |
| `lead_lag(spec, Ts, opts...)` `lead_lag(plant, [Ts,] spec, opts...)` `lead_lag(gains, Ts, opts...)` | `spec`: `LeadLagSpec` `gains`: `LeadLagGains` | `LeadLagController` |
| `adrc<NX>(spec, Ts, opts...)` `adrc(plant, Ts, spec, opts...)` | `ADRCSpec` | `StateFeedback` |
| `smith_predictor(model, Ts, delay, primary, opts...)` `smith_predictor(model, Ts, delay)` | `model`: `FOPDT` `delay`: `InputDelay` `primary`: `SIMC`, `Parallel`, or `Standard` | `SmithPredictor` |
| `repetitive(spec, Ts, opts...)` | `RepetitiveSpec` | `RepetitiveController` |

More functions: `damping_ratio_from_overshoot_percent`, `phase_margin_from_damping_ratio`.

### State feedback

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `state_feedback(sys, [Ts,] spec, opts...)` | `LQRCost`, `Poles`, `JordanPoles`, `Gain`, or `BrysonWeights` | `StateFeedback` |
| `state_feedforward(sys, [Ts,] opts...)` | Computes the feedforward input for a state reference by inverting the model. | `StateFeedforward` |
| `output_inverse<NP>(sys, [Ts,] opts...)` | Computes a stable inverse of a model, which gives the state and the input that make its outputs follow a reference. | `OutputInverse` |

### Model predictive control

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `mpc<NP, NC>(sys, [Ts,] cost, opts...)` | `MPCCost` or `BrysonWeights` | `MPC` |
| `nmpc<NP>(model, Ts, cost, opts...)` | `LQRCost` or `BrysonWeights` | `NMPC` |
| `explicit_mpc<NR_max, NF_max>(result, range)` | `ExplicitRange` | `MPC` |

QP solvers: `solve_qp`, `solve_qp_admm`, `solve_qp_interior_point`, `solve_miqp`.

More functions: `suggest_mpc_horizon`, `maximal_invariant_set`.

### Cascade control

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `cascade(outer, inner, opts...)` | Runs an outer law around an inner one, each of any kind and of any number of inputs and outputs, as one law. | `Cascade` |
| `close_loop(plant, inner, opts...)` | Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design. | `ClosedLoopModel` |
| `prefilter(law, filter)` | Puts a filter on a law's reference, so that a step of the setpoint reaches the law smoothed. | `Prefilter` |
| `series(law, filter, opts...)` | Puts a filter on a law's command, ahead of the actuator's limits, and keeps the law from winding up behind both. | `Series` |
| `augment(law, rest...)` | Adds terms that run beside a law to its command, u = u_fb(r, y) + Σ uᵢ, and clamps the sum. | `Sum` |
| `feedforward(law, ff, opts...)` | Adds a feedforward of the reference to a law's command, u = F(r) + u_fb(r, y), and clamps the sum, so that a step of the reference moves the actuator at once and the law corrects what is left. | `Sum` |
| `actuator_map(law, opts...)` | Puts the inverse of an actuator's dead zone, of its curve, or of both after a law. | `ActuatorMap` |
| `per_channel(parts...)` | Lists a filter, an actuator curve, or a dead zone for each channel of a controller with several commands or references. | `PerChannel` |

### Adaptive control

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `schedule(points, design_fn, opts...)` | Designs a gain schedule: one design at each of several values of a variable you measure, such as a motor's speed, with the gains interpolated between them as it moves. | `Scheduled` |
| `adaptive(plant, design_at)` | Makes a controller that you can design again while it runs, for a plant that changes. | `Adaptive` |
| `parameter_estimator(model, nominal, Ts, noise, opts...)` | `KalmanNoise` | `PlantParameterEstimator` |
| `first_order_plant_estimator(spec, Ts, opts...)` | `FirstOrderPlantEstimatorSpec` | `FirstOrderPlantEstimator` |
| `parameter_drift_monitor(spec, Ts)` | `ParameterDriftMonitorSpec` | `ParameterDriftMonitor` |

### Stability margins

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `loop_margins(plant, res, opts...)` `loop_margins(model, res, opts...)` | Computes the gain, phase, and delay margins of a controller on its plant, and how sensitive the loop is to an error in the model. | `LoopMarginsResult` |

### Nonlinear control

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `smc(gains, Ts, opts...)` | `SMCGains` | `SMCController` |
| `stsmc(spec, Ts, opts...)` `stsmc(gains, Ts, opts...)` | `spec`: `STSMCSpec` `gains`: `STSMCGains` | `STSMCController` |
| `esc(spec, Ts, opts...)` | `ESCSpec` | `ExtremumSeekingController` |

More functions: `esc_mppt`.

### Overactuated systems

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `control_allocation(effectiveness, opts...)` | Designs the step after a law on a machine with more actuators than motions to control, such as a stage on eight linear motors, a multirotor, or a vehicle with a motor on each wheel. | `ControlAllocation` |

### Kalman filters and observers

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `kalman(sys, [Ts,] noise, opts...)` | `KalmanNoise` | `FixedGainObserver` or `KalmanFilter` |
| `observer(sys, [Ts,] spec, opts...)` | `KalmanNoise`, `ObserverPoles`, `ObserverJordanPoles`, or `ObserverGain` | `FixedGainObserver` or `KalmanFilter` |
| `mhe<NH>(plant, [Ts,] noise, opts...)` | `KalmanNoise` | `MHE` |
| `eso<NX>(spec, Ts)` `eso(plant, Ts, spec)` | `ESOSpec` | `ESO` |
| `dob(sys, [Ts,] spec, opts...)` | `DOBSpec` | `DOB` |
| `innovation_dob(spec, Ts, opts...)` | `InnovationDOBSpec` | `InnovationDOB` |
| `encoder_tracker(spec, Ts, opts...)` | `EncoderTrackerSpec` | `EncoderTracker` |
| `exact_differentiator(spec, Ts)` | `ExactDifferentiatorSpec` | `ExactDifferentiator` |

### Attitude and navigation

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `complementary(spec, opts...)` | `ComplementarySpec` | `ComplementaryFilter` |
| `mahony(gains, opts...)` | `MahonyGains` | `MahonyFilter` |
| `madgwick(gains, opts...)` `madgwick(spec, opts...)` | `gains`: `MadgwickGains` `spec`: `MadgwickSpec` | `MadgwickFilter` |
| `eskf_imu(noise)` | `AttitudeNoise` | `ESKFOrientationFilter` or `ErrorStateKalmanFilter` |
| `eskf_marg(noise)` | `AttitudeNoise` | `ESKFOrientationFilter` or `ErrorStateKalmanFilter` |
| `ins_eskf(noise)` | `INSNoise` | `INSNavigator` or `ErrorStateKalmanFilter` |

### First order

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `lowpass_1st(spec[, Ts])` | `CutoffSpec` | `FirstOrderSection` |
| `highpass_1st(spec[, Ts])` | `CutoffSpec` | `FirstOrderSection` |

More functions: `to_coeffs`.

### Biquads and cascades

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `lowpass_2nd(spec[, Ts])` | `SecondOrderSpec` | `Biquad` or `BiquadCascade` |
| `highpass_2nd(spec[, Ts])` | `SecondOrderSpec` | `Biquad` or `BiquadCascade` |
| `notch(spec[, Ts])` | `ResonanceSpec` | `Biquad` or `BiquadCascade` |
| `bandpass(spec[, Ts])` | `ResonanceSpec` | `Biquad` or `BiquadCascade` |
| `lowpass<N>(spec[, Ts])` | `CutoffSpec` | `LowPass` |
| `highpass<N>(spec, Ts)` | `CutoffSpec` | `BiquadCascade` |

More functions: `peaking`, `lowshelf`, `highshelf`, `allpass`, `second_order_sections`.

### FIR and averages

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `fir<MaxTaps>(fir_spec, Ts)` `fir<MaxTaps>(fir_band_spec, Ts)` | `FIRSpec` `FIRBandSpec` | `FIRFilter` |

### PLLs and tones

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `pll(spec, Ts, opts...)` | `PLLSpec` | `PLL`, `ThreePhasePLL`, `DSOGIPLL`, or `SinglePhasePLL` |
| `sogi_fll(spec, Ts, opts...)` | `SOGIFLLSpec` | `SOGIFLL` |

More functions: `sogi`, `mstogi`.

### System identification

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `relay_test(spec, Ts, opts...)` | `RelayTestSpec` | `RelayAutotuner` |
| `fit_fopdt(t, u, y)` | Fits the model $K e^{-Ls}/(\tau s + 1)$ to a step test: the plant at rest, then the input stepped once and held while the output settles. | `FOPDTFitResult` |
| `fit_ring_down(y, Ts)` | Measures how a machine vibrates on its own: a load that swings on a cable, or an arm that shakes after a stop. | `RingDownFitResult` |
| `frequency_response_estimator(table, Ts)` `frequency_response_estimator(tones, Ts)` | `table`: `SteppedSineSpec` `tones`: `MultiSineSpec` | `FrequencyResponseEstimator` |
| `fit_friction(speed, force)` | Fits the Stribeck friction curve of an axis to the forces that hold it at a set of steady speeds. | `FrictionFitResult` |
| `rls<NP>(gains, Ts, opts...)` | `RLSGains` | `RLS` |
| `state_variable_filter(spec, Ts)` | `StateVariableFilterSpec` | `StateVariableFilter` |

More functions: `extract_frf_features`, `extract_modes`, `extract_valleys`, `margins_from_frf`.

### Trajectories

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `trajectory(start, end, opts...)` | `start`: `StartBoundary` `end`: `EndBoundary` | `Trajectory` |
| `cartesian_move<NGrid>(path, ik, length, opts...)` | Plans a tool's move along a path through your inverse kinematics, slowed until every joint is within its limits. | `Trajectory` |
| `topp<NGrid>(path, ik, length, opts...)` | Plans the least-time move of a tool along a path through your inverse kinematics, under each joint's velocity and acceleration limits (TOPP). | `Trajectory` |
| `input_shaper(mode, Ts, shaper)` | `mode`: `FlexibleMode` `shaper`: `ZV`, `ZVD`, `ZVDD`, or `EI` | `InputShaper` |
| `cam_profile(spline)` | Designs a cam table, a follower's position over one cycle of its leader, for CamFollower to run. | `CamFollower` |

More functions: `periodic_spline`, `poly_rise`, `sample_rise_law`.

### Robot kinematics

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `serial_arm(chain)` | `DHChain` | `SerialArm` |
| `arm_spherical_wrist(geometry)` | `SphericalWristGeometry` | `SerialArm` |
| `scara_arm(geometry)` | `SCARAGeometry` | `SerialArm` |
| `five_bar(geometry)` | `FiveBarGeometry` | `FiveBar` |
| `rotary_delta(geometry)` | `RotaryDeltaGeometry` | `RotaryDelta` |
| `linear_delta(geometry)` | `LinearDeltaGeometry` | `LinearDelta` |
| `stewart(geometry)` | `StewartGeometry` | `StewartPlatform` |
| `stewart_symmetric(geometry)` | `SymmetricStewartGeometry` | `StewartPlatform` |
| `serial_arm_pose(chain, noise, opts...)` | `chain`: `DHChain` `noise`: `ArmPoseNoise` | `SerialArmPoseFilter` |

### Test signals

| Call | Spec, or what it does | Runtime, or result |
| --- | --- | --- |
| `step(spec, Ts)` | `StepSpec` | `Step` |
| `step_train(spec, Ts)` | `StepTrainSpec` | `StepTrain` |
| `ramp(spec, Ts)` | `RampSpec` | `Ramp` |
| `impulse(spec, Ts)` | `ImpulseSpec` | `Impulse` |
| `chirp(spec, Ts)` | `ChirpSpec` | `Chirp` |
| `prbs(spec, Ts)` | `PRBSSpec` | `PRBS` |
| `multi_sine(spec, Ts)` | `MultiSineSpec` | `MultiSine` |
| `stepped_sine(spec, Ts)` | `SteppedSineSpec` | `SteppedSine` |

More functions: `schroeder_multi_sine`, `with_schroeder_phases`.

### Embedded toolbox

Functions: `steinhart_hart`, `thermistor_beta`.

## Deploying a design

| Type | Gains and limits | For |
| --- | --- | --- |
| `Law<kRes, float>` | Constants, in flash | A `constexpr` design that stays as it is |
| `Law<kRes, float>::Tunable` | In RAM | Gains and limits that you change while it runs |
| `Law<kRes, float>::Dense` | In RAM, with room for any design of the same size | A design made at startup, or made again while it runs |

- A `constexpr` design that fails does not compile as a `Law`.

- For a design made at startup, check `res.success` before the first tick. `res.status` says what went wrong.

- Nothing throws or stops the program. A controller built from a failed design sends 0, and an MPC holds its input.

## Calls on each sample

| What runs | Call |
| --- | --- |
| A single-loop controller | `u = law.step(r, y)` |
| State feedback or MPC that regulates to 0 | `u = law.step(m)`, where `m` is the measured state, or the readings where the design has a filter |
| State feedback or MPC with a reference | `u = law.step(y_ref, m)` |
| The same, with a disturbance you measure | `u = law.step(y_ref, d, m)` |
| A cascade | `u = law.step(r, m_outer, m_inner)`, at the inner loop's rate |
| A Kalman filter or an observer | `x_hat = kf.step(y, u)`: predicts with `u`, the input applied since the last sample, then updates with the reading `y`, and returns the estimated state |
| The same, where some samples have no reading | `kf.predict(u)` on every sample, `kf.update(y)` when there is a reading, and `x_hat = kf.state()` for the estimate |
| A filter | `y = filter.step(x)` |
| A test signal | `u = signal.step()`, until `signal.done()` |

## Calls now and then

| Call | What it does |
| --- | --- |
| `law.set_limits(opts...)` | Changes the limits you give, as the options that the design took |
| `law.set_gains(res)` | Installs another design, and keeps the limits and the state |
| `law.set_operating_point(op)` | Moves the point that the plant was linearized about |
| `law.back_calculate(u_sat)` | Tells the controller the command that reached the plant, where something after it clamped the command |
| `law.track(u, …)` | Takes the place of `step` while something else drives the plant, such as an operator, so that the controller takes over without a bump |
| `law.reset()` | Returns to the start |
| `law.valid()` | Says whether it has a design to run |

The `set_…` calls are on a `::Tunable` and a `::Dense`, and an MPC has its `set_limits` on a plain `Law` too. One that is refused returns `false` and changes nothing. The Guide has the limits that each controller takes, and what it does when one is active.

## Units

| Quantity | Unit | Fields |
| --- | --- | --- |
| A frequency | Hz | `frequency`, `cutoff`, `center` |
| A loop's or an observer's speed | rad/s | `bandwidth`, `crossover`, `omega_n` |
| A phase | degrees | `phase_margin`, `phase_boost` |
| An angle | radians | A joint's, an orientation's |
| A time | seconds | `Ts`, `tau`, a delay |
| A rate limit | units of `u` per second | `ActuatorRateLimits` |

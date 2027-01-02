# Find a tool

Start from the task, or from the name you know. The search box finds both.

## I want to…

One table for each topic. The page of each design has its options and its limits. Start by copying an example folder: its SIL calls the same tick as its sketch.

### LTI models

| Goal | Use | Example |
| --- | --- | --- |
| Sample a continuous plant (c2d: ZOH, or Tustin with a prewarp frequency), or check a sampled model's poles | `discretize(plant, kTs)`, and `resample` or `undiscretize` to change its rate or go back. A design with `kTs` samples its plant itself | [`test_topic_lti_models.cpp`](../tests/test_topic_lti_models.cpp) |
| Convert a model between a transfer function, zeros, poles, and gain, and state space | `to_state_space()`, `to_transfer_function(sys)`, and `to_zpk(sys)`, between `TransferFunction`, `ZPK`, and `StateSpace` | [`test_topic_lti_models.cpp`](../tests/test_topic_lti_models.cpp) |
| Connect models in series, in parallel, or in a feedback loop | `series(sys1, sys2)`, `parallel(sys1, sys2)`, and `feedback(sys1, sys2)` | [`test_topic_lti_models.cpp`](../tests/test_topic_lti_models.cpp) |
| Model a time delay (dead time) for an analysis | `design::pade_delay_1st` or `design::pade_delay_2nd`. In a design, a plant's delay is a `design::InputDelay` or a `design::OutputDelay` | [`test_filters.cpp`](../tests/test_filters.cpp) |

### Nonlinear models

| Goal | Use | Example |
| --- | --- | --- |
| Control a nonlinear plant about an operating point | A `Dynamics` and a `Measurement`, `design::trim` for the point, then `design::linearize` for the linear design's plant | [`cart_pole/`](../examples/control/cart_pole/), [`pendulum/`](../examples/control/pendulum/) at startup |
| Find an equilibrium (a steady state, a trim point) of a nonlinear model | `design::trim`, with `design::FixedStates` for the states to hold | [`test_topic_nonlinear_models.cpp`](../tests/test_topic_nonlinear_models.cpp) |

### Model checks and reduction

| Goal | Use | Example |
| --- | --- | --- |
| Reduce a model's order (model reduction) | `design::balanced_reduction`, its order read from `design::hankel_singular_values` | [`test_topic_model_checks_and_reduction.cpp`](../tests/test_topic_model_checks_and_reduction.cpp) |
| Drop a fast pole such as a motor's current, and keep the other states in their units (model reduction) | `design::eliminate_states` | [`test_topic_model_checks_and_reduction.cpp`](../tests/test_topic_model_checks_and_reduction.cpp) |
| Remove the modes that the input or the output cannot reach (model reduction) | `design::minreal` | [`test_topic_model_checks_and_reduction.cpp`](../tests/test_topic_model_checks_and_reduction.cpp) |

### Laws and limits

| Goal | Use | Example |
| --- | --- | --- |
| Enforce actuator, output, or state limits | `design::ActuatorLimits` on any law's design. For outputs and states, `design::mpc` with `design::OutputLimits` or `design::StateLimits` | [`heater_lqg/`](../examples/control/heater_lqg/), [`heater_mpc/`](../examples/control/heater_mpc/) |
| Account for the time from a reading to its command reaching the plant (a computation, PWM, or bus delay, latency) | `design::InputDelay` on the design, `design::InputDelay{kTs}` in a PWM interrupt | [`test_delay_design.cpp`](../tests/test_delay_design.cpp) |
| Clamp a vector channel by channel (a saturation), or read a law's limits | `Bounds`, `saturate(x)`, and `contains(x)` | [`bounds.hpp`](../inc/damp/toolbox/bounds.hpp) |

### Single-loop control

| Goal | Use | Example |
| --- | --- | --- |
| Tune and run a PID loop (PID tuning, proportional-integral-derivative) from a step test, a relay test, a measured frequency response, or a model | `design::pid` → `PIDController`. The rule is `SIMC` or `AMIGO` on an `FOPDT`, `LoopShape` on an `Ultimate` or on the `table()` of a `FrequencyResponseEstimator`, and `LoopShape`, `PolePlacement`, or `Poles` on a plant | [`pid/`](../examples/control/pid/) |
| Weight the setpoint in a PID: two degrees of freedom (2DOF), setpoint weighting, no derivative kick | `design::SetpointWeights` on `design::pid` | [`test_pid_design.cpp`](../tests/test_pid_design.cpp) |
| Keep an integral from winding up behind a clamp, on a PID, a PR, or an LQI (integral windup, anti-windup, back calculation) | `design::ActuatorLimits` alone, or with `design::AntiWindup` to unwind by back-calculation. `design::IntegralLimits` bounds the integral's share of the command (integrator limits) | [`test_topic_single_loop_control.cpp`](../tests/test_topic_single_loop_control.cpp) |
| Account for a filter on the reading in a loop's tuning (a low-pass ahead of the loop, its phase lag, an anti-alias RC) | `design::MeasurementFilter` on `design::pid`, `lead`, `lag`, `lead_lag`, or `smith_predictor` | [`test_measurement_filter.cpp`](../tests/test_measurement_filter.cpp) |
| Shape a loop with a lead or a lag compensator, crossing at a frequency (loop shaping) | `design::lead`, `design::lag`, or `design::lead_lag` → `LeadLagController` | [`test_lead_lag.cpp`](../tests/test_lead_lag.cpp) |
| Track a sine reference or reject a grid harmonic (grid current, stationary frame, proportional-resonant) | `design::pr` → `PRController`, with `design::Harmonics{1, 5, 7}` for more than one | [`test_pr.cpp`](../tests/test_pr.cpp) |
| Reject a periodic disturbance and all its harmonics (repetitive control) | `design::repetitive` → `RepetitiveController`, added to the loop's own law | [`test_repetitive.cpp`](../tests/test_repetitive.cpp) |
| Control a loop with a long dead time (deadtime, transport delay, Smith predictor) | `design::smith_predictor` → `SmithPredictor`, on a stable plant | [`test_smith_predictor.cpp`](../tests/test_smith_predictor.cpp) |
| Run a SISO loop with ADRC (ESO + state feedback) | `design::adrc` → `ADRC` | [`adrc/`](../examples/control/adrc/) |
| Switch one actuator between a normal law, a test, and a backup without a bump | `SwitchedController` | [`test_composition.cpp`](../tests/test_composition.cpp) |

### State feedback

| Goal | Use | Example |
| --- | --- | --- |
| Regulate a plant whose state is measured | `design::state_feedback` → `StateFeedback` (an `LQR`) | [`pendulum/`](../examples/control/pendulum/) |
| Design a linear quadratic regulator, or place a state-feedback law's poles (pole placement, eigenstructure assignment) | `design::state_feedback` with an `LQRCost`, `Poles`, or `JordanPoles` → `StateFeedback` | [`pendulum/`](../examples/control/pendulum/) |
| Weight an LQR by tolerances (Bryson's rule) | `design::state_feedback` with `BrysonWeights{.x_max, .u_max}` | [`test_bryson.cpp`](../tests/test_bryson.cpp) |
| Hold chosen outputs at `y_ref`, trusting the model (a reference input, Nbar, or precompensator) | `design::state_feedback` or `design::mpc` with `TrackedOutputs` | [`cart_pole/`](../examples/control/cart_pole/) |
| Reject a constant disturbance or model offset (offset-free tracking) | `design::state_feedback` with an `IntegralAction`, or with a `KalmanNoise` and an `InputDisturbance` | [`lqi/`](../examples/control/lqi/), [`heater_lqg/`](../examples/control/heater_lqg/) |
| Control from the readings alone, through an estimate of the state (LQG, an observer-based controller) | `design::state_feedback` with a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain` → `StateFeedback` (an `LQG`) | [`heater_lqg/`](../examples/control/heater_lqg/) |
| Feed forward a planned state trajectory by inverting the model (plant inversion) | `design::state_feedforward` → `StateFeedforward`, for a law's `x_ref` and `u_ref` | [`trajectory_feedforward/`](../examples/control/trajectory_feedforward/) |
| Feed forward a previewed output reference (stable inversion of the zero dynamics) | `design::output_inverse` → `OutputInverse`, for a law's `x_ref` and `u_ref` | [`trajectory_feedforward/`](../examples/control/trajectory_feedforward/) |
| Feed forward a measured load | `design::state_feedback` or `design::mpc` with a `MeasuredDisturbance` | [`test_measured_disturbance.cpp`](../tests/test_measured_disturbance.cpp) |
| Limit the setpoint a gain's outer terms ask of one state (a balancer's lean) | `design::state_feedback` with a `StateLimits`, and an `IntegralLimits` for the integral's share of it: [lq_state_limits.md](lq_state_limits.md) | [`test_lq_state_limits.cpp`](../tests/test_lq_state_limits.cpp) |

### Model predictive control

| Goal | Use | Example |
| --- | --- | --- |
| Keep an output or a state inside limits over an MPC's horizon (soft or hard constraints, output and state constraints) | `design::mpc` with `design::OutputLimits` or `design::StateLimits` → `MPC` | [`test_mpc.cpp`](../tests/test_mpc.cpp) |
| Hold an output at its reference without offset, within limits (offset-free MPC) | `design::mpc` with a `KalmanNoise` and an `InputDisturbance` → `MPC` | [`heater_mpc/`](../examples/control/heater_mpc/) |
| Run an MPC without solving a QP on the target (explicit MPC, multiparametric QP, a lookup table of the solution) | `design::explicit_mpc` on the result of `design::mpc` → `MPC` | [`current_loop/`](../examples/control/current_loop/) |
| Weight an MPC by tolerances (Bryson's rule) | `design::mpc` with `BrysonWeights{.y_max, .u_max, .du_max}` | [`test_mpc_bryson.cpp`](../tests/test_mpc_bryson.cpp) |
| Command an on-off or stepped actuator beside a continuous one (mixed-integer MPC, hybrid MPC, a relay, a tap changer, a gear) | `design::mpc` with `design::IntegerInputs` | [`test_mpc_integer.cpp`](../tests/test_mpc_integer.cpp) |
| Plan a long MPC horizon with a few moves, so that the tick stays short (move blocking, input blocking) | `design::mpc` with `design::HoldSteps` | [`test_mpc_hold_steps.cpp`](../tests/test_mpc_hold_steps.cpp) |
| Limit a combination of signals: a power or flow budget that several actuators share, a two-axis current inside its circle (coupled or mixed input/output constraints, polytopic constraints) | `design::mpc` with `design::CoupledLimits` | [`test_mpc_coupled_limits.cpp`](../tests/test_mpc_coupled_limits.cpp) |
| Act ahead of a load or a road grade that is known in advance (measured-disturbance preview, disturbance feedforward over a horizon) | `design::mpc` with a `MeasuredDisturbance` and `design::DisturbancePreview` | [`test_mpc_disturbance_preview.cpp`](../tests/test_mpc_disturbance_preview.cpp) |
| Plan on the plant's nonlinear equations, such as a swing-up, a vehicle, or a flip (nonlinear MPC, NMPC, real-time iteration, iLQR; MATLAB®'s `nlmpc`) | `design::nmpc<NP>(model, kTs, LQRCost{…}, OperatingPoint{…}, ActuatorLimits{…})` → `NMPC` | [`swing_up/`](../examples/control/swing_up/) |
| Run an MPC over a plant that changes with its operating point (gain-scheduled MPC; MATLAB®'s Multiple MPC Controllers block, `mpcmoveMultiple`) | `design::schedule` with `design::mpc` designs → `Law<kTable, T>`, `set_schedule(p)`; `design::SwitchHysteresis` for a noisy variable | [`examples/control/scheduled_mpc/`](../examples/control/scheduled_mpc/) |
| Run an MPC, or another law, on a plant linearized or identified again at run time (adaptive MPC, adaptive control, successive linearization; MATLAB®'s Adaptive MPC Controller block, `mpcmoveAdaptive`) | `design::adaptive(plant, design_at)` → `Law<kLoop, float>`, `set_plant(plant)` when the plant changes | [`test_adaptive.cpp`](../tests/test_adaptive.cpp) |
| Solve a quadratic program (QP) | `design::solve_qp`, or `design::solve_qp_interior_point` where many limits bind. On a tick, `WarmStartActiveSetSolver` | [`test_qp.cpp`](../tests/test_qp.cpp) |
| Solve a linear program (LP), or a QP whose Hessian is singular | `design::solve_qp_admm`, with `H = 0` for an LP | [`test_qp_solvers.cpp`](../tests/test_qp_solvers.cpp) |
| Solve a QP with integer variables (mixed-integer, MIQP) | `design::solve_miqp` | [`test_qp_solvers.cpp`](../tests/test_qp_solvers.cpp) |

### Cascade control

| Goal | Use | Example |
| --- | --- | --- |
| Run an outer loop around an inner loop, of any kind and any number of inputs (cascade control, nested loops, multirate, a speed loop around a current loop) | `design::cascade(outer, close_loop(plant, inner, InnerTicks{10}))` → `Law<kDrive, float>` | [`test_cascade.cpp`](../tests/test_cascade.cpp) |
| Design an outer loop on a closed inner loop (cascade design) | `design::close_loop`, the plant of the outer design | [`servo_cascade/`](../examples/control/servo_cascade/) |
| Check that an inner loop is fast enough for its outer loop (bandwidth ratio, time-scale separation) | `design::cascade(outer, inner_loop, design::Separation{.min_ratio = 5})` | [`servo_cascade/`](../examples/control/servo_cascade/) |
| Smooth the setpoint ahead of a law (a prefilter, a setpoint filter, a reference filter, less overshoot on a step) | `design::prefilter(law, filter)` → `Law<kLoop, float>` | [`test_prefilter.cpp`](../tests/test_prefilter.cpp) |
| Put a notch, a low-pass, or a lead on a law's command, ahead of the actuator's limits (a torque filter, a mechanical resonance, an output filter with anti-windup) | `design::series(law, filter, ActuatorLimits{…})` → `Law<kDrive, float>` | [`test_series.cpp`](../tests/test_series.cpp) |
| Add a disturbance observer, a repetitive controller, or a resonant term to a PID or an LQ law, behind one clamp (parallel controllers with anti-windup) | `design::augment(law, terms..., ActuatorLimits{…})` → `Law<kDrive, float>` | [`test_sum.cpp`](../tests/test_sum.cpp) |
| Add a feedforward of the setpoint to a PID or an LQ law, a static gain or a filter (feedforward plus feedback, a faster step), behind one clamp | `design::feedforward(law, 1.0 / kPlantGain, ActuatorLimits{…})` → `Law<kDrive, float>`, with a `Matrix` as the gain on an LQ law with several inputs or references | [`test_sum.cpp`](../tests/test_sum.cpp) |
| Invert a valve's or another actuator's dead zone and gain curve after a law (deadband compensation, linearize an actuator, a flow-to-current table), with the limits and the anti-windup in the actuator's unit | `design::actuator_map(law, ActuatorCurve{…}, DeadZone{…}, ActuatorLimits{…})` → `Law<kValve, float>` | [`proportional_valve/`](../examples/control/proportional_valve/) |
| Give each input or reference of a MIMO law its own filter, notch, dead zone, or valve curve (per-axis filters, one part per channel) | `design::per_channel(a, b)`, with `design::Through{}` for a channel that takes none, in the filter's place on `design::series` and `design::prefilter`, and in the curve's or the dead zone's on `design::actuator_map` | [`test_per_channel.cpp`](../tests/test_per_channel.cpp) |

### Adaptive control

| Goal | Use | Example |
| --- | --- | --- |
| Schedule the gains on a measured variable (gain scheduling, LPV, a speed-dependent loop) | `design::schedule` → `Law<kTable, float>`, `set_schedule(p)` before each tick | [`scheduled_speed/`](../examples/control/scheduled_speed/) |
| Change a law with its plant while it runs, from an identified model or parameters (adaptive control, self-tuning regulator, online redesign) | `design::adaptive(plant, design_at)` → `Law<kLoop, float>`, `set_plant(plant)` | [`test_adaptive.cpp`](../tests/test_adaptive.cpp) |
| Estimate the masses, frictions, and other physical parameters of a plant while its loop runs (grey-box identification, online parameter estimation, joint state and parameter estimation), and design its law again on them | `design::parameter_estimator(model, nominal, Ts, noise, opts...)` → `Law<kFit, float>`, its `parameters()` to `set_plant(plant)` of a `design::adaptive` law on the same model function, when an `AdaptationGate` allows it. An `InputDisturbance` among the options keeps a load out of the parameters | [`adaptive_cart/`](../examples/control/adaptive_cart/) |
| Estimate an axis's inertia and viscous friction, or a first-order plant's time constant, online | `design::first_order_plant_estimator` → `FirstOrderPlantEstimator` | [`fo_plant_inertia/`](../examples/estimation/fo_plant_inertia/) |
| Tell when the plant has moved from its model, and gate an update of its parameters (adaptation): one that is confident, has settled, and is worth a new design | `design::parameter_drift_monitor` → `ParameterDriftMonitor`, and an `AdaptationGate{AdaptationGateSpec{…}}` | [`test_parameter_estimation.cpp`](../tests/test_parameter_estimation.cpp) |

### Stability margins

| Goal | Use | Example |
| --- | --- | --- |
| Check a law's gain, phase, and delay margins and its peak sensitivity on its plant | `design::loop_margins` | [`test_loop_margins.cpp`](../tests/test_loop_margins.cpp) |
| Fail the build when a design loses its margins | `design::Require` on the design | [`test_loop_margins.cpp`](../tests/test_loop_margins.cpp) |
| Review a product's gains: a record of each deployed law's gains, limits, poles, and margins | `analysis::write_report`, with `analysis::matches_golden` against the committed copy: [guide](guide.md#a-design-report-for-review) | [`cart_pole_report.cpp`](../examples/control/cart_pole/cart_pole_report.cpp) |
| Log a checksum of the deployed gains at boot | `law_crc<float>(kRes)` | [`cart_pole_report.cpp`](../examples/control/cart_pole/cart_pole_report.cpp) |

### Nonlinear control

| Goal | Use | Example |
| --- | --- | --- |
| Reject a bounded disturbance on a plant you model poorly (sliding mode) | `design::smc` → `SMCController`, or `design::stsmc` → `STSMCController` for a continuous command | [`test_topic_nonlinear_control.cpp`](../tests/test_topic_nonlinear_control.cpp) |
| Find the input that maximizes or minimizes a measured quantity (MPPT, efficiency) | `design::esc` → `ExtremumSeekingController`, or `design::esc_mppt` for a maximum power point | [`test_esc.cpp`](../tests/test_esc.cpp) |
| Keep a command inside coupled limits or a safe set (safety filter, projection, control barrier function) | `ActionGovernor` after the law, with rows from `cbf_relative_degree_1` or `cbf_relative_degree_2`; `project_affine` is one projection | [`test_topic_nonlinear_control.cpp`](../tests/test_topic_nonlinear_control.cpp) |

### Overactuated systems

| Goal | Use | Example |
| --- | --- | --- |
| Share a force among more motors than it has axes, each inside its limits (control allocation, thrust allocation, a wafer stage, a multirotor, a failed motor) | `design::control_allocation(B, ActuatorLimits{…})` → `ControlAllocation`, after a law for the axes | [`test_topic_overactuated_systems.cpp`](../tests/test_topic_overactuated_systems.cpp) |
| Choose where the spare joints of an arm go: a rail, a seventh axis, a turntable, or a robot on a robot (redundancy resolution, null space, posture task, external axis) | `kinematics::Posture{.joints, .weights}` in `arm.inverse` or `arm.follow`, on a chain from `kinematics::mount` | [`arm_on_rail/`](../examples/motion/arm_on_rail/) |

### Kalman filters and observers

| Goal | Use | Example |
| --- | --- | --- |
| Estimate the state from the readings `y` (a Luenberger observer or a Kalman filter) | `design::kalman` or `design::observer` → `FixedGainObserver` or `KalmanFilter`. For a law, give `design::state_feedback` the same noise, poles, or gain | [`test_observer_design.cpp`](../tests/test_observer_design.cpp) |
| Estimate `ω` (and a load) from an encoder read slower than the tick | `design::observer`, its gain designed for the reading interval: [guide](guide.md#an-encoder-at-a-fraction-of-the-tick-rate) | [`test_observer_design.cpp`](../tests/test_observer_design.cpp) |
| Estimate shaft speed from encoder counts (velocity or speed estimation from an encoder) | `design::encoder_tracker` → `EncoderTracker` | [`encoder_velocity/`](../examples/estimation/encoder_velocity/) |
| Differentiate a noisy signal (a derivative, a rate, a speed from a position) | `design::exact_differentiator` → `ExactDifferentiator` | [`test_differentiator.cpp`](../tests/test_differentiator.cpp) |
| Estimate the state within limits | `design::mhe` with `StateLimits` → `MHE` | [`test_mhe.cpp`](../tests/test_mhe.cpp) |
| Estimate a lumped disturbance from `y` and `u` (an extended state observer) | `design::eso` → `ESO`, without a plant model | [`eso.hpp`](../inc/damp/estimation/eso.hpp) |
| Estimate an input disturbance using a plant model (a disturbance observer, for load or torque estimation) | `design::dob` → `DOB`, or `design::innovation_dob` → `InnovationDOB` on your own model's prediction | [`test_dob.cpp`](../tests/test_dob.cpp) |
| Estimate a nonlinear plant's state near one point | `design::kalman` on `design::linearize`, the point from `design::trim` | [`test_operating_point_inverse.cpp`](../tests/test_operating_point_inverse.cpp) |
| Estimate a nonlinear plant's state far from any one point (an attitude, a battery's charge) | `ExtendedKalmanFilter` or `UnscentedKalmanFilter`, on the plant's `Dynamics` | [`joint_inertia/`](../examples/estimation/joint_inertia/) |
| Estimate a nonlinear state with a model that is discrete as written (a strapdown update on delta angles, a model identified in discrete time) | `ExtendedKalmanFilter` or `UnscentedKalmanFilter` on a `DiscreteModel{f, kTs}` | [`test_discrete_model.cpp`](../tests/test_discrete_model.cpp) |
| Estimate the small error of a state you integrate yourself (an error-state Kalman filter, ESKF) | `ErrorStateKalmanFilter` | [`eskf.hpp`](../inc/damp/estimation/eskf.hpp) |
| Reject an outlier reading (a GNSS or an encoder glitch), or check a filter's consistency | `InnovationGate{.max_nis}` after the reading, and `nis()` and `log_likelihood()`, on every Kalman filter, the ESKF, `INSNavigator`, and `SerialArmPoseFilter` included; an option of `design::state_feedback` and `design::mpc` for the filter in an LQG or an MPC, and of `design::mhe` with a `RecursiveArrival` | [`test_kalman_gate.cpp`](../tests/test_kalman_gate.cpp) |
| Estimate with readings that wrap (a heading, a bearing) or arrive at uneven times | `ExtendedKalmanFilter` or `UnscentedKalmanFilter`, with a `Measurement` that has a `residual(y, y_hat)`, and `predict(u, dt)` | [`test_kalman_gate.cpp`](../tests/test_kalman_gate.cpp) |
| Estimate the state of a linear plant whose A changes at run time (a linear time-varying model, LTV) | `KalmanFilter`, with the transition of each period: `predict(u, Phi)` | [`test_kalman_time_varying.cpp`](../tests/test_kalman_time_varying.cpp) |
| Estimate from a sensor that reports late by a fixed delay (a camera, a GPS fix, a reading over a bus: measurement latency) | `design::OutputDelay` on `design::kalman`, `design::observer`, or `design::mhe`, or on a law with a filter | [`test_delay_design.cpp`](../tests/test_delay_design.cpp) |
| Apply readings that arrive late, by an age that varies, on a nonlinear model's filter (out-of-sequence measurements, latency compensation, `retrodict`, `retroCorrect`) | `LateReadings` around an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` | [`test_late_readings.cpp`](../tests/test_late_readings.cpp) |
| Reconstruct the state from a log, with the readings after each step too | `sim::smooth(filter, u, readings)` on the host, with the firmware's `KalmanFilter`, `ExtendedKalmanFilter`, or `UnscentedKalmanFilter` | [`test_smoother.cpp`](../tests/test_smoother.cpp) |

### Attitude and navigation

| Goal | Use | Example |
| --- | --- | --- |
| Estimate attitude (roll, pitch, and yaw) from an IMU, as an AHRS: attitude estimation and sensor fusion of a 6-axis or 9-axis IMU | `design::eskf_imu`, or `design::eskf_marg` with a magnetometer → `ESKFOrientationFilter` | [`eskf/`](../examples/estimation/eskf/) |
| Estimate attitude from an IMU with one or two gains to set (an AHRS, sensor fusion without a noise model) | `design::mahony` → `MahonyFilter`, `design::madgwick` → `MadgwickFilter`, or `design::complementary` → `ComplementaryFilter` | [`test_sensor_fusion.cpp`](../tests/test_sensor_fusion.cpp) |
| Estimate a tilt (roll and pitch) from an accelerometer and a gyroscope | `design::complementary` → `ComplementaryFilter` | [`test_sensor_fusion.cpp`](../tests/test_sensor_fusion.cpp) |
| Fuse one reading with its rate, such as an inclinometer with one gyroscope axis | `design::complementary` with `design::ScalarEstimate` → `ComplementaryFilter` | [`test_simple_filters.cpp`](../tests/test_simple_filters.cpp) |
| Start an attitude filter at the orientation the sensors read at rest (an initial alignment, a tilt-compensated compass) | `align_orientation(accel, mag)`, then the filter's `set_orientation(*q0)` | [`test_topic_attitude_and_navigation.cpp`](../tests/test_topic_attitude_and_navigation.cpp) |
| Read the compass heading, roll, pitch, and yaw of an orientation | `heading(q)` and `to_euler()` | [`test_topic_attitude_and_navigation.cpp`](../tests/test_topic_attitude_and_navigation.cpp) |
| Navigate using IMU, GPS, and heading fixes | `design::ins_eskf` with a `design::INSNoise` → `INSNavigator` | [`ins_navigator/`](../examples/estimation/ins_navigator/) |
| Navigate with GNSS fixes that arrive late (GPS latency, delayed fusion, PX4's EKF2) | `DelayedINSNavigator` around an `INSNavigator`, and each fix's age | [`test_delayed_ins.cpp`](../tests/test_delayed_ins.cpp) |
| Dead reckoning: integrate an IMU into a position and a velocity without aiding (strapdown mechanization) | `mechanize_step(x, imu, dt, frame)` on an `INSState`, and `specific_force_at_rest` to simulate an IMU | [`test_ins_mechanization.cpp`](../tests/test_ins_mechanization.cpp) |
| Turn a GNSS fix into local coordinates | `ned_from_geodetic(fix, origin)` or `enu_from_geodetic` | [`navigation.hpp`](../inc/damp/estimation/navigation.hpp) |

### First order

| Goal | Use | Example |
| --- | --- | --- |
| Smooth a reading with a first-order filter, one pole: an RC filter, an exponential moving average (EMA), a leaky integrator | `design::lowpass_1st` → `FirstOrderSection` | [`test_topic_first_order.cpp`](../tests/test_topic_first_order.cpp) |
| Block DC (a DC blocker), AC coupling, or wash out a drift (a washout) | `design::highpass_1st` → `FirstOrderSection`; `design::highpass_2nd` and `design::highpass` roll off faster | [`test_topic_first_order.cpp`](../tests/test_topic_first_order.cpp) |

### Biquads and cascades

| Goal | Use | Example |
| --- | --- | --- |
| Filter a noisy reading | `design::lowpass` → `LowPass`, a Butterworth of any order, or `design::lowpass_1st` → `FirstOrderSection` | [`lpf/`](../examples/control/lpf/); [`filters.hpp`](../inc/damp/filters/filters.hpp), a table of every filter |
| Notch out one frequency: mains hum, or a resonance | `design::notch` → `Biquad`, or a `MovingAverage` over one period for hum and its harmonics | [`test_topic_biquads_and_cascades.cpp`](../tests/test_topic_biquads_and_cascades.cpp) |
| Keep a band | `design::bandpass` → `Biquad` | [`iir_design.hpp`](../inc/damp/filters/iir_design.hpp) |
| Boost or cut a band (an equalizer, a parametric EQ) | `design::peaking`, `design::lowshelf`, or `design::highshelf` → `Biquad` | [`iir_design.hpp`](../inc/damp/filters/iir_design.hpp) |
| Follow a resonance that moves (a tracking notch), or a parametric EQ retuned at run time | `set_gains` on a `Biquad`, or `set_section` on a `BiquadCascade`, with a new design | [`test_topic_biquads_and_cascades.cpp`](../tests/test_topic_biquads_and_cascades.cpp) |
| Run a filter you have as a transfer function, or as `[b, a]` in direct form, of order 3 and up | `design::second_order_sections` → `BiquadCascade` | [`second_order_sections.hpp`](../inc/damp/filters/second_order_sections.hpp) |

### FIR and averages

| Goal | Use | Example |
| --- | --- | --- |
| Filter with linear phase | `design::fir` → `FIRFilter` | [`fir.hpp`](../inc/damp/filters/fir.hpp) |
| Filter with weights that adapt | `NLMSFilter`, which learns its weights from a desired signal | [`fir.hpp`](../inc/damp/filters/fir.hpp) |
| Average out a ripple and its harmonics (a DC bus's ripple) | `MovingAverage`, its window from `comb_notch_window(f, Ts)` | [`moving_average.hpp`](../inc/damp/filters/moving_average.hpp) |
| Drop a spike, an outlier, or a glitch (despike) | `MedianFilter` | [`median.hpp`](../inc/damp/filters/median.hpp) |
| Delay a signal by whole samples | `Delay` | [`delay.hpp`](../inc/damp/filters/delay.hpp) |

### PLLs and tones

| Goal | Use | Example |
| --- | --- | --- |
| Lock to a grid or a tone (phase and frequency) | `design::pll` → `ThreePhasePLL`, or a `SinglePhasePLL` or a `DSOGIPLL` with `design::SinglePhase` or `design::PositiveSequence` | [`test_pll.cpp`](../tests/test_pll.cpp) |
| Track a tone's frequency without a nominal one | `design::sogi_fll` → `SOGIFLL` | [`test_sogi.cpp`](../tests/test_sogi.cpp) |
| Get a sine wave's quadrature signal | `SOGI`, or `MSTOGI` where the input has a DC offset | [`test_sogi.cpp`](../tests/test_sogi.cpp) |
| Measure one frequency | `Goertzel` | [`spectral.hpp`](../inc/damp/filters/spectral.hpp) |
| Measure a signal's harmonics and THD | `HarmonicAnalyzer` | [`spectral.hpp`](../inc/damp/filters/spectral.hpp) |

### System identification

| Goal | Use | Example |
| --- | --- | --- |
| Fit a model to a step test (a step response's gain, time constant, and dead time), and tune a PID on it | `design::fit_fopdt`, whose `.model` and `.point` go to `design::pid` | [`test_parameter_estimation.cpp`](../tests/test_parameter_estimation.cpp) |
| Autotune a PID with a relay test (Ziegler–Nichols' ultimate gain and period, without driving the loop unstable) | `design::relay_test` → `RelayAutotuner`, whose `Ultimate` goes to `design::pid` | [`relay_autotune/`](../examples/control/relay_autotune/) |
| Measure a plant's frequency response on the target (a Bode plot measured, a sine sweep), and notch a resonance | `design::stepped_sine` → `SteppedSine`, and `design::frequency_response_estimator` → `FrequencyResponseEstimator` on the same spec; then `design::extract_modes` and `design::notch` | [`resonance_notch/`](../examples/estimation/resonance_notch/) |
| Find the resonances, anti-resonances, or margins of a measured frequency response, or measure a running loop's open loop | `design::extract_modes`, `design::extract_valleys`, and `design::margins_from_frf`, on a `FrequencyResponseEstimator`'s `table()` | [`resonance_notch/`](../examples/estimation/resonance_notch/) |
| Identify plant parameters online (system identification, parameter estimation, recursive least squares) | `design::rls` → `RLS`, with derivatives from `design::state_variable_filter` → `StateVariableFilter` | [`test_parameter_estimation.cpp`](../tests/test_parameter_estimation.cpp) |
| Estimate a parameter of a nonlinear model with its state, online | `ExtendedKalmanFilter`, with the parameter as a state: its row of `f` is 0, and its walk goes in `.Q` | [`joint_inertia/`](../examples/estimation/joint_inertia/) |
| Fit a friction model (Coulomb, Stribeck, and viscous friction) to steady speeds, and feed it forward | `design::fit_friction`, then `stribeck_force(params, v)`; `LuGre` is the dynamic model | [`test_friction_identification.cpp`](../tests/test_friction_identification.cpp) |

### Test signals

| Goal | Use | Example |
| --- | --- | --- |
| Excite a plant for a test (a test signal: a step, a pseudo-random binary sequence, a chirp, a sine sweep) | `design::step`, `design::prbs`, `design::chirp`, `design::stepped_sine`, `design::multi_sine`, `design::ramp`, `design::impulse`, or `design::step_train`, added to the command that holds the plant | [`fo_plant_inertia/`](../examples/estimation/fo_plant_inertia/), a PRBS |

### Trajectories

These and the next topic are in `damp/motion_pack.hpp`, which `control.hpp` leaves out.

| Goal | Use | Example |
| --- | --- | --- |
| Move an axis along a motion profile (trapezoidal, S-curve), or several axes in a straight line (MoveJ, linear interpolation) | `design::trajectory` with a `VelocityLimit` and an `AccelerationLimit`, a `JerkLimit` for an S-curve, and a `ColVec` for several axes → `Trajectory` | [`coordinated_joints/`](../examples/motion/coordinated_joints/), [`profile_gallery/`](../examples/motion/profile_gallery/) |
| Go to a new target while the axis moves (online trajectory generation, as Ruckig and Reflexxes) | `design::trajectory` from the state that the player commanded last → `Trajectory::set_profile` | [`test_topic_trajectories.cpp`](../tests/test_topic_trajectories.cpp) |
| Bring several axes to new targets together while they move (multi-axis synchronization, as Ruckig's) | The same call from the states that the player returned, with a limit for each axis, `VelocityLimit{ColVec{…}}` | [`test_trajectory_design.cpp`](../tests/test_trajectory_design.cpp) |
| Limit the snap of a move, for a stage whose structure the jerk's steps excite (fourth-order motion profile) | `design::trajectory` with a `design::SnapLimit`. Few machines need it: for one that rings at a frequency, try `design::input_shaper` first | [`trajectory_design.hpp`](../inc/damp/trajectory/trajectory_design.hpp) |
| Follow a target that moves as you go, such as a joystick, without a jerk | `JerkLimitedAxis`, one per axis | [`vehicle_teleop/`](../examples/motion/vehicle_teleop/) |
| Go through a list of points in straight lines under limits, without a stop at each (linear segments with blends, zones, corner rounding, look-ahead) | `design::trajectory` with `Waypoints`, limits, and a `CornerRadius` → `Trajectory` | [`test_waypoint_move.cpp`](../tests/test_waypoint_move.cpp) |
| Pass through waypoints at given times (cubic spline, quintic spline) | `design::trajectory` with `Waypoints` and `Times` → `Trajectory` | [`test_trajectory_design.cpp`](../tests/test_trajectory_design.cpp) |
| Move in a given time, smoothly (minimum jerk, minimum snap, quintic polynomial) | `design::trajectory` with `Times{T}`: each derivative given at the ends raises the order by two → `Trajectory` | [`profile_gallery/`](../examples/motion/profile_gallery/) |
| Move a tool along a path under joint limits | `design::topp` in the least time, or `design::cartesian_move` with an S-curve along the path → `Trajectory` | [`coordinated_joints/`](../examples/motion/coordinated_joints/), [`six_axis_arm/`](../examples/motion/six_axis_arm/) |
| Weld, glue, or cut along a curve, with the tool perpendicular to it | `trajectory::ToolPath{curve, side}` and `arm.follow(q_now)`, in `design::cartesian_move` or `design::topp` → `Trajectory` | [`six_axis_arm/`](../examples/motion/six_axis_arm/) |
| Follow another axis: an electronic cam or a gear | `design::cam_profile` → `CamFollower`, or `ElectronicGear` | [`profile_gallery/`](../examples/motion/profile_gallery/) |
| Measure the frequency and the damping ratio of something that swings or rings (a ring-down test, free vibration, logarithmic decrement) | `design::fit_ring_down`, whose `.mode` goes to `design::input_shaper` | [`input_shaper/`](../examples/motion/input_shaper/) |
| Stop a payload or a gantry from swinging after a move (input shaping) | `design::input_shaper` with a `design::ZVD` → `InputShaper` | [`input_shaper/`](../examples/motion/input_shaper/) |
| Move a crane's load without a swing in the wind, or while it hoists | The load's path by `design::trajectory` and an LQR's `x_ref` and `u_ref`, or a `design::mpc` that takes only the target, over the cable's length by `design::schedule` | [`gantry_crane/`](../examples/motion/gantry_crane/) |

### Robot kinematics

| Goal | Use | Example |
| --- | --- | --- |
| Solve a robot arm's forward or inverse kinematics | `design::serial_arm`, `design::arm_spherical_wrist`, or `design::scara_arm` → `SerialArm` | [`six_axis_arm/`](../examples/motion/six_axis_arm/) |
| Solve the kinematics of a delta, a five-bar, a CoreXY, or a Stewart platform | `RotaryDelta`, `LinearDelta`, `FiveBar`, `CoreXY`, or `StewartPlatform` | [`corexy/`](../examples/motion/corexy/), [`coordinated_joints/`](../examples/motion/coordinated_joints/) |
| Move a cabin on a Stewart platform so that its pilot feels a flight or a drive (motion simulator, motion cueing, washout filter, tilt coordination, hexapod) | `design::stewart_symmetric` → `StewartPlatform`, whose `inverse` of a `PlatformMotion` gives each leg's length, speed, and acceleration, with the cueing and the law of the example | [`flight_simulator/`](../examples/motion/flight_simulator/) |
| Estimate an arm's joints from an IMU on each link (an excavator) | `design::serial_arm_pose` → `SerialArmPoseFilter` | [`excavator/`](../examples/motion/excavator/) |

### Modulation and PWM

These and the next three topics are in `damp/power_pack.hpp`, which `control.hpp` leaves out.

| Goal | Use | Example |
| --- | --- | --- |
| Turn a current loop's voltage into an inverter's duties (SVPWM, SPWM, THIPWM, DPWM, space-vector modulation) | `power::ThreePhaseVSI` | [`test_topic_modulation_and_pwm.cpp`](../tests/test_topic_modulation_and_pwm.cpp) |
| Drive a brushed DC motor or a stepper through H-bridges | `power::BipolarHBridges<N>` | [`test_dead_time.cpp`](../tests/test_dead_time.cpp) |
| Compensate the dead time of a gate driver | `power::DeadTime`, the `.dead_time` of either of them | [`test_dead_time.cpp`](../tests/test_dead_time.cpp) |
| Turn duties into a timer's compare levels (CCR, center-aligned PWM) | `power::pwm_center_aligned_ccrs(duties, arr)` | [`test_topic_modulation_and_pwm.cpp`](../tests/test_topic_modulation_and_pwm.cpp) |

### DC-DC converters

| Goal | Use | Example |
| --- | --- | --- |
| Model a switching converter to design its controller (buck, boost, buck-boost, four-switch, Ćuk, SEPIC, Zeta, averaged model, small-signal model) | `power::BoostModel` and its siblings → `design::linearize(model, model.rest_point(v_out))` → any design | [`test_topic_dc_dc_converters.cpp`](../tests/test_topic_dc_dc_converters.cpp) |
| Regulate a converter's output voltage and limit its current (average current mode control, voltage loop around a current loop, CC/CV) | `design::cascade` of two `design::pid`, the outer on `design::close_loop` of the model behind its duty map | [`boost/`](../examples/power/boost/) |
| Control an inductor's current at any input and output voltage (a charger, duty feedforward) | `design::pid` on 1/(L·s) → `power::BuckMap`, `BoostMap`, `BuckBoostMap`, or `FourSwitchBuckBoostMap` | [`test_topic_dc_dc_converters.cpp`](../tests/test_topic_dc_dc_converters.cpp) |
| Find a converter's right-half-plane zeros | `transmission_zeros(lin.to_state_space())` on its linearization | [`test_dcdc_models.cpp`](../tests/test_dcdc_models.cpp) |

### Bridges and three-level legs

| Goal | Use | Example |
| --- | --- | --- |
| Turn a voltage into the duties of an NPC, a T-type (TNPC), or an ANPC inverter (three-level, multilevel, neutral-point clamped) | `power::ThreeLevelLegs<N>` | [`test_topic_bridges_and_three_level_legs.cpp`](../tests/test_topic_bridges_and_three_level_legs.cpp) |
| Keep the midpoint of a split bus balanced (neutral-point voltage) | `power::NeutralPointBalance`, the `.balance` of the legs | [`test_three_level.cpp`](../tests/test_three_level.cpp) |
| Run a single-phase inverter | `power::BipolarHBridges<1>` for a full bridge (H-bridge), or `power::HalfBridgeMap` against the middle of the bus | [`test_half_bridge.cpp`](../tests/test_half_bridge.cpp) |
| Run a totem-pole bridgeless PFC (power-factor correction, active front end) | `power::TotemPoleMap` behind a current loop on signed quantities, and a loop on the bus voltage that commands the power | [`totem_pole_pfc/`](../examples/power/totem_pole_pfc/) |
| Control a three-phase converter's currents on a grid (dq current control, decoupling, grid-tied inverter) | `design::pll`, a `design::pid` for each axis, and `power::ThreePhaseVSI` or `power::ThreeLevelLegs<3>` | [`grid_inverter/`](../examples/power/grid_inverter/), and [`grid_sync/`](../examples/control/grid_sync/) without the switches |

### Losses and temperature

| Goal | Use | Example |
| --- | --- | --- |
| Estimate the junction temperature of a MOSFET or an IGBT from its case | `thermal::JunctionEstimator` on a `power::FETLossModel` and a thermal network | [`test_topic_losses_and_temperature.cpp`](../tests/test_topic_losses_and_temperature.cpp) |
| Make a plant from a transient thermal impedance (Foster, Cauer, RC network) | `thermal::foster_network`, `thermal::cauer_network`, or `thermal::cauer_ambient_network` | [`test_thermal_network.cpp`](../tests/test_thermal_network.cpp) |
| Reduce the current as a part gets hot | `thermal::Derating{thermal::derate_window(start, cutoff), fault}` | [`grid_inverter/`](../examples/power/grid_inverter/) |

### Motor models

| Goal | Use | Example |
| --- | --- | --- |
| Model a motor to design its controller (PMSM, SPM, IPM, BLDC, synchronous reluctance, induction, ACIM, brushed DC, SEPEX, stepper) | `motor::PMSMModel` and its siblings → `design::linearize(model, model.rest_point(speed))` → any design | [`test_topic_motor_models.cpp`](../tests/test_topic_motor_models.cpp) |
| Turn a datasheet's Kv, torque constant, or holding torque into a flux linkage | `motor::flux_from_Kv`, `motor::flux_from_torque_constant`, or `motor::flux_from_holding_torque` | [`test_motor_maps.cpp`](../tests/test_motor_maps.cpp) |
| Measure a motor on its own drive: resistance, inductances, encoder direction, pole pairs, offset, and flux (commissioning, motor identification, encoder alignment) | `motor::WindingTest`, `motor::EncoderTest`, and `motor::FluxTest` → a `motor::PMSMModel` | [`test_motor_commissioning.cpp`](../tests/test_motor_commissioning.cpp) |

### Motor estimators

| Goal | Use | Example |
| --- | --- | --- |
| Run a motor without an encoder (sensorless FOC, sensorless control, back-EMF observer, flux observer, active flux) | `design::flux_observer(motor, kTs, {.flux_bandwidth, .omega_n})` → `motor::FluxObserver`, in `damp/motor/flux_observer.hpp` | [`test_topic_motor_estimators.cpp`](../tests/test_topic_motor_estimators.cpp) |
| Estimate a shaft's speed and its load torque from an encoder (load torque observer) | `motor::RigidLoad` → `design::kalman`, with a `design::InputDisturbance` | [`test_topic_motor_estimators.cpp`](../tests/test_topic_motor_estimators.cpp) |
| The same behind a belt or a springy shaft, with the load's side and the twist | `motor::TwoMassLoad` → `design::kalman`, with a `design::CustomDisturbance` on the load's side | [`test_motor_models.cpp`](../tests/test_motor_models.cpp) |
| Keep a shaft's position exact over many turns in `float` | `motor::take_position(filter)` → `MultiTurn` | [`test_topic_motor_estimators.cpp`](../tests/test_topic_motor_estimators.cpp) |

### Motor currents

| Goal | Use | Example |
| --- | --- | --- |
| Control a motor's current (FOC) | `design::foc(motor, kTs, {.bandwidth})` → `motor::FOController`, in `damp/motor/foc.hpp` | [`foc/`](../examples/motor/foc/) |
| Move a servo motor to a position, with its current loops and its PWM (servo drive, motion control) | `design::trajectory`, `design::state_feedback` on `motor::RigidLoad`, `current_reference`, `design::foc`, and `power::ThreePhaseVSI`, in one tick | [`servo_drive/`](../examples/motor/servo_drive/) |
| Find the current for a torque at any speed (MTPA, field weakening, flux weakening, torque-speed curve, MTPV) | `current_reference(torque, speed, limit)` and `peak_torque(speed, limit)` of the motor's model | [`test_topic_motor_currents.cpp`](../tests/test_topic_motor_currents.cpp) |
| Keep a battery's current inside its limits, driving and braking | `motor::bus_current_ceiling` | [`test_topic_motor_currents.cpp`](../tests/test_topic_motor_currents.cpp) |
| Run a brushless motor on Hall sensors (six-step, trapezoidal, block commutation) | `motor::HallDecoder` → `motor::six_step` | [`test_commutation.cpp`](../tests/test_commutation.cpp) |
| Cancel cogging torque | `motor::CoggingCalibration` → `motor::CoggingTable`, added to the torque | [`test_cogging.cpp`](../tests/test_cogging.cpp) |

### Analysis and simulation

These are in `damp/workbench.hpp`, for the host only.

| Goal | Use | Example |
| --- | --- | --- |
| Compute frequency response, Bode plots, and margins | `analysis::loop_metrics(L, w)` for the margins, and `analysis::bode`, `analysis::nyquist`, and `analysis::disk_margin` | [`workflow_end_to_end/`](../examples/control/workflow_end_to_end/) |
| Simulate the deployed tick on the plant, with its delay, from an operating point | `sim::simulate_sampled`, with a `design::InputDelay` and a `design::OperatingPoint` | [`heater_mpc/`](../examples/control/heater_mpc/) SIL |
| Check a law in software in the loop (SIL) before the hardware | `sim::simulate_sampled`, or `sim::simulate_lti_siso` for a SISO law, with the firmware's `Law<kRes, float>` | [`lqi/`](../examples/control/lqi/) SIL |
| Measure a step's rise time, overshoot, and settling time | `analysis::step_info`, and `analysis::error_info` for the recovery from a load | [`lqi/`](../examples/control/lqi/) SIL |
| Run a SIL over tolerances or random plants (Monte Carlo) | `sim::corners` or `sim::samples`, then `sim::sweep(cases, run)` | [`sweep.hpp`](../inc/damp/simulation/sweep.hpp) |
| Simulate a switching converter or an inverter with its ripple and its dead time (switched model, PWM simulation) | `sim::simulate_pwm_period(circuit, x, duties, Ts, {.dead_time = Td})`, around the tick | [`boost/`](../examples/power/boost/) SIL |
| Simulate a cascade whose loops tick at different rates | `sim::simulate_two_rate`, or `sim::simulate_multirate` with `fires_at` | [`multirate.hpp`](../inc/damp/simulation/multirate.hpp) |
| Read a SIL's plant through sensor noise and an ADC | `sim::noisy(output, sigma, seed)`, and `sim::quantize(y, lsb, lo, hi)` in the tick | [`noise.hpp`](../inc/damp/simulation/noise.hpp) |
| Save a simulation to a CSV or NumPy file | `sim::write_csv(path, run, names)` or `sim::write_npy(path, run)` | [`trace_export.hpp`](../inc/damp/simulation/trace_export.hpp) |

### Embedded toolbox

| Goal | Use | Example |
| --- | --- | --- |
| Turn ADC counts into units and catch a broken wire (a wire break on a 4-20 mA or 0.5-4.5 V loop) | `io::AnalogInput{two_point_cal(…), RangeMonitor{…}}`; `io::RedundantAnalogPair` cross-checks two channels | [`signal_chain/`](../examples/control/signal_chain/) |
| Turn a joystick into a command | `io::AxisInput{cal, deadzone, expo}`, and `io::differential_drive(throttle, turn)` for two tracks | [`io.hpp`](../inc/damp/toolbox/io.hpp) |
| Linearize a sensor or an actuator from a table | `LUT1D`, `LUT2D`, or `LUT3D`; `AdaptiveLUT1D` and `AdaptiveLut2D` also learn | [`lookup.hpp`](../inc/damp/toolbox/lookup.hpp) |
| Read an NTC thermistor | `design::thermistor_beta` or `design::steinhart_hart` → `Thermistor` | [`thermistor.hpp`](../inc/damp/toolbox/thermistor.hpp) |
| Limit how fast a command moves (a slew-rate limiter, or rate limiter) | `SlewLimiter{rate}`. On a law's own command, a `design::ActuatorRateLimits` on its design | [`conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Ignore noise around zero, or compensate an actuator's dead zone | `deadband(x, band)`, and `inverse_deadband`, or `inverse_deadband_soft` and `inverse_deadband_sine` for a smooth one; after a law, `design::actuator_map` | [`conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Switch on a noisy threshold without chatter | `Hysteresis{low, high}` | [`conditioning.hpp`](../inc/damp/toolbox/conditioning.hpp) |
| Debounce an input, time a fault | `Debounce{stable_time}`, `OnDelayTimer{delay}`, and `io::Button` for a push-button | [`logic.hpp`](../inc/damp/toolbox/logic.hpp) |
| Run a task every so often, or time out | `Periodic{period}`, `Timeout{duration}`, and `Stopwatch` | [`timing.hpp`](../inc/damp/toolbox/timing.hpp) |
| Send a motion profile to a servo drive | `rotary_gearbox(ratio)` or `linear_screw(lead)` → `ServoAxis`; `ServoBank` for several axes, with a `ConstantInertiaFeedforward` for the torque | [`actuator.hpp`](../inc/damp/toolbox/actuator.hpp) |
| Port IEC 61131-3 logic (ladder, structured text) | `plc::TON`, `plc::CTU`, `plc::SR`, `plc::R_TRIG`, and the other standard blocks | [`iec61131.hpp`](../inc/damp/toolbox/iec61131.hpp) |
| Decode a resolver or a sin/cos encoder into a position | `decode_sincos(sin, cos, cal)`, then `combine_quadrature(count, s.frac)` with a hardware counter, or a phase unwrapper without one | [`sincos.hpp`](../inc/damp/encoder/sincos.hpp) |
| Decode A/B quadrature counts into a position | `QuadratureDecoder`, or `wrapped_delta(prev, curr)` on a hardware counter | [`quadrature.hpp`](../inc/damp/encoder/quadrature.hpp) |
| Drop bad encoder readings | `EncoderGate` | [`gate.hpp`](../inc/damp/encoder/gate.hpp) |

## By the name you know

Every `matlab::` alias, grouped as MATLAB®'s documentation groups them, is on [MATLAB® names](https://wetmelon.github.io/damp/matlab.html).

| If you are looking for…                 | Use this in Damp                                                                                                 |
| --------------------------------------- | ---------------------------------------------------------------------------------------------------------------- |
| `ss`, `tf`, `zpk`                       | `StateSpace`, `TransferFunction`, `ZPK`; or `matlab::ss` / `tf` / `zpk` on the host                              |
| `tf2ss`, `ss2tf`, `tf2zpk`, `zpk2tf`, `ss2zpk` | `TransferFunction::to_state_space`, `to_transfer_function(sys)`, `to_zpk(tf)` or `to_zpk(sys)`, and `ZPK::to_transfer_function`; `ss2tf(sys)` is `to_transfer_function(sys)` |
| `ctrb`, `obsv`, `gram`, `isstable`      | `stability::controllability_matrix` / `observability_matrix`, `stability::controllability_gramian(sys)` / `observability_gramian(sys)`, and `stability::is_stable(sys)`; `stability::is_controllable(sys)` and `is_observable(sys)` decide the rank for you |
| `series`, `parallel`, `feedback`        | `series(sys1, sys2)` or `sys2 * sys1`, `parallel(sys1, sys2)` or `sys1 + sys2`, and `feedback(sys1, sys2)`, on a `StateSpace` (each an optional) or on a `TransferFunction` |
| `minreal`, `balreal`, `hsvd`, `balred`, `modred` | `design::minreal`, `design::balanced_realization`, `design::hankel_singular_values`, `design::balanced_reduction<NR>`, and `design::eliminate_states<i…>`; or `matlab::balreal` / `hankelsv` / `balred` / `modred` |
| `pade`                                  | `design::pade_delay_1st` / `pade_delay_2nd`, for an analysis; a plant's delay in a design is `design::InputDelay<N>{θ}` |
| `c2d`, `d2c`, `d2d`                     | `discretize` / `undiscretize` / `resample`; or `matlab::c2d` / `d2c` / `d2d`                                     |
| `InputDelay`, `ioDelay`, dead time      | Pass `design::InputDelay<N>{θ}` as an option to a continuous-plant design with `Ts` (e.g., `design::state_feedback(plant, Ts, cost, …, design::InputDelay<N>{θ})`), rather than setting a delay on the runtime: see [Delays](guide.md#delays) |
| `OutputDelay`, delayed sensor           | Pass `design::OutputDelay<N>{θ}` as an option to a continuous-plant filter design with `Ts` (e.g., `design::kalman(plant, Ts, noise, design::OutputDelay<N>{θ})`): see [Delays](guide.md#delays) |
| A tick that costs only its nonzero terms | Deploy a `constexpr` design as `static constinit Law<kRes, float> law;`. It ticks with the same calls as the dense runtime. Every matrix it multiplies by is held as its nonzeros, constants of the type, so an exact 0 has no code under any floating-point flags. The `Law` of an MPC and of an MHE keeps its QP's data in flash and its limits in RAM. `Law<kRes, float>::Tunable` holds the same nonzeros in RAM, and `set_gains()` retunes them within that structure. For a member that a redesign assigns, use `Law<kRes, float>::Dense`. On a filter designed from a noise (`design::observer` with a `KalmanNoise`, or its alias `design::kalman`), `Law<kRes, float>::Recursive` is the recursive `KalmanFilter` on the design's constants. A filter whose gain is placed or given has no noise to propagate: its `::Recursive` does not compile, and the message says so. |
| `Tunable`, `Dense`, retune at run time, a design made at start-up | `Law<kRes, T>::Tunable` keeps the design's structure and retunes within it (`set_gains`, `set_limits`). `Law<kRes, T>::Dense` takes any gains of the same shape, and deploys a design made at start-up. See `Law`'s page, "Choosing a spelling" |
| `Nbar`, reference input, precompensator | `TrackedOutputs` on `design::state_feedback` or `design::mpc`: the design forms `x* = Nₓ·y_ref` and `u* = Nᵤ·y_ref` from the model, and the law holds `y_ref` with `u = u* − K·(x − x*)` |
| Fixed-sparsity Jacobians in a filter    | Use a `SparsityPattern` and `PatternMatrix<kPattern, float>` with `eskf.predict(F, dt)`, `eskf.update_innovation(nu, H, R)`, `kf.update(y, C, R)`, or an EKF measurement whose `jacobian(x, u)` returns one. Its zeros and ones are known at compile time and cost nothing. Its other entries stay run-time values. Where those are known too, pass a `ConstMatrix<kF>`. |
| A fixed matrix in a tick you write      | `static constexpr Matrix kA{…};` and `ConstMatrix<kA>`: the store a `Law` holds its matrices in. `A * x` has no term for a 0 and no multiply for a 1, and it costs no RAM. |
| `kron`, `.*` (`times`), Hadamard product | `kron(A, B)` and `hadamard(A, B)`, or `matlab::kron` and `matlab::times`. Both take one scalar, as the operators do. |
| Park on an angle in turns, or on sin and cos taken once | `park_transform(ab, theta)` takes a `TurnPhase` and reduces it exactly. `const auto sc = sincos_turns(theta);` then `park_transform(ab, sc)` and `inverse_park_transform(v_dq, sc)` take one sine and cosine for both. |
| `lqr`, `dlqr`, `lqrd`                   | `design::state_feedback(sys, …)` or `design::state_feedback(sys, Ts, …)` for a law. `matlab::lqr`, `dlqr`, and `lqry` return MATLAB®'s bare gain, `[K, S, e]` (`LQRResult`), through `design::state_feedback`. `matlab::lqrd` is `design::state_feedback(sys, Ts, …)`. |
| `care`, `dare`, `icare`, `idare`        | `damp::care` / `damp::dare` return the stabilizing Riccati solution `X` alone, certified. For an LQ law and its gain, use `design::state_feedback`. |
| `lqi`, `lqg`, `lqgtrack`                | `design::state_feedback` with an `IntegralAction`, a `KalmanNoise`, or both. `matlab::lqi`, `lqg`, and `lqgtrack` call it with MATLAB®'s `Q` on `[x; xi]`. |
| `place`, `acker`                        | `matlab::place` / `acker` return MATLAB®'s bare gain (`PlaceResult`). For a law, use `design::state_feedback(sys, [Ts,] design::Poles{…}, …)` → `StateFeedback`. It places the gain with the same algorithm and takes every option of the LQ design (a target, limits, integrators, a filter, delays). |
| `reg`, `lqgreg` with a `K` you have     | `design::state_feedback(sys, [Ts,] design::Gain{.K}, …)` makes a law of a gain from MATLAB®, a tuning tool, or another design, with every option of the LQ design. `K` has a column for each state of the law's model, the delay states and the integrators included, and the design checks that it stabilizes that model. `matlab::lqgreg(kest, K)` takes a bare `K` the same way. |
| `estim`, `reg` with placed gains        | `design::observer(sys, [Ts,] design::ObserverPoles{p, …}, …)` → `FixedGainObserver` places the filter's error poles on the model that the options build (a disturbance model, a measured disturbance, delays). They are `eig((I − MC)A)`, the error poles of the current-form filter it runs. For a gain you have, pass `design::ObserverGain{.M}` instead, and the design checks that it is stable on that model. Among the options of `state_feedback` or `mpc`, `ObserverPoles` or `ObserverGain` takes the place of a `KalmanNoise` and gives the law's filter that gain. With `Poles` as the spec, the regulator is placed too. `matlab::estim` / `reg` build the state-space block from gains you have. |
| `pidtune`, `pid`, `pidstd`, `c2d` of a PID | `design::pid(plant, Ts, design::LoopShape{.crossover, .phase_margin})` → `PIDController`. The design certifies that the closed loop is stable as it runs, sampled at `Ts`, behind the loop's delay of a `design::InputDelay<N>{θ}`. On an `frd`, measured data, pass the `table()` of a `FrequencyResponseEstimator` as the plant. For gains you have, call `design::pid(design::Parallel{…}, Ts)`, or give `design::Standard{…}`. `matlab::pidtune` / `pid` / `pidstd` return continuous `PIDGains`, deployed with `matlab::c2d(gains, Ts)`. |
| SIMC, AMIGO, IMC, relay autotune, PI pole placement | Give the model, `Ts`, and the rule, in that order: `design::pid(design::FOPDT{.K, .L, .tau}, Ts, design::SIMC{.tau_c})` or `design::AMIGO{}`; relay-test data `design::Ultimate{.Ku, .Tu}` with `design::LoopShape{.phase_margin}` (or `AMIGO` when `.K` is given); a first- or second-order plant with `design::PolePlacement{.omega_n, .damping_ratio, .omega_i}`; or a first-order plant with `design::Poles{…}`, placed exactly at `Ts`. The options set the rest: `ActuatorLimits`, `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}`, `AntiWindup{.tracking_time, .limits}`, the loop's delay, `InputDelay<N>{θ}`, which `SIMC` and `AMIGO` add to `.L`, and the point the test ran at, `OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}`, for a law in absolute units. |
| Ziegler–Nichols, Ziegler Nichols, Cohen–Coon | `design::AMIGO{}` on an `FOPDT`, the robust PI that Åström and Hägglund fitted in revisiting Ziegler–Nichols' step-response method, or `design::SIMC{.tau_c}` on the same model: `design::pid(design::FOPDT{.K, .L, .tau}, Ts, design::AMIGO{})` |
| Closed-loop time constant, half rule | `design::SIMC{.tau_c}` on an `FOPDT`: left out, `tau_c` is the loop's dead time, Skogestad's own choice, tight control with good robustness, and a larger one is slower and more robust. A higher-order plant reduces to an `FOPDT` by Skogestad's half rule, by hand, or by `design::fit_fopdt` on its step response |
| `kalman`, `lqe`, `dlqe`, `kalmd`        | `design::kalman` is `design::observer` with a noise, under its usual name. It deploys as a `FixedGainObserver` (a fixed gain) or a `KalmanFilter` (which propagates `P` each tick). The noise is `design::KalmanNoise{.Q, .R}`, both fields required. On a continuous plant they are two different kinds of number, a density and a variance, as in the continuous-discrete Kalman filter ([why](architecture.md#noise)). `.Q` is a density that the design integrates over the period (Van Loan). `.R` is the variance of each reading: it is not a density, and no design scales it by `Ts`. From a datasheet's noise density and the noise bandwidth of the sensor's filter, it is `damp::reading_variance(asd, B)`. `matlab::kalmd` keeps MATLAB®'s `Rn/Ts`. |
| `extendedKalmanFilter`, `unscentedKalmanFilter`, `initialState`, `StateCovariance`, `Alpha`, `Beta`, `Kappa`, `residual`, `distance`, `likelihood` | `ExtendedKalmanFilter` and `UnscentedKalmanFilter`. `initialState` is `design::InitialEstimate{x0}`, `StateCovariance` is `design::InitialCovariance{.P0 = P0}`, and `Alpha`, `Beta`, and `Kappa` are the fields of `design::SigmaPoints`, all options after the noise. After an update, `nis()` is the normalized innovation squared νᵀS⁻¹ν (`trackingEKF`'s `distance` adds log det S to it) and `log_likelihood()` the log of `likelihood`. An `InnovationGate{.max_nis}` after `R` rejects a reading past a χ² threshold, and a `Measurement`'s member `residual(y, y_hat)` forms an innovation that wraps. |
| `estim` with an offset model, `setEstimator`, offset-free estimation | Pass a disturbance model (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or `CustomDisturbance`) to `design::kalman`, `state_feedback`, or `mpc` to estimate an unmeasured input or offset as a random-walk state. Its `.walk` is the covariance of that walk, which a Kalman filter reads. On a continuous plant it is a density in (units of d)²/s, so `d` drifts by `σ = √(q·τ)` in `τ` seconds. |
| Observer, `FixedGainObserver`           | `FixedGainObserver{design::observer(plant, Ts, spec, …)}` is one call for every way to get the gain. The spec is a noise, `design::KalmanNoise{.Q, .R}` (the Kalman gain), error poles, `design::ObserverPoles{p, …}` (placed), or a gain, `design::ObserverGain{.M}` (given). For an encoder sampled slower than the control tick, see [An encoder at a fraction of the tick rate](guide.md#an-encoder-at-a-fraction-of-the-tick-rate). |
| ESO, ADRC                               | `design::eso` → `ESO` (observer only); `design::adrc` → `ADRC`, a `StateFeedback` (ESO + state feedback).        |
| Anti-windup, saturation, `umax`         | Give any law's design a `design::ActuatorLimits`. The law clamps its command to it and holds its memory against the clamp, with nothing else to set. If a stage after the law clamps the command, call `back_calculate(u_sat)`. See [Limits and anti-windup](guide.md#limits-and-anti-windup). |
| MIMO anti-windup, loop pairing         | On an LQI or LQGI with several inputs, `design::IntegralAction{.Q, .paired_inputs = {j, …}}` pairs integrator `i` with input `j`: a clamp on an input holds its own integrator alone, as on a PID, so a free channel settles with no error while another input stays on its limit. Left out, each clamp goes to every integrator through the pseudo-inverse of their gain. |
| Bumpless transfer, manual mode, takeover | Call `law.track(u, …)` in place of `law.step(…)` on an LQ law, an MPC, or a SISO law while another source drives the plant. The next `step()` then starts from `u` on a law with an integral. An LQR, an LQG, a P, a PD, or an ADRC has nothing to preload: add `design::Handover{.fade_time}` to `state_feedback`'s, `pid`'s, or `adrc`'s options to start it from `u`, and to `pr`'s, or a lead-lag's whose last pole is at `z = 0`, for what their preload cannot hold. See [Bumpless transfer](guide.md#bumpless-transfer). |
| `mpcmove`, MPC constraints              | `design::mpc` → `MPC`, on the measured state or through a filter (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`). With `TrackedOutputs{}` (every output), a list of them, or a disturbance model among its options, it holds outputs at `y_ref` and ticks with `step(y_ref, m)`. A disturbance model, which needs a filter, also takes out the offset. With neither `TrackedOutputs` nor a disturbance model, it is a regulator, as `lqr` and `lqg` are: it ticks with `step(m)` and takes no `y_ref`. |
| `nlmpc`, `nlmpcmove`, nonlinear MPC | `design::nmpc<NP>(model, kTs, cost, OperatingPoint{…}, opts...)` → `NMPC`. Its cost is an LQR's, on the states and the inputs, and it takes one Newton step a tick |
| `ManipulatedVariables` Min/Max, RateMin/RateMax | Min/Max are `design::ActuatorLimits{.lower = {…}, .upper = {…}}`, and RateMin/RateMax are `design::ActuatorRateLimits{.lower = {…}, .upper = {…}}`, per second: MATLAB®'s per-sample RateMax divided by `Ts`. On `mpc` they are hard constraints on `u` and on `Δu` (the rate times `Ts`), and the QP has `Δu` rows only with an `ActuatorRateLimits`. On `state_feedback` they clamp the command and its change from the input applied last tick. A limit left out is unbounded. |
| `mpc` with a control horizon given as a vector, `m = [1 1 2 6]` | Pass `design::HoldSteps{1, 1, 2, 6}` to `design::mpc<NP, NC>`: `NC` entries, `NP` together. MATLAB® adds or cuts intervals where they do not sum to `p`, and Damp refuses them (`invalid_parameter`). `Ru` weights the input up to the first period of the last hold. |
| `ManipulatedVariables` Type, `'integer'` or `'binary'` | Pass `design::IntegerInputs{j, …}` to `design::mpc`. A `'binary'` input also has `ActuatorLimits` of 0 and 1. For a set of other values (`Type` as a vector), scale the input's column of `B` so that its steps are 1. `BranchBound.MaxIterations` is `design::QPIterations{n}`. |
| `OutputVariables` Min/Max, MinECR/MaxECR | Pass `design::OutputLimits{.outputs = {i, …}, .lower = {…}, .upper = {…}}` to `design::mpc`. The QP has rows only for the plant outputs you list, soft by default. `.softness` sets how soft, and 0 makes an end hard. |
| `setconstraint(mpcobj, E, F, G, V)`, mixed input/output constraints | Pass `design::CoupledLimits{.Eu = E, .Ey = F, .upper = {…}, .softness = {.upper = {…}}}` to `design::mpc`. A row and its negative are one row here with a `.lower` too. A row of inputs alone is hard by default, where MATLAB®'s `V` is 1. `.Edu` also limits the moves, as their rate per second. |
| `Weights.OV`, a reference on some outputs | `MPCCost::Qy` weights every output of the plant. `y_ref` is only on the outputs that the target holds: those in a `TrackedOutputs{i, …}`, or in a disturbance model's `.outputs`. The others are weighted toward their values at that steady state. `TrackedOutputs{}` holds every output. With neither a `TrackedOutputs` nor a disturbance model, the MPC is a regulator with no `y_ref`. The target holds at most one output per input. With more references than inputs, MATLAB® settles at a weighted least-squares compromise that holds none of them. Damp asks which outputs `y_ref` holds, so on a plant with more outputs than inputs you list them. A longer list, or `TrackedOutputs{}`, does not compile there. |
| `setterminal`, `Optimizer.MaxIterations` | The terminal cost is the default: the DARE solution for the MPC's own stage cost, which `design::DARECost{}` spells. `design::InvariantSet<NT_max>{.target_margin}` adds its terminal set, with room for `NT_max` rows. `design::TerminalCost{.Qy = …}` opts out to MATLAB®'s default before `setterminal`: the last step is weighted (by `MPCCost::Qy` with `TerminalCost{}`), and nothing past it. Every design certifies that its unconstrained loop is stable (`not_stabilizable` otherwise). `design::QPIterations{n}` sets the solver's iteration limit. |
| `ManipulatedVariables` Target           | `Ru` weights the input's distance from the steady-state target's input by default. `set_input_target(u)` on the runtime replaces that target, and `clear_input_target()` returns to it. |
| `setmpcsignals` MD, measured disturbance | Pass `design::MeasuredDisturbance{.Bd = Bd}` to `mpc`, `state_feedback` (any LQ law), `kalman`, `observer`, or `mhe`, with a continuous `Bd` when the design takes `Ts`. The target is then the steady state under `d` (`target_d` per unit `[d̂; d]`). The tick takes `d` after the reference and its feedforward: `step(y_ref, d, y)`. A filter takes `d` as a known input after `u`, so a disturbance model beside it estimates only the part you do not measure. A regulator holds every output at 0 under `d`, so on a plant with more outputs than inputs it does not compile. List the outputs to hold with `TrackedOutputs{i, …}`, at most one per input, and tick with `y_ref = 0`. For a row of `v` at each step of `mpcmove`, add `design::DisturbancePreview{}` to `mpc` and give the tick an array of `NP` values. For a row of `v` at each step of `mpcmove`, add `design::DisturbancePreview{}` to `mpc` and give the tick an array of `NP` values. |
| `mpcmoveAdaptive(mpcobj, x, plant, nominal, …)`, adaptive MPC | `design::adaptive(plant, [](const auto& plant) { return design::mpc<NP, NC>(plant, kTs, cost, opts...); })`, then `law.set_plant(plant)` when the plant changes, and `law.step(…)`. The nominal point is a `design::OperatingPoint` where it is at rest. Elsewhere the constant that the linearization leaves is a `MeasuredDisturbance` held at 1. |
| `ss(mpcobj)`, the MPC as an LTI block   | `res.to_state_space()` on `design::mpc`'s result is the law while no limit is active, as a block from `[y_ref; y]` to `u` with its filter in it (on a measured state, `y` is `x`). Close it around the plant to get the loop's poles, margins, and DC gain. `res.unconstrained_law()` is the QP's own part, from `[y_ref; d; x]` to `u`. |
| `imufilter`, `ahrsfilter`, `ecompass`, `ReferenceFrame` | `design::eskf_imu` and `eskf_marg` → `ESKFOrientationFilter` are Kalman filters as these are; `design::mahony`, `madgwick`, and `complementary` are the filters with one or two gains. Each is in NED by default, and `design::ReferenceFrame{NavFrame::ENU}` picks ENU. `align_orientation(accel, mag, frame)` is `ecompass`'s orientation, body to navigation frame. |
| `insfilterErrorState`, `insEKF`, `insfilterAsync` | `design::ins_eskf` with a `design::INSNoise{…}` → `INSNavigator`, an error-state Kalman filter of the orientation, velocity, position, and the IMU's biases, in NED by default. `predict(imu, dt)` at each IMU sample, and `update_position`, `update_velocity`, `update_heading`, or `update_pose` as each reading arrives. |
| `complementaryFilter`                   | `design::complementary({.tau})` → `ComplementaryFilter<T>`, with the accelerometer and the gyroscope. With a magnetometer, `design::mahony({.Kp, .Ki = 0})` is the same blend on rotations, with τ = 1/Kp. |
| `gyroparams`, `accelparams` `NoiseDensity` | `design::AttitudeNoise{.gyro_density}` and `design::INSNoise{.gyro_density, .accel_density}` take the same number, the datasheet's one-sided density N with the intensity N²/2, as `NoiseType` `"double-sided"`, the default. Kalibr's noise density and the Allan deviation at 1 s (IEEE 952) are N/√2: give √2 times them. The densities are required. |
| `lla2ned`, `lla2enu`, `lla2ecef`        | `ned_from_geodetic(p, origin)`, `enu_from_geodetic`, and `ecef_from_geodetic`, on WGS-84, the method `"ellipsoid"`, with the angles in radians. |
| `procest` ('P1D'), a step test's FOPDT | `design::fit_fopdt(t, u, y)` fits K·e^(−Ls)/(τs + 1) to the record; its `.model` and `.point` go to `design::pid` |
| `frestimate` with `frest.Sinestream`    | `design::frequency_response_estimator(spec, Ts)` on the `SteppedSineSpec` that `design::stepped_sine` runs; `settle_cycles` is `SettlingPeriods` |
| `quadprog`, `mpcActiveSetSolver`             | `design::solve_qp(H, f, A, b)`, the Goldfarb–Idnani dual active set, exact. On a tick, `WarmStartActiveSetSolver::On<NV, NI>`, which an `MPC` runs by default. |
| `mpcInteriorPointSolver`                 | `design::solve_qp_interior_point(H, f, A, b)`, or `InteriorPointSolver` named to an `MPC`: `MPC law{res, InteriorPointSolver{}}`. |
| `OSQP`, `linprog`                        | `design::solve_qp_admm(H, f, A, b)`, the ADMM of OSQP, which takes a zero `H` for a linear program. On a tick, `ADMMSolver` named to an `MPC`. |
| `tfestimate`, an FRF from a multi-sine  | `design::frequency_response_estimator(spec, Ts)` on the `MultiSineSpec` that `design::multi_sine` runs: every tone's point over whole periods of the signal |
| `idinput` ('prbs', 'sine'), an LFSR     | `design::prbs({.amplitude, .lfsr_order, .clock_period}, Ts)` → `PRBS`, a maximal-length sequence from a linear-feedback shift register; `design::multi_sine` or `design::schroeder_multi_sine` → `MultiSine` |
| `recursiveARX` of order one, a first-order plant online | `design::first_order_plant_estimator({.memory, .p0}, Ts)` → `FirstOrderPlantEstimator`, its K and τ from the ARX model's a and b |
| Extended Kalman Filter block with parameters among its states, or a Recursive Least Squares Estimator block on a regression of your own, ahead of an Adaptive MPC Controller | `design::parameter_estimator(model, nominal, Ts, noise, opts...)` → `PlantParameterEstimator`: the model function gives it the Jacobian, and a `design::adaptive` law its designs |
| `recursiveLS`, `ForgettingFactor`       | `design::rls<NP>({.memory = τ, .p0}, Ts, …)` → `RLS`. The forgetting is a memory `τ` in seconds, which gives MATLAB®'s factor `λ = e^(−Ts/τ)` per update (`RLSResult::lambda`). With `τ` left out, it never forgets. `design::ParameterLimits` projects `θ` into a box, and `design::InitialEstimate{θ₀, …}` starts it. For a first-order plant's `K` and `τ`, use `design::first_order_plant_estimator({.memory, .p0}, Ts)` → `FirstOrderPlantEstimator`. |
| `smooth` (`trackingEKF`), RTS smoother  | Include `damp/workbench.hpp` and call `sim::smooth(filter, u, readings)` on a `KalmanFilter`, an `ExtendedKalmanFilter`, or an `UnscentedKalmanFilter`. It runs the filter over the log, then smooths back on its factors, and returns the smoothed and the filtered estimates and covariances. |
| `fir1`                                  | `design::fir<MaxTaps>({.taps, .cutoff, .type, .window}, Ts)` → `FIRFilter` (cutoff in Hz). On the host, `matlab::fir1<MaxTaps>(n, Wn)` accepts MATLAB®'s filter order (`taps − 1`) and normalized cutoff `Wn` (`1` = Nyquist). |
| `hamming`, `hann`, `blackman`, `rectwin`, a FIR's window | `design::fir<MaxTaps>({.taps, .cutoff, .window = design::FIRWindow::Hamming}, Ts)`: `Rectangular`, `Hann`, `Hamming` (the default), or `Blackman`, with `.type = design::FIRType::Highpass`, `Bandpass`, or `Bandstop` for the other bands. `FIRSpec` gives each window's attenuation and transition width. |
| `movmean`, `dsp.MovingAverage`          | `MovingAverage<MaxN>{n}` averages the last `n` samples. `comb_notch_window(f, Ts)` gives the window that nulls a ripple at `f` and its harmonics. |
| `medfilt1`, a median filter             | `MedianFilter<MaxN>{n}`, the median of the last `n` samples, which drops a spike shorter than half the window. |
| `delayseq`, `dsp.Delay`, a delay line   | `Delay<MaxDelay>`, `set_delay(samples)` or `set_delay(seconds, Ts)`. For a delay in the plant, give the law's design an `InputDelay` or an `OutputDelay`. |
| `dsp.LMSFilter`, `nlms`, `lms`, an adaptive filter, interference cancellation | `NLMSFilter<MaxTaps>`: a FIR that learns its weights so that its output follows the desired signal, and whose error is that signal without what the input explains. |
| `srf`, SRF-PLL, dq-PLL, a grid PLL      | `ThreePhasePLL`, from `design::pll({.frequency, .omega_n, .damping_ratio}, Ts)`. |
| `dsogi`, `ddsrf`, DSOGI-PLL, DDSRF-PLL, a positive-sequence PLL | `DSOGIPLL`, from `design::pll(…, Ts, design::PositiveSequence{})`, which locks to the positive sequence of an unbalanced grid. |
| SOGI-PLL, a single-phase PLL            | `SinglePhasePLL`, from `design::pll(…, Ts, design::SinglePhase{})`. |
| `qsg`, a quadrature signal generator    | `SOGI`, or `MSTOGI` where the input has a DC offset: the signal band-passed about a frequency you give each tick, and the same signal 90° behind. |
| `fll`, SOGI-FLL, frequency tracking     | `SOGIFLL`, from `design::sogi_fll({.frequency}, Ts)`, which follows a tone's frequency from a starting guess. |
| `derivative`, `diff`, a rate from a noisy position | `design::exact_differentiator({.second_derivative}, Ts)` → `ExactDifferentiator`, from a bound on the second derivative. For a speed from an encoder's count, `design::encoder_tracker` → `EncoderTracker`. |
| `fft`, `dft`, `goertzel`, a spectrum line, a DFT bin | `Goertzel{f, Ts, block_size}`: one bin of the DFT at `f`, its amplitude and phase, a block at a time. For a whole spectrum, use a DSP library on the host. |
| `thd`, `rms`, harmonics, power quality  | `HarmonicAnalyzer<K>{f0, Ts, block_size}`: the fundamental and its harmonics up to `K`, with `thd()`, the fundamental's RMS `fundamental_rms()`, the harmonics' above it `total_harmonic_rms()`, and that of them all, `rms()`. |
| Fortescue, symmetrical components, sequence components | `symmetrical_components(abc)` on three phasors. On instantaneous values, `positive_sequence_ab(v, qv)` and `negative_sequence_ab(v, qv)` from the αβ vector and its quadrature, as a `DSOGIPLL` gives them. |
| `sosfilt`                               | `BiquadCascade` runs second-order sections, one sample per `step(x)`, and `Biquad` runs one section |
| `sos`, second-order sections            | `design::second_order_sections(tf, Ts)` makes them from `[b, a]` or a `ZPK` in z, for a `BiquadCascade` |
| `allmargin`, `margin`, `diskmargin` of a designed loop, `stability_margins` (python-control), `TuningGoal.Margins` | `design::loop_margins(plant, res)` gives the gain, phase, and delay margins, Ms, the balanced disk margin, and the bandwidth at each plant input; `design::Require{…}` among a design's options refuses one that misses them. |
| `bode`, `nyquist`, `margin`, `rlocus`   | Include `damp/workbench.hpp` and call `analysis::bode(L, w)` (its `gain_margin()` and `phase_margin()`), `analysis::loop_metrics(L, w)` for every margin and the peak sensitivity at once, `analysis::nyquist`, or `analysis::rlocus`. `matlab::bode` takes MATLAB®'s arguments. |
| `lsim`, `step`, `initial`, `forced_response` | On a model, `analysis::lsim`, `analysis::step`, and `analysis::initial`, on the host. On the law itself, with its limits and its delay, `sim::simulate_sampled` with the deployed tick. |
| `ode45`, `ode23`, `solve_ivp` | `sim::adaptive_solve<sim::DP45>(f, x0, {t0, tf})` (or `RK23`, `TRBDF2`), with `{.t_eval = …}` for the state at given times, `sim::fixed_solve<sim::RK4>(f, x0, {t0, tf}, h)`; one step on a target: `sim::RK4<NX>{}.evolve(f, x, t, h)` |
| `workbench`, host only | `sim::simulate_sampled`, `analysis::loop_metrics`, and the rest of Analysis and simulation, with `#include <damp/workbench.hpp>` on the host: `std::vector` results, the `matlab::` names, and plots. Firmware includes `damp/control.hpp` alone |
| `interp1`, `interp2`, 1-D Lookup Table | `LUT1D<N>{xs, ys}` and `LUT2D<R, C>{rows, cols, z}`, `constexpr`; `LUT3D` for three inputs, and `AdaptiveLUT1D` to learn the values |
| `REAL`, `DINT`, `TON`, `R_TRIG` (IEC 61131-3) | `plc::TON`, `plc::SR`, `plc::R_TRIG`, and the other `plc::` blocks, and the PLC types `plc::REAL` (float) and `plc::DINT` (int32_t) |
| Varying PID Controller, Lookup Table Dynamic, LPV System (Simulink®) | `design::schedule(points, design)` → `Law<kTable, float>`, with `law.set_schedule(p)` before each tick |
| Rate Limiter, Saturation (Simulink®) | `SlewLimiter{rate_up, rate_down}`, and `Bounds<N>::saturate(x)` or a law's `design::ActuatorLimits` |
| `linearize`, `linmod`, `findop`, `operspec`, trim | `design::linearize(f, h, design::OperatingPoint{.x = {…}, .u = {…}})`, or `matlab::linmod(f, h, x, u)`. Without an `OperatingPoint` it linearizes at the origin and about no point: a design on that result is the plain design, and it refuses a model whose output at the origin is not 0. To find a point where the model rests, use `design::trim(f, [h,] design::OperatingPoint{…}, design::FixedStates{i, …}, …)`. An operspec's Known states and inputs are `FixedStates` and `FixedInputs`, and its output targets go in the point's `.y`. `linearize` succeeds at any point and keeps the model's `ẋ` there as the result's `drift` (`linmod` drops it, and MATLAB®'s `linearize` keeps it with `StoreOffsets`). A design that takes the linearization as its plant refuses a point that is not at rest (`DesignStatus::not_at_rest`). You can linearize at the point a converged `trim` found. Where terms that cancel at the point round past the default bound, give `linearize` and `trim` a `design::RestTolerance{.drift = {…}}` (like Drake's `equilibrium_check_tolerance`, but per state). Or pass `lin.to_state_space()` with an `OperatingPoint` option, and state the point yourself. |
| ISR, `float`, no `malloc`               | Include `damp/control.hpp`, deploy with `Law<kRes, float>` or `.as<float>()`, declare the law `constinit`, and call `step()` in the interrupt. To retune from another task, see [Who owns a law](guide.md#who-owns-a-law). |

## Coming from MATLAB®

Keep the plant as a `StateSpace` (or `matlab::ss` / `tf`), and discretize it with `discretize` or `matlab::c2d`. Design the law with `design::state_feedback`. `matlab::lqr` and `dlqr` return a bare gain, as MATLAB®'s do, and no runtime takes one (`design::Gain{.K}` makes a law of it). Deploy with `Law<kRes, float>`, or with `LQR law{res.as<float>()}` for a design made at startup, and tick with `law.step(x)`. There is no `lsim` of a gain matrix on the MCU.

`[K,S,e] = lqr(sys,Q,R)` is `design::state_feedback(sys, design::LQRCost{.Q, .R})`. On a discrete plant it solves the DARE. On a continuous plant, with no options, it solves the CARE, and the result is a gain for analysis that no runtime runs. The law for a continuous plant is the sampled-data one, as `lqrd` designs it: `design::state_feedback(sys, Ts, design::LQRCost{.Q, .R})`.

- For integral action, add `design::IntegralAction{.Q}`, with its own weight on the integrators. The design builds the augmented plant.
- For actuator saturation, add `design::ActuatorLimits{.lower, .upper}`, and for a slew limit `design::ActuatorRateLimits{.lower, .upper}`.
- The law clamps to these limits and holds its integrators against them. With an `AntiWindup{.tracking_time}` among the options, the integrators unwind by back-calculation instead, as a PID's integral does.
- If a stage after the law clamps the command, report it with `back_calculate()`.
- The same options bound an MPC's `u` and `Δu` over its horizon, beside its `OutputLimits` and `StateLimits`.

A design's options come last in its call, in any order, and are recognized by their type.

## Coming from firmware

One object, one tick. Run the design at compile time or at startup. Do not solve a Riccati equation in the PWM interrupt.

```cpp
#include "damp/control.hpp"
constinit Law<kRes, float> law; // kRes from design::state_feedback with an IntegralAction
// ISR:
auto u = law.step(y_ref, x);    // or update / control / back_calculate / predict
write_pwm(u);                   // one input: a number
```

**PID:** call `design::pid(model, Ts, rule, opts...)` → `PIDController`. The model is an `FOPDT`, a relay test's `Ultimate`, a measured frequency response, or a continuous plant, and the rule is `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles{…}`. A discrete plant has its own period, so its call leaves out `Ts`: `design::pid(plant, rule, opts...)`, with `LoopShape`, or `Poles{…}` on a plant of one state. For gains you have, call `design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, Ts, opts...)`.

The limits are an option of the call, `design::ActuatorLimits{.lower = -12.0, .upper = 12.0}`, not extra ISR code. Only when a stage after the law clamps the command do you call `back_calculate()`. The actuator limits are all the anti-windup a PID needs: the integral holds against them, or unwinds over an `AntiWindup{.tracking_time}`. On a `::Tunable` or `::Dense` law, you can change gains and limits at run time, between ticks ([Who owns a law](guide.md#who-owns-a-law)). Read them, change them, and set them: `auto g = pid.gains(); g.Kp = 2.5f; if (!pid.set_gains(g)) { … }`.

## Coming from Python Control / SciPy

`control.ss`, `control.lqr`, and `control.c2d` map as in the MATLAB® table above. The frequency-domain helpers allocate (`std::vector`), so they are in the host-only `damp/workbench.hpp`. There is no Python runtime: you compile C++ and flash the tick.

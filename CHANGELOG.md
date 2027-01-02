# Changelog

All notable changes to this project are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project uses [Semantic Versioning](https://semver.org/) for tags.

0.x releases may break API without a deprecation cycle.
[API stability](docs/stability.md) says what changes in which release from 1.0 on.

## [Unreleased]

### Added

- The docs have a [gallery](https://wetmelon.github.io/damp/gallery.html) of the examples' 3D animations: an excavator, a flight simulator, a welding arm, and others, played in the browser (#929).
- The guide says [what a tick costs](https://wetmelon.github.io/damp/guide.html#what-a-tick-costs): the instructions that ten laws and filters execute on a Cortex-M4F, with their stack and RAM. `tools/run_ticks.py` counts a tick of your own (#380).
- A design report has each loop as matrices too, and `tools/check_report.py` checks its poles and margins again in python-control. `tools/run_ticks.py` compares the commands of a tick built for a Cortex-M4F with those of your PC's build (#565).
- `analysis::write_report` checks the loop at each point of a gain schedule and halfway between each two, its poles and its margins, on the plant that a function gives there, and names a nonlinear MPC's design (#565).
- The docs have a page of [errors](https://wetmelon.github.io/damp/errors.html): every `DesignStatus`, and every call that Damp refuses at compile time with the same call put right. A compiler's message pasted into the search finds it (#179).
- `design::nmpc<NP>` designs a nonlinear MPC, which plans on the plant's own equations inside its limits on every tick, in `float` and with a bounded amount of work (#458). `examples/control/swing_up/` swings a pendulum up with it.
- The motion pack, `damp/motion_pack.hpp`, opt-in outside `control.hpp`: motion profiles in `damp::trajectory` and robot kinematics in `damp::kinematics`, with their design calls in `damp::design` (#467).
- `design::trajectory(StartBoundary{…}, EndBoundary{…}, opts...)` plans a move of one axis or several, at compile time or at start-up: under a velocity and an acceleration limit it is trapezoidal, with a jerk limit an S-curve, both in the least time, and at `Times` of your own a polynomial, or a spline through `Waypoints`. `Trajectory` plays it on a clock (#462).
- A move under limits brakes within its `DecelerationLimit` and speeds up within its `AccelerationLimit` on every ramp, one that stops and turns back included (#499).
- An S-curve takes an acceleration at both ends: it plans in the least time from the state an axis has to a position, a velocity, and an acceleration. A start past its velocity limit eases its braking where that arrives sooner (#568, #691).
- `Law<kMove, float>` of a `constexpr` planned move, or of a cam, plays it from flash with only its clock, or its maps, in RAM, and `runtime_t<decltype(kMove), float>` names the player that holds the plan in RAM (#619).
- `Trajectory::set_profile` with a move planned from the state commanded last, `StartBoundary{ref}`, takes a new target on any tick, and under a jerk limit the acceleration goes on without a step. A plan takes a capped number of steps, about 35 µs in `float` on a 168 MHz Cortex-M4F (#568).
- Several axes go in a straight line from rest to rest, and from a moving start each on its own, in the first time that all of them can take; one `Trajectory` plays them, and takes new targets on any tick (#682, #684).
- `design::SnapLimit` ramps an S-curve's jerk instead of stepping it, for the few machines that the steps excite: a move of 85 mm at 0.5 m/s takes the time of the usual 15-phase profile, and a short one 4 % more (#686).
- `JerkLimitedAxis` follows a moving target online under the velocity, acceleration, deceleration, and jerk limits that a planned move takes, and `CamFollower` and `ElectronicGear` follow another axis (#463).
- `design::input_shaper(mode, Ts, design::ZVD{})`, or `ZV`, `ZVDD`, or `EI`, filters a command so that a flexible mode is left at rest, and deploys as its `Law` (#463).
- `design::cartesian_move` and `design::topp` plan a tool's path through your inverse kinematics within the `JointLimits`, slowed as a whole or time-optimal, and the move they give calls no inverse kinematics on the tick (#464). A path on which a joint jumps, as an angle that wraps at ±π does, is refused (#867).
- `trajectory::ToolPath{curve, side}` goes along any smooth curve with the tool perpendicular to it, for a weld, a bead of glue, or a cut, and `arm.follow(q_now)` is the inverse kinematics of a `SerialArm` for a path planner, through ±180° too. `SerialArm::inverse` also takes a `ToolAim`, a point and a direction that leave the tool's turn about itself free.
- `SerialArm` solves the forward and inverse kinematics and the Jacobian of an arm of any number of joints, from `design::serial_arm`, `design::arm_spherical_wrist`, or `design::scara_arm`; `FiveBar`, `RotaryDelta`, `LinearDelta`, `CoreXY`, `PolarMap`, `CartesianMap`, and `StewartPlatform` solve the other machines (#465).
- `design::serial_arm_pose` designs a filter that estimates an arm's joints from an IMU on each link, with sparse encoder, length, and position readings to correct it (#466).
- `design::LinkLevels{.angle_std = 0.1}` on `design::serial_arm_pose` keeps an arm's joints from drifting by the accelerometers of its links, with no other sensor on them (#880).
- `SerialArmPoseFilter` reports `nis()` and `log_likelihood()`, and `update_joint`, `update_position`, and `update_height` take an `InnovationGate{.max_nis}` last that rejects an outlier, a position whole (#649).
- `examples/motion/vehicle_teleop/` drives a tracked rover and a mecanum base from their sticks through `JerkLimitedAxis` (#463).
- `examples/motion/input_shaper/` stops a crane's load from swinging over a range of cable lengths, `examples/motion/coordinated_joints/` brings two motors to a line together and draws it in the least time, and `examples/motion/profile_gallery/` plots the profiles and the cams (#481).
- `examples/motion/gantry_crane/` moves a crane's swinging load while it hoists, in still air and in a gust: an LQR on a planned swing-free path, and an MPC that takes only the target and stops at the end of the track.
- `examples/motion/corexy/` prints a vase in the least time on a CoreXY machine whose belts stretch, with an LQG on each axis, and `examples/motion/six_axis_arm/` welds round two pipes with a six-axis arm under one LQG for its six joints. Each SIL writes a 3D animation of its machine.
- `kinematics::Posture{.joints, .weights}` in `SerialArm::inverse` and `follow` says where the spare joints of an arm belong, such as a rail under it or a seventh axis: of all the joints that reach the target, the nearest to the posture, inside every joint's limits. Without one, the path planners refuse most paths of such an arm, as its spare joints drift.
- `kinematics::mount(rail, arm)` makes one arm of an arm and what carries it: a rail, a turntable, or another robot.
- `examples/motion/arm_on_rail/` lays a 3 m bead of glue with a six-axis arm on a rail, in 3D beside the same machine with its rail left to follow the tool, which takes 1.5 times as long.
- The docs have a topic on overactuated systems: a force shared among more motors than it has axes, and the spare joints of an arm.
- `StewartPlatform::inverse` of a `PlatformMotion` gives each leg's length, speed, and acceleration in closed form, for the legs' feedforward.
- `examples/motion/flight_simulator/` is a cabin on a Stewart platform: a washout that no stick can drive past the legs' stroke, the legs' forces, and one LQG for the six. Its SIL plays a flight in 3D, and with `--live` you fly it in a browser with a gamepad or the keyboard.
- `examples/motion/excavator/` estimates a mini excavator's arm from an IMU on each link and drives its cylinders by its two sticks, to rest at their ends. Its SIL plays a dig in 3D, and with `--live` you drive the same firmware in a browser with a gamepad or the keyboard.
- `saturated()` on every law that keeps its last command says whether that command is at one of its limits, on u or on its rate. A law with an `ActuatorRateLimits` holds at most one more word for it (#590).
- `InnovationGate{.max_nis = 6.63}` among the options of `design::state_feedback` and `design::mpc`, with a `KalmanNoise`, puts every reading of the law's filter behind the gate: a glitch costs that reading alone, and the integrators hold for that tick (#590).
- `i_term()` on an LQ law with integral action reads the integrators' share of the command, as a PID's does (#590).
- `InnovationGate{.max_nis = 6.63}` beside the `RecursiveArrival` of a `design::mhe` puts every reading of the estimator behind the gate, with `nis()`, `log_likelihood()`, and `innovation()`. A reading that it rejects, or that is not finite, costs one tick instead of the ticks that a NaN spends in an ungated window (#549).
- `design::loop_margins(plant, res)` measures any linear law's loop on its plant, broken at each plant input: the gain, phase, and delay margins, the peak sensitivity Ms, the balanced disk margin, and the bandwidth, on a fixed grid that runs on the device as well as at compile time (#89).
- `design::Require{.phase_margin, .gain_margin_db, .delay_margin, .Ms, .disk_margin}` on `design::pid` (on a plant, a transfer function, an `FOPDT`, or an `Ultimate` by `AMIGO`), `design::lead`, `lag`, and `lead_lag` (on a plant), `design::smith_predictor`, `design::state_feedback`, `design::adrc` (on a plant), and `design::mpc` refuses a design whose loop misses a margin with the new `DesignStatus::margins_not_met`, so `static_assert(kRes)` fails when a plant change erodes them; the result carries the margins as `margins`, and a design without it computes nothing (#89).
- `design::loop_margins(FOPDT{…}, res)` and a `Require` on a PID tuned on an `FOPDT` take the dead time exactly, however many periods it spans, with no delay states to size (#89).
- `design::explicit_mpc<NR_max, NF_max>(res, ExplicitRange{…})` solves an MPC's QP offline over a range of [x; u_prev; d; y_ref], and `MPC law{ex}` then looks the command up in a `PiecewiseAffineLaw` in place of solving the QP: the online MPC's command, no iterations, and a worst-case time set by the regions (#140).
- `Law<kRes, T>` of a `constexpr` explicit MPC holds its table as a constant of the type, in flash and sized on the design's own regions; up to about 17 regions, a control horizon of 3 with limits on `u` alone, fit the default `constexpr` budgets of g++ and clang (#140, #564, #566).
- `examples/control/current_loop/` runs an explicit MPC on a 20 kHz current loop, its regions in flash, beside the online MPC it was solved from (#140).
- `QPStatus::OutsideRange` and `QPStatus::BetweenRegions` say that an explicit MPC took the nearest region's command for a parameter no region holds (#140).
- `design::schedule(points, design_fn)` builds a checked table of PID, LQ (LQR, LQI, LQG, LQGI), or filter designs (`design::kalman`, `design::observer`) over one scheduling variable, and its `Law<kTable, T>` interpolates their gains with `set_schedule(p)`, linearly and clamped to the grid, with the command kept continuous and a filter's estimate kept where it is as the gains move (#93).
- A table may hold designs about a different operating point at each grid point, as linearizations are: the law blends the plant's point and moves to it, a PID's I term taking back the move of u_op and a filter keeping its estimate absolute (#93).
- `analysis::write_report<T>(os, name, res, plant, design::Require{…})` writes a law's design report for review: its family, sizes, deployed values, limits, closed-loop poles, and margins, with PASS or FAIL checks recomputed from the plant, as text that diffs well, each part of a cascade or of another composite among them; `analysis::matches_golden` checks it against a committed copy, as `examples/control/cart_pole/cart_pole_report.cpp` does in `make` (#105, #565).
- `make` checks that `arm-none-eabi-g++` makes the cart-pole's design with the checksum that its committed report prints (#565).
- `damp::law_crc<T>(kRes)` is the CRC-32 of a design's values in the scalar its `Law` deploys in, one constant the firmware can log at boot or pin with a `static_assert`, the same value the design report prints (#105).
- An example, `examples/control/scheduled_speed/`, schedules a spindle's speed PI on the measured speed as the drive weakens the field, and its SIL checks the table holds one step response across the speed range where a fixed design does not, with no bump as the schedule sweeps (#93).
- `DesignStatus::not_schedulable` names a table whose designs differ in more than their gains: their sample period, limits, or integrated outputs (#93).
- `design::adrc` designs any order, and takes an `InputDelay` and an `OutputDelay` (certified on the delayed plant), a `MeasuredDisturbance`, a `DisturbanceLimits`, a `Handover`, and an `InitialEstimate`, since its law now runs on the LQ runtime (#91, #546).
- `design::adrc`'s result records the gains it was designed from, `adrc_gains` (ωc, ωo, and b₀, the plant's b₀ where it was left at 0), and a `set_gains` of a new b₀ at rest leaves the command where it was (#91).
- `examples/control/relay_autotune/` retunes a heater's PI on the unit with the design call its compile-time design used, keeps the old gains where the new ones miss a `Require`, and estimates the flash, the stack, and the instructions it takes on a Cortex-M4F (#92).
- `examples/control/signal_chain/` runs the blocks around a law: ADC counts to units with wire-break detection, a low-pass, a PI with its slew limit, and a valve's dead zone (#371).
- An LQ law or an MPC with an `InputDelay` also takes `x_ref` on its whole delayed model, the plant's states and then the delay states, as `StateFeedforward` and `OutputInverse` give it, and follows a moving trajectory exactly where the plant's states alone leave an error in a transient (#235).
- `design::trajectory` takes `Waypoints` under limits, and goes through them in straight lines whose corners a `CornerRadius` rounds off without a stop (#698).
- `design::control_allocation(B, ActuatorLimits{…})` shares the force a law asks for among more actuators than axes, with the least effort and inside each one's limits, and tells the law what they gave (#896).
- `design::fit_ring_down(y, Ts)` fits a mode's natural frequency and damping ratio to a recorded free vibration, and its `.mode` goes to `design::input_shaper` (#876).
- `design::pid(frf.table(), Ts, design::LoopShape{…})` tunes a PID on a frequency response measured on the plant, with no model between (#875).
- `design::MeasurementFilter{kLpf}` on `design::pid` puts the filter on the reading in the loop: `SIMC` and `AMIGO` take its lag as dead time, `LoopShape` and a `Require` the filter itself, and `design::loop_margins` measures any law on the output with it (#370).
- `design::lead`, `lag`, and `lead_lag` on a plant and `design::smith_predictor` take the `design::MeasurementFilter{kLpf}` too: the lead-lag designs set the gain so that the loop crosses at its `crossover` through the filter, and the predictor's delayed model has the filter's lag (#578).
- `set_gains(res)` installs a redesign on `PRController`, `LeadLagController`, `SMCController`, `STSMCController`, `ExtremumSeekingController`, and `RepetitiveController`, as on a PID: the limits and the memory stay, and a failed design, another sample period, or other harmonics is refused with nothing changed (#558).
- `design::lead`, `lag`, `lead_lag`, `adrc`, `pr`, `smc`, and `stsmc` take an `OperatingPoint`, as `design::pid` does, and the first four a linearization as the plant: the law reads and returns absolute values, and `set_operating_point(op)` moves it (#475).
- `design::Unset` names the type of a field left out, so an `IntegralAction` with only `.integral_max` can be named in full, `IntegralAction<design::Unset, 0, double>`, as a template on clang needs (#547).
- `design::prefilter(law, filter)` puts a filter on a law's reference, outside the feedback loop, and deploys as one `Law`: a low-pass, a biquad, or an FIR filter ahead of any SISO law, or of an LQ law or an MPC with one reference. A filter whose gain at DC isn't 1 is refused, as it would scale the setpoint (#434).
- `design::series(law, filter, ActuatorLimits{…})` puts a filter on a law's command and the actuator's limits after it, and deploys as one `Law`: a notch, a low-pass, or a lead section after any law with one command, which does not wind up behind the clamp (#433).
- `design::augment(law, terms..., ActuatorLimits{…})` adds a disturbance observer, a repetitive controller, a PR, or a lead-lag to a law's command behind one clamp, and deploys as one `Law` that winds none of its parts up (#432).
- `design::feedforward(law, ff, ActuatorLimits{…})` adds a feedforward of the reference, a gain or a filter, to a law's command behind one clamp, and deploys as one `Law` whose integral doesn't take the feedforward for a saturation (#432).
- `design::loop_margins` and `design::close_loop` take a law with terms added to its command (`design::augment`, `design::feedforward`), every term but a repetitive controller, and `design::dob`'s result has a `to_state_space()` from [u; y] to its estimate (#432).
- `design::actuator_map(law, ActuatorCurve{…}, DeadZone{…}, ActuatorLimits{…})` puts the inverse of an actuator's dead zone and gain curve after a law, and deploys as one `Law`: the limits are in the actuator's own unit, and the law's integral holds against them (#369).
- `examples/control/proportional_valve/` moves a hydraulic cylinder with an LQGI that asks for a flow, and `design::actuator_map` turns it into the valve's coil current: its SIL checks that the integrator holds at the coil's limit, and that a small move is not lost in the valve's overlap (#369).
- `examples/control/adaptive_cart/` follows a cart whose mass triples: an LQGI that designs itself again on the estimated mass, and a gate that keeps an estimate that drifts at rest out of it (#813).
- `reset(x)` on `FirstOrderSection`, `Biquad`, `BiquadCascade`, `LowPass`, and `FIRFilter` starts the filter at rest on x, such as a sensor's first reading, with no start-up transient (#434).
- `design::IntegerInputs{1}` on `design::mpc` makes the listed inputs take integer values, such as a relay or a number of stages beside a valve: each tick searches the integer plans within its `QPIterations`, and the command there is an exact integer inside the limits (#455).
- `design::HoldSteps{1, 1, 2, 6}` on `design::mpc<10, 4>` holds each planned move for that many periods (move blocking), so a few moves cover a long horizon and the tick solves a small QP (#454).
- `design::CoupledLimits{.Eu, .Edu, .Ey, .lower, .upper}` on `design::mpc` limits combinations of the inputs, moves, and outputs, such as a power budget that two actuators share or a two-axis current inside an octagon, and `set_limits()` moves them at run time (#454).
- `design::schedule` takes `design::mpc` designs too: the law runs the design of the grid point nearest `set_schedule(p)`, with an optional `design::SwitchHysteresis`, and the input applied, the estimate, and the limits carry over each switch, whose designs a `Law` holds in flash with one QP in RAM (#457).
- `design::per_channel(a, b, …)` lists one part for each channel of a law, so `design::series`, `prefilter`, and `actuator_map` take an LQ law or an MPC with several inputs or references, `design::Through{}` leaves a channel as it is, and `design::feedforward` takes a matrix from the references to the inputs (#809).
- `design::adaptive(plant, design_at)` takes a design as a function of the plant, and its law makes it again on a plant linearized or identified at run time, `law.set_plant(plant)`: adaptive MPC, and the same for an LQ law, a PID, a filter, or a composite (#458).
- `design::parameter_estimator(model, nominal, Ts, noise, opts...)` finds a plant's physical parameters while it runs, from the function that makes the model of them, for a `design::adaptive` law on the same function: `law.set_plant(fit.parameters())` (#813).
- `design::InputDisturbance{.walk = q}` on `design::parameter_estimator`, or an `OutputDisturbance` or a `PlantDisturbance`, estimates a load beside the parameters, `disturbance_estimate()`, so that a slope does not read as mass; a `DisturbanceLimits` bounds it (#816).
- `MHE::set_gains(res)` installs a new `design::mhe` on a running estimator, for a plant linearized or identified again at run time: the window's readings, the estimate, and the limits in force stay. `design::adaptive` takes `design::mhe` too (#810).
- `MPC::set_gains(res)` installs a new `design::mpc` on a running law: the limits in force, the last command, and the estimate stay, and a design that failed changes nothing (#458).
- `design::DisturbancePreview{}` on `design::mpc` lets a tick take its measured disturbance at each period of the horizon, `step(y_ref, d_ahead, m)` with a `MeasuredPreview`, so that the plan acts ahead of a road grade or a planned load (#454).
- `design::mpc` takes `design::BrysonWeights{.y_max, .u_max, .du_max}` too, the largest acceptable value of each output's error, input, and move, for the same design as the `MPCCost` it stands for, and a `.u_max` left out weighs nothing there and on `design::state_feedback`, which refused it (#521, #702).
- A limit's end, and a field of an `OperatingPoint` or a `RestTolerance`, takes a bare number for one input, state, or output: `design::ActuatorLimits{.lower = -24.0, .upper = 24.0}`, `design::OperatingPoint{.x = {1.0, 0.0}, .u = 2.0, .y = 1.0}` (#588).
- A limit whose size is spelled, `ActuatorLimits<2>{.upper = {5.0}}`, does not compile with fewer entries than that: the others were 0, a limit nobody wrote (#588).
- `sim::AdaptiveOptions::t_eval` gives an adaptive solve's state at the times you list, as SciPy's `solve_ivp` does, in place of every step: `sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0}, {.t_eval = {0.0, 1.0, 5.0, 10.0}})` (#541).
- `KalmanFilter::set_measurement_noise(R)`, and `set_process_noise(Q)` on `ErrorStateKalmanFilter`, `ESKFOrientationFilter`, and `DelayedINSNavigator`, replace the noise at run time, false with nothing changed for one that is not a covariance.
- `design::InitialEstimate{x0}` takes a `ColVec`, on every design and filter that takes the option.
- `design::mhe` with a `RecursiveArrival` takes an `InitialCovariance`, the P₀ it starts from and `reset()` returns to, as `reset(x0, P0)` does at run time (#707).
- `KalmanFilter::predict(u, Phi)` takes the transition of each period, dense or on a `PatternMatrix`, with an optional noise and input matrix of the period, so a linear model whose A changes at run time no longer needs an `ExtendedKalmanFilter` (#526).
- A filter's tick takes a `ConstMatrix` wherever it takes a matrix it multiplies by: `eskf.predict(F, dt)`, its H and its reset's G, and a `KalmanFilter`'s Φ, B, C, and D. An `ErrorStateKalmanFilter` of 6 states then predicts in about a quarter of the instructions.
- `KalmanFilter`, `ExtendedKalmanFilter`, and `UnscentedKalmanFilter` take `reset(x0)`, a restart from an estimate with the P₀ of the filter's start (#589).
- `KalmanFilter` and `FixedGainObserver` take a gate in `step(y, u, {.max_nis = 9.21F})`, and report their `sample_time()` (#590).
- `ErrorStateKalmanFilter`, `ESKFOrientationFilter`, and every update of `INSNavigator` report `nis()` and `log_likelihood()` and take an `InnovationGate{.max_nis}` that rejects an outlier, and the two that form the innovation themselves give it as `innovation()` (#540).
- `ExtendedKalmanFilter::step` and `UnscentedKalmanFilter::step` take an `InnovationGate` as their last argument (#540).
- `LateReadings filter{ekf, Lookback<N>{}, h1, h2}` runs an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` whose readings may arrive late: `update(h, y, R, age)`, the age in seconds, applies one at the time it was taken, up to N predicts back, and gives the estimate the filter would have had with every reading on time (#534).
- `DelayedINSNavigator nav{INSNavigator{kDesign}, Lookback<10>{}, 0.02F}` applies a GNSS fix that arrives late at its epoch: each update takes the reading's age in seconds, `state()` stays the state now, and no tick runs the lookback again (#636).
- `plot::plot_simulation` marks events with labelled lines across its rows, draws a time window of the runs, labels time in milliseconds, and leaves out a row the runs hold nothing for (#484).
- `design::smith_predictor` takes a `Handover`, its primary PID's: after a `track()` a P or a PD starts from the input applied and fades to its own command (#707).
- [docs/stability.md](docs/stability.md) says what a version number promises from 1.0 on, for everything but motor control: what is covered, how a name is deprecated, and what a minor release may still change.
- The docs have every design function on one page, [API at a glance](https://wetmelon.github.io/damp/at-a-glance.html): its call, the specs it takes, and its runtime, then the main options, the calls you make while a law runs, and the units.
- `design::foc(motor, Ts, {.bandwidth})` designs a motor's two current loops from its model, and deploys as `Law<kLoops, float>`, whose tick divides nothing (#276, #340).
- `motor::WindingTest`, `EncoderTest`, and `FluxTest` measure a synchronous motor on the drive that will run it: its R, L_d, and L_q at standstill, its encoder's direction, pole pairs, and offset, and its magnets' flux (#474).
- `damp/motor_pack.hpp` includes the motor pack (#474).
- `examples/motor/servo_drive/` is a servo drive in one tick, from a target to the duties of the inverter's legs, and its SIL runs it on the switched motor (#474, #481).
- `power::ThreePhaseVSI` and `power::BipolarHBridges` turn a voltage command into duties, with the gate driver's dead time compensated, and say what voltage a current loop may ask for; `power::pwm_center_aligned_ccrs` turns the duties into a timer's compare levels. They are in the power pack, `damp/power_pack.hpp`, opt-in outside `control.hpp` (#468, #471).
- Every duty map of the power pack gives the voltage it applied as `.v_sat`, for the `back_calculate` of the law in front of it, a `design::cascade` or a PID per axis ([Power electronics](https://wetmelon.github.io/damp/group.power-electronics.html)) (#471).
- `thermal::JunctionEstimator` estimates a junction temperature from a case reading, a `power::FETLossModel`, and a thermal network (`thermal::foster_network` or `thermal::cauer_network`), and `thermal::Derating` derates a current on it (#468).
- `power::BuckModel` and six other DC-DC converters (boost, inverting and four-switch buck-boost, Ćuk, SEPIC, and Zeta) are averaged models for `design::linearize`, whose result every design takes as its plant (#469).
- `power::BuckMap`, `BoostMap`, `BuckBoostMap`, and `FourSwitchBuckBoostMap` turn the average voltage across the inductor into the duty, so a current loop has one plant at every input and output voltage (#469).
- `power::ThreeLevelLegs` runs the PWM of one or more NPC, T-type, or ANPC legs on a split bus, two duties for each leg, and its `NeutralPointBalance` keeps the midpoint at half the bus without taking voltage from a command (#470, #479).
- `power::HalfBridgeMap` and `power::TotemPoleMap` turn a voltage into the duties of a half-bridge inverter and of a totem-pole power-factor corrector, whose current loop keeps one sign convention through the whole line cycle (#470).
- `examples/power/` has a boost converter, a totem-pole power-factor corrector, and a three-level grid inverter, each against its circuit simulated switch by switch. `sim::simulate_pwm_period` steps such a circuit through a PWM period, dead time included, in your own simulation too (#480).
- `thermal::cauer_ambient_network` models a stack of layers in absolute temperature, for a `design::kalman` that estimates the junction from a reading elsewhere (#468).
- `motor::PMSMModel`, `InductionMotorModel`, `DCMotorModel`, `SEPEXModel`, and `StepperModel` are models of motors for `design::linearize`, whose result every design takes as its plant, and `motor::RigidLoad` and `TwoMassLoad` are what they turn (#472).
- `design::flux_observer` finds a synchronous motor's angle and speed from its voltages and currents, without a sensor, with or without saliency ([Motor estimators](https://wetmelon.github.io/damp/topic.motor-estimators.html)) (#473).
- `motor::take_position` moves the position out of a filter into a `MultiTurn`, so a shaft's position stays exact in `float` over any number of turns (#473).
- `design::pll` on three phases follows a signal through 0 Hz with a `FrequencyLimits` whose `.lower` is 0 or below, and `ThreePhasePLL` takes the vector αβ in `step`, and a phase and a frequency to start from in `reset` (#473).
- `current_reference(torque, speed, limit)` of a motor's model gives the current that makes a torque with the least loss, and weakens the field above the base speed, inside the inverter's voltage and current; `peak_torque` gives the torque-speed curve (#472).
- `motor::bus_current_ceiling` keeps a battery's current inside its limits, `motor::HallDecoder` and `six_step` run a brushless motor on Hall sensors, and `motor::CoggingCalibration` measures a cogging torque for a feedforward (#472).

### Changed

- **Breaking:** an inverter's modulation is in `damp/power/modulation.hpp`, in `damp::power`, and `damp/motor/modulation.hpp` is gone. Its schemes are `PWMScheme::SVPWM` and on, and `Modulator` is `ThreePhaseVSI` ([migrating_0.8](docs/migrating_0.8.md)) (#468).
- **Breaking:** `damp/motor/spm.hpp` is gone: `motor::PMSMModel` in `damp/motor/pmsm.hpp` has its formulas, for motors with and without saliency, with a shaft's speed in turns/s. `motor::constant_power_torque_limit` is gone too ([migrating_0.8](docs/migrating_0.8.md)) (#472).
- **Breaking:** `motor::FOController` is built from `design::foc`, and its tick is `step(i_ref, i, speed, v_max)`, with the shaft's speed in turns/s and no period. Past the longest voltage the d axis keeps its part, where both were scaled. `voltage_circle_radius`, `decoupling_feedforward`, `DqCommand`, and the plant inversion are gone ([migrating_0.8](docs/migrating_0.8.md)) (#276).
- An MPC whose every input takes integer values (`IntegerInputs`) finds its best plan about 40 times faster, and keeps no room for the search in the law. One of its `QPIterations` is now a node of a sphere decoder in place of a whole QP, and left out they are 256 for each move in place of 16: a design that gives its own needs a larger number (#456).
- **Breaking:** acronyms in a type's name are in capitals, `FIRFilter`, `INSNavigator`, and `LQShape`, and `mat::eigenvalues`, `mat::lu`, `mat::qr`, `FrictionSpec`, and a FIR's `.taps` have the names their siblings had ([migrating_0.8](docs/migrating_0.8.md)) (#838).
- **Breaking:** `InnovationGate` is `design::InnovationGate`, as every option is; braces after a reading, `{.max_nis = 9.21F}`, stay as they are ([migrating_0.8](docs/migrating_0.8.md)) (#590).
- **Breaking:** an `AdaptationGate` takes its settings by name, `AdaptationGateSpec{.max_step, .min_confidence}`, and can also wait for a set that has settled, `.settled_count`, and that is worth a new design, `.worthwhile_share` ([migrating_0.8](docs/migrating_0.8.md)) (#817).
- **Breaking:** `design::cascade(outer, inner, opts...)` runs an outer law around an inner one, of any kind and any number of inputs, as one `Law`, and replaces the runtime `Cascade<Outer, Inner>` of two SISO laws. It takes the inner law and the ticks from `design::close_loop`'s model, and an outer channel holds while a limit keeps it off its command, one on a state or an output inside the inner law included, but no longer for a limit on another input. `design::Separation{.min_ratio}` refuses one whose inner loop is not that many times faster than its outer loop (#88).
- **Breaking:** one name for one thing: a law's filter is `.estimator` in its design's result as on the law, `QPIterations` takes `.max_iterations`, and the maps of a `StateFeedforward` and an `OutputInverse` are private.
- **Breaking:** the functions on a linear model take one `StateSpaceModel Sys` in place of six sizes, and a result that holds a model is named by its type, `DiscretizationResult<StateSpace<2, 1, 1>>`; a call changes only where it spells the sizes.
- **Breaking:** `Law<kRes, T>` of an MPC holds its QP's data in flash, and in RAM only its memory and the limits that `set_limits` moves: a sixth of the RAM or less on the examples. On a measured state it no longer takes a design assigned to it, which `::Dense` does (#487).
- **Breaking:** `Law<kRes, T>` of an MHE holds its QP's data in flash too, a ninth of the RAM on the balancer's estimator, and an MHE without a `RecursiveArrival` factors nothing on a tick. A design made at start-up, or one that is assigned to, deploys as `::Dense` (#487).
- `design::mhe` refuses (`singular`) a design with a window that does not factor while it fills, where its estimator refused those first readings, and one deployed in `float` refuses none of them (#487).
- **Breaking:** an MPC given a `Preview` of `y_ref` puts its terminal cost and an `InvariantSet` about the last value, held after the horizon, where they were about the first and a short horizon pulled the plan back toward it. The commands of every law that is given a preview change (#673).
- **Breaking:** an MPC's `Ru` weighs the input at every step of the horizon, where the last move's was weighed once however long it is held. The commands of a design with an `Ru` and `NC < NP` change (#726).
- **Breaking:** a `frequency` is in Hz: `design::PRSpec` and `design::RepetitiveSpec` take `.frequency` in Hz where `.w0` was in rad/s, `set_frequency` on their runtimes takes Hz, as a PLL's `frequency()` gives it, and the PR's `.wc` is `.bandwidth` ([migrating_0.8.md](docs/migrating_0.8.md)) (#586).
- **Breaking:** a quantity has one name and one unit: a phase is in degrees (a lead's `.phase_boost`, an ESC's `.demodulation_phase`, and the `.phase` of a tone and an `FRFPoint`, which were in radians), a pair of poles is `.omega_n` and `.damping_ratio`, and a filter's corner its `.cutoff`. `design::adrc` and `design::eso` take an `ADRCSpec` and an `ESOSpec`; the table is in [migrating_0.8.md](docs/migrating_0.8.md) (#708).
- **Breaking:** one name has one meaning, with every unit as it was: a `.wc` is a `.crossover` or a `.bandwidth`, a `.wo`, a `.q_bandwidth`, and an encoder tracker's `.natural_frequency` a `.bandwidth`, a PLL's `.omega_n`, a peak in rad/s `.omega`, and a frequency in Hz has no `_hz`. `EncoderTracker::velocity()` is the velocity in counts/s, `AdmmSettings` is `ADMMSpec`, and an extremum seeker's estimate is `optimum()`, bounded by `design::OptimumLimits`; the table is in [migrating_0.8.md](docs/migrating_0.8.md) (#586).
- **Breaking:** the headers of test signals, frequency responses, relay tests, RLS, and the other identification moved from `damp/estimation/` to `damp/identification/`, for code that includes them by name ([migrating_0.8.md](docs/migrating_0.8.md)) (#512).
- **Breaking:** an `MPCCost` reads its weights in order, and one left out ahead of another is written `{}`, `MPCCost{.Qy = {}, .Rdu = 0.1}`. Inside a template, clang dropped a weight set to a literal, and the design could run on the default weights without a word (#751).
- **Breaking:** `design::discretize_lqr_cost` and `design::discretize_process_noise` are gone: `design::state_feedback`, `mpc`, `kalman`, `observer`, `mhe`, the EKF, and the UKF take a continuous cost or noise and integrate it over the period themselves (#549).
- **Breaking:** a limit names its ends, `ActuatorLimits{.lower = -12.0, .upper = 12.0}`, on every limit option: `ActuatorLimits{12.0}` does not compile, where it was a command of at least 12 ([migrating_0.8](docs/migrating_0.8.md)) (#825).
- **Breaking:** a `Bounds` names its ends too: `Bounds<1>{12.0}` does not compile, where it was the box from 12 up. `Bounds<1>::symmetric(12.0)` is ±12 ([migrating_0.8](docs/migrating_0.8.md)) (#827).
- **Breaking:** a `.softness` names its ends, `{.lower = {0.0}, .upper = {0.0}}`: `.softness = 0.0` does not compile, where it made the lower end hard and left the upper one soft ([migrating_0.8](docs/migrating_0.8.md)) (#823).
- **Breaking:** `SOGI::step` and `MSTOGI::step` return `.in_phase` and `.quadrature`, `to_axis_angle` returns `.axis` and `.angle`, and a point of `design::steinhart_hart` is `{.resistance, .temperature}`, each a `std::pair` before ([migrating_0.8](docs/migrating_0.8.md)) (#832).
- **Breaking:** the price of an MPC's soft limits is an option, `design::SlackWeight{1e6}`, in place of `MPCCost::slack_weight` (#702).
- **Breaking:** `EncoderGateConfig` is `EncoderGateSpec`, and `sim::EventSimConfig` is `sim::HybridSimulationOptions` (#558).
- **Breaking:** passing `Ts` to a design means a sample and hold at `Ts`, on every design alike: `LoopShape`, `PolePlacement`, `design::pll`, `design::encoder_tracker`, and `motor::current_loop_pi` compute their gains on the plant sampled that way, so the poles and the phase margin come out as asked at any `Ts`, where they were the continuous plant's.
- **Breaking:** `design::lead`, `lag`, and `lead_lag` place their sections for the law sampled at `Ts`, with a plant or without one, and set the gain on the plant sampled that way, so the lead's phase peak and the loop's crossover are where you ask at any `Ts`, where they were the continuous law's. A crossover at or above the Nyquist frequency is refused with `invalid_parameter` (#578).
- **Breaking:** `SIMC` and `AMIGO` on an `FOPDT` add the hold's half period, Ts/2, to its dead time. Remove an `InputDelay{0.5 * Ts}` that stood for it.
- **Breaking:** `SIMC`'s `.tau_c` left out is the loop's dead time, Skogestad's own choice, with a gain margin of about 3, where it was 0, the most aggressive tuning. Write `.tau_c = 0.0` to keep the old gains (#546).
- **Breaking:** an `InputDelay` is what comes on top of the hold, in every design: 1 Ts for a loop ticked in a PWM interrupt, where the docs asked for 1.5 Ts. A design that types 1.5 Ts is now for 2 Ts in all.
- `AMIGO` takes an `FOPDT` with no dead time, and `design::encoder_tracker` any bandwidth: neither is refused with a period too long for a continuous formula.
- **Breaking:** `set_gains(res)` follows one rule on every law, observer, and scheduled table. An LQ law, an observer, an ESO, or a table that runs refuses a design for another sample period, where it went on at the new one, and one with no design yet starts with the design's limits, where an LQ law's command was then unbounded (#716).
- **Breaking:** the last command is `last_command()` on every law that keeps it: an LQ law's and an MPC's `applied()` has that name now, and reads what it did, and an LQR with an `ActuatorRateLimits` has it too ([migrating_0.8](docs/migrating_0.8.md)) (#590).
- A `SwitchedController` of LQ laws about an operating point starts from its u, as one of SISO laws does (#590).
- `sample_time()` is on every LQ law and on `ESO` (#716, #590).
- **Breaking:** the setters of an estimator's state, covariance, and start (`set_state`, `set_error_state`, `set_covariance`, `reset(x0)`, and `reset(x0, P0)`) are `[[nodiscard]] bool`, false with nothing changed for a value that is not finite or a covariance that is not one, where most took it or left the filter not `valid()` (#589).
- **Breaking:** the `reset(x)` of the filters (`Biquad`, `BiquadCascade`, `FirstOrderSection`, `LowPass`, `FIRFilter`, `ExactDifferentiator`, `SOGIFLL`), of `SlewLimiter`, and of `PhaseUnwrapper` is `[[nodiscard]] bool` too, false with nothing changed for a value that is not finite (#707).
- **Breaking:** the `RecursiveEstimator` and `ResetsEstimate` concepts ask for that bool, and `RecursiveEstimator` for `reset(x0)` too: a filter of your own returns whether it restarted (#589).
- `innovation()` on `KalmanFilter` and `FixedGainObserver` gives the innovation of a reading its gate rejects, as `nis()` does, where it kept the last one taken (#590).
- `abs()` of an αβ, dq, or pq pair, a SOGI's and a Goertzel's amplitude, `decode_sincos`, and an MPC's active set take their lengths without `hypot`'s division, about a quarter of its instructions on a Cortex-M4F: their squares can't overflow (#690).
- **Breaking:** `design::adrc` places its sampled loop's poles at the exact image of the bandwidth ωc, where it applied the continuous PD gains to the sampled loop, so commands differ from before by up to a few percent; to keep the old poles, place them yourself with `design::state_feedback` on the chain, its `Poles`, `ObserverPoles`, and an `InputDisturbance` (#91).
- **Breaking:** `design::adrc` returns a `StateFeedbackResult` that runs as `ADRC`, an alias of `StateFeedback` that takes only its designs, in place of `ADRCResult` and `ADRCController`: it retunes with `set_gains(design::adrc(…))`, reads its estimate with `state_estimate()` and `disturbance_estimate()` (f̂ / b₀), and its limits are its design's options, as on every law ([migrating_0.8](docs/migrating_0.8.md)) (#91).

- An LQ law with a disturbance model (an LQG with an `InputDisturbance`, an ADRC) reads its filter's estimate as it is instead of moving an anchor each tick, and a `constexpr` design's Law folds d̂ into its target's gain: the LQG reference tick on a Cortex-M4F takes a third fewer instructions and cycles, and its filter holds no anchor in RAM.
- An LQ law's tick called without `x_ref` and `u_ref` builds no zeros for them: at `-Os` a `Law`'s LQI tick on a Cortex-M4F is about 30% fewer instructions, with no `memset` (#506).
- `UpdateStatus` has its own header, `damp/estimation/update_status.hpp`; `control.hpp` and the headers that had it still bring it in (#512).
- **Breaking:** a law's or an estimator's limits are set at run time as its design's options: `law.set_limits(design::ActuatorLimits{…})` changes that limit and keeps the others, and `actuator_limits()` returns it. `limits()` and the structs it returned (`PIDLimits`, `PRLimits`, `ESCLimits`, `SMCLimits`, `STSMCLimits`, `LeadLagLimits`, `SwitchedLimits`, `DOBLimits`, `RLSLimits`, `RelayLimits`, `StateFeedbackLimits`, `ObserverLimits`, `MPCLimits`, `MHELimits`) are gone, on every law and estimator (#701, #591).
- **Breaking:** `IntegralLimits` is a design option of `design::pid`, `pr`, `smith_predictor`, and `state_feedback`, and bounds the integral's own share of the command, one range per input, on every one of them. It replaces the `.limits` of `AntiWindup`, which on a PID about an operating point counted `u_op`, and of `IntegralAction`, which bounded `ξ` (#701).
- **Breaking:** `AntiWindup` holds `.tracking_time` alone, and `design::state_feedback` takes it for its integrators in place of `IntegralAction::tracking_time` (#701).
- **Breaking:** `SetpointWeights{.b}` beside an `IntegralAction` sets the share of `y_ref`'s feedforward, in place of `IntegralAction::reference_weight` (#701).
- **Breaking:** `StateLimits` with `.outer` replaces `DemandLimit` on `design::state_feedback`, and clamps the state's whole reference, its target or `x_ref` included. The nested `DemandLimits` is gone: an `IntegralLimits` holds the integral's share (#701).
- `MPC` and `MHE` have `sample_time()`, the period of their design (#590).
- A `LoopShape` PID and `stability::is_stable` on a discrete model judge a `float` loop's stability without an eigenvalue solver: the design takes 14 kB less flash on a Cortex-M4F at `-O2`, and a loop with states in unlike units is judged right closer to the unit circle (#576).
- A continuous `float` model's stability takes no eigenvalue solver either: a PID with a second-order `design::MeasurementFilter`, designed on the device, takes about 6 kB less flash on a Cortex-M4F at `-O2`, and a fourth-order low-pass with a cutoff near 1 mHz is no longer refused as unstable (#640).
- **Breaking:** `ESO::disturbance_estimate()` is in the units of the input, f̂/b₀, as every other estimator's is, so `u − d̂` cancels it; f̂ is the last entry of `state()` (#587).
- **Breaking:** an `ExtendedKalmanFilter`, an `UnscentedKalmanFilter`, a `KalmanFilter`, and a `FixedGainObserver` built from a model take their start as `design::InitialEstimate{x0}` and `design::InitialCovariance{.P0 = P0}`, in any order and each alone, where they took x0 and P0 by position ([migrating_0.8.md](docs/migrating_0.8.md)).
- **Breaking:** `design::SigmaPoints{.alpha, .beta, .kappa}` replaces `UnscentedParams` among an `UnscentedKalmanFilter`'s options, and `sigma_points()` replaces `params()`.
- **Breaking:** an `ErrorStateKalmanFilter` is built from a `design::KalmanNoise{.Q = Q}` and an `InitialCovariance`, its size deduced, and `ErrorStateKalmanFilterConfig` is gone.
- **Breaking:** every filter reads its noise with `process_noise()` and `measurement_noise()`, where the names said a density or a covariance.
- **Breaking:** `disturbance_estimate()` is a number where there is one disturbance, on an LQG, an LQGI, an ADRC, an MPC, a `KalmanFilter`, a `FixedGainObserver`, and an `MHE`: drop the `(0)`, and write `ColVec{est.disturbance_estimate()}` in code for any number of them (#587).
- A `constexpr` PID on an `FOPDT` with a `Require` takes about half the compile-time operations, so one with a `MeasurementFilter` too fits g++'s default `-fconstexpr-ops-limit` (#577).
- A call without its `Ts`, its horizons, or its window, and an EKF's or a UKF's `.Q` that doesn't fit its model are refused with what to write, in place of `no matching function` or a bare status (#592).
- A `Require` on `design::smith_predictor` costs the same whatever its delay: a `constexpr` one with 20 delay states fits g++'s default `-fconstexpr-ops-limit`, and one designed on a Cortex-M4F takes about half the flash (#646).
- `MHE::set_state(x)` moves the estimate and keeps its covariance, as on every other estimator, and `MHE::reset(x0)` returns false on an estimator that is not `valid()` (#725).
- **Breaking:** `MHE::reset(x0)` is `[[nodiscard]] bool`, false with nothing changed for a state that is not finite, as `reset(x0, P0)` now is for that state or a P0 that is not symmetric (#589).
- An MHE with active limits ticks in about a third of the time, a window of 10 with 6 active-set steps on the host, and an MPC with active limits a little faster: the active set holds the directions of the active limits alone (#500).
- `design::solve_miqp` takes about half the time with 12 integers: it factors H once, and starts each relaxation from the active set of the one it was split from (#455, #486).
- `sim::FixedStepSolver` with `DP45` or `RK23` reuses each step's last stage, so a step costs one evaluation of f less and gives the same states (#541).
- With a magnetometer, `ESKFOrientationFilter::last_status()` covers both sensors: it is `refused` or `rejected` when either reading was, where it gave the magnetometer's alone (#540).
- `make` reads the estimate fence in clang's code for a Cortex-M7 too, and `make codegen-release-check` in TI's compilers' for a Cortex-R5F and a C29 (#493).
- The estimate fence check counts a tick's fences, so one that runs two fenced updates no longer passes with one of them gone (#610).
- `constexpr` designs with an `OutputDelay` or a `CustomDisturbance` and `design::mhe` need fewer compile-time operations, up to 17% fewer for an MPC with both, with bit-identical results (#438).
- `constexpr` LQG, LQGI, MPC, and MHE designs on a continuous plant need fewer compile-time operations again, 36% fewer for an LQGI with both delays. Their results move by rounding only (#660).
- The configuration page compares the fast trig's accuracy, size, and estimated cycles with CMSIS-DSP, SLEEF, and CORE-MATH ([#488](https://github.com/Wetmelon/damp/issues/488)).
- The docs have topics of their own for cascade control, adaptive control, and stability margins, and Scalar math and rotations says which math backends there are. Links to the old pages still work.
- The option matrices say which options need others, and the call builder on a design's page offers an option once what it needs is chosen (#730).
- `DAMP_MATH_BACKEND_DAMP`'s `float` sin is within 1.4e-7, six times closer than before, and keeps a small angle's digits; cos, asin, and acos are closer too ([#668](https://github.com/Wetmelon/damp/issues/668), [#677](https://github.com/Wetmelon/damp/issues/677)).
- `DAMP_MATH_BACKEND_DAMP`'s `double` sin and cos are within 2.2e-16 and 3.4e-16, four and eight times closer than before, and cos(0) is exactly 1 ([#677](https://github.com/Wetmelon/damp/issues/677)).
- An `MHE` without a `RecursiveArrival` has none of its code or RAM: the tick of one on two states is about half the size on a Cortex-M7. **Breaking:** `MHE::reset(x0, P0)` does not compile without the option, where it returned false, and `MHEResult::recursive_arrival` is `shape.recursive_arrival()` (#487).

### Fixed

- The `Law` of a filter, of a PLL, and of a `design::series`, `actuator_map`, or `repetitive` compiles on a toolchain without the C++ standard headers (`ETL_NO_STL`), where it did not.
- A Kalman update with an `InnovationGate` compiles on TI's C29 compiler at `-O2` and up, which ran out of registers.
- `mat::qr` and `mat::full_qr` are right for entries near the largest number of the type, where R came out wrong by as much as its own size under `-ffast-math`, and keep their digits near the smallest (#871).
- `mix` refuses a loop with a NaN in it under `-ffast-math` too, and `hypot`, the `abs` of a complex number, and `mat::det` return a NaN for one, where they could return 0 (#870).
- `mat::det` of an ill-conditioned 3×3 or 4×4 keeps its digits, and `mat::eigenvalues` and `mat::generalized_eigenvalues` keep a small eigenvalue beside a large one in two cases where it came back as 0 (#873).
- GCC 17's trunk compiles a `constexpr` model or design written out with `Matrix{{…}}`, `identity()`, or `diag(…)` inside a template, where it stopped with an internal error. For a member computed from other matrices see [known issues](docs/known_issues.md) (#693).
- An `MHE` whose first `update` comes before any `predict` keeps its start when that reading is not finite, as a `KalmanFilter` does. It took the prediction one period on (#549).
- `arm-none-eabi-g++` prints no note about its ABI ("changed … in GCC 10.1") on a file that includes `control.hpp`, nor on a PID without `IntegralLimits` (#829).
- `design::state_feedback` and the terminal cost of `design::mpc` in `float` give the gain that the design in `double` does where an input barely reaches a slow mode. One design in 400 of random plants was a success with a cost up to several times the optimum (#799).
- `design::kalman` in `float` keeps the digits of a variance much smaller than the others, which could leave `res.P`, and now and then the gain, well off with the design a success. A filter that does not settle in `float` is refused with `not_converged` (#797).
- `discretize` keeps the digits of an entry far below the others, in `double` as in `float`: on a servo with a lag in its drive, the input's effect on the position came out with the wrong sign in `float`. Called on the device, it takes a fifth of the flash (#795).
- `SwitchedController` runs in the scalar of its laws, where it took `float` and laws in `double` did not compile. Laws in two scalars are refused with a message.
- An `MHE` with a `RecursiveArrival` deployed in `float` no longer refuses the first readings of a window on states close to dependent, and a design in `float` with several late readings of states in units far apart is no longer refused with `bad_weights` (#778).
- In `float`, the noise and the cost of a plant fast against its period, such as a motor's current seen from a slow loop, are sampled to every digit, where `design::kalman` refused some (`bad_weights`). So is the noise at the far end of a chain of six integrators or lags, which could be 26 % off (#778).
- `Cascade cascade{outer, inner}` and `SwitchedController` run in the scalar of their laws, where they took `float` and two laws in `double` did not compile. Two laws in two scalars are refused with a message.
- `design::schedule` holds its points in its designs' scalar: a table of designs in `float` deduces a law in `float`, and integer points, `{0, 500, 1000}`, compile.
- `set_operating_point` on an `ADRC` refuses a point whose `.x` is not finite, as the other SISO laws do (#724).
- `design::schedule` refuses a table whose designs hold `y_ref` on different outputs (`not_schedulable`), LQ laws and MPCs alike, where it compared only their number unless the designs were about an operating point (#666).
- A loop at rest under a table of `design::mpc` designs with a disturbance model stays there when the law switches design: the estimate moves onto the next model with the motion it predicts kept, where the old d̂ took the output off by 3 % on a lag whose gain the table brackets (#718).
- `lyap`, `dlyap`, their Cholesky forms, and `modal_form` keep their digits on a companion matrix with slow or fast poles, which came out wrong and reported success, and refuse a result that they cannot certify (#680).
- `design::output_inverse` keeps its digits on a model with slow or fast zeros, inside or outside the unit circle, where a `float` design was off by percents. With a preview too short for a zero outside, `x*` and `output_miss` can differ from 0.7's, and hardly depend on the units of a state that the outputs do not show any more (#680).
- `ExtendedKalmanFilter` and `UnscentedKalmanFilter` refuse a NaN or ±Inf reading whatever its `residual` makes of it, and `wrap`, `wrap_pi`, and `wrap_two_pi` return one as it is, where clang 24 under `-ffast-math` folded it into a finite angle that the filter took (#689).
- `hypot`, a complex `abs`, and the norms no longer overflow on GCC 17 under `-ffast-math`, which squares before it divides, nor do the QZ and Schur solvers, so `design::state_feedback` in float with `Q = 0` on an unstable plant is no longer refused there (#690).
- `design::pid` refuses an `FOPDT` with `L < 0` beside an `InputDelay` or a `MeasurementFilter` too, whose delay added to it hid the sign (#578).
- A NaN or ±Inf reading no longer pins an `LQGI` at a limit until `reset()`: its integrators hold for as long as its filter refuses the reading, on a plant with feedthrough too, and the law commands from the prediction (#585, #715).
- A `FixedGainObserver` that holds its estimate about an `anchor`, as an offset-free MPC's does, predicts right on the first tick after a `set_gains(res)` with another model, where the old anchor's drift on the new model was left out (#457).
- `RLS::reset(theta0)` refuses a `theta0` that is not finite and returns false with nothing changed. With `ParameterLimits`, a NaN became the lower limit. It is now `[[nodiscard]] bool` (#570).
- `sim::AdaptiveStepSolver` with `DP45` or `RK23` sees a command or a mode that an event detector changes while it leaves the state alone, where the next step started from f before the change (#541).
- `ADMMSolver` converges on an MPC with a soft output limit in tens of iterations a tick, where it took about 1000 and some ticks ran out: it scales each row's penalty to the row, and raises it on the rows that bind ([#509](https://github.com/Wetmelon/damp/issues/509)). A fixed `rho` (`.adapt_rho = false`) is now a penalty on the scaled rows.
- `sim::smooth` gives a plant with a delay state (an `InputDelay`, an `OutputDelay`) the same estimate whatever order its states are in; with the delay state ahead of the states it drives, the smoothed delay state came out several times too large, with `success` true.
- A PID about an operating point with an `ActuatorRateLimits` starts its first move from the point's u, as an LQ law does, where it ramped up from 0 after construction and `reset()`; `last_command()` reads the point's u there, on a `SmithPredictor` too.
- A `SwitchedController` of laws about an operating point starts from its u.
- A pole placement (`Poles`, `JordanPoles`, `ObserverPoles`) no longer reports `ok` for an unstable loop when stable poles were asked for, as it could on a stiff plant sampled fast: it takes the gain that is stable, or refuses with `not_placeable`.
- A pole placement of poles a few rounding errors apart no longer writes past its arrays.
- `RLS` in float, and the plant estimators on it, keeps learning after a long rest: it carries a square root of its covariance, which stays positive where the covariance itself lost its sign and the estimate ran away. `state()` now returns a copy.
- `FrequencyResponseEstimator` takes the operating point out of its measurement at every frequency: where a block did not hold whole samples per period, an offset of 10 times the excitation read a magnitude 50 % high.
- Moving a PID's operating point, or its setpoint weight `c`, gives no derivative kick with `c` other than 1.
- The orientation `ComplementaryFilter` keeps its heading near ±90° of pitch, where it turned accelerometer noise into heading.
- `norm_hinf` finds a resonance narrower than its Hamiltonian's eigenvalues resolve, and is no success where the scalar cannot evaluate the peak: in float a damping ratio of 1e-5 read a fraction of its peak as the norm.
- `set_process_noise(Q)` refuses a Q that is not symmetric or has a NaN above its diagonal, as the filters' constructors do.
- A PRBS whose `clock_period` is a whole number of samples no longer runs some chips one sample long.
- `mat::sin`, `mat::cos`, and `mat::sincos` balance the matrix first, so states in unlike units keep their digits.
- `plc::CTD` and `plc::CTUD` signal a count below 0 as due, as IEC 61131-3 has it.
- A `::Dense` LQ law with no `DemandLimit` set skips the demand limit's pass, two more products by K and its clamp (#341).
- An LQ or a Kalman design on axes that do not couple has exact zeros between them whichever Riccati solver answers, so its `Law` does not multiply by rounding (#507).
- `mat::eigenvalues`, `mat::generalized_eigenvalues`, and the designs on them converge on a matrix with several Jordan blocks at one eigenvalue, where up to one in 10⁴ ran out of iterations in double, which now and then refused a placement of two blocks at one pole (#543).
- `mat::eigenvalues`, and the poles and stability checks read from it, keep their digits on a companion matrix of slow or fast poles, such as a high-order filter's: a sixth-order one near 1e-3 rad/s came out off by 1e-6 in double, which could turn the sign of a real part (#670).
- Pole placement (`Poles`, `JordanPoles`, `ObserverPoles`, `matlab::place`) no longer lets the states' units decide whether a request is placed, and gives the same gain in units a power of two apart, so multi-input gains change (#543).
- A pole placement (`Poles`, `JordanPoles`, `ObserverPoles`, `matlab::place`) refuses with `not_placeable` a gain whose loop is more than 5 % off the poles asked for, where a huge gain or a very stiff plant could report `ok` with a pole at half the speed (#639).
- `design::adrc` and any single-input placement of repeated poles on a fast-sampled plant keep the digits of their gains: float lost up to all of them, and refused some ADRCs of order 3 and more (#543).
- `set_operating_point` on a filter (`FixedGainObserver`, `KalmanFilter`, `MHE`) or a law on one keeps the estimate where it was in float under fast-math, where it rounded it at the point's resolution, up to 2.4e-4 at a point of 4096.
- An LQ law built from a design whose filter has a matrix entry that is not finite is not `valid()`, as its filter is not; it used to run on that filter.
- `StateVariableFilter` no longer biases a plant identified from its command and its output: `f.step({y}, {u})` takes the command as held over the period and the output as moving between its samples, where the pole came out about 3% low. Signals passed together, `f.step({a, b})`, are all measured ones, so their filtered values shift by about half a period from before.
- `design::state_variable_filter` computed in float holds every coefficient to rounding with the corner far below the sample rate, where its smallest came out 18% off at 2 Hz and 1 kHz; a design made in double and converted was right already (#579).
- `discretize` and `mat::expm` computed in float agree with double to about 1e-5 on a plant whose entries are far apart in size, such as ω² beside 1, where an entry was off by up to 2e-3 (#584).
- `discretize` and `mat::expm` computed in float are right on a plant whose time constant is about a million sample periods or more, whose Bd came out at half its value (#584).
- `Law<kRes, T>` of a `constexpr` MPC or MHE design that `kRes.as<T>()` refuses no longer compiles, as with every other design: it built into the firmware and its law was not `valid()` there (#559).
- `design::mhe` gives the same estimate whatever unit each state is in, in float too: with two states whose units were 1e5 apart it was off by several standard deviations, and a soft `StateLimits` lost float's digits on a state in large numbers (#491).
- `design::mhe` with a reading of zero variance gives the Kalman filter's estimate whatever unit the other readings are in, in float too: with two readings whose units were 1e4 apart it was off by 1.5 standard deviations (#725).
- An MPC with an `IntegerInputs` holds the room for its search in the law, so `sizeof` counts it and its tick takes about a third of the stack: 18 KB in place of 49 KB on the host for 30 moves of 3 inputs, 2 of them integers (#725).
- A limit on an input of an `IntegerInputs` that is within rounding of 0 is 0: a lower one of 1e-17 became 1 (#725).
- `design::mhe` with noise on fewer channels than states runs however small Q/R is, where its QP failed or the design was refused at Q/R = 1e-8, and it now deploys in float, as does one with an `InputDisturbance` on a delayed input (#542).
- `design::mpc` and `set_limits()` refuse a hard `CoupledLimits` row of inputs alone that no input inside the `ActuatorLimits` meets (`invalid_parameter`, or false), and the design hard rows that each meet it and not together (#732), where the design succeeded and every tick's QP was infeasible, pinning the inputs at their limits (#717).
- A `KalmanFilter` copied with its type deduced, `KalmanFilter b = a;`, keeps the scalar of the filter it copies, where a `double` one became a `float` filter.
- An `InputDisturbance` beside an `OutputDelay` alone left out of the filter's noise what the load's walk does to the plant within a period. The gain hardly moves with an ordinary encoder, and by up to 21 % with a far more precise sensor.
- `design::mhe` refuses (`singular`) a design whose full window its estimator could not solve, mostly in `float` with a late reading. It reported success and `valid()`, and the estimator then refused every reading once its window was full.
- A `design::kalman` that succeeds gives a `KalmanFilter` that is `valid()`: rounding left the design's `P` indefinite in about 1.5 % of random `float` designs, with the gain right and the recursive filter dead. A singular `Q` or `R` that rounding made slightly indefinite is now taken too, by the design and the filter alike.
- An `OperatingPoint` given to `design::series`, `augment`, `feedforward`, or `actuator_map` is refused with a message that points to the law's design, where it gave an extremum-seeking law's (#707).
- The pages of `design::series` and `augment` say that a `Require` on the law's own design does not cover the filter or the terms, and how to check the loop with the filter in it (#707).
- In `float`, an `InputDisturbance` on a heavy plant is estimated, where the design refused it with `not_detectable`: at 1 kHz a cart of 10 tonnes with its force in N. The answer no longer depends on the units (#819).

## [0.7.1] — 2026-12-24

0.7.1 fixes one bug: a program built with GCC 14 could run one file's gains in another file's law. Update if you build with GCC 14 and more than one file names its design `kRes`, or any other name they share.

### Changed

- A function of your own that takes a `PatternMatrix` takes its type, `template<typename F>`, where it deduced the pattern, `template<const auto& P>` ([#774](https://github.com/Wetmelon/damp/issues/774)).

### Fixed

- On g++ 14, two files that each name their design `kRes` each run their own: the second law could run the first file's gains, with no warning, most of all at `-O0`. The other g++ versions and clang were right ([#774](https://github.com/Wetmelon/damp/issues/774), [known issues](docs/known_issues.md#two-files-constants-of-one-name)).

## [0.7.0] — 2026-12-21

0.7.0 gives the LQ laws, the linear filters, the MPC, and the MHE one shape value each in place of a positional size list, moves `Law` to `damp/law.hpp`, and adds `BrysonWeights`, the PID about an operating point, an `InitialEstimate` on every estimator, and float filters that settle to their DC gain. Most breaks change only how a runtime type is written out: [docs/migrating_0.7.md](docs/migrating_0.7.md) lists each.

### Added

- `mat::block<R, C>(m, r, c)`, `damp::as<U>(x)`, `mat::segment<N>(v, i)`, and the other free forms of the member templates call them in a template without `.template`.
- `MadgwickFilter` and `MahonyFilter` take `step(accel, gyro, dt)` for an IMU without a magnetometer, whose `last_status()` is `ok`, where passing `{}` for the field read `refused` on every step (#550).
- The complementary, Madgwick, and Mahony filters take `set_orientation(q)`, and `MahonyFilter` reads and sets its bias with `gyro_bias()` and `set_gyro_bias(b)`, so a filter can start where the vehicle is and from a calibrated gyroscope (#550).
- `align_orientation(accel, mag, frame)` gives the orientation of one accelerometer and magnetometer reading at rest (TRIAD, MATLAB®'s `ecompass`), to start any attitude filter from (#550).
- `heading(q, frame, body_axis)` gives the compass heading of a body axis from any orientation (#550).
- `ned_from_geodetic`, `enu_from_geodetic`, and `ecef_from_geodetic` place a GNSS fix on WGS-84 in the local frame about an origin, exactly, as MATLAB®'s `lla2ned` and `lla2enu` do, for `InsNavigator::update_position` (#550).
- `IntegralAction{.paired_inputs = {j, …}}` pairs each integrator of an LQI or LQGI with one input, so a clamp on an input holds its own integrator alone and a channel whose input is free settles with no steady error while another input stays on its limit (#418).
- `sim::smooth(filter, u, readings)` runs a `KalmanFilter`, an `ExtendedKalmanFilter`, or an `UnscentedKalmanFilter` over a log and smooths it back (Rauch–Tung–Striebel), giving the estimate at each step from every reading, which `sim::write_csv` exports (#535).
- `design::pid` takes the loop's delay, `design::InputDelay<N>{θ}`: `SIMC` and `AMIGO` add it to the `FOPDT`'s `L`, and `LoopShape` fits the loop behind it, exact, with no Padé term (#359).
- `design::BrysonWeights{.x_max, .u_max}` (or `.y_max`) weighs an LQ design by the largest acceptable value of each state or output and input, the same design as the `LQRCost` it stands for, and `IntegralAction{.integral_max}` does the same for the integrators (#86).
- `design::pid` on a plant takes an `OperatingPoint` option: `step(r, y)`, the limits, and `set_operating_point(op)` are in absolute units (#475).
- `design::pid` on an `FOPDT`, an `Ultimate`, or a `TransferFunction` takes the point the step or relay test ran at, `OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}`, and gives the same absolute law as on a plant about a point (#524).
- `design::smith_predictor` takes an `OperatingPoint{.x = {}, .u, .y}`: its models run in deviations inside, and `step(r, y)`, the limits, the model outputs, and `set_operating_point(op)` are absolute, at no cost without it (#525).
- `design::pid` takes `design::Handover{.fade_time}`: after a `track()` a P or a PD starts from the input applied and fades to its own command, as an LQR does, at no cost without it (#475).
- `design::pr` takes `design::Handover{.fade_time}`, so a constant input tracked comes back whole instead of about (ω₀·Ts)² short, and the lead-lag designs take it where the last section's pole is at z = 0, at no cost without it (#522, #523).
- `ExtendedKalmanFilter` and `UnscentedKalmanFilter` take a discrete model xₖ₊₁ = f(xₖ, uₖ), one with a `sample_time()` or a lambda in `DiscreteModel{f, kTs}`: `predict` evaluates it once, with no RK4 step, and `.Q` is a covariance per step (#527).
- `sim::smooth` takes an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` on a discrete model, smoothing on the model's own step and its per-step Q, and `UnscentedKalmanFilter::weights()` returns the sigma points' spread and centre weight as the filter uses them (#538).
- An example, `examples/estimation/joint_inertia/`, runs an `ExtendedKalmanFilter` that estimates a motor's inertia and load with its state: a parameter as a state, a bound on it, a known parameter through the input, the excitation it needs, and a forecast (#533).
- The sampled simulations take a `design::OperatingPoint`, whose `.u` the plant holds until the first command arrives, so a SIL started at the point its law's design took has no kick from an `InputDelay` or a `TickJitter` (#483).
- `KalmanFilter`, `ExtendedKalmanFilter`, and `UnscentedKalmanFilter` report each reading's `nis()` and `log_likelihood()`, take an `InnovationGate{.max_nis}` after a reading's `R` that rejects an outlier with nothing changed (`UpdateStatus::rejected`), and take a new process noise with `set_process_noise(Q)`; the EKF and UKF also take `predict(u, dt)` for a step of their own (#532).
- `ExtendedKalmanFilter` and `UnscentedKalmanFilter` form a reading's innovation with its `Measurement`'s `residual(y, y_hat)` when it has one, so a heading or a bearing near ±π updates the short way round, and `step(h, y, R, u)` predicts and updates in one call (#536).
- `design::state_feedback` takes `design::DemandLimits{DemandLimit{…}, DemandLimit{…}}`, nested caps on what the gain's terms ask of one state, so a balancer's integral can be held to a share of its lean cap without designing twice; a single cap keeps its type and tick (#254).
- `FirstOrderSection`, `LowPass`, and `BiquadCascade` return their last output with `last_output()`, as `Biquad` does (#551).
- `Delay` takes its delay when constructed, in samples or as a time and the sample time, `static constinit Delay<16> d{3};`, and a delay it cannot hold does not compile there (#552).
- An example, `examples/control/grid_sync/`, runs a grid-tied converter: `design::pll` into its tick, the currents in the grid's frame with `clarke_park_transform`, a PI on each axis, and the command rotated to where it acts with `phase_after`, checked in a SIL on a grid that drifts and jumps in phase (#552).
- `hadamard(A, B)` multiplies two matrices entry by entry and `kron(A, B)` forms their Kronecker product, MATLAB®'s `.*` and `kron`, also as `matlab::times` and `matlab::kron` (#544).
- The Park transforms take the angle as a `TurnPhase`, reduced exactly by `sincos_turns`, or as a `SinCos` already taken, so an FOC tick takes one sine and cosine for both its rotations; only a named `SinCos` reaches them, so bare braces `{c, s}` that would swap the two do not compile (#544, #340).
- `TurnPhase` and `MultiTurn` read out in radians with `to_radians()` and are made from radians with `from_radians(rad)`, as a `TurnStep` is with `TurnStep::from_radians(w * Ts)`, so no 2π is written by hand (#544).
- `RowVec` has `ColVec`'s `size()`, `head<L>()`, `tail<L>()`, and constructors from an array, and its `as<U>()` returns a `RowVec` (#544).
- `DCM::to_euler()` defaults to `ZYX`, yaw, pitch, and roll, as `Quaternion::to_euler()` does (#544).
- `design::frequency_response_estimator(spec, kTs)` designs a `FrequencyResponseEstimator` from a stepped sine's or a multi-sine's own spec, so its points are the generator's frequencies, its size is deduced, and it moves through the table in step with the `SteppedSine`; `SteppedSineSpec` gains `settle_cycles` and `blocks` (#553).
- `Impulse` runs a design in another scalar and deduces its scalar from the result, as the other test signals do (#553).
- `design::fit_fopdt(t, u, y)` fits a first-order-plus-dead-time model to a recorded step test by the area method, refusing a record that is not one step, and its `.model` and `.point` go to `design::pid` as they are (#553).
- `FirstOrderPlantEstimator::model()` gives its estimate as the `design::FOPDT` that `design::pid` tunes on (#553).
- `AdaptationGate gate{0.8f, ColVec{0.5f, 0.1f}}` deduces its count and scalar from the largest steps (#553).
- `PIDController::set_gains(res)` installs another `design::pid` result, such as the one on a relay test's `Ultimate`, with its point and handover, keeping the integral and the limits, as `RLS::set_gains(res)` does (#553).
- Two examples, each with a SIL that runs the sketch's ticks: `examples/control/relay_autotune/`, a relay test whose PID is installed in the running loop, and `examples/estimation/resonance_notch/`, a resonance measured with a stepped sine and notched out (#553).
- `Cascade` takes `design::InnerTicks{N}` and runs its outer law on one tick in N, the timing `design::close_loop` models with the same option, and refuses an outer law whose period is not N times the inner law's (#546).
- `design::lead`, `lag`, and `lead_lag` take the plant, `lead(plant, kTs, LeadSpec{…})` or a discrete plant without `Ts`, and set the gain so the loop crosses at `wc`, behind an `InputDelay` where one is given, certifying the loop as it runs as `LoopShape` does for `pid` (#546).
- `RepetitiveController` reads and sets its gains with `gains()` and `set_gains(g)`, and follows a drifting grid frequency with `set_frequency(w0)` as `PRController` does, within its buffer; a `constexpr` design that names `MaxPeriod` gives its `Law` that room (#546).
- `design::adrc(plant, kTs, ADRCGains{.wc, .wo})` and `design::eso(plant, kTs, ESOGains{.wo})` deduce the order from the plant (a `StateSpace`'s states, a `TransferFunction`'s relative degree) and take its high-frequency gain as `b0` where it is left out; the ADRC also certifies the loop as it runs (#546).
- `ZPK{.zeros = {-2.0}, .poles = {-1.0, -3.0}, .gain = 5.0}` deduces its sizes and scalar from its braces, a real root written as it is and a complex one as a `damp::complex`, one list mixing the two, or from another model's arrays, `ZPK{.poles = other.poles}`, so a model no longer spells `ZPK<1, 2>`; a float root beside a double one does not deduce (#545).
- `undiscretize(sys)` (`matlab::d2c`) gives the continuous model a discrete one samples, inverting ZOH by the matrix logarithm, Tustin with its pre-warp frequency, or forward Euler, so a model identified or given in discrete time can go back to a continuous design (#545).
- An example, `examples/control/servo_cascade/`, designs a motor's position LQGI on its current loop closed with `design::close_loop`, and its SIL checks the cascade on the motor against that model, a load, and the current limit (#547).
- An example, `examples/control/trajectory_feedforward/`, feeds a planned move forward through `design::state_feedforward` into an LQR's `x_ref` and `u_ref`, and its SIL checks the tracking error with and without it, on the model's axis and on a heavier one (#547).
- `StateFeedforward::Command`, `StateFeedback::State` and `Measurement`, and the same on `MPC` name the types the ticks take and return, so the pages show `control(const State& x_ref, …)` and a declaration can spell them (#547).
- `design::kalman` and `design::observer` take a `DisturbanceLimits`, which `FixedGainObserver` and `KalmanFilter` clamp the disturbance estimate into after each update and move with `limits()` and `set_limits(lim)`, as the LQG, MPC, and MHE laws do (#549).
- A `FixedGainObserver` of a Kalman design reports each reading's `nis()` and `log_likelihood()` against the design's innovation covariance, formed when read so an update without a gate costs nothing more, and takes an `InnovationGate` after the reading that rejects an outlier with nothing changed, as `KalmanFilter` does (#549).
- `ErrorStateKalmanFilter::predict(F, dt)` takes the transition you formed, and `predict({.F, .G}, dt)` its noise input too, without a callable around them (#549).
- `cbf_relative_degree_2(LgLf_h, Lf2_h, Lf_h, h, alpha1, alpha2)` forms the row of an exponential control barrier function of relative degree two, for a limit the command reaches through the second derivative, such as a position limit when the command is a force (#548).
- `design::kalman`, `design::observer`, `design::mhe`, and the filters of `design::state_feedback` and `design::mpc` take an `InitialEstimate`, absolute as `reset(x0)` takes it, which the runtime starts from and `reset()` returns to; a design that leaves it out costs its `Law` nothing (#555).
- `design::kalman` takes an `InitialCovariance{.P0 = …}`, the covariance the recursive `KalmanFilter` starts from and `reset()` returns to, in place of the steady-state P (#555).
- `runtime_t<decltype(res), T>` names the runtime of a design result type, `Law<kRes, T>::Dense` without a `constexpr` design, for a member that holds a law designed at start-up.

### Changed

- Breaking: `LQRResult` no longer has a `Ts` field, which every design left at 0; `discrete` says which plane its poles are in.
- Views have no `to_matrix()`: a view goes wherever a matrix is read, and `Matrix top = P.block<2, 3>(0, 0);` copies one; `PatternMatrix` and `ConstMatrix` give their dense matrix with `dense()`.
- Breaking: an LQ runtime type written out takes its sizes as one `LqShape`, each named: `LQR<LqShape{.nx = 2, .nu = 1}, float>` for `LQR<2, 1, float>`, `StateFeedbackResult<S, T, Observer>`, and `design::StateFeedbackLimits<L, T>` on the limits' sizes alone, an LQG with a disturbance model naming its filter's states in `.nd`; `LQR law{res}` and `Law<kRes, T>` deduce it as before.
- Breaking: a linear filter's type written out takes its sizes as one `ObserverShape`, each named: `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>` for `KalmanFilter<2, 1, 1, float>`, likewise `FixedGainObserver<S, T>` and `design::ObserverResult<S, T, Spec>`; `KalmanFilter kf{res}`, `FixedGainObserver obs{res}`, and `Law<kRes, T>` deduce it as before.
- Breaking: an MPC's type written out takes its sizes as one `MpcShape`, each named: `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>` for `MPC<2, 1, 1, 10, 4, 0, float>`, likewise `design::MPCArtifacts<S, T>`, `design::MPCResult<Law, Estimator, Target>`, and `design::MPCLimits`, and `MPC::ND` is the filter's disturbance states (was `NDE`) beside `MPC::NM`; `MPC law{res}` and `Law<kRes, T>` deduce it as before.
- Breaking: an MHE's type written out takes its sizes as one `MheShape`, each named: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>` for `MHE<2, 1, 1, 8, float>`, likewise `design::MHEResult<S, T>` and `design::MHELimits`, whose sizes are read from the shape (`res.shape.nxk()` for `res.nxe`); `MHE estimator{res}` and `Law<kRes, T>` deduce it as before.
- Breaking: `reset()` returns an estimator to its start, where most kept the estimate: `KalmanFilter`, `FixedGainObserver`, `MHE`, and the filter of an LQG, an LQGI, or an MPC to the design's `InitialEstimate` and `InitialCovariance` (else 0 or the operating point, and P∞), a filter built from a model (`FixedGainObserver{sys, M, x0}`, `KalmanFilter`, `ExtendedKalmanFilter`, and `UnscentedKalmanFilter`) to the x0 and P0 it was built with, and `EncoderTracker` to its `InitialEstimate`, as `RLS` returns to θ₀ (#555).
- Breaking: `heading(q, frame, body_axis)` replaces `ins_heading`, which took an `InsState`: pass the state's `q` (#550).
- Breaking: a `FixedGainObserver` of a Kalman design refuses a gain of its own, `set_gains(M)` returning false, since its innovation covariance follows the gain; `set_gains(res)` takes a redesign (#549).
- Breaking: a `Cascade` whose two laws run at different periods is refused without `InnerTicks` (not `valid()`, and a compile error under constant evaluation), where it ran both on every tick (#546).
- Breaking: every attitude filter's `set_orientation(q)`, `reset(q0)`, and `set_gyro_bias(b)`, `ESKFOrientationFilter`'s included, return false and change nothing for a quaternion of norm 0 or with an entry not finite and for a bias not finite, which left the filter at 0 or NaN for good; Madgwick's and Mahony's `reset()` restarts at the identity (#550).
- Breaking: the complementary, Madgwick, and Mahony filters and `ESKFOrientationFilter`'s gravity default to NED, as `InsNavigator` and MATLAB®'s filters do, where they were ENU; `design::ReferenceFrame{NavFrame::ENU}` among the options of the first three keeps ENU (#550).
- Breaking: `design::AttitudeNoise::gyro_density` and `design::InsNoise`'s `gyro_density` and `accel_density` are required, since a density left at 0 let the covariance collapse; their convention, the datasheet's one-sided density, is unchanged and documented against MATLAB®, Kalibr, and IEEE 952 (#550).
- Breaking: `MahonyFilter` holds its bias estimate itself, so a retune of `Ki` keeps the bias where it scaled the integral before (#550).
- Breaking: `design::pid` on a linearization about a point gives a law about it, `PIDResult<T, Holds::point>`, where it ignored the point: a P or a PD there now commands `u_op` at the point, and a PI's integral starts at 0 there (#475).
- The PID, PR, lead-lag, and Smith predictor laws and their designs' results name what they hold beyond their gains with `damp::Holds`, for a declaration that cannot deduce it: `PIController<float, Holds::point>` about an operating point, `PRController<float, 1, void, Holds::handover>` with a `Handover`.
- Breaking: `LQR`, `LQI`, `LQG`, `LQGI`, `StateFeedback`, and `design::StateFeedbackResult` take `Holds::handover` where they took `true` for a `Handover`, and `design::LinearizationResult` takes `Holds::point` where it took `true` for an `OperatingPoint`: `LinearizationResult<2, 1, 2, double, Holds::point>`.
- Breaking: `MPC` and `MHE` take `damp::Holds` where they took a `bool` for an operating point (now `MpcShape::parts` and `MheShape::parts`, `Holds::point`), and `MHE` takes `InputDelayStates::estimated` where it took `false` for input delay states its window estimates. An `MHEResult` holds its `initial_estimate` with or without an `InitialEstimate`, so the two designs are one type.
- Breaking: `Latch` takes the input that wins when both are true, `Latch<Dominant::set>` or `Latch<Dominant::reset>`, where it took `true` or `false`; `Latch<>` and `ResetDominantLatch` are unchanged.
- Breaking: `LoopShape` on a continuous plant certifies the loop as it runs, sampled at `Ts` with its delay, so a crossover near the Nyquist frequency that passed before may now be refused with `not_stabilizable` (#359).
- Breaking: `Law` is in `damp/law.hpp`, not `damp/controllers/law.hpp`. Every runtime's header and `control.hpp` still bring it, and a filter or an estimator no longer pulls in the controllers' headers (#498).
- Breaking: internals a user had no use for left the public API (#517): `at_command()` and `anchor_from_point` on the filters, `SmithPredictor`'s model and command ring, the SISO laws' `holds_actuator_limit`, `holds_move_limit`, and `actuator_move()`, the INS patterns, `ins_error_jacobian`, `ins_inject`, and `ins_apply_correction`, and `continuous_lpf_exact_step`, and `Biquad::set_last_output` is gone.
- Breaking: `design::extract_modes`, `extract_valleys`, and `extract_frf_features` take the table's length last, deduced: `extract_modes<2>(table)` (#517).
- `design::state_feedback` takes a singular `R` on a discrete or sampled plant, `R = 0` for cheap control included, where `R + BᵀSB` is positive definite, so a `BrysonWeights` input at +∞ now designs; the gain alone of a continuous plant still needs `R` positive definite (#485).
- Breaking: `SolveResult::nfev` and `AdaptiveOptions::max_nfev` count evaluations of f, as SciPy's `solve_ivp` does, and `AdaptiveStepSolver` with `DP45` or `RK23` reuses each step's last stage and locates zero crossings on the pair's dense output, so a step costs one evaluation of f less and an event none (#537).
- `Matrix`, `ColVec`, `RowVec`, and the status enums (`DesignStatus`, `QPStatus`, `UpdateStatus`, and the others) are `[[nodiscard]]` types, so discarding one that any function returns now warns, where only some functions did (#518).
- Breaking: `design::lowpass<N>({.cutoff}, Ts)` gives the Butterworth's sections, at any order, and `LowPass` runs them as `Biquad` sections: `LowPassResult` is a `SecondOrderSectionsResult` with the order in its type, which a `BiquadCascade` runs too, and its `.b` and `.a` are gone (#551).
- Breaking: `design::lowpass_sections` is gone: `design::lowpass<N>(spec, Ts)` gives the same sections, which `BiquadCascade cascade{design::lowpass<N>(…)}` runs to retune one at a time. `design::highpass_sections<N>` is `design::highpass<N>`, still run by a `BiquadCascade` (#557).
- Breaking: `ResonanceSpec`'s `.Q` is required, so a notch, a band-pass, or an all-pass whose braces leave it out does not compile, where it was refused at run time (#551).
- Breaking: a default-constructed `Biquad` or `BiquadCascade` outputs 0 until it has a design, as a `FirstOrderSection`, a `LowPass`, and a refused design do, where it passed its input (#551).
- Breaking: `BiquadCascade::section(i)` is `section<I>()`, which does not compile for an `I` past the last section, where `i` was not checked, and also returns a section of a `Law` (#551).
- Breaking: `damp::sincos`, `sincos_turns`, and `mat::sincos(A)` return a `SinCos{.sin, .cos}` instead of a pair, of matrices for `mat::sincos`: `const auto [s, c] = sincos(x);` still works, and `.first` and `.second` become `.sin` and `.cos` (#544, #340).
- Breaking: `blkdiag`, `hcat`, `vcat`, and `diag` refuse a float and a double together, as the operators do, where they silently gave double: convert one with `.as<U>()` (#544).
- Breaking: `ConstMatrix<kA>` is the store a `Law` holds its matrices in, a `PatternMatrix` of constants: a 1 needs no multiply, it multiplies a `Matrix` and goes where a filter takes a `PatternMatrix`, and `dense()` replaces its conversion to the matrix (#544).
- Breaking: `complex<T>`'s parts are private, read with `real()` and `imag()`, and 0 unless given (#544).
- Breaking: the test signals' and `first_order_plant_estimator`'s settings are `*Spec` (`StepSpec`, `ChirpSpec`, `PRBSSpec`, `SteppedSineSpec`, `FirstOrderPlantEstimatorSpec`, and the others), each result holds its `.spec`, and their times drop the `_s` suffix (`duration`, `width`, `clock_period`, `hold`, `hold_at_end`, `min_hold`, `max_hold`, and `confirm_time`, which was `settle_confirm_s`), as the library's other times are named (#553).
- Breaking: `FrequencyResponseEstimator` runs a `design::frequency_response_estimator` and takes every sample with `push(u, y)`: `begin_bin`, `configure_bin`, `push_bank`, `coherent_block_size`, and the sample-rate constructor are gone (#553).
- Breaking: `SteppedSineSpec::frequencies_hz` and `MultiSineSpec::tones` are C arrays, so `design::SteppedSineSpec{.frequencies_hz = {10.0, 20.0}}` deduces its size, and a multi-sine's tones take one pair of braces fewer (#553).
- Breaking: `ModeExtractorSpec` (was `ModeExtractorConfig`), `ModeExtractorResult`, and `FrfFeatureResult` are in `design::`, and `ResonantMode::peak_gain` is `gain`, which is a valley's depth too (#553).
- Breaking: the `CascadePPI` alias is gone: it was `Cascade` under a narrower name (#546).
- Breaking: `design::lead_lag_direct` is `design::lead_lag(LeadLagGains{.K, .z, .p}, Ts)`, an overload of `lead_lag` as `pid(Parallel{…}, Ts)` is of `pid` (#546).
- Breaking: `LagSpec`'s fields are `.wc`, `.dc_gain_boost`, `.margin_factor`, in the order `LeadLagSpec` has them, so `lag({.dc_gain_boost = 10.0, .wc = 20.0}, kTs)` is now `lag({.wc = 20.0, .dc_gain_boost = 10.0}, kTs)` (#546).
- Breaking: `design::repetitive_binomial<M>(spec, Ts)` is `design::repetitive(spec, Ts, design::BinomialFilter{.half_width = M})`, its half-width a field; `RepetitiveConfig` is `RepetitiveGains`, and the result's `.config` and the runtime's `config()` are `.gains` and `gains()` (#546).
- Breaking: `design::pade_delay_1st` and `design::pade_delay_2nd` with `Ts` default their scalar to double, as without it and as every design, where they defaulted to float (#545).
- Breaking: `DesignStatus` has one value per meaning (#545). A list of indices out of range or listed twice (`FixedStates`, `FixedInputs`, `DrivenReferences`, `StateLimits`, `OutputLimits`, an `IntegralAction`'s `.paired_inputs`) is `bad_index_lists`, which `bad_output_lists` becomes, where it was `bad_weights` or `invalid_parameter`; a `maximal_invariant_set` limit that is not finite and a `matlab::canon` type it does not know are `invalid_parameter`.
- Breaking: a model with an entry that is NaN or ±Inf (the plant, a disturbance model's `B_d` or `C_d`, a nonlinear model at its point) is refused with the new `DesignStatus::non_finite_model` by every design, `design::linearize`, `design::trim`, `design::discretize_lqr_cost`, and `design::second_order_sections` included, and by `resample` and `undiscretize`, where it was `bad_weights`, `invalid_parameter`, or `not_converged` (#545).
- Breaking: pole-zero cancellation has one spelling, `design::minreal(zpk)`, as on a `StateSpace`: it returns a `MinimalZPKResult` whose `extract<NzR, NpR>()` gives the reduced `ZPK`, and refuses one that is not finite. `ZPK::cancel_matching`, `ZPK::minreal`, and `design::minreal_zpk` are gone (#545).
- Breaking: `stability::controllability_gramian` and `observability_gramian` take a `StateSpace` and read its time domain from `Ts`, where they took (A, B) or (A, C) and a `bool discrete`; `is_controllable` and `is_observable` also take a `StateSpace`, as `is_stable` and `is_stabilizable` do (#545).
- Breaking: `stability::closed_loop_poles` returns an optional, empty when the eigenvalues do not converge, where it returned all zeros (#545).
- Breaking: the nonlinear models' concepts (`Dynamics`, `Measurement`, their Jacobian types, `AnalyticDynamics`, `DiscreteDynamics`, `PatternMeasurement`, `AnalyticMeasurement`, and `ResidualMeasurement`) are in `damp/systems/model_concepts.hpp`, not `damp/concepts.hpp`, which keeps the laws' and estimators'; `control.hpp` brings both (#545).
- Breaking: `PLLSpec::bandwidth` and `EncoderTrackerSpec::bandwidth` are `natural_frequency`, the loop's ωn, which is what both held: `design::pll({.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs)` (#552).
- Breaking: `HarmonicAnalyzer::rms()` is the RMS of the K harmonics together, the signal's but for its DC level, and the fundamental's alone, which `rms()` gave, is `fundamental_rms()` (#552).
- Breaking: `RobustExactDifferentiator` is `ExactDifferentiator`, the name of its design, `design::exact_differentiator` (#552).
- Breaking: `design::sogi` and `design::mstogi` default their scalar to double in the form with `Ts`, as without it and as every design does, where it was float (#552).
- Breaking: each PLL's `step()` returns the phase of the sample it takes, which `clarke_park_transform` of that sample's currents needs, where it returned the next sample's; `phase()` reads it again, and `phase_after(dt)` gives the phase dt later, for a command applied then (#552).
- Breaking: a PLL's phase is a `TurnPhase`, held in turns on an integer count, which the Park transforms take as it is and `.to_radians()` reads in [−π, π], as every other phase of the PLLs and tones topic, where it was a float in [0, 2π) (#552).
- Breaking: `design::discretize_lqr_cost(plant, kTs, LQRCost{.Q, .R})` takes the plant and the cost as the designs do and returns an `LQRCostResult`, whose `status` says why a conversion was refused, where it took bare `A`, `B`, `Q`, `R`, `Ts`, and `N` and returned an empty optional (#547).
- Breaking: `design::dob` and `DOB` are the disturbance observer an engineer expects, Ohnishi's Pₙ⁻¹·Q on a nominal plant (they were `classical_dob`, `ClassicalDOB`, `ClassicalDOBSpec`, and `ClassicalDOBResult`), and the old `dob`, `DOB`, `DOBSpec`, and `DOBResult`, which integrate your own prediction's error, are `innovation_dob`, `InnovationDOB`, `InnovationDOBSpec`, and `InnovationDOBResult` (#549).
- Breaking: every estimator reads its disturbance estimate with `disturbance_estimate()`, which `ESO` and `DOB` called `disturbance()`, and `InnovationDOB` reads its last innovation with `innovation()`, in place of `state()` (#549).
- Breaking: `project_affine`, `cbf_relative_degree_1`, `CBFConstraint`, `QPStatus`, `QPResult`, `ActiveSetResult`, `TwoSidedRows`, and `unbounded_bound` move from `design::` to `damp::`, beside `project_box` and the runtimes that report them, since they run on a tick: drop the `design::` (#548).
- Breaking: `design::STSMCSpec` and `design::STSMCGains` take the plant's input gain `.b0`, required as on `SMCGains` and `ADRCGains`, and the law divides its gains by it, so a plant ÿ = f + b₀u needs no division by hand; add `.b0 = 1.0` to keep a design as it was (#548).
- `analysis::run_window_t`, `run_scalar_t`, `OutputRun`, and `RunChannel` are public, so `step_info`, `response_info`, `error_info`, and `command_info` on a run take no `detail::` type (#554).
- Breaking: `sim::siso_ref`, `sim::SisoReferenceAdapter`, `analysis::frf_s_or_z`, and `analysis::canonical_phase_margin` are internals and move to `detail` (#554).
- Breaking: `HybridSimulationResult::mode` holds `std::size_t`, the type of `HybridEventAction::mode` and `mode0`, in place of `std::uint32_t` (#554).
- Breaking: trajectory_types.hpp holds only `TrajectoryState`, which the Actuators blocks read; `TrajectoryLimits`, `Jet`, and `TrajectoryBoundary` had no reader in Damp and return with the profile generators of #462 (#554).
- Breaking: the `plc::` latches, edges, timers, and `plc::TFF` run the steps of `Latch`, `RisingEdge`, `FallingEdge`, `OnDelayTimer`, `OffDelayTimer`, `PulseTimer`, and `Toggle`, so the two sets agree scan for scan; `PulseTimer::elapsed()` now returns to 0 once the input is false after a pulse, as `plc::TP`'s `ET` does (#554).
- Breaking: `design::close_loop` names each output list for its loop: `design::InnerOutputs` lists the plant outputs the inner law reads, where it took `TrackedOutputs`, and `design::OuterOutputs` replaces `design::MeasuredOutputs`; `TrackedOutputs` keeps its one meaning, the outputs a law holds at y_ref (#555).
- Breaking: every count refuses a 0 it cannot run, as `InnerTicks` and `QPIterations` did: `design::LogStride{0}` fails the sampled run where it recorded every step, and `AdmmSettings::adapt_every = 0` is refused, with `.adapt_rho = false` now keeping ρ as given (#555).

### Fixed

- `discretize` and `undiscretize` by Tustin refuse a result whose `C` or `D` overflows with `not_converged`, where they returned it with an infinite entry, and `discretize` refuses a `C`, `D`, or `H` that is not finite with `non_finite_model`, where it passed it through (#545).
- A `FixedGainObserver`'s clamp of d̂ into its `DisturbanceLimits`, and an LQG's or MPC's of its filter's, leaves an estimate inside the box as it is; each update rounded it through its absolute value, so a float d̂ far from 0 drifted with every reading (#549).
- An `MHE` on `ActiveSetSolver` or `InteriorPointSolver`, which factor the Hessian alone, is not `valid()` where that Hessian does not factor in its scalar; a float one deployed and then failed every update. One on `AdmmSolver` takes no such check, as ADMM factors H + σI + ρAᵀA.
- A notch, peaking section, or shelf designed in float settles to its gain at DC far below the sample rate, where its taps alone lost up to 15% (#528).
- A float `FirstOrderSection` far below its sample rate settles to its gain at DC, where it stalled up to 16% off (#529).
- A float `Biquad` or `BiquadCascade` far below its sample rate settles within a few ulps of its gain at DC on every build, where a section settled up to 25% off (#519, #531).
- `design::mhe(...).as<float>()` deploys a design whose window factor holds in float, such as one with a small Q/R on every channel, where it refused every design whose Hessian did not factor in float though the runtime never factors it; one whose factor keeps less than half of float's digits is still refused (#501).
- Pole placement (`Poles`, `JordanPoles`, `ObserverPoles`, `matlab::place`) places a plant whose states' or inputs' units are far apart, where float refused up to a third of such requests or called a B of full rank singular (#510): it places on the plant rescaled by powers of two, so multi-input gains change.
- A float `LowPass` far below its sample rate settles within a few ulps of its gain at DC, where it settled up to 6% off and refused a lower cutoff (#551).
- `Biquad::set_gains` and `BiquadCascade::set_section` refuse a `b1`, `a1`, or `a2` that is not finite, where an `a2` of +Inf was taken on clang builds.
- A design's `.as<float>()` in a constant expression compiles on g++ 13.3 where its poles tripped a compiler bug, such as an observer's `Law<kRes, float>` (#560).
- `DCM::from_axis_angle` and `Quaternion::from_axis_angle` return nothing for an axis, an angle, or a floor that is not finite, where a NaN axis could pass the length check under fast-math and give a NaN rotation.

## [0.6.1] — 2026-12-17

0.6.0 fixed: float filter sections that reported success with a pole on or outside the unit circle, NaN readings and arguments that passed several guards, and QP and cost designs that ran to their limit or gave the wrong reason. One change breaks: `ESKFOrientationFilter::step` with a magnetometer takes the local field every time.

### Added

- Each release has `damp-library.zip` and `damp-library.tar.gz`, the headers without the tests and examples, for an include path or CMake's `FetchContent` by `URL`.

### Changed

- Breaking: `ESKFOrientationFilter::step` with a magnetometer takes gravity and the local field every time, `step(accel, gyro, mag, dt, g_nav, m_nav)`. The default field, level and of magnitude 1, pulled the tilt of a filter that reads a real one (#516).
- Passing a `y_ref` to a regulator, as `law.step(y_ref, x)` on a plain LQR, now fails to compile with the fix in the error (add `design::TrackedOutputs{}`) instead of "no matching function".
- The float second-order sections (high-pass, notch, band-pass, all-pass, peaking, and shelves) hold their low frequencies more closely: 1 + a1 + a2 is off by 14 % at fc·Ts = 1e-4 where it was up to 49 %. The tick itself still settles a float low-pass at fs/10⁴ up to 25 % off its DC gain (#519).

### Fixed

- A float section whose poles round onto or outside the unit circle, at a frequency below about 5e-5 of the sample rate, as close to Nyquist, or with a very high Q, is refused instead of reporting success (#513). `set_gains` refuses one from a double design too.
- A NaN no longer passes `AdaptationGate`, `RelayAutotuner` (the test fails and sends its bias), `FrequencyResponseEstimator`, `design::to_coeffs`, or the balanced reductions as a success (#514).
- `design::phase_margin_from_damping_ratio` and `design::damping_ratio_from_overshoot_percent` give 0 for an argument out of their domain, which the rules refuse, instead of 30 degrees and a NaN (#514).
- `design::solve_miqp` reports an H that is not positive definite as `NotPositiveDefinite`, and ADMM refuses settings out of their range (`QPStatus::Refused`), where both ran to `MaxIterations` (#515).
- `design::discretize_lqr_cost` and `design::discretize_process_noise` refuse a period that is not positive, and `project_affine`'s `modified` holds for a command of any size (#515).
- `SwitchedController::set_limits` changes no law when one of them refuses the limits, and returns false. It returned true (#516).
- A `QuadratureDecoder`'s first sample counts nothing, where a shaft at rest with one channel high counted a step, and a `PRBS` with no design is `done()` (#516).

## [0.6.0] — 2026-12-15

Steady-state feedforward of the reference on every LQ law and MPC, one `Law` for controllers, estimators, and filters, MPC and MHE weights in the signals' own units, and sampled simulations with delay, noise, and timing jitter. The API breaks in several places: the [migration notes](docs/migrating_0.6.md) list each one.

### Added

- Friction: added `stribeck_force` and the dynamic `LuGre` model (`damp/systems/friction.hpp`), which steps exactly on the target and works with `design::linearize`, an EKF, or a simulation. `design::fit_friction` (`damp/estimation/friction_identification.hpp`) fits the Stribeck parameters to steady-speed data, and says when the data cannot identify them ([#467](https://github.com/Wetmelon/damp/issues/467)).
- `ESKFOrientationFilter` now has `as<U>()`, as `InsNavigator` does ([#466](https://github.com/Wetmelon/damp/issues/466)).
- The sampled simulations now take `design::InputDelay{θ}`, the time from a reading until its command reaches the plant, which can be a fraction of a period or several periods. The result keeps the law's `command` beside the input `u` that the plant received ([#365](https://github.com/Wetmelon/damp/issues/365)).
- Added `sim::noisy(output, sigma, seed)`, which gives a law noisy readings, `design::TickJitter`, which makes its ticks late, and `sim::RandomSource`, a seeded Gaussian generator that gives the same numbers on every toolchain ([#367](https://github.com/Wetmelon/damp/issues/367)).
- `analysis::step_info` and `response_info` now take a simulation run, a channel, and a window. Added `error_info`, which measures the rejection of a disturbance, and `command_info`, which measures a command's travel, its reversals, and its time on the limits ([#364](https://github.com/Wetmelon/damp/issues/364)).
- Added `sim::write_csv` and `sim::write_npy`, which write a run in one call, `sim::Recorder`, which records named signals from a tick, and `plot::plot_simulation`, which overlays several runs ([#366](https://github.com/Wetmelon/damp/issues/366)).
- Added `sim::corners`, `sim::samples`, and `sim::sweep`, which run one SIL over a tolerance table or any list of cases and name the worst case ([#368](https://github.com/Wetmelon/damp/issues/368)).
- Added `sincos_turns(t)`, the sine and cosine of an angle in turns. It is exact at every quarter turn, and as accurate at large angles as near 0 ([#213](https://github.com/Wetmelon/damp/issues/213)).
- Added `TurnPhase` and `MultiTurn` (`damp/math/turns.hpp`), which hold an angle as an integer count of 2⁻³² turn. A phase integrated from a speed then does not drift, no compiler flag changes it, and both types convert to and from `SplitReal` ([#213](https://github.com/Wetmelon/damp/issues/213)).
- The callable given to `ErrorStateKalmanFilter::predict` can now return `F` alone, which means `G = I` and skips the product with `G`. A callable that returns an `ErrorStateJacobian` still pays for its `G` ([#350](https://github.com/Wetmelon/damp/issues/350)).
- Added `damp/math/c29_backend.hpp`, which you name as the profile's `DAMP_MATH_BACKEND_HEADER`. It runs `float` `sin`, `cos`, `tan`, `sincos`, `sincos_turns`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, `abs`, `log`, `log10`, `exp`, `floor`, `ceil`, and `fmod` on the TMU and fast-math instructions of TI's C29; their accuracy is not yet measured on a board ([#489](https://github.com/Wetmelon/damp/issues/489)).
- Added `mat::singular_values(A)`, which computes the singular values without `U` and `V` ([#460](https://github.com/Wetmelon/damp/issues/460)).
- Added `mat::symmetric_eigen` and `mat::symmetric_eigenvalues` for a symmetric or Hermitian matrix. They return real eigenvalues in ascending order and orthonormal eigenvectors, and are accurate on the small eigenvalues of a covariance in mixed units ([#461](https://github.com/Wetmelon/damp/issues/461)).
- Every result type of the linear algebra now has `.as<U>()`: `EigenResult`, `SVDResult`, `NullSpace`, `LDLT`, `QRDecomposition`, and `FullQR` ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Added `design::JordanPoles` and `design::ObserverJordanPoles`, which place the poles of a gain or a filter with the Jordan structure you give. They can also search for the best conditioned eigenvectors, the least departure from normality, or a smaller gain ([#234](https://github.com/Wetmelon/damp/issues/234)).
- `Law<kRes, T>`, with `::Tunable` and `::Dense`, now deploys the designs of the scalar estimators, with their gains and limits as constants of the type: the PLLs, `EncoderTracker`, the DOBs ([#245](https://github.com/Wetmelon/damp/issues/245)), the orientation filters, `RLS`, `FirstOrderPlantEstimator`, and `ParameterDriftMonitor` ([#265](https://github.com/Wetmelon/damp/issues/265)). It also deploys the filter designs that run as `FirstOrderSection`, `Biquad`, `BiquadCascade`, `LowPass`, and `FirFilter`.
- Added the options `design::SinglePhase` and `design::PositiveSequence` of `design::pll`, which name the input it locks to (a balanced three-phase one by default). `Law<kPll, T>` and `PLL pll{res}` are then the PLL of that input, and a PLL does not compile on the design of another input.
- Every scalar estimator now retunes with `set_gains(g)` and takes a new design with `set_gains(res)`: the PLLs, the SOGI-FLL, the encoder tracker, the exact differentiator, both DOBs, `RLS`, the plant estimator, the drift monitor, and the orientation filters. Added `design::ScalarEstimate`, an option of `design::complementary` that makes its `Law` the scalar filter.
- Added `design::sogi_fll({.frequency}, kTs)` and `design::exact_differentiator({.second_derivative}, kTs)`. Both deploy as a `Law` with `gains()` and `set_gains()`, and `SOGIFLL` has `limits()` and `set_limits()` for its band ([#405](https://github.com/Wetmelon/damp/issues/405)).
- Added `design::close_loop(plant, inner, opts...)`, which closes a designed inner law around its plant and returns a `ClosedLoopModel`, the plant of the outer design. `design::DrivenReferences` and `design::MeasuredOutputs` choose its channels, and `design::InnerTicks` its period ([#431](https://github.com/Wetmelon/damp/issues/431)).
- Added `design::pid(plant, rule, opts...)`, which tunes a PID on a discrete plant, by `LoopShape` or `Poles` on the sampled law itself; this form and the continuous one take a linearization. `LoopShape` now accepts a plant with a mode that its output does not show, such as a motor's angle behind a speed reading, unless that mode grows ([#431](https://github.com/Wetmelon/damp/issues/431)).
- The result of every linear law and filter design now has `to_state_space()`, its discrete tick as a block from `[r; y]` to `u`, or from `[u; y]` to the estimate ([#431](https://github.com/Wetmelon/damp/issues/431)).

### Changed

- Breaking: an `IntegralAction` now also adds steady-state feedforward of `y_ref`, so an LQI or LQGI answers a step faster and steps its command with it. `.reference_weight` scales the feedforward, and 0 gives the response of 0.5.2; the outputs settle at `y_ref` for any weight ([#391](https://github.com/Wetmelon/damp/issues/391)).
- Breaking: a `TrackedOutputs` can now go beside an `IntegralAction`, a disturbance model, or both. Each acts on the tracked outputs in its own `.outputs`, and an output that neither lists is tracked in feedforward alone. A refused list of outputs now returns `DesignStatus::bad_output_lists` instead of `bad_weights` ([#391](https://github.com/Wetmelon/damp/issues/391)).
- A `constexpr` LQR, LQI, or LQG without a disturbance model now folds its steady-state target into one gain on `y_ref`. Tracking then costs its `Law` a multiply or an addition per reference on each tick ([#391](https://github.com/Wetmelon/damp/issues/391)).
- Breaking: the reference of the LQ laws and the MPC is now named `y_ref`, beside `x_ref` and `u_ref`, and the target's map of it is `target_y_ref` instead of `target_r`. The reference of a SISO law is still `r` ([#391](https://github.com/Wetmelon/damp/issues/391)).
- Breaking: `SteadyStateTarget` is now internal (`damp::detail`). A law holds and runs its own target, and `res.target` still has the maps. `TrackedOutputs` now has its own header, `damp/design/tracked_outputs.hpp` ([#502](https://github.com/Wetmelon/damp/pull/502)).
- The simulations now tick a `float` law on a `double` plant without casts: `simulate_lti_siso` takes a `Law<kRes, float>`, and a tick may take a `ColVec<NY, float>` and return the law's command ([#277](https://github.com/Wetmelon/damp/issues/277)).
- Breaking: in the sampled simulations, the option `design::LogStride{n}` replaces the `log_stride` argument, and `MultiRateConfig` is gone (the end of the time span now bounds the run). `simulate_multirate`, `simulate_two_rate`, and `simulate_two_rate_lti` deduce their sizes, so drop their template arguments.
- Breaking: `analysis::stepinfo` is now `analysis::step_info`, and `analysis::lsiminfo` is `analysis::response_info`, which returns a `ResponseInfo`. The settling band is a named argument, `{.fraction = 0.05}`; `matlab::stepinfo` and `matlab::lsiminfo` keep their names ([#364](https://github.com/Wetmelon/damp/issues/364)).
- Breaking: `sim::write_hybrid_trace_npy(path, run)` is now `sim::write_npy(path, run)`, with the columns `t, mode, x, y, u`.
- `constexpr` designs on a continuous plant need fewer compile-time operations, 29% fewer for the largest MPC measured. A cost or a noise density sampled over a fast stable mode now keeps the precision of the slow modes ([#452](https://github.com/Wetmelon/damp/issues/452)).
- `RLS` now updates its covariance in one rank-one step, which takes about half the instructions for four parameters and keeps the covariance exactly symmetric ([#350](https://github.com/Wetmelon/damp/issues/350)).
- `damp::wrap`, `wrap_pi`, and `wrap_two_pi` no longer divide at run time when their bounds are constants, with or without `-ffast-math`. Without it, this saves a `VDIV` on a Cortex-M and a software divide on a C29 ([#502](https://github.com/Wetmelon/damp/pull/502)).
- The fast trig functions now return the same bits from g++ and clang at every optimization and fast-math setting, on a target without fused multiply-adds ([#253](https://github.com/Wetmelon/damp/issues/253)).
- Breaking: `DareMethod::RDE` is now `DareMethod::QZ`. `dare` now solves three cases that it refused: a singular `R` with a cross term, a singular `A`, and `Q = 0` with an unstable plant. It uses the extended symplectic pencil and does not iterate on `X`; a singular `R` that leaves no solution returns `bad_weights` ([#459](https://github.com/Wetmelon/damp/issues/459)).
- `design::state_feedforward` and `design::output_inverse` now refuse inputs that act almost alike (`DesignStatus::singular`), at a condition number above 1/√ε. They used to return a feedforward that was mostly rounding ([#400](https://github.com/Wetmelon/damp/issues/400)).
- `design::trim` now finds the point when the `RestTolerance` of an output is narrower than the steps its reading moves in. It could return `not_converged` there ([#442](https://github.com/Wetmelon/damp/issues/442)).
- `Poles` and `ObserverPoles` now take a pole repeated any number of times, as Jordan chains past one per input, so a plant with several inputs or readings can take an `InputDelay` or `OutputDelay` of two or more delay states. With several inputs the gain changes: a spectrum with complex pairs is now placed far better conditioned ([#234](https://github.com/Wetmelon/damp/issues/234)).
- `matlab::place` now refuses a pole repeated more than `rank(B)` times, as MATLAB®'s does. That includes any repeated pole with one input, which `matlab::acker` places ([#234](https://github.com/Wetmelon/damp/issues/234)).
- `mat::svd` and `mat::rank` of a tall or wide matrix cost much less, about a third of the `constexpr` operations for an 8×4 matrix ([#460](https://github.com/Wetmelon/damp/issues/460)).
- Breaking: the weights of `design::mpc` and the slack of a soft limit are now in the signals' own units, so adding or widening a limit no longer retunes the loop. Each was relative to the range of its signal's limits; the [migration notes](docs/migrating_0.6.md#an-mpcs-weights-and-soft-limits-are-in-the-signals-units) convert a tuned cost ([#255](https://github.com/Wetmelon/damp/issues/255)).
- Breaking: a soft `StateLimits` on `design::mhe` is now in the state's own units, as on `design::mpc`, so widening a limit no longer makes it softer. Where both ends are finite, multiply the softness by `upper − lower` to keep the same estimator ([#255](https://github.com/Wetmelon/damp/issues/255)).
- Breaking: the softness of an `OutputLimits` or a `StateLimits` is now one field, `.softness = {lower, upper}`, in place of `.lower_ecr` and `.upper_ecr`, and `MPCCost::ecr_weight` is now `slack_weight`. A softness is in [0, ∞), where 0 is a hard limit, and works best at about the signal's range ([#255](https://github.com/Wetmelon/damp/issues/255)).
- Breaking: the QP of an MPC or an MHE now holds each limit as one two-sided row, `l ≤ aᵀz ≤ u`, so `NI1` and the rows of `A_con` are half what they were. A law with an MPC is smaller, by a third with a disturbance model and two bounded outputs ([#349](https://github.com/Wetmelon/damp/issues/349)).
- Breaking: the QP solvers that an `MPC` or `MHE` runs on moved from `damp::design` to `damp::` (`AdmmSolver`, `WarmStartActiveSetSolver`, `ActiveSetSolver`, `InteriorPointSolver`, and `AdmmSettings`). You name them without a size, as in `MPC law{res, AdmmSolver{}}` and now `MHE estimator{res, AdmmSolver{}}`; `design::solve_qp` and the other one-shot solves stay in `damp::design` ([#494](https://github.com/Wetmelon/damp/pull/494)).
- A tick of an MPC or an MHE spends less time on its limits, about a third fewer instructions per limit by static count, with the same tolerances. The QP now refuses a NaN or ±Inf in any row of `A`, even a row whose bounds are unbounded ([#353](https://github.com/Wetmelon/damp/issues/353)).
- Breaking: a `constexpr` MPC design without `ActuatorLimits`, or MHE design without `DisturbanceLimits`, now gives a `Law` and a `::Tunable` with no code or RAM for those limits. Their `set_limits()` refuses to add one, and `::Dense` still takes it. The `Law` of an MPC with no limit at all solves no QP, for about a third fewer cycles per tick by static count, and has no `qp_solver()`; an MPC without `OutputLimits` or `StateLimits` carries no slack variable ([#227](https://github.com/Wetmelon/damp/issues/227)).
- `design::mhe` now takes a `DisturbanceLimits`, hard limits on `d̂` at every state of the window. Before, only `set_limits()` could give them ([#227](https://github.com/Wetmelon/damp/issues/227)).
- Breaking: the window of an `MHE` now grows from its first sample instead of starting full of copies of it. With no limit active, the estimate is that of a Kalman filter from the same start on every tick, so it recovers from a poor first guess as slowly as that filter. Seed it with `reset(x0)`, or give a `RecursiveArrival` the covariance of the guess with `reset(x0, P0)` ([#169](https://github.com/Wetmelon/damp/issues/169)).
- An `MHE` on the default QP solver now takes about a third of the RAM, and a tick while its window fills costs no more than one with the window full. In `float` its estimate is closer to the `double` one, and with a small Q/R it no longer stops for several ticks after `reset(x0, P0)` ([#497](https://github.com/Wetmelon/damp/issues/497)).
- Breaking: the status of the QP is now `last_qp_status()` on an `MPC` and an `MHE`. `MHE::last_status()` is now an `UpdateStatus`, as on every estimator, and an `MPC` has no `last_status()`. `MHEResult::H` is now `hessian()`, and `WarmStartActiveSetSolver::refactor` is gone ([#494](https://github.com/Wetmelon/damp/pull/494)).
- An `MHE` with an `OutputDelay` of one sample or more now deploys in `float`: the window reads each late reading at the state it was taken at, and the QP no longer grows with the delay ([#169](https://github.com/Wetmelon/damp/issues/169)).
- Breaking: `to_ss()` on the result of `design::state_feedback` is now `to_state_space()`, and takes `y_ref` where a target holds outputs at it. On the result of `design::mpc` it is now `unconstrained_law()`, and `to_state_space()` there includes the filter ([#431](https://github.com/Wetmelon/damp/issues/431)).
- Breaking: on the PID, PR, lead-lag, ADRC, and SMC designs, `to_ss()` and `to_tf()` are now `to_continuous_state_space()` and `to_continuous_transfer_function()`. `to_state_space()` returns the sampled law and replaces `to_discrete_ss()` ([#431](https://github.com/Wetmelon/damp/issues/431)).
- Breaking: `SOGIFLL` (formerly `SogiFll`) and `RobustExactDifferentiator` are now built from their designs, not from numbers. A `FrequencyLimits` end that is not positive is now refused, where it used to mean the default ([#405](https://github.com/Wetmelon/damp/issues/405)).
- Breaking: `Delay::init` is now `set_delay`, which keeps the samples held and refuses a delay past its buffer, and `NlmsFilter::init` is now `set_gains({.taps, .step_size, .regularization})`, with `gains()` to read it. `set_accel_gate` and `set_measurement_noise` of `ESKFOrientationFilter` now return whether they took the value, and refuse one that the filter cannot run on ([#405](https://github.com/Wetmelon/damp/issues/405)).
- Breaking: the filter designs now take a named spec, then `Ts`, as every design does: `design::notch({.center = 50.0, .Q = 5.0}, kTs)`, `design::lowpass<2>({.cutoff = 100.0}, kTs)`, `design::sogi({.frequency = 50.0}, kTs)`, `design::fir<64>({.taps = 31, .cutoff = 100.0}, kTs)` ([#206](https://github.com/Wetmelon/damp/issues/206)).
- Breaking: every filter runtime is now built from its design, and `set_gains(res)` gives it a new one and keeps its delay line. `Biquad::set_coefficients` and `FirFilter::init` are gone, and `LowPass` no longer takes a cutoff.
- Breaking: the Butterworth low-pass is now one family. `design::lowpass<N>(spec)` is its continuous transfer function, `lowpass<N>(spec, Ts)` one direct form, and `lowpass_sections<N>(spec, Ts)` the same filter in sections. `butterworth_lowpass` and `lowpass(tf, Ts)`, which repeated them and `to_coeffs`, are gone.
- Breaking: a filter now ticks with `step(x)`, as every other runtime does, instead of `filter(x)`. This covers the IIR and FIR runtimes, `NlmsFilter`, `Delay`, `MedianFilter`, `MovingAverage`, `SOGI`, and `MSTOGI`; the last two take `step(x, {.frequency, .gain}, Ts)`.
- The IIR and FIR runtimes now have `valid()`, `gains()`, and `sample_time()`, so you can tell a filter whose design was refused at run time from its zero output.
- Breaking: the result of a filter design now holds its `Ts`, so `to_state_space()` takes no argument and a coefficient set built by hand must give its `.Ts`. `design::second_order_sections(tf, Ts)` now takes the period, and `BiquadCascade::reset_identity` is gone: assign `BiquadCascade<NS, T>{}`.
- Breaking: the filter results are now named for what runs them: `FirstOrderCoeffs` is `FirstOrderSectionResult`, `SecondOrderCoeffs` is `BiquadResult`, and `FirDesignResult` is `FirResult`.
- Breaking: the header of a filter runtime (`filters/biquad.hpp`, `first_order_section.hpp`, `lowpass.hpp`) no longer includes its designs or an eigensolver. The designs are in `filters/iir_design.hpp` and `filters/second_order_sections.hpp`, and `control.hpp` still includes them all.
- Breaking: `design::pll` now takes its nominal frequency by name, `design::pll({.frequency = 50.0, .bandwidth = 60.0}, kTs)`. A `FrequencyLimits` in Hz replaces the `ActuatorLimits` on the offset, and `pll.limits()` and `set_limits()` read and move it ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Breaking: `step()` and `frequency()` of `SOGIFLL` are now in Hz, and so is the corner of `design::state_variable_filter({.corner = 20.0}, kTs)`. Both were in rad/s ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Breaking: acronyms in the names of the estimators are now in capitals, as in `PLLResult`: `SOGIFLL`, `DSOGIPLL`, `RLSGains`, `ClassicalDOBSpec` and the like ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Breaking: the scalar `ComplementaryFilter<T, T>` now builds only from a design with a `design::ScalarEstimate`, and `time_constant()` is now `gains().tau` ([#494](https://github.com/Wetmelon/damp/pull/494)).
- `EncoderTracker`, `ErrorStateKalmanFilter`, the PLLs, `SOGI`, and `MSTOGI` now accept a measured period of 0, and refuse one that is negative or not finite (`last_status()`). A NaN given to `EncoderTracker::predict` used to stay in its estimate ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Added `design::PositiveSequence{.reject_dc = true}`, which takes a DC offset out of the sequences of a `DSOGIPLL`, and `design::SinglePhase{.sogi_gain}`, which sets the generator of a `SinglePhasePLL` ([#494](https://github.com/Wetmelon/damp/pull/494)).
- Breaking: `integrator_leak` of `SinglePhasePLL` and `sogi_gain` of `DsogiPll` are no longer members. They are fields of the design's options, `design::SinglePhase{.integrator_leak}` and `design::PositiveSequence{.sogi_gain}`, which the design checks and a `Law` holds as constants. At run time, `set_gains(res)` takes a whole new design ([#405](https://github.com/Wetmelon/damp/issues/405)).
- Breaking: a sampled `design::notch` or `design::bandpass` is now `center/Q` wide at −3 dB for any center, as SciPy's `iirnotch` is. It used to narrow toward Nyquist, by a quarter at a fifth of the sample rate. One whose bandwidth reaches Nyquist is now refused ([#504](https://github.com/Wetmelon/damp/issues/504)).
- Breaking: `matlab::stepinfo` now has MATLAB®'s definitions and its `yinit`, the fourth argument. The change is measured from `yinit`, 0 unless given, and the settling extremes are taken from the end of the rise ([#505](https://github.com/Wetmelon/damp/issues/505)).
- Breaking: `design::output_inverse` now reports `output_miss`, the largest output error for a unit step that enters at the end of the preview. It replaces `truncation`, which could read 0.91 on a miss of 10 times the step ([#490](https://github.com/Wetmelon/damp/issues/490)).
- `AdmmSolver` now adapts its penalty `ρ` from the residuals, so it converges on an MPC or an MHE with weights of any size. An MHE with limits used to run to the iteration cap on every tick ([#508](https://github.com/Wetmelon/damp/issues/508)), and an MPC with a soft output limit is still slow on it ([#509](https://github.com/Wetmelon/damp/issues/509)).

### Fixed

- The fast `sin` and `cos` on a TI C29 under `-ffast-math` now keep their accuracy at large angles and call no library function. The compiler had merged the three parts of π in the range reduction into one ([#342](https://github.com/Wetmelon/damp/issues/342)).
- A `constexpr` design whose matrix or vector norm overflows when squared now compiles on g++ without `-ffast-math` ([#426](https://github.com/Wetmelon/damp/issues/426)).
- The orientation filters and `InsNavigator` now refuse a gyro reading, an IMU sample, or a `dt` that is not finite, and a negative `dt`: the estimate is held and `last_status()` says so. Before, a NaN stayed in the estimate, and some of them integrated backwards over a negative `dt` ([#478](https://github.com/Wetmelon/damp/issues/478)).
- A sampled simulation now reports failure when your own ODE solver fails before it returns a sample. It used to read past the end of an empty result ([#494](https://github.com/Wetmelon/damp/issues/494)).
- `InsNavigator::update_orientation` and `ins_update_orientation` now refuse a zero quaternion, such as a tracker sends when it loses the body. They used to take it as an exact match ([#494](https://github.com/Wetmelon/damp/pull/494)).
- The integrator leak of a `SinglePhasePLL` now empties the integral over a late sample, where it could reverse its sign ([#494](https://github.com/Wetmelon/damp/pull/494)).
- A regulator about an operating point far from 0, given a planned trajectory and a measured disturbance, now keeps the small steady-state move under the disturbance in `float` ([#494](https://github.com/Wetmelon/damp/pull/494)).
- `MHE::window_state(k)` after a `reset()` no longer reads inputs from before it ([#494](https://github.com/Wetmelon/damp/pull/494)).
- `MHE::reset(x0, P0)` on a running estimator now refuses a `P₀` too loose for its first sample, as a new estimator does. One with a full window used to accept it ([#494](https://github.com/Wetmelon/damp/pull/494)).
- `design::peaking`, `lowshelf`, and `highshelf` now refuse a gain that is not finite or that overflows their coefficients (`invalid_parameter`), where some returned a success with Inf or NaN coefficients. A second-order `pade_delay` now refuses a delay whose square overflows.
- A runtime built from a design whose numbers do not fit it (a `double` that overflows a `float`, or more taps than a `FirFilter` holds) now does not compile when constant-evaluated and is refused at run time, as its `set_gains()` refuses the design.
- A `SOGIFLL` or a PLL whose starting frequency is below its `FrequencyLimits` now starts, and restarts, at the lower end.
- A `design::lowpass<N>` designed in `double` now keeps unit DC gain when it deploys in `float`. It is refused where `float` cannot hold its poles inside the unit circle, where it used to run and diverge ([#502](https://github.com/Wetmelon/damp/pull/502)).
- `track()` on a PID whose `Ki` is 0 no longer leaves a bias in the integral of the dense `PIDController`, which nothing unwound ([#502](https://github.com/Wetmelon/damp/pull/502)).
- An `MHE` with an `InputDelay` now keeps the inputs on their way that `reset(x0)` gave it, when `update()` comes before the first `predict()` ([#502](https://github.com/Wetmelon/damp/pull/502)).
- A simulation whose plant diverges now ends at its last finite state with `success = false`. `step_info`, `response_info`, and `error_info` report the worst possible value for it, where a NaN used to pass every limit ([#502](https://github.com/Wetmelon/damp/pull/502)).
- A `float` low-pass section with a cutoff so far below the sample rate that its poles round away is now refused (`invalid_parameter`), whether it was designed in `float` or cast to it. It used to report success and output 0 ([#503](https://github.com/Wetmelon/damp/issues/503)).

## [0.5.2] — 2026-12-14

API names and headers, with the designs' math unchanged. Three changes break: `matrix.hpp` is the matrix type without the linear algebra, `InputLimits` is `ActuatorLimits`, and three setters return whether they took the value.

### Added

- `PatternMatrix` builds from a dense matrix on its pattern, `PatternMatrix<kP, float> H{m}`, and `fits(m)` says whether one is; it is no longer an aggregate ([#269](https://github.com/Wetmelon/damp/issues/269)).
- The LQ laws and the model inverses have `operating_point()`, the point they run about, and `StateFeedforward` and `OutputInverse` have `valid()`: one built from a design it refuses returns 0 until `set_gains` installs another.

### Changed

- Breaking: `matrix/matrix.hpp` is the matrix type alone, so a file that includes it and calls a solve, an eigensolver, or `expm` also includes `matrix/linalg.hpp` or that function's module (`solve.hpp`, `eigen.hpp`, …); `control.hpp` includes them all. `A.inverse()` is `mat::inverse(A)` ([#443](https://github.com/Wetmelon/damp/issues/443)).
- Breaking: `design::InputLimits` and `design::InputRateLimits` are `design::ActuatorLimits` and `design::ActuatorRateLimits`, in `design/actuator_limits.hpp`, and the limits structs' `.input` and `.input_rate` are `.actuator` and `.actuator_rate` (a SISO law's `holds_input_limit` and `input_move()` follow), so `law.limits().actuator` reads as the option it came from. The migration notes give one `sed` line for the types and the include ([#378](https://github.com/Wetmelon/damp/issues/378)).
- Breaking: `MPC::set_input_target`, `Biquad::set_coefficients`, and `BiquadCascade::set_section` return whether they took the value, and refuse one that is not finite or a failed design with nothing changed.

## [0.5.1] — 2026-12-13

0.5.0 fixed: an LQI's or LQGI's integrators on a second predict and with several inputs on their limits, a linearization at the origin that carried a zero point, the at-rest test of a linearization and trim, and constexpr designs at about half the evaluation budget. Two changes break: a linearization without an `OperatingPoint` is about no point, and the g++ floor is 13.3.

### Added

- `design::RestTolerance{.drift = {…}, .output = {…}}`, an option of `design::linearize` and `design::trim`, says how much drift counts as rest per state (and how far an output may be from 0 or its target), so a model whose terms cancel at its rest point is no longer refused with `not_at_rest` ([#399](https://github.com/Wetmelon/damp/issues/399)).

### Changed

- Breaking: `design::linearize` without an `OperatingPoint` gives a result about no point, so a design on it is the plain design and its `::Tunable` and `::Dense` hold no zero point; a model whose output at the origin isn't 0 is refused with the new `DesignStatus::output_offset` and takes `OperatingPoint{}` ([#396](https://github.com/Wetmelon/damp/issues/396)).
- Breaking: the supported g++ floor is 13.3: g++ 11 and 12 don't deduce a law through `LQR`, `LQI`, `LQG`, or `LQGI`, and `make` checks the floor with the g++ that `CONFIG_GCC_FLOOR` names ([#415](https://github.com/Wetmelon/damp/issues/415)).

### Fixed

- An LQI or LQGI whose integrated outputs read the input no longer kicks its integrators when `predict()` runs twice with no `control()` between, and under back-calculation a second predict no longer takes the clamp's excess back twice ([#403](https://github.com/Wetmelon/damp/issues/403)).
- With several inputs, an LQI's or LQGI's default anti-windup decides per input, so an input held on its limit no longer leaves a steady error, which depended on how the law got there, on a channel whose input is free ([#393](https://github.com/Wetmelon/damp/issues/393)).
- Constexpr designs need about half the compile-time evaluation budget they did, with bit-identical results; an offset-free MPC with an input delay and two readings now fits g++'s default `-fconstexpr-ops-limit` ([#107](https://github.com/Wetmelon/damp/issues/107)).
- A `constexpr` LQG or MPC with a filter samples the delayed plant once for its law, its filter, and its target, and works out a disturbance model's channels once, so an offset-free MPC with an input delay and four readings now fits g++'s default `-fconstexpr-ops-limit`, with bit-identical results ([#419](https://github.com/Wetmelon/damp/issues/419)).

## [0.5.0] — 2026-12-09

The API shape in one breaking release: designs and laws about an operating point, absolute at every boundary; the spec after the plant names its type; options that exclude each other refused together; one tick shape and return type for every law and estimator; and the old names and namespaces gone. Each break is marked, and [docs/migrating_0.5.md](https://github.com/Wetmelon/damp/blob/v0.7.1/docs/migrating_0.5.md) lists them.

### Added

- User docs at [wetmelon.github.io/damp](https://wetmelon.github.io/damp/), and as `damp-docs.zip` to read offline: the guide, the examples, and a page per design, option, and spec (a cost, poles, a gain, a PID rule, a design's `*Spec`) written from the headers, each spec's fields and the designs that take it on its page ([#102](https://github.com/Wetmelon/damp/issues/102)). The README is now for developers working on Damp.
- `design::trim` finds where a nonlinear model rests: x and u with ẋ = 0, some states and inputs held and some outputs at targets, as an `OperatingPoint` that `design::linearize` takes ([#336](https://github.com/Wetmelon/damp/issues/336)).
- `design::OperatingPoint{.x, .u, .y}`: one type for a model's state, input, and output at a point, its sizes and scalar from braces or from ColVecs in hand as `StateSpace{.A, .B, .C}` takes them, a field left out ahead of a given one written `{}`.
- `design::state_feedback`, `design::observer`, and `design::kalman` take the linearization itself as the plant, `design::state_feedback(design::linearize(f, h), kTs, …)`, or an `OperatingPoint` option, and their laws and filters work in absolute units about it: x, y, r, and a planned trajectory in, u out, the target and the limits absolute ([#336](https://github.com/Wetmelon/damp/issues/336)).
- `design::mpc`, `design::mhe`, `design::state_feedforward`, and `design::output_inverse` take the linearization as the plant or an `OperatingPoint` option too: the MPC and the MHE run in absolute units with their limits absolute, the QP in deviations inside, and the inverses' x*, u*, and y* are absolute ([#336](https://github.com/Wetmelon/damp/issues/336)).
- `set_operating_point(op)` on `::Tunable` and `::Dense` moves the point a law, a filter, or a model inverse runs about, the gains and the limits kept; on a `constexpr` design's `Law` the point is constants of the type, and a law without one pays nothing.
- About an operating point everything a runtime takes or reports is absolute: an estimator's `state()`, `step()`, and `set_state(x)`, a `DemandLimit`'s ends, and `set_operating_point(op)`, which takes the plant's point on `FixedGainObserver` and `KalmanFilter` as on a law, on a model with delay states too, where `operating_point()` returns the plant's point and one of another size does not compile. The deviation a runtime works in is internal, read in place as `at_command()`.
- Every law and estimator about an operating point far from zero gives what the same design on deviations by hand gives, to the rounding of what it returns, in float and under `-ffast-math`: nothing inside is rounded at the point's size. That holds for a disturbance model's anchor too, in an LQG, an MPC, and a target and an observer composed by hand with `SteadyStateTarget::anchor`.
- `set_operating_point(op)` on an MPC and an MHE takes the plant's point as an LQ law's does: `.x` and `.u` left out are 0, and `.y` is asked for only where the runtime reads it (always on an MHE).
- `LinearizationResult::drift` keeps the model's ẋ at the point and `at_rest()` says whether it is 0 to the rounding of its terms: `design::linearize` still succeeds at any point, for analysis.
- A design that builds a law or a filter on a linearization refuses one whose point is not an equilibrium, with the new `DesignStatus::not_at_rest`, where it would have held a point the plant leaves; `design::trim` finds a point at rest, and a `StateSpace` with an `OperatingPoint` option is taken as the caller states it.

### Changed

- The option matrices of `docs/design_calls.md` mark the options that exclude each other and name each group under the matrix: `IntegralAction`, `TrackedOutputs`, and a disturbance model, and the filter specs ([#355](https://github.com/Wetmelon/damp/issues/355)).
- Breaking: `design::linearize` and `design::trim` refuse a point or a guess that is not finite with `invalid_parameter`, as every design does, where it was `bad_weights`.
- Breaking: `design::linearize` takes its point as an `OperatingPoint` option and its step as a `JacobianStep`, and without a point linearizes at the origin with the sizes from the model's parameter types, `design::linearize(cart_pole, encoders)`; `LinearizationResult::operating_point` replaces `x_op`, `u_op`, and `y_op`.
- Breaking: `design::relay_test` takes its bias and setpoint as `design::OperatingPoint{.x = {}, .u = {bias}, .y = {setpoint}}`, the point every design takes, and `RelayTestResult::operating_point` is one; the relay test's own `OperatingPoint{.setpoint, .bias}` is gone.
- The pendulum example finds its holding torque with `design::trim` instead of writing τ = −m g ℓ sin θ by hand, and the cart-pole and end-to-end examples linearize at the origin with no point spelled.
- The pendulum's law carries its trimmed point, so its tick is `law.step(x)` and its `InputLimits` are the motor's own; the cart-pole and end-to-end examples pass their linearization as the plant, with no `to_state_space()`.
- The heater MPC example's law carries the ambient as its operating point, so its tick is `law.step(setpoint, temperature)` in °C.
- Breaking: the spec after a design's plant (or `pll`'s `f_nom`) and `Ts` names its type, with no default: `state_feedback` takes `LQRCost`, `Poles`, or `Gain`, `observer` takes `KalmanNoise`, `ObserverPoles`, or `ObserverGain`, and `mpc`, `kalman`, `mhe`, `classical_dob`, and `pll` take `MPCCost`, `KalmanNoise`, `ClassicalDobSpec`, and `PLLSpec`. Bare braces there don't compile, and the message names the kinds the slot takes; a design that takes its spec first, `design::dob({…}, kTs)` and the like, is unchanged ([#343](https://github.com/Wetmelon/damp/issues/343)).
- Breaking: the costs are named for what they are: `LQRWeights` is `LQRCost`, `MPCWeights` is `MPCCost`, `TerminalWeight` is `TerminalCost`, and `kind::Weights` is `kind::GainSpec`; [docs/migrating_0.5.md](https://github.com/Wetmelon/damp/blob/v0.7.1/docs/migrating_0.5.md) lists each old spelling and its replacement.
- Breaking: `OFLQG` and `OFMPC` are gone: an LQG or an MPC with a disturbance model deploys as `LQG law{res}` or `MPC law{res}` (or `Law<kRes, T>`), and `LQG` takes a design with a disturbance model ([#271](https://github.com/Wetmelon/damp/issues/271)).
- Breaking: `design::steady_state_target` is the designs' detail: a law's target is its design's `res.target`, which `SteadyStateTarget target{res.target}` runs, beside a filter of your own if you compose one ([#272](https://github.com/Wetmelon/damp/issues/272)).
- Breaking: `MPCCost` names no size: each weight is a `Matrix`, a scalar for one, or left out, and the design sizes it from the plant, so `MPCCost{}` is the default cost on any plant.
- Breaking: every estimator's `update` returns nothing, and `last_status()` says whether it took the reading, the INS aiding functions `ins_update_*` included; its `step` returns the estimate, now on the orientation filters, the PLLs, `SogiFll`, `StateVariableFilter`, and `RobustExactDifferentiator`, whose `update(f)` is `step(f)`, and `RLS::predict(φ)` is `RLS::output(φ)` ([#294](https://github.com/Wetmelon/damp/issues/294)).
- The PLLs, `SogiFll`, and `RobustExactDifferentiator` refuse a sample that is not finite, where a NaN used to stay in their state, and `last_status()` says so; a PLL's phase runs on at its frequency over the sample it refuses ([#294](https://github.com/Wetmelon/damp/issues/294)).
- `ErrorStateKalmanFilter::reset()` forgets the last status with the error state kept, as the other filters' `reset()` does.
- `ParameterDriftMonitor::set_gains(spec)` retunes its time constants at its design's Ts, refusing what the design refuses, as `RLS` and `DOB` do.
- Breaking: `ParameterDriftMonitor` is built from the new `design::parameter_drift_monitor({.fast_time, .slow_time, .threshold}, Ts)`, its two averages tuned by time constants in seconds instead of per-sample weights, and refuses a residual that is not finite.
- Breaking: `design::InnovationRecord` is gone: every filter's `Law` and `::Tunable` keep their last innovation, NY scalars of RAM, so `innovation()` always compiles, and `KalmanFilter` (of its model's own reading) and `ESO` keep theirs too ([#295](https://github.com/Wetmelon/damp/issues/295)).
- Breaking: an LQ law or an MPC with one input returns its command as a number, as a SISO law does, so a tick no longer ends in `(0)`; `applied()`, an MPC's `input_target()` and `StateFeedforward::control` and a one-input `ActionGovernor`'s call read a number too ([#376](https://github.com/Wetmelon/damp/issues/376)).
- Breaking: `InputDelay`, `OutputDelay`, and `DemandLimit` are `design::`, as every other option is, so a design call spells its options one way, `design::InputDelay{θ}` in `discretize` too; `OperatingPoint` is `design::OperatingPoint` ([#363](https://github.com/Wetmelon/damp/issues/363)).
- Breaking: `design::NoDisturbance` is gone: a design without a disturbance model leaves the option out.
- Breaking: every runtime spells only the contract's names: an LQ law's `getK()` is `gains()`, `FixedGainObserver`'s `gain()` and `set_gain(M)` are `gains()` and `set_gains(M)`, and `MHE::set_initial_state(x0[, P0])` is `reset(x0[, P0])`, which now forgets the window too, as every estimator's `reset(x0)` restarts ([#259](https://github.com/Wetmelon/damp/issues/259)).
- Breaking: the last names beside the contract's are gone: `DOB::gain()` and `DOBResult::gain` are `innovation_weight`, `FirstOrderPlantEstimator::gain()` is `steady_state_gain()`, `ActionGovernor`'s `set_constraints(A, b)`, `set_bounds(b)`, `A()`, and `b()` are `set_limits(lim)`, `set_limits(b)`, and `limits()`, `Delay::get_delay_samples()` and the ODE solvers' `get_step_size()` and `get_options()` drop their `get_`, and the `io::` inputs tick with `step(raw)` instead of `update(raw)` ([#259](https://github.com/Wetmelon/damp/issues/259)).
- Breaking: `motor::FOController`'s tick is `step(…)`, not `current_controller(…)`, and its model and PIs are private: `d_axis()` and `q_axis()` read the PIs, `set_limits(d, q)` moves their limits, `set_model(Ldq, R, lambda)` takes a re-identified model, and `set_plant_inversion(on)` replaces `plant_inversion_ff` ([#259](https://github.com/Wetmelon/damp/issues/259)).
- Breaking: on a design with a disturbance model, `FixedGainObserver::state()` and `step()` return the estimate [x̂; d̂], by value, and `set_state(x)` takes it, where 0.4 read and wrote the stored deviation from the anchor; `at_command()` reads that deviation, by const reference.
- `StateEstimator` takes an estimator whose `step` returns its estimate by value, as one that stores a deviation does.
- `StateFeedback` and `MPC` share one set of tick forms, `control`, `step`, and `track` with or without r, d, and a planned trajectory, so the two can't drift apart ([#270](https://github.com/Wetmelon/damp/issues/270)).
- Breaking: `gyro_density` and `accel_density` of `design::eskf_imu`, `eskf_marg`, and `ins_eskf` are one-sided amplitude densities, as a datasheet gives them and as `damp::reading_variance` takes one, so the same number now gives half the process noise; multiply a value tuned on 0.4 by √2 to keep its filter.

### Fixed

- An LQI or LQGI with the default anti-windup rests on its input limit while the error holds it there: each integrator takes the part of its step the clamp leaves, where it held the whole step and the command dipped under the limit and back every few ticks ([#362](https://github.com/Wetmelon/damp/issues/362)). A design whose anti-windup map (∂u/∂ξ)⁺ cannot be formed is refused, `not_converged`, whatever its tracking time.

## [0.4.1] — 2026-12-04

0.4.0 finished: `Law` ticks within a few instructions of careful hand-written C, the examples in the 0.4 shape, docs that agree with 0.4, and the API changes 0.4.0 missed: `KalmanNoise{.Q, .R}`, both required, and the disturbance's random walk on its model. Each break is marked, and [docs/migrating_0.4.md](https://github.com/Wetmelon/damp/blob/v0.7.1/docs/migrating_0.4.md) lists them.

### Added

- A named `LQRWeights` and `MeasuredDisturbance` take a scalar for a 1 × 1 field as inline braces do, and the lists take one pair of braces as `Poles` does: `TrackedOutputs{0, 2}`, `Harmonics{1, 5, 7}` ([#258](https://github.com/Wetmelon/damp/issues/258)).
- `docs/migrating_0.4.md`: the 0.3 spelling and its 0.4 replacement for every break, by topic, linked from the README and the guide.
- `damp::reading_variance(asd, B)`: a reading's variance for `KalmanNoise::R` from a datasheet's noise density and the noise bandwidth of the sensor's filter.
- `damp::clamp_with_side` returns a clamp's value and the end it was clamped to.
- A test runs `design::linearize` at compile time into an LQG and its `Law`, and `make` checks that it fits clang's default constexpr budget, as the sketches must.
- `make` compiles a reference tick of each family for the Cortex-M cores firmware ships with, and fails when one grows past its budget or gains a division, a square root, or a library call.

### Changed

- Breaking: `KalmanNoise` is `{.Q, .R}`, both required, and a disturbance model carries d's random walk as `.walk` (`InputDisturbance{.walk = q}`), so one noise serves a design with or without one. The concept `DisturbanceSpec` is `DisturbanceModel`.
- Breaking: `PIDController`'s `integral()`, `set_integral()`, and `derivative()` are `i_term()`, `set_i_term()`, and `d_term()`: they return the I and D terms in u's units, not ∫e or de/dt.
- Breaking: on a measured state with no delay states, `step(x)` hands x to the law without storing it, so a `control()` after a `step()` reads the state the last `update()` gave.
- The LQ, PID, and super-twisting `Law` ticks cost about what careful hand-written C does: the balancer LQI's is 16% shorter on Cortex-M4F at g++ -O3.
- Every example deploys its design as `Law<kRes, float>` or as the runtime built from the result, designed on the continuous plant with its delays and limits as options, and ticks it with no hand clamp or forwarding wrapper.
- Every example's SIL runs the sketch's own float law and fails when a result leaves its band, so `make` catches a change in behavior, not only a crash.
- The cart-pole example is the path from a nonlinear model to firmware: `design::linearize` at compile time, an LQG on the two encoders within a force limit, and a SIL on the flashed law.
- The pendulum example redesigns at start-up as `::Dense`, for an angle it learns then, and the end-to-end workflow example checks its LQGI's margins from the design's `to_ss()`.
- The heater examples design with the dead time as an `InputDelay` and one per-second cost, so the heat-up ends without overshoot, and the LQG's SIL writes `heater_lqg.html`.
- The ESKF example absorbs `imu_pose`, and one INS example, `ins_navigator`, replaces `ins_eskf` and `ins_mechanization`.
- Every sketch includes one Arduino host stand-in, `examples/arduino_host.hpp`, and `tools/run_example.sh` runs a failing example once with its stderr shown.
- `make` names on its last lines each check that passed without running because its tool is missing, and the option-table check fails on a design list it can't read.
- The README and the guide deploy a `constexpr` design as `Law<kRes, float>`, `::Tunable`, or `::Dense`, and a design made at start-up as its runtime, `LQR law{res.as<float>()}`.
- `docs/known_limitations.md` gives the constexpr budget each kind of design needs on g++ and clang, and every example fits both compilers' defaults.
- `docs/design_calls.md` is down to the shared rules, the option matrices, and one line per design; the rest is in each design's Doxygen.
- `AGENTS.md` is a page of rules and links again, and the API narrative it held is `docs/architecture.md`.
- The guide and `docs/known_limitations.md` give one claim per bullet, and each gives delays a section of its own.
- Damp forces no inlining, so the optimization level decides, and a `Matrix` is trivially copyable, so a small one comes back from a call in registers.
- The ring buffers step their indices with a compare instead of a division, and the PLLs take a fixed-rate `step(…)` at the design's Ts: a FIR tap takes 40% fewer instructions on a Cortex-M33.
- The ADRC, super-twisting, moving-average, classical DOB, RLS, drift-monitor, and excitation ticks no longer divide: each reciprocal is stored where its value is set.
- An MPC or MHE on the default QP solver ticks faster on every compiler, and a law built at compile time factors nothing on its first tick.
- An MPC tick on a held reference forms no preview of it: `MPC::Reference` is the held reference and a `Preview` the tick's other argument, every call spelled as before.
- `ActionGovernor` and `design::project_affine` project on the known factor of the identity, with no factorization per call.
- An LQ law's tick does no division and no design-time work: a `DemandLimit` is part of a `Law`'s gain, and on `::Tunable` and `::Dense` what it takes of the gain is formed where gains or limits are set.
- The filter of an LQG, an OFLQG, or an MPC updates in the function that fences its estimate, with one test for a reading that is not finite.
- The matrix arithmetic and the Kalman-family ticks do less work: results built in place, reciprocal pivots, no library call per row, and each fixed term formed once.

### Fixed

- An ESKF predict adds Q_c's symmetric part for every G; with a G other than the identity it added Q_c as given.
- A braced `StateSpace` takes its scalar from A alone, as a `Matrix` literal does, so integer entries beside a double A deduce instead of failing ([#291](https://github.com/Wetmelon/damp/issues/291)).
- Docs that disagreed with 0.4: a filter's innovation and a reading that is not finite, `design::mpc`'s weights scaled by its limits' ranges (#255), stale `lqr(…)` cites, dead `foc_switching` links, and two Doxygen blocks that documented nothing.
- A law default-constructed is no longer `valid()`: it commands 0 until a design is assigned or a `set_gains` installs the whole law ([#256](https://github.com/Wetmelon/damp/issues/256)).
- A misuse's first error now says what to do: a wrong LQ alias names the options that make its kind, an option a design doesn't take names the designs that do, and a family with no `Law` says to build its runtime ([#257](https://github.com/Wetmelon/damp/issues/257)).

## [0.4.0] — 2026-12-01

One design call per law, a positional core and a trailing pack of options; one runtime contract for every law and estimator; `Law<kRes, T>` constant by default, a design paying only for what it uses; bumpless handover with `track`; and a move limit that is a rate per second. Most of the API breaks, and each break is marked.

### Added

- Every LQ law, MPC, and SISO law hands over bumplessly: `track(u, …)`, a twin of each `step(…)` with the applied input first, runs in place of `step` while another source drives the plant, and the next `step` starts from u. `design::Handover{.fade_time}` fades the first command of a law with nothing to preload (LQR, LQG), and a law without it is the type and size it was.
- `SisoLaw`, `RecursiveEstimator`, `ReportsUpdateStatus`, and `ResetsEstimate` in `concepts.hpp` state the runtime contract of a SISO law and of an estimator, and `tests/test_contract.cpp` checks every runtime against it and lists each gap left. SMC, STSMC, ADRC, the Smith predictor, `Cascade`, `SwitchedController`, and ESC now meet it, so a `SwitchedController` hands any law over, not only a PID.
- Every estimator has `valid()` and `last_status()`, and `reset()` where it holds an estimate (the Kalman filters, EKF and UKF, the ESKFs, the observers, the DOBs, RLS, and the orientation filters): one built from a failed design changes nothing, and a reading that is not finite is refused, the estimate left as it was.
- `Law<kRes, T>` deploys every family's design: PID, PR, lead-lag, repetitive, SMC, STSMC, ESC, Smith predictor, and MHE join the LQ laws, the filters, and MPC, and a failed `constexpr` design does not compile wherever its Law is declared. A repetitive design made at start-up runs on the buffer its call names, `design::repetitive<MaxPeriod>(spec, Ts)`.
- Every LQ law takes `gains()`, `set_gains(K)`, and `set_gains(res)`, a redesign of the same shape with its filter; `FixedGainObserver`, `ESO`, and the model inverses take `set_gains(res)`, and SMC, STSMC, ADRC, and ESC `gains()`/`set_gains()`, each refusing a value out of its domain.
- `InputRateLimits{.lower, .upper}` bounds the move from the input applied last tick on every LQ law and every SISO law but ESC, as it bounds Δu in an MPC's QP, and the law's memory holds against that clamp.
- `AntiWindup{.limits}` bounds a PR law's resonant sum in u's units, as it bounds a PID's I term, and `PRLimits::resonant` moves it at run time.
- `MPCResult::limits` holds the limits an MPC starts with, as every other design result does, and limits edited there rewrite the QP's bounds as `set_limits` would.
- A gain you hold runs with every option of its design: `design::Gain{.K}` in `design::state_feedback`'s weights' slot, and `design::ObserverGain{.M}` as `design::observer`'s spec or among `state_feedback`'s and `mpc`'s options, each refused unless it is finite and stable on the design's model. `matlab::lqgreg(kest, K)` takes a bare K the same way.
- Pole placement with every option of its design: `design::Poles{…}` places an LQ law's gain, `design::ObserverPoles{…}` its filter or an MPC's, and `design::observer(plant, [Ts,] {p, …}, opts…)` a filter's error poles, on the same results and runtimes. The poles are sized from the plant, so a wrong count does not compile.
- A filter design's result carries its error poles `e` and `is_stable()`, whatever its gain spec.
- `KalmanFilter` on a design with a disturbance model reports `state_estimate()` and `disturbance_estimate()`, as `FixedGainObserver` does.
- `MeasuredDisturbance{.Bd}` is an option of `design::state_feedback` (every LQ law), `kalman`, `observer`, `mhe`, and `steady_state_target`, as of `design::mpc`: the target is the steady state under the d read each tick, `step(r, d, y)`, and a filter takes d as a known input, so d̂ estimates only the part of a load it does not measure.
- `MPC` and `OFMPC` take a feedforward from a planned trajectory, `control(r, x_ref, u_ref)` and `step(r, x_ref, u_ref, y)`, as the LQ laws do, and pose the QP about it; the output and state limits stay absolute.
- `design::mpc` and `design::steady_state_target` take a `TrackedOutputs{{i, …}}` without a disturbance model, as `state_feedback` does: r holds the outputs it lists, and the QP weighs the others toward their steady-state values.
- Every sampled design takes its delays as options on the continuous plant: `design::mpc` now takes an `InputDelay`, and `OutputDelay<M>{θ}`, a late reading, is an option of `kalman`, `observer`, `mhe`, `steady_state_target`, and of `state_feedback` and `mpc` with a filter. The filter carries the late readings' delay states and estimates the current state, and the gain and the QP read none of them.
- `design::mhe<NH>(plant, Ts, noise, …)` designs a moving-horizon estimator from a continuous plant, its noise read as `design::kalman` reads it, with `kalman`'s delays, measured disturbance, and disturbance models, whose d it estimates in its window (`disturbance_estimate()`).
- `MHE` reads and moves its limits with `limits()`/`set_limits()` (`MHELimits`, its `state` and `disturbance`), reports its soft limits' slack with `last_slack()`, splits its tick into `predict(u)` and `update(y)`, and `Law<kRes, T>` names it.
- `design::RecursiveArrival{}` propagates an MHE's arrival covariance each tick, so an uncertain prior from `set_initial_state(x0, P0)` gives way to the readings at once.
- `Matrix{{1.0, 0.0}, {0.0, 1.0}}` deduces its size and scalar from its rows, and `StateSpace{…}` its noise inputs from a named `.G` and `.H`, so neither names its sizes.
- The `StateSpace` operators `*`, `+`, and `-` take the optional an earlier one returned, so a chain such as `P * C * F` composes and is checked once.
- `state_gain()`, `delay_gain()`, and `integral_gain()` on a state-feedback result give K's columns on the plant's states, the delay states, and the integrators.
- `design::DisturbanceSpec`, `DisturbanceModelFor`, `FilterSpec`, and `GainSpec` name what the designs check an option against, so a test can ask whether an option fits a plant.
- `design::LoopShape` takes a relay test's `Ultimate{.Ku, .Tu}`, a phase-margin PID at the measured point, so a relay autotune result goes straight to `design::pid`.
- `design::complementary({.tau})`, `design::madgwick({.gyro_error})` (or `{.beta}`), and `design::mahony({.Kp, .Ki})` design the gain-tuned orientation filters, Madgwick's β from the gyro's error.
- The excitation designs, `design::dob`, `classical_dob`, `rls`, `state_variable_filter`, and the ESKF designs carry a `DesignStatus` beside `success`, which a runtime built from a failed `constexpr` design names in the compile error; `design::rls` also refuses a θ₀ that is not finite.
- `Delay::init(seconds, Ts)` sets a delay given as a time, and refuses one that is not a whole number of samples.
- The guide's encoder recipe: an encoder read every N ticks, `predict()` every tick and `update()` per reading, with the gain designed for the reading interval.
- The guide says who owns a law and how to retune one under an ISR, and that a design ticked from another file is `inline constexpr` in a header, which Clang needs to link the law.

### Changed

- Breaking: one design call per law, a positional core and a trailing pack of options in any order: `design::state_feedback(plant, [Ts,] weights, opts…)` replaces `lqr`, `lqi`, `lqg`, `lqgi`, and `oflqg`, `design::mpc` absorbs `ofmpc`, and the options (`IntegralAction`, `KalmanNoise`, a disturbance model, `InputDelay`, …) pick the law. `LQRWeights{.Q, .R, .N}` and an `IntegralAction{.Q, …}` with the integrators' own cost replace `LQRConfig` and `LQIConfig`, and the weights and a `KalmanNoise` take their sizes from their fields.
- Every design option names its kind (`design::OptionOf<O, Kind>` tests it), and a design given a kind twice, or one it does not take, says which it takes; `docs/design_calls.md`'s option matrices are printed from the same lists.
- Breaking: a SISO law's tick is `step(r, y)`, not `control(r, y)`, so `control` means one thing everywhere, an LQ or MPC law's command from what it already holds. `SisoController` asks for `step`, and STSMC's `control_sliding(s)` is `step_sliding(s)`.
- Breaking: every law reads and sets its limits with `limits()`/`set_limits(lim)` and its gains with `gains()`/`set_gains(g)` in place of public members (`u_lim`, `integral_lim`, `demand_lim`, `disturbance_lim`, a PID's gains), each refusing a value out of its domain. An `InputLimits` among the design's options replaces every `u_lim`, and a design's result holds its law's starting limits as `limits`.
- Breaking: a `constexpr` design's `Law<kRes, T>` is constant by default: it takes its structure from the design (its terms, its sizes, its matrices' nonzeros), and its gains and limits are constants of the type, with no `set_gains` or `set_limits`. `Law<kRes, T>::Tunable` holds them as members that `set_gains` and `set_limits` retune within that structure, `::Dense` (was `::Runtime`) is the family's dense runtime, and `::Constant` is gone.
- Breaking: `Law<kRes, T>` of a design made at start-up does not compile, and its message names `::Dense`, the runtime such a design runs as, so `Law` is constant wherever it compiles.
- Breaking: a filter's `Law<kRes, T>` and `::Tunable` (an observer's, an LQG's, an MPC's with a filter) keep the last innovation only with the new `design::InnovationRecord{}` option, and `innovation()` does not compile on them without it; `::Dense` always keeps it.
- An LQ law's `Law<kRes, T>` holds its integrators' step and tracking time as constants of the type, as it holds its gains.
- Breaking: a `constexpr` design pays only for what it uses: an option or a term it leaves out (a limit, a PID's derivative filter, an SMC's boundary layer, …) and a matrix entry that is exactly 0 cost its `Law` and `::Tunable` no code and no RAM, and `set_gains` and `set_limits` refuse to add one; `::Dense` keeps every gain and limit settable ([#221](https://github.com/Wetmelon/damp/issues/221)).
- Breaking: a limit on an OFLQG's or OFMPC's d̂ or on an ESC's operating point is a design option, `DisturbanceLimits` or `OperatingPointLimits`, without which a `Law` holds no clamp for it.
- Breaking: `InputRateLimits` is a rate in u's units per second on every law, LQ, MPC, and SISO, not a move per tick: divide an old value by Ts. Each law converts it to a move per tick where the limit or the period is set, not on each tick, and `limits().input_rate` reads it back per second.
- Breaking: an LQ law's and an MPC's `applied()` is the input applied this period, its command until a `back_calculate` reports another, and their one record: they have no `last_command()`, which no tick read.
- Breaking: `Cascade`'s `limits()` and `set_limits()` are its inner law's, and `SwitchedController`'s are the active law's, its `set_limits()` setting every law's.
- Breaking: `SwitchedController::last_u()` is `last_command()`, the name every SISO law gives it, and `PRController` and `LeadLagController` have one too.
- `LeadLagController::back_calculate` moves its recursion only when the output was clamped.
- `StateFeedback` is the one runtime of every LQ design, and `LQR`, `LQI`, `LQG`, `LQGI`, and `OFLQG` are aliases of it that refuse another kind's design, so `LQG law{res}` reads as before, and every law with a target shows it as `target`.
- `OFMPC` is an alias of `MPC`, which now also runs a design with a `KalmanNoise` and no disturbance model. Breaking: a measured-state `MPC` loses `state_estimate()` and `MPC::Result`.
- Breaking: `design::observer(plant, [Ts,] spec, opts…)` is the one filter design, its gain spec positional (a noise, error poles, or an `ObserverGain`), returning `ObserverResult<…, Spec>`, and `design::kalman` is its name for a noise. A state-feedback or MPC design's filter is `.observer`, not `.kalman`, and `Law<kRes, T>::Recursive` of a filter placed or given does not compile.
- Breaking: `design::kalman` takes its noise right after the plant and `Ts`, sized from them, so bare braces take it: `design::kalman(plant, Ts, {.process = Qc, .measurement = 0.01})`.
- Breaking: one PID design call, `design::pid(model, Ts, rule, opts…)`, takes an `FOPDT`, an `Ultimate`, or a continuous plant and the rule `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles{…}`, or gains you have as `Parallel{…}` or `Standard{…}`. It replaces `simc`, `amigo_kappa_tau`, `pidtune`, `pid_pole_placement`, `design::pid(Kp, Ki, Kd)`, their spec structs, and `PIDGains::discretize`, and `matlab::pidtune` returns continuous `PIDGains`, which `matlab::c2d(gains, Ts)` deploys.
- Breaking: what a PID rule does not set is an option of `design::pid`: `InputLimits` (one input), `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}`, and `AntiWindup{.tracking_time, .limits}`, the integral term's clamp in u's units.
- Breaking: no PID rule seeds a tracking time, so every PID's integral holds against a clamp unless an `AntiWindup{.tracking_time}` asks for back-calculation, and `PIDGains::tracking_time`, in seconds, replaces `Kbc` (`Kbc/Ki` gives the old numbers).
- Breaking: a PID hands over with `track(u, r, y)` in place of `track(u, y)`, `disable(u)`/`enable()` and `PIDRuntimeMode`, and the first `step(r, y)` after it returns u; `FOController`'s `disable`/`enable` become `track`.
- Breaking: `ContinuousPID` is folded into `PIDController::step(r, y, dt)`, the same law at a measured period, which the PLLs' loop filters and `FOController` run on.
- Breaking: the motor current loop is a `design::pid` design, `motor::current_loop_pi(L, R, ω_c, Ts, opts…)` with Kp = ω_c·L and Kᵢ = ω_c·R, and `FOController` takes each axis's design, with `set_gains(d, q)` in place of `tune(ω, b)`.
- Breaking: the SMC, STSMC, ADRC, and ESO designs take a spec, then `Ts`, then options (`design::smc({.lambda, .k, .b0, .phi}, Ts, opts…)`), and refuse a `Ts` that is not finite and positive, so `Ts = 0` is no longer a continuous design; `stsmc_gains` is `{.k1, .k2, …}`.
- Breaking: the lead-lag designs take a spec, then Ts, and return one `LeadLagResult<T, NS>`, so `lead_lag`'s series runs as `LeadLagController<T, 2>`; `design::repetitive` and `repetitive_binomial` take `({.w0, .gain, .q, .lead}, Ts)`, its `lead` in seconds.
- Breaking: `design::pr` takes `PRSpec{.Kp, .Ki, .w0, .wc}` and its tracking time as an `AntiWindup{.tracking_time}` option, as `design::pid` does; the result holds both in `PRGains`, and `Tt` is `tracking_time` everywhere.
- Breaking: `HarmonicSuppressor` is folded into `PRController`: `design::pr(spec, Ts, design::Harmonics{{1, 5, 7}})` runs one resonator per harmonic, and `harmonic_suppressor`, `pr_harmonics`, and `set_fundamental` are gone (`set_frequency` moves the bank, and returns false where it ignored a frequency).
- Breaking: `design::pr` and the lead-lag designs refuse `Ts = 0` with `invalid_sample_time`; the result's `to_ss()` and `to_tf()` are the continuous law.
- Breaking: `ESCSpec`'s frequencies are in rad/s, `dither_omega`, `hp_omega`, and `lp_omega`, and `design::esc`'s result holds its gains as `gains`.
- Breaking: `design::smith_predictor(FOPDT{.K, .tau}, Ts, InputDelay<N>{θ}, primary, opts…)` replaces `smith_predictor_from_fopdt` and `smith_predictor_from_pid`, exact for a fraction of a sample of delay, and its primary is any `SisoLaw`, whose limits are the predictor's.
- Breaking: `design::smith_predictor` with `AMIGO` does not compile, since its primary sees the delay-free plant.
- Breaking: the PLLs take `design::pll(f_nom, Ts, {.bandwidth, .damping}, opts…)` in place of fixed loop gains, an `InputLimits` bounding the frequency offset, and retune with `gains()`/`set_gains()`.
- Breaking: the disturbance observers take the design shape, `design::dob({.bandwidth, .leak_time}, Ts, opts…)` and `design::classical_dob<NQ>(plant, Ts, {.q_bandwidth}, opts…)`, with a `DisturbanceLimits` option on d̂ and an `InnovationDeadband` for `dob`, in place of per-sample gains and hand-discretized arrays.
- Breaking: `EncoderTracker` and `RelayAutotuner` are built from `design::encoder_tracker({.bandwidth}, Ts, opts…)` and `design::relay_test({.amplitude, .hysteresis}, Ts, opts…)` in place of `EncoderTrackerConfig` and `RelayAutotuneConfig`, the relay's output limit an `InputLimits`.
- Breaking: recursive least squares is `design::rls<NP>({.memory = τ, .p0}, Ts, opts…)` → `RLS<NP, T>`, its forgetting a memory in seconds, in place of `rls_vector(RlsConfig{…})` → `RlsVector`; `FirstOrderPlantEstimator` is built from `design::first_order_plant_estimator({.memory, .p0, .confidence_scale}, Ts, …)` the same way.
- Breaking: `design::state_feedforward` and `design::output_inverse` take a discrete model, or a continuous plant and `Ts`, then options: an `InputDelay`, and `output_inverse`'s outputs as a `TrackedOutputs`.
- Breaking: `matlab::lqr`, `dlqr`, `lqry`, `lqi`, and `lqgtrack` call `design::state_feedback`, so they refuse what it refuses.
- Breaking: `IntegralAction::outputs` is a C array, last among its fields, whose length is deduced from its braces, so a list that does not match the integrators does not compile.
- Breaking: an LQ law reads its tracking time with `tracking_time()` and takes a new one through `set_gains(res)`; it was a public member that nothing checked.
- Breaking: `FixedGainObserver::set_gain(M)` returns whether it took M, and `model()`, `gain()`, and an LQ law's `getK()` return by value.
- Breaking: `KalmanFilter` counts its disturbance states, `KalmanFilter<NX, NU, NY, T, NW, NV, ND, Store>`, deduced from the design.
- Breaking: `KalmanFilter`'s model constructor takes the noise as the designs spell it, `KalmanFilter kf{sys, {.process = Q, .measurement = R}, x0, P0}`, and `KalmanFilterConfig` is gone.
- A Kalman design, and `matlab::lqg`, `lqgtrack`, and `kalmd`, read a plant that names no G or H as noise on every state and reading, so its `KalmanNoise` is NX × NX and NY × NY.
- Breaking: `PlantDisturbance` does not compile on a plant that does not name its G and H.
- Breaking: `DisturbanceModel{.Bd, .Cd, .outputs}` is `CustomDisturbance`, and the docs call its category a disturbance model, not a disturbance spec.
- The disturbance models take their sizes from their fields and their list: `InputDisturbance{{0, 2}}` is `InputDisturbance<2>`, and a `CustomDisturbance` without `.Cd` reads C_d as zero.
- Breaking: the template parameters that count the delay states are `NID` and `NOD`, in place of `NRU` and `NRY`, and `MHEResult::nru` and `nry` are `nid` and `nod`.
- An offset-free MPC with an `InputDelay` carries its delay states per input in its type, as `MPC` does, so its `x_ref` is on the plant's states.
- Breaking: an `OFMPC`'s filter is its public `estimator` member, as an OFLQG's is, and `FixedGainObserver::reset(x0, d0)` takes the absolute state and disturbance.
- Breaking: `ExtendedKalmanFilter` and `UnscentedKalmanFilter` are built from their model, `Ts`, and a `KalmanNoise` whose `.process` is a density, `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}, x0, P0}` (an old per-step Q is about Q/Ts), and their config structs are gone.
- Breaking: `UnscentedKalmanFilter` carries the triangular factor of its covariance, as the EKF and `KalmanFilter` do, so a float UKF at a small α no longer loses P, and its `predict` returns nothing.
- Breaking: the ESKF's process noise is a density integrated over each predict's dt (`ESKFResult::Qc`, `ErrorStateKalmanFilterConfig{.Qc, .P0}`), so `design::eskf_imu`, `eskf_marg`, and `ins_eskf` (was `ins_eskf_design`) take no `Ts`.
- Breaking: the ESKF designs take a named noise struct, `design::AttitudeNoise` or `design::InsNoise`, in place of positional scalars, the accelerometer's and magnetometer's noise the standard deviation of one reading; `InsNavigator`'s run-time constructor takes an `ErrorStateKalmanFilterConfig`.
- Breaking: `MadgwickFilter`, `MahonyFilter`, and both `ComplementaryFilter`s are built from their design's result, and a default-constructed one, an `ESKFOrientationFilter`, a `DOB`, or an `RLS` is not `valid()` until it is assigned one.
- Breaking: one complementary filter, `ComplementaryFilter<T, T>`, fuses a reading and its rate, replacing `Complementary` and `filters/complementary.hpp`; both complementary filters seed from their first usable reading.
- Breaking: `dob`, `classical_dob`, and `state_variable_filter` are designs in `design::`, their runtimes in `damp::`, so the `damp::estimation` namespace is gone, and `Filtered` is `FilteredSignal`.
- Breaking: `design::fir<MaxTaps>(n_taps, fc_hz, Ts, …)` is the FIR window design, replacing `design::fir1`, `fir1_hz`, and `fir_window`, and `matlab::fir1(n, Wn)` takes MATLAB®'s order and Wn.
- Breaking: an impulse's width is `ImpulseConfig::width_s`, in seconds, and `design::impulse(config, Ts)` takes the sample time.
- Breaking: `design::mhe` takes its state limits as a trailing `StateLimits` and its QP budget as a `QPIterations{n}`, as `design::mpc` does, in place of `MHEConstraints` (`QPIterations{0}` is refused); `MHE` counts the bounded states and takes a `HoldsInputDelay` flag before its solver, both deduced by `MHE est{res}`.
- Breaking: `design::mpc` with no terminal option uses the DARE terminal cost (`DareCost{}`), so a short horizon no longer designs a loop that diverges, and it refuses a loop that is not Schur stable with no limit active.
- Breaking: an MPC's output limits, state limits, terminal ingredient, and QP budget are trailing options, `OutputLimits`, `StateLimits`, `DareCost{}`, `InvariantSet<N>{…}`, `TerminalWeight{.Qy}`, and `QPIterations{n}`, in place of `MPCConstraints`' fields, `MPCWeights::Qy_terminal`, `terminal`, `MPCTerminal`, and `max_qp_iterations`, and the QP carries rows only for what they list.
- Breaking: `InputLimits{.lower, .upper}` and `InputRateLimits{.lower, .upper}` are the limits on u and on its move in both families, replacing `LQRLimits` and `MPCConstraints`' `u_lim` and `du_lim`, and an MPC's QP has Δu rows only with an `InputRateLimits`.
- Breaking: the limit options take flat `.lower` and `.upper` ends, each unbounded when left out, and their sizes from their braces; a `DemandLimit` lists its outer terms by index, `DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}`.
- Breaking: `design::mpc` loses its third template parameter, which the `InvariantSet<NT_max>` option now carries, and an `InvariantSet` it cannot use does not compile.
- Breaking: `MPCLimits` takes the bounded states before the bounded outputs, `MPCLimits<NU, NXC, NYC, T, ND, NDU>`, as `MPC` does.
- Breaking: an MPC's weights are on every output of the plant, `MPCWeights<NU, NY>` sized from its fields, and the outputs a disturbance model lists are the ones r holds, no longer the only ones the QP sees.
- Breaking: `design::mpc` with no `TrackedOutputs` and no disturbance model is a regulator, as `design::state_feedback` is, with no r; `TrackedOutputs{}` takes r on every output, as 0.3's MPC did by default, and `design::steady_state_target` with nothing to hold does not compile.
- Breaking: a steady-state target holds at most one output per input, so a list that holds more does not compile, where the target was a least-squares compromise that held none of them.
- An MPC without a disturbance model takes its target from `steady_state_target`, as the LQ laws do, and Ru weighs the input's deviation from the target's input, so an Ru weight no longer leaves an offset; `set_input_target` replaces that anchor, in place of `MPCWeights::u_target`, and `clear_input_target()` returns to it.
- An MPC takes its reference and its input target braced, one value per channel, or as the scalar of a single channel.
- `design::steady_state_target` takes every option of `state_feedback` and `mpc`, so a law's pack gives its target unchanged.
- Breaking: `design::linearize`, `matlab::linmod`, and the `sim::simulate*` functions read their sizes off what the model and the controller return, so `linearize<NX, NU, NY>(…)` and `simulate<NX, NU, NY>(…)` lose their template arguments.
- Breaking: a `Matrix`, `ColVec`, or `RowVec` literal gives every entry, its shape checked at compile time, so a short one no longer zero-fills; `Quaternion`, `DCM`, and `Transform4` take every entry the same way.
- `StateSpace::is_discrete()` and `is_continuous()` are both false for a `Ts` that is NaN, ±Inf, or negative, and every design and conversion refuses such a model.
- `design::adrc` and `design::smc` take a reverse-acting plant, b₀ < 0, as `design::eso` does.
- `design::eso` checks its sample time first, as every other design does.
- `design::pid`, `design::pr`, and the lead-lag designs refuse an `InputLimits` on more than one input with the message every other SISO law gives, and `design::smith_predictor` says what its primary's place takes.
- The header a design is in deploys its law (`state_feedback.hpp` brings every LQ runtime, and `ofmpc.hpp` folds into `mpc.hpp`), and `control.hpp` exports every public header, `backend.hpp`, and `math/math.hpp`. Every internal header marks itself private to the one that exports it, so clang-include-cleaner asks for the public one.
- `MeasuredDisturbance`, `StateLimits`, and `QPIterations` move from `mpc.hpp` to headers under `design/`, which `mpc.hpp` and `mhe.hpp` export.
- Every internal sits in the `detail` of the side that calls it, and `make detail-namespace-check` fails on a name spelled from the wrong side.
- Every example SIL checks what it prints and returns nonzero when a result leaves its band, so `make` fails on a change in behavior.

### Removed

- Breaking: `design::place_observer` and `PlaceObserverResult`: `design::observer(plant, [Ts,] {p, …}, opts…)` places the filter on the same model.
- Breaking: `design::reduced_order_observer` and `ReducedOrderObserver`: a full-order `design::observer` carries θ̂ between readings, where the reduced one held a stale θ.
- Breaking: `design::lqg_from_parts(kest, reg)`: an LQG is one `design::state_feedback` call with a `KalmanNoise` or `ObserverPoles`, and `matlab::lqgreg(kest, k)` still assembles one from its halves.
- Breaking: `LQR` no longer runs a bare gain, a `PlaceResult`, or an `LQRResult`: `LQR law{design::state_feedback(plant, Ts, design::Poles{…})}` gives the same gains, and `matlab::lqr`, `dlqr`, `place`, and `acker` stay the bare gains, as MATLAB®'s are.
- Breaking: the bare-gain helpers `design::discrete_lqr`, `continuous_lqr`, `place`, `place_jordan` (with `JordanBlock` and `JordanOptions`), and `lqr_gain` move into `design::detail`; `dare` and `care` stay public as Riccati solvers.
- Breaking: `design::OFLQGResult`: an OFLQG design returns a `StateFeedbackResult`, as every LQ design does.
- Breaking: `ziegler_nichols`, `ziegler_nichols_step`, `tyreus_luyben`, `cohen_coon`, and `lambda_tuning`: SIMC, AMIGO, and LoopShape cover their models with a stated robustness.
- Breaking: the `UKF` alias, which is no MATLAB® name.

### Fixed

- `ClassicalDOB` runs Q as first-order sections, so a slow Q of two or more sections keeps its accuracy in float.
- A filter, or a law through one, no longer runs open loop where g++ vectorizes its update under `-ffast-math`: every runtime that corrects an estimate with its innovation reads one stored estimate, at no cost in code or RAM for a float on a Cortex-M4F, M7, R5F, or C29.
- Every guard that refuses a NaN or ±Inf tests it by its bits, so it holds under `-ffast-math`, where g++ let a NaN through, and inputs that had no check get one.
- A PWM duty map parks mid-rail on a NaN bus voltage, and `analysis::arange` with a NaN step returns empty instead of looping forever.
- `mat::svd`, every QP solver, `maximal_invariant_set`, and `sim::CachedZoh` refuse a NaN or ±Inf in their data and report no solution, where a NaN could read as 0 or as an unbounded row under `-ffast-math`, and `plot::XyPlotOpts`' axis ends are `std::optional` in place of a NaN default ([#211](https://github.com/Wetmelon/damp/issues/211)).
- `Bounds::as`, `ActionGovernor::as<U>()`, and the MPC, MHE, and invariant-set results' `as<U>()` keep a NaN or ±Inf end for `valid()` to refuse, and convert a finite end past float's range to float's unbounded value, where they cast it ([#215](https://github.com/Wetmelon/damp/issues/215)).
- A `DemandLimit` whose box has an infinite or NaN end is refused, by the design and by `set_limits()`.
- A reading that is not finite is refused, the estimate and covariance left as they were, by `KalmanFilter`, the EKF, the UKF, and the ESKFs, where a MARG `ESKFOrientationFilter` turned its quaternion to NaN.
- An EKF or UKF whose model is not finite where a predict evaluates it holds its estimate and is not `valid()` until `reset(x0, P0)`, where the EKF wrote NaN.
- `ESKFOrientationFilter` and `InsNavigator` report `last_status()` refused for a reading handed to them while not `valid()`, as every other estimator does.
- An `MHE` survives a reading or an input that is not finite, its arrival step refusing the sample (`last_arrival_status()`), where one NaN reading made every later solve fail.
- An MPC built at run time from a design whose filter or target was refused is not `valid()` and holds its input, and an `MHE` or `MPC` ticked while not `valid()` reports `QPStatus::Refused`.
- `Law<kRes, T>` of a failed `constexpr` MPC design on the measured state no longer compiles, and the error names the status.
- A `constexpr` design refused for its sample time says why plain braces cause it and names both right spellings.
- `design::pid` with `Poles{…}` keeps a fast-sampled law's gains in float.
- `KalmanFilter kf{plant, noise}` on a plant that names no G or H reads it as noise on every state and reading, where it deduced a filter with no noise.
- A filter placed with an `OutputDelay` and a disturbance model, alone or in `state_feedback` and `mpc`, is designed on the delayed model, d reaching each late reading as it was when taken.
- `to_ss()` of an LQG, LQGI, or OFLQG with an `OutputDelay` compiles, its filter on the late readings' delay states ([#209](https://github.com/Wetmelon/damp/issues/209)).
- Breaking: an MPC's block is `res.to_ss()` on the design's result, the steady-state target folded into its gains, so its DC gain is the runtime's; `res.mpc.to_ss()`, which left the target out, is removed.
- `design::kalman`, `design::observer`, and `design::mhe` refuse a `CustomDisturbance` whose B_d or C_d is not finite with `bad_weights`, and `design::mpc` and `design::steady_state_target` refuse one off the plant's sizes with its message.
- `design::pr` refuses `Harmonics` orders listed twice or out of order, where two resonators at one frequency doubled its gain.
- `design::esc` refuses a dither faster than its Ts allows with an empty result, where it returned the gains filled in.
- `ExtremumSeekingController::back_calculate` compares the applied input with the command the law returned, which differs from `input()` after `track(u)`.
- A DPWM mode no longer reports `is_clipped` in its linear range where multiply-adds fuse.
- Inside a template, clang deduces nothing from a designated field set to a literal ([llvm/llvm-project#114870](https://github.com/llvm/llvm-project/issues/114870)): the design's message says to name the option's type, the [known limitations](docs/known_limitations.md) list the options it reaches, and `make clang-tests` builds the test runners with clang.
- The docs of `design::state_feedback`, `kalman`, `observer`, `mpc`, the repetitive law, the options, `Law`, and the `matlab::` aliases say what the code does ([#176](https://github.com/Wetmelon/damp/issues/176)).
- The docs listed `/` as `StateSpace` feedback, which no operator defines; `feedback()` is the one spelling.
- The FOC SIL reported its rise time one tick short, the LPF SIL called its first-order filter a Butterworth, and the workflow SIL ends at r after its PR mode settles.

## [0.3.1] — 2026-11-17

The LQ integrators hold against a clamp by default again, as a PID's integral does.

### Changed

- The LQI and LQGI integrators hold against a clamp (conditional integration) when `tracking_time` is 0, the default, as a PID's integral does with `Kbc = 0`. A `tracking_time` above 0 unwinds them by back-calculation, and one up to Ts takes the whole excess each tick, 0.3.0's default: set `tracking_time = Ts` to keep 0.3.0's behaviour. Near its limit with noise on the reading, that default took each excursion that reached the clamp back from the integrators, from one side only, and an LQI settled short of r by about ten times the offset of holding; a slow integrator gave back for seconds what a short clamp took from it. Back-calculation still recovers from a long clamp without holding's overshoot.
- An LQ design whose (∂u/∂ξ)⁺ cannot be formed is refused only when it asks for back-calculation.

## [0.3.0] — 2026-11-17

Designs for a plant whose input arrives late, one limits and anti-windup contract for every law (with state limits on MPC and a bound on the offset-free laws' disturbance estimate), a Kalman filter and an MPC that hold in float, no fault at run time, and Damp after `Arduino.h`. The API breaks: `LQRWeights` is now `LQRConfig`, or `LQIConfig` with integral action, and a `SisoController` needs `back_calculate`.

### Added

- `MPCConstraints` takes `x_states` and `x_lim`, with their softness: an MPC or OFMPC bounds states it does not track over the horizon, soft or hard, and `set_limits` moves them. The type names how many, `MPCConstraints<NU, NY, T, NXC>`.
- `last_status()` on `KalmanFilter` and `ExtendedKalmanFilter`: whether the last measurement update was taken or refused (`UpdateStatus`), so the refusal `step()` drops is still there to read. MPC's `last_status()` reports its QP the same way.
- `OFMPC::disturbance_lim` clamps the disturbance estimate d̂ at each update, as on `OFLQG`, and `estimator()` has a mutable overload to restart the filter or set its estimate.
- `to_ss()` on an OFLQG design: the law as a discrete block at r = 0, its filter on [x; d] and the target's d̂ terms folded into the gain, to close on a plant other than the design's (one with another delay, say) for its poles.
- `LQRConfig` and `LQIConfig` take `demand_lim`, a `DemandLimit`: the LQ laws bound what the gain's outer terms ask of one state, read as a cascade (a balancing robot's position and integral asking for a lean), and the integrators unwind against it. Off by default, and free in a `constexpr` design's `Law`.
- `OFLQG::disturbance_lim` clamps the disturbance estimate d̂ at each update, so a load past it (a wall the plant is held against) does not wind d̂ and the target up, the way `integral_lim` bounds an LQI's integrator. Unbounded by default.
- `design::lqr`, `lqi`, `lqg`, `lqgi`, `oflqg`, `kalman`, and `steady_state_target` take an `InputDelay` after Ts: the continuous plant, its weights, and its noise, the cost and the noise discretized exactly on the delayed model. A measured-state law holds the registers itself, so `update` takes the plant state; a filter carries them with no noise on them.
- `LQRConfig`, the weights of an LQ design, takes `u_lim`, and `LQIConfig` also `integral_lim`: the LQR, LQI, LQG, LQGI, and OFLQG runtimes clamp their command and their integral state to them, and unwind the integrators against that clamp with no `back_calculate`. Both are members of the runtime (`law.u_lim`, `law.integral.lim`), so a limit can move at run time.
- `Bounds::valid()`: no end NaN and no lower end above its upper one, the test `design::mpc` and `design::mhe` already applied.
- `u_lim` on `ADRCResult`, `STSMCResult`, and `LeadLagResult`, and as a member of their runtimes and of `ExtremumSeekingController`: the command is clamped into it and the law's memory holds against that clamp.
- `back_calculate(u_sat, u_ff)` on `STSMCController`, `LeadLagController`, `ExtremumSeekingController`, `SmithPredictor`, `RepetitiveController`, and `ClassicalDOB`: a clamp after the law is reported the same way to every law with memory.
- `back_calculate` on every SISO law and in the `SisoController` concept: P, PD, and SMC take it as a no-op, and `HarmonicSuppressor`, `Cascade`, and `SwitchedController` pass a clamp on to the laws they hold.
- `u_lim` on `PRResult`, `HarmonicSuppressorResult`, and `SMCResult` and as a member of their runtimes: the command is clamped into it, and the resonators of a PR law or a harmonic bank hold against the clamp.
- `valid()` on the PID runtimes, the LQ laws, `MPC`, and `OFMPC`, as on the other laws: false when built from a design they refuse, and the law sends 0 (an MPC holds its input).

### Changed

- `StateFeedbackResult` and the LQR, LQI, LQG, LQGI, and OFLQG runtimes take a last template argument, NRU, the input registers of the law's model (0: none); K, S, and e are on [x; v(k−1); …; v(k−NRU)] then the integrators.
- `damp::min`, `damp::max`, and `damp::clamp` return by value on both backends, so a result bound to a reference cannot dangle on a temporary argument. The backends now agree: a tie gives `min` and `max` their first argument (a NaN too, without `-ffast-math`), and `clamp` with lo > hi gives hi, where `std::clamp` is undefined.
- `LQRWeights<NX, NU, NI>` is `LQRConfig<NX, NU>` for `lqr`, `lqg`, and `oflqg`, and `LQIConfig<NX, NU, NI>` with `Q_integral` for `lqi` and `lqgi`: each has only its law's fields, the limits with the cost. A design called with braces, `{.Q = Q, .R = R}`, does not change.
- `mat::pseudo_inverse`, `mat::null_space`, and `mat::two_norm` return an optional, empty when the SVD fails, where they returned NaN; `matlab::pinv` and `matlab::null` follow. `design::steady_state_target` with more outputs than inputs refuses a failed factorization, where it could report NaN maps as a success.
- `+` and `−` on matrices and views need equal shapes: a dimension of size 1 is no longer stretched to fit (NumPy's broadcast), so a missing transpose does not compile. An offset on every entry is `A + scalar`.
- A PID with an output limit and `Kbc = 0` holds its integral against the clamp (conditional integration), where it wound up, and `back_calculate` does the same for a clamp downstream. A `Kbc` still unwinds it by back-calculation.
- `PIDGains::discretize`, the PID runtimes' constructors, and `design::esc` refuse a limit that is not a box, as the LQ and MPC designs do. In `ESCSpec`, `lower ≥ upper` no longer switches the clamp off.
- `ADRCController::last_command()` is the command the law returned, as on the other laws; the input its observer takes as applied is `applied()`.
- `Bounds::as` saturates a finite end past the narrower type's range.
- `state_feedback_core.hpp` holds only the runtime the LQ laws share. `LQRConfig`, `IntegralAction`, `NoEstimator`, and `StateFeedbackResult` are in `state_feedback_types.hpp`, and the design behind them in `controllers/detail/`; `lqr.hpp`, `lqi.hpp`, `lqg.hpp`, `lqgi.hpp`, and `oflqg.hpp` include all of it as before.
- `solve_qp` at its iteration budget: a solve that its last allowed iteration completes is `Success`, and a `MaxIterations` point is the minimizer on the constraints taken in so far.
- A float MPC riding a hard output limit at full input can read `Infeasible` on a tick whose rounded state is past the limit's reach, and hold its input. It returned `Success` there with the limit's row violated.
- `KalmanFilter` and `ExtendedKalmanFilter` carry the triangular factor S of their covariance, P = S Sᵀ: `covariance()` returns P by value, formed on each call, and `covariance_factor()` is S.
- A perfect measurement on `KalmanFilter` or `ExtendedKalmanFilter` (R = 0, or a zero-variance row of R) is taken at the rounding of its own prior variance: the estimate reads it to eps, and the covariance keeps eps times the prior there instead of zero.
- A P₀ or a Q of `KalmanFilter` or `ExtendedKalmanFilter` may be singular, and one that is not positive semidefinite or not finite does not compile where the filter is constant-evaluated; at run time P₀ becomes the identity and such a Q adds no process noise.
- The update of `KalmanFilter` and `ExtendedKalmanFilter` takes far less stack, about a ninth for a large filter; a `KalmanFilter` that holds its matrices is larger by the factors of its Q and R.
- Damp never faults at run time. A PID runtime built from gains it refuses is invalid where its constructor trapped, `DiscretizationResult::value()` of a refused result is the zero model, and a matrix initializer longer than the matrix drops the extra entries; each is still a compile error under constant evaluation.
- `Cascade` holds the outer law while the inner law's command is clamped, at its `u_lim` or by a clamp reported with `back_calculate`, so an outer integrator no longer winds up while the inner loop cannot follow.
- `SwitchedController` starts a law with a tracking mode, a PID, from the command the plant last received when it is switched in, where it started from its reset state.
- `PRController` with `Tt = 0` holds its resonant section against a clamp reported with `back_calculate`, where it ignored the report.
- The integrators' limits of the LQI and LQGI runtimes and their design results are `integral_lim`, the name `LQIConfig` gives them, where they were `integral.lim`.
- The LQI and LQGI integrators unwind against a clamp by back-calculation, where they held (conditional integration): a law recovers from a long clamp without the overshoot. `tracking_time` on `LQIConfig` and the runtimes slows it; the default takes the whole excess back each tick.

### Fixed

- Damp's headers compile after `Arduino.h`, the order an `.ino` sketch gets: Damp undefines Arduino's `abs` macro, as `<cstdlib>` does, and no longer names anything its `F`, `PI`, or binary-constant (`B1`) macros rewrite.
- A float MPC with soft output limits solves its QP on every tick. Once the moves sat on their limits the active-set solver ended `Degenerate`, or called a feasible problem `Infeasible`, on up to every tick of a recovery from outside the limits; it now keeps an orthogonal factorization of the active constraints.
- `solve_qp` in float no longer returns `Success` with a constraint violated past its tolerance: the point is recomputed on the active constraints after each step, and every solved point meets its rows.
- PID back-calculation with a `Kbc` under half of `Ki·Ts` diverged, and overshot under `Ki·Ts`; it takes at most the whole excess per tick.
- An LQ design refused for its limits no longer carries them into a runtime, and an `integral_lim` narrowed at run time pulls the integrator in on the next tick.
- `PRController<float>` and `HarmonicSuppressor<float>` hold a resonance far below the sample rate, where the output used to lose its gain at ω₀ or run to Inf (f₀/fs = 5e-5). The resonant section, `PRController::resonant`, is a `PRResonator` on the output and its increment instead of a `Biquad`.
- `KalmanFilter` and `ExtendedKalmanFilter` in float keep their covariance under a prior far wider than a reading's noise: stored as P it went indefinite within a few ticks once P₀/R passed about 10⁵, and nearly every later update was refused.
- `PRController` with a tracking time `Tt` under the sample period overshot the realizable command on each unwind, and diverged under half of it; it takes at most the whole excess per tick.

## [0.2.2] — 2026-11-10

A fix for graded matrices, which 0.2.1's balancing change broke.

### Fixed

- Balancing takes a matrix's grading out in full again, and keeps it only where it pays, so `logm` of a graded matrix in float has the accuracy of the ungraded one (0.2.1 lost up to 16×, and failed a test on some hosts). A matrix of one scale is still left unscaled.

## [0.2.1] — 2026-11-10

Numerical robustness fixes across the matrix core, tested in float first, and Damp on the PlatformIO registry.

### Added

- `library.json`: Damp on the PlatformIO registry, `lib_deps = wetmelon/damp@^0.2.1`.

### Changed

- `mat::ldlt` pivots, P·A·Pᵀ = L·D·Lᴴ with 1×1 and 2×2 blocks, so `LDLT` gains `perm` and `e`. `ldlt_solve(A, B)` is unchanged.
- `QRDecomposition::full_rank()` is removed: it was not a rank test. Decide rank with `mat::rank`.
- An eigenvalue, Schur entry, generalized eigenvalue, or singular value that overflows the type is a failure (`success = false`), not an Inf.
- For a matrix with isolated eigenvalues, `EigenResult::schur_vectors` includes the balancing permutation, and `values` can come in a different order.

### Fixed

- Balancing counts the diagonal in its row and column norms, so a matrix whose diagonal dominates is no longer over-scaled. This fixes `sqrtm_jordan_3`, which failed `make` on Intel and generic-tuned hosts. `balance_states` does the same.
- Eigenvalues and Schur forms balance with a permutation step: triangular, cascade, and integrator-augmented matrices get exact eigenvalues, where a 4×4 with all-negative eigenvalues could return a positive one.
- Real Schur forms, `lyap`, `sqrt`, and `log` hold from 1e-30 to 1e30 in float and from 1e-300 to 1e300 in double. A complex pair used to come back wrong past about 1e±19 in float and 1e±155 in double.
- A lower-triangular 2×2 Schur block is exchanged exactly instead of losing its small eigenvalue to cancellation.
- The QR sweep's reflector stays symmetric under `-ffast-math`, so the Schur form keeps the accuracy of a build without it.
- QZ (`generalized_eigenvalues`, `transmission_zeros`) solves its 2×2 blocks without cancellation: close eigenvalues keep their digits, and a real pair no longer comes out complex.
- QZ scales the pencil by powers of two, so ‖A‖/‖B‖ no longer has to stay within about 1e±18 in float.
- `svd` prescales by a power of two, so a matrix near the ends of the type's range no longer returns all-zero singular values as a success.
- `cholesky`, LU, and the triangular solves refuse a NaN or Inf pivot under `-ffast-math`. `KalmanFilter::update` with a NaN in R returns false and leaves the state untouched.
- `ldlt` stays accurate on indefinite matrices (a float case went from 3.6e-3 relative error to 4.7e-9) and refuses NaN under `-ffast-math`.
- `state_feedforward` and the decoupling in `output_inverse` decide rank by singular values, so a rank-deficient B is refused whatever its column order.
- Norms pass a NaN or Inf entry through, so a `residual.norm() <= tol` check no longer passes on a NaN residual.

## [0.2.0] — 2026-11-09

One runtime and one set of tick verbs for every LQ and MPC design, input and output delay in the plant model, and a core that builds with no C++ standard headers. The API breaks from 0.1.0 throughout: see Changed and Removed.

### Added

- `design::oflqg` / `OFLQG` and `design::ofmpc` / `OFMPC`, output-feedback LQG and MPC, over one shared state-feedback core.
- `TrackedOutputs`: LQR and LQG can `control(r)` / `step(r, m)` through the model's steady-state target.
- `design::output_inverse` / `OutputInverse` and `design::state_feedforward`.
- `InputDelay<N>{θ}` and `OutputDelay<N>{θ}` on `discretize`: input and measurement delay in N registers, exact under ZOH, one delay per channel if needed. Tustin pre-warp: `discretize(sys, Ts, Tustin, w0)`.
- `Law<kRes, T>`: a `constexpr` design runs on its constants, so its matrices take no RAM and its exact zeros cost no code. It covers the LQ family, the observers, ESO, ADRC, `StateFeedforward`, `OutputInverse`, OFMPC's filter, and `design::kalman` through `Law<kRes, T>::Recursive`.
- `SparsityPattern` and `PatternMatrix`: zeros and ones fixed at compile time, other entries at run time, used by the ESKF, the INS, and `KalmanFilter::update`. A 15-state `F P Fᵀ` on a Cortex-M4F drops from 37,618 to 3,906 estimated cycles.
- `DiscretizationResult`, `lft`, and canonical forms; transmission zeros (QZ), `norm_hinf`, and disk margins on the host.
- `diag` / `blkdiag` / `hcat` / `vcat`, `mat::ldlt`, `lyapunov_cholesky` / `dlyapchol`, an SOS IIR cascade, `sim::quantize`, and encoders under `damp/encoder/`.
- `design::eso` / `ESO`, the Han–Gao extended-state observer on its own, and `reset(z0)` on `ESO` and `ADRCController`.
- `FeedbackLaw`: `control(r)` and `step(r, m)` on top of the `FeedbackRuntime` lifecycle.
- Examples `heater_ofmpc` and `heater_lqg`; [docs/guide.md](docs/guide.md), from plant to law with MATLAB®, firmware, and python-control names; [docs/known_issues.md](docs/known_issues.md), compiler bugs that change results.
- `make workbench-check`, and the README and guide snippets compiled as checks. The ETL backend takes any copy of ETL on the include path. CMake alias `wetmelon::damp`.

### Changed

- One tick vocabulary: estimators `predict` / `update`, controllers `control`, `step` for a whole tick, and `back_calculate(u_sat, u_ff = {})` for the applied input. Ts lives on the design.
- Every design reports `success` / `DesignStatus` and `explicit operator bool()`, a refused `constinit` law names the cause, and every `*Result` struct is `[[nodiscard]]`.
- `Luenberger` → `FixedGainObserver`, `ReducedLuenberger` → `ReducedOrderObserver`, `design::luenberger` → `design::place_observer`, with their results and header renamed to match.
- `mat::EigenResult::values` is a `damp::array<damp::complex<T>, N>`, like the other eigenvalue lists.
- `LQRWeights` takes NX, NU, NI, T (`LQRWeights<2, 1, 1>` is LQI); `design::lqr` follows the plant's time domain; `PIDGains` is the PID result; `design::kalman` takes a disturbance spec.
- MPC and MHE are allocation-free in `control.hpp`. An infeasible MPC tick holds the last applied input, and a horizon too short for an input to reach any output is refused unless a terminal cost or an `Ru` weight covers it.
- The core builds on ETL with no C++ standard headers (`ETL_NO_STL`), checked by `make nostd-check`. With no profile and no backend macro it builds on the host defaults without a warning.
- The examples and the guide deploy as `Law<kRes, float>`, and the README and the guide show the three deploy forms side by side.
- Matrix operations skip the zero-fill of results they write in full, taking `memset` and `memcpy` off the run-time path: a dense 3-row ESKF update drops from 61,809 to 51,463 estimated cycles on a Cortex-M4F.
- Compilers: GCC 11.3+ and Clang 19+; Clang on Windows targets MinGW's libstdc++. MSVC is not supported.
- Build: examples and `make target-smoke` link statically, `make` no longer needs `arm-none-eabi-g++`, and `make embedded-check` checks only Damp's own headers.

### Removed

- `CONFIG_BACKEND` and `CONFIG_COMPILER_PREFIX` in `tup.config`.
- `ins_propagate_covariance` and `ins_F_mul`: `ErrorStateKalmanFilter::predict(F)` on the sparse transition replaces them.
- `design/synthesis.hpp` (the `*_bundle` wrappers), `StateFeedback` as a public runtime, and `offset_free_mpc.hpp`, which `OFMPC` replaces.
- `toolbox/encoder.hpp` (now `damp/encoder/`), `toolbox/thermal.hpp`, `estimation/commissioning_frontends.hpp`, `estimation/experiment_safety.hpp`, `estimation/successive_compensator.hpp`, and `filters/highpass.hpp`.

### Fixed

- GCC 11 and 14 no longer crash (internal compiler error) on a `constexpr` constructor that copies a `Matrix`.
- `UnscentedKalmanFilter::NSIG` is now `NSP`, since MinGW's `<signal.h>` defines `NSIG`.
- Results no longer depend on a cancellation rounding to exactly 0 under GCC 15 `-ffast-math` or fused multiply-adds: `design::eso`, the implicit integrators, the transfer-function stability checks, and `MHE`.
- `lyap` and `dlyap` return an exactly symmetric X for a symmetric Q.
- `design::place_jordan` no longer fails under GCC 15.2's vectorizer, and GCC 15's warnings are gone.
- The PLLs treat a subnormal amplitude as no signal, so `integrator_leak` bleeds the offset back.
- `assoc_barrier` and `discretize` with a NaN `Ts` work on GCC 11, `design::lowpass<3>` / `<4>` keep unit DC gain in float, `math_backend.hpp` honours the profile when included first, and `dpwm_zero_sequence` is constexpr on Clang 19.
- Build: `make embedded-check` reports compile errors, `make tidy` / `iwyu` / `fix_includes` work with clang tools, CMake's `docs` target exists only at the top level, and the README's FetchContent snippet skips the submodules.

## [0.1.0] — 2026-08-09

First public release of Damp: header-only C++20 control design that ships in the
same tree as firmware (design-is-deploy: same types in SIL and on the MCU).

License: Boost Software License 1.0. Third-party host-only components are listed
in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

### Entry points

| Include | Role |
| ------- | ---- |
| `damp/control.hpp` | Embeddable core: matrix, systems, `design::`, core design-is-deploy controllers/estimators (incl. ESKF), filters, fixed-step integrators, toolbox |
| `damp/workbench.hpp` | Host: control plus Bode/margins, ODE solvers, closed-loop `simulate`, `matlab::` short names |

Drop `inc/` into an existing firmware tree, or use CMake (`find_package` / FetchContent).

### Library

- Matrix / math: fixed-size stack `Matrix`, views, decompositions, solve; pluggable math backend; geometry (quaternion / DCM)
- LTI systems: `StateSpace`, transfer functions, ZPK, discretization (ZOH / Tustin / Euler), interconnections
- Design (not PWM-rate): place, Riccati / DARE, PID rules, minreal / model reduction, stability, synthesis bundles → Result + `.as<U>()`
- Core design-is-deploy controllers: PID, PR, LQR / LQI / LQG / LQGI, lead-lag, ADRC, SMC / STSMC, Smith predictor, action governor
- Core design-is-deploy estimators: Kalman, EKF, UKF, ESKF + attitude fusion, Luenberger, DOB, RLS
- Filters: biquad family and common signal blocks; robust exact differentiator
- Simulation: fixed-step integrators on-target; host ODE solvers and closed-loop simulate via workbench
- Host analysis: Bode, Nyquist, margins, step/impulse/lsim, poles; MATLAB®-style aliases

Runtime controllers and estimators default to `float`; design synthesis defaults to `double`.

### Examples and validation

- Design-is-deploy folder layout under `examples/control/` and `examples/estimation/`
- Unit tests and embedded/freestanding contracts for the core surface

### Documentation

- [README.md](README.md)
- [REFERENCE.md](REFERENCE.md)
- [docs/known_limitations.md](docs/known_limitations.md)
- [examples/](examples/)

### Known limitations

See [docs/known_limitations.md](docs/known_limitations.md).

[0.7.0]: https://github.com/Wetmelon/damp/releases/tag/v0.7.0
[0.6.1]: https://github.com/Wetmelon/damp/releases/tag/v0.6.1
[0.6.0]: https://github.com/Wetmelon/damp/releases/tag/v0.6.0
[0.5.2]: https://github.com/Wetmelon/damp/releases/tag/v0.5.2
[0.5.1]: https://github.com/Wetmelon/damp/releases/tag/v0.5.1
[0.5.0]: https://github.com/Wetmelon/damp/releases/tag/v0.5.0
[0.4.1]: https://github.com/Wetmelon/damp/releases/tag/v0.4.1
[0.4.0]: https://github.com/Wetmelon/damp/releases/tag/v0.4.0
[0.3.1]: https://github.com/Wetmelon/damp/releases/tag/v0.3.1
[0.3.0]: https://github.com/Wetmelon/damp/releases/tag/v0.3.0
[0.2.2]: https://github.com/Wetmelon/damp/releases/tag/v0.2.2
[0.2.1]: https://github.com/Wetmelon/damp/releases/tag/v0.2.1
[0.2.0]: https://github.com/Wetmelon/damp/releases/tag/v0.2.0
[0.1.0]: https://github.com/Wetmelon/damp/releases/tag/v0.1.0

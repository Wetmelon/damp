# API Reference — Alphabetical Index

Auto-generated from `@brief` doc comments in `inc/damp/`. Regenerate with `python tools/gen_reference.py`. Grouped-by-domain view: [REFERENCE.md](REFERENCE.md).

| Name | Kind | Domain | Description |
| ---- | ---- | ------ | ----------- |
| [`abs`](inc/damp/math/complex.hpp#L384) | function | Scalar math, complex & frames | Returns the magnitude \|z\| of a complex number, without overflow in the squares of the parts (+1 more overload) |
| [`AccelerationLimit`](inc/damp/trajectory/move_limits.hpp#L45) | block | Trajectories (motion pack, opt-in) | Limits the acceleration of a move, \|a\| ≤ max, where it speeds up, and where it slows down unless a DecelerationLimit is there |
| [`acker`](inc/damp/matlab.hpp#L1065) | function | MATLAB®-style aliases (host) | Single-input pole placement (MATLAB®'s acker) |
| [`acos`](inc/damp/math/math.hpp#L202) | function | Scalar math, complex & frames | Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1] |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L381) | block | Runtime controllers | Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails |
| [`ActiveSetResult`](inc/damp/design/qp_types.hpp#L137) | block | Design-time synthesis (not PWM-rate) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L56) | block | Runtime controllers | Solves an MPC's or an MHE's QP by the active-set method, from a cold start on every tick |
| [`actuator_map`](inc/damp/controllers/actuator_map.hpp#L450) | function | Design-time synthesis (not PWM-rate) | Designs a law that commands an actuator through the inverse of its dead zone and its gain curve, inside the actuator's own limits |
| [`ActuatorCurve`](inc/damp/controllers/actuator_map.hpp#L205) | block | Runtime controllers | Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L84) | block | Design-time synthesis (not PWM-rate) | Bounds the command u, per input |
| [`ActuatorMap`](inc/damp/controllers/actuator_map.hpp#L547) | block | Runtime controllers | Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them |
| [`ActuatorMapResult`](inc/damp/controllers/actuator_map.hpp#L252) | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the actuator's inverse after it, and the actuator's limits, checked together |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L160) | block | Design-time synthesis (not PWM-rate) | Bounds how fast the command moves, its slew rate, per input, in the input's units per second |
| [`AdaptationGate`](inc/damp/identification/parameter_estimation.hpp#L922) | block | Identification on target | Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled |
| [`AdaptationGateSpec`](inc/damp/identification/parameter_estimation.hpp#L828) | block | Identification on target | Sets what an AdaptationGate asks of a set of parameters before it allows it. A rule left out is off |
| [`adaptive`](inc/damp/controllers/adaptive.hpp#L121) | function | Design-time synthesis (not PWM-rate) | Designs a law that designs itself again when its plant changes, by a function from the plant to the design |
| [`Adaptive`](inc/damp/controllers/adaptive.hpp#L166) | block | Runtime controllers | Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant` |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L1009) | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an adaptive step, in one call |
| [`AdaptiveLUT1D`](inc/damp/toolbox/lookup.hpp#L437) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L517) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L462) | block | Simulation / SIL harness (host) | Sets an adaptive solve's tolerances and step limits |
| [`AdaptiveResult`](inc/damp/controllers/adaptive.hpp#L36) | block | Design-time synthesis (not PWM-rate) | Holds a law's design on its first plant, and the design function that `set_plant` calls again |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L154) | concept | Simulation / SIL harness (host) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L529) | block | Simulation / SIL harness (host) | Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L66) | enum | Embedded helpers (controls-adjacent utilities) | Selects what AdaptiveLUT1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| [`ADMMSolver`](inc/damp/controllers/qp_solvers.hpp#L394) | block | Runtime controllers | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution (+1 more overload) |
| [`ADMMSpec`](inc/damp/controllers/qp_solvers.hpp#L271) | block | Runtime controllers | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| [`adrc`](inc/damp/controllers/adrc.hpp#L346) | function | Design-time synthesis (not PWM-rate) | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts (+3 more overloads) |
| [`ADRC`](inc/damp/controllers/adrc.hpp#L506) | block | Runtime controllers | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a plant and cancels it: the `StateFeedback` of `design::adrc` |
| [`ADRCSpec`](inc/damp/controllers/adrc.hpp#L72) | block | Runtime controllers | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L96) | block | Embedded helpers (controls-adjacent utilities) | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| [`align_orientation`](inc/damp/estimation/navigation.hpp#L197) | function | Observers & estimators | Returns the orientation of one accelerometer and one magnetometer reading, to start an attitude filter from (TRIAD) |
| [`all_of`](inc/damp/matrix/core.hpp#L1847) | function | Linear algebra | Returns whether `p` holds for every entry of `A`, as `std::all_of` does on a range |
| [`allmargin`](inc/damp/matlab.hpp#L1710) | function | MATLAB®-style aliases (host) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1689) | block | MATLAB®-style aliases (host) | All classical margins including delay margin (superset of margin) |
| [`AllocationCost`](inc/damp/controllers/control_allocation.hpp#L53) | block | Runtime controllers | Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes |
| [`allpass`](inc/damp/filters/iir_design.hpp#L1079) | function | Filters & signal conditioning | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| [`AlphaBeta`](inc/damp/math/transforms.hpp#L192) | block | Scalar math, complex & frames | Holds a quantity's α and β components, on two stationary axes |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L188) | block | Design-time synthesis (not PWM-rate) | Tunes a robust PI (M_s ≈ 1.4) on an FOPDT model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L500) | enum | Embedded helpers (controls-adjacent utilities) | Names how two redundant analog channels relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L522) | block | Embedded helpers (controls-adjacent utilities) | Holds the value and the status that cross_check_analog returns |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L75) | block | Embedded helpers (controls-adjacent utilities) | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| [`AnalyticDynamics`](inc/damp/systems/model_concepts.hpp#L96) | concept | LTI systems (SS / TF / ZPK / discretize) | Provides a Dynamics' own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/systems/model_concepts.hpp#L138) | concept | LTI systems (SS / TF / ZPK / discretize) | Provides a Measurement's own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L72) | block | Design-time synthesis (not PWM-rate) | Sets how fast a law's integral term unwinds after a clamp |
| [`any_of`](inc/damp/matrix/core.hpp#L1871) | function | Linear algebra | Returns whether `p` holds for some entry of `A`, as `std::any_of` does on a range |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L73) | function | Simulation / SIL harness (host) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`arange`](inc/damp/analysis/linspace.hpp#L118) | function | Frequency-domain analysis (host) | Returns the values from start up to stop, stop left out, step apart (+2 more overloads) |
| [`arg`](inc/damp/math/complex.hpp#L395) | function | Scalar math, complex & frames | Returns the angle of a complex number from the positive real axis, in [−π, π] rad |
| [`arm_frames_world`](inc/damp/kinematics/serial_arm_pose.hpp#L517) | function | Robot kinematics (motion pack, opt-in) | Returns the world poses of an arm's DH frames {0,…,N}, the chain's origin at the world's and its base turned by R0 |
| [`arm_spherical_wrist`](inc/damp/kinematics/serial_arm.hpp#L1074) | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its four lengths |
| [`ArmFollower`](inc/damp/kinematics/serial_arm.hpp#L832) | block | Robot kinematics (motion pack, opt-in) | Solves an arm's inverse kinematics along a path, each point from the last answer, for design::cartesian_move and design::topp |
| [`ArmPoseNoise`](inc/damp/kinematics/serial_arm_pose.hpp#L88) | block | Robot kinematics (motion pack, opt-in) | Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings |
| [`ArmPoseParts`](inc/damp/kinematics/serial_arm_pose.hpp#L221) | enum | Robot kinematics (motion pack, opt-in) | Lists the options an arm-pose filter holds storage for, each switched on by its design; combine them with `\|` |
| [`ArmPoseSlot`](inc/damp/kinematics/serial_arm_pose.hpp#L238) | enum | Robot kinematics (motion pack, opt-in) | Which of an arm-pose filter's optional members an Off stands in for (Off, maybe) |
| [`array_as`](inc/damp/backend.hpp#L503) | function | Core, configuration & backend vocabulary | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`asin`](inc/damp/math/math.hpp#L179) | function | Scalar math, complex & frames | Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1] |
| [`Assembly`](inc/damp/kinematics/five_bar.hpp#L66) | enum | Robot kinematics (motion pack, opt-in) | Selects the branch of a five-bar's forward map: on which side of its elbows the end-effector is, seen with the left elbow on the left |
| [`at_most_one`](inc/damp/design/options.hpp#L384) | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, N options of the kind Kind when that is more than one, with the kind's message: the spelling of the one that holds them all |
| [`atan`](inc/damp/math/math.hpp#L163) | function | Scalar math, complex & frames | Returns the arctangent of x, in (−π/2, π/2) rad |
| [`atan2`](inc/damp/math/math.hpp#L151) | function | Scalar math, complex & frames | Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L167) | block | Observers & estimators | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| [`augment`](inc/damp/controllers/sum.hpp#L387) | function | Design-time synthesis (not PWM-rate) | Designs a law with terms added to its command, a disturbance observer or terms on the error, ahead of the actuator's limits |
| [`AxisAngle`](inc/damp/math/geometry.hpp#L113) | block | Scalar math, complex & frames | Holds a rotation as its unit axis and its angle, as `Quaternion::to_axis_angle` returns it |
| [`AxisGains`](inc/damp/trajectory/jerk_limited_axis.hpp#L51) | block | Trajectories (motion pack, opt-in) | Sets how a JerkLimitedAxis goes to its target |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L194) | block | Embedded helpers (controls-adjacent utilities) | Shapes a joystick or RC stick reading into a command |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L48) | block | Embedded helpers (controls-adjacent utilities) | Holds the position of a rotary or linear axis as an exact count together with its scale |
| [`AxisState`](inc/damp/trajectory/jerk_limited_axis.hpp#L39) | block | Trajectories (motion pack, opt-in) | Holds an online axis's velocity and acceleration |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L127) | function | Linear algebra | Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L386) | block | Simulation / SIL harness (host) | Backward Euler integrator |
| [`balance_states`](inc/damp/systems/realization.hpp#L89) | function | LTI systems (SS / TF / ZPK / discretize) | Balances a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| [`balanced_norm`](inc/damp/design/stability.hpp#L56) | function | Design-time synthesis (not PWM-rate) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L174) | function | Design-time synthesis (not PWM-rate) | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L288) | function | Design-time synthesis (not PWM-rate) | Reduces a stable model to `NR` balanced states |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L76) | block | Design-time synthesis (not PWM-rate) | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L109) | block | Design-time synthesis (not PWM-rate) | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| [`balreal`](inc/damp/matlab.hpp#L413) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L432) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L907) | function | Filters & signal conditioning | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| [`bandwidth`](inc/damp/matlab.hpp#L1799) | function | MATLAB®-style aliases (host) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L445) | block | Simulation / SIL harness (host) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`BinomialFilter`](inc/damp/controllers/repetitive.hpp#L112) | block | Runtime controllers | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics |
| [`Biquad`](inc/damp/filters/biquad.hpp#L367) | block | Filters & signal conditioning | Runs a second-order IIR section, such as a notch or a band-pass |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L650) | block | Filters & signal conditioning | Runs an IIR filter of any order as second-order sections in series |
| [`BiquadResult`](inc/damp/filters/biquad.hpp#L78) | block | Filters & signal conditioning | Holds the coefficients of a second-order section, which Biquad runs |
| [`bit_cast`](inc/damp/backend.hpp#L168) | function | Core, configuration & backend vocabulary | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L174) | function | Core, configuration & backend vocabulary | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L546) | block | Embedded helpers (controls-adjacent utilities) | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L191) | function | Linear algebra | Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R] |
| [`Block`](inc/damp/matrix/block.hpp#L74) | block | Linear algebra | Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)` |
| [`bode`](inc/damp/analysis/frequency.hpp#L345) | function | Frequency-domain analysis (host) | Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid (+2 more overloads) |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L1058) | function | Simulation / SIL harness (host) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L1044) | function | Simulation / SIL harness (host) | Plot magnitude and phase Bode subplots |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L100) | block | Frequency-domain analysis (host) | Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L101) | block | Embedded helpers (controls-adjacent utilities) | Limits each channel of a vector to a closed interval |
| [`BrysonWeights`](inc/damp/design/bryson_weights.hpp#L95) | block | Design-time synthesis (not PWM-rate) | Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule (+1 more overload) |
| [`Button`](inc/damp/toolbox/io.hpp#L260) | block | Embedded helpers (controls-adjacent utilities) | Debounces a momentary push-button and reports its press and release edges and a long press |
| [`c2d`](inc/damp/matlab.hpp#L495) | function | MATLAB®-style aliases (host) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`CachedZOH`](inc/damp/simulation/cached_zoh.hpp#L62) | block | Simulation / SIL harness (host) | Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them |
| [`call_without`](inc/damp/design/options.hpp#L357) | function | Design-time synthesis (not PWM-rate) | f called with no options left: the end of call_without's walk (+1 more overload) |
| [`cam_profile`](inc/damp/trajectory/cam.hpp#L107) | function | Trajectories (motion pack, opt-in) | Designs the cam table from a spline over the leader's position |
| [`CamFollower`](inc/damp/trajectory/cam.hpp#L510) | block | Trajectories (motion pack, opt-in) | Follows a leader through a cam table |
| [`CamProfileResult`](inc/damp/trajectory/cam.hpp#L59) | block | Trajectories (motion pack, opt-in) | Holds a cam table, the follower's position as a function of the leader's over one cycle |
| [`canon`](inc/damp/matlab.hpp#L585) | function | MATLAB®-style aliases (host) | Returns a model's real modal canonical form and its transform (MATLAB®'s canon(sys) and canon(sys, 'modal')) (+1 more overload) |
| [`care`](inc/damp/design/riccati.hpp#L178) | function | Design-time synthesis (not PWM-rate) | Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain |
| [`cartesian_move`](inc/damp/trajectory/cartesian_move.hpp#L227) | function | Trajectories (motion pack, opt-in) | Designs the move, with an S-curve along the path that is slowed as a whole |
| [`CartesianMap`](inc/damp/kinematics/machine_maps.hpp#L38) | block | Robot kinematics (motion pack, opt-in) | Maps a gantry's actuators to its axes, each by a gain and an offset of its own |
| [`CartesianMoveResult`](inc/damp/trajectory/cartesian_move.hpp#L41) | block | Trajectories (motion pack, opt-in) | Holds a task-space move slowed as a whole, for Trajectory to play |
| [`cascade`](inc/damp/controllers/cascade.hpp#L355) | function | Design-time synthesis (not PWM-rate) | Designs a cascade: an outer law whose commands are the references of an inner law, deployed as one law |
| [`Cascade`](inc/damp/controllers/cascade.hpp#L535) | block | Runtime controllers | Runs an outer law and the inner law it commands, as `design::cascade` designs them |
| [`CascadeResult`](inc/damp/controllers/cascade.hpp#L51) | block | Design-time synthesis (not PWM-rate) | Holds the designs of an outer law and of the inner one it commands, checked together |
| [`Case`](inc/damp/simulation/sweep.hpp#L52) | block | Simulation / SIL harness (host) | Holds a value with a name: a plant of a sweep, its measures, or a run on a figure |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L343) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L242) | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set |
| [`cbf_relative_degree_2`](inc/damp/controllers/action_governor.hpp#L317) | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set, from a barrier the command moves through its second derivative |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L192) | block | Runtime controllers | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| [`cbrt`](inc/damp/math/math.hpp#L138) | function | Scalar math, complex & frames | Returns the cube root ∛x, negative for a negative x |
| [`ceil`](inc/damp/math/math.hpp#L498) | function | Scalar math, complex & frames | Returns the smallest integer ≥ x |
| [`chain_point`](inc/damp/controllers/state_feedback_runtime.hpp#L38) | function | Design-time synthesis (not PWM-rate) | The loop's point op on an ADRC's chain of N integrators, y⁽ⁿ⁾ = f + b₀u: its states are the output and its derivatives, [y_op, 0, …, 0], at rest there; `.u` left out is 0 |
| [`checked_status`](inc/damp/design/status.hpp#L163) | function | Design-time synthesis (not PWM-rate) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`chirp`](inc/damp/identification/excitation/chirp.hpp#L143) | function | Identification on target | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| [`Chirp`](inc/damp/identification/excitation/chirp.hpp#L169) | block | Identification on target | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| [`ChirpMode`](inc/damp/identification/excitation/chirp.hpp#L24) | enum | Identification on target | Selects how a chirp's frequency moves from its start to its end |
| [`ChirpResult`](inc/damp/identification/excitation/chirp.hpp#L83) | block | Identification on target | Holds the design of a chirp: its spec, its period, and whether and why it failed |
| [`ChirpSpec`](inc/damp/identification/excitation/chirp.hpp#L40) | block | Identification on target | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L226) | function | Linear algebra | Factors a symmetric (Hermitian) positive definite A as L Lᴴ, with L lower triangular |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L365) | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ |
| [`clamp`](inc/damp/backend.hpp#L387) | function | Core, configuration & backend vocabulary | Clamps x to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L412) | function | Core, configuration & backend vocabulary | Returns the side that clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound) |
| [`clamp_with_side`](inc/damp/backend.hpp#L445) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`Clamped`](inc/damp/backend.hpp#L418) | block | Core, configuration & backend vocabulary | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L396) | enum | Core, configuration & backend vocabulary | Names the end of an interval that a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L508) | function | Scalar math, complex & frames | Transforms three phase quantities abc into the dq frame, Clarke then Park (+2 more overloads) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L306) | function | Scalar math, complex & frames | Transforms three phase quantities abc into the stationary αβ frame (Clarke) |
| [`class`](inc/damp/design/qp_types.hpp#L59) | enum | Design-time synthesis (not PWM-rate) | Says how a QP solve ended, or that there was no solve (Refused) (+1 more overload) |
| [`class`](inc/damp/encoder/gate.hpp#L29) | enum | Embedded helpers (controls-adjacent utilities) | Says what an EncoderGate did with a reading (+2 more overloads) |
| [`class`](inc/damp/identification/relay_autotune.hpp#L400) | enum | Identification on target | Names the state of a relay test |
| [`class`](inc/damp/estimation/update_status.hpp#L24) | enum | Observers & estimators | Says what an estimator's last update did: took the reading, refused it, or rejected it by a gate |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L398) | function | Embedded helpers (controls-adjacent utilities) | Classifies x against the valid span and the wire-fault limits of range |
| [`close_loop`](inc/damp/design/close_loop.hpp#L286) | function | Design-time synthesis (not PWM-rate) | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L808) | function | Design-time synthesis (not PWM-rate) | Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K |
| [`ClosedLoopModel`](inc/damp/design/close_loop.hpp#L157) | block | Design-time synthesis (not PWM-rate) | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| [`ColVec`](inc/damp/matrix/colvec.hpp#L54) | block | Linear algebra | Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript |
| [`ColView`](inc/damp/matrix/views.hpp#L367) | block | Linear algebra | Reads and writes one column of a matrix in place, made by `A.col(j)` |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L37) | function | Filters & signal conditioning | Returns the MovingAverage window that removes a ripple and all its harmonics |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L143) | function | Embedded helpers (controls-adjacent utilities) | Combines a quadrature counter with the phase inside the period into an absolute position |
| [`command_info`](inc/damp/analysis/run_metrics.hpp#L261) | function | Frequency-domain analysis (host) | Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| [`CommandInfo`](inc/damp/analysis/run_metrics.hpp#L53) | block | Frequency-domain analysis (host) | Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L84) | block | Design-time synthesis (not PWM-rate) | Holds a projected command, whether it was changed, and how the projection ended |
| [`companion_form`](inc/damp/systems/realization.hpp#L714) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to companion form, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L340) | function | Observers & estimators | Designs a complementary filter from its crossover time constant τ |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L692) | block | Observers & estimators | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L287) | block | Observers & estimators | Holds a complementary filter design: its crossover time constant τ, and whether and why it failed |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L197) | block | Observers & estimators | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| [`complex`](inc/damp/math/complex.hpp#L54) | block | Scalar math, complex & frames | Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic |
| [`conj`](inc/damp/math/complex.hpp#L401) | function | Scalar math, complex & frames | Returns a real number as its own conjugate (+1 more overload) |
| [`constant_power_torque_limit`](inc/damp/motor/foc.hpp#L89) | function | Motor control pack (if present) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L195) | block | Embedded helpers (controls-adjacent utilities) | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| [`ConstMatrix`](inc/damp/matrix/const_matrix.hpp#L54) | block | Linear algebra | Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1 |
| [`control_allocation`](inc/damp/controllers/control_allocation.hpp#L265) | function | Design-time synthesis (not PWM-rate) | Designs a control allocation, which shares the force a law asks for among more actuators than axes, inside each one's limits |
| [`ControlAllocation`](inc/damp/controllers/control_allocation.hpp#L404) | block | Runtime controllers | Runs a control allocation: the command for each actuator that gives the force a law asks for |
| [`ControlAllocationResult`](inc/damp/controllers/control_allocation.hpp#L75) | block | Design-time synthesis (not PWM-rate) | Holds the design of a control allocation: the share each actuator takes, and the small QP for when one is at its limit |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L606) | function | Design-time synthesis (not PWM-rate) | Computes the controllability Gramian W_c of a model, in its time domain |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L105) | function | Design-time synthesis (not PWM-rate) | Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B] |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L933) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to controllability staircase form, its controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L612) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to controllable canonical form: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`Convention`](inc/damp/math/transforms.hpp#L80) | enum | Scalar math, complex & frames | Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant |
| [`ConvertsExactly`](inc/damp/matrix/matrix_traits.hpp#L77) | concept | Linear algebra | Converts matrix elements of type From to To without rounding: the same type, or a real into the complex of its own precision |
| [`copy_listed`](inc/damp/design/options.hpp#L310) | function | Design-time synthesis (not PWM-rate) | Copy a limits option's index list (OutputLimits::outputs, StateLimits::states) into a design's array |
| [`copysign`](inc/damp/math/math.hpp#L622) | function | Scalar math, complex & frames | Returns the magnitude of mag with the sign of sgn_src |
| [`CoreXY`](inc/damp/kinematics/machine_maps.hpp#L100) | block | Robot kinematics (motion pack, opt-in) | Maps the two motors of a CoreXY belt machine to its head's x and y |
| [`CornerRadius`](inc/damp/trajectory/waypoint_move.hpp#L44) | block | Trajectories (motion pack, opt-in) | Rounds the corners of a move through Waypoints, so that it passes them without a stop |
| [`corners`](inc/damp/simulation/sweep.hpp#L103) | function | Simulation / SIL harness (host) | Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other |
| [`cos`](inc/damp/matrix/functions.hpp#L1404) | function | Linear algebra | Computes the matrix cosine cos(A) by scaling and the double-angle formula |
| [`cos`](inc/damp/math/math.hpp#L221) | function | Scalar math, complex & frames | Returns the cosine of an angle x in radians |
| [`cosh`](inc/damp/matrix/functions.hpp#L1442) | function | Linear algebra | Computes the matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`Counter`](inc/damp/toolbox/logic.hpp#L360) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up on one input and down on another |
| [`CoupledLimits`](inc/damp/controllers/mpc_types.hpp#L350) | block | Runtime controllers | Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L578) | function | Embedded helpers (controls-adjacent utilities) | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L367) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| [`ctrb`](inc/damp/matlab.hpp#L456) | function | MATLAB®-style aliases (host) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L630) | function | MATLAB®-style aliases (host) | Returns a model's controllability staircase form, its orthogonal transform, and its rank (MATLAB®'s ctrbf(A, B, C)) |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L329) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L406) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| [`cubic_rise`](inc/damp/trajectory/cam.hpp#L281) | function | Trajectories (motion pack, opt-in) | Returns a cubic rise, whose acceleration steps where it meets a dwell |
| [`current_loop_pi`](inc/damp/motor/foc.hpp#L68) | function | Motor control pack (if present) | Designs the PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, on the plant sampled at `Ts`: its zero cancels the plant's pole, and the closed loop's pole is at −ω_c |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L393) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| [`CutoffSpec`](inc/damp/filters/iir_design.hpp#L53) | block | Filters & signal conditioning | Sets the cutoff of a first-order filter or a Butterworth filter |
| [`cycloidal_rise`](inc/damp/trajectory/cam.hpp#L253) | function | Trajectories (motion pack, opt-in) | Returns a cycloidal rise, whose acceleration is one period of a sine |
| [`d2c`](inc/damp/matlab.hpp#L541) | function | MATLAB®-style aliases (host) | Returns the continuous model a discrete one samples (MATLAB®'s d2c) |
| [`d2d`](inc/damp/matlab.hpp#L528) | function | MATLAB®-style aliases (host) | Resamples a ZOH-discrete model to a new sample time (MATLAB®'s d2d) |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | function | Frequency-domain analysis (host) | Computes the natural frequency, damping ratio, and time constant of each pole of A |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L827) | function | Design-time synthesis (not PWM-rate) | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| [`dare`](inc/damp/design/riccati.hpp#L118) | function | Design-time synthesis (not PWM-rate) | Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain |
| [`DARECost`](inc/damp/controllers/mpc_types.hpp#L618) | block | Runtime controllers | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`DAREMethod`](inc/damp/design/riccati_types.hpp#L19) | enum | Design-time synthesis (not PWM-rate) | Selects the solver `dare()` uses |
| [`db2mag`](inc/damp/math/math.hpp#L704) | function | Scalar math, complex & frames | Converts decibels to a magnitude, 10^(db/20) |
| [`dcgain`](inc/damp/analysis/norms.hpp#L43) | function | Frequency-domain analysis (host) | Computes the steady-state gain of a model, its response to a constant input |
| [`DCM`](inc/damp/math/geometry.hpp#L141) | block | Scalar math, complex & frames | Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L64) | function | Embedded helpers (controls-adjacent utilities) | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| [`DeadZone`](inc/damp/controllers/actuator_map.hpp#L234) | block | Runtime controllers | Gives the edges of an actuator's dead zone, the commands around 0 that do not move it |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L292) | block | Embedded helpers (controls-adjacent utilities) | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| [`DecelerationLimit`](inc/damp/trajectory/move_limits.hpp#L59) | block | Trajectories (motion pack, opt-in) | Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up |
| [`decltype`](inc/damp/backend.hpp#L519) | function | Core, configuration & backend vocabulary | Returns `x` in the scalar U, as `x.as<U>()` does on a matrix, a design's result, or a model, for a template |
| [`decltype`](inc/damp/matrix/core.hpp#L1893) | function | Linear algebra | Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template` (+5 more overloads) |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L116) | function | Embedded helpers (controls-adjacent utilities) | Decodes a sine and cosine pair into its phase and its amplitude |
| [`decoupling_feedforward`](inc/damp/motor/foc.hpp#L117) | function | Motor control pack (if present) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | function | Linear algebra | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`deg2rad`](inc/damp/math/math.hpp#L726) | function | Scalar math, complex & frames | Converts degrees to radians, deg·π/180 |
| [`Delay`](inc/damp/filters/delay.hpp#L58) | block | Filters & signal conditioning | Delays a signal by a whole number of samples |
| [`DelayedINSNavigator`](inc/damp/estimation/delayed_ins.hpp#L238) | block | Observers & estimators | Runs an INSNavigator whose aiding readings may arrive late, such as a GNSS fix, each applied at the time it was taken |
| [`DelaySpec`](inc/damp/filters/pade.hpp#L33) | block | Filters & signal conditioning | Sets the time delay that a Padé approximation models |
| [`delta_inset`](inc/damp/kinematics/delta.hpp#L29) | function | Robot kinematics (motion pack, opt-in) | How much farther out a rotary delta's base joints are than its platform's: the difference of two triangles' inradii, from their sides |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L273) | block | Design-time synthesis (not PWM-rate) | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| [`design_option`](inc/damp/design/options.hpp#L755) | concept | Design-time synthesis (not PWM-rate) | A type that names a kind of design option (`using option_kind = …;`): what a call's trailing pack holds |
| [`design_type_of`](inc/damp/design/margins.hpp#L271) | block | Design-time synthesis (not PWM-rate) | A design with its margins deploys as its result: the type its runtime is looked up by (+1 more overload) |
| [`det`](inc/damp/matrix/functions.hpp#L205) | function | Linear algebra | Computes the determinant det(A) of a square matrix |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L458) | block | Embedded helpers (controls-adjacent utilities) | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| [`DHChain`](inc/damp/kinematics/serial_arm.hpp#L107) | block | Robot kinematics (motion pack, opt-in) | Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters |
| [`DHJoint`](inc/damp/kinematics/serial_arm.hpp#L62) | block | Robot kinematics (motion pack, opt-in) | Describes one joint by its standard (distal) DH parameters and limits |
| [`diag`](inc/damp/matrix/concat.hpp#L96) | function | Linear algebra | Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)` (+4 more overloads) |
| [`Diagonal`](inc/damp/matrix/views.hpp#L43) | block | Linear algebra | Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()` |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L333) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| [`DirectQuadrature`](inc/damp/math/transforms.hpp#L111) | block | Scalar math, complex & frames | Holds a quantity's d and q components, on axes that turn with the rotor or the grid |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L189) | block | Simulation / SIL harness (host) | Discrete-time integrator (no integration, just one step) |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L155) | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR |
| [`DiscreteDynamics`](inc/damp/systems/model_concepts.hpp#L120) | concept | LTI systems (SS / TF / ZPK / discretize) | Models discrete-time nonlinear dynamics, xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member sample_time() gives the period of one step |
| [`DiscreteModel`](inc/damp/systems/dynamics.hpp#L255) | block | LTI systems (SS / TF / ZPK / discretize) | Marks a model as discrete, xₖ₊₁ = f(xₖ, uₖ), with the period of one step |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L71) | enum | LTI systems (SS / TF / ZPK / discretize) | Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L96) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional |
| [`discretize`](inc/damp/systems/discretization.hpp#L429) | function | LTI systems (SS / TF / ZPK / discretize) | Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler (+3 more overloads) |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L162) | function | Frequency-domain analysis (host) | Computes the disk margin of a SISO loop L under negative feedback: the gain and phase it tolerates varying together |
| [`diskmargin`](inc/damp/matlab.hpp#L1728) | function | MATLAB®-style aliases (host) | Disk margin of a SISO loop (+1 more overload) |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L34) | block | Frequency-domain analysis (host) | Holds the disk margin of a SISO loop: the disk size α, and the gain and phase margins it guarantees together |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L272) | block | Design-time synthesis (not PWM-rate) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L544) | concept | Design-time synthesis (not PWM-rate) | Models a disturbance with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L563) | concept | Design-time synthesis (not PWM-rate) | Models a disturbance on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`DisturbancePreview`](inc/damp/controllers/mpc_types.hpp#L591) | block | Runtime controllers | Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L489) | block | Embedded helpers (controls-adjacent utilities) | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| [`dlqr`](inc/damp/matlab.hpp#L1140) | function | MATLAB®-style aliases (host) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L112) | function | Design-time synthesis (not PWM-rate) | Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`dlyap`](inc/damp/matlab.hpp#L1819) | function | MATLAB®-style aliases (host) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1839) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`dob`](inc/damp/estimation/dob.hpp#L440) | function | Observers & estimators | Designs the disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`DOB`](inc/damp/estimation/dob.hpp#L884) | block | Observers & estimators | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L291) | block | Observers & estimators | Design result for the disturbance observer, Ohnishi's Pₙ⁻¹·Q |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L259) | block | Observers & estimators | Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}` |
| [`Dominant`](inc/damp/toolbox/logic.hpp#L62) | enum | Embedded helpers (controls-adjacent utilities) | Names the input of a Latch that wins when both are true |
| [`DP45`](inc/damp/simulation/integrator.hpp#L821) | block | Simulation / SIL harness (host) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`dpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L267) | function | Motor control pack (if present) | DPWM zero-sequence for a chosen discontinuous scheme |
| [`DqCommand`](inc/damp/motor/foc.hpp#L131) | block | Motor control pack (if present) | Clamped dq voltage command from FOController::step |
| [`DrivenReferences`](inc/damp/design/driven_references.hpp#L38) | block | Design-time synthesis (not PWM-rate) | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L306) | block | Embedded helpers (controls-adjacent utilities) | Holds the left and right commands of a two-track drive |
| [`DSOGIPLL`](inc/damp/filters/pll.hpp#L1045) | block | Filters & signal conditioning | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| [`duties_from_phase_voltages`](inc/damp/motor/modulation.hpp#L362) | function | Motor control pack (if present) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| [`Dynamics`](inc/damp/systems/model_concepts.hpp#L58) | concept | LTI systems (SS / TF / ZPK / discretize) | Models continuous-time nonlinear dynamics, ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/systems/model_concepts.hpp#L77) | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`ecef_from_geodetic`](inc/damp/estimation/navigation.hpp#L255) | function | Observers & estimators | Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84 |
| [`EI`](inc/damp/trajectory/input_shaper.hpp#L80) | block | Trajectories (motion pack, opt-in) | Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it |
| [`eig`](inc/damp/matlab.hpp#L773) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L87) | block | Linear algebra | Holds the eigenvalues of a real square matrix and its Schur vectors |
| [`eigenvalues`](inc/damp/matrix/eigen.hpp#L1531) | function | Linear algebra | Computes the eigenvalues of a real square matrix, and its Schur vectors |
| [`Elbow`](inc/damp/kinematics/five_bar.hpp#L54) | enum | Robot kinematics (motion pack, opt-in) | Selects which way an arm's elbow bends, seen with the end-effector above the motors (y > 0) |
| [`ElectronicGear`](inc/damp/trajectory/cam.hpp#L208) | block | Trajectories (motion pack, opt-in) | Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L374) | function | Design-time synthesis (not PWM-rate) | Eliminates the listed states of a model and keeps the others as they are |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L212) | function | Embedded helpers (controls-adjacent utilities) | Designs an encoder PLL's gains from its bandwidth, with a reading every Ts (+1 more overload) |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L113) | block | Embedded helpers (controls-adjacent utilities) | Checks encoder readings before they reach the tracker, and drops the bad ones |
| [`EncoderGateSpec`](inc/damp/encoder/gate.hpp#L44) | block | Embedded helpers (controls-adjacent utilities) | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L288) | block | Embedded helpers (controls-adjacent utilities) | Tracks an encoder's position and smoothed velocity from absolute counts |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L83) | block | Embedded helpers (controls-adjacent utilities) | Holds the design of an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L52) | block | Embedded helpers (controls-adjacent utilities) | Sets an encoder tracking loop by its bandwidth, critically damped |
| [`EndBoundary`](inc/damp/trajectory/trajectory_design.hpp#L68) | block | Trajectories (motion pack, opt-in) | Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order |
| [`enu_from_geodetic`](inc/damp/estimation/navigation.hpp#L317) | function | Observers & estimators | Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding |
| [`enu_from_ned`](inc/damp/estimation/navigation.hpp#L99) | function | Observers & estimators | Converts a NED vector to ENU |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | function | Linear algebra | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`EqualizerSpec`](inc/damp/filters/iir_design.hpp#L138) | block | Filters & signal conditioning | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| [`error_info`](inc/damp/analysis/run_metrics.hpp#L204) | function | Frequency-domain analysis (host) | Measures how far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| [`ErrorInfo`](inc/damp/analysis/run_metrics.hpp#L41) | block | Frequency-domain analysis (host) | Holds a response's error against a constant reference over a window, e = y − r |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L388) | block | Observers & estimators | Holds the transition F and the noise input G of one step of an error state |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L494) | block | Observers & estimators | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L398) | block | Simulation / SIL harness (host) | Holds an adaptive solve's local-error tolerance, one number for every state or one per state |
| [`esc`](inc/damp/controllers/esc.hpp#L349) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts (+1 more overload) |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L425) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller that maximizes a measured power by perturbing the optimum (a converter's duty cycle or reference voltage), deployed at Ts (+1 more overload) |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L174) | block | Runtime controllers | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L198) | block | Design-time synthesis (not PWM-rate) | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial estimate, the limits, and the Ts the runtime starts from |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L114) | block | Runtime controllers | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L329) | function | Observers & estimators | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L371) | function | Observers & estimators | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L1788) | block | Observers & estimators | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L401) | concept | Observers & estimators | Callable that returns one predict step's transition F, or F and G in an |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L203) | block | Observers & estimators | Holds an error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| [`eso`](inc/damp/estimation/eso.hpp#L212) | function | Observers & estimators | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts (+3 more overloads) |
| [`ESO`](inc/damp/estimation/eso.hpp#L414) | block | Observers & estimators | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L88) | block | Observers & estimators | Holds an extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| [`ESOSpec`](inc/damp/estimation/eso.hpp#L64) | block | Observers & estimators | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| [`estim`](inc/damp/matlab.hpp#L836) | function | MATLAB®-style aliases (host) | Form the state estimator from a plant and an estimator gain |
| [`Euler`](inc/damp/math/geometry.hpp#L284) | block | Scalar math, complex & frames | Holds the three angles of an intrinsic Euler sequence Order, by default `ZYX`: yaw, pitch, and roll |
| [`EulerOrder`](inc/damp/math/geometry.hpp#L96) | enum | Scalar math, complex & frames | Names the axes of an intrinsic Euler sequence, in the order of its three rotations |
| [`EulerXYZ`](inc/damp/math/geometry.hpp#L405) | block | Scalar math, complex & frames | Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX` |
| [`EulerZYX`](inc/damp/math/geometry.hpp#L401) | block | Scalar math, complex & frames | Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r} |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L374) | function | LTI systems (SS / TF / ZPK / discretize) | Evaluates a model's frequency response, G(s) or G(z), at one complex point |
| [`eval_jet`](inc/damp/trajectory/trajectory_types.hpp#L143) | function | Trajectories (motion pack, opt-in) | Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template |
| [`EventLine`](inc/damp/simulation/plot_plotly.hpp#L361) | block | Simulation / SIL harness (host) | Marks a time on a simulation's figure, a load step or a new setpoint: a dotted line across every row, its label above them |
| [`Exact`](inc/damp/simulation/integrator.hpp#L223) | block | Simulation / SIL harness (host) | Exact integrator for LTI systems |
| [`exact_differentiator`](inc/damp/filters/differentiator.hpp#L187) | function | Filters & signal conditioning | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise (+1 more overload) |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L356) | function | Simulation / SIL harness (host) | Exact open-loop step of a single continuous LTI system |
| [`ExactDifferentiator`](inc/damp/filters/differentiator.hpp#L244) | block | Filters & signal conditioning | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`ExactDifferentiatorResult`](inc/damp/filters/differentiator.hpp#L85) | block | Filters & signal conditioning | Holds the design of an exact differentiator: its spec, its period, and whether and why it failed. ExactDifferentiator runs it |
| [`ExactDifferentiatorSpec`](inc/damp/filters/differentiator.hpp#L71) | block | Filters & signal conditioning | Sets an exact differentiator from a bound L on its signal's second derivative |
| [`exp`](inc/damp/math/math.hpp#L352) | function | Scalar math, complex & frames | Returns eˣ, saturated at the largest finite value where it would overflow |
| [`explicit_mpc`](inc/damp/controllers/explicit_mpc.hpp#L347) | function | Design-time synthesis (not PWM-rate) | Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP |
| [`ExplicitMPCResult`](inc/damp/controllers/explicit_mpc.hpp#L253) | block | Design-time synthesis (not PWM-rate) | Holds an explicit MPC: the online design it solves and the piecewise-affine law that replaces its QP, with the status |
| [`ExplicitRange`](inc/damp/controllers/explicit_mpc.hpp#L231) | block | Runtime controllers | Bounds the parameter an explicit MPC is solved over: the state, the held input, the disturbance, and the reference |
| [`expm`](inc/damp/matrix/functions.hpp#L709) | function | Linear algebra | Computes the matrix exponential exp(A) by scaling and squaring |
| [`expm`](inc/damp/matlab.hpp#L785) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L220) | function | Embedded helpers (controls-adjacent utilities) | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L196) | block | Observers & estimators | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L251) | function | Simulation / SIL harness (host) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`extract_frf_features`](inc/damp/identification/frequency_response.hpp#L608) | function | Identification on target | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| [`extract_modes`](inc/damp/identification/frequency_response.hpp#L540) | function | Identification on target | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| [`extract_valleys`](inc/damp/identification/frequency_response.hpp#L579) | function | Identification on target | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L54) | enum | Embedded helpers (controls-adjacent utilities) | Selects what a LUT1D, LUT2D, or LUT3D query beyond its breakpoints returns |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L506) | block | Runtime controllers | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L59) | enum | Runtime controllers | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| [`eye`](inc/damp/matlab.hpp#L711) | function | MATLAB®-style aliases (host) | Create an identity matrix of size n x n |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L212) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge on its input (the F_TRIG block) |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L156) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge: returns true on the tick x goes from true to false |
| [`feedback`](inc/damp/systems/state_space.hpp#L517) | function | LTI systems (SS / TF / ZPK / discretize) | Closes a negative feedback loop around two models, y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L982) | function | LTI systems (SS / TF / ZPK / discretize) | Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L233) | concept | Core, configuration & backend vocabulary | Holds outputs at y_ref, as an LQ or MPC law does: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L216) | concept | Core, configuration & backend vocabulary | Runs the lifecycle that LQ and MPC runtimes share: the measurement, the time update, and the applied input |
| [`feedforward`](inc/damp/controllers/sum.hpp#L451) | function | Design-time synthesis (not PWM-rate) | Designs a law with a feedforward of its reference added to its command, ahead of the actuator's limits |
| [`Feedforward`](inc/damp/controllers/feedforward.hpp#L183) | block | Runtime controllers | Runs a controller and a feedforward from its references to its commands, inside the limits of the actuators |
| [`FeedforwardResult`](inc/damp/controllers/feedforward.hpp#L45) | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the gain from its references to its commands, and the limits on the sum, checked together |
| [`FilteredSignal`](inc/damp/identification/state_variable_filter.hpp#L253) | block | Identification on target | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L438) | concept | Runtime controllers | Gives a law's filter its gain: a KalmanNoise the Kalman gain, ObserverPoles a placed one, and an ObserverGain one you have |
| [`finite_non_negative`](inc/damp/math/math.hpp#L663) | function | Scalar math, complex & frames | Tests whether x is finite and at least 0 |
| [`finite_positive`](inc/damp/math/math.hpp#L653) | function | Scalar math, complex & frames | Tests whether x is finite and greater than 0 |
| [`fir`](inc/damp/filters/fir.hpp#L75) | function | Filters & signal conditioning | Designs a low-pass or a high-pass FIR from its cutoff (+3 more overloads) |
| [`fir1`](inc/damp/matlab.hpp#L239) | function | MATLAB®-style aliases (host) | Designs a window-method FIR of order n, n + 1 taps (MATLAB®'s fir1(n, Wn)): its cutoff (+1 more overload) |
| [`FIRBandSpec`](inc/damp/filters/fir_types.hpp#L93) | block | Filters & signal conditioning | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L87) | function | Simulation / SIL harness (host) | Returns whether a law that fires every divisor base ticks fires on base tick tick |
| [`FIRFilter`](inc/damp/filters/fir.hpp#L225) | block | Filters & signal conditioning | Runs a FIR filter, such as a low-pass with linear phase |
| [`FIRResult`](inc/damp/filters/fir_types.hpp#L111) | block | Filters & signal conditioning | Holds the taps of a FIR filter, which FIRFilter runs |
| [`FIRSpec`](inc/damp/filters/fir_types.hpp#L72) | block | Filters & signal conditioning | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| [`first_order_plant_estimator`](inc/damp/identification/parameter_estimation.hpp#L178) | function | Identification on target | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts (+1 more overload) |
| [`FirstOrderPlantEstimator`](inc/damp/identification/parameter_estimation.hpp#L263) | block | Identification on target | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| [`FirstOrderPlantEstimatorResult`](inc/damp/identification/parameter_estimation.hpp#L83) | block | Identification on target | Holds a first-order plant estimator's design: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| [`FirstOrderPlantEstimatorSpec`](inc/damp/identification/parameter_estimation.hpp#L72) | block | Identification on target | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L363) | block | Filters & signal conditioning | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| [`FirstOrderSectionResult`](inc/damp/filters/first_order_section.hpp#L168) | block | Filters & signal conditioning | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| [`FIRType`](inc/damp/filters/fir_types.hpp#L24) | enum | Filters & signal conditioning | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| [`FIRWindow`](inc/damp/filters/fir_types.hpp#L38) | enum | Filters & signal conditioning | Names the window that shapes the truncated impulse response of a FIR design |
| [`fit_fopdt`](inc/damp/identification/fopdt_fit.hpp#L173) | function | Identification on target | Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample |
| [`fit_friction`](inc/damp/identification/friction.hpp#L307) | function | Identification on target | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| [`fit_ring_down`](inc/damp/identification/ring_down_fit.hpp#L269) | function | Identification on target | Fits a mode's natural frequency and damping ratio to a recorded free vibration |
| [`five_bar`](inc/damp/kinematics/five_bar.hpp#L316) | function | Robot kinematics (motion pack, opt-in) | Designs a five-bar linkage from its geometry, checked for FiveBar to run |
| [`FiveBar`](inc/damp/kinematics/five_bar.hpp#L117) | block | Robot kinematics (motion pack, opt-in) | Maps a five-bar linkage's two motor angles to its end-effector, and back |
| [`FiveBarElbows`](inc/damp/kinematics/five_bar.hpp#L60) | block | Robot kinematics (motion pack, opt-in) | Selects the branch of a five-bar's inverse, each arm's elbow, both outwards by default |
| [`FiveBarGeometry`](inc/damp/kinematics/five_bar.hpp#L35) | block | Robot kinematics (motion pack, opt-in) | Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits |
| [`FiveBarResult`](inc/damp/kinematics/five_bar.hpp#L80) | block | Robot kinematics (motion pack, opt-in) | Holds a checked five-bar linkage, for FiveBar |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L383) | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L312) | block | Observers & estimators | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| [`FixedInputs`](inc/damp/design/trim.hpp#L79) | block | Design-time synthesis (not PWM-rate) | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| [`FixedStates`](inc/damp/design/trim.hpp#L46) | block | Design-time synthesis (not PWM-rate) | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L211) | block | Simulation / SIL harness (host) | Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events |
| [`FlexibleMode`](inc/damp/design/flexible_mode.hpp#L28) | block | Design-time synthesis (not PWM-rate) | Describes a second-order mode that vibrates, by its natural frequency and its damping ratio |
| [`floor`](inc/damp/math/math.hpp#L486) | function | Scalar math, complex & frames | Returns the largest integer ≤ x |
| [`flux_from_Kv`](inc/damp/motor/spm.hpp#L55) | function | Motor control pack (if present) | λ from Kᵥ via torque_constant_from_Kv |
| [`flux_from_torque_constant`](inc/damp/motor/spm.hpp#L37) | function | Motor control pack (if present) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| [`fmod`](inc/damp/math/math.hpp#L529) | function | Scalar math, complex & frames | Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does |
| [`FOController`](inc/damp/motor/foc.hpp#L158) | block | Motor control pack (if present) | Regulates a machine's dq current: a PI per axis and a decoupling feedforward, to a clamped Vdq |
| [`FOPDT`](inc/damp/design/fopdt.hpp#L32) | block | Design-time synthesis (not PWM-rate) | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| [`FOPDTFitResult`](inc/damp/identification/fopdt_fit.hpp#L33) | block | Identification on target | Holds an FOPDT fit: the model, the point the step started from, the residual, and whether and why the fit failed |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L90) | function | Linear algebra | Solves Lx = b by forward substitution, without checking L's diagonal |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L266) | block | Simulation / SIL harness (host) | Forward Euler integrator |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L800) | function | LTI systems (SS / TF / ZPK / discretize) | Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts |
| [`frame_orientations`](inc/damp/kinematics/serial_arm.hpp#L993) | function | Robot kinematics (motion pack, opt-in) | Returns the orientations of the DH frames {0,…,N} at the given joint values |
| [`frequency_response_estimator`](inc/damp/identification/frequency_response.hpp#L92) | function | Identification on target | Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts (+3 more overloads) |
| [`FrequencyLimits`](inc/damp/filters/sogi.hpp#L528) | block | Filters & signal conditioning | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L79) | block | Frequency-domain analysis (host) | Holds a model's response at one frequency, its magnitude and phase |
| [`FrequencyResponseEstimator`](inc/damp/identification/frequency_response.hpp#L359) | block | Identification on target | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| [`FrequencyResponseEstimatorResult`](inc/damp/identification/frequency_response_types.hpp#L53) | block | Identification on target | Holds a frequency-response estimator's design: its frequencies, the samples of each point, its period, and whether and why it failed |
| [`FRFFeatureKind`](inc/damp/identification/frequency_response_types.hpp#L76) | enum | Identification on target | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| [`FRFFeatureResult`](inc/damp/identification/frequency_response_types.hpp#L151) | block | Identification on target | Holds the peaks and the valleys of a measured frequency response |
| [`FRFMargins`](inc/damp/identification/frequency_response_types.hpp#L176) | block | Identification on target | Holds the stability margins of a measured open loop |
| [`FRFPoint`](inc/damp/identification/frequency_response_types.hpp#L29) | block | Identification on target | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| [`FrictionFitResult`](inc/damp/identification/friction.hpp#L33) | block | Identification on target | Holds a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| [`FrictionSpec`](inc/damp/systems/friction.hpp#L51) | block | LTI systems (SS / TF / ZPK / discretize) | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| [`FsalStep`](inc/damp/simulation/integrator.hpp#L78) | block | Simulation / SIL harness (host) | Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L1123) | function | Linear algebra | Factors A = QR with a square unitary Q, by Householder reflections |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L1086) | block | Linear algebra | Holds a full QR factorization A = QR: Q square and unitary, R upper triangular |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L412) | block | Runtime controllers | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| [`gain_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L290) | function | Frequency-domain analysis (host) | Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L434) | concept | Runtime controllers | Gives a law its gain: LQRCost or BrysonWeights the LQ gain, Poles a placed one, and a Gain one you have. The spec is an argument, never an option |
| [`gang_of_four`](inc/damp/analysis/sensitivity.hpp#L212) | function | Frequency-domain analysis (host) | Forms the gang of four of a plant P and a controller C on the error, u = C(r − y): the sensitivity, its complement, and the load and noise responses |
| [`gang_of_seven`](inc/damp/analysis/sensitivity.hpp#L155) | function | Frequency-domain analysis (host) | Forms the gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y]: the gang of four and the responses to the reference |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L28) | block | Frequency-domain analysis (host) | Holds the gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L44) | block | Frequency-domain analysis (host) | Holds the gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path and the reference responses |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L955) | function | Linear algebra | Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0 |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L74) | block | Linear algebra | Holds the finite generalized eigenvalues of A − λB, and how many there are |
| [`Geodetic`](inc/damp/estimation/navigation.hpp#L230) | block | Observers & estimators | Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height |
| [`geomspace`](inc/damp/analysis/linspace.hpp#L71) | function | Frequency-domain analysis (host) | Returns num values spaced evenly on a log scale from start to end, both included: a frequency grid (+1 more overload) |
| [`GivenOptions`](inc/damp/design/options.hpp#L610) | block | Design-time synthesis (not PWM-rate) | A call's options Opts, for a walk over a group's kinds: which are given, and the first two given together refused |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L54) | block | Filters & signal conditioning | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| [`gram`](inc/damp/matlab.hpp#L1895) | function | MATLAB®-style aliases (host) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`gravity_nav`](inc/damp/estimation/navigation.hpp#L76) | function | Observers & estimators | Returns the gravity vector in the navigation frame [m/s²] |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L354) | function | Embedded helpers (controls-adjacent utilities) | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| [`hadamard`](inc/damp/matrix/core.hpp#L1550) | function | Linear algebra | Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product |
| [`Handover`](inc/damp/design/handover.hpp#L73) | block | Design-time synthesis (not PWM-rate) | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L222) | function | Design-time synthesis (not PWM-rate) | Computes the Hankel singular values of a stable model |
| [`hankelsv`](inc/damp/matlab.hpp#L422) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::hankel_singular_values |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L217) | block | Filters & signal conditioning | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L251) | block | Runtime controllers | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| [`hcat`](inc/damp/matrix/concat.hpp#L218) | function | Linear algebra | Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B] |
| [`heading`](inc/damp/estimation/navigation.hpp#L156) | function | Observers & estimators | Returns the heading of a body axis [rad], from north toward east, in an orientation |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L533) | function | Observers & estimators | Computes the heading of a baseline between two antennas, from north toward east, for `update_heading` |
| [`HeldReadings`](inc/damp/estimation/delayed_ins.hpp#L43) | block | Observers & estimators | Sets how many aiding readings a DelayedINSNavigator holds at once until its navigator reaches them |
| [`Heun`](inc/damp/simulation/integrator.hpp#L957) | block | Simulation / SIL harness (host) | Heun's method (Improved Euler, RK2) integrator |
| [`highpass`](inc/damp/filters/iir_design.hpp#L1239) | function | Filters & signal conditioning | Designs a Butterworth high-pass of order N in sections, which BiquadCascade runs (+1 more overload) |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L632) | function | Filters & signal conditioning | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L821) | function | Filters & signal conditioning | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L1503) | function | Filters & signal conditioning | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| [`hinfnorm`](inc/damp/matlab.hpp#L1918) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L130) | block | Frequency-domain analysis (host) | Holds the H∞ norm of a stable model, its peak gain over frequency, and the frequency of the peak |
| [`Holds`](inc/damp/holds.hpp#L35) | enum | Core, configuration & backend vocabulary | Lists the optional features that a controller's or an estimator's type can name, each with the design option that gives it |
| [`HoldsLimits`](inc/damp/concepts.hpp#L117) | concept | Core, configuration & backend vocabulary | Changes a law's limits at run time with set_limits(opts...), which takes the design's options, and reads them with a getter per kind, `actuator_limits()` and the others it has |
| [`HoldSteps`](inc/damp/controllers/mpc_types.hpp#L526) | block | Runtime controllers | Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L455) | function | Embedded helpers (controls-adjacent utilities) | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L424) | block | Embedded helpers (controls-adjacent utilities) | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L117) | block | Simulation / SIL harness (host) | Gives the mode, the input, and the state a piecewise-LTI run takes from an event on |
| [`HybridSimulationOptions`](inc/damp/simulation/hybrid.hpp#L75) | block | Simulation / SIL harness (host) | Sets what a piecewise-LTI run records and how many events it takes at most |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L85) | block | Simulation / SIL harness (host) | Holds a piecewise-LTI run: a SimulationResult's times, states, outputs, and inputs, and the mode at each sample |
| [`hypot`](inc/damp/math/math.hpp#L120) | function | Scalar math, complex & frames | Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L305) | block | Embedded helpers (controls-adjacent utilities) | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| [`IKSpec`](inc/damp/kinematics/serial_arm.hpp#L224) | block | Robot kinematics (motion pack, opt-in) | Sets how SerialArm::inverse iterates |
| [`imag`](inc/damp/math/complex.hpp#L419) | function | Scalar math, complex & frames | Returns 0, the imaginary part of a real number (+1 more overload) |
| [`impedance`](inc/damp/analysis/frequency.hpp#L1092) | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO impedance model |
| [`impedance_from_admittance`](inc/damp/analysis/frequency.hpp#L1052) | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO admittance model, Z = 1/G |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L945) | block | Frequency-domain analysis (host) | Holds an impedance over a grid, complex and as magnitude and phase |
| [`impulse`](inc/damp/analysis/time_response.hpp#L236) | function | Frequency-domain analysis (host) | Computes the impulse response of a state-space model, an impulse on each input in turn (+1 more overload) |
| [`impulse`](inc/damp/identification/excitation/impulse.hpp#L102) | function | Identification on target | Designs an impulse from its height and its width, at the sample period Ts (+1 more overload) |
| [`Impulse`](inc/damp/identification/excitation/impulse.hpp#L143) | block | Identification on target | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L995) | function | Simulation / SIL harness (host) | Plot an impulse response, one trace per input/output pair |
| [`ImpulseResult`](inc/damp/identification/excitation/impulse.hpp#L54) | block | Identification on target | Holds the design of an impulse: its spec, the samples the pulse lasts at Ts, and whether and why it failed |
| [`ImpulseSpec`](inc/damp/identification/excitation/impulse.hpp#L34) | block | Identification on target | Sets an impulse's height and its width |
| [`IMUMounts`](inc/damp/kinematics/serial_arm_pose.hpp#L202) | block | Robot kinematics (motion pack, opt-in) | Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it |
| [`IMUSample`](inc/damp/estimation/ins_mechanization.hpp#L60) | block | Observers & estimators | Holds one IMU sample in the body frame |
| [`indices_valid`](inc/damp/design/options.hpp#L318) | function | Design-time synthesis (not PWM-rate) | Each index of list is below N and listed once |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L65) | function | Linear algebra | Computes the infinity norm ‖A‖∞ of a square matrix, its largest absolute row sum |
| [`initial`](inc/damp/analysis/time_response.hpp#L289) | function | Frequency-domain analysis (host) | Computes the free response of a state-space model from a starting state, its input at zero |
| [`InitialCovariance`](inc/damp/estimation/kalman_filter.hpp#L395) | block | Observers & estimators | Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given |
| [`InitialEstimate`](inc/damp/design/options.hpp#L188) | block | Design-time synthesis (not PWM-rate) | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| [`InnerOutputs`](inc/damp/design/close_loop.hpp#L71) | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}` |
| [`InnerTicks`](inc/damp/design/inner_ticks.hpp#L51) | block | Design-time synthesis (not PWM-rate) | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| [`innovation_dob`](inc/damp/estimation/dob.hpp#L217) | function | Observers & estimators | Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time (+1 more overload) |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L116) | block | Observers & estimators | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InnovationDOB`](inc/damp/estimation/dob.hpp#L624) | block | Observers & estimators | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| [`InnovationDOBResult`](inc/damp/estimation/dob.hpp#L126) | block | Observers & estimators | Holds an innovation DOB design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| [`InnovationDOBSpec`](inc/damp/estimation/dob.hpp#L95) | block | Observers & estimators | Tunes an innovation DOB in physical units, by its bandwidth and its leak time |
| [`InnovationGate`](inc/damp/estimation/innovation_gate.hpp#L48) | block | Observers & estimators | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold |
| [`input_shaper`](inc/damp/trajectory/input_shaper.hpp#L378) | function | Trajectories (motion pack, opt-in) | Designs the shaper for one mode, sampled at Ts (+1 more overload) |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L892) | block | LTI systems (SS / TF / ZPK / discretize) | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input |
| [`InputDelayStates`](inc/damp/estimation/mhe_shape.hpp#L38) | enum | Observers & estimators | Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L144) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking (+1 more overload) |
| [`InputShaper`](inc/damp/trajectory/input_shaper.hpp#L495) | block | Trajectories (motion pack, opt-in) | Shapes a command stream so that a flexible mode is left at rest |
| [`InputShaperResult`](inc/damp/trajectory/input_shaper.hpp#L306) | block | Trajectories (motion pack, opt-in) | Holds an input shaper's impulses, their amplitudes and delays |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L419) | function | Observers & estimators | Predicts the position of an antenna or a marker at a lever arm from the IMU |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L253) | function | Observers & estimators | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L390) | function | Observers & estimators | Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L681) | function | Observers & estimators | Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself (+1 more overload) |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L731) | function | Observers & estimators | Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself (+1 more overload) |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L777) | function | Observers & estimators | Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself (+1 more overload) |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L841) | function | Observers & estimators | Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself (+1 more overload) |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L550) | function | Observers & estimators | Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself (+1 more overload) |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L597) | function | Observers & estimators | Corrects a state with a velocity reading at the IMU, for a filter you hold yourself (+1 more overload) |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L638) | function | Observers & estimators | Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself (+1 more overload) |
| [`INSNavigator`](inc/damp/estimation/ins_eskf.hpp#L983) | block | Observers & estimators | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| [`INSNoise`](inc/damp/estimation/ins_eskf.hpp#L179) | block | Observers & estimators | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| [`INSState`](inc/damp/estimation/ins_mechanization.hpp#L74) | block | Observers & estimators | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L646) | function | Scalar math, complex & frames | Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory) (+1 more overload) |
| [`InstantaneousPower`](inc/damp/math/transforms.hpp#L599) | block | Scalar math, complex & frames | Holds the instantaneous active power p and reactive power q of a three-phase set |
| [`IntegerInputs`](inc/damp/controllers/mpc_types.hpp#L457) | block | Runtime controllers | Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L627) | block | Runtime controllers | Adds an integrator on each tracked output's error, with its own cost (+3 more overloads) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L694) | block | Runtime controllers | Holds the integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`IntegralLimits`](inc/damp/design/actuator_limits.hpp#L225) | block | Design-time synthesis (not PWM-rate) | Bounds the integral's own share of the command, per input, in the command's units |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L61) | block | Simulation / SIL harness (host) | Result of an integration step |
| [`InteriorPointSolver`](inc/damp/controllers/qp_solvers.hpp#L897) | block | Runtime controllers | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L73) | block | Embedded helpers (controls-adjacent utilities) | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L60) | enum | Embedded helpers (controls-adjacent utilities) | Selects how LUT1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L698) | block | Runtime controllers | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L41) | block | Design-time synthesis (not PWM-rate) | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| [`inverse`](inc/damp/matrix/solve.hpp#L669) | function | Linear algebra | Inverts a square matrix by solving AX = I |
| [`inverse_clarke_transform`](inc/damp/math/transforms.hpp#L337) | function | Scalar math, complex & frames | Transforms αβ quantities back into three phases abc (inverse Clarke) |
| [`inverse_deadband`](inc/damp/toolbox/conditioning.hpp#L95) | function | Embedded helpers (controls-adjacent utilities) | Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands (+1 more overload) |
| [`inverse_deadband_sine`](inc/damp/toolbox/conditioning.hpp#L179) | function | Embedded helpers (controls-adjacent utilities) | Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width |
| [`inverse_deadband_soft`](inc/damp/toolbox/conditioning.hpp#L155) | function | Embedded helpers (controls-adjacent utilities) | Adds a smooth boost to a command to overcome a dead zone, shaped by soft_sign (a tanh-like Coulomb boost) |
| [`inverse_lerp`](inc/damp/toolbox/scaling.hpp#L63) | function | Embedded helpers (controls-adjacent utilities) | Returns the fraction t such that `lerp(a, b, t) == x` |
| [`inverse_park_clarke_transform`](inc/damp/math/transforms.hpp#L555) | function | Scalar math, complex & frames | Transforms dq quantities back into three phases abc, inverse Park then inverse Clarke (+2 more overloads) |
| [`inverse_park_transform`](inc/damp/math/transforms.hpp#L455) | function | Scalar math, complex & frames | Rotates dq quantities back into the stationary αβ frame (inverse Park) (+2 more overloads) |
| [`inverse_symmetrical_components`](inc/damp/math/transforms.hpp#L739) | function | Scalar math, complex & frames | Recombines zero-, positive-, and negative-sequence components into three phase phasors |
| [`iq_from_torque`](inc/damp/motor/spm.hpp#L71) | function | Motor control pack (if present) | i_q = T_e / Kₜ for id = 0 |
| [`is_constant_evaluated`](inc/damp/backend.hpp#L157) | function | Core, configuration & backend vocabulary | True during constant evaluation; the builtin needs no header |
| [`is_controllable`](inc/damp/design/stability.hpp#L671) | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, B) is controllable (+1 more overload) |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L361) | function | Embedded helpers (controls-adjacent utilities) | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | block | Linear algebra | True if T may be a Matrix element type |
| [`is_observable`](inc/damp/design/stability.hpp#L685) | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, C) is observable (+1 more overload) |
| [`is_spherical_wrist`](inc/damp/kinematics/serial_arm.hpp#L1012) | function | Robot kinematics (motion pack, opt-in) | Returns true when a 6R chain has a spherical wrist, the last three joints revolute with axes that meet in a point (Pieper) |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L734) | function | Design-time synthesis (not PWM-rate) | Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable |
| [`is_stable`](inc/damp/design/stability.hpp#L756) | function | Design-time synthesis (not PWM-rate) | Returns whether a model is stable, in the time domain its Ts gives |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L189) | function | Linear algebra | Tests whether A equals its transpose (real) or its conjugate transpose (complex), to roundoff |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L543) | function | Embedded helpers (controls-adjacent utilities) | Returns true if a channel reading may still be used, in span or saturated |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L356) | function | Embedded helpers (controls-adjacent utilities) | Returns true only for the in-span status |
| [`isfinite`](inc/damp/math/math.hpp#L640) | function | Scalar math, complex & frames | Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L373) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| [`isstable`](inc/damp/matlab.hpp#L1752) | function | MATLAB®-style aliases (host) | Stability predicate for a state-space model (+1 more overload) |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L72) | block | Design-time synthesis (not PWM-rate) | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian |
| [`JerkLimit`](inc/damp/trajectory/move_limits.hpp#L73) | block | Trajectories (motion pack, opt-in) | Limits the jerk of a move, \|j\| ≤ max, which makes it an S-curve |
| [`JerkLimitedAxis`](inc/damp/trajectory/jerk_limited_axis.hpp#L101) | block | Trajectories (motion pack, opt-in) | Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits |
| [`Jet`](inc/damp/trajectory/trajectory_types.hpp#L71) | block | Trajectories (motion pack, opt-in) | Holds a position and its first N − 1 time derivatives: d[k] is the k-th |
| [`joint_angles_from_frame_orientations`](inc/damp/kinematics/serial_arm.hpp#L968) | function | Robot kinematics (motion pack, opt-in) | Returns the revolute joint angles from the orientations of the DH frames {0,…,N} |
| [`JointLimits`](inc/damp/trajectory/move_limits.hpp#L121) | block | Trajectories (motion pack, opt-in) | Limits the velocity and the acceleration of each joint that moves a tool along a path |
| [`JointPath`](inc/damp/trajectory/joint_path.hpp#L228) | block | Trajectories (motion pack, opt-in) | Holds each joint's position along a path, a cubic spline in the path coordinate |
| [`JointSolution`](inc/damp/kinematics/solution.hpp#L57) | block | Robot kinematics (motion pack, opt-in) | Holds the answer of an inverse, one value per joint or actuator: an angle [rad] or a length |
| [`JointType`](inc/damp/kinematics/serial_arm.hpp#L46) | enum | Robot kinematics (motion pack, opt-in) | Selects whether a joint turns or slides |
| [`JordanBlock`](inc/damp/design/poles.hpp#L102) | block | Design-time synthesis (not PWM-rate) | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| [`JordanObjective`](inc/damp/design/poles.hpp#L123) | enum | Design-time synthesis (not PWM-rate) | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| [`JordanPoles`](inc/damp/design/poles.hpp#L172) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| [`kalman`](inc/damp/estimation/kalman.hpp#L215) | function | Observers & estimators | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`KalmanFilter`](inc/damp/estimation/kalman_filter.hpp#L1141) | block | Observers & estimators | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| [`KalmanNoise`](inc/damp/estimation/kalman_filter.hpp#L311) | block | Observers & estimators | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| [`KalmanResult`](inc/damp/estimation/kalman_filter.hpp#L752) | block | Observers & estimators | Names the steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's result (and design::observer's with a KalmanNoise) |
| [`kalmd`](inc/damp/matlab.hpp#L1218) | function | MATLAB®-style aliases (host) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`kron`](inc/damp/matrix/concat.hpp#L276) | function | Linear algebra | Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L483) | function | Design-time synthesis (not PWM-rate) | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts (+3 more overloads) |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L130) | block | Runtime controllers | Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits |
| [`Latch`](inc/damp/toolbox/logic.hpp#L173) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by one input and cleared by another |
| [`LateReadings`](inc/damp/estimation/late_readings.hpp#L146) | block | Observers & estimators | Runs an ExtendedKalmanFilter or an UnscentedKalmanFilter whose readings may arrive late, each applied at the time it was taken |
| [`Law`](inc/damp/law.hpp#L153) | block | Core, configuration & backend vocabulary | Turns a design into the object that your firmware ticks: `Law<kRes, float> law;` (+2 more overloads) |
| [`law_crc`](inc/damp/law_crc.hpp#L131) | function | Core, configuration & backend vocabulary | Computes the CRC-32 of a design's values in `T`, the scalar its `Law<kRes, T>` deploys in, for firmware to report and a review to compare with the design report |
| [`law_family`](inc/damp/trajectory/cam.hpp#L593) | block | Trajectories (motion pack, opt-in) | A cam deploys as CamFollower. Law<kRes, T> holds the table as a constant of the type, in flash; ::Tunable and ::Dense hold it as a member (+2 more overloads) |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L411) | block | Linear algebra | Holds the factors of P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L726) | function | Linear algebra | Factors a symmetric (Hermitian) A, definite or not, as P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L399) | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L318) | function | Design-time synthesis (not PWM-rate) | Designs a lead compensator that adds phase boost at crossover, deployed at Ts (+3 more overloads) |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L679) | function | Design-time synthesis (not PWM-rate) | Designs a lead and a lag in series at one crossover frequency, deployed at Ts (+5 more overloads) |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L896) | block | Runtime controllers | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L79) | block | Runtime controllers | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L168) | block | Design-time synthesis (not PWM-rate) | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L144) | block | Runtime controllers | Specifies a lead and a lag in series at one crossover frequency |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L116) | block | Runtime controllers | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L51) | function | Embedded helpers (controls-adjacent utilities) | Interpolates linearly between a and b by the fraction t |
| [`lft`](inc/damp/systems/state_space.hpp#L617) | function | LTI systems (SS / TF / ZPK / discretize) | Closes K around the last outputs and inputs of P, the lower linear fractional transformation |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L603) | function | Embedded helpers (controls-adjacent utilities) | Clamps in to [mn, mx] (the LIMIT selection function) |
| [`LimitCycle`](inc/damp/identification/relay_autotune.hpp#L178) | block | Identification on target | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| [`linear_delta`](inc/damp/kinematics/delta.hpp#L466) | function | Robot kinematics (motion pack, opt-in) | Designs the robot from its geometry |
| [`linear_modulation_voltage`](inc/damp/motor/modulation.hpp#L125) | function | Motor control pack (if present) | Peak phase voltage at the linear SVPWM hexagon limit |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L167) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| [`LinearDelta`](inc/damp/kinematics/delta.hpp#L298) | block | Robot kinematics (motion pack, opt-in) | Maps a linear delta's three carriage heights to its platform's position, and back |
| [`LinearDeltaGeometry`](inc/damp/kinematics/delta.hpp#L246) | block | Robot kinematics (motion pack, opt-in) | Describes a linear delta: its towers, its platform, its rods, and the carriages' limits |
| [`LinearDeltaResult`](inc/damp/kinematics/delta.hpp#L274) | block | Robot kinematics (motion pack, opt-in) | Holds a checked linear delta, for LinearDelta |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L377) | block | Design-time synthesis (not PWM-rate) | Holds the linearization of a nonlinear model about an operating point: the Jacobians A, B, C, and D, the point, the drift ẋ = f(x_op, u_op), and the status |
| [`linearize`](inc/damp/design/linearization.hpp#L704) | function | Design-time synthesis (not PWM-rate) | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| [`LinearizedModel`](inc/damp/design/plant_model.hpp#L51) | concept | Design-time synthesis (not PWM-rate) | Carries a model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| [`LinearPath`](inc/damp/trajectory/joint_path.hpp#L45) | block | Trajectories (motion pack, opt-in) | Gives the points of a straight line in space or in the plane, for a path planner |
| [`LinkAttitude`](inc/damp/kinematics/serial_arm_pose.hpp#L121) | block | Robot kinematics (motion pack, opt-in) | Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns |
| [`LinkAttitudeResult`](inc/damp/kinematics/serial_arm_pose.hpp#L260) | block | Robot kinematics (motion pack, opt-in) | Holds a LinkAttitude's design: the attitude filter and the frame it runs on |
| [`LinkLevels`](inc/damp/kinematics/serial_arm_pose.hpp#L167) | block | Robot kinematics (motion pack, opt-in) | Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor |
| [`linmod`](inc/damp/matlab.hpp#L681) | function | MATLAB®-style aliases (host) | MATLAB®-style nonlinear linearization about an operating point |
| [`linspace`](inc/damp/analysis/linspace.hpp#L36) | function | Frequency-domain analysis (host) | Returns num evenly spaced values from start to end, both included: a time grid (+1 more overload) |
| [`locate_zero_crossing_exact`](inc/damp/simulation/hybrid.hpp#L387) | function | Simulation / SIL harness (host) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| [`log`](inc/damp/matrix/functions.hpp#L1068) | function | Linear algebra | Computes the principal matrix logarithm, the X with exp(X) = A, by inverse scaling and squaring |
| [`log`](inc/damp/math/math.hpp#L370) | function | Scalar math, complex & frames | Returns the natural logarithm ln x, and 0 for x ≤ 0 |
| [`log10`](inc/damp/math/math.hpp#L548) | function | Scalar math, complex & frames | Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0 |
| [`logm`](inc/damp/matlab.hpp#L811) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| [`LogPolicy`](inc/damp/simulation/hybrid.hpp#L66) | enum | Simulation / SIL harness (host) | Says how often a piecewise-LTI run records a sample |
| [`logspace`](inc/damp/matlab.hpp#L1612) | function | MATLAB®-style aliases (host) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| [`LogStride`](inc/damp/simulation/sampled_options.hpp#L54) | block | Simulation / SIL harness (host) | Records every n-th integration step of a sampled simulation, and the last of each control period |
| [`Lookback`](inc/damp/estimation/late_readings.hpp#L40) | block | Observers & estimators | Sets how many steps back a late reading may reach, on `LateReadings` or `DelayedINSNavigator` |
| [`loop_at_a_time_disk_margin`](inc/damp/analysis/disk_margin.hpp#L203) | function | Frequency-domain analysis (host) | Computes the disk margin of each channel of a square MIMO loop L, broken one at a time with the others closed |
| [`loop_margins`](inc/damp/design/margins.hpp#L193) | function | Design-time synthesis (not PWM-rate) | Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input (+1 more overload) |
| [`loop_metrics`](inc/damp/analysis/frequency.hpp#L554) | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call (+1 more overload) |
| [`loop_response`](inc/damp/analysis/frequency.hpp#L650) | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve (+1 more overload) |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L53) | block | Frequency-domain analysis (host) | Holds the loop-at-a-time disk margins of a square MIMO loop, one SISO disk margin per channel |
| [`LoopMargins`](inc/damp/design/margins.hpp#L42) | block | Design-time synthesis (not PWM-rate) | Holds one loop's margins, broken at one plant input: gain, phase, and delay margins, the peak sensitivity, the balanced disk margin, and the bandwidth |
| [`LoopMarginsResult`](inc/damp/design/margins.hpp#L77) | block | Design-time synthesis (not PWM-rate) | Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and whether the closed loop is stable |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L481) | block | Frequency-domain analysis (host) | Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L221) | block | Design-time synthesis (not PWM-rate) | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L517) | block | Frequency-domain analysis (host) | Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L189) | block | Linear algebra | Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)` |
| [`lowpass`](inc/damp/filters/iir_design.hpp#L1290) | function | Filters & signal conditioning | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L159) | block | Filters & signal conditioning | Runs a Butterworth low-pass of order N, as second-order sections in series |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L544) | function | Filters & signal conditioning | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L720) | function | Filters & signal conditioning | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L68) | block | Filters & signal conditioning | Holds a Butterworth low-pass of order N as its second-order sections, which LowPass runs |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L1444) | function | Filters & signal conditioning | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| [`LQFamily`](inc/damp/controllers/lq_shape.hpp#L32) | enum | Runtime controllers | Names the design an LQ law comes from, which picks the name that runs it: `LQR`, `LQI`, `LQG`, and `LQGI` run `design::state_feedback`'s, and `ADRC` runs `design::adrc`'s |
| [`lqg`](inc/damp/matlab.hpp#L1332) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian regulator design |
| [`LQG`](inc/damp/controllers/lqg.hpp#L96) | block | Runtime controllers | Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an estimator and no integrators |
| [`LQGI`](inc/damp/controllers/lqgi.hpp#L91) | block | Runtime controllers | Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an estimator and integrators |
| [`LQGIResult`](inc/damp/controllers/lqgi.hpp#L38) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQGI design with a `KalmanNoise`: the gain on [x; ξ], the Kalman filter, and the integral action |
| [`lqgreg`](inc/damp/matlab.hpp#L1360) | function | MATLAB®-style aliases (host) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`LQGResult`](inc/damp/controllers/lqg.hpp#L40) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQG design with a `KalmanNoise`: the gain and the steady-state Kalman filter |
| [`lqgtrack`](inc/damp/matlab.hpp#L1410) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1292) | function | MATLAB®-style aliases (host) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`LQI`](inc/damp/controllers/lqi.hpp#L90) | block | Runtime controllers | Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no estimator |
| [`LQIResult`](inc/damp/controllers/lqi.hpp#L39) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQI design: the gain on [x; ξ], with the delay states of an input delay before ξ, and the integral action |
| [`lqr`](inc/damp/matlab.hpp#L1120) | function | MATLAB®-style aliases (host) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`LQR`](inc/damp/controllers/lqr.hpp#L75) | block | Runtime controllers | Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and no estimator |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L64) | block | Design-time synthesis (not PWM-rate) | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| [`lqrd`](inc/damp/matlab.hpp#L1157) | function | MATLAB®-style aliases (host) | Designs a sampled-data LQR from a continuous plant: ZOH dynamics and a Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`LQRResult`](inc/damp/design/riccati.hpp#L206) | block | Design-time synthesis (not PWM-rate) | Holds the bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| [`lqry`](inc/damp/matlab.hpp#L1244) | function | MATLAB®-style aliases (host) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`LQShape`](inc/damp/controllers/lq_shape.hpp#L51) | block | Runtime controllers | Lists the sizes of an LQ controller, such as its states, inputs, and integrators, and its optional features |
| [`lsim`](inc/damp/analysis/time_response.hpp#L332) | function | Frequency-domain analysis (host) | Computes the response of a state-space model to an input signal of your own, sampled on the grid (+1 more overload) |
| [`lsiminfo`](inc/damp/matlab.hpp#L1594) | function | MATLAB®-style aliases (host) | Measures the transient characteristics of a signal (MATLAB®'s lsiminfo): analysis::response_info |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L1011) | function | Simulation / SIL harness (host) | Plot a forced (lsim) simulation, one trace per output |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L95) | block | Frequency-domain analysis (host) | Holds one response on a time grid: its outputs and its states |
| [`lu`](inc/damp/matrix/decomposition.hpp#L791) | function | Linear algebra | Factors PA = LU with partial pivoting: L unit lower triangular, U upper triangular |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L599) | function | Linear algebra | Solves AX = B for a square A by LU with partial pivoting |
| [`LuGre`](inc/damp/systems/friction.hpp#L172) | block | LTI systems (SS / TF / ZPK / discretize) | Runs a dynamic friction model, with presliding and breakaway as well as steady sliding |
| [`LUT1D`](inc/damp/toolbox/lookup.hpp#L111) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value from a table of increasing breakpoints in one dimension |
| [`LUT2D`](inc/damp/toolbox/lookup.hpp#L205) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| [`LUT3D`](inc/damp/toolbox/lookup.hpp#L278) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L81) | function | Embedded helpers (controls-adjacent utilities) | Returns the index of the interpolation segment that contains x |
| [`lyap`](inc/damp/design/lyapunov.hpp#L83) | function | Design-time synthesis (not PWM-rate) | Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyap`](inc/damp/matlab.hpp#L1809) | function | MATLAB®-style aliases (host) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1829) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L136) | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L466) | function | Observers & estimators | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L1060) | block | Observers & estimators | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or the first two alone, by gradient descent |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L381) | block | Observers & estimators | Gives the gain β of a Madgwick filter directly |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L399) | block | Observers & estimators | Holds a Madgwick filter design: its gain β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L363) | block | Observers & estimators | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| [`mag2db`](inc/damp/math/math.hpp#L690) | function | Scalar math, complex & frames | Converts a magnitude to decibels, 20·log₁₀(mag) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L601) | function | Observers & estimators | Designs a Mahony filter from its proportional and integral gains |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L1302) | block | Observers & estimators | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L515) | block | Observers & estimators | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L534) | block | Observers & estimators | Holds a Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| [`make1DOF`](inc/damp/matlab.hpp#L363) | function | MATLAB®-style aliases (host) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L379) | function | MATLAB®-style aliases (host) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1661) | function | MATLAB®-style aliases (host) | Gain and phase margins of a SISO loop over a frequency grid |
| [`MarginResult`](inc/damp/matlab.hpp#L1640) | block | MATLAB®-style aliases (host) | Gain/phase margins and their crossover frequencies |
| [`margins_from_frf`](inc/damp/identification/frequency_response.hpp#L657) | function | Identification on target | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| [`matches_golden`](inc/damp/analysis/design_report.hpp#L1162) | function | Frequency-domain analysis (host) | Compares a report with its committed copy at path, line by line, a carriage return at the end of a line ignored, and writes the lines that differ to err |
| [`Matrix`](inc/damp/matrix/core.hpp#L525) | block | Linear algebra | Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | concept | Linear algebra | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | concept | Linear algebra | Concept for a MatrixLike type with specific dimensions |
| [`max`](inc/damp/backend.hpp#L350) | function | Core, configuration & backend vocabulary | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`max_iq`](inc/damp/motor/spm.hpp#L111) | function | Motor control pack (if present) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| [`max_torque_at_speed`](inc/damp/motor/spm.hpp#L167) | function | Motor control pack (if present) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L287) | function | Design-time synthesis (not PWM-rate) | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L525) | block | Design-time synthesis (not PWM-rate) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick |
| [`Measurement`](inc/damp/systems/model_concepts.hpp#L71) | concept | LTI systems (SS / TF / ZPK / discretize) | Models a nonlinear measurement, y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementFilter`](inc/damp/design/measurement_filter.hpp#L113) | block | Design-time synthesis (not PWM-rate) | Puts the filter that runs on the reading in the loop the design tunes and checks |
| [`MeasurementJacobian`](inc/damp/systems/model_concepts.hpp#L84) | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L141) | function | Observers & estimators | Integrates one IMU sample, as read, into a navigation state, less the state's biases |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L107) | function | Observers & estimators | Integrates one IMU sample, its biases already taken off, into a navigation state |
| [`MedianFilter`](inc/damp/filters/median.hpp#L43) | block | Filters & signal conditioning | Removes spikes from a signal by taking the median of its last N samples |
| [`mhe`](inc/damp/estimation/mhe.hpp#L302) | function | Observers & estimators | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+2 more overloads) |
| [`MHE`](inc/damp/estimation/mhe.hpp#L540) | block | Observers & estimators | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| [`MHEResult`](inc/damp/estimation/mhe_types.hpp#L666) | block | Observers & estimators | Holds a moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| [`MHEShape`](inc/damp/estimation/mhe_shape.hpp#L55) | block | Observers & estimators | Lists the sizes of a moving-horizon estimator, such as its states, readings, and window, and its optional features |
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1130) | function | Frequency-domain analysis (host) | Tests a source and a load for stability together by Middlebrook's criterion, from their impedances |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L967) | block | Frequency-domain analysis (host) | Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances |
| [`min`](inc/damp/backend.hpp#L344) | function | Core, configuration & backend vocabulary | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L93) | block | Design-time synthesis (not PWM-rate) | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| [`MinimalZPKResult`](inc/damp/design/minreal.hpp#L167) | block | Design-time synthesis (not PWM-rate) | Holds a zero-pole-gain model with its matching pole-zero pairs cancelled, and the number of pairs |
| [`MinMax`](inc/damp/backend.hpp#L456) | block | Core, configuration & backend vocabulary | Holds the least and the greatest value, as minmax returns them, under a pair's names |
| [`minmax`](inc/damp/backend.hpp#L472) | function | Core, configuration & backend vocabulary | Ordered {min, max} pair returned by value (+1 more overload) |
| [`minreal`](inc/damp/design/minreal.hpp#L453) | function | Design-time synthesis (not PWM-rate) | Removes the uncontrollable and unobservable modes of a model (+1 more overload) |
| [`minreal`](inc/damp/matlab.hpp#L393) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::minreal, with its default tolerance √ε (+1 more overload) |
| [`mix`](inc/damp/systems/state_space.hpp#L864) | function | LTI systems (SS / TF / ZPK / discretize) | Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L937) | function | LTI systems (SS / TF / ZPK / discretize) | Combines a model's outputs into one, y = Σ αⱼ·yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L383) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to its real modal form: A block diagonal, one block per mode |
| [`ModeExtractorResult`](inc/damp/identification/frequency_response_types.hpp#L128) | block | Identification on target | Holds the peaks or the valleys of a measured frequency response, at most MaxModes of them |
| [`ModeExtractorSpec`](inc/damp/identification/frequency_response_types.hpp#L113) | block | Identification on target | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L58) | enum | Design-time synthesis (not PWM-rate) | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| [`modified_sine_rise`](inc/damp/trajectory/cam.hpp#L376) | function | Trajectories (motion pack, opt-in) | Returns a modified-sine rise, whose low peak velocity suits a heavy follower |
| [`modified_trapezoid_rise`](inc/damp/trajectory/cam.hpp#L434) | function | Trajectories (motion pack, opt-in) | Returns a modified-trapezoid rise, which has the lowest peak acceleration of the standard rises |
| [`modred`](inc/damp/matlab.hpp#L445) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`modulation_duty_cycles`](inc/damp/motor/modulation.hpp#L404) | function | Motor control pack (if present) | Carrier-based VSI duty cycles from an αβ voltage command |
| [`modulation_index`](inc/damp/motor/modulation.hpp#L163) | function | Motor control pack (if present) | Modulation index relative to the linear SVPWM circle |
| [`modulation_zero_sequence`](inc/damp/motor/modulation.hpp#L328) | function | Motor control pack (if present) | Zero-sequence for any PwmScheme |
| [`Modulator`](inc/damp/motor/modulation.hpp#L501) | block | Motor control pack (if present) | Thin scheme-holding wrapper for FOC / deploy paths |
| [`MotionProfile`](inc/damp/trajectory/trajectory_player.hpp#L89) | concept | Trajectories (motion pack, opt-in) | Requires a planned move that a Trajectory can play: `eval(t)` over [0, duration], `success`, and `status` |
| [`motor_constant`](inc/damp/motor/spm.hpp#L63) | function | Motor control pack (if present) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| [`mount`](inc/damp/kinematics/serial_arm.hpp#L150) | function | Robot kinematics (motion pack, opt-in) | Mounts an arm on the end of another chain, such as a second robot on the first one's flange (+1 more overload) |
| [`MoveGroupResult`](inc/damp/trajectory/move_group.hpp#L30) | block | Trajectories (motion pack, opt-in) | Holds the moves of several axes that start and finish together, for one Trajectory to play |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L77) | block | Filters & signal conditioning | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| [`mpc`](inc/damp/controllers/mpc.hpp#L558) | function | Design-time synthesis (not PWM-rate) | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+2 more overloads) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L1058) | block | Runtime controllers | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L817) | block | Runtime controllers | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L174) | block | Runtime controllers | Weights an MPC's output error, its moves, and each input's distance from its target |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L648) | block | Runtime controllers | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L1336) | block | Design-time synthesis (not PWM-rate) | Holds an MPC design, which damp::MPC runs: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with |
| [`MPCShape`](inc/damp/controllers/mpc_shape.hpp#L42) | block | Runtime controllers | Lists the sizes of an MPC, such as its states, inputs, horizons, and limited outputs, and its optional features |
| [`mstogi`](inc/damp/filters/sogi.hpp#L225) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L480) | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| [`multi_sine`](inc/damp/identification/excitation/multi_sine.hpp#L166) | function | Identification on target | Designs a multi-sine from its table of tones, at the sample period Ts |
| [`MultiSine`](inc/damp/identification/excitation/multi_sine.hpp#L282) | block | Identification on target | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| [`MultiSineResult`](inc/damp/identification/excitation/multi_sine.hpp#L102) | block | Identification on target | Holds the design of a multi-sine: its spec, its period, and whether and why it failed |
| [`MultiSineSpec`](inc/damp/identification/excitation/multi_sine.hpp#L57) | block | Identification on target | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| [`MultiTurn`](inc/damp/math/turns.hpp#L238) | block | Scalar math, complex & frames | Holds an angle over many turns as an int64 count of 2⁻³² turn, exact over ±2³¹ turns |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L621) | function | Embedded helpers (controls-adjacent utilities) | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| [`NavFrame`](inc/damp/estimation/navigation.hpp#L59) | enum | Observers & estimators | Selects the local level navigation frame: NED, the default, or ENU |
| [`nearbyint`](inc/damp/math/math.hpp#L514) | function | Scalar math, complex & frames | Rounds x to the nearest integer, ties to even |
| [`ned_from_enu`](inc/damp/estimation/navigation.hpp#L89) | function | Observers & estimators | Converts an ENU vector to NED |
| [`ned_from_geodetic`](inc/damp/estimation/navigation.hpp#L294) | function | Observers & estimators | Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding |
| [`needs`](inc/damp/design/options.hpp#L506) | block | Design-time synthesis (not PWM-rate) | A kind of option that needs others, an entry of a design's option_set: the design takes the kind Kind, and a call that gives an option of it gives one of each of Needed too |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L990) | function | Filters & signal conditioning | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`nichols`](inc/damp/analysis/frequency.hpp#L758) | function | Frequency-domain analysis (host) | Builds the Nichols locus from Bode data already computed (+2 more overloads) |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L1226) | function | Simulation / SIL harness (host) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L729) | block | Frequency-domain analysis (host) | Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L741) | block | Frequency-domain analysis (host) | Holds a loop's locus on the Nichols chart over a grid |
| [`NLMSFilter`](inc/damp/filters/fir.hpp#L417) | block | Filters & signal conditioning | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| [`NLMSSpec`](inc/damp/filters/fir.hpp#L366) | block | Filters & signal conditioning | Sets the length and the adaptation rate of an NLMSFilter |
| [`nmpc`](inc/damp/controllers/nmpc.hpp#L312) | function | Design-time synthesis (not PWM-rate) | Designs a nonlinear MPC, which plans ahead on the plant's nonlinear equations, inside its limits, on every tick |
| [`NMPC`](inc/damp/controllers/nmpc.hpp#L454) | block | Runtime controllers | Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick |
| [`NMPCResult`](inc/damp/controllers/nmpc.hpp#L98) | block | Design-time synthesis (not PWM-rate) | Holds the design of a nonlinear MPC: the model, the cost of a step and of the plan's end, and the limits |
| [`NMPCShape`](inc/damp/controllers/nmpc_shape.hpp#L23) | block | Runtime controllers | Lists the sizes of a nonlinear MPC: its states, inputs, horizon, and limits |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L54) | block | Runtime controllers | Stands for the estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`noisy`](inc/damp/simulation/noise.hpp#L193) | function | Simulation / SIL harness (host) | Returns the output map read with Gaussian noise of standard deviation sigma on each reading |
| [`NoisyOutput`](inc/damp/simulation/noise.hpp#L138) | block | Simulation / SIL harness (host) | Reads an output map with Gaussian noise on each reading; `noisy` returns one |
| [`norm`](inc/damp/matlab.hpp#L1908) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L83) | function | Frequency-domain analysis (host) | Computes the H2 norm of a stable state-space model, the RMS of its output under white noise |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L477) | function | Frequency-domain analysis (host) | Computes the H∞ norm of a stable state-space model, the peak of its largest singular value over frequency, and where it peaks |
| [`notch`](inc/damp/filters/iir_design.hpp#L993) | function | Filters & signal conditioning | Designs the continuous notch, for an analysis in s (+1 more overload) |
| [`null`](inc/damp/matlab.hpp#L758) | function | MATLAB®-style aliases (host) | Computes an orthonormal null-space basis (MATLAB®'s null): an optional, empty when the SVD fails |
| [`null_space`](inc/damp/matrix/svd.hpp#L764) | function | Linear algebra | Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD |
| [`null_space_from_svd`](inc/damp/matrix/svd.hpp#L734) | function | Linear algebra | Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does |
| [`NullSpace`](inc/damp/matrix/svd.hpp#L712) | block | Linear algebra | Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors` |
| [`nyquist`](inc/damp/analysis/frequency.hpp#L599) | function | Frequency-domain analysis (host) | Computes the Nyquist curve of a SISO state-space loop over a grid (+1 more overload) |
| [`nyquistplot`](inc/damp/simulation/plot_plotly.hpp#L1088) | function | Simulation / SIL harness (host) | Plot a Nyquist locus with the -1 critical point marked |
| [`NyquistPoint`](inc/damp/analysis/frequency.hpp#L441) | block | Frequency-domain analysis (host) | Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1 |
| [`NyquistResult`](inc/damp/analysis/frequency.hpp#L453) | block | Frequency-domain analysis (host) | Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1 |
| [`observability_gramian`](inc/damp/design/stability.hpp#L634) | function | Design-time synthesis (not PWM-rate) | Computes the observability Gramian W_o of a model, in its time domain |
| [`observability_matrix`](inc/damp/design/stability.hpp#L137) | function | Design-time synthesis (not PWM-rate) | Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹] |
| [`observability_staircase`](inc/damp/systems/realization.hpp#L997) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to observability staircase form, its observable part split off by an orthogonal transform |
| [`observable_canonical_form`](inc/damp/systems/realization.hpp#L664) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to observable canonical form: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| [`observer`](inc/damp/estimation/observer.hpp#L516) | function | Observers & estimators | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L200) | block | Observers & estimators | Gives a filter's innovation gain M directly, in place of a noise or poles |
| [`ObserverJordanPoles`](inc/damp/estimation/observer.hpp#L125) | block | Observers & estimators | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L93) | block | Observers & estimators | Places a filter's error poles, as a Luenberger observer's, in place of a KalmanNoise's Kalman gain |
| [`ObserverResult`](inc/damp/estimation/kalman_filter.hpp#L624) | block | Observers & estimators | Holds a filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| [`ObserverShape`](inc/damp/estimation/observer_shape.hpp#L41) | block | Observers & estimators | Lists the sizes of a Kalman filter or an observer: its states, inputs, readings, and disturbances |
| [`obsv`](inc/damp/matlab.hpp#L472) | function | MATLAB®-style aliases (host) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L641) | function | MATLAB®-style aliases (host) | Returns a model's observability staircase form, its orthogonal transform, and its rank (MATLAB®'s obsvf(A, B, C)) |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L228) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L66) | function | Design-time synthesis (not PWM-rate) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L197) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| [`one_norm`](inc/damp/matrix/functions.hpp#L95) | function | Linear algebra | Computes the one-norm ‖A‖₁ of a square matrix, its largest absolute column sum |
| [`one_of`](inc/damp/design/options.hpp#L484) | block | Design-time synthesis (not PWM-rate) | Kinds of option that exclude each other, an entry of a design's option_set: the design takes each, and a call gives at most one option of them |
| [`ones`](inc/damp/matlab.hpp#L720) | function | MATLAB®-style aliases (host) | N×N matrix of ones |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L107) | block | LTI systems (SS / TF / ZPK / discretize) | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| [`OptimumLimits`](inc/damp/controllers/esc.hpp#L141) | block | Runtime controllers | Bounds an extremum-seeking controller's estimate û of the optimum |
| [`option`](inc/damp/design/options.hpp#L337) | function | Design-time synthesis (not PWM-rate) | The option of the kind Kind among opts, or fallback when none is |
| [`option_kind_of`](inc/damp/design/options.hpp#L800) | block | Design-time synthesis (not PWM-rate) | The kind O names (`using option_kind = …;`), else void: no option (+1 more overload) |
| [`option_set`](inc/damp/design/options.hpp#L1278) | block | Design-time synthesis (not PWM-rate) | The kinds of option a design takes, each design's list in one place (`using fn_options = option_set<…>;`): check<Opts...>() refuses, at compile time, a number, an option of no listed kind, a kind given twice (at_most_one), two options of a group (one_of, refuse_together), and an option without one that it needs (needs, refuse_unmet) |
| [`optional`](inc/damp/backend.hpp#L191) | block | Core, configuration & backend vocabulary | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) (+1 more overload) |
| [`OptionOf`](inc/damp/design/options.hpp#L235) | concept | Design-time synthesis (not PWM-rate) | Names the kind `Kind` as its own, which makes it an option of that kind: `using option_kind = Kind;` |
| [`OptionPick`](inc/damp/design/options.hpp#L259) | block | Design-time synthesis (not PWM-rate) | A type carried as a value, so that a fold over a call's options can pick one (option_t) |
| [`OrientationEstimate`](inc/damp/estimation/sensor_fusion.hpp#L226) | block | Observers & estimators | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| [`OuterOutputs`](inc/damp/design/close_loop.hpp#L123) | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}` |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L438) | function | Design-time synthesis (not PWM-rate) | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L951) | block | LTI systems (SS / TF / ZPK / discretize) | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L236) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings (+1 more overload) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L947) | block | Design-time synthesis (not PWM-rate) | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L254) | block | Design-time synthesis (not PWM-rate) | Holds the stable inverse of a discrete model over a preview of NP output samples |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L249) | block | Runtime controllers | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default |
| [`OutputRun`](inc/damp/analysis/run_metrics.hpp#L66) | concept | Frequency-domain analysis (host) | Matches a run with a time vector and output vectors: a SimulationResult, an LsimResult, a hybrid, or a two-rate run |
| [`pade`](inc/damp/matlab.hpp#L1781) | function | MATLAB®-style aliases (host) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L72) | function | Filters & signal conditioning | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L152) | function | Filters & signal conditioning | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L342) | function | Simulation / SIL harness (host) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L325) | function | Simulation / SIL harness (host) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L311) | function | Simulation / SIL harness (host) | Returns the legend id of a subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L301) | function | Simulation / SIL harness (host) | Horizontal domain for stacked multi-panel x-axes |
| [`Parallel`](inc/damp/design/pid_design.hpp#L111) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| [`parallel`](inc/damp/systems/state_space.hpp#L455) | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in parallel: one input to both, their outputs summed (+1 more overload) |
| [`parameter_drift_monitor`](inc/damp/identification/parameter_estimation.hpp#L622) | function | Identification on target | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts (+1 more overload) |
| [`parameter_estimator`](inc/damp/identification/parameter_estimator.hpp#L649) | function | Identification on target | Designs an estimator of a plant's physical parameters, such as a mass and a friction, that runs beside its loop on the inputs and the readings |
| [`ParameterDriftMonitor`](inc/damp/identification/parameter_estimation.hpp#L686) | block | Identification on target | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| [`ParameterDriftMonitorResult`](inc/damp/identification/parameter_estimation.hpp#L502) | block | Identification on target | Holds a residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/identification/parameter_estimation.hpp#L485) | block | Identification on target | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L281) | concept | Core, configuration & backend vocabulary | Estimates physical parameters of a model of known structure online (a grey box), and says when to trust them |
| [`ParameterEstimatorResult`](inc/damp/identification/parameter_estimator.hpp#L343) | block | Identification on target | Holds a parameter estimator's design: its model function, and its filter's noise and start on [x; θ] |
| [`ParameterLimits`](inc/damp/identification/rls.hpp#L127) | block | Identification on target | Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update |
| [`ParameterWalk`](inc/damp/identification/parameter_estimator.hpp#L76) | block | Identification on target | Says how fast each estimated parameter may drift, as the density of a random walk |
| [`park_transform`](inc/damp/math/transforms.hpp#L384) | function | Scalar math, complex & frames | Rotates αβ quantities into the dq frame at the electrical angle θ (Park) (+2 more overloads) |
| [`PathSpeeds`](inc/damp/trajectory/topp.hpp#L92) | block | Trajectories (motion pack, opt-in) | Sets the tool's speed along the path at each end of a design::topp move, at rest where left out |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L54) | enum | Linear algebra | Says what an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L752) | block | Linear algebra | Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1 |
| [`PatternMeasurement`](inc/damp/systems/model_concepts.hpp#L132) | concept | LTI systems (SS / TF / ZPK / discretize) | Returns C = ∂h/∂x from a Measurement's jacobian(x, u) as an NY × NX PatternMatrix, its zeros and ones known at compile time and the other entries computed at (x, u), or as a ConstMatrix |
| [`PController`](inc/damp/controllers/pid.hpp#L1698) | block | Runtime controllers | Names the proportional controller, a `PIDController` without an integral or a derivative |
| [`PDController`](inc/damp/controllers/pid.hpp#L1706) | block | Runtime controllers | Names the PD controller, a `PIDController` without an integral |
| [`peaking`](inc/damp/filters/iir_design.hpp#L1385) | function | Filters & signal conditioning | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| [`per_channel`](inc/damp/controllers/per_channel.hpp#L238) | function | Design-time synthesis (not PWM-rate) | Lists one part for each channel of a law with several commands or references, in the channels' order |
| [`PerChannel`](inc/damp/controllers/per_channel.hpp#L285) | block | Runtime controllers | Runs a filter for each entry of a vector, as `design::per_channel` lists them |
| [`PerChannelResult`](inc/damp/controllers/per_channel.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Holds one part for each channel of a law, in the channels' order |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L179) | block | Embedded helpers (controls-adjacent utilities) | Fires once per elapsed period |
| [`periodic_spline`](inc/damp/trajectory/spline.hpp#L360) | function | Trajectories (motion pack, opt-in) | Designs the periodic spline of either order |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L873) | function | Design-time synthesis (not PWM-rate) | Converts a damping ratio to the phase margin of the second-order loop that has it |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L248) | function | Frequency-domain analysis (host) | Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L50) | block | Embedded helpers (controls-adjacent utilities) | Counts whole periods from successive phase readings, without a hardware counter |
| [`PIController`](inc/damp/controllers/pid.hpp#L1702) | block | Runtime controllers | Names the PI controller, a `PIDController` without a derivative |
| [`pid`](inc/damp/design/pid_design.hpp#L415) | function | Design-time synthesis (not PWM-rate) | Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts (+8 more overloads) |
| [`pid`](inc/damp/matlab.hpp#L308) | function | MATLAB®-style aliases (host) | MATLAB®-style parallel-form continuous PID constructor |
| [`PIDController`](inc/damp/controllers/pid.hpp#L882) | block | Runtime controllers | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L432) | block | Runtime controllers | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L82) | enum | Runtime controllers | Picks the terms a `PIDController` computes |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L586) | block | Design-time synthesis (not PWM-rate) | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| [`pidstd`](inc/damp/matlab.hpp#L331) | function | MATLAB®-style aliases (host) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L350) | function | MATLAB®-style aliases (host) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1463) | function | MATLAB®-style aliases (host) | Tunes a PID on the plant sys at the crossover ωc (MATLAB®'s pidtune): a 60° PID, the continuous gains |
| [`PiecewiseAffineLaw`](inc/damp/controllers/explicit_mpc.hpp#L84) | block | Runtime controllers | Runs an explicit MPC: finds the region that the state and the reference are in, and applies that region's gains, u = F·θ + g |
| [`PiecewiseAffineResult`](inc/damp/controllers/explicit_mpc.hpp#L39) | block | Design-time synthesis (not PWM-rate) | Holds what PiecewiseAffineLaw::evaluate returns: the law's value, the region it came from, and whether a region holds the parameter |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L105) | block | Simulation / SIL harness (host) | Holds a switched plant's modes, each a continuous LTI model of the same sizes |
| [`pinv`](inc/damp/matlab.hpp#L744) | function | MATLAB®-style aliases (host) | Computes the Moore–Penrose pseudoinverse (MATLAB®'s pinv): an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L1095) | function | MATLAB®-style aliases (host) | Robust multi-input pole placement (MATLAB®'s place) |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L83) | block | Design-time synthesis (not PWM-rate) | Holds a placed gain: K, the achieved closed-loop poles e, and Ts |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L308) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | concept | Design-time synthesis (not PWM-rate) | Gives a design its linear plant: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`PlantParameterEstimator`](inc/damp/identification/parameter_estimator.hpp#L734) | block | Identification on target | Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the input applied and the readings |
| [`PlatformMotion`](inc/damp/kinematics/stewart.hpp#L90) | block | Robot kinematics (motion pack, opt-in) | Holds where a platform is and how it moves: its pose, its velocity, and its acceleration, as a motion simulator commands them |
| [`pll`](inc/damp/filters/pll.hpp#L422) | function | Filters & signal conditioning | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio (+1 more overload) |
| [`PLL`](inc/damp/filters/pll.hpp#L1220) | block | Filters & signal conditioning | Runs a phase-locked loop, which follows the phase and the frequency of a single-phase or a three-phase sine |
| [`PLLResult`](inc/damp/filters/pll.hpp#L203) | block | Filters & signal conditioning | Holds the design of a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L68) | block | Filters & signal conditioning | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L681) | function | Simulation / SIL harness (host) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L750) | function | Simulation / SIL harness (host) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L565) | function | Simulation / SIL harness (host) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L883) | function | Simulation / SIL harness (host) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L817) | function | Simulation / SIL harness (host) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L127) | function | Simulation / SIL harness (host) | Walk up from dir until a directory named "plots" is found |
| [`PolarMap`](inc/damp/kinematics/machine_maps.hpp#L120) | block | Robot kinematics (motion pack, opt-in) | Maps a polar machine's radius and angle to its tool's x and y, and back |
| [`pole`](inc/damp/matlab.hpp#L1624) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the open-loop poles of a system |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L51) | block | Frequency-domain analysis (host) | Holds a pole with its natural frequency, damping ratio, and time constant |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L246) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L74) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| [`poles`](inc/damp/analysis/poles.hpp#L39) | function | Frequency-domain analysis (host) | Returns the poles of a state matrix, the eigenvalues of A |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | block | Frequency-domain analysis (host) | Holds the poles and zeros of a system, for a pole-zero plot |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L150) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a polynomial at x by Horner's method |
| [`poly_rise`](inc/damp/trajectory/polynomial.hpp#L217) | function | Trajectories (motion pack, opt-in) | Designs the rise from 0 to a height, as its parameter goes from 0 to 1 |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | function | Frequency-domain analysis (host) | Returns the roots of a polynomial, its coefficients highest power first |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L111) | function | LTI systems (SS / TF / ZPK / discretize) | Finds the roots of a real polynomial, its coefficients highest power first |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L88) | block | LTI systems (SS / TF / ZPK / discretize) | Roots of a real polynomial given highest power first |
| [`PolyTrajectoryResult`](inc/damp/trajectory/polynomial.hpp#L33) | block | Trajectories (motion pack, opt-in) | Holds a planned polynomial move, its coefficients and its duration, for a Trajectory to play |
| [`Pose`](inc/damp/kinematics/pose.hpp#L55) | block | Robot kinematics (motion pack, opt-in) | Holds a rigid-body pose, a translation and a unit quaternion |
| [`PositionAxes`](inc/damp/kinematics/serial_arm_pose.hpp#L52) | block | Robot kinematics (motion pack, opt-in) | Selects which world components of a frame's position a reading gives |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L969) | function | Filters & signal conditioning | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`PositiveSequence`](inc/damp/filters/pll.hpp#L174) | block | Filters & signal conditioning | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| [`Posture`](inc/damp/kinematics/posture.hpp#L43) | block | Robot kinematics (motion pack, opt-in) | Says where an arm with spare joints keeps them: the joint values to stay near, and what it costs each joint to be away from them |
| [`pow`](inc/damp/matrix/functions.hpp#L1166) | function | Linear algebra | Raises a square matrix to an integer power by repeated squaring (+1 more overload) |
| [`pow`](inc/damp/math/math.hpp#L399) | function | Scalar math, complex & frames | Returns base to a real power exponent, and 0 where that is not a real number (+1 more overload) |
| [`pr`](inc/damp/controllers/pr.hpp#L487) | function | Design-time synthesis (not PWM-rate) | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts (+1 more overload) |
| [`prbs`](inc/damp/identification/excitation/prbs.hpp#L199) | function | Identification on target | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| [`PRBS`](inc/damp/identification/excitation/prbs.hpp#L226) | block | Identification on target | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| [`PRBSResult`](inc/damp/identification/excitation/prbs.hpp#L134) | block | Identification on target | Holds the design of a PRBS: its spec, its length in chips, its period, and whether and why it failed |
| [`PRBSSpec`](inc/damp/identification/excitation/prbs.hpp#L89) | block | Identification on target | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| [`PRController`](inc/damp/controllers/pr.hpp#L629) | block | Runtime controllers | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| [`predict`](inc/damp/simulation/smoother.hpp#L432) | function | Simulation / SIL harness (host) | Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them |
| [`prefilter`](inc/damp/controllers/prefilter.hpp#L139) | function | Design-time synthesis (not PWM-rate) | Designs a law whose reference goes through a filter first |
| [`Prefilter`](inc/damp/controllers/prefilter.hpp#L222) | block | Runtime controllers | Runs a law on a filtered reference, as `design::prefilter` designs it |
| [`PrefilterResult`](inc/damp/controllers/prefilter.hpp#L43) | block | Design-time synthesis (not PWM-rate) | Holds a law's design and the filter's on its reference, checked together |
| [`prescale`](inc/damp/matlab.hpp#L565) | function | MATLAB®-style aliases (host) | Balances A, B, and C by a diagonal scaling of the state (MATLAB®'s prescale) |
| [`PRGains`](inc/damp/controllers/pr.hpp#L163) | block | Runtime controllers | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L146) | function | Design-time synthesis (not PWM-rate) | Projects a command onto linear inequalities: finds the nearest command that meets them |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L69) | function | Design-time synthesis (not PWM-rate) | Clamps each channel of a command into its interval of a `Bounds` box |
| [`PRResult`](inc/damp/controllers/pr.hpp#L282) | block | Design-time synthesis (not PWM-rate) | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L144) | block | Runtime controllers | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L703) | function | Linear algebra | Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L650) | function | Linear algebra | Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L259) | block | Embedded helpers (controls-adjacent utilities) | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| [`PwmScheme`](inc/damp/motor/modulation.hpp#L77) | enum | Motor control pack (if present) | Carrier-based three-phase VSI modulation scheme |
| [`pzmap`](inc/damp/analysis/poles.hpp#L171) | function | Frequency-domain analysis (host) | Returns the poles and zeros of a SISO transfer function (+2 more overloads) |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L1127) | function | Simulation / SIL harness (host) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`QPIterations`](inc/damp/design/qp_types.hpp#L249) | block | Design-time synthesis (not PWM-rate) | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time |
| [`QPResult`](inc/damp/design/qp_types.hpp#L108) | block | Design-time synthesis (not PWM-rate) | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| [`qr`](inc/damp/matrix/decomposition.hpp#L1010) | function | Linear algebra | Factors A = QR with a thin Q, by Householder reflections |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L956) | block | Linear algebra | Holds a thin QR factorization A = QR: Q with orthonormal columns, R upper triangular |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L75) | enum | Embedded helpers (controls-adjacent utilities) | Selects how many edges of the A and B channels a decoder counts per cycle |
| [`quadprog`](inc/damp/matlab.hpp#L1850) | function | MATLAB®-style aliases (host) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1638) | function | Linear algebra | Returns M X Mᵀ for a symmetric X, itself symmetric to the last bit (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L782) | function | Linear algebra | Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L103) | block | Embedded helpers (controls-adjacent utilities) | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| [`QuadraturePair`](inc/damp/filters/sogi.hpp#L292) | block | Filters & signal conditioning | Holds a signal's band-passed copy and the same signal 90° behind, as `SOGI` and `MSTOGI` return them |
| [`quantize`](inc/damp/simulation/quantize.hpp#L64) | function | Simulation / SIL harness (host) | Returns the ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`Quaternion`](inc/damp/math/geometry.hpp#L420) | block | Scalar math, complex & frames | Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product |
| [`quintic_rise`](inc/damp/trajectory/cam.hpp#L308) | function | Trajectories (motion pack, opt-in) | Returns a quintic rise, whose acceleration is 0 at its ends (the 3-4-5 polynomial) |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L180) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge on its input (the R_TRIG block) |
| [`rad2deg`](inc/damp/math/math.hpp#L715) | function | Scalar math, complex & frames | Converts radians to degrees, rad·180/π |
| [`ramp`](inc/damp/identification/excitation/ramp.hpp#L110) | function | Identification on target | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| [`Ramp`](inc/damp/identification/excitation/ramp.hpp#L135) | block | Identification on target | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| [`RampResult`](inc/damp/identification/excitation/ramp.hpp#L65) | block | Identification on target | Holds the design of a ramp: its spec, its period, and whether and why it failed |
| [`RampSpec`](inc/damp/identification/excitation/ramp.hpp#L32) | block | Identification on target | Sets a ramp's target, its rate, and how long the target is held |
| [`RandomSource`](inc/damp/simulation/noise.hpp#L79) | block | Simulation / SIL harness (host) | Draws seeded uniform and Gaussian numbers, the same stream on every toolchain |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L431) | block | Embedded helpers (controls-adjacent utilities) | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| [`rank`](inc/damp/design/stability.hpp#L650) | function | Design-time synthesis (not PWM-rate) | Returns the numerical rank of a matrix, as `mat::rank` does (+1 more overload) |
| [`rank`](inc/damp/matrix/functions.hpp#L238) | function | Linear algebra | Computes the numerical rank of a matrix, the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L633) | function | Linear algebra | Counts the singular values of an SVD above rel_tol·σₘₐₓ: the numerical rank |
| [`reading_variance`](inc/damp/estimation/kalman_filter.hpp#L133) | function | Observers & estimators | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| [`ReadsLimits`](inc/damp/concepts.hpp#L104) | concept | Core, configuration & backend vocabulary | Reads the limits on a law's command with actuator_limits(), as the design's option `ActuatorLimits`: every law does, a `constexpr` design's Law<kRes, T> too, whose limits are constants of the type |
| [`real`](inc/damp/math/complex.hpp#L413) | function | Scalar math, complex & frames | Returns the real part |
| [`Recorder`](inc/damp/simulation/recorder.hpp#L85) | block | Simulation / SIL harness (host) | Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it |
| [`RecoveryBand`](inc/damp/analysis/run_metrics.hpp#L35) | block | Frequency-domain analysis (host) | Sets the error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| [`RecursiveArrival`](inc/damp/estimation/mhe_types.hpp#L616) | block | Observers & estimators | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L195) | concept | Core, configuration & backend vocabulary | Meets the recursive filter contract: it predicts, updates, restarts, and reports itself as KalmanFilter does |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L127) | block | Embedded helpers (controls-adjacent utilities) | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| [`ReferenceFrame`](inc/damp/estimation/sensor_fusion.hpp#L250) | block | Observers & estimators | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU |
| [`refuse_known_option`](inc/damp/design/options.hpp#L818) | function | Design-time synthesis (not PWM-rate) | The refusal of an option Given of one of the library's kinds by a design that takes the kinds Kinds, with a message that names the option's type and the designs that take it, or where the call takes it instead |
| [`refuse_option`](inc/damp/design/options.hpp#L1219) | function | Design-time synthesis (not PWM-rate) | The refusal of the option Given by a design that takes the kinds `Kinds`: does not compile, and its error names both |
| [`refuse_together`](inc/damp/design/options.hpp#L516) | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, an option of the kind A beside one of the kind B, two of a group (one_of), when Opts hold both, with the pair's message: what each does, and which to give |
| [`refuse_unmet`](inc/damp/design/options.hpp#L535) | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, an option without one that it needs, Need the entry that says so (needs), when Opts leave it out, with the relation's message: why it is needed, and what to add |
| [`refuse_without_ts`](inc/damp/design/options.hpp#L786) | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, a call of a sampled design without its sample time |
| [`reg`](inc/damp/matlab.hpp#L869) | function | MATLAB®-style aliases (host) | Form the observer-based compensator y → u from a plant, K, and L |
| [`relay_test`](inc/damp/identification/relay_autotune.hpp#L363) | function | Identification on target | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits (+1 more overload) |
| [`RelayAutotuneOutput`](inc/damp/identification/relay_autotune.hpp#L412) | block | Identification on target | Holds what one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| [`RelayAutotuner`](inc/damp/identification/relay_autotune.hpp#L477) | block | Identification on target | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| [`RelayTestResult`](inc/damp/identification/relay_autotune.hpp#L209) | block | Identification on target | Holds a relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/identification/relay_autotune.hpp#L146) | block | Identification on target | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L346) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its harmonics, deployed at Ts (+1 more overload) |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L471) | block | Runtime controllers | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| [`RepetitiveGains`](inc/damp/controllers/repetitive.hpp#L131) | block | Runtime controllers | Holds a repetitive controller's period, learning gain, robustness filter, and phase lead, which `RepetitiveController` retunes at run time |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L195) | block | Design-time synthesis (not PWM-rate) | Holds a repetitive controller's design: its gains, its sample period, and its status |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L80) | block | Runtime controllers | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead |
| [`ReportsCommand`](inc/damp/concepts.hpp#L133) | concept | Core, configuration & backend vocabulary | Reports the command that a law's last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L152) | concept | Core, configuration & backend vocabulary | Reports what the last measurement update of an estimator, or of a law that runs on one, did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L139) | concept | Core, configuration & backend vocabulary | Says whether a law runs: valid() is false when it was built from a design it refuses |
| [`Require`](inc/damp/design/margins_types.hpp#L50) | block | Design-time synthesis (not PWM-rate) | Refuses a design whose loop misses the margins given, with DesignStatus::margins_not_met |
| [`resample`](inc/damp/systems/discretization.hpp#L504) | function | LTI systems (SS / TF / ZPK / discretize) | Resamples a model discretized by ZOH at a new sample time (d2d) |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L84) | function | Embedded helpers (controls-adjacent utilities) | Maps x linearly from the input range onto the output range |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L174) | concept | Core, configuration & backend vocabulary | Restarts an estimator from an estimate and its covariance: reset(x0, P0) returns a bool, false with nothing changed for an estimate that is not finite or a P₀ that is not a covariance |
| [`ResidualMeasurement`](inc/damp/systems/model_concepts.hpp#L163) | concept | LTI systems (SS / TF / ZPK / discretize) | Forms a Measurement's own innovation: h.residual(y, y_hat) → the reading's y less the predicted y_hat, as a ColVec<NY, T> |
| [`ResonanceSpec`](inc/damp/filters/iir_design.hpp#L112) | block | Filters & signal conditioning | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| [`ResonantMode`](inc/damp/identification/frequency_response_types.hpp#L87) | block | Identification on target | Holds one resonance or anti-resonance of a measured frequency response |
| [`response_info`](inc/damp/analysis/run_metrics.hpp#L179) | function | Frequency-domain analysis (host) | Measures a response in a run: a channel's extremes over a window, and its settling to y_final (+1 more overload) |
| [`ResponseInfo`](inc/damp/analysis/time_response.hpp#L635) | block | Frequency-domain analysis (host) | Holds the numbers of a response that settles: its extremes and its settling time |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L121) | block | Design-time synthesis (not PWM-rate) | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| [`revolute_angle_about_axis`](inc/damp/kinematics/serial_arm.hpp#L940) | function | Robot kinematics (motion pack, opt-in) | Returns the signed angle of a revolute joint about a known axis, from the orientations of its two links |
| [`RingDownFitResult`](inc/damp/identification/ring_down_fit.hpp#L35) | block | Identification on target | Holds a ring-down fit: the mode, the level it swings about, the residual, and whether and why the fit failed |
| [`RiseSamples`](inc/damp/trajectory/cam.hpp#L117) | block | Trajectories (motion pack, opt-in) | Holds a rise law sampled into the knots of a cam table (`design::sample_rise_law`) |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L144) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge: returns true on the tick x goes from false to true |
| [`RK23`](inc/damp/simulation/integrator.hpp#L1015) | block | Simulation / SIL harness (host) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1125) | block | Simulation / SIL harness (host) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L750) | block | Simulation / SIL harness (host) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`rlocus`](inc/damp/analysis/poles.hpp#L317) | function | Frequency-domain analysis (host) | Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid (+1 more overload) |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1324) | function | Simulation / SIL harness (host) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`rls`](inc/damp/identification/rls.hpp#L378) | function | Identification on target | Designs a recursive least squares estimator for NP parameters, updated every Ts (+1 more overload) |
| [`RLS`](inc/damp/identification/rls.hpp#L505) | block | Identification on target | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| [`RLSGains`](inc/damp/identification/rls.hpp#L99) | block | Identification on target | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| [`RLSResult`](inc/damp/identification/rls.hpp#L212) | block | Identification on target | Holds a recursive least squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RLSState`](inc/damp/identification/rls.hpp#L427) | block | Identification on target | Holds an RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L233) | block | Frequency-domain analysis (host) | Holds a root locus: the closed-loop poles at each gain of a grid |
| [`rotary_delta`](inc/damp/kinematics/delta.hpp#L439) | function | Robot kinematics (motion pack, opt-in) | Designs the robot from its geometry |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L150) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a rotary joint behind a gearbox |
| [`RotaryDelta`](inc/damp/kinematics/delta.hpp#L130) | block | Robot kinematics (motion pack, opt-in) | Maps a rotary delta's three servo angles to its platform's position, and back |
| [`RotaryDeltaGeometry`](inc/damp/kinematics/delta.hpp#L63) | block | Robot kinematics (motion pack, opt-in) | Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits |
| [`RotaryDeltaResult`](inc/damp/kinematics/delta.hpp#L92) | block | Robot kinematics (motion pack, opt-in) | Holds a checked rotary delta, for RotaryDelta |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L54) | block | Linear algebra | Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript |
| [`RowView`](inc/damp/matrix/views.hpp#L231) | block | Linear algebra | Reads and writes one row of a matrix in place, made by `A.row(i)` |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L156) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| [`RunChannel`](inc/damp/analysis/run_metrics.hpp#L73) | concept | Frequency-domain analysis (host) | Matches a channel of a run: an output's index, or a StateIndex |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | concept | Linear algebra | Mixes two matrix element types in one operator without rounding: equal, or a real and the complex of its own precision |
| [`sample_rise_law`](inc/damp/trajectory/cam.hpp#L136) | function | Trajectories (motion pack, opt-in) | Samples one rise over a stretch of the leader's travel (+1 more overload) |
| [`samples`](inc/damp/simulation/sweep.hpp#L123) | function | Simulation / SIL harness (host) | Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others |
| [`ScalarEstimate`](inc/damp/estimation/sensor_fusion.hpp#L215) | block | Observers & estimators | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| [`scale_by_pow2`](inc/damp/matrix/core.hpp#L452) | function | Linear algebra | Multiply x by 2^exp (+1 more overload) |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L201) | function | Embedded helpers (controls-adjacent utilities) | Applies a center dead zone and rescales the remaining range back to full span |
| [`scara_arm`](inc/damp/kinematics/scara.hpp#L68) | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its links and its slide |
| [`SCARAGeometry`](inc/damp/kinematics/scara.hpp#L35) | block | Robot kinematics (motion pack, opt-in) | Describes the links of a series SCARA, for design::scara_arm |
| [`schedule`](inc/damp/controllers/scheduled.hpp#L121) | function | Design-time synthesis (not PWM-rate) | Designs a table of designs over one scheduling variable, one at each grid point, for a law that interpolates their gains, or for an MPC switches between them |
| [`Scheduled`](inc/damp/controllers/scheduled.hpp#L250) | block | Runtime controllers | Runs a gain schedule: interpolates the gains as the variable you measure moves, or for an MPC switches to the nearest design |
| [`ScheduleResult`](inc/damp/controllers/scheduled_types.hpp#L97) | block | Design-time synthesis (not PWM-rate) | Holds a table of designs over one scheduling variable, from design::schedule: the grid points, a design at each, and whether every one succeeded |
| [`schroeder_multi_sine`](inc/damp/identification/excitation/multi_sine.hpp#L253) | function | Identification on target | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| [`ScurveResult`](inc/damp/trajectory/scurve.hpp#L64) | block | Trajectories (motion pack, opt-in) | Holds a planned S-curve move, its phases of constant jerk, for a Trajectory to play |
| [`ScurveSegment`](inc/damp/trajectory/scurve.hpp#L34) | block | Trajectories (motion pack, opt-in) | Holds one phase of an S-curve, of constant jerk, with the state at its start |
| [`SE3`](inc/damp/math/geometry.hpp#L964) | block | Scalar math, complex & frames | Names `Transform4` by its group, SE(3) |
| [`second_order_sections`](inc/damp/filters/second_order_sections.hpp#L78) | function | Filters & signal conditioning | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L142) | block | Filters & signal conditioning | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| [`SecondOrderSpec`](inc/damp/filters/iir_design.hpp#L70) | block | Filters & signal conditioning | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L611) | function | Embedded helpers (controls-adjacent utilities) | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| [`select`](inc/damp/systems/state_space.hpp#L808) | function | LTI systems (SS / TF / ZPK / discretize) | Takes the channel of a model from one input to one output, y_iy / u_iu |
| [`select_nearest`](inc/damp/kinematics/serial_arm.hpp#L905) | function | Robot kinematics (motion pack, opt-in) | Picks, of several joint sets that reach one target, the one nearest a reference |
| [`Separation`](inc/damp/design/separation.hpp#L65) | block | Design-time synthesis (not PWM-rate) | Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop |
| [`septic_rise`](inc/damp/trajectory/cam.hpp#L341) | function | Trajectories (motion pack, opt-in) | Returns a septic rise, whose acceleration and jerk are 0 at its ends (the 4-5-6-7 polynomial) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L684) | block | Scalar math, complex & frames | Holds the zero-, positive-, and negative-sequence phasors of a three-phase set |
| [`serial_arm`](inc/damp/kinematics/serial_arm.hpp#L1053) | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its Denavit–Hartenberg table |
| [`serial_arm_pose`](inc/damp/kinematics/serial_arm_pose.hpp#L392) | function | Robot kinematics (motion pack, opt-in) | Designs a filter that estimates an arm's joints from an IMU on each link |
| [`SerialArm`](inc/damp/kinematics/serial_arm.hpp#L287) | block | Robot kinematics (motion pack, opt-in) | Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints |
| [`SerialArm6`](inc/damp/kinematics/serial_arm.hpp#L885) | block | Robot kinematics (motion pack, opt-in) | Names a SerialArm with six joints, a 6R industrial arm |
| [`SerialArmPoseFilter`](inc/damp/kinematics/serial_arm_pose.hpp#L590) | block | Robot kinematics (motion pack, opt-in) | Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has |
| [`SerialArmPoseResult`](inc/damp/kinematics/serial_arm_pose.hpp#L280) | block | Robot kinematics (motion pack, opt-in) | Holds an arm-pose filter's design: the chain, the joints' noise and start, and what its options gave |
| [`SerialArmResult`](inc/damp/kinematics/serial_arm.hpp#L240) | block | Robot kinematics (motion pack, opt-in) | Holds a serial arm's checked chain, for SerialArm |
| [`series`](inc/damp/controllers/series.hpp#L196) | function | Design-time synthesis (not PWM-rate) | Designs a law whose command goes through a filter, then through the actuator's limits |
| [`series`](inc/damp/systems/state_space.hpp#L404) | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in series, sys1 first: u → sys1 → sys2 → y (+1 more overload) |
| [`Series`](inc/damp/controllers/series.hpp#L362) | block | Runtime controllers | Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them |
| [`SeriesResult`](inc/damp/controllers/series.hpp#L45) | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the filter's on its command, and the limits after the filter, checked together |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L102) | block | Embedded helpers (controls-adjacent utilities) | Converts between one axis's joint units and its drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L228) | block | Embedded helpers (controls-adjacent utilities) | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L79) | block | Embedded helpers (controls-adjacent utilities) | Holds the position, velocity, and torque setpoints of one servo drive axis |
| [`set_block`](inc/damp/matrix/core.hpp#L1941) | function | Linear algebra | Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template |
| [`set_entry`](inc/damp/design/options.hpp#L650) | block | Design-time synthesis (not PWM-rate) | An entry of an option_set, a kind: the kinds it stands for, itself, and its check, at most one option of it (+2 more overloads) |
| [`SetpointWeights`](inc/damp/design/setpoint_weights.hpp#L60) | block | Design-time synthesis (not PWM-rate) | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward |
| [`SettlingBand`](inc/damp/analysis/time_response.hpp#L481) | block | Frequency-domain analysis (host) | Sets the band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| [`sgn`](inc/damp/math/math.hpp#L564) | function | Scalar math, complex & frames | Returns the sign of val as an int: −1, 0, or 1 |
| [`shaper_capacity`](inc/damp/trajectory/input_shaper.hpp#L588) | function | Trajectories (motion pack, opt-in) | The longest delay of an input shaper's Law: the design's. One made at start-up has none to give the type, and does not compile |
| [`shaper_set`](inc/damp/trajectory/input_shaper.hpp#L456) | function | Trajectories (motion pack, opt-in) | The impulses of the design r: nullopt for a failed one, or one whose longest delay is past max_delay |
| [`ShaperSet`](inc/damp/trajectory/input_shaper.hpp#L448) | block | Trajectories (motion pack, opt-in) | An InputShaper's impulses: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. None, in a shaper without a design |
| [`sigma`](inc/damp/analysis/frequency.hpp#L871) | function | Frequency-domain analysis (host) | Computes the singular values of a state-space model's response over a grid, MIMO or SISO (+1 more overload) |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1281) | function | Simulation / SIL harness (host) | Plot singular-value frequency response (log frequency, dB) |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L814) | block | Frequency-domain analysis (host) | Holds the singular values of G(jω) at one frequency |
| [`SigmaPoints`](inc/damp/estimation/ukf.hpp#L81) | block | Observers & estimators | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L828) | block | Frequency-domain analysis (host) | Holds a model's singular values over a grid, and finds the peak of the largest |
| [`Signal`](inc/damp/simulation/recorder.hpp#L62) | block | Simulation / SIL harness (host) | Holds a signal recorded from inside a tick: a value each time the tick wrote it |
| [`SignalNames`](inc/damp/simulation/recorder.hpp#L121) | block | Simulation / SIL harness (host) | Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L379) | block | Embedded helpers (controls-adjacent utilities) | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalSource`](inc/damp/concepts.hpp#L265) | concept | Core, configuration & backend vocabulary | Generates a signal on its own clock: u = step() each tick, finished when done() |
| [`SIMC`](inc/damp/design/pid_design.hpp#L165) | block | Design-time synthesis (not PWM-rate) | Tunes a PID on an FOPDT model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L |
| [`similarity_transform`](inc/damp/systems/realization.hpp#L457) | function | LTI systems (SS / TF / ZPK / discretize) | Changes a model's state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| [`simulate`](inc/damp/simulation/simulate.hpp#L581) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that acts at every solver step |
| [`simulate_cached_zoh`](inc/damp/simulation/cached_zoh.hpp#L172) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps (+1 more overload) |
| [`simulate_cached_zoh_multirate`](inc/damp/simulation/cached_zoh.hpp#L257) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step |
| [`simulate_discrete`](inc/damp/simulation/simulate.hpp#L950) | function | Simulation / SIL harness (host) | Simulates a discrete LTI plant under a law that acts once per step |
| [`simulate_discrete_nonlinear`](inc/damp/simulation/simulate.hpp#L899) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant that is discrete as written, x[k+1] = f(k, x[k], u[k]), under a law |
| [`simulate_lti`](inc/damp/simulation/simulate.hpp#L768) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a law that acts at every solver step |
| [`simulate_lti_siso`](inc/damp/simulation/simulate.hpp#L838) | function | Simulation / SIL harness (host) | Simulates a continuous SISO LTI plant under a SISO law that ticks every Ts, with a constant reference |
| [`simulate_multirate`](inc/damp/simulation/multirate.hpp#L128) | function | Simulation / SIL harness (host) | Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it |
| [`simulate_piecewise_lti`](inc/damp/simulation/hybrid.hpp#L274) | function | Simulation / SIL harness (host) | Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them |
| [`simulate_sampled`](inc/damp/simulation/simulate.hpp#L673) | function | Simulation / SIL harness (host) | Simulates a continuous plant under a law that ticks every Ts, its command held between ticks |
| [`simulate_state_feedback`](inc/damp/simulation/simulate.hpp#L712) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that reads the whole state |
| [`simulate_two_rate`](inc/damp/simulation/multirate.hpp#L223) | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference |
| [`simulate_two_rate_lti`](inc/damp/simulation/multirate.hpp#L250) | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous LTI plant |
| [`SimulationPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L384) | block | Simulation / SIL harness (host) | What plot_simulation names and draws beside the runs' own traces |
| [`SimulationResult`](inc/damp/simulation/simulate.hpp#L414) | block | Simulation / SIL harness (host) | Holds a closed-loop simulation's run: its times, states, outputs, and inputs, and what each tick read and returned |
| [`sin`](inc/damp/matrix/functions.hpp#L1386) | function | Linear algebra | Computes the matrix sine sin(A) by scaling and the double-angle formulas |
| [`sin`](inc/damp/math/math.hpp#L234) | function | Scalar math, complex & frames | Returns the sine of an angle x in radians |
| [`sincos`](inc/damp/matrix/functions.hpp#L1368) | function | Linear algebra | Computes sin(A) and cos(A) together, for about the cost of one |
| [`SinCos`](inc/damp/math/math.hpp#L273) | block | Scalar math, complex & frames | Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos` |
| [`sincos`](inc/damp/math/math.hpp#L292) | function | Scalar math, complex & frames | Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call |
| [`sincos_turns`](inc/damp/math/math.hpp#L319) | function | Scalar math, complex & frames | Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos` (+1 more overload) |
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L69) | block | Embedded helpers (controls-adjacent utilities) | Holds the gain and offset trims of a sine and cosine channel pair |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L82) | block | Embedded helpers (controls-adjacent utilities) | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| [`SinglePhase`](inc/damp/filters/pll.hpp#L135) | block | Filters & signal conditioning | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L766) | block | Filters & signal conditioning | Locks to the phase and the frequency of a single-phase signal |
| [`singular_values`](inc/damp/matrix/svd.hpp#L570) | function | Linear algebra | Computes the singular values of a matrix, without the singular vectors U and V |
| [`SingularValuesResult`](inc/damp/matrix/svd.hpp#L99) | block | Linear algebra | Holds the singular values of a matrix, without U and V |
| [`sinh`](inc/damp/matrix/functions.hpp#L1424) | function | Linear algebra | Computes the matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`SISOController`](inc/damp/concepts.hpp#L92) | concept | Core, configuration & backend vocabulary | Computes a scalar command from a reference and a reading, at a fixed rate: u = step(r, y) |
| [`SISOLaw`](inc/damp/concepts.hpp#L166) | concept | Core, configuration & backend vocabulary | Meets the whole SISO runtime contract: a SISOController that reads its limits, tracks, reports its command, and says whether it runs |
| [`SISOModel`](inc/damp/systems/state_space.hpp#L244) | concept | LTI systems (SS / TF / ZPK / discretize) | Takes a `StateSpace` of one input and one output, of any order and scalar |
| [`SISOTracking`](inc/damp/concepts.hpp#L129) | concept | Core, configuration & backend vocabulary | Hands a SISO law over without a bump: track(u, r, y) runs in place of step(r, y) while another source drives the plant, u the input it applies |
| [`six_step_duty_cycles`](inc/damp/motor/modulation.hpp#L470) | function | Motor control pack (if present) | Classical six-step (full-wave) duty pattern from the αβ angle |
| [`six_step_fundamental_voltage`](inc/damp/motor/modulation.hpp#L144) | function | Motor control pack (if present) | Six-step (square-wave) fundamental peak phase voltage |
| [`SlackWeight`](inc/damp/controllers/mpc_types.hpp#L211) | block | Runtime controllers | Prices the violation of an MPC's soft limits against the rest of its cost |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L236) | block | Embedded helpers (controls-adjacent utilities) | Limits how fast a value may follow its target |
| [`smc`](inc/damp/controllers/smc.hpp#L205) | function | Design-time synthesis (not PWM-rate) | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts (+1 more overload) |
| [`SMCController`](inc/damp/controllers/smc.hpp#L304) | block | Runtime controllers | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L57) | block | Runtime controllers | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L82) | block | Design-time synthesis (not PWM-rate) | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L352) | function | Design-time synthesis (not PWM-rate) | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+2 more overloads) |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L469) | block | Runtime controllers | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L116) | block | Design-time synthesis (not PWM-rate) | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| [`smooth_sign`](inc/damp/math/math.hpp#L610) | function | Scalar math, complex & frames | Returns a smoothed sign of x: an odd quintic through ±width, exactly ±1 outside it |
| [`SmoothingResult`](inc/damp/simulation/smoother.hpp#L39) | block | Simulation / SIL harness (host) | Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them |
| [`SnapLimit`](inc/damp/trajectory/move_limits.hpp#L98) | block | Trajectories (motion pack, opt-in) | Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps |
| [`SnapLimitedResult`](inc/damp/trajectory/scurve.hpp#L154) | block | Trajectories (motion pack, opt-in) | Holds a planned snap-limited S-curve, its phases of constant snap, for a Trajectory to play |
| [`SnapSegment`](inc/damp/trajectory/scurve.hpp#L115) | block | Trajectories (motion pack, opt-in) | Holds one phase of a snap-limited S-curve, of constant snap, with the state at its start |
| [`SO3`](inc/damp/math/geometry.hpp#L979) | block | Scalar math, complex & frames | Names `DCM` by its group, SO(3) |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L122) | function | Embedded helpers (controls-adjacent utilities) | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| [`Softness`](inc/damp/design/state_limits.hpp#L76) | block | Design-time synthesis (not PWM-rate) | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| [`sogi`](inc/damp/filters/sogi.hpp#L137) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`SOGI`](inc/damp/filters/sogi.hpp#L446) | block | Filters & signal conditioning | Filters a sine, and gives the same sine a quarter period behind, at a frequency you set on each tick |
| [`sogi_fll`](inc/damp/filters/sogi.hpp#L690) | function | Filters & signal conditioning | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess (+1 more overload) |
| [`SOGIFLL`](inc/damp/filters/sogi.hpp#L751) | block | Filters & signal conditioning | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| [`SOGIFLLResult`](inc/damp/filters/sogi.hpp#L549) | block | Filters & signal conditioning | Holds the design of a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| [`SOGIFLLSpec`](inc/damp/filters/sogi.hpp#L502) | block | Filters & signal conditioning | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| [`SOGISpec`](inc/damp/filters/sogi.hpp#L96) | block | Filters & signal conditioning | Sets a generalized integrator's center frequency and damping gain |
| [`Solution`](inc/damp/kinematics/solution.hpp#L42) | block | Robot kinematics (motion pack, opt-in) | Holds the answer of a kinematic solve, true where its status is ok |
| [`SolutionStatus`](inc/damp/kinematics/solution.hpp#L28) | enum | Robot kinematics (motion pack, opt-in) | Names how a kinematic solve ended |
| [`solve`](inc/damp/matrix/solve.hpp#L639) | function | Linear algebra | Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise (+2 more overloads) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L428) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program whose marked variables must be integers |
| [`solve_qp`](inc/damp/design/qp.hpp#L132) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program under inequality constraints (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L270) | function | Design-time synthesis (not PWM-rate) | Solves a convex quadratic program to a set tolerance by ADMM |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L345) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program by an interior-point method |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L148) | block | Simulation / SIL harness (host) | Holds an ODE solve's times and states, and whether it reached the end of its span |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L87) | block | Linear algebra | Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time |
| [`spec_set`](inc/damp/design/options.hpp#L1411) | block | Design-time synthesis (not PWM-rate) | The kinds a design takes in its spec's slot, the argument after the plant (and Ts), each design's list in one place (`using fn_spec = spec_set<…>;`): check<Spec>() refuses, at compile time, an argument of no listed kind there, bare braces (Unspelled) included |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L163) | function | Observers & estimators | Returns the specific force that an accelerometer at rest reads in an orientation |
| [`SphericalWristGeometry`](inc/damp/kinematics/serial_arm.hpp#L189) | block | Robot kinematics (motion pack, opt-in) | Describes the links of a 6R elbow arm with a spherical wrist, for design::arm_spherical_wrist |
| [`SplineResult`](inc/damp/trajectory/spline.hpp#L39) | block | Trajectories (motion pack, opt-in) | Holds a planned spline, its knots and the coefficients of each segment, for a Trajectory to play |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L401) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| [`SplitReal`](inc/damp/math/split_real.hpp#L61) | block | Scalar math, complex & frames | Holds a real number as an exact integer part and a floating-point remainder |
| [`sqrt`](inc/damp/matrix/functions.hpp#L1013) | function | Linear algebra | Computes the principal square root of a matrix, the X with X·X = A, by the real Schur method |
| [`sqrt`](inc/damp/math/complex.hpp#L359) | function | Scalar math, complex & frames | Returns the principal square root of z, the root whose real part is at least 0 (+1 more overload) |
| [`sqrtm`](inc/damp/matlab.hpp#L798) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L128) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| [`ss`](inc/damp/matlab.hpp#L134) | function | MATLAB®-style aliases (host) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L619) | function | MATLAB®-style aliases (host) | Returns the model in the state z = T·x (MATLAB®'s ss2ss(sys, T)) |
| [`ss2tf`](inc/damp/matlab.hpp#L291) | function | MATLAB®-style aliases (host) | Converts a SISO state-space model to a transfer function, as `damp::to_transfer_function` does |
| [`ss2zpk`](inc/damp/matlab.hpp#L280) | function | MATLAB®-style aliases (host) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L795) | function | LTI systems (SS / TF / ZPK / discretize) | Makes a static gain y = k·u, with no states |
| [`ssbal`](inc/damp/matlab.hpp#L574) | function | MATLAB®-style aliases (host) | Balances [A B; C 0] by a diagonal scaling of the state (MATLAB®'s ssbal) |
| [`SSFeed`](inc/damp/systems/state_space.hpp#L784) | block | LTI systems (SS / TF / ZPK / discretize) | Weighs one output in a mix, k · y_iy |
| [`stability_margin`](inc/damp/design/stability.hpp#L776) | function | Design-time synthesis (not PWM-rate) | Returns the distance from a model's poles to its stability boundary, positive inside |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L751) | block | LTI systems (SS / TF / ZPK / discretize) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`Standard`](inc/damp/design/pid_design.hpp#L130) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| [`StartBoundary`](inc/damp/trajectory/trajectory_design.hpp#L50) | block | Trajectories (motion pack, opt-in) | Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L314) | function | Design-time synthesis (not PWM-rate) | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L189) | function | Design-time synthesis (not PWM-rate) | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| [`state_variable_filter`](inc/damp/identification/state_variable_filter.hpp#L198) | function | Identification on target | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts (+1 more overload) |
| [`StateDerivative`](inc/damp/design/trim.hpp#L116) | block | Design-time synthesis (not PWM-rate) | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| [`StateEstimator`](inc/damp/concepts.hpp#L252) | concept | Core, configuration & backend vocabulary | Estimates a plant's state, one call per tick: x̂ = step(y, u) |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L265) | block | Runtime controllers | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L317) | block | Design-time synthesis (not PWM-rate) | The limits of an LQ law as its design's result holds them: on its command, on the command's rate, on its integrators' share of it, on the reference of one state, and on its disturbance estimate |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L741) | block | Design-time synthesis (not PWM-rate) | Holds a state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L677) | block | Design-time synthesis (not PWM-rate) | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L90) | block | Design-time synthesis (not PWM-rate) | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateIndex`](inc/damp/analysis/run_metrics.hpp#L29) | block | Frequency-domain analysis (host) | Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}` |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L226) | block | Design-time synthesis (not PWM-rate) | Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law |
| [`StateScaling`](inc/damp/systems/realization.hpp#L45) | block | LTI systems (SS / TF / ZPK / discretize) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L183) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete |
| [`StateSpaceModel`](inc/damp/systems/state_space.hpp#L240) | concept | LTI systems (SS / TF / ZPK / discretize) | Takes any `StateSpace`, whatever its sizes and scalar: what the functions on a linear model take |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L61) | block | Design-time synthesis (not PWM-rate) | Holds a designed state-space model and the status of its design |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L689) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L138) | block | LTI systems (SS / TF / ZPK / discretize) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`StateVariableFilter`](inc/damp/identification/state_variable_filter.hpp#L308) | block | Identification on target | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| [`StateVariableFilterResult`](inc/damp/identification/state_variable_filter.hpp#L105) | block | Identification on target | Holds the design of a state-variable filter: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| [`StateVariableFilterSpec`](inc/damp/identification/state_variable_filter.hpp#L84) | block | Identification on target | Sets a state-variable filter by its cutoff, the frequency of its triple pole |
| [`steady_state_vdq`](inc/damp/motor/spm.hpp#L79) | function | Motor control pack (if present) | Steady-state Vdq (rotor frame) |
| [`steady_state_voltage_magnitude`](inc/damp/motor/spm.hpp#L92) | function | Motor control pack (if present) | \|Vdq\| at a steady-state operating point |
| [`steer_map`](inc/damp/toolbox/io.hpp#L413) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L175) | function | Embedded helpers (controls-adjacent utilities) | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| [`step`](inc/damp/analysis/time_response.hpp#L198) | function | Frequency-domain analysis (host) | Computes the step response of a state-space model, a unit step on each input in turn (+1 more overload) |
| [`step`](inc/damp/identification/excitation/step.hpp#L132) | function | Identification on target | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| [`Step`](inc/damp/identification/excitation/step.hpp#L157) | block | Identification on target | Generates a single step of a command, held for a set time or until the plant's output settles |
| [`step_info`](inc/damp/analysis/run_metrics.hpp#L160) | function | Frequency-domain analysis (host) | Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start (+2 more overloads) |
| [`step_train`](inc/damp/identification/excitation/step_train.hpp#L108) | function | Identification on target | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L492) | block | Frequency-domain analysis (host) | Holds the numbers of a step response: rise time, overshoot, settling time, and peak |
| [`stepinfo`](inc/damp/matlab.hpp#L1533) | function | MATLAB®-style aliases (host) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| [`stepped_sine`](inc/damp/identification/excitation/stepped_sine.hpp#L190) | function | Identification on target | Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts |
| [`SteppedSine`](inc/damp/identification/excitation/stepped_sine.hpp#L226) | block | Identification on target | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| [`SteppedSineResult`](inc/damp/identification/excitation/stepped_sine.hpp#L131) | block | Identification on target | Holds the design of a stepped sine: its spec, the samples it runs at each frequency, its period, and whether and why it failed |
| [`SteppedSineSpec`](inc/damp/identification/excitation/stepped_sine.hpp#L41) | block | Identification on target | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L979) | function | Simulation / SIL harness (host) | Plot a step response, one trace per input/output pair |
| [`StepResult`](inc/damp/identification/excitation/step.hpp#L78) | block | Identification on target | Holds the design of a step: its spec, its period, and whether and why it failed |
| [`StepSpec`](inc/damp/identification/excitation/step.hpp#L39) | block | Identification on target | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| [`StepTrain`](inc/damp/identification/excitation/step_train.hpp#L132) | block | Identification on target | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| [`StepTrainResult`](inc/damp/identification/excitation/step_train.hpp#L65) | block | Identification on target | Holds the design of a step train: its spec, its period, and whether and why it failed |
| [`StepTrainSpec`](inc/damp/identification/excitation/step_train.hpp#L32) | block | Identification on target | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| [`stewart`](inc/damp/kinematics/stewart.hpp#L413) | function | Robot kinematics (motion pack, opt-in) | Designs the platform from its anchors |
| [`stewart_symmetric`](inc/damp/kinematics/stewart.hpp#L483) | function | Robot kinematics (motion pack, opt-in) | Designs the symmetric platform from two radii and two half-angles |
| [`StewartGeometry`](inc/damp/kinematics/stewart.hpp#L44) | block | Robot kinematics (motion pack, opt-in) | Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits |
| [`StewartPlatform`](inc/damp/kinematics/stewart.hpp#L175) | block | Robot kinematics (motion pack, opt-in) | Maps a Stewart platform's pose to its six leg lengths, and back |
| [`StewartResult`](inc/damp/kinematics/stewart.hpp#L131) | block | Robot kinematics (motion pack, opt-in) | Holds a checked Stewart platform, for StewartPlatform |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L94) | block | Embedded helpers (controls-adjacent utilities) | Accumulates elapsed time and reports the total since the last reset |
| [`stribeck_force`](inc/damp/systems/friction.hpp#L109) | function | LTI systems (SS / TF / ZPK / discretize) | Returns the steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| [`stribeck_level`](inc/damp/systems/friction.hpp#L94) | function | LTI systems (SS / TF / ZPK / discretize) | Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed v |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L232) | function | Design-time synthesis (not PWM-rate) | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+3 more overloads) |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L363) | block | Runtime controllers | Runs a super-twisting controller, a sliding mode with a continuous command |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L57) | block | Runtime controllers | Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L108) | block | Design-time synthesis (not PWM-rate) | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L87) | block | Runtime controllers | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`subtract`](inc/damp/systems/state_space.hpp#L693) | function | LTI systems (SS / TF / ZPK / discretize) | Subtracts one model's output from another's, one input to both: y = y₁ − y₂ (+1 more overload) |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L689) | function | Design-time synthesis (not PWM-rate) | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| [`Sum`](inc/damp/controllers/sum.hpp#L589) | block | Runtime controllers | Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L531) | function | Frequency-domain analysis (host) | Reads a loop's margins, bandwidth, and peak sensitivity off a loop_response() result |
| [`SumResult`](inc/damp/controllers/sum.hpp#L132) | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the designs of the terms added to its command, and the limits on the sum, checked together |
| [`svd`](inc/damp/matrix/svd.hpp#L606) | function | Linear algebra | Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi |
| [`svd`](inc/damp/matlab.hpp#L734) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the singular value decomposition |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L75) | block | Linear algebra | Holds a full singular value decomposition A = U·Σ·Vᴴ |
| [`svm_duty_cycles`](inc/damp/motor/modulation.hpp#L447) | function | Motor control pack (if present) | Space-vector PWM duty cycles from an αβ voltage command |
| [`SvmDuties`](inc/damp/motor/modulation.hpp#L101) | block | Motor control pack (if present) | Holds what a duty map returns: the half-bridge duties and an over-modulation flag |
| [`svpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L198) | function | Motor control pack (if present) | Min-max zero-sequence injection for space-vector PWM |
| [`Sweep`](inc/damp/simulation/sweep.hpp#L136) | block | Simulation / SIL harness (host) | Holds the measures of each case of a sweep, named as the cases are |
| [`sweep`](inc/damp/simulation/sweep.hpp#L167) | function | Simulation / SIL harness (host) | Runs run on every case and keeps what it returns, named |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L99) | block | Runtime controllers | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| [`SwitchHysteresis`](inc/damp/controllers/scheduled_types.hpp#L46) | block | Runtime controllers | Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L32) | enum | Runtime controllers | Names the law of a `SwitchedController` that drives the plant |
| [`symmetric_eigen`](inc/damp/matrix/eigen.hpp#L1783) | function | Linear algebra | Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| [`symmetric_eigenvalues`](inc/damp/matrix/eigen.hpp#L1801) | function | Linear algebra | Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| [`symmetric_product`](inc/damp/matrix/core.hpp#L1669) | function | Linear algebra | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L711) | function | Scalar math, complex & frames | Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue) |
| [`SymmetricEigenResult`](inc/damp/matrix/eigen.hpp#L1573) | block | Linear algebra | Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ |
| [`SymmetricEigenvaluesResult`](inc/damp/matrix/eigen.hpp#L1595) | block | Linear algebra | Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| [`SymmetricStewartGeometry`](inc/damp/kinematics/stewart.hpp#L113) | block | Robot kinematics (motion pack, opt-in) | Describes the common symmetric hexagonal rig, for design::stewart_symmetric |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L321) | block | Simulation / SIL harness (host) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`synthetic_arm_imus`](inc/damp/kinematics/serial_arm_pose.hpp#L1339) | function | Robot kinematics (motion pack, opt-in) | Returns the IMU samples of every link of an arm from three successive joint vectors, for a SIL |
| [`synthetic_link_imu`](inc/damp/kinematics/serial_arm_pose.hpp#L1305) | function | Robot kinematics (motion pack, opt-in) | Returns an IMU's sample from three successive world poses of it, for a SIL |
| [`tan`](inc/damp/math/math.hpp#L335) | function | Scalar math, complex & frames | Returns the tangent of an angle x in radians |
| [`TargetPoint`](inc/damp/design/model_inverse.hpp#L878) | block | Design-time synthesis (not PWM-rate) | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| [`TaskAxes`](inc/damp/kinematics/serial_arm.hpp#L203) | block | Robot kinematics (motion pack, opt-in) | Selects which of the target pose's six coordinates an inverse controls: the position, and the rotation about each axis |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L646) | block | Runtime controllers | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| [`tf`](inc/damp/matlab.hpp#L98) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | function | MATLAB®-style aliases (host) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L514) | block | Embedded helpers (controls-adjacent utilities) | Toggles its output on each rising edge of its input (a T flip-flop) |
| [`the`](inc/damp/design/options.hpp#L283) | function | Design-time synthesis (not PWM-rate) | The option of the kind Kind among opts, which hold one: for code inside an `if constexpr` that tested it is there |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L230) | block | Embedded helpers (controls-adjacent utilities) | Converts the measured resistance of an NTC thermistor to a temperature |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L103) | function | Embedded helpers (controls-adjacent utilities) | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| [`ThermistorPoint`](inc/damp/toolbox/thermistor.hpp#L122) | block | Embedded helpers (controls-adjacent utilities) | Holds a measured point of a thermistor: its resistance at a temperature |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L52) | block | Embedded helpers (controls-adjacent utilities) | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| [`thipwm_zero_sequence`](inc/damp/motor/modulation.hpp#L227) | function | Motor control pack (if present) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| [`thiran`](inc/damp/matlab.hpp#L663) | function | MATLAB®-style aliases (host) | Returns a fractional-delay all-pass of order N for a delay tau at Ts (MATLAB®'s thiran) |
| [`ThreePhase`](inc/damp/filters/pll.hpp#L105) | block | Filters & signal conditioning | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L887) | block | Filters & signal conditioning | Locks to the phase and the frequency of a balanced three-phase signal |
| [`Through`](inc/damp/controllers/per_channel.hpp#L39) | block | Runtime controllers | Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel` |
| [`TickJitter`](inc/damp/simulation/sampled_options.hpp#L88) | block | Simulation / SIL harness (host) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L132) | block | Embedded helpers (controls-adjacent utilities) | Expires once a duration of time has elapsed |
| [`Timeout`](inc/damp/identification/relay_autotune.hpp#L200) | block | Identification on target | Sets the maximum duration a relay-feedback experiment may run before failing |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L80) | block | Frequency-domain analysis (host) | Holds a MIMO model's response on a time grid, one input at a time |
| [`times`](inc/damp/matlab.hpp#L700) | function | MATLAB®-style aliases (host) | MATLAB® spelling of the entry-wise product, damp::hadamard |
| [`Times`](inc/damp/trajectory/trajectory_design.hpp#L114) | block | Trajectories (motion pack, opt-in) | Sets when a move passes each of its Waypoints and arrives at its end, in place of limits |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L756) | function | Linear algebra | Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone |
| [`TimeUnit`](inc/damp/simulation/plot_plotly.hpp#L378) | enum | Simulation / SIL harness (host) | Picks the unit of a figure's time axis |
| [`TimeWindow`](inc/damp/simulation/plot_plotly.hpp#L372) | block | Simulation / SIL harness (host) | Draws a part of a run, from .start to .end: a zoom, as a figure of its own beside the whole run's |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L218) | function | Filters & signal conditioning | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L264) | function | Simulation / SIL harness (host) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L239) | function | Simulation / SIL harness (host) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L806) | function | LTI systems (SS / TF / ZPK / discretize) | Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L466) | function | LTI systems (SS / TF / ZPK / discretize) | Factors a SISO transfer function into its zeros, poles, and gain (+1 more overload) |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L269) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L329) | block | Embedded helpers (controls-adjacent utilities) | Flips its output on each rising edge of the input (a T flip-flop) |
| [`Tolerance`](inc/damp/simulation/sweep.hpp#L59) | block | Simulation / SIL harness (host) | Varies a parameter of a plant about its nominal value, its ends relative to it |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L240) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| [`Tone`](inc/damp/identification/excitation/multi_sine.hpp#L29) | block | Identification on target | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| [`ToolAim`](inc/damp/kinematics/pose.hpp#L128) | block | Robot kinematics (motion pack, opt-in) | Holds where the end of a tool is to be and which way the tool points, with its turn about that direction left free |
| [`ToolPath`](inc/damp/trajectory/joint_path.hpp#L117) | block | Trajectories (motion pack, opt-in) | Gives the points of a curve in space with a tool perpendicular to it, for a path planner: a weld, a bead of glue, or a cut |
| [`topp`](inc/damp/trajectory/topp.hpp#L376) | function | Trajectories (motion pack, opt-in) | Designs the move, with every point of it at some joint's velocity or acceleration limit |
| [`TOPPResult`](inc/damp/trajectory/topp.hpp#L41) | block | Trajectories (motion pack, opt-in) | Holds the least-time move along a path, for Trajectory to play |
| [`torque`](inc/damp/motor/spm.hpp#L101) | function | Motor control pack (if present) | Returns the electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| [`torque_constant_from_flux`](inc/damp/motor/spm.hpp#L29) | function | Motor control pack (if present) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| [`torque_constant_from_Kv`](inc/damp/motor/spm.hpp#L46) | function | Motor control pack (if present) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| [`torque_speed_envelope`](inc/damp/motor/spm.hpp#L198) | function | Motor control pack (if present) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| [`TorqueSpeedPoint`](inc/damp/motor/spm.hpp#L147) | block | Motor control pack (if present) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L298) | block | Embedded helpers (controls-adjacent utilities) | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |
| [`TrackedOutputs`](inc/damp/design/tracked_outputs.hpp#L76) | block | Design-time synthesis (not PWM-rate) | Makes a controller follow a reference y_ref without integral action, or picks which outputs follow it (+1 more overload) |
| [`trajectory`](inc/damp/trajectory/trajectory_design.hpp#L231) | function | Trajectories (motion pack, opt-in) | Designs a move from one state to another, under limits in the least time, or in a time that you give (+1 more overload) |
| [`Trajectory`](inc/damp/trajectory/trajectory_player.hpp#L135) | block | Trajectories (motion pack, opt-in) | Plays a planned move on a clock, one commanded state per tick |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L48) | block | Trajectories (motion pack, opt-in) | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L154) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L36) | block | Design-time synthesis (not PWM-rate) | Holds a designed transfer function and the status of its design |
| [`transform`](inc/damp/matrix/core.hpp#L1823) | function | Linear algebra | Applies `f` to every entry, B(i, j) = f(A(i, j)), as `std::transform` does to a range |
| [`Transform4`](inc/damp/math/geometry.hpp#L854) | block | Scalar math, complex & frames | Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix |
| [`Translation3`](inc/damp/kinematics/pose.hpp#L32) | block | Robot kinematics (motion pack, opt-in) | Holds a translation in space, a Vec3 with names of its own |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L449) | function | LTI systems (SS / TF / ZPK / discretize) | Finds the finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L56) | block | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model and their count |
| [`TransposeView`](inc/damp/matrix/views.hpp#L495) | block | Linear algebra | Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()` |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L692) | block | Simulation / SIL harness (host) | Trapezoidal (Tustin) integrator |
| [`TrapezoidalResult`](inc/damp/trajectory/trapezoidal.hpp#L54) | block | Trajectories (motion pack, opt-in) | Holds a planned trapezoidal move, its phases of constant acceleration, for a Trajectory to play |
| [`TrapezoidalSegment`](inc/damp/trajectory/trapezoidal.hpp#L31) | block | Trajectories (motion pack, opt-in) | Holds one phase of a trapezoidal move, of constant acceleration, with the state at its start |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L567) | block | Simulation / SIL harness (host) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`trim`](inc/damp/design/trim.hpp#L244) | function | Design-time synthesis (not PWM-rate) | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| [`TrimResult`](inc/damp/design/trim_types.hpp#L23) | block | Design-time synthesis (not PWM-rate) | Holds what `design::trim` found: the operating point it reached, its iteration count, and its status |
| [`TurnPhase`](inc/damp/math/turns.hpp#L150) | block | Scalar math, complex & frames | Holds an angle on one turn as a uint32 count of 2⁻³² turn, which wraps by overflow |
| [`TurnStep`](inc/damp/math/turns.hpp#L74) | block | Scalar math, complex & frames | Holds an angle increment as an integer count of 2⁻³² turn, the step `TurnPhase` and `MultiTurn` take |
| [`two_norm`](inc/damp/matrix/functions.hpp#L131) | function | Linear algebra | Computes the spectral norm ‖A‖₂ = σₘₐₓ(A) of a square matrix, its largest gain |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L125) | function | Embedded helpers (controls-adjacent utilities) | Builds the AffineCal that passes through two `(raw, engineering)` points |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L97) | block | Simulation / SIL harness (host) | Holds a two-rate run: a SimulationResult, its ticks the base ticks, and the outer law's reference at each sample |
| [`TwoSidedRows`](inc/damp/design/qp_types.hpp#L189) | block | Design-time synthesis (not PWM-rate) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| [`tzero`](inc/damp/matlab.hpp#L652) | function | MATLAB®-style aliases (host) | Finds the finite invariant zeros of a model with any number of inputs and outputs (MATLAB®'s tzero(sys)) |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L93) | block | Design-time synthesis (not PWM-rate) | Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K` |
| [`unbounded_bound`](inc/damp/design/qp_types.hpp#L95) | function | Design-time synthesis (not PWM-rate) | Returns the sentinel to write in a bound vector where a row has no limit |
| [`undiscretize`](inc/damp/systems/discretization.hpp#L690) | function | LTI systems (SS / TF / ZPK / discretize) | Converts a discrete model back to the continuous one it samples |
| [`UnlistedPick`](inc/damp/design/options.hpp#L1243) | block | Design-time synthesis (not PWM-rate) | A type carried as a value, so that a fold over a call's options can pick the first of no kind of Set (unlisted_t) |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L261) | block | Observers & estimators | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| [`Unset`](inc/damp/design/options.hpp#L216) | block | Design-time synthesis (not PWM-rate) | Stands for the type of a field left out, in an option or a cost whose template parameters are its fields' types |
| [`Unspelled`](inc/damp/design/options.hpp#L1371) | block | Design-time synthesis (not PWM-rate) | What a spec's slot holds when the call gives it bare braces: a type of no kind, the slot's default, which spec_set refuses with the slot's message |
| [`unwrap_phase`](inc/damp/analysis/frequency.hpp#L168) | function | Frequency-domain analysis (host) | Unwraps phase samples in degrees, removing the jumps of 360° at ±180° |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L143) | block | Linear algebra | Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)` |
| [`upsample`](inc/damp/systems/discretization.hpp#L744) | function | LTI systems (SS / TF / ZPK / discretize) | Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L |
| [`upsample`](inc/damp/matlab.hpp#L555) | function | MATLAB®-style aliases (host) | Upsamples a discrete model, sys(z) → sys(zᴸ) at Ts / L (MATLAB®'s upsample) |
| [`vcat`](inc/damp/matrix/concat.hpp#L243) | function | Linear algebra | Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B] |
| [`VelocityLimit`](inc/damp/trajectory/move_limits.hpp#L31) | block | Trajectories (motion pack, opt-in) | Limits the velocity of a move, \|v\| ≤ max |
| [`voltage_circle_radius`](inc/damp/motor/foc.hpp#L105) | function | Motor control pack (if present) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |
| [`WarmStartActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L130) | block | Runtime controllers | Solves an MPC's or an MHE's QP by the active-set method, starting from the last tick's answer. It is their default (+1 more overload) |
| [`WaypointMoveResult`](inc/damp/trajectory/waypoint_move.hpp#L83) | block | Trajectories (motion pack, opt-in) | Holds a move through waypoints under limits, for a Trajectory to play |
| [`WaypointPhase`](inc/damp/trajectory/waypoint_move.hpp#L57) | block | Trajectories (motion pack, opt-in) | Holds one phase of a move through waypoints, of constant jerk on every axis, with the state at its start |
| [`Waypoints`](inc/damp/trajectory/trajectory_design.hpp#L91) | block | Trajectories (motion pack, opt-in) | Lists the points that a move goes through between its two ends |
| [`with_schroeder_phases`](inc/damp/identification/excitation/multi_sine.hpp#L208) | function | Identification on target | Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule |
| [`WithMargins`](inc/damp/design/margins.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Holds a design's result and the margins its Require checked, `margins`: what a design given a Require returns |
| [`WithSeparation`](inc/damp/design/separation.hpp#L79) | block | Design-time synthesis (not PWM-rate) | Holds a cascade's result and the bandwidths its Separation checked: what `design::cascade` returns with one |
| [`wrap`](inc/damp/math/math.hpp#L749) | function | Scalar math, complex & frames | Folds x into the half-open interval [min, max), whose width max − min is the period |
| [`wrap_pi`](inc/damp/math/math.hpp#L796) | function | Scalar math, complex & frames | Folds an angle into [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L814) | function | Scalar math, complex & frames | Folds an angle into [0, 2π) |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L69) | function | Embedded helpers (controls-adjacent utilities) | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |
| [`write_csv`](inc/damp/simulation/trace_export.hpp#L155) | function | Simulation / SIL harness (host) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L197) | function | Simulation / SIL harness (host) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_npy`](inc/damp/simulation/trace_export.hpp#L187) | function | Simulation / SIL harness (host) | Writes a run as one float64 array of a row per sample and a column per signal, write_csv's columns without their names |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L37) | function | Simulation / SIL harness (host) | Writes a float64 array, in C order, as a .npy file |
| [`write_report`](inc/damp/analysis/design_report.hpp#L1138) | function | Frequency-domain analysis (host) | Writes one law's design report: what was designed, its deployed values, its checksum, and checks of the result made here rather than read from it |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L796) | block | Simulation / SIL harness (host) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L776) | block | Simulation / SIL harness (host) | One series for a planar (x, y) scatter / path plot |
| [`Zero`](inc/damp/trajectory/trajectory_design.hpp#L29) | block | Trajectories (motion pack, opt-in) | Stands for 0 on every axis, however many a move has: the type of kZero |
| [`zero_sequence`](inc/damp/math/transforms.hpp#L279) | function | Scalar math, complex & frames | Returns the zero-sequence (common-mode) part of a three-phase set |
| [`zp2sos`](inc/damp/matlab.hpp#L271) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| [`ZPK`](inc/damp/systems/zpk.hpp#L193) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ) |
| [`zpk`](inc/damp/matlab.hpp#L157) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | function | MATLAB®-style aliases (host) | MATLAB® short alias for ZPK::to_transfer_function |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L429) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged |
| [`ZV`](inc/damp/trajectory/input_shaper.hpp#L46) | block | Trajectories (motion pack, opt-in) | Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency |
| [`ZVD`](inc/damp/trajectory/input_shaper.hpp#L55) | block | Trajectories (motion pack, opt-in) | Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too |
| [`ZVDD`](inc/damp/trajectory/input_shaper.hpp#L64) | block | Trajectories (motion pack, opt-in) | Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest |

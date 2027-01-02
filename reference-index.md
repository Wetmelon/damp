# Reference index

Every public name of the library, from A to Z. The reference has the same names by domain.

| Name | Kind | Domain | Description |
| --- | --- | --- | --- |
| `abs` | function | Scalar math, complex & frames | Returns the magnitude \|z\| of a complex number, without overflow in the squares of the parts (+1 more overload) |
| `AccelerationLimit` | block | Trajectories (motion pack, opt-in) | Limits the acceleration of a move, \|a\| ≤ max, where it speeds up, and where it slows down unless a DecelerationLimit is there |
| `acker` | function | MATLAB®-style aliases (host) | Single-input pole placement (MATLAB®'s acker) |
| `acos` | function | Scalar math, complex & frames | Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1] |
| `ActionGovernor` | block | Runtime controllers | Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails |
| `ActiveSetResult` | block | Design-time synthesis (not PWM-rate) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| `ActiveSetSolver` | block | Runtime controllers | Solves an MPC's or an MHE's QP by the active-set method, from a cold start on every tick |
| `actuator_map` | function | Design-time synthesis (not PWM-rate) | Designs a law that commands an actuator through the inverse of its dead zone and its gain curve, inside the actuator's own limits |
| `ActuatorCurve` | block | Runtime controllers | Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands |
| `ActuatorLimits` | block | Design-time synthesis (not PWM-rate) | Bounds the command u, per input |
| `ActuatorMap` | block | Runtime controllers | Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them |
| `ActuatorMapResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the actuator's inverse after it, and the actuator's limits, checked together |
| `ActuatorRateLimits` | block | Design-time synthesis (not PWM-rate) | Bounds how fast the command moves, its slew rate, per input, in the input's units per second |
| `AdaptationGate` | block | Identification on target | Decides whether a new set of parameter estimates goes to what uses it, from its confidence, its change, and whether it has settled |
| `AdaptationGateSpec` | block | Identification on target | Sets what an AdaptationGate asks of a set of parameters before it allows it. A rule left out is off |
| `adaptive` | function | Design-time synthesis (not PWM-rate) | Designs a law that designs itself again when its plant changes, by a function from the plant to the design |
| `Adaptive` | block | Runtime controllers | Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant` |
| `adaptive_solve` | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an adaptive step, in one call |
| `AdaptiveLUT1D` | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| `AdaptiveLut2D` | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| `AdaptiveOptions` | block | Simulation / SIL harness (host) | Sets an adaptive solve's tolerances and step limits |
| `AdaptiveResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design on its first plant, and the design function that `set_plant` calls again |
| `AdaptiveStepIntegrator` | concept | Simulation / SIL harness (host) | Integrator that reports a genuine embedded local-error estimate |
| `AdaptiveStepSolver` | block | Simulation / SIL harness (host) | Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events |
| `AdaptOutOfRange` | enum | Embedded helpers (controls-adjacent utilities) | Selects what AdaptiveLUT1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| `ADMMSolver` | block | Runtime controllers | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution (+1 more overload) |
| `ADMMSpec` | block | Runtime controllers | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| `adrc` | function | Design-time synthesis (not PWM-rate) | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts (+3 more overloads) |
| `ADRC` | block | Runtime controllers | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a plant and cancels it: the `StateFeedback` of `design::adrc` |
| `ADRCSpec` | block | Runtime controllers | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| `AffineCal` | block | Embedded helpers (controls-adjacent utilities) | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| `align_orientation` | function | Observers & estimators | Returns the orientation of one accelerometer and one magnetometer reading, to start an attitude filter from (TRIAD) |
| `all_of` | function | Linear algebra | Returns whether `p` holds for every entry of `A`, as `std::all_of` does on a range |
| `allmargin` | function | MATLAB®-style aliases (host) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| `AllMarginResult` | block | MATLAB®-style aliases (host) | All classical margins including delay margin (superset of margin) |
| `AllocationCost` | block | Runtime controllers | Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes |
| `allpass` | function | Filters & signal conditioning | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| `AlphaBeta` | block | Scalar math, complex & frames | Holds a quantity's α and β components, on two stationary axes |
| `AMIGO` | block | Design-time synthesis (not PWM-rate) | Tunes a robust PI (M_s ≈ 1.4) on an FOPDT model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule |
| `AnalogCrossMode` | enum | Embedded helpers (controls-adjacent utilities) | Names how two redundant analog channels relate in engineering units |
| `AnalogCrossResult` | block | Embedded helpers (controls-adjacent utilities) | Holds the value and the status that cross_check_analog returns |
| `AnalogInput` | block | Embedded helpers (controls-adjacent utilities) | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| `AnalyticDynamics` | concept | LTI systems (SS / TF / ZPK / discretize) | Provides a Dynamics' own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| `AnalyticMeasurement` | concept | LTI systems (SS / TF / ZPK / discretize) | Provides a Measurement's own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| `AntiWindup` | block | Design-time synthesis (not PWM-rate) | Sets how fast a law's integral term unwinds after a clamp |
| `any_of` | function | Linear algebra | Returns whether `p` holds for some entry of `A`, as `std::any_of` does on a range |
| `apply_wet_plotly_shell` | function | Simulation / SIL harness (host) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| `arange` | function | Frequency-domain analysis (host) | Returns the values from start up to stop, stop left out, step apart (+2 more overloads) |
| `arg` | function | Scalar math, complex & frames | Returns the angle of a complex number from the positive real axis, in [−π, π] rad |
| `arm_frames_world` | function | Robot kinematics (motion pack, opt-in) | Returns the world poses of an arm's DH frames {0,…,N}, the chain's origin at the world's and its base turned by R0 |
| `arm_spherical_wrist` | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its four lengths |
| `ArmFollower` | block | Robot kinematics (motion pack, opt-in) | Solves an arm's inverse kinematics along a path, each point from the last answer, for design::cartesian_move and design::topp |
| `ArmPoseNoise` | block | Robot kinematics (motion pack, opt-in) | Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings |
| `ArmPoseParts` | enum | Robot kinematics (motion pack, opt-in) | Lists the options an arm-pose filter holds storage for, each switched on by its design; combine them with `\|` |
| `ArmPoseSlot` | enum | Robot kinematics (motion pack, opt-in) | Which of an arm-pose filter's optional members an Off stands in for (Off, maybe) |
| `array_as` | function | Core, configuration & backend vocabulary | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| `asin` | function | Scalar math, complex & frames | Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1] |
| `Assembly` | enum | Robot kinematics (motion pack, opt-in) | Selects the branch of a five-bar's forward map: on which side of its elbows the end-effector is, seen with the left elbow on the left |
| `at_most_one` | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, N options of the kind Kind when that is more than one, with the kind's message: the spelling of the one that holds them all |
| `atan` | function | Scalar math, complex & frames | Returns the arctangent of x, in (−π/2, π/2) rad |
| `atan2` | function | Scalar math, complex & frames | Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad |
| `AttitudeNoise` | block | Observers & estimators | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| `augment` | function | Design-time synthesis (not PWM-rate) | Designs a law with terms added to its command, a disturbance observer or terms on the error, ahead of the actuator's limits |
| `AxisAngle` | block | Scalar math, complex & frames | Holds a rotation as its unit axis and its angle, as `Quaternion::to_axis_angle` returns it |
| `AxisGains` | block | Trajectories (motion pack, opt-in) | Sets how a JerkLimitedAxis goes to its target |
| `AxisInput` | block | Embedded helpers (controls-adjacent utilities) | Shapes a joystick or RC stick reading into a command |
| `AxisPosition` | block | Embedded helpers (controls-adjacent utilities) | Holds the position of a rotary or linear axis as an exact count together with its scale |
| `AxisState` | block | Trajectories (motion pack, opt-in) | Holds an online axis's velocity and acceleration |
| `backward_substitute_transpose` | function | Linear algebra | Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal |
| `BackwardEuler` | block | Simulation / SIL harness (host) | Backward Euler integrator |
| `balance_states` | function | LTI systems (SS / TF / ZPK / discretize) | Balances a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| `balanced_norm` | function | Design-time synthesis (not PWM-rate) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| `balanced_realization` | function | Design-time synthesis (not PWM-rate) | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| `balanced_reduction` | function | Design-time synthesis (not PWM-rate) | Reduces a stable model to `NR` balanced states |
| `BalancedRealizationResult` | block | Design-time synthesis (not PWM-rate) | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| `BalancedReductionResult` | block | Design-time synthesis (not PWM-rate) | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| `balreal` | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_realization |
| `balred` | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_reduction to NR states |
| `bandpass` | function | Filters & signal conditioning | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| `bandwidth` | function | MATLAB®-style aliases (host) | -3 dB bandwidth of a SISO system over a frequency grid |
| `BDF2` | block | Simulation / SIL harness (host) | Backward Differentiation Formula 2 (BDF2) integrator |
| `BinomialFilter` | block | Runtime controllers | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics |
| `Biquad` | block | Filters & signal conditioning | Runs a second-order IIR section, such as a notch or a band-pass |
| `BiquadCascade` | block | Filters & signal conditioning | Runs an IIR filter of any order as second-order sections in series |
| `BiquadResult` | block | Filters & signal conditioning | Holds the coefficients of a second-order section, which Biquad runs |
| `bit_cast` | function | Core, configuration & backend vocabulary | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| `bit_width` | function | Core, configuration & backend vocabulary | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| `BLINK` | block | Embedded helpers (controls-adjacent utilities) | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| `blkdiag` | function | Linear algebra | Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R] |
| `Block` | block | Linear algebra | Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)` |
| `bode` | function | Frequency-domain analysis (host) | Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid (+2 more overloads) |
| `bodemag` | function | Simulation / SIL harness (host) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| `bodeplot` | function | Simulation / SIL harness (host) | Plot magnitude and phase Bode subplots |
| `BodeResult` | block | Frequency-domain analysis (host) | Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth |
| `Bounds` | block | Embedded helpers (controls-adjacent utilities) | Limits each channel of a vector to a closed interval |
| `BrysonWeights` | block | Design-time synthesis (not PWM-rate) | Weights the cost of an LQ gain or an MPC by the largest acceptable value of each signal, by Bryson's rule (+1 more overload) |
| `Button` | block | Embedded helpers (controls-adjacent utilities) | Debounces a momentary push-button and reports its press and release edges and a long press |
| `c2d` | function | MATLAB®-style aliases (host) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| `CachedZOH` | block | Simulation / SIL harness (host) | Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them |
| `call_without` | function | Design-time synthesis (not PWM-rate) | f called with no options left: the end of call_without's walk (+1 more overload) |
| `cam_profile` | function | Trajectories (motion pack, opt-in) | Designs the cam table from a spline over the leader's position |
| `CamFollower` | block | Trajectories (motion pack, opt-in) | Follows a leader through a cam table |
| `CamProfileResult` | block | Trajectories (motion pack, opt-in) | Holds a cam table, the follower's position as a function of the leader's over one cycle |
| `canon` | function | MATLAB®-style aliases (host) | Returns a model's real modal canonical form and its transform (MATLAB®'s canon(sys) and canon(sys, 'modal')) (+1 more overload) |
| `care` | function | Design-time synthesis (not PWM-rate) | Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain |
| `cartesian_move` | function | Trajectories (motion pack, opt-in) | Designs the move, with an S-curve along the path that is slowed as a whole |
| `CartesianMap` | block | Robot kinematics (motion pack, opt-in) | Maps a gantry's actuators to its axes, each by a gain and an offset of its own |
| `CartesianMoveResult` | block | Trajectories (motion pack, opt-in) | Holds a task-space move slowed as a whole, for Trajectory to play |
| `cascade` | function | Design-time synthesis (not PWM-rate) | Designs a cascade: an outer law whose commands are the references of an inner law, deployed as one law |
| `Cascade` | block | Runtime controllers | Runs an outer law and the inner law it commands, as `design::cascade` designs them |
| `CascadeResult` | block | Design-time synthesis (not PWM-rate) | Holds the designs of an outer law and of the inner one it commands, checked together |
| `Case` | block | Simulation / SIL harness (host) | Holds a value with a name: a plant of a sweep, its measures, or a run on a figure |
| `catmull_1d` | function | Embedded helpers (controls-adjacent utilities) | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| `cbf_relative_degree_1` | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set |
| `cbf_relative_degree_2` | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set, from a barrier the command moves through its second derivative |
| `CBFConstraint` | block | Runtime controllers | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| `cbrt` | function | Scalar math, complex & frames | Returns the cube root ∛x, negative for a negative x |
| `ceil` | function | Scalar math, complex & frames | Returns the smallest integer ≥ x |
| `chain_point` | function | Design-time synthesis (not PWM-rate) | The loop's point op on an ADRC's chain of N integrators, y⁽ⁿ⁾ = f + b₀u: its states are the output and its derivatives, [y_op, 0, …, 0], at rest there; `.u` left out is 0 |
| `checked_status` | function | Design-time synthesis (not PWM-rate) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| `chirp` | function | Identification on target | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| `Chirp` | block | Identification on target | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| `ChirpMode` | enum | Identification on target | Selects how a chirp's frequency moves from its start to its end |
| `ChirpResult` | block | Identification on target | Holds the design of a chirp: its spec, its period, and whether and why it failed |
| `ChirpSpec` | block | Identification on target | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| `cholesky` | function | Linear algebra | Factors a symmetric (Hermitian) positive definite A as L Lᴴ, with L lower triangular |
| `cholesky_solve` | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ |
| `clamp` | function | Core, configuration & backend vocabulary | Clamps x to [lo, hi], by value: min(max(lo, x), hi) |
| `clamp_side` | function | Core, configuration & backend vocabulary | Returns the side that clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound) |
| `clamp_with_side` | function | Core, configuration & backend vocabulary | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| `Clamped` | block | Core, configuration & backend vocabulary | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| `ClampSide` | enum | Core, configuration & backend vocabulary | Names the end of an interval that a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| `clarke_park_transform` | function | Scalar math, complex & frames | Transforms three phase quantities abc into the dq frame, Clarke then Park (+2 more overloads) |
| `clarke_transform` | function | Scalar math, complex & frames | Transforms three phase quantities abc into the stationary αβ frame (Clarke) |
| `class` | enum | Design-time synthesis (not PWM-rate) | Says how a QP solve ended, or that there was no solve (Refused) (+1 more overload) |
| `class` | enum | Embedded helpers (controls-adjacent utilities) | Says what an EncoderGate did with a reading (+2 more overloads) |
| `class` | enum | Identification on target | Names the state of a relay test |
| `class` | enum | Observers & estimators | Says what an estimator's last update did: took the reading, refused it, or rejected it by a gate |
| `classify_range` | function | Embedded helpers (controls-adjacent utilities) | Classifies x against the valid span and the wire-fault limits of range |
| `close_loop` | function | Design-time synthesis (not PWM-rate) | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| `closed_loop_poles` | function | Design-time synthesis (not PWM-rate) | Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K |
| `ClosedLoopModel` | block | Design-time synthesis (not PWM-rate) | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| `ColVec` | block | Linear algebra | Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript |
| `ColView` | block | Linear algebra | Reads and writes one column of a matrix in place, made by `A.col(j)` |
| `comb_notch_window` | function | Filters & signal conditioning | Returns the MovingAverage window that removes a ripple and all its harmonics |
| `combine_quadrature` | function | Embedded helpers (controls-adjacent utilities) | Combines a quadrature counter with the phase inside the period into an absolute position |
| `command_info` | function | Frequency-domain analysis (host) | Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| `CommandInfo` | block | Frequency-domain analysis (host) | Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits |
| `CommandProjectionResult` | block | Design-time synthesis (not PWM-rate) | Holds a projected command, whether it was changed, and how the projection ended |
| `companion_form` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to companion form, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| `complementary` | function | Observers & estimators | Designs a complementary filter from its crossover time constant τ |
| `ComplementaryFilter` | block | Observers & estimators | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| `ComplementaryResult` | block | Observers & estimators | Holds a complementary filter design: its crossover time constant τ, and whether and why it failed |
| `ComplementarySpec` | block | Observers & estimators | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| `complex` | block | Scalar math, complex & frames | Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic |
| `conj` | function | Scalar math, complex & frames | Returns a real number as its own conjugate (+1 more overload) |
| `constant_power_torque_limit` | function | Motor control pack (if present) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| `ConstantInertiaFeedforward` | block | Embedded helpers (controls-adjacent utilities) | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| `ConstMatrix` | block | Linear algebra | Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1 |
| `control_allocation` | function | Design-time synthesis (not PWM-rate) | Designs a control allocation, which shares the force a law asks for among more actuators than axes, inside each one's limits |
| `ControlAllocation` | block | Runtime controllers | Runs a control allocation: the command for each actuator that gives the force a law asks for |
| `ControlAllocationResult` | block | Design-time synthesis (not PWM-rate) | Holds the design of a control allocation: the share each actuator takes, and the small QP for when one is at its limit |
| `controllability_gramian` | function | Design-time synthesis (not PWM-rate) | Computes the controllability Gramian W_c of a model, in its time domain |
| `controllability_matrix` | function | Design-time synthesis (not PWM-rate) | Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B] |
| `controllability_staircase` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to controllability staircase form, its controllable part split off by an orthogonal transform |
| `controllable_canonical_form` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to controllable canonical form: ones on A's superdiagonal, −α in its last row, B = eₙ |
| `Convention` | enum | Scalar math, complex & frames | Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant |
| `ConvertsExactly` | concept | Linear algebra | Converts matrix elements of type From to To without rounding: the same type, or a real into the complex of its own precision |
| `copy_listed` | function | Design-time synthesis (not PWM-rate) | Copy a limits option's index list (OutputLimits::outputs, StateLimits::states) into a design's array |
| `copysign` | function | Scalar math, complex & frames | Returns the magnitude of mag with the sign of sgn_src |
| `CoreXY` | block | Robot kinematics (motion pack, opt-in) | Maps the two motors of a CoreXY belt machine to its head's x and y |
| `CornerRadius` | block | Trajectories (motion pack, opt-in) | Rounds the corners of a move through Waypoints, so that it passes them without a stop |
| `corners` | function | Simulation / SIL harness (host) | Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other |
| `cos` | function | Linear algebra | Computes the matrix cosine cos(A) by scaling and the double-angle formula |
| `cos` | function | Scalar math, complex & frames | Returns the cosine of an angle x in radians |
| `cosh` | function | Linear algebra | Computes the matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| `Counter` | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up on one input and down on another |
| `CoupledLimits` | block | Runtime controllers | Constrains combinations of an MPC's inputs, moves, and outputs, such as the total of two actuators or an octagon inside a current circle |
| `cross_check_analog` | function | Embedded helpers (controls-adjacent utilities) | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| `CTD` | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| `ctrb` | function | MATLAB®-style aliases (host) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| `ctrbf` | function | MATLAB®-style aliases (host) | Returns a model's controllability staircase form, its orthogonal transform, and its rank (MATLAB®'s ctrbf(A, B, C)) |
| `CTU` | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| `CTUD` | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| `cubic_rise` | function | Trajectories (motion pack, opt-in) | Returns a cubic rise, whose acceleration steps where it meets a dwell |
| `current_loop_pi` | function | Motor control pack (if present) | Designs the PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, on the plant sampled at `Ts`: its zero cancels the plant's pole, and the closed loop's pole is at −ω_c |
| `CustomDisturbance` | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| `CutoffSpec` | block | Filters & signal conditioning | Sets the cutoff of a first-order filter or a Butterworth filter |
| `cycloidal_rise` | function | Trajectories (motion pack, opt-in) | Returns a cycloidal rise, whose acceleration is one period of a sine |
| `d2c` | function | MATLAB®-style aliases (host) | Returns the continuous model a discrete one samples (MATLAB®'s d2c) |
| `d2d` | function | MATLAB®-style aliases (host) | Resamples a ZOH-discrete model to a new sample time (MATLAB®'s d2d) |
| `damp` | function | Frequency-domain analysis (host) | Computes the natural frequency, damping ratio, and time constant of each pole of A |
| `damping_ratio_from_overshoot_percent` | function | Design-time synthesis (not PWM-rate) | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| `dare` | function | Design-time synthesis (not PWM-rate) | Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain |
| `DARECost` | block | Runtime controllers | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| `DAREMethod` | enum | Design-time synthesis (not PWM-rate) | Selects the solver `dare()` uses |
| `db2mag` | function | Scalar math, complex & frames | Converts decibels to a magnitude, 10^(db/20) |
| `dcgain` | function | Frequency-domain analysis (host) | Computes the steady-state gain of a model, its response to a constant input |
| `DCM` | block | Scalar math, complex & frames | Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame |
| `deadband` | function | Embedded helpers (controls-adjacent utilities) | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| `DeadZone` | block | Runtime controllers | Gives the edges of an actuator's dead zone, the commands around 0 that do not move it |
| `Debounce` | block | Embedded helpers (controls-adjacent utilities) | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| `DecelerationLimit` | block | Trajectories (motion pack, opt-in) | Limits the acceleration where a move slows down, for an axis that brakes harder or softer than it speeds up |
| `decltype` | function | Core, configuration & backend vocabulary | Returns `x` in the scalar U, as `x.as<U>()` does on a matrix, a design's result, or a model, for a template |
| `decltype` | function | Linear algebra | Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template` (+5 more overloads) |
| `decode_sincos` | function | Embedded helpers (controls-adjacent utilities) | Decodes a sine and cosine pair into its phase and its amplitude |
| `decoupling_feedforward` | function | Motor control pack (if present) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| `default_tol` | function | Linear algebra | Type-appropriate default tolerance for floating-point comparisons. float ~7 decimal digits → 1e-6 double ~15 decimal digits → 1e-12 |
| `deg2rad` | function | Scalar math, complex & frames | Converts degrees to radians, deg·π/180 |
| `Delay` | block | Filters & signal conditioning | Delays a signal by a whole number of samples |
| `DelayedINSNavigator` | block | Observers & estimators | Runs an INSNavigator whose aiding readings may arrive late, such as a GNSS fix, each applied at the time it was taken |
| `DelaySpec` | block | Filters & signal conditioning | Sets the time delay that a Padé approximation models |
| `delta_inset` | function | Robot kinematics (motion pack, opt-in) | How much farther out a rotary delta's base joints are than its platform's: the difference of two triangles' inradii, from their sides |
| `DerivativeFilter` | block | Design-time synthesis (not PWM-rate) | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| `design_option` | concept | Design-time synthesis (not PWM-rate) | A type that names a kind of design option (`using option_kind = …;`): what a call's trailing pack holds |
| `design_type_of` | block | Design-time synthesis (not PWM-rate) | A design with its margins deploys as its result: the type its runtime is looked up by (+1 more overload) |
| `det` | function | Linear algebra | Computes the determinant det(A) of a square matrix |
| `DFF` | block | Embedded helpers (controls-adjacent utilities) | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| `DHChain` | block | Robot kinematics (motion pack, opt-in) | Describes an arm by its N joints and the links between them, base first, in Denavit–Hartenberg parameters |
| `DHJoint` | block | Robot kinematics (motion pack, opt-in) | Describes one joint by its standard (distal) DH parameters and limits |
| `diag` | function | Linear algebra | Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)` (+4 more overloads) |
| `Diagonal` | block | Linear algebra | Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()` |
| `differential_drive` | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| `DirectQuadrature` | block | Scalar math, complex & frames | Holds a quantity's d and q components, on axes that turn with the rotor or the grid |
| `Discrete` | block | Simulation / SIL harness (host) | Discrete-time integrator (no integration, just one step) |
| `discrete_lyapunov_cholesky` | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR |
| `DiscreteDynamics` | concept | LTI systems (SS / TF / ZPK / discretize) | Models discrete-time nonlinear dynamics, xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member sample_time() gives the period of one step |
| `DiscreteModel` | block | LTI systems (SS / TF / ZPK / discretize) | Marks a model as discrete, xₖ₊₁ = f(xₖ, uₖ), with the period of one step |
| `DiscretizationMethod` | enum | LTI systems (SS / TF / ZPK / discretize) | Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler |
| `DiscretizationResult` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional |
| `discretize` | function | LTI systems (SS / TF / ZPK / discretize) | Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler (+3 more overloads) |
| `disk_margin` | function | Frequency-domain analysis (host) | Computes the disk margin of a SISO loop L under negative feedback: the gain and phase it tolerates varying together |
| `diskmargin` | function | MATLAB®-style aliases (host) | Disk margin of a SISO loop (+1 more overload) |
| `DiskMarginResult` | block | Frequency-domain analysis (host) | Holds the disk margin of a SISO loop: the disk size α, and the gain and phase margins it guarantees together |
| `DisturbanceLimits` | block | Design-time synthesis (not PWM-rate) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| `DisturbanceModel` | concept | Design-time synthesis (not PWM-rate) | Models a disturbance with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| `DisturbanceModelFor` | concept | Design-time synthesis (not PWM-rate) | Models a disturbance on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| `DisturbancePreview` | block | Runtime controllers | Lets an MPC take its measured disturbance for each period of the horizon, where you know it ahead, such as a road grade or a planned load |
| `DLATCH` | block | Embedded helpers (controls-adjacent utilities) | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| `dlqr` | function | MATLAB®-style aliases (host) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| `dlyap` | function | Design-time synthesis (not PWM-rate) | Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| `dlyap` | function | MATLAB®-style aliases (host) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| `dlyapchol` | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| `dob` | function | Observers & estimators | Designs the disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| `DOB` | block | Observers & estimators | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| `DOBResult` | block | Observers & estimators | Design result for the disturbance observer, Ohnishi's Pₙ⁻¹·Q |
| `DOBSpec` | block | Observers & estimators | Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}` |
| `Dominant` | enum | Embedded helpers (controls-adjacent utilities) | Names the input of a Latch that wins when both are true |
| `DP45` | block | Simulation / SIL harness (host) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| `dpwm_zero_sequence` | function | Motor control pack (if present) | DPWM zero-sequence for a chosen discontinuous scheme |
| `DqCommand` | block | Motor control pack (if present) | Clamped dq voltage command from FOController::step |
| `DrivenReferences` | block | Design-time synthesis (not PWM-rate) | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| `DrivePair` | block | Embedded helpers (controls-adjacent utilities) | Holds the left and right commands of a two-track drive |
| `DSOGIPLL` | block | Filters & signal conditioning | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| `duties_from_phase_voltages` | function | Motor control pack (if present) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| `Dynamics` | concept | LTI systems (SS / TF / ZPK / discretize) | Models continuous-time nonlinear dynamics, ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| `DynamicsJacobian` | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| `ecef_from_geodetic` | function | Observers & estimators | Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84 |
| `EI` | block | Trajectories (motion pack, opt-in) | Shapes with 3 impulses over about one damped period, and lets a small vibration through at the mode's frequency for a wider band around it |
| `eig` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the eigenvalues of a square matrix |
| `EigenResult` | block | Linear algebra | Holds the eigenvalues of a real square matrix and its Schur vectors |
| `eigenvalues` | function | Linear algebra | Computes the eigenvalues of a real square matrix, and its Schur vectors |
| `Elbow` | enum | Robot kinematics (motion pack, opt-in) | Selects which way an arm's elbow bends, seen with the end-effector above the motors (y > 0) |
| `ElectronicGear` | block | Trajectories (motion pack, opt-in) | Follows a leader at a fixed ratio and phase, as PLCopen's MC_GearIn does |
| `eliminate_states` | function | Design-time synthesis (not PWM-rate) | Eliminates the listed states of a model and keeps the others as they are |
| `encoder_tracker` | function | Embedded helpers (controls-adjacent utilities) | Designs an encoder PLL's gains from its bandwidth, with a reading every Ts (+1 more overload) |
| `EncoderGate` | block | Embedded helpers (controls-adjacent utilities) | Checks encoder readings before they reach the tracker, and drops the bad ones |
| `EncoderGateSpec` | block | Embedded helpers (controls-adjacent utilities) | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| `EncoderTracker` | block | Embedded helpers (controls-adjacent utilities) | Tracks an encoder's position and smoothed velocity from absolute counts |
| `EncoderTrackerResult` | block | Embedded helpers (controls-adjacent utilities) | Holds the design of an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| `EncoderTrackerSpec` | block | Embedded helpers (controls-adjacent utilities) | Sets an encoder tracking loop by its bandwidth, critically damped |
| `EndBoundary` | block | Trajectories (motion pack, opt-in) | Sets the state that a move ends in: its position, then as many of its derivatives as you give, in order |
| `enu_from_geodetic` | function | Observers & estimators | Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding |
| `enu_from_ned` | function | Observers & estimators | Converts a NED vector to ENU |
| `eps` | function | Linear algebra | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| `EqualizerSpec` | block | Filters & signal conditioning | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| `error_info` | function | Frequency-domain analysis (host) | Measures how far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| `ErrorInfo` | block | Frequency-domain analysis (host) | Holds a response's error against a constant reference over a window, e = y − r |
| `ErrorStateJacobian` | block | Observers & estimators | Holds the transition F and the noise input G of one step of an error state |
| `ErrorStateKalmanFilter` | block | Observers & estimators | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| `ErrorTolerance` | block | Simulation / SIL harness (host) | Holds an adaptive solve's local-error tolerance, one number for every state or one per state |
| `esc` | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts (+1 more overload) |
| `esc_mppt` | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller that maximizes a measured power by perturbing the optimum (a converter's duty cycle or reference voltage), deployed at Ts (+1 more overload) |
| `ESCGains` | block | Runtime controllers | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| `ESCResult` | block | Design-time synthesis (not PWM-rate) | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial estimate, the limits, and the Ts the runtime starts from |
| `ESCSpec` | block | Runtime controllers | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies |
| `eskf_imu` | function | Observers & estimators | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| `eskf_marg` | function | Observers & estimators | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| `ESKFOrientationFilter` | block | Observers & estimators | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| `ESKFPredictFn` | concept | Observers & estimators | Callable that returns one predict step's transition F, or F and G in an |
| `ESKFResult` | block | Observers & estimators | Holds an error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| `eso` | function | Observers & estimators | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts (+3 more overloads) |
| `ESO` | block | Observers & estimators | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| `ESOResult` | block | Observers & estimators | Holds an extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| `ESOSpec` | block | Observers & estimators | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| `estim` | function | MATLAB®-style aliases (host) | Form the state estimator from a plant and an estimator gain |
| `Euler` | block | Scalar math, complex & frames | Holds the three angles of an intrinsic Euler sequence Order, by default `ZYX`: yaw, pitch, and roll |
| `EulerOrder` | enum | Scalar math, complex & frames | Names the axes of an intrinsic Euler sequence, in the order of its three rotations |
| `EulerXYZ` | block | Scalar math, complex & frames | Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX` |
| `EulerZYX` | block | Scalar math, complex & frames | Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r} |
| `eval_frf` | function | LTI systems (SS / TF / ZPK / discretize) | Evaluates a model's frequency response, G(s) or G(z), at one complex point |
| `eval_jet` | function | Trajectories (motion pack, opt-in) | Returns a planned move's position and its first N − 1 derivatives at time t, as `profile.eval_jet<N>(t)` does, for a template |
| `EventLine` | block | Simulation / SIL harness (host) | Marks a time on a simulation's figure, a load step or a new setpoint: a dotted line across every row, its label above them |
| `Exact` | block | Simulation / SIL harness (host) | Exact integrator for LTI systems |
| `exact_differentiator` | function | Filters & signal conditioning | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise (+1 more overload) |
| `exact_lti_step` | function | Simulation / SIL harness (host) | Exact open-loop step of a single continuous LTI system |
| `ExactDifferentiator` | block | Filters & signal conditioning | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| `ExactDifferentiatorResult` | block | Filters & signal conditioning | Holds the design of an exact differentiator: its spec, its period, and whether and why it failed. ExactDifferentiator runs it |
| `ExactDifferentiatorSpec` | block | Filters & signal conditioning | Sets an exact differentiator from a bound L on its signal's second derivative |
| `exp` | function | Scalar math, complex & frames | Returns eˣ, saturated at the largest finite value where it would overflow |
| `explicit_mpc` | function | Design-time synthesis (not PWM-rate) | Solves an MPC ahead of time over a range of states and references, so that each tick looks up its gains in place of solving a QP |
| `ExplicitMPCResult` | block | Design-time synthesis (not PWM-rate) | Holds an explicit MPC: the online design it solves and the piecewise-affine law that replaces its QP, with the status |
| `ExplicitRange` | block | Runtime controllers | Bounds the parameter an explicit MPC is solved over: the state, the held input, the disturbance, and the reference |
| `expm` | function | Linear algebra | Computes the matrix exponential exp(A) by scaling and squaring |
| `expm` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the matrix exponential (mat::expm) |
| `expo` | function | Embedded helpers (controls-adjacent utilities) | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| `ExtendedKalmanFilter` | block | Observers & estimators | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| `extract_channel` | function | Simulation / SIL harness (host) | Extract the i-th element from each vector entry into a std::vector |
| `extract_frf_features` | function | Identification on target | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| `extract_modes` | function | Identification on target | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| `extract_valleys` | function | Identification on target | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| `Extrapolation` | enum | Embedded helpers (controls-adjacent utilities) | Selects what a LUT1D, LUT2D, or LUT3D query beyond its breakpoints returns |
| `ExtremumSeekingController` | block | Runtime controllers | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| `ExtremumType` | enum | Runtime controllers | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| `eye` | function | MATLAB®-style aliases (host) | Create an identity matrix of size n x n |
| `F_TRIG` | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge on its input (the F_TRIG block) |
| `FallingEdge` | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge: returns true on the tick x goes from true to false |
| `feedback` | function | LTI systems (SS / TF / ZPK / discretize) | Closes a negative feedback loop around two models, y = sys1(u − sys2(y)) (+1 more overload) |
| `feedback_read` | function | LTI systems (SS / TF / ZPK / discretize) | Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out |
| `FeedbackLaw` | concept | Core, configuration & backend vocabulary | Holds outputs at y_ref, as an LQ or MPC law does: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| `FeedbackRuntime` | concept | Core, configuration & backend vocabulary | Runs the lifecycle that LQ and MPC runtimes share: the measurement, the time update, and the applied input |
| `feedforward` | function | Design-time synthesis (not PWM-rate) | Designs a law with a feedforward of its reference added to its command, ahead of the actuator's limits |
| `Feedforward` | block | Runtime controllers | Runs a controller and a feedforward from its references to its commands, inside the limits of the actuators |
| `FeedforwardResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the gain from its references to its commands, and the limits on the sum, checked together |
| `FilteredSignal` | block | Identification on target | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| `FilterSpec` | concept | Runtime controllers | Gives a law's filter its gain: a KalmanNoise the Kalman gain, ObserverPoles a placed one, and an ObserverGain one you have |
| `finite_non_negative` | function | Scalar math, complex & frames | Tests whether x is finite and at least 0 |
| `finite_positive` | function | Scalar math, complex & frames | Tests whether x is finite and greater than 0 |
| `fir` | function | Filters & signal conditioning | Designs a low-pass or a high-pass FIR from its cutoff (+3 more overloads) |
| `fir1` | function | MATLAB®-style aliases (host) | Designs a window-method FIR of order n, n + 1 taps (MATLAB®'s fir1(n, Wn)): its cutoff (+1 more overload) |
| `FIRBandSpec` | block | Filters & signal conditioning | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| `fires_at` | function | Simulation / SIL harness (host) | Returns whether a law that fires every divisor base ticks fires on base tick tick |
| `FIRFilter` | block | Filters & signal conditioning | Runs a FIR filter, such as a low-pass with linear phase |
| `FIRResult` | block | Filters & signal conditioning | Holds the taps of a FIR filter, which FIRFilter runs |
| `FIRSpec` | block | Filters & signal conditioning | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| `first_order_plant_estimator` | function | Identification on target | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts (+1 more overload) |
| `FirstOrderPlantEstimator` | block | Identification on target | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| `FirstOrderPlantEstimatorResult` | block | Identification on target | Holds a first-order plant estimator's design: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| `FirstOrderPlantEstimatorSpec` | block | Identification on target | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator |
| `FirstOrderSection` | block | Filters & signal conditioning | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| `FirstOrderSectionResult` | block | Filters & signal conditioning | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| `FIRType` | enum | Filters & signal conditioning | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| `FIRWindow` | enum | Filters & signal conditioning | Names the window that shapes the truncated impulse response of a FIR design |
| `fit_fopdt` | function | Identification on target | Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample |
| `fit_friction` | function | Identification on target | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| `fit_ring_down` | function | Identification on target | Fits a mode's natural frequency and damping ratio to a recorded free vibration |
| `five_bar` | function | Robot kinematics (motion pack, opt-in) | Designs a five-bar linkage from its geometry, checked for FiveBar to run |
| `FiveBar` | block | Robot kinematics (motion pack, opt-in) | Maps a five-bar linkage's two motor angles to its end-effector, and back |
| `FiveBarElbows` | block | Robot kinematics (motion pack, opt-in) | Selects the branch of a five-bar's inverse, each arm's elbow, both outwards by default |
| `FiveBarGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes a symmetric five-bar linkage: its links, the spacing of its two motors, and their limits |
| `FiveBarResult` | block | Robot kinematics (motion pack, opt-in) | Holds a checked five-bar linkage, for FiveBar |
| `fixed_solve` | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call |
| `FixedGainObserver` | block | Observers & estimators | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| `FixedInputs` | block | Design-time synthesis (not PWM-rate) | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| `FixedStates` | block | Design-time synthesis (not PWM-rate) | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| `FixedStepSolver` | block | Simulation / SIL harness (host) | Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events |
| `FlexibleMode` | block | Design-time synthesis (not PWM-rate) | Describes a second-order mode that vibrates, by its natural frequency and its damping ratio |
| `floor` | function | Scalar math, complex & frames | Returns the largest integer ≤ x |
| `flux_from_Kv` | function | Motor control pack (if present) | λ from Kᵥ via torque_constant_from_Kv |
| `flux_from_torque_constant` | function | Motor control pack (if present) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| `fmod` | function | Scalar math, complex & frames | Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does |
| `FOController` | block | Motor control pack (if present) | Regulates a machine's dq current: a PI per axis and a decoupling feedforward, to a clamped Vdq |
| `FOPDT` | block | Design-time synthesis (not PWM-rate) | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| `FOPDTFitResult` | block | Identification on target | Holds an FOPDT fit: the model, the point the step started from, the residual, and whether and why the fit failed |
| `forward_substitute` | function | Linear algebra | Solves Lx = b by forward substitution, without checking L's diagonal |
| `ForwardEuler` | block | Simulation / SIL harness (host) | Forward Euler integrator |
| `fractional_delay` | function | LTI systems (SS / TF / ZPK / discretize) | Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts |
| `frame_orientations` | function | Robot kinematics (motion pack, opt-in) | Returns the orientations of the DH frames {0,…,N} at the given joint values |
| `frequency_response_estimator` | function | Identification on target | Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts (+3 more overloads) |
| `FrequencyLimits` | block | Filters & signal conditioning | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| `FrequencyPoint` | block | Frequency-domain analysis (host) | Holds a model's response at one frequency, its magnitude and phase |
| `FrequencyResponseEstimator` | block | Identification on target | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| `FrequencyResponseEstimatorResult` | block | Identification on target | Holds a frequency-response estimator's design: its frequencies, the samples of each point, its period, and whether and why it failed |
| `FRFFeatureKind` | enum | Identification on target | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| `FRFFeatureResult` | block | Identification on target | Holds the peaks and the valleys of a measured frequency response |
| `FRFMargins` | block | Identification on target | Holds the stability margins of a measured open loop |
| `FRFPoint` | block | Identification on target | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| `FrictionFitResult` | block | Identification on target | Holds a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| `FrictionSpec` | block | LTI systems (SS / TF / ZPK / discretize) | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| `FsalStep` | block | Simulation / SIL harness (host) | Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output |
| `full_qr` | function | Linear algebra | Factors A = QR with a square unitary Q, by Householder reflections |
| `FullQR` | block | Linear algebra | Holds a full QR factorization A = QR: Q square and unitary, R upper triangular |
| `Gain` | block | Runtime controllers | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| `gain_margin_unwrapped` | function | Frequency-domain analysis (host) | Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped |
| `GainSpec` | concept | Runtime controllers | Gives a law its gain: LQRCost or BrysonWeights the LQ gain, Poles a placed one, and a Gain one you have. The spec is an argument, never an option |
| `gang_of_four` | function | Frequency-domain analysis (host) | Forms the gang of four of a plant P and a controller C on the error, u = C(r − y): the sensitivity, its complement, and the load and noise responses |
| `gang_of_seven` | function | Frequency-domain analysis (host) | Forms the gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y]: the gang of four and the responses to the reference |
| `GangOfFourResult` | block | Frequency-domain analysis (host) | Holds the gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| `GangOfSevenResult` | block | Frequency-domain analysis (host) | Holds the gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path and the reference responses |
| `generalized_eigenvalues` | function | Linear algebra | Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0 |
| `GeneralizedEigenResult` | block | Linear algebra | Holds the finite generalized eigenvalues of A − λB, and how many there are |
| `Geodetic` | block | Observers & estimators | Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height |
| `geomspace` | function | Frequency-domain analysis (host) | Returns num values spaced evenly on a log scale from start to end, both included: a frequency grid (+1 more overload) |
| `GivenOptions` | block | Design-time synthesis (not PWM-rate) | A call's options Opts, for a walk over a group's kinds: which are given, and the first two given together refused |
| `Goertzel` | block | Filters & signal conditioning | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| `gram` | function | MATLAB®-style aliases (host) | MATLAB® alias for the controllability/observability Gramian of a system |
| `gravity_nav` | function | Observers & estimators | Returns the gravity vector in the navigation frame [m/s²] |
| `h_pattern` | function | Embedded helpers (controls-adjacent utilities) | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| `hadamard` | function | Linear algebra | Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product |
| `Handover` | block | Design-time synthesis (not PWM-rate) | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| `hankel_singular_values` | function | Design-time synthesis (not PWM-rate) | Computes the Hankel singular values of a stable model |
| `hankelsv` | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::hankel_singular_values |
| `HarmonicAnalyzer` | block | Filters & signal conditioning | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| `Harmonics` | block | Runtime controllers | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| `hcat` | function | Linear algebra | Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B] |
| `heading` | function | Observers & estimators | Returns the heading of a body axis [rad], from north toward east, in an orientation |
| `heading_from_baseline_nav` | function | Observers & estimators | Computes the heading of a baseline between two antennas, from north toward east, for `update_heading` |
| `HeldReadings` | block | Observers & estimators | Sets how many aiding readings a DelayedINSNavigator holds at once until its navigator reaches them |
| `Heun` | block | Simulation / SIL harness (host) | Heun's method (Improved Euler, RK2) integrator |
| `highpass` | function | Filters & signal conditioning | Designs a Butterworth high-pass of order N in sections, which BiquadCascade runs (+1 more overload) |
| `highpass_1st` | function | Filters & signal conditioning | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| `highpass_2nd` | function | Filters & signal conditioning | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| `highshelf` | function | Filters & signal conditioning | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `hinfnorm` | function | MATLAB®-style aliases (host) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| `HinfNormResult` | block | Frequency-domain analysis (host) | Holds the H∞ norm of a stable model, its peak gain over frequency, and the frequency of the peak |
| `Holds` | enum | Core, configuration & backend vocabulary | Lists the optional features that a controller's or an estimator's type can name, each with the design option that gives it |
| `HoldsLimits` | concept | Core, configuration & backend vocabulary | Changes a law's limits at run time with set_limits(opts...), which takes the design's options, and reads them with a getter per kind, `actuator_limits()` and the others it has |
| `HoldSteps` | block | Runtime controllers | Holds each planned move of an MPC for a number of periods, so that a few moves cover a long horizon |
| `holonomic_drive` | function | Embedded helpers (controls-adjacent utilities) | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| `HolonomicOutput` | block | Embedded helpers (controls-adjacent utilities) | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| `HybridEventAction` | block | Simulation / SIL harness (host) | Gives the mode, the input, and the state a piecewise-LTI run takes from an event on |
| `HybridSimulationOptions` | block | Simulation / SIL harness (host) | Sets what a piecewise-LTI run records and how many events it takes at most |
| `HybridSimulationResult` | block | Simulation / SIL harness (host) | Holds a piecewise-LTI run: a SimulationResult's times, states, outputs, and inputs, and the mode at each sample |
| `hypot` | function | Scalar math, complex & frames | Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares |
| `Hysteresis` | block | Embedded helpers (controls-adjacent utilities) | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| `IKSpec` | block | Robot kinematics (motion pack, opt-in) | Sets how SerialArm::inverse iterates |
| `imag` | function | Scalar math, complex & frames | Returns 0, the imaginary part of a real number (+1 more overload) |
| `impedance` | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO impedance model |
| `impedance_from_admittance` | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO admittance model, Z = 1/G |
| `ImpedanceResult` | block | Frequency-domain analysis (host) | Holds an impedance over a grid, complex and as magnitude and phase |
| `impulse` | function | Frequency-domain analysis (host) | Computes the impulse response of a state-space model, an impulse on each input in turn (+1 more overload) |
| `impulse` | function | Identification on target | Designs an impulse from its height and its width, at the sample period Ts (+1 more overload) |
| `Impulse` | block | Identification on target | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| `impulseplot` | function | Simulation / SIL harness (host) | Plot an impulse response, one trace per input/output pair |
| `ImpulseResult` | block | Identification on target | Holds the design of an impulse: its spec, the samples the pulse lasts at Ts, and whether and why it failed |
| `ImpulseSpec` | block | Identification on target | Sets an impulse's height and its width |
| `IMUMounts` | block | Robot kinematics (motion pack, opt-in) | Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it |
| `IMUSample` | block | Observers & estimators | Holds one IMU sample in the body frame |
| `indices_valid` | function | Design-time synthesis (not PWM-rate) | Each index of list is below N and listed once |
| `infinity_norm` | function | Linear algebra | Computes the infinity norm ‖A‖∞ of a square matrix, its largest absolute row sum |
| `initial` | function | Frequency-domain analysis (host) | Computes the free response of a state-space model from a starting state, its input at zero |
| `InitialCovariance` | block | Observers & estimators | Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given |
| `InitialEstimate` | block | Design-time synthesis (not PWM-rate) | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| `InnerOutputs` | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}` |
| `InnerTicks` | block | Design-time synthesis (not PWM-rate) | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| `innovation_dob` | function | Observers & estimators | Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time (+1 more overload) |
| `InnovationDeadband` | block | Observers & estimators | Makes a disturbance observer ignore an innovation smaller than the threshold |
| `InnovationDOB` | block | Observers & estimators | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| `InnovationDOBResult` | block | Observers & estimators | Holds an innovation DOB design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| `InnovationDOBSpec` | block | Observers & estimators | Tunes an innovation DOB in physical units, by its bandwidth and its leak time |
| `InnovationGate` | block | Observers & estimators | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold |
| `input_shaper` | function | Trajectories (motion pack, opt-in) | Designs the shaper for one mode, sampled at Ts (+1 more overload) |
| `InputDelay` | block | LTI systems (SS / TF / ZPK / discretize) | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input |
| `InputDelayStates` | enum | Observers & estimators | Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them |
| `InputDisturbance` | block | Design-time synthesis (not PWM-rate) | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking (+1 more overload) |
| `InputShaper` | block | Trajectories (motion pack, opt-in) | Shapes a command stream so that a flexible mode is left at rest |
| `InputShaperResult` | block | Trajectories (motion pack, opt-in) | Holds an input shaper's impulses, their amplitudes and delays |
| `ins_aid_position` | function | Observers & estimators | Predicts the position of an antenna or a marker at a lever arm from the IMU |
| `ins_eskf` | function | Observers & estimators | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| `ins_predict` | function | Observers & estimators | Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself |
| `ins_update_heading` | function | Observers & estimators | Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself (+1 more overload) |
| `ins_update_orientation` | function | Observers & estimators | Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself (+1 more overload) |
| `ins_update_pose` | function | Observers & estimators | Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself (+1 more overload) |
| `ins_update_pose_heading` | function | Observers & estimators | Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself (+1 more overload) |
| `ins_update_position` | function | Observers & estimators | Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself (+1 more overload) |
| `ins_update_velocity` | function | Observers & estimators | Corrects a state with a velocity reading at the IMU, for a filter you hold yourself (+1 more overload) |
| `ins_update_zupt` | function | Observers & estimators | Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself (+1 more overload) |
| `INSNavigator` | block | Observers & estimators | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| `INSNoise` | block | Observers & estimators | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| `INSState` | block | Observers & estimators | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| `instantaneous_power` | function | Scalar math, complex & frames | Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory) (+1 more overload) |
| `InstantaneousPower` | block | Scalar math, complex & frames | Holds the instantaneous active power p and reactive power q of a three-phase set |
| `IntegerInputs` | block | Runtime controllers | Makes the listed inputs of an MPC take integer values: a relay, a number of stages, or a gear beside a valve or a torque |
| `IntegralAction` | block | Runtime controllers | Adds an integrator on each tracked output's error, with its own cost (+3 more overloads) |
| `IntegralDesign` | block | Runtime controllers | Holds the integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| `IntegralLimits` | block | Design-time synthesis (not PWM-rate) | Bounds the integral's own share of the command, per input, in the command's units |
| `IntegrationResult` | block | Simulation / SIL harness (host) | Result of an integration step |
| `InteriorPointSolver` | block | Runtime controllers | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| `InterpolatePosition` | block | Embedded helpers (controls-adjacent utilities) | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the velocity |
| `Interpolation` | enum | Embedded helpers (controls-adjacent utilities) | Selects how LUT1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| `InvariantSet` | block | Runtime controllers | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows |
| `InvariantSetResult` | block | Design-time synthesis (not PWM-rate) | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| `inverse` | function | Linear algebra | Inverts a square matrix by solving AX = I |
| `inverse_clarke_transform` | function | Scalar math, complex & frames | Transforms αβ quantities back into three phases abc (inverse Clarke) |
| `inverse_deadband` | function | Embedded helpers (controls-adjacent utilities) | Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands (+1 more overload) |
| `inverse_deadband_sine` | function | Embedded helpers (controls-adjacent utilities) | Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width |
| `inverse_deadband_soft` | function | Embedded helpers (controls-adjacent utilities) | Adds a smooth boost to a command to overcome a dead zone, shaped by soft_sign (a tanh-like Coulomb boost) |
| `inverse_lerp` | function | Embedded helpers (controls-adjacent utilities) | Returns the fraction t such that `lerp(a, b, t) == x` |
| `inverse_park_clarke_transform` | function | Scalar math, complex & frames | Transforms dq quantities back into three phases abc, inverse Park then inverse Clarke (+2 more overloads) |
| `inverse_park_transform` | function | Scalar math, complex & frames | Rotates dq quantities back into the stationary αβ frame (inverse Park) (+2 more overloads) |
| `inverse_symmetrical_components` | function | Scalar math, complex & frames | Recombines zero-, positive-, and negative-sequence components into three phase phasors |
| `iq_from_torque` | function | Motor control pack (if present) | i_q = T_e / Kₜ for id = 0 |
| `is_constant_evaluated` | function | Core, configuration & backend vocabulary | True during constant evaluation; the builtin needs no header |
| `is_controllable` | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, B) is controllable (+1 more overload) |
| `is_fault` | function | Embedded helpers (controls-adjacent utilities) | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| `is_matrix_element` | block | Linear algebra | True if T may be a Matrix element type |
| `is_observable` | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, C) is observable (+1 more overload) |
| `is_spherical_wrist` | function | Robot kinematics (motion pack, opt-in) | Returns true when a 6R chain has a spherical wrist, the last three joints revolute with axes that meet in a point (Pieper) |
| `is_stabilizable` | function | Design-time synthesis (not PWM-rate) | Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable |
| `is_stable` | function | Design-time synthesis (not PWM-rate) | Returns whether a model is stable, in the time domain its Ts gives |
| `is_symmetric_or_hermitian` | function | Linear algebra | Tests whether A equals its transpose (real) or its conjugate transpose (complex), to roundoff |
| `is_usable` | function | Embedded helpers (controls-adjacent utilities) | Returns true if a channel reading may still be used, in span or saturated |
| `is_valid` | function | Embedded helpers (controls-adjacent utilities) | Returns true only for the in-span status |
| `isfinite` | function | Scalar math, complex & frames | Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too |
| `iso_c_drive` | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| `isstable` | function | MATLAB®-style aliases (host) | Stability predicate for a state-space model (+1 more overload) |
| `JacobianStep` | block | Design-time synthesis (not PWM-rate) | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian |
| `JerkLimit` | block | Trajectories (motion pack, opt-in) | Limits the jerk of a move, \|j\| ≤ max, which makes it an S-curve |
| `JerkLimitedAxis` | block | Trajectories (motion pack, opt-in) | Follows a moving velocity target on one axis, under velocity, acceleration, and jerk limits |
| `Jet` | block | Trajectories (motion pack, opt-in) | Holds a position and its first N − 1 time derivatives: d[k] is the k-th |
| `joint_angles_from_frame_orientations` | function | Robot kinematics (motion pack, opt-in) | Returns the revolute joint angles from the orientations of the DH frames {0,…,N} |
| `JointLimits` | block | Trajectories (motion pack, opt-in) | Limits the velocity and the acceleration of each joint that moves a tool along a path |
| `JointPath` | block | Trajectories (motion pack, opt-in) | Holds each joint's position along a path, a cubic spline in the path coordinate |
| `JointSolution` | block | Robot kinematics (motion pack, opt-in) | Holds the answer of an inverse, one value per joint or actuator: an angle [rad] or a length |
| `JointType` | enum | Robot kinematics (motion pack, opt-in) | Selects whether a joint turns or slides |
| `JordanBlock` | block | Design-time synthesis (not PWM-rate) | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| `JordanObjective` | enum | Design-time synthesis (not PWM-rate) | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| `JordanPoles` | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| `kalman` | function | Observers & estimators | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| `KalmanFilter` | block | Observers & estimators | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| `KalmanNoise` | block | Observers & estimators | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| `KalmanResult` | block | Observers & estimators | Names the steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's result (and design::observer's with a KalmanNoise) |
| `kalmd` | function | MATLAB®-style aliases (host) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| `kron` | function | Linear algebra | Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each |
| `lag` | function | Design-time synthesis (not PWM-rate) | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts (+3 more overloads) |
| `LagSpec` | block | Runtime controllers | Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits |
| `Latch` | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by one input and cleared by another |
| `LateReadings` | block | Observers & estimators | Runs an ExtendedKalmanFilter or an UnscentedKalmanFilter whose readings may arrive late, each applied at the time it was taken |
| `Law` | block | Core, configuration & backend vocabulary | Turns a design into the object that your firmware ticks: `Law<kRes, float> law;` (+2 more overloads) |
| `law_crc` | function | Core, configuration & backend vocabulary | Computes the CRC-32 of a design's values in `T`, the scalar its `Law<kRes, T>` deploys in, for firmware to report and a review to compare with the design report |
| `law_family` | block | Trajectories (motion pack, opt-in) | A cam deploys as CamFollower. Law<kRes, T> holds the table as a constant of the type, in flash; ::Tunable and ::Dense hold it as a member (+2 more overloads) |
| `LDLT` | block | Linear algebra | Holds the factors of P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| `ldlt` | function | Linear algebra | Factors a symmetric (Hermitian) A, definite or not, as P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| `ldlt_solve` | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ |
| `lead` | function | Design-time synthesis (not PWM-rate) | Designs a lead compensator that adds phase boost at crossover, deployed at Ts (+3 more overloads) |
| `lead_lag` | function | Design-time synthesis (not PWM-rate) | Designs a lead and a lag in series at one crossover frequency, deployed at Ts (+5 more overloads) |
| `LeadLagController` | block | Runtime controllers | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| `LeadLagGains` | block | Runtime controllers | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| `LeadLagResult` | block | Design-time synthesis (not PWM-rate) | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| `LeadLagSpec` | block | Runtime controllers | Specifies a lead and a lag in series at one crossover frequency |
| `LeadSpec` | block | Runtime controllers | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| `lerp` | function | Embedded helpers (controls-adjacent utilities) | Interpolates linearly between a and b by the fraction t |
| `lft` | function | LTI systems (SS / TF / ZPK / discretize) | Closes K around the last outputs and inputs of P, the lower linear fractional transformation |
| `LIMIT` | function | Embedded helpers (controls-adjacent utilities) | Clamps in to [mn, mx] (the LIMIT selection function) |
| `LimitCycle` | block | Identification on target | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| `linear_delta` | function | Robot kinematics (motion pack, opt-in) | Designs the robot from its geometry |
| `linear_modulation_voltage` | function | Motor control pack (if present) | Peak phase voltage at the linear SVPWM hexagon limit |
| `linear_screw` | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| `LinearDelta` | block | Robot kinematics (motion pack, opt-in) | Maps a linear delta's three carriage heights to its platform's position, and back |
| `LinearDeltaGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes a linear delta: its towers, its platform, its rods, and the carriages' limits |
| `LinearDeltaResult` | block | Robot kinematics (motion pack, opt-in) | Holds a checked linear delta, for LinearDelta |
| `LinearizationResult` | block | Design-time synthesis (not PWM-rate) | Holds the linearization of a nonlinear model about an operating point: the Jacobians A, B, C, and D, the point, the drift ẋ = f(x_op, u_op), and the status |
| `linearize` | function | Design-time synthesis (not PWM-rate) | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| `LinearizedModel` | concept | Design-time synthesis (not PWM-rate) | Carries a model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| `LinearPath` | block | Trajectories (motion pack, opt-in) | Gives the points of a straight line in space or in the plane, for a path planner |
| `LinkAttitude` | block | Robot kinematics (motion pack, opt-in) | Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns |
| `LinkAttitudeResult` | block | Robot kinematics (motion pack, opt-in) | Holds a LinkAttitude's design: the attitude filter and the frame it runs on |
| `LinkLevels` | block | Robot kinematics (motion pack, opt-in) | Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor |
| `linmod` | function | MATLAB®-style aliases (host) | MATLAB®-style nonlinear linearization about an operating point |
| `linspace` | function | Frequency-domain analysis (host) | Returns num evenly spaced values from start to end, both included: a time grid (+1 more overload) |
| `locate_zero_crossing_exact` | function | Simulation / SIL harness (host) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| `log` | function | Linear algebra | Computes the principal matrix logarithm, the X with exp(X) = A, by inverse scaling and squaring |
| `log` | function | Scalar math, complex & frames | Returns the natural logarithm ln x, and 0 for x ≤ 0 |
| `log10` | function | Scalar math, complex & frames | Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0 |
| `logm` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| `LogPolicy` | enum | Simulation / SIL harness (host) | Says how often a piecewise-LTI run records a sample |
| `logspace` | function | MATLAB®-style aliases (host) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| `LogStride` | block | Simulation / SIL harness (host) | Records every n-th integration step of a sampled simulation, and the last of each control period |
| `Lookback` | block | Observers & estimators | Sets how many steps back a late reading may reach, on `LateReadings` or `DelayedINSNavigator` |
| `loop_at_a_time_disk_margin` | function | Frequency-domain analysis (host) | Computes the disk margin of each channel of a square MIMO loop L, broken one at a time with the others closed |
| `loop_margins` | function | Design-time synthesis (not PWM-rate) | Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input (+1 more overload) |
| `loop_metrics` | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call (+1 more overload) |
| `loop_response` | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve (+1 more overload) |
| `LoopDiskMarginResult` | block | Frequency-domain analysis (host) | Holds the loop-at-a-time disk margins of a square MIMO loop, one SISO disk margin per channel |
| `LoopMargins` | block | Design-time synthesis (not PWM-rate) | Holds one loop's margins, broken at one plant input: gain, phase, and delay margins, the peak sensitivity, the balanced disk margin, and the bandwidth |
| `LoopMarginsResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and whether the closed loop is stable |
| `LoopResponseResult` | block | Frequency-domain analysis (host) | Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid |
| `LoopShape` | block | Design-time synthesis (not PWM-rate) | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| `LoopSummary` | block | Frequency-domain analysis (host) | Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity |
| `LowerTriangle` | block | Linear algebra | Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)` |
| `lowpass` | function | Filters & signal conditioning | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| `LowPass` | block | Filters & signal conditioning | Runs a Butterworth low-pass of order N, as second-order sections in series |
| `lowpass_1st` | function | Filters & signal conditioning | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| `lowpass_2nd` | function | Filters & signal conditioning | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| `LowPassResult` | block | Filters & signal conditioning | Holds a Butterworth low-pass of order N as its second-order sections, which LowPass runs |
| `lowshelf` | function | Filters & signal conditioning | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `LQFamily` | enum | Runtime controllers | Names the design an LQ law comes from, which picks the name that runs it: `LQR`, `LQI`, `LQG`, and `LQGI` run `design::state_feedback`'s, and `ADRC` runs `design::adrc`'s |
| `lqg` | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian regulator design |
| `LQG` | block | Runtime controllers | Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an estimator and no integrators |
| `LQGI` | block | Runtime controllers | Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an estimator and integrators |
| `LQGIResult` | block | Design-time synthesis (not PWM-rate) | Names the result of an LQGI design with a `KalmanNoise`: the gain on [x; ξ], the Kalman filter, and the integral action |
| `lqgreg` | function | MATLAB®-style aliases (host) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| `LQGResult` | block | Design-time synthesis (not PWM-rate) | Names the result of an LQG design with a `KalmanNoise`: the gain and the steady-state Kalman filter |
| `lqgtrack` | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| `lqi` | function | MATLAB®-style aliases (host) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| `LQI` | block | Runtime controllers | Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no estimator |
| `LQIResult` | block | Design-time synthesis (not PWM-rate) | Names the result of an LQI design: the gain on [x; ξ], with the delay states of an input delay before ξ, and the integral action |
| `lqr` | function | MATLAB®-style aliases (host) | Continuous-time LQR design (MATLAB®'s lqr) |
| `LQR` | block | Runtime controllers | Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and no estimator |
| `LQRCost` | block | Design-time synthesis (not PWM-rate) | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| `lqrd` | function | MATLAB®-style aliases (host) | Designs a sampled-data LQR from a continuous plant: ZOH dynamics and a Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| `LQRResult` | block | Design-time synthesis (not PWM-rate) | Holds the bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| `lqry` | function | MATLAB®-style aliases (host) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| `LQShape` | block | Runtime controllers | Lists the sizes of an LQ controller, such as its states, inputs, and integrators, and its optional features |
| `lsim` | function | Frequency-domain analysis (host) | Computes the response of a state-space model to an input signal of your own, sampled on the grid (+1 more overload) |
| `lsiminfo` | function | MATLAB®-style aliases (host) | Measures the transient characteristics of a signal (MATLAB®'s lsiminfo): analysis::response_info |
| `lsimplot` | function | Simulation / SIL harness (host) | Plot a forced (lsim) simulation, one trace per output |
| `LsimResult` | block | Frequency-domain analysis (host) | Holds one response on a time grid: its outputs and its states |
| `lu` | function | Linear algebra | Factors PA = LU with partial pivoting: L unit lower triangular, U upper triangular |
| `lu_solve` | function | Linear algebra | Solves AX = B for a square A by LU with partial pivoting |
| `LuGre` | block | LTI systems (SS / TF / ZPK / discretize) | Runs a dynamic friction model, with presliding and breakaway as well as steady sliding |
| `LUT1D` | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value from a table of increasing breakpoints in one dimension |
| `LUT2D` | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| `LUT3D` | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| `lut_segment` | function | Embedded helpers (controls-adjacent utilities) | Returns the index of the interpolation segment that contains x |
| `lyap` | function | Design-time synthesis (not PWM-rate) | Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0 |
| `lyap` | function | MATLAB®-style aliases (host) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| `lyapchol` | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| `lyapunov_cholesky` | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR |
| `madgwick` | function | Observers & estimators | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| `MadgwickFilter` | block | Observers & estimators | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or the first two alone, by gradient descent |
| `MadgwickGains` | block | Observers & estimators | Gives the gain β of a Madgwick filter directly |
| `MadgwickResult` | block | Observers & estimators | Holds a Madgwick filter design: its gain β, and whether and why it failed |
| `MadgwickSpec` | block | Observers & estimators | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| `mag2db` | function | Scalar math, complex & frames | Converts a magnitude to decibels, 20·log₁₀(mag) |
| `mahony` | function | Observers & estimators | Designs a Mahony filter from its proportional and integral gains |
| `MahonyFilter` | block | Observers & estimators | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone |
| `MahonyGains` | block | Observers & estimators | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| `MahonyResult` | block | Observers & estimators | Holds a Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| `make1DOF` | function | MATLAB®-style aliases (host) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| `make2DOF` | function | MATLAB®-style aliases (host) | Apply 2-DOF setpoint weights on a PID design result |
| `margin` | function | MATLAB®-style aliases (host) | Gain and phase margins of a SISO loop over a frequency grid |
| `MarginResult` | block | MATLAB®-style aliases (host) | Gain/phase margins and their crossover frequencies |
| `margins_from_frf` | function | Identification on target | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| `matches_golden` | function | Frequency-domain analysis (host) | Compares a report with its committed copy at path, line by line, a carriage return at the end of a line ignored, and writes the lines that differ to err |
| `Matrix` | block | Linear algebra | Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time |
| `MatrixLike` | concept | Linear algebra | Concept for any type that provides 2D matrix-like element access |
| `MatrixLikeOf` | concept | Linear algebra | Concept for a MatrixLike type with specific dimensions |
| `max` | function | Core, configuration & backend vocabulary | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `max_iq` | function | Motor control pack (if present) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| `max_torque_at_speed` | function | Motor control pack (if present) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| `maximal_invariant_set` | function | Design-time synthesis (not PWM-rate) | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| `MeasuredDisturbance` | block | Design-time synthesis (not PWM-rate) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick |
| `Measurement` | concept | LTI systems (SS / TF / ZPK / discretize) | Models a nonlinear measurement, y = h(x, u): a callable returning y as a ColVec<NY, T> |
| `MeasurementFilter` | block | Design-time synthesis (not PWM-rate) | Puts the filter that runs on the reading in the loop the design tunes and checks |
| `MeasurementJacobian` | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| `mechanize_step` | function | Observers & estimators | Integrates one IMU sample, as read, into a navigation state, less the state's biases |
| `mechanize_step_from_corrected` | function | Observers & estimators | Integrates one IMU sample, its biases already taken off, into a navigation state |
| `MedianFilter` | block | Filters & signal conditioning | Removes spikes from a signal by taking the median of its last N samples |
| `mhe` | function | Observers & estimators | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+2 more overloads) |
| `MHE` | block | Observers & estimators | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| `MHEResult` | block | Observers & estimators | Holds a moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| `MHEShape` | block | Observers & estimators | Lists the sizes of a moving-horizon estimator, such as its states, readings, and window, and its optional features |
| `middlebrook` | function | Frequency-domain analysis (host) | Tests a source and a load for stability together by Middlebrook's criterion, from their impedances |
| `MiddlebrookResult` | block | Frequency-domain analysis (host) | Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances |
| `min` | function | Core, configuration & backend vocabulary | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| `MinimalRealizationResult` | block | Design-time synthesis (not PWM-rate) | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| `MinimalZPKResult` | block | Design-time synthesis (not PWM-rate) | Holds a zero-pole-gain model with its matching pole-zero pairs cancelled, and the number of pairs |
| `MinMax` | block | Core, configuration & backend vocabulary | Holds the least and the greatest value, as minmax returns them, under a pair's names |
| `minmax` | function | Core, configuration & backend vocabulary | Ordered {min, max} pair returned by value (+1 more overload) |
| `minreal` | function | Design-time synthesis (not PWM-rate) | Removes the uncontrollable and unobservable modes of a model (+1 more overload) |
| `minreal` | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::minreal, with its default tolerance √ε (+1 more overload) |
| `mix` | function | LTI systems (SS / TF / ZPK / discretize) | Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ (+1 more overload) |
| `mix_outputs` | function | LTI systems (SS / TF / ZPK / discretize) | Combines a model's outputs into one, y = Σ αⱼ·yⱼ |
| `modal_form` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to its real modal form: A block diagonal, one block per mode |
| `ModeExtractorResult` | block | Identification on target | Holds the peaks or the valleys of a measured frequency response, at most MaxModes of them |
| `ModeExtractorSpec` | block | Identification on target | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| `ModelReductionMethod` | enum | Design-time synthesis (not PWM-rate) | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| `modified_sine_rise` | function | Trajectories (motion pack, opt-in) | Returns a modified-sine rise, whose low peak velocity suits a heavy follower |
| `modified_trapezoid_rise` | function | Trajectories (motion pack, opt-in) | Returns a modified-trapezoid rise, which has the lowest peak acceleration of the standard rises |
| `modred` | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| `modulation_duty_cycles` | function | Motor control pack (if present) | Carrier-based VSI duty cycles from an αβ voltage command |
| `modulation_index` | function | Motor control pack (if present) | Modulation index relative to the linear SVPWM circle |
| `modulation_zero_sequence` | function | Motor control pack (if present) | Zero-sequence for any PwmScheme |
| `Modulator` | block | Motor control pack (if present) | Thin scheme-holding wrapper for FOC / deploy paths |
| `MotionProfile` | concept | Trajectories (motion pack, opt-in) | Requires a planned move that a Trajectory can play: `eval(t)` over [0, duration], `success`, and `status` |
| `motor_constant` | function | Motor control pack (if present) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| `mount` | function | Robot kinematics (motion pack, opt-in) | Mounts an arm on the end of another chain, such as a second robot on the first one's flange (+1 more overload) |
| `MoveGroupResult` | block | Trajectories (motion pack, opt-in) | Holds the moves of several axes that start and finish together, for one Trajectory to play |
| `MovingAverage` | block | Filters & signal conditioning | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| `mpc` | function | Design-time synthesis (not PWM-rate) | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+2 more overloads) |
| `MPC` | block | Runtime controllers | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| `MPCArtifacts` | block | Runtime controllers | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| `MPCCost` | block | Runtime controllers | Weights an MPC's output error, its moves, and each input's distance from its target |
| `MPCHorizonSuggestion` | block | Runtime controllers | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| `MPCResult` | block | Design-time synthesis (not PWM-rate) | Holds an MPC design, which damp::MPC runs: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with |
| `MPCShape` | block | Runtime controllers | Lists the sizes of an MPC, such as its states, inputs, horizons, and limited outputs, and its optional features |
| `mstogi` | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `MSTOGI` | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| `multi_sine` | function | Identification on target | Designs a multi-sine from its table of tones, at the sample period Ts |
| `MultiSine` | block | Identification on target | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| `MultiSineResult` | block | Identification on target | Holds the design of a multi-sine: its spec, its period, and whether and why it failed |
| `MultiSineSpec` | block | Identification on target | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| `MultiTurn` | block | Scalar math, complex & frames | Holds an angle over many turns as an int64 count of 2⁻³² turn, exact over ±2³¹ turns |
| `MUX` | function | Embedded helpers (controls-adjacent utilities) | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| `NavFrame` | enum | Observers & estimators | Selects the local level navigation frame: NED, the default, or ENU |
| `nearbyint` | function | Scalar math, complex & frames | Rounds x to the nearest integer, ties to even |
| `ned_from_enu` | function | Observers & estimators | Converts an ENU vector to NED |
| `ned_from_geodetic` | function | Observers & estimators | Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding |
| `needs` | block | Design-time synthesis (not PWM-rate) | A kind of option that needs others, an entry of a design's option_set: the design takes the kind Kind, and a call that gives an option of it gives one of each of Needed too |
| `negative_sequence_ab` | function | Filters & signal conditioning | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `nichols` | function | Frequency-domain analysis (host) | Builds the Nichols locus from Bode data already computed (+2 more overloads) |
| `nicholsplot` | function | Simulation / SIL harness (host) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| `NicholsPoint` | block | Frequency-domain analysis (host) | Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency |
| `NicholsResult` | block | Frequency-domain analysis (host) | Holds a loop's locus on the Nichols chart over a grid |
| `NLMSFilter` | block | Filters & signal conditioning | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| `NLMSSpec` | block | Filters & signal conditioning | Sets the length and the adaptation rate of an NLMSFilter |
| `nmpc` | function | Design-time synthesis (not PWM-rate) | Designs a nonlinear MPC, which plans ahead on the plant's nonlinear equations, inside its limits, on every tick |
| `NMPC` | block | Runtime controllers | Runs a nonlinear MPC, which plans ahead on the plant's nonlinear equations on every tick |
| `NMPCResult` | block | Design-time synthesis (not PWM-rate) | Holds the design of a nonlinear MPC: the model, the cost of a step and of the plan's end, and the limits |
| `NMPCShape` | block | Runtime controllers | Lists the sizes of a nonlinear MPC: its states, inputs, horizon, and limits |
| `NoEstimator` | block | Runtime controllers | Stands for the estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| `noisy` | function | Simulation / SIL harness (host) | Returns the output map read with Gaussian noise of standard deviation sigma on each reading |
| `NoisyOutput` | block | Simulation / SIL harness (host) | Reads an output map with Gaussian noise on each reading; `noisy` returns one |
| `norm` | function | MATLAB®-style aliases (host) | MATLAB® alias for the H2 system norm norm(sys,2) |
| `norm_h2` | function | Frequency-domain analysis (host) | Computes the H2 norm of a stable state-space model, the RMS of its output under white noise |
| `norm_hinf` | function | Frequency-domain analysis (host) | Computes the H∞ norm of a stable state-space model, the peak of its largest singular value over frequency, and where it peaks |
| `notch` | function | Filters & signal conditioning | Designs the continuous notch, for an analysis in s (+1 more overload) |
| `null` | function | MATLAB®-style aliases (host) | Computes an orthonormal null-space basis (MATLAB®'s null): an optional, empty when the SVD fails |
| `null_space` | function | Linear algebra | Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD |
| `null_space_from_svd` | function | Linear algebra | Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does |
| `NullSpace` | block | Linear algebra | Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors` |
| `nyquist` | function | Frequency-domain analysis (host) | Computes the Nyquist curve of a SISO state-space loop over a grid (+1 more overload) |
| `nyquistplot` | function | Simulation / SIL harness (host) | Plot a Nyquist locus with the -1 critical point marked |
| `NyquistPoint` | block | Frequency-domain analysis (host) | Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1 |
| `NyquistResult` | block | Frequency-domain analysis (host) | Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1 |
| `observability_gramian` | function | Design-time synthesis (not PWM-rate) | Computes the observability Gramian W_o of a model, in its time domain |
| `observability_matrix` | function | Design-time synthesis (not PWM-rate) | Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹] |
| `observability_staircase` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to observability staircase form, its observable part split off by an orthogonal transform |
| `observable_canonical_form` | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to observable canonical form: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| `observer` | function | Observers & estimators | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| `ObserverGain` | block | Observers & estimators | Gives a filter's innovation gain M directly, in place of a noise or poles |
| `ObserverJordanPoles` | block | Observers & estimators | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| `ObserverPoles` | block | Observers & estimators | Places a filter's error poles, as a Luenberger observer's, in place of a KalmanNoise's Kalman gain |
| `ObserverResult` | block | Observers & estimators | Holds a filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| `ObserverShape` | block | Observers & estimators | Lists the sizes of a Kalman filter or an observer: its states, inputs, readings, and disturbances |
| `obsv` | function | MATLAB®-style aliases (host) | MATLAB® short alias for observability_matrix (+1 more overload) |
| `obsvf` | function | MATLAB®-style aliases (host) | Returns a model's observability staircase form, its orthogonal transform, and its rank (MATLAB®'s obsvf(A, B, C)) |
| `OffDelayTimer` | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| `on_boundary_band` | function | Design-time synthesis (not PWM-rate) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| `OnDelayTimer` | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| `one_norm` | function | Linear algebra | Computes the one-norm ‖A‖₁ of a square matrix, its largest absolute column sum |
| `one_of` | block | Design-time synthesis (not PWM-rate) | Kinds of option that exclude each other, an entry of a design's option_set: the design takes each, and a call gives at most one option of them |
| `ones` | function | MATLAB®-style aliases (host) | N×N matrix of ones |
| `OperatingPoint` | block | LTI systems (SS / TF / ZPK / discretize) | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| `OptimumLimits` | block | Runtime controllers | Bounds an extremum-seeking controller's estimate û of the optimum |
| `option` | function | Design-time synthesis (not PWM-rate) | The option of the kind Kind among opts, or fallback when none is |
| `option_kind_of` | block | Design-time synthesis (not PWM-rate) | The kind O names (`using option_kind = …;`), else void: no option (+1 more overload) |
| `option_set` | block | Design-time synthesis (not PWM-rate) | The kinds of option a design takes, each design's list in one place (`using fn_options = option_set<…>;`): check<Opts...>() refuses, at compile time, a number, an option of no listed kind, a kind given twice (at_most_one), two options of a group (one_of, refuse_together), and an option without one that it needs (needs, refuse_unmet) |
| `optional` | block | Core, configuration & backend vocabulary | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) (+1 more overload) |
| `OptionOf` | concept | Design-time synthesis (not PWM-rate) | Names the kind `Kind` as its own, which makes it an option of that kind: `using option_kind = Kind;` |
| `OptionPick` | block | Design-time synthesis (not PWM-rate) | A type carried as a value, so that a fold over a call's options can pick one (option_t) |
| `OrientationEstimate` | block | Observers & estimators | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| `OuterOutputs` | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}` |
| `output_inverse` | function | Design-time synthesis (not PWM-rate) | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| `OutputDelay` | block | LTI systems (SS / TF / ZPK / discretize) | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output |
| `OutputDisturbance` | block | Design-time synthesis (not PWM-rate) | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings (+1 more overload) |
| `OutputInverse` | block | Design-time synthesis (not PWM-rate) | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| `OutputInverseResult` | block | Design-time synthesis (not PWM-rate) | Holds the stable inverse of a discrete model over a preview of NP output samples |
| `OutputLimits` | block | Runtime controllers | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default |
| `OutputRun` | concept | Frequency-domain analysis (host) | Matches a run with a time vector and output vectors: a SimulationResult, an LsimResult, a hybrid, or a two-rate run |
| `pade` | function | MATLAB®-style aliases (host) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| `pade_delay_1st` | function | Filters & signal conditioning | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| `pade_delay_2nd` | function | Filters & signal conditioning | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| `panel_color` | function | Simulation / SIL harness (host) | Plotly default colorway entry for index i within a single subplot |
| `panel_legend` | function | Simulation / SIL harness (host) | Per-panel legend box just right of a stacked subplot band |
| `panel_legend_id` | function | Simulation / SIL harness (host) | Returns the legend id of a subplot row (1-based): "legend", "legend2", … |
| `panel_x_domain` | function | Simulation / SIL harness (host) | Horizontal domain for stacked multi-panel x-axes |
| `Parallel` | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| `parallel` | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in parallel: one input to both, their outputs summed (+1 more overload) |
| `parameter_drift_monitor` | function | Identification on target | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts (+1 more overload) |
| `parameter_estimator` | function | Identification on target | Designs an estimator of a plant's physical parameters, such as a mass and a friction, that runs beside its loop on the inputs and the readings |
| `ParameterDriftMonitor` | block | Identification on target | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| `ParameterDriftMonitorResult` | block | Identification on target | Holds a residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| `ParameterDriftMonitorSpec` | block | Identification on target | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| `ParameterEstimator` | concept | Core, configuration & backend vocabulary | Estimates physical parameters of a model of known structure online (a grey box), and says when to trust them |
| `ParameterEstimatorResult` | block | Identification on target | Holds a parameter estimator's design: its model function, and its filter's noise and start on [x; θ] |
| `ParameterLimits` | block | Identification on target | Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update |
| `ParameterWalk` | block | Identification on target | Says how fast each estimated parameter may drift, as the density of a random walk |
| `park_transform` | function | Scalar math, complex & frames | Rotates αβ quantities into the dq frame at the electrical angle θ (Park) (+2 more overloads) |
| `PathSpeeds` | block | Trajectories (motion pack, opt-in) | Sets the tool's speed along the path at each end of a design::topp move, at rest where left out |
| `PatternEntry` | enum | Linear algebra | Says what an entry of a sparsity pattern is known to be at compile time |
| `PatternMatrix` | block | Linear algebra | Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1 |
| `PatternMeasurement` | concept | LTI systems (SS / TF / ZPK / discretize) | Returns C = ∂h/∂x from a Measurement's jacobian(x, u) as an NY × NX PatternMatrix, its zeros and ones known at compile time and the other entries computed at (x, u), or as a ConstMatrix |
| `PController` | block | Runtime controllers | Names the proportional controller, a `PIDController` without an integral or a derivative |
| `PDController` | block | Runtime controllers | Names the PD controller, a `PIDController` without an integral |
| `peaking` | function | Filters & signal conditioning | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs (+1 more overload) |
| `per_channel` | function | Design-time synthesis (not PWM-rate) | Lists one part for each channel of a law with several commands or references, in the channels' order |
| `PerChannel` | block | Runtime controllers | Runs a filter for each entry of a vector, as `design::per_channel` lists them |
| `PerChannelResult` | block | Design-time synthesis (not PWM-rate) | Holds one part for each channel of a law, in the channels' order |
| `Periodic` | block | Embedded helpers (controls-adjacent utilities) | Fires once per elapsed period |
| `periodic_spline` | function | Trajectories (motion pack, opt-in) | Designs the periodic spline of either order |
| `phase_margin_from_damping_ratio` | function | Design-time synthesis (not PWM-rate) | Converts a damping ratio to the phase margin of the second-order loop that has it |
| `phase_margin_unwrapped` | function | Frequency-domain analysis (host) | Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped |
| `PhaseUnwrapper` | block | Embedded helpers (controls-adjacent utilities) | Counts whole periods from successive phase readings, without a hardware counter |
| `PIController` | block | Runtime controllers | Names the PI controller, a `PIDController` without a derivative |
| `pid` | function | Design-time synthesis (not PWM-rate) | Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts (+8 more overloads) |
| `pid` | function | MATLAB®-style aliases (host) | MATLAB®-style parallel-form continuous PID constructor |
| `PIDController` | block | Runtime controllers | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| `PIDGains` | block | Runtime controllers | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| `PIDMode` | enum | Runtime controllers | Picks the terms a `PIDController` computes |
| `PIDResult` | block | Design-time synthesis (not PWM-rate) | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| `pidstd` | function | MATLAB®-style aliases (host) | Standard-form continuous PID constructor (1-DOF) |
| `pidstd2` | function | MATLAB®-style aliases (host) | Standard-form continuous 2-DOF PID constructor |
| `pidtune` | function | MATLAB®-style aliases (host) | Tunes a PID on the plant sys at the crossover ωc (MATLAB®'s pidtune): a 60° PID, the continuous gains |
| `PiecewiseAffineLaw` | block | Runtime controllers | Runs an explicit MPC: finds the region that the state and the reference are in, and applies that region's gains, u = F·θ + g |
| `PiecewiseAffineResult` | block | Design-time synthesis (not PWM-rate) | Holds what PiecewiseAffineLaw::evaluate returns: the law's value, the region it came from, and whether a region holds the parameter |
| `PiecewiseLTI` | block | Simulation / SIL harness (host) | Holds a switched plant's modes, each a continuous LTI model of the same sizes |
| `pinv` | function | MATLAB®-style aliases (host) | Computes the Moore–Penrose pseudoinverse (MATLAB®'s pinv): an optional, empty when the SVD fails |
| `place` | function | MATLAB®-style aliases (host) | Robust multi-input pole placement (MATLAB®'s place) |
| `PlaceResult` | block | Design-time synthesis (not PWM-rate) | Holds a placed gain: K, the achieved closed-loop poles e, and Ts |
| `PlantDisturbance` | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| `PlantModel` | concept | Design-time synthesis (not PWM-rate) | Gives a design its linear plant: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| `PlantParameterEstimator` | block | Identification on target | Runs the estimator of `design::parameter_estimator`: a plant's physical parameters, and its state, from the input applied and the readings |
| `PlatformMotion` | block | Robot kinematics (motion pack, opt-in) | Holds where a platform is and how it moves: its pose, its velocity, and its acceleration, as a motion simulator commands them |
| `pll` | function | Filters & signal conditioning | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio (+1 more overload) |
| `PLL` | block | Filters & signal conditioning | Runs a phase-locked loop, which follows the phase and the frequency of a single-phase or a three-phase sine |
| `PLLResult` | block | Filters & signal conditioning | Holds the design of a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| `PLLSpec` | block | Filters & signal conditioning | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| `plot_bode` | function | Simulation / SIL harness (host) | Plot Bode magnitude and phase as subplots |
| `plot_line` | function | Simulation / SIL harness (host) | Simple line plot of time vs value |
| `plot_simulation` | function | Simulation / SIL harness (host) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| `plot_step` | function | Simulation / SIL harness (host) | Plot step response data |
| `plot_xy` | function | Simulation / SIL harness (host) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| `plots_root_for` | function | Simulation / SIL harness (host) | Walk up from dir until a directory named "plots" is found |
| `PolarMap` | block | Robot kinematics (motion pack, opt-in) | Maps a polar machine's radius and angle to its tool's x and y, and back |
| `pole` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the open-loop poles of a system |
| `PoleInfo` | block | Frequency-domain analysis (host) | Holds a pole with its natural frequency, damping ratio, and time constant |
| `PolePlacement` | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles of a first- or second-order plant in closed form: the roots of s² + 2ζωn·s + ωn² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| `Poles` | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| `poles` | function | Frequency-domain analysis (host) | Returns the poles of a state matrix, the eigenvalues of A |
| `PoleZeroMap` | block | Frequency-domain analysis (host) | Holds the poles and zeros of a system, for a pole-zero plot |
| `poly_horner` | function | Embedded helpers (controls-adjacent utilities) | Evaluates a polynomial at x by Horner's method |
| `poly_rise` | function | Trajectories (motion pack, opt-in) | Designs the rise from 0 to a height, as its parameter goes from 0 to 1 |
| `poly_roots` | function | Frequency-domain analysis (host) | Returns the roots of a polynomial, its coefficients highest power first |
| `poly_roots` | function | LTI systems (SS / TF / ZPK / discretize) | Finds the roots of a real polynomial, its coefficients highest power first |
| `PolyRootsResult` | block | LTI systems (SS / TF / ZPK / discretize) | Roots of a real polynomial given highest power first |
| `PolyTrajectoryResult` | block | Trajectories (motion pack, opt-in) | Holds a planned polynomial move, its coefficients and its duration, for a Trajectory to play |
| `Pose` | block | Robot kinematics (motion pack, opt-in) | Holds a rigid-body pose, a translation and a unit quaternion |
| `PositionAxes` | block | Robot kinematics (motion pack, opt-in) | Selects which world components of a frame's position a reading gives |
| `positive_sequence_ab` | function | Filters & signal conditioning | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| `PositiveSequence` | block | Filters & signal conditioning | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| `Posture` | block | Robot kinematics (motion pack, opt-in) | Says where an arm with spare joints keeps them: the joint values to stay near, and what it costs each joint to be away from them |
| `pow` | function | Linear algebra | Raises a square matrix to an integer power by repeated squaring (+1 more overload) |
| `pow` | function | Scalar math, complex & frames | Returns base to a real power exponent, and 0 where that is not a real number (+1 more overload) |
| `pr` | function | Design-time synthesis (not PWM-rate) | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts (+1 more overload) |
| `prbs` | function | Identification on target | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| `PRBS` | block | Identification on target | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| `PRBSResult` | block | Identification on target | Holds the design of a PRBS: its spec, its length in chips, its period, and whether and why it failed |
| `PRBSSpec` | block | Identification on target | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| `PRController` | block | Runtime controllers | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| `predict` | function | Simulation / SIL harness (host) | Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them |
| `prefilter` | function | Design-time synthesis (not PWM-rate) | Designs a law whose reference goes through a filter first |
| `Prefilter` | block | Runtime controllers | Runs a law on a filtered reference, as `design::prefilter` designs it |
| `PrefilterResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design and the filter's on its reference, checked together |
| `prescale` | function | MATLAB®-style aliases (host) | Balances A, B, and C by a diagonal scaling of the state (MATLAB®'s prescale) |
| `PRGains` | block | Runtime controllers | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| `project_affine` | function | Design-time synthesis (not PWM-rate) | Projects a command onto linear inequalities: finds the nearest command that meets them |
| `project_box` | function | Design-time synthesis (not PWM-rate) | Clamps each channel of a command into its interval of a `Bounds` box |
| `PRResult` | block | Design-time synthesis (not PWM-rate) | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| `PRSpec` | block | Runtime controllers | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| `pseudo_inverse` | function | Linear algebra | Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD |
| `pseudo_inverse_from_svd` | function | Linear algebra | Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does |
| `PulseTimer` | block | Embedded helpers (controls-adjacent utilities) | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| `PwmScheme` | enum | Motor control pack (if present) | Carrier-based three-phase VSI modulation scheme |
| `pzmap` | function | Frequency-domain analysis (host) | Returns the poles and zeros of a SISO transfer function (+2 more overloads) |
| `pzplot` | function | Simulation / SIL harness (host) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| `QPIterations` | block | Design-time synthesis (not PWM-rate) | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time |
| `QPResult` | block | Design-time synthesis (not PWM-rate) | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| `qr` | function | Linear algebra | Factors A = QR with a thin Q, by Householder reflections |
| `QRDecomposition` | block | Linear algebra | Holds a thin QR factorization A = QR: Q with orthonormal columns, R upper triangular |
| `QuadMode` | enum | Embedded helpers (controls-adjacent utilities) | Selects how many edges of the A and B channels a decoder counts per cycle |
| `quadprog` | function | MATLAB®-style aliases (host) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| `quadratic_form` | function | Linear algebra | Returns M X Mᵀ for a symmetric X, itself symmetric to the last bit (+1 more overload) |
| `quadratic_form_in_place` | function | Linear algebra | Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can |
| `QuadratureDecoder` | block | Embedded helpers (controls-adjacent utilities) | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| `QuadraturePair` | block | Filters & signal conditioning | Holds a signal's band-passed copy and the same signal 90° behind, as `SOGI` and `MSTOGI` return them |
| `quantize` | function | Simulation / SIL harness (host) | Returns the ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| `Quaternion` | block | Scalar math, complex & frames | Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product |
| `quintic_rise` | function | Trajectories (motion pack, opt-in) | Returns a quintic rise, whose acceleration is 0 at its ends (the 3-4-5 polynomial) |
| `R_TRIG` | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge on its input (the R_TRIG block) |
| `rad2deg` | function | Scalar math, complex & frames | Converts radians to degrees, rad·180/π |
| `ramp` | function | Identification on target | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| `Ramp` | block | Identification on target | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| `RampResult` | block | Identification on target | Holds the design of a ramp: its spec, its period, and whether and why it failed |
| `RampSpec` | block | Identification on target | Sets a ramp's target, its rate, and how long the target is held |
| `RandomSource` | block | Simulation / SIL harness (host) | Draws seeded uniform and Gaussian numbers, the same stream on every toolchain |
| `RangeMonitor` | block | Embedded helpers (controls-adjacent utilities) | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| `rank` | function | Design-time synthesis (not PWM-rate) | Returns the numerical rank of a matrix, as `mat::rank` does (+1 more overload) |
| `rank` | function | Linear algebra | Computes the numerical rank of a matrix, the number of singular values above rel_tol·σₘₐₓ |
| `rank_from_svd` | function | Linear algebra | Counts the singular values of an SVD above rel_tol·σₘₐₓ: the numerical rank |
| `reading_variance` | function | Observers & estimators | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| `ReadsLimits` | concept | Core, configuration & backend vocabulary | Reads the limits on a law's command with actuator_limits(), as the design's option `ActuatorLimits`: every law does, a `constexpr` design's Law<kRes, T> too, whose limits are constants of the type |
| `real` | function | Scalar math, complex & frames | Returns the real part |
| `Recorder` | block | Simulation / SIL harness (host) | Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it |
| `RecoveryBand` | block | Frequency-domain analysis (host) | Sets the error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| `RecursiveArrival` | block | Observers & estimators | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| `RecursiveEstimator` | concept | Core, configuration & backend vocabulary | Meets the recursive filter contract: it predicts, updates, restarts, and reports itself as KalmanFilter does |
| `RedundantAnalogPair` | block | Embedded helpers (controls-adjacent utilities) | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| `ReferenceFrame` | block | Observers & estimators | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU |
| `refuse_known_option` | function | Design-time synthesis (not PWM-rate) | The refusal of an option Given of one of the library's kinds by a design that takes the kinds Kinds, with a message that names the option's type and the designs that take it, or where the call takes it instead |
| `refuse_option` | function | Design-time synthesis (not PWM-rate) | The refusal of the option Given by a design that takes the kinds `Kinds`: does not compile, and its error names both |
| `refuse_together` | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, an option of the kind A beside one of the kind B, two of a group (one_of), when Opts hold both, with the pair's message: what each does, and which to give |
| `refuse_unmet` | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, an option without one that it needs, Need the entry that says so (needs), when Opts leave it out, with the relation's message: why it is needed, and what to add |
| `refuse_without_ts` | function | Design-time synthesis (not PWM-rate) | Refuses, at compile time, a call of a sampled design without its sample time |
| `reg` | function | MATLAB®-style aliases (host) | Form the observer-based compensator y → u from a plant, K, and L |
| `relay_test` | function | Identification on target | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits (+1 more overload) |
| `RelayAutotuneOutput` | block | Identification on target | Holds what one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| `RelayAutotuner` | block | Identification on target | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| `RelayTestResult` | block | Identification on target | Holds a relay test's design: the relay, the experiment around it, and whether and why it failed |
| `RelayTestSpec` | block | Identification on target | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| `repetitive` | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its harmonics, deployed at Ts (+1 more overload) |
| `RepetitiveController` | block | Runtime controllers | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| `RepetitiveGains` | block | Runtime controllers | Holds a repetitive controller's period, learning gain, robustness filter, and phase lead, which `RepetitiveController` retunes at run time |
| `RepetitiveResult` | block | Design-time synthesis (not PWM-rate) | Holds a repetitive controller's design: its gains, its sample period, and its status |
| `RepetitiveSpec` | block | Runtime controllers | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead |
| `ReportsCommand` | concept | Core, configuration & backend vocabulary | Reports the command that a law's last tick returned: last_command() |
| `ReportsUpdateStatus` | concept | Core, configuration & backend vocabulary | Reports what the last measurement update of an estimator, or of a law that runs on one, did: last_status() |
| `ReportsValidity` | concept | Core, configuration & backend vocabulary | Says whether a law runs: valid() is false when it was built from a design it refuses |
| `Require` | block | Design-time synthesis (not PWM-rate) | Refuses a design whose loop misses the margins given, with DesignStatus::margins_not_met |
| `resample` | function | LTI systems (SS / TF / ZPK / discretize) | Resamples a model discretized by ZOH at a new sample time (d2d) |
| `rescale` | function | Embedded helpers (controls-adjacent utilities) | Maps x linearly from the input range onto the output range |
| `ResetsEstimate` | concept | Core, configuration & backend vocabulary | Restarts an estimator from an estimate and its covariance: reset(x0, P0) returns a bool, false with nothing changed for an estimate that is not finite or a P₀ that is not a covariance |
| `ResidualMeasurement` | concept | LTI systems (SS / TF / ZPK / discretize) | Forms a Measurement's own innovation: h.residual(y, y_hat) → the reading's y less the predicted y_hat, as a ColVec<NY, T> |
| `ResonanceSpec` | block | Filters & signal conditioning | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| `ResonantMode` | block | Identification on target | Holds one resonance or anti-resonance of a measured frequency response |
| `response_info` | function | Frequency-domain analysis (host) | Measures a response in a run: a channel's extremes over a window, and its settling to y_final (+1 more overload) |
| `ResponseInfo` | block | Frequency-domain analysis (host) | Holds the numbers of a response that settles: its extremes and its settling time |
| `RestTolerance` | block | Design-time synthesis (not PWM-rate) | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| `revolute_angle_about_axis` | function | Robot kinematics (motion pack, opt-in) | Returns the signed angle of a revolute joint about a known axis, from the orientations of its two links |
| `RingDownFitResult` | block | Identification on target | Holds a ring-down fit: the mode, the level it swings about, the residual, and whether and why the fit failed |
| `RiseSamples` | block | Trajectories (motion pack, opt-in) | Holds a rise law sampled into the knots of a cam table (`design::sample_rise_law`) |
| `RisingEdge` | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge: returns true on the tick x goes from false to true |
| `RK23` | block | Simulation / SIL harness (host) | Bogacki-Shampine 2(3) adaptive integrator |
| `RK3` | block | Simulation / SIL harness (host) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| `RK4` | block | Simulation / SIL harness (host) | Classical 4th-order Runge-Kutta (RK4) integrator |
| `rlocus` | function | Frequency-domain analysis (host) | Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid (+1 more overload) |
| `rlocusplot` | function | Simulation / SIL harness (host) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| `rls` | function | Identification on target | Designs a recursive least squares estimator for NP parameters, updated every Ts (+1 more overload) |
| `RLS` | block | Identification on target | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| `RLSGains` | block | Identification on target | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| `RLSResult` | block | Identification on target | Holds a recursive least squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| `RLSState` | block | Identification on target | Holds an RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| `RootLocusResult` | block | Frequency-domain analysis (host) | Holds a root locus: the closed-loop poles at each gain of a grid |
| `rotary_delta` | function | Robot kinematics (motion pack, opt-in) | Designs the robot from its geometry |
| `rotary_gearbox` | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a rotary joint behind a gearbox |
| `RotaryDelta` | block | Robot kinematics (motion pack, opt-in) | Maps a rotary delta's three servo angles to its platform's position, and back |
| `RotaryDeltaGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes a rotary delta: its two platforms, its arms, its rods, and the servos' limits |
| `RotaryDeltaResult` | block | Robot kinematics (motion pack, opt-in) | Holds a checked rotary delta, for RotaryDelta |
| `RowVec` | block | Linear algebra | Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript |
| `RowView` | block | Linear algebra | Reads and writes one row of a matrix in place, made by `A.row(i)` |
| `RS` | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| `RunChannel` | concept | Frequency-domain analysis (host) | Matches a channel of a run: an output's index, or a StateIndex |
| `SamePrecision` | concept | Linear algebra | Mixes two matrix element types in one operator without rounding: equal, or a real and the complex of its own precision |
| `sample_rise_law` | function | Trajectories (motion pack, opt-in) | Samples one rise over a stretch of the leader's travel (+1 more overload) |
| `samples` | function | Simulation / SIL harness (host) | Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others |
| `ScalarEstimate` | block | Observers & estimators | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| `scale_by_pow2` | function | Linear algebra | Multiply x by 2^exp (+1 more overload) |
| `scaled_deadband` | function | Embedded helpers (controls-adjacent utilities) | Applies a center dead zone and rescales the remaining range back to full span |
| `scara_arm` | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its links and its slide |
| `SCARAGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes the links of a series SCARA, for design::scara_arm |
| `schedule` | function | Design-time synthesis (not PWM-rate) | Designs a table of designs over one scheduling variable, one at each grid point, for a law that interpolates their gains, or for an MPC switches between them |
| `Scheduled` | block | Runtime controllers | Runs a gain schedule: interpolates the gains as the variable you measure moves, or for an MPC switches to the nearest design |
| `ScheduleResult` | block | Design-time synthesis (not PWM-rate) | Holds a table of designs over one scheduling variable, from design::schedule: the grid points, a design at each, and whether every one succeeded |
| `schroeder_multi_sine` | function | Identification on target | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| `ScurveResult` | block | Trajectories (motion pack, opt-in) | Holds a planned S-curve move, its phases of constant jerk, for a Trajectory to play |
| `ScurveSegment` | block | Trajectories (motion pack, opt-in) | Holds one phase of an S-curve, of constant jerk, with the state at its start |
| `SE3` | block | Scalar math, complex & frames | Names `Transform4` by its group, SE(3) |
| `second_order_sections` | function | Filters & signal conditioning | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| `SecondOrderSectionsResult` | block | Filters & signal conditioning | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| `SecondOrderSpec` | block | Filters & signal conditioning | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| `SEL` | function | Embedded helpers (controls-adjacent utilities) | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| `select` | function | LTI systems (SS / TF / ZPK / discretize) | Takes the channel of a model from one input to one output, y_iy / u_iu |
| `select_nearest` | function | Robot kinematics (motion pack, opt-in) | Picks, of several joint sets that reach one target, the one nearest a reference |
| `Separation` | block | Design-time synthesis (not PWM-rate) | Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop |
| `septic_rise` | function | Trajectories (motion pack, opt-in) | Returns a septic rise, whose acceleration and jerk are 0 at its ends (the 4-5-6-7 polynomial) |
| `SequenceComponents` | block | Scalar math, complex & frames | Holds the zero-, positive-, and negative-sequence phasors of a three-phase set |
| `serial_arm` | function | Robot kinematics (motion pack, opt-in) | Designs the arm from its Denavit–Hartenberg table |
| `serial_arm_pose` | function | Robot kinematics (motion pack, opt-in) | Designs a filter that estimates an arm's joints from an IMU on each link |
| `SerialArm` | block | Robot kinematics (motion pack, opt-in) | Solves the forward and inverse kinematics and the Jacobian of a serial arm of N joints |
| `SerialArm6` | block | Robot kinematics (motion pack, opt-in) | Names a SerialArm with six joints, a 6R industrial arm |
| `SerialArmPoseFilter` | block | Robot kinematics (motion pack, opt-in) | Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has |
| `SerialArmPoseResult` | block | Robot kinematics (motion pack, opt-in) | Holds an arm-pose filter's design: the chain, the joints' noise and start, and what its options gave |
| `SerialArmResult` | block | Robot kinematics (motion pack, opt-in) | Holds a serial arm's checked chain, for SerialArm |
| `series` | function | Design-time synthesis (not PWM-rate) | Designs a law whose command goes through a filter, then through the actuator's limits |
| `series` | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in series, sys1 first: u → sys1 → sys2 → y (+1 more overload) |
| `Series` | block | Runtime controllers | Runs a law, a filter on its command, and the actuator's limits, as `design::series` designs them |
| `SeriesResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the filter's on its command, and the limits after the filter, checked together |
| `ServoAxis` | block | Embedded helpers (controls-adjacent utilities) | Converts between one axis's joint units and its drive (motor) units |
| `ServoBank` | block | Embedded helpers (controls-adjacent utilities) | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| `ServoCommand` | block | Embedded helpers (controls-adjacent utilities) | Holds the position, velocity, and torque setpoints of one servo drive axis |
| `set_block` | function | Linear algebra | Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template |
| `set_entry` | block | Design-time synthesis (not PWM-rate) | An entry of an option_set, a kind: the kinds it stands for, itself, and its check, at most one option of it (+2 more overloads) |
| `SetpointWeights` | block | Design-time synthesis (not PWM-rate) | Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward |
| `SettlingBand` | block | Frequency-domain analysis (host) | Sets the band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| `sgn` | function | Scalar math, complex & frames | Returns the sign of val as an int: −1, 0, or 1 |
| `shaper_capacity` | function | Trajectories (motion pack, opt-in) | The longest delay of an input shaper's Law: the design's. One made at start-up has none to give the type, and does not compile |
| `shaper_set` | function | Trajectories (motion pack, opt-in) | The impulses of the design r: nullopt for a failed one, or one whose longest delay is past max_delay |
| `ShaperSet` | block | Trajectories (motion pack, opt-in) | An InputShaper's impulses: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. None, in a shaper without a design |
| `sigma` | function | Frequency-domain analysis (host) | Computes the singular values of a state-space model's response over a grid, MIMO or SISO (+1 more overload) |
| `sigmaplot` | function | Simulation / SIL harness (host) | Plot singular-value frequency response (log frequency, dB) |
| `SigmaPoint` | block | Frequency-domain analysis (host) | Holds the singular values of G(jω) at one frequency |
| `SigmaPoints` | block | Observers & estimators | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| `SigmaResult` | block | Frequency-domain analysis (host) | Holds a model's singular values over a grid, and finds the peak of the largest |
| `Signal` | block | Simulation / SIL harness (host) | Holds a signal recorded from inside a tick: a value each time the tick wrote it |
| `SignalNames` | block | Simulation / SIL harness (host) | Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| `SignalRange` | block | Embedded helpers (controls-adjacent utilities) | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| `SignalSource` | concept | Core, configuration & backend vocabulary | Generates a signal on its own clock: u = step() each tick, finished when done() |
| `SIMC` | block | Design-time synthesis (not PWM-rate) | Tunes a PID on an FOPDT model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)), with the hold's half period in L |
| `similarity_transform` | function | LTI systems (SS / TF / ZPK / discretize) | Changes a model's state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| `simulate` | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that acts at every solver step |
| `simulate_cached_zoh` | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps (+1 more overload) |
| `simulate_cached_zoh_multirate` | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step |
| `simulate_discrete` | function | Simulation / SIL harness (host) | Simulates a discrete LTI plant under a law that acts once per step |
| `simulate_discrete_nonlinear` | function | Simulation / SIL harness (host) | Simulates a nonlinear plant that is discrete as written, x[k+1] = f(k, x[k], u[k]), under a law |
| `simulate_lti` | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a law that acts at every solver step |
| `simulate_lti_siso` | function | Simulation / SIL harness (host) | Simulates a continuous SISO LTI plant under a SISO law that ticks every Ts, with a constant reference |
| `simulate_multirate` | function | Simulation / SIL harness (host) | Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it |
| `simulate_piecewise_lti` | function | Simulation / SIL harness (host) | Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them |
| `simulate_sampled` | function | Simulation / SIL harness (host) | Simulates a continuous plant under a law that ticks every Ts, its command held between ticks |
| `simulate_state_feedback` | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that reads the whole state |
| `simulate_two_rate` | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference |
| `simulate_two_rate_lti` | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous LTI plant |
| `SimulationPlotOpts` | block | Simulation / SIL harness (host) | What plot_simulation names and draws beside the runs' own traces |
| `SimulationResult` | block | Simulation / SIL harness (host) | Holds a closed-loop simulation's run: its times, states, outputs, and inputs, and what each tick read and returned |
| `sin` | function | Linear algebra | Computes the matrix sine sin(A) by scaling and the double-angle formulas |
| `sin` | function | Scalar math, complex & frames | Returns the sine of an angle x in radians |
| `sincos` | function | Linear algebra | Computes sin(A) and cos(A) together, for about the cost of one |
| `SinCos` | block | Scalar math, complex & frames | Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos` |
| `sincos` | function | Scalar math, complex & frames | Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call |
| `sincos_turns` | function | Scalar math, complex & frames | Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos` (+1 more overload) |
| `SinCosCalibration` | block | Embedded helpers (controls-adjacent utilities) | Holds the gain and offset trims of a sine and cosine channel pair |
| `SinCosSample` | block | Embedded helpers (controls-adjacent utilities) | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| `SinglePhase` | block | Filters & signal conditioning | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| `SinglePhasePLL` | block | Filters & signal conditioning | Locks to the phase and the frequency of a single-phase signal |
| `singular_values` | function | Linear algebra | Computes the singular values of a matrix, without the singular vectors U and V |
| `SingularValuesResult` | block | Linear algebra | Holds the singular values of a matrix, without U and V |
| `sinh` | function | Linear algebra | Computes the matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| `SISOController` | concept | Core, configuration & backend vocabulary | Computes a scalar command from a reference and a reading, at a fixed rate: u = step(r, y) |
| `SISOLaw` | concept | Core, configuration & backend vocabulary | Meets the whole SISO runtime contract: a SISOController that reads its limits, tracks, reports its command, and says whether it runs |
| `SISOModel` | concept | LTI systems (SS / TF / ZPK / discretize) | Takes a `StateSpace` of one input and one output, of any order and scalar |
| `SISOTracking` | concept | Core, configuration & backend vocabulary | Hands a SISO law over without a bump: track(u, r, y) runs in place of step(r, y) while another source drives the plant, u the input it applies |
| `six_step_duty_cycles` | function | Motor control pack (if present) | Classical six-step (full-wave) duty pattern from the αβ angle |
| `six_step_fundamental_voltage` | function | Motor control pack (if present) | Six-step (square-wave) fundamental peak phase voltage |
| `SlackWeight` | block | Runtime controllers | Prices the violation of an MPC's soft limits against the rest of its cost |
| `SlewLimiter` | block | Embedded helpers (controls-adjacent utilities) | Limits how fast a value may follow its target |
| `smc` | function | Design-time synthesis (not PWM-rate) | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts (+1 more overload) |
| `SMCController` | block | Runtime controllers | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| `SMCGains` | block | Runtime controllers | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| `SMCResult` | block | Design-time synthesis (not PWM-rate) | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `smith_predictor` | function | Design-time synthesis (not PWM-rate) | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+2 more overloads) |
| `SmithPredictor` | block | Runtime controllers | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| `SmithPredictorResult` | block | Design-time synthesis (not PWM-rate) | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| `smooth_sign` | function | Scalar math, complex & frames | Returns a smoothed sign of x: an odd quintic through ±width, exactly ±1 outside it |
| `SmoothingResult` | block | Simulation / SIL harness (host) | Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them |
| `SnapLimit` | block | Trajectories (motion pack, opt-in) | Smooths an S-curve further, by limiting its snap, the rate of its jerk, which otherwise steps |
| `SnapLimitedResult` | block | Trajectories (motion pack, opt-in) | Holds a planned snap-limited S-curve, its phases of constant snap, for a Trajectory to play |
| `SnapSegment` | block | Trajectories (motion pack, opt-in) | Holds one phase of a snap-limited S-curve, of constant snap, with the state at its start |
| `SO3` | block | Scalar math, complex & frames | Names `DCM` by its group, SO(3) |
| `soft_sign` | function | Embedded helpers (controls-adjacent utilities) | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| `Softness` | block | Design-time synthesis (not PWM-rate) | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| `sogi` | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| `SOGI` | block | Filters & signal conditioning | Filters a sine, and gives the same sine a quarter period behind, at a frequency you set on each tick |
| `sogi_fll` | function | Filters & signal conditioning | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess (+1 more overload) |
| `SOGIFLL` | block | Filters & signal conditioning | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| `SOGIFLLResult` | block | Filters & signal conditioning | Holds the design of a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| `SOGIFLLSpec` | block | Filters & signal conditioning | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| `SOGISpec` | block | Filters & signal conditioning | Sets a generalized integrator's center frequency and damping gain |
| `Solution` | block | Robot kinematics (motion pack, opt-in) | Holds the answer of a kinematic solve, true where its status is ok |
| `SolutionStatus` | enum | Robot kinematics (motion pack, opt-in) | Names how a kinematic solve ended |
| `solve` | function | Linear algebra | Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise (+2 more overloads) |
| `solve_miqp` | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program whose marked variables must be integers |
| `solve_qp` | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program under inequality constraints (+1 more overload) |
| `solve_qp_admm` | function | Design-time synthesis (not PWM-rate) | Solves a convex quadratic program to a set tolerance by ADMM |
| `solve_qp_interior_point` | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program by an interior-point method |
| `SolveResult` | block | Simulation / SIL harness (host) | Holds an ODE solve's times and states, and whether it reached the end of its span |
| `SparsityPattern` | block | Linear algebra | Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time |
| `spec_set` | block | Design-time synthesis (not PWM-rate) | The kinds a design takes in its spec's slot, the argument after the plant (and Ts), each design's list in one place (`using fn_spec = spec_set<…>;`): check() refuses, at compile time, an argument of no listed kind there, bare braces (Unspelled) included |
| `specific_force_at_rest` | function | Observers & estimators | Returns the specific force that an accelerometer at rest reads in an orientation |
| `SphericalWristGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes the links of a 6R elbow arm with a spherical wrist, for design::arm_spherical_wrist |
| `SplineResult` | block | Trajectories (motion pack, opt-in) | Holds a planned spline, its knots and the coefficients of each segment, for a Trajectory to play |
| `SplineSurface` | block | Embedded helpers (controls-adjacent utilities) | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| `SplitReal` | block | Scalar math, complex & frames | Holds a real number as an exact integer part and a floating-point remainder |
| `sqrt` | function | Linear algebra | Computes the principal square root of a matrix, the X with X·X = A, by the real Schur method |
| `sqrt` | function | Scalar math, complex & frames | Returns the principal square root of z, the root whose real part is at least 0 (+1 more overload) |
| `sqrtm` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| `SR` | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| `ss` | function | MATLAB®-style aliases (host) | MATLAB®-style state-space model constructor |
| `ss2ss` | function | MATLAB®-style aliases (host) | Returns the model in the state z = T·x (MATLAB®'s ss2ss(sys, T)) |
| `ss2tf` | function | MATLAB®-style aliases (host) | Converts a SISO state-space model to a transfer function, as `damp::to_transfer_function` does |
| `ss2zpk` | function | MATLAB®-style aliases (host) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| `ss_gain` | function | LTI systems (SS / TF / ZPK / discretize) | Makes a static gain y = k·u, with no states |
| `ssbal` | function | MATLAB®-style aliases (host) | Balances [A B; C 0] by a diagonal scaling of the state (MATLAB®'s ssbal) |
| `SSFeed` | block | LTI systems (SS / TF / ZPK / discretize) | Weighs one output in a mix, k · y_iy |
| `stability_margin` | function | Design-time synthesis (not PWM-rate) | Returns the distance from a model's poles to its stability boundary, positive inside |
| `StaircaseFormResult` | block | LTI systems (SS / TF / ZPK / discretize) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| `Standard` | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| `StartBoundary` | block | Trajectories (motion pack, opt-in) | Sets the state that a move starts from: its position, then as many of its derivatives as you give, in order |
| `state_feedback` | function | Design-time synthesis (not PWM-rate) | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| `state_feedforward` | function | Design-time synthesis (not PWM-rate) | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| `state_variable_filter` | function | Identification on target | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts (+1 more overload) |
| `StateDerivative` | block | Design-time synthesis (not PWM-rate) | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| `StateEstimator` | concept | Core, configuration & backend vocabulary | Estimates a plant's state, one call per tick: x̂ = step(y, u) |
| `StateFeedback` | block | Runtime controllers | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| `StateFeedbackLimits` | block | Design-time synthesis (not PWM-rate) | The limits of an LQ law as its design's result holds them: on its command, on the command's rate, on its integrators' share of it, on the reference of one state, and on its disturbance estimate |
| `StateFeedbackResult` | block | Design-time synthesis (not PWM-rate) | Holds a state-feedback design: the gain, and the parts the law's options add |
| `StateFeedforward` | block | Design-time synthesis (not PWM-rate) | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| `StateFeedforwardResult` | block | Design-time synthesis (not PWM-rate) | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| `StateIndex` | block | Frequency-domain analysis (host) | Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}` |
| `StateLimits` | block | Design-time synthesis (not PWM-rate) | Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law |
| `StateScaling` | block | LTI systems (SS / TF / ZPK / discretize) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| `StateSpace` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete |
| `StateSpaceModel` | concept | LTI systems (SS / TF / ZPK / discretize) | Takes any `StateSpace`, whatever its sizes and scalar: what the functions on a linear model take |
| `StateSpaceResult` | block | Design-time synthesis (not PWM-rate) | Holds a designed state-space model and the status of its design |
| `StateSpaceZPKResult` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros |
| `StateTransformResult` | block | LTI systems (SS / TF / ZPK / discretize) | A model in new state coordinates z = transform·x, and the transform that took it there |
| `StateVariableFilter` | block | Identification on target | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| `StateVariableFilterResult` | block | Identification on target | Holds the design of a state-variable filter: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| `StateVariableFilterSpec` | block | Identification on target | Sets a state-variable filter by its cutoff, the frequency of its triple pole |
| `steady_state_vdq` | function | Motor control pack (if present) | Steady-state Vdq (rotor frame) |
| `steady_state_voltage_magnitude` | function | Motor control pack (if present) | \|Vdq\| at a steady-state operating point |
| `steer_map` | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| `steinhart_hart` | function | Embedded helpers (controls-adjacent utilities) | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| `step` | function | Frequency-domain analysis (host) | Computes the step response of a state-space model, a unit step on each input in turn (+1 more overload) |
| `step` | function | Identification on target | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| `Step` | block | Identification on target | Generates a single step of a command, held for a set time or until the plant's output settles |
| `step_info` | function | Frequency-domain analysis (host) | Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start (+2 more overloads) |
| `step_train` | function | Identification on target | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| `StepInfo` | block | Frequency-domain analysis (host) | Holds the numbers of a step response: rise time, overshoot, settling time, and peak |
| `stepinfo` | function | MATLAB®-style aliases (host) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| `stepped_sine` | function | Identification on target | Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts |
| `SteppedSine` | block | Identification on target | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| `SteppedSineResult` | block | Identification on target | Holds the design of a stepped sine: its spec, the samples it runs at each frequency, its period, and whether and why it failed |
| `SteppedSineSpec` | block | Identification on target | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs |
| `stepplot` | function | Simulation / SIL harness (host) | Plot a step response, one trace per input/output pair |
| `StepResult` | block | Identification on target | Holds the design of a step: its spec, its period, and whether and why it failed |
| `StepSpec` | block | Identification on target | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| `StepTrain` | block | Identification on target | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| `StepTrainResult` | block | Identification on target | Holds the design of a step train: its spec, its period, and whether and why it failed |
| `StepTrainSpec` | block | Identification on target | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| `stewart` | function | Robot kinematics (motion pack, opt-in) | Designs the platform from its anchors |
| `stewart_symmetric` | function | Robot kinematics (motion pack, opt-in) | Designs the symmetric platform from two radii and two half-angles |
| `StewartGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes a Stewart platform: its six base anchors, its six platform anchors, its home height, and the legs' limits |
| `StewartPlatform` | block | Robot kinematics (motion pack, opt-in) | Maps a Stewart platform's pose to its six leg lengths, and back |
| `StewartResult` | block | Robot kinematics (motion pack, opt-in) | Holds a checked Stewart platform, for StewartPlatform |
| `Stopwatch` | block | Embedded helpers (controls-adjacent utilities) | Accumulates elapsed time and reports the total since the last reset |
| `stribeck_force` | function | LTI systems (SS / TF / ZPK / discretize) | Returns the steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| `stribeck_level` | function | LTI systems (SS / TF / ZPK / discretize) | Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed v |
| `stsmc` | function | Design-time synthesis (not PWM-rate) | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+3 more overloads) |
| `STSMCController` | block | Runtime controllers | Runs a super-twisting controller, a sliding mode with a continuous command |
| `STSMCGains` | block | Runtime controllers | Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| `STSMCResult` | block | Design-time synthesis (not PWM-rate) | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| `STSMCSpec` | block | Runtime controllers | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| `subtract` | function | LTI systems (SS / TF / ZPK / discretize) | Subtracts one model's output from another's, one input to both: y = y₁ − y₂ (+1 more overload) |
| `suggest_mpc_horizon` | function | Design-time synthesis (not PWM-rate) | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| `Sum` | block | Runtime controllers | Runs a controller and what `design::augment` or `design::feedforward` adds to its command, inside the limits of the actuator |
| `summarize_loop_response` | function | Frequency-domain analysis (host) | Reads a loop's margins, bandwidth, and peak sensitivity off a loop_response() result |
| `SumResult` | block | Design-time synthesis (not PWM-rate) | Holds a law's design, the designs of the terms added to its command, and the limits on the sum, checked together |
| `svd` | function | Linear algebra | Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi |
| `svd` | function | MATLAB®-style aliases (host) | MATLAB® short alias for the singular value decomposition |
| `SVDResult` | block | Linear algebra | Holds a full singular value decomposition A = U·Σ·Vᴴ |
| `svm_duty_cycles` | function | Motor control pack (if present) | Space-vector PWM duty cycles from an αβ voltage command |
| `SvmDuties` | block | Motor control pack (if present) | Holds what a duty map returns: the half-bridge duties and an over-modulation flag |
| `svpwm_zero_sequence` | function | Motor control pack (if present) | Min-max zero-sequence injection for space-vector PWM |
| `Sweep` | block | Simulation / SIL harness (host) | Holds the measures of each case of a sweep, named as the cases are |
| `sweep` | function | Simulation / SIL harness (host) | Runs run on every case and keeps what it returns, named |
| `SwitchedController` | block | Runtime controllers | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| `SwitchHysteresis` | block | Runtime controllers | Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary |
| `SwitchMode` | enum | Runtime controllers | Names the law of a `SwitchedController` that drives the plant |
| `symmetric_eigen` | function | Linear algebra | Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| `symmetric_eigenvalues` | function | Linear algebra | Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| `symmetric_product` | function | Linear algebra | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| `symmetrical_components` | function | Scalar math, complex & frames | Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue) |
| `SymmetricEigenResult` | block | Linear algebra | Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ |
| `SymmetricEigenvaluesResult` | block | Linear algebra | Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| `SymmetricStewartGeometry` | block | Robot kinematics (motion pack, opt-in) | Describes the common symmetric hexagonal rig, for design::stewart_symmetric |
| `SymplecticEuler` | block | Simulation / SIL harness (host) | Semi-implicit (symplectic) Euler for mechanical systems |
| `synthetic_arm_imus` | function | Robot kinematics (motion pack, opt-in) | Returns the IMU samples of every link of an arm from three successive joint vectors, for a SIL |
| `synthetic_link_imu` | function | Robot kinematics (motion pack, opt-in) | Returns an IMU's sample from three successive world poses of it, for a SIL |
| `tan` | function | Scalar math, complex & frames | Returns the tangent of an angle x in radians |
| `TargetPoint` | block | Design-time synthesis (not PWM-rate) | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| `TaskAxes` | block | Robot kinematics (motion pack, opt-in) | Selects which of the target pose's six coordinates an inverse controls: the position, and the rotation about each axis |
| `TerminalCost` | block | Runtime controllers | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| `tf` | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function constructor (+1 more overload) |
| `tf2sos` | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| `tf2zpk` | function | MATLAB®-style aliases (host) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| `TFF` | block | Embedded helpers (controls-adjacent utilities) | Toggles its output on each rising edge of its input (a T flip-flop) |
| `the` | function | Design-time synthesis (not PWM-rate) | The option of the kind Kind among opts, which hold one: for code inside an `if constexpr` that tested it is there |
| `Thermistor` | block | Embedded helpers (controls-adjacent utilities) | Converts the measured resistance of an NTC thermistor to a temperature |
| `thermistor_beta` | function | Embedded helpers (controls-adjacent utilities) | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| `ThermistorPoint` | block | Embedded helpers (controls-adjacent utilities) | Holds a measured point of a thermistor: its resistance at a temperature |
| `ThermistorResult` | block | Embedded helpers (controls-adjacent utilities) | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| `thipwm_zero_sequence` | function | Motor control pack (if present) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| `thiran` | function | MATLAB®-style aliases (host) | Returns a fractional-delay all-pass of order N for a delay tau at Ts (MATLAB®'s thiran) |
| `ThreePhase` | block | Filters & signal conditioning | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| `ThreePhasePLL` | block | Filters & signal conditioning | Locks to the phase and the frequency of a balanced three-phase signal |
| `Through` | block | Runtime controllers | Leaves a channel without a filter, a curve, or a dead zone, in the list of `design::per_channel` |
| `TickJitter` | block | Simulation / SIL harness (host) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| `Timeout` | block | Embedded helpers (controls-adjacent utilities) | Expires once a duration of time has elapsed |
| `Timeout` | block | Identification on target | Sets the maximum duration a relay-feedback experiment may run before failing |
| `TimeResponse` | block | Frequency-domain analysis (host) | Holds a MIMO model's response on a time grid, one input at a time |
| `times` | function | MATLAB®-style aliases (host) | MATLAB® spelling of the entry-wise product, damp::hadamard |
| `Times` | block | Trajectories (motion pack, opt-in) | Sets when a move passes each of its Waypoints and arrives at its end, in place of limits |
| `times_transpose` | function | Linear algebra | Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone |
| `TimeUnit` | enum | Simulation / SIL harness (host) | Picks the unit of a figure's time axis |
| `TimeWindow` | block | Simulation / SIL harness (host) | Draws a part of a run, from .start to .end: a zoom, as a figure of its own beside the whole run's |
| `to_coeffs` | function | Filters & signal conditioning | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |
| `to_double_vector` | function | Simulation / SIL harness (host) | Convert std::vector<T> to std::vector |
| `to_std_vector` | function | Simulation / SIL harness (host) | Convert a ColVec<N,T> to std::vector for plotlypp |
| `to_transfer_function` | function | LTI systems (SS / TF / ZPK / discretize) | Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1 |
| `to_zpk` | function | LTI systems (SS / TF / ZPK / discretize) | Factors a SISO transfer function into its zeros, poles, and gain (+1 more overload) |
| `TOF` | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| `Toggle` | block | Embedded helpers (controls-adjacent utilities) | Flips its output on each rising edge of the input (a T flip-flop) |
| `Tolerance` | block | Simulation / SIL harness (host) | Varies a parameter of a plant about its nominal value, its ends relative to it |
| `TON` | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| `Tone` | block | Identification on target | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| `ToolAim` | block | Robot kinematics (motion pack, opt-in) | Holds where the end of a tool is to be and which way the tool points, with its turn about that direction left free |
| `ToolPath` | block | Trajectories (motion pack, opt-in) | Gives the points of a curve in space with a tool perpendicular to it, for a path planner: a weld, a bead of glue, or a cut |
| `topp` | function | Trajectories (motion pack, opt-in) | Designs the move, with every point of it at some joint's velocity or acceleration limit |
| `TOPPResult` | block | Trajectories (motion pack, opt-in) | Holds the least-time move along a path, for Trajectory to play |
| `torque` | function | Motor control pack (if present) | Returns the electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| `torque_constant_from_flux` | function | Motor control pack (if present) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| `torque_constant_from_Kv` | function | Motor control pack (if present) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| `torque_speed_envelope` | function | Motor control pack (if present) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| `TorqueSpeedPoint` | block | Motor control pack (if present) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |
| `TP` | block | Embedded helpers (controls-adjacent utilities) | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |
| `TrackedOutputs` | block | Design-time synthesis (not PWM-rate) | Makes a controller follow a reference y_ref without integral action, or picks which outputs follow it (+1 more overload) |
| `trajectory` | function | Trajectories (motion pack, opt-in) | Designs a move from one state to another, under limits in the least time, or in a time that you give (+1 more overload) |
| `Trajectory` | block | Trajectories (motion pack, opt-in) | Plays a planned move on a clock, one commanded state per tick |
| `TrajectoryState` | block | Trajectories (motion pack, opt-in) | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |
| `TransferFunction` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials |
| `TransferFunctionResult` | block | Design-time synthesis (not PWM-rate) | Holds a designed transfer function and the status of its design |
| `transform` | function | Linear algebra | Applies `f` to every entry, B(i, j) = f(A(i, j)), as `std::transform` does to a range |
| `Transform4` | block | Scalar math, complex & frames | Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix |
| `Translation3` | block | Robot kinematics (motion pack, opt-in) | Holds a translation in space, a Vec3 with names of its own |
| `transmission_zeros` | function | LTI systems (SS / TF / ZPK / discretize) | Finds the finite invariant zeros of a state-space model with any number of inputs and outputs |
| `TransmissionZerosResult` | block | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model and their count |
| `TransposeView` | block | Linear algebra | Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()` |
| `Trapezoidal` | block | Simulation / SIL harness (host) | Trapezoidal (Tustin) integrator |
| `TrapezoidalResult` | block | Trajectories (motion pack, opt-in) | Holds a planned trapezoidal move, its phases of constant acceleration, for a Trajectory to play |
| `TrapezoidalSegment` | block | Trajectories (motion pack, opt-in) | Holds one phase of a trapezoidal move, of constant acceleration, with the state at its start |
| `TRBDF2` | block | Simulation / SIL harness (host) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| `trim` | function | Design-time synthesis (not PWM-rate) | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| `TrimResult` | block | Design-time synthesis (not PWM-rate) | Holds what `design::trim` found: the operating point it reached, its iteration count, and its status |
| `TurnPhase` | block | Scalar math, complex & frames | Holds an angle on one turn as a uint32 count of 2⁻³² turn, which wraps by overflow |
| `TurnStep` | block | Scalar math, complex & frames | Holds an angle increment as an integer count of 2⁻³² turn, the step `TurnPhase` and `MultiTurn` take |
| `two_norm` | function | Linear algebra | Computes the spectral norm ‖A‖₂ = σₘₐₓ(A) of a square matrix, its largest gain |
| `two_point_cal` | function | Embedded helpers (controls-adjacent utilities) | Builds the AffineCal that passes through two `(raw, engineering)` points |
| `TwoRateSimulationResult` | block | Simulation / SIL harness (host) | Holds a two-rate run: a SimulationResult, its ticks the base ticks, and the outer law's reference at each sample |
| `TwoSidedRows` | block | Design-time synthesis (not PWM-rate) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| `tzero` | function | MATLAB®-style aliases (host) | Finds the finite invariant zeros of a model with any number of inputs and outputs (MATLAB®'s tzero(sys)) |
| `Ultimate` | block | Design-time synthesis (not PWM-rate) | Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K` |
| `unbounded_bound` | function | Design-time synthesis (not PWM-rate) | Returns the sentinel to write in a bound vector where a row has no limit |
| `undiscretize` | function | LTI systems (SS / TF / ZPK / discretize) | Converts a discrete model back to the continuous one it samples |
| `UnlistedPick` | block | Design-time synthesis (not PWM-rate) | A type carried as a value, so that a fold over a call's options can pick the first of no kind of Set (unlisted_t) |
| `UnscentedKalmanFilter` | block | Observers & estimators | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| `Unset` | block | Design-time synthesis (not PWM-rate) | Stands for the type of a field left out, in an option or a cost whose template parameters are its fields' types |
| `Unspelled` | block | Design-time synthesis (not PWM-rate) | What a spec's slot holds when the call gives it bare braces: a type of no kind, the slot's default, which spec_set refuses with the slot's message |
| `unwrap_phase` | function | Frequency-domain analysis (host) | Unwraps phase samples in degrees, removing the jumps of 360° at ±180° |
| `UpperTriangle` | block | Linear algebra | Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)` |
| `upsample` | function | LTI systems (SS / TF / ZPK / discretize) | Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L |
| `upsample` | function | MATLAB®-style aliases (host) | Upsamples a discrete model, sys(z) → sys(zᴸ) at Ts / L (MATLAB®'s upsample) |
| `vcat` | function | Linear algebra | Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B] |
| `VelocityLimit` | block | Trajectories (motion pack, opt-in) | Limits the velocity of a move, \|v\| ≤ max |
| `voltage_circle_radius` | function | Motor control pack (if present) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |
| `WarmStartActiveSetSolver` | block | Runtime controllers | Solves an MPC's or an MHE's QP by the active-set method, starting from the last tick's answer. It is their default (+1 more overload) |
| `WaypointMoveResult` | block | Trajectories (motion pack, opt-in) | Holds a move through waypoints under limits, for a Trajectory to play |
| `WaypointPhase` | block | Trajectories (motion pack, opt-in) | Holds one phase of a move through waypoints, of constant jerk on every axis, with the state at its start |
| `Waypoints` | block | Trajectories (motion pack, opt-in) | Lists the points that a move goes through between its two ends |
| `with_schroeder_phases` | function | Identification on target | Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule |
| `WithMargins` | block | Design-time synthesis (not PWM-rate) | Holds a design's result and the margins its Require checked, `margins`: what a design given a Require returns |
| `WithSeparation` | block | Design-time synthesis (not PWM-rate) | Holds a cascade's result and the bandwidths its Separation checked: what `design::cascade` returns with one |
| `wrap` | function | Scalar math, complex & frames | Folds x into the half-open interval [min, max), whose width max − min is the period |
| `wrap_pi` | function | Scalar math, complex & frames | Folds an angle into [−π, π) |
| `wrap_two_pi` | function | Scalar math, complex & frames | Folds an angle into [0, 2π) |
| `wrapped_delta` | function | Embedded helpers (controls-adjacent utilities) | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |
| `write_csv` | function | Simulation / SIL harness (host) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| `write_html` | function | Simulation / SIL harness (host) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| `write_npy` | function | Simulation / SIL harness (host) | Writes a run as one float64 array of a row per sample and a column per signal, write_csv's columns without their names |
| `write_npy_f64` | function | Simulation / SIL harness (host) | Writes a float64 array, in C order, as a .npy file |
| `write_report` | function | Frequency-domain analysis (host) | Writes one law's design report: what was designed, its deployed values, its checksum, and checks of the result made here rather than read from it |
| `XyPlotOpts` | block | Simulation / SIL harness (host) | Optional axis framing for plot_xy |
| `XySeries` | block | Simulation / SIL harness (host) | One series for a planar (x, y) scatter / path plot |
| `Zero` | block | Trajectories (motion pack, opt-in) | Stands for 0 on every axis, however many a move has: the type of kZero |
| `zero_sequence` | function | Scalar math, complex & frames | Returns the zero-sequence (common-mode) part of a three-phase set |
| `zp2sos` | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| `ZPK` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ) |
| `zpk` | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain model constructor |
| `zpk2tf` | function | MATLAB®-style aliases (host) | MATLAB® short alias for ZPK::to_transfer_function |
| `ZPKResult` | block | LTI systems (SS / TF / ZPK / discretize) | Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged |
| `ZV` | block | Trajectories (motion pack, opt-in) | Shapes with 2 impulses, the shortest sequence that leaves the mode at rest: half a damped period long, and the least robust to an error in the frequency |
| `ZVD` | block | Trajectories (motion pack, opt-in) | Shapes with 3 impulses over one damped period, so the residual vibration's derivative in the frequency is zero too |
| `ZVDD` | block | Trajectories (motion pack, opt-in) | Shapes with 4 impulses over a period and a half, so two derivatives of the residual vibration are zero: the most robust to the frequency, and the longest |

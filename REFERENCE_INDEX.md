# API Reference — Alphabetical Index

Auto-generated from `@brief` doc comments in `inc/damp/`. Regenerate with `python tools/gen_reference.py`. Grouped-by-domain view: [REFERENCE.md](REFERENCE.md).

| Name | Kind | Domain | Description |
| ---- | ---- | ------ | ----------- |
| [`abs`](inc/damp/math/complex.hpp#L363) | function | Scalar math, complex & frames | Compute magnitude (absolute value) of a complex number (+1 more overload) |
| [`acker`](inc/damp/matlab.hpp#L986) | function | MATLAB®-style aliases (host) | Single-input pole placement (MATLAB®'s acker) |
| [`acos`](inc/damp/math/math.hpp#L149) | function | Scalar math, complex & frames | Arccosine ∈ [0, π]. Input is clamped to [−1, 1] in both paths |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L291) | block | Runtime controllers | Projects a controller's command onto linear limits, and holds the last safe command when it cannot |
| [`ActiveSetResult`](inc/damp/design/qp_types.hpp#L134) | block | Design-time synthesis (not PWM-rate) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L57) | block | Runtime controllers | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L60) | block | Design-time synthesis (not PWM-rate) | Bounds the command u, per input |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L111) | block | Design-time synthesis (not PWM-rate) | Bounds how fast the command moves, per input, in the input's units per second |
| [`AdaptationGate`](inc/damp/estimation/parameter_estimation.hpp#L790) | block | Observers & estimators | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L836) | function | Simulation / SIL harness (host) | Adaptive-step solve in one call |
| [`AdaptiveLut1D`](inc/damp/toolbox/lookup.hpp#L431) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L511) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L357) | block | Simulation / SIL harness (host) | Options for adaptive-step ODE integration |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L134) | concept | Simulation / SIL harness (host) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L412) | block | Simulation / SIL harness (host) | Adaptive-step ODE solver |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L46) | enum | Embedded helpers (controls-adjacent utilities) | Selects what AdaptiveLut1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| [`AdmmSettings`](inc/damp/controllers/qp_solvers.hpp#L248) | block | Runtime controllers | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| [`AdmmSolver`](inc/damp/controllers/qp_solvers.hpp#L353) | block | Runtime controllers | Solves a tick's QP by ADMM to a set tolerance, starting from the last tick's solution (+1 more overload) |
| [`adrc`](inc/damp/controllers/adrc.hpp#L315) | function | Design-time synthesis (not PWM-rate) | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts |
| [`ADRCController`](inc/damp/controllers/adrc.hpp#L417) | block | Runtime controllers | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it |
| [`ADRCGains`](inc/damp/controllers/adrc.hpp#L56) | block | Runtime controllers | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| [`ADRCLimits`](inc/damp/controllers/adrc.hpp#L77) | block | Runtime controllers | Holds the limits of an ADRC law: on its command and on the command's move |
| [`ADRCResult`](inc/damp/controllers/adrc.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's matrices, the limits the law starts with, and Ts |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L77) | block | Embedded helpers (controls-adjacent utilities) | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| [`all_of`](inc/damp/matrix/core.hpp#L1751) | function | Linear algebra | Whether p holds for every entry of `A`: the matrix counterpart of std::all_of |
| [`allmargin`](inc/damp/matlab.hpp#L1625) | function | MATLAB®-style aliases (host) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1604) | block | MATLAB®-style aliases (host) | All classical margins including delay margin (superset of margin) |
| [`allpass`](inc/damp/filters/iir_design.hpp#L1029) | function | Filters & signal conditioning | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| [`AlphaBeta`](inc/damp/math/transforms.hpp#L164) | block | Scalar math, complex & frames | Alpha-beta (stationary-frame) component pair |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L175) | block | Design-time synthesis (not PWM-rate) | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's AMIGO rule, on an FOPDT or on a relay test's ultimate point and static gain |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L474) | enum | Embedded helpers (controls-adjacent utilities) | Names how two redundant analog channels relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L496) | block | Embedded helpers (controls-adjacent utilities) | Holds the value and the status that cross_check_analog returns |
| [`AnalogCrossStatus`](inc/damp/toolbox/conditioning.hpp#L482) | enum | Embedded helpers (controls-adjacent utilities) | Names the outcome of comparing two redundant analog channels |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L46) | block | Embedded helpers (controls-adjacent utilities) | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| [`AnalyticDynamics`](inc/damp/concepts.hpp#L347) | concept | Core, configuration & backend vocabulary | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/concepts.hpp#L373) | concept | Core, configuration & backend vocabulary | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L57) | block | Design-time synthesis (not PWM-rate) | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them |
| [`any_of`](inc/damp/matrix/core.hpp#L1775) | function | Linear algebra | Whether p holds for some entry of `A`: the matrix counterpart of std::any_of |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L71) | function | Simulation / SIL harness (host) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`arange`](inc/damp/analysis/linspace.hpp#L115) | function | Frequency-domain analysis (host) | Half-open arithmetic range [start, stop) with step step (+2 more overloads) |
| [`arg`](inc/damp/math/complex.hpp#L374) | function | Scalar math, complex & frames | Compute argument (phase angle) of a complex number |
| [`array_as`](inc/damp/backend.hpp#L483) | function | Core, configuration & backend vocabulary | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`asin`](inc/damp/math/math.hpp#L130) | function | Scalar math, complex & frames | Arcsine ∈ [−π/2, π/2]. Input is clamped to [−1, 1] in both paths so behavior matches at compile and run time (std::asin would return NaN for \|x\| > 1) |
| [`atan`](inc/damp/math/math.hpp#L116) | function | Scalar math, complex & frames | Single-argument arctangent ∈ (−π/2, π/2) |
| [`atan2`](inc/damp/math/math.hpp#L104) | function | Scalar math, complex & frames | Two-argument arctangent, atan2(y, x) ∈ [−π, π] |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L113) | block | Observers & estimators | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L163) | block | Embedded helpers (controls-adjacent utilities) | Shapes a joystick or RC stick reading into a command |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L48) | block | Embedded helpers (controls-adjacent utilities) | Holds the position of a rotary or linear axis as an exact count together with its scale |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L80) | function | Linear algebra | Backward substitution for Lᴴx = b (Lᵀx = b for real T) |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L362) | block | Simulation / SIL harness (host) | Backward Euler integrator |
| [`balance_states`](inc/damp/systems/realization.hpp#L87) | function | LTI systems (SS / TF / ZPK / discretize) | Balance a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| [`balanced_norm`](inc/damp/design/stability.hpp#L37) | function | Design-time synthesis (not PWM-rate) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L496) | function | Design-time synthesis (not PWM-rate) | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L616) | function | Design-time synthesis (not PWM-rate) | Reduces a stable model to `NR` balanced states |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L79) | block | Design-time synthesis (not PWM-rate) | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L105) | block | Design-time synthesis (not PWM-rate) | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| [`balreal`](inc/damp/matlab.hpp#L396) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L415) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L857) | function | Filters & signal conditioning | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| [`bandwidth`](inc/damp/matlab.hpp#L1713) | function | MATLAB®-style aliases (host) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L421) | block | Simulation / SIL harness (host) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`Biquad`](inc/damp/filters/biquad.hpp#L237) | block | Filters & signal conditioning | Runs a second-order IIR section, such as a notch or a band-pass |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L419) | block | Filters & signal conditioning | Runs an IIR filter of any order as second-order sections in series |
| [`BiquadResult`](inc/damp/filters/biquad.hpp#L41) | block | Filters & signal conditioning | Holds the coefficients of a second-order section, which Biquad runs |
| [`bit_cast`](inc/damp/backend.hpp#L168) | function | Core, configuration & backend vocabulary | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L174) | function | Core, configuration & backend vocabulary | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L528) | block | Embedded helpers (controls-adjacent utilities) | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L133) | function | Linear algebra | Block-diagonal assembly of MatrixLike arguments |
| [`Block`](inc/damp/matrix/block.hpp#L37) | block | Linear algebra | Block view (non-owning) into a parent matrix |
| [`bode`](inc/damp/analysis/frequency.hpp#L267) | function | Frequency-domain analysis (host) | Compute Bode plot data for a SISO state-space system (+2 more overloads) |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L939) | function | Simulation / SIL harness (host) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L925) | function | Simulation / SIL harness (host) | Plot magnitude and phase Bode subplots |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L59) | block | Frequency-domain analysis (host) | Bode plot data for a SISO system |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L89) | block | Embedded helpers (controls-adjacent utilities) | Limits each channel of a vector to a closed interval |
| [`Button`](inc/damp/toolbox/io.hpp#L229) | block | Embedded helpers (controls-adjacent utilities) | Debounces a momentary push-button and reports its press and release edges and a long press |
| [`c2d`](inc/damp/matlab.hpp#L478) | function | MATLAB®-style aliases (host) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`CachedZoh`](inc/damp/simulation/cached_zoh.hpp#L62) | block | Simulation / SIL harness (host) | Cached discrete ZOH maps Ad, Bd for step size h |
| [`canon`](inc/damp/matlab.hpp#L553) | function | MATLAB®-style aliases (host) | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| [`canonical_phase_margin`](inc/damp/analysis/frequency.hpp#L150) | function | Frequency-domain analysis (host) | Normalize phase margin to (-180, 180] |
| [`care`](inc/damp/design/riccati.hpp#L1376) | function | Design-time synthesis (not PWM-rate) | Solve the Continuous-time Algebraic Riccati Equation (CARE): a math tool, X and no gain |
| [`carlson_update`](inc/damp/estimation/sqrt_covariance.hpp#L820) | function | Observers & estimators | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| [`Cascade`](inc/damp/controllers/composition.hpp#L90) | block | Runtime controllers | Runs two SISO controllers in cascade: the outer one's command is the inner one's reference |
| [`Case`](inc/damp/simulation/sweep.hpp#L49) | block | Simulation / SIL harness (host) | A value with a name: a plant of a sweep, its measures, or a run on a figure |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L337) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L240) | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L194) | block | Runtime controllers | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| [`cbrt`](inc/damp/math/math.hpp#L91) | function | Scalar math, complex & frames | Cube root (preserves sign for negative x) |
| [`ceil`](inc/damp/math/math.hpp#L406) | function | Scalar math, complex & frames | Ceiling — smallest integer ≥ x |
| [`checked_status`](inc/damp/design/status.hpp#L92) | function | Design-time synthesis (not PWM-rate) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`chirp`](inc/damp/estimation/excitation/chirp.hpp#L138) | function | Observers & estimators | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| [`Chirp`](inc/damp/estimation/excitation/chirp.hpp#L164) | block | Observers & estimators | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| [`ChirpConfig`](inc/damp/estimation/excitation/chirp.hpp#L40) | block | Observers & estimators | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| [`ChirpMode`](inc/damp/estimation/excitation/chirp.hpp#L24) | enum | Observers & estimators | Selects how a chirp's frequency moves from its start to its end |
| [`ChirpResult`](inc/damp/estimation/excitation/chirp.hpp#L83) | block | Observers & estimators | Design result for a chirp: its configuration, its period, and whether and why it failed. Chirp runs it |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L170) | function | Linear algebra | Cholesky decomposition for positive-definite matrices |
| [`cholesky_downdate`](inc/damp/estimation/sqrt_covariance.hpp#L1009) | function | Observers & estimators | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L315) | function | Linear algebra | Solve AX = B via Cholesky (A = LLᴴ) |
| [`clamp`](inc/damp/backend.hpp#L383) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L406) | function | Core, configuration & backend vocabulary | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| [`clamp_with_side`](inc/damp/backend.hpp#L439) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`Clamped`](inc/damp/backend.hpp#L412) | block | Core, configuration & backend vocabulary | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L392) | enum | Core, configuration & backend vocabulary | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L405) | function | Scalar math, complex & frames | Fused Clarke-Park transform (abc → dq) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L278) | function | Scalar math, complex & frames | Clarke transform (abc → αβ) |
| [`classical_dob`](inc/damp/estimation/dob.hpp#L629) | function | Observers & estimators | Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`ClassicalDOB`](inc/damp/estimation/dob.hpp#L1011) | block | Observers & estimators | Runs a classical disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| [`ClassicalDOBResult`](inc/damp/estimation/dob.hpp#L398) | block | Observers & estimators | Design result for the classical Pₙ⁻¹·Q disturbance observer |
| [`ClassicalDOBSpec`](inc/damp/estimation/dob.hpp#L290) | block | Observers & estimators | Sets the Q filter of a classical disturbance observer, as in `ClassicalDOBSpec{.q_bandwidth = 200.0}` |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L372) | function | Embedded helpers (controls-adjacent utilities) | Classifies x against the valid span and the wire-fault limits of range |
| [`close_loop`](inc/damp/design/close_loop.hpp#L473) | function | Design-time synthesis (not PWM-rate) | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L601) | function | Design-time synthesis (not PWM-rate) | Compute closed-loop poles (eigenvalues) with state feedback |
| [`ClosedLoopModel`](inc/damp/design/close_loop.hpp#L122) | block | Design-time synthesis (not PWM-rate) | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| [`ColumnsFrom`](inc/damp/estimation/sqrt_covariance.hpp#L353) | block | Observers & estimators | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize<true>() reads first at its step i, loaded there, so E is never copied whole |
| [`ColumnsInPlace`](inc/damp/estimation/sqrt_covariance.hpp#L339) | block | Observers & estimators | E as it is: triangularize() on an E whose every column is in place |
| [`ColVec`](inc/damp/matrix/colvec.hpp#L28) | block | Linear algebra | Concrete Column vector specialization of Matrix<N, 1, T> |
| [`ColView`](inc/damp/matrix/views.hpp#L331) | block | Linear algebra | Non-owning column view of a matrix |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L37) | function | Filters & signal conditioning | Returns the MovingAverage window that removes a ripple and all its harmonics |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L132) | function | Embedded helpers (controls-adjacent utilities) | Combines a quadrature counter with the phase inside the period into an absolute position |
| [`command_info`](inc/damp/analysis/run_metrics.hpp#L260) | function | Frequency-domain analysis (host) | What the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| [`CommandInfo`](inc/damp/analysis/run_metrics.hpp#L53) | block | Frequency-domain analysis (host) | What an actuator sees of a command over a window |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Holds a projected command, whether it was changed, and how the projection ended |
| [`companion_form`](inc/damp/systems/realization.hpp#L626) | function | LTI systems (SS / TF / ZPK / discretize) | Companion form of a SISO model, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L172) | function | Observers & estimators | Designs a complementary filter from its crossover time constant τ |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L489) | block | Observers & estimators | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L136) | block | Observers & estimators | Design result for a complementary filter: crossover time constant τ and status |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L85) | block | Observers & estimators | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| [`complex`](inc/damp/math/complex.hpp#L38) | block | Scalar math, complex & frames | Constexpr complex number class for compile-time computations |
| [`compute_eigenvalues`](inc/damp/matrix/eigen.hpp#L1388) | function | Linear algebra | Compute the eigenvalues (and Schur vectors) of a real square matrix |
| [`constant_power_torque_limit`](inc/damp/motor/foc.hpp#L85) | function | Motor control pack (if present) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L193) | block | Embedded helpers (controls-adjacent utilities) | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| [`ConstMatrix`](inc/damp/matrix/const_matrix.hpp#L93) | block | Linear algebra | A matrix that is a constant of its type: no storage, and a product with a vector that has no term for an entry that is exactly 0 |
| [`continuous_lpf_exact_step`](inc/damp/filters/lowpass.hpp#L43) | function | Filters & signal conditioning | Steps a continuous first-order low-pass exactly over a segment with its input held |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L412) | function | Design-time synthesis (not PWM-rate) | Continuous/discrete controllability Gramian W_c |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L82) | function | Design-time synthesis (not PWM-rate) | Compute the controllability matrix [B, AB, A²B, ..., A^(N-1)B] |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L805) | function | LTI systems (SS / TF / ZPK / discretize) | Controllability staircase form: the controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L528) | function | LTI systems (SS / TF / ZPK / discretize) | Controllable canonical form of a SISO model: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`Convention`](inc/damp/math/transforms.hpp#L68) | enum | Scalar math, complex & frames | Scaling convention for the Clarke/Park family |
| [`ConvertsExactly`](inc/damp/matrix/matrix_traits.hpp#L77) | concept | Linear algebra | Matrix elements of type From convert to To without rounding: the same type, or a real into the complex of its own precision |
| [`copysign`](inc/damp/math/math.hpp#L533) | function | Scalar math, complex & frames | Copy sign — magnitude of mag with the sign of sgn_src |
| [`corners`](inc/damp/simulation/sweep.hpp#L100) | function | Simulation / SIL harness (host) | The 2ⁿ corner plants of a table of n tolerances: every parameter at one end or the other |
| [`cos`](inc/damp/matrix/functions.hpp#L1352) | function | Linear algebra | Matrix cosine via scaling and double-angle reconstruction |
| [`cos`](inc/damp/math/math.hpp#L168) | function | Scalar math, complex & frames | Cosine |
| [`cosh`](inc/damp/matrix/functions.hpp#L1386) | function | Linear algebra | Matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`Counter`](inc/damp/toolbox/logic.hpp#L302) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up on one input and down on another |
| [`covariance_factor_or_identity`](inc/damp/estimation/sqrt_covariance.hpp#L185) | function | Observers & estimators | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| [`covariance_of_factor`](inc/damp/estimation/sqrt_covariance.hpp#L72) | function | Observers & estimators | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L552) | function | Embedded helpers (controls-adjacent utilities) | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L343) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| [`ctrb`](inc/damp/matlab.hpp#L439) | function | MATLAB®-style aliases (host) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L594) | function | MATLAB®-style aliases (host) | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform, and rank |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L305) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L382) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| [`current_loop_pi`](inc/damp/motor/foc.hpp#L66) | function | Motor control pack (if present) | The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, deployed at `Ts`: design::pid of the gains Kp = ω_c·L, Kᵢ = ω_c·R |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L303) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| [`CutoffSpec`](inc/damp/filters/iir_design.hpp#L52) | block | Filters & signal conditioning | Sets the cutoff of a first-order filter or a Butterworth filter |
| [`d2d`](inc/damp/matlab.hpp#L511) | function | MATLAB®-style aliases (host) | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | function | Frequency-domain analysis (host) | Compute natural frequency and damping for each pole |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L1047) | function | Design-time synthesis (not PWM-rate) | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| [`dare`](inc/damp/design/riccati.hpp#L1292) | function | Design-time synthesis (not PWM-rate) | Solve the Discrete Algebraic Riccati Equation (DARE): a math tool, X and no gain |
| [`DareCost`](inc/damp/controllers/mpc_types.hpp#L206) | block | Runtime controllers | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`DareMethod`](inc/damp/design/riccati.hpp#L1117) | enum | Design-time synthesis (not PWM-rate) | DARE solver selection for dare() |
| [`db2mag`](inc/damp/math/math.hpp#L616) | function | Scalar math, complex & frames | Decibels to magnitude, 10^(db/20) |
| [`dcgain`](inc/damp/analysis/norms.hpp#L42) | function | Frequency-domain analysis (host) | Compute DC gain of a continuous-time system |
| [`DCM`](inc/damp/math/geometry.hpp#L83) | block | Scalar math, complex & frames | Rotation matrix, active body→parent (SO(3) wrapper over Mat3) |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L43) | function | Embedded helpers (controls-adjacent utilities) | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L231) | block | Embedded helpers (controls-adjacent utilities) | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L105) | function | Embedded helpers (controls-adjacent utilities) | Decodes a sine and cosine pair into its phase and its amplitude |
| [`decoupling_feedforward`](inc/damp/motor/foc.hpp#L113) | function | Motor control pack (if present) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | function | Linear algebra | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`deg2rad`](inc/damp/math/math.hpp#L638) | function | Scalar math, complex & frames | Degrees to radians, deg·π/180 |
| [`Delay`](inc/damp/filters/delay.hpp#L42) | block | Filters & signal conditioning | Delays a signal by a whole number of samples |
| [`DelaySpec`](inc/damp/filters/pade.hpp#L29) | block | Filters & signal conditioning | Sets the time delay that a Padé approximation models |
| [`DemandLimit`](inc/damp/toolbox/bounds.hpp#L282) | block | Embedded helpers (controls-adjacent utilities) | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L251) | block | Design-time synthesis (not PWM-rate) | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| [`DesignStatus`](inc/damp/design/status.hpp#L34) | enum | Design-time synthesis (not PWM-rate) | Why a design failed, one value per cause class (not per code branch) |
| [`det`](inc/damp/matrix/functions.hpp#L173) | function | Linear algebra | Matrix determinant det(A) |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L436) | block | Embedded helpers (controls-adjacent utilities) | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| [`diag`](inc/damp/matrix/concat.hpp#L53) | function | Linear algebra | Square diagonal matrix from scalars: diag(10.0, 0.1, 100.0, 10.0) (+4 more overloads) |
| [`Diagonal`](inc/damp/matrix/views.hpp#L30) | block | Linear algebra | Diagonal view of a square matrix |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L302) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| [`DirectQuadrature`](inc/damp/math/transforms.hpp#L83) | block | Scalar math, complex & frames | Direct-quadrature (rotor-frame) component pair |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L152) | block | Simulation / SIL harness (host) | Discrete-time integrator (no integration, just one step) |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L518) | function | Design-time synthesis (not PWM-rate) | Cholesky factor of the discrete Lyapunov solution: A X Aᵀ − X + B Bᵀ = 0, X = RᵀR |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L33) | enum | LTI systems (SS / TF / ZPK / discretize) | Discretization methods for continuous-time state-space systems |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L56) | block | LTI systems (SS / TF / ZPK / discretize) | A discretized or resampled model with its success / status, read like an optional |
| [`discretize`](inc/damp/systems/discretization.hpp#L340) | function | LTI systems (SS / TF / ZPK / discretize) | Discretize a continuous-time state-space system (+3 more overloads) |
| [`discretize_lqr_cost`](inc/damp/design/riccati.hpp#L1712) | function | Design-time synthesis (not PWM-rate) | Converts a continuous LQ cost to the exact weights per step of its sampled form |
| [`discretize_process_noise`](inc/damp/estimation/kalman.hpp#L188) | function | Observers & estimators | Computes the covariance that a continuous process noise adds to a sampled model over one period |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L158) | function | Frequency-domain analysis (host) | Disk margin of a SISO loop L under unity negative feedback |
| [`diskmargin`](inc/damp/matlab.hpp#L1642) | function | MATLAB®-style aliases (host) | Disk margin of a SISO loop (+1 more overload) |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L36) | block | Frequency-domain analysis (host) | Disk margin of a SISO loop: the disk size α and the gain and phase margins it guarantees |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L145) | block | Design-time synthesis (not PWM-rate) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L548) | concept | Design-time synthesis (not PWM-rate) | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L564) | concept | Design-time synthesis (not PWM-rate) | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L468) | block | Embedded helpers (controls-adjacent utilities) | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| [`dlqe`](inc/damp/matlab.hpp#L1111) | function | MATLAB®-style aliases (host) | Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe) |
| [`dlqr`](inc/damp/matlab.hpp#L1059) | function | MATLAB®-style aliases (host) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L478) | function | Design-time synthesis (not PWM-rate) | Solve the discrete-time Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`dlyap`](inc/damp/matlab.hpp#L1733) | function | MATLAB®-style aliases (host) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1753) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`dob`](inc/damp/estimation/dob.hpp#L255) | function | Observers & estimators | Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time |
| [`DOB`](inc/damp/estimation/dob.hpp#L802) | block | Observers & estimators | Runs a first-order disturbance observer, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| [`DOBLimits`](inc/damp/estimation/dob.hpp#L98) | block | Observers & estimators | Runtime limits of a disturbance observer: the box it clamps d̂ into |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L113) | block | Observers & estimators | First-order disturbance observer design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L64) | block | Observers & estimators | Tunes a first-order disturbance observer in physical units, by its bandwidth and its leak time |
| [`DOBState`](inc/damp/estimation/dob.hpp#L746) | block | Observers & estimators | Holds a DOB's memory between ticks: the estimate, the last innovation, and whether it has run |
| [`DP45`](inc/damp/simulation/integrator.hpp#L796) | block | Simulation / SIL harness (host) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`dpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L267) | function | Motor control pack (if present) | DPWM zero-sequence for a chosen discontinuous scheme |
| [`DqCommand`](inc/damp/motor/foc.hpp#L127) | block | Motor control pack (if present) | Clamped dq voltage command from FOController::step |
| [`DrivenReferences`](inc/damp/design/close_loop.hpp#L49) | block | Design-time synthesis (not PWM-rate) | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L275) | block | Embedded helpers (controls-adjacent utilities) | Holds the left and right commands of a two-track drive |
| [`DSOGIPLL`](inc/damp/filters/pll.hpp#L926) | block | Filters & signal conditioning | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| [`duties_from_phase_voltages`](inc/damp/motor/modulation.hpp#L362) | function | Motor control pack (if present) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| [`Dynamics`](inc/damp/concepts.hpp#L309) | concept | Core, configuration & backend vocabulary | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/concepts.hpp#L328) | block | Core, configuration & backend vocabulary | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`eig`](inc/damp/matlab.hpp#L722) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L45) | block | Linear algebra | Eigenvalue computation result |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L700) | function | Design-time synthesis (not PWM-rate) | Eliminates the listed states of a model and keeps the others as they are |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L204) | function | Embedded helpers (controls-adjacent utilities) | Designs an encoder PLL's gains from its bandwidth, and certifies the loop stable at the period between readings |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L113) | block | Embedded helpers (controls-adjacent utilities) | Checks encoder readings before they reach the tracker, and drops the bad ones |
| [`EncoderGateConfig`](inc/damp/encoder/gate.hpp#L46) | block | Embedded helpers (controls-adjacent utilities) | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L274) | block | Embedded helpers (controls-adjacent utilities) | Tracks an encoder's position and smoothed speed from absolute counts |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L76) | block | Embedded helpers (controls-adjacent utilities) | Design result for an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L47) | block | Embedded helpers (controls-adjacent utilities) | Sets an encoder tracking loop by its bandwidth |
| [`EncoderVerdict`](inc/damp/encoder/gate.hpp#L31) | enum | Embedded helpers (controls-adjacent utilities) | Says what an EncoderGate did with a reading |
| [`enu_from_ned`](inc/damp/estimation/ins_mechanization.hpp#L116) | function | Observers & estimators | Converts a NED vector to ENU |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | function | Linear algebra | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`EqualizerSpec`](inc/damp/filters/iir_design.hpp#L118) | block | Filters & signal conditioning | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| [`error_info`](inc/damp/analysis/run_metrics.hpp#L204) | function | Frequency-domain analysis (host) | How far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| [`ErrorInfo`](inc/damp/analysis/run_metrics.hpp#L41) | block | Frequency-domain analysis (host) | A response's error against a constant reference over a window, e = y − r |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L330) | block | Observers & estimators | Holds the transition F and the noise input G of one step of an error state |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L430) | block | Observers & estimators | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| [`ErrorStateKalmanFilterConfig`](inc/damp/estimation/eskf.hpp#L360) | block | Observers & estimators | Gives an ErrorStateKalmanFilter its process-noise density and its initial covariance |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L304) | block | Simulation / SIL harness (host) | Scalar-or-vector local-error tolerance for adaptive ODE control |
| [`esc`](inc/damp/controllers/esc.hpp#L308) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L365) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller that maximizes a measured power by perturbing the operating point (a converter's duty cycle or reference voltage), deployed at Ts |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L153) | block | Runtime controllers | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| [`ESCLimits`](inc/damp/controllers/esc.hpp#L104) | block | Runtime controllers | Holds the limits of an extremum-seeking law: on the input it applies, û plus the dither, and on its operating point û |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L177) | block | Design-time synthesis (not PWM-rate) | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L78) | block | Runtime controllers | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L272) | function | Observers & estimators | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L313) | function | Observers & estimators | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L1353) | block | Observers & estimators | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L343) | concept | Observers & estimators | Callable that returns one predict step's transition F, or F and G in an |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L143) | block | Observers & estimators | Error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| [`eso`](inc/damp/estimation/eso.hpp#L253) | function | Observers & estimators | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts |
| [`ESO`](inc/damp/estimation/eso.hpp#L379) | block | Observers & estimators | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| [`ESOGains`](inc/damp/estimation/eso.hpp#L59) | block | Observers & estimators | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L75) | block | Observers & estimators | Extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| [`estim`](inc/damp/matlab.hpp#L784) | function | MATLAB®-style aliases (host) | Form the state estimator from a plant and an estimator gain |
| [`Euler`](inc/damp/math/geometry.hpp#L224) | block | Scalar math, complex & frames | Intrinsic Euler angles for sequence Order (default ZYX aerospace YPR) |
| [`EulerOrder`](inc/damp/math/geometry.hpp#L52) | enum | Scalar math, complex & frames | Intrinsic Euler angle sequence (axis order of successive principal rotations) |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L286) | function | LTI systems (SS / TF / ZPK / discretize) | Evaluate frequency response of a state-space system |
| [`EventSimConfig`](inc/damp/simulation/hybrid.hpp#L67) | block | Simulation / SIL harness (host) | Configuration for event-driven hybrid / multi-rate style runs |
| [`Exact`](inc/damp/simulation/integrator.hpp#L186) | block | Simulation / SIL harness (host) | Exact integrator for LTI systems |
| [`exact_differentiator`](inc/damp/filters/differentiator.hpp#L181) | function | Filters & signal conditioning | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L308) | function | Simulation / SIL harness (host) | Exact open-loop step of a single continuous LTI system |
| [`ExactDifferentiatorResult`](inc/damp/filters/differentiator.hpp#L84) | block | Filters & signal conditioning | Design result for an exact differentiator: its spec, its period, and whether and why it failed. RobustExactDifferentiator runs it |
| [`ExactDifferentiatorSpec`](inc/damp/filters/differentiator.hpp#L70) | block | Filters & signal conditioning | Sets an exact differentiator from a bound L on its signal's second derivative |
| [`exp`](inc/damp/math/math.hpp#L257) | function | Scalar math, complex & frames | Exponential function |
| [`expm`](inc/damp/matrix/functions.hpp#L697) | function | Linear algebra | Matrix exponential by scaling and squaring (Al-Mohy & Higham 2009) |
| [`expm`](inc/damp/matlab.hpp#L734) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L199) | function | Embedded helpers (controls-adjacent utilities) | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L134) | block | Observers & estimators | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L230) | function | Simulation / SIL harness (host) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`extract_frf_features`](inc/damp/estimation/frequency_response.hpp#L831) | function | Observers & estimators | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| [`extract_modes`](inc/damp/estimation/frequency_response.hpp#L765) | function | Observers & estimators | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| [`extract_valleys`](inc/damp/estimation/frequency_response.hpp#L802) | function | Observers & estimators | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L34) | enum | Embedded helpers (controls-adjacent utilities) | Selects what a Lut1D, Lut2D, or Lut3D query beyond its breakpoints returns |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L432) | block | Runtime controllers | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L56) | enum | Runtime controllers | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| [`eye`](inc/damp/matlab.hpp#L662) | function | MATLAB®-style aliases (host) | Create an identity matrix of size n x n |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L152) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge on its input (the F_TRIG block) |
| [`factorable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L213) | function | Observers & estimators | Whether P is a covariance a filter can factor: positive semidefinite and finite, as semidefinite_factor() takes it |
| [`factorial`](inc/damp/trajectory/trajectory_types.hpp#L207) | function | Trajectory value types | k! (exact for modest k in float/double; used up through nonic BVP / jets) |
| [`FactorRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L666) | block | Observers & estimators | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| [`falling_factorial`](inc/damp/trajectory/trajectory_types.hpp#L220) | function | Trajectory value types | Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative coefficient of tⁱ. Zero when i < k |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L48) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge: returns true on the tick x goes from true to false |
| [`feedback`](inc/damp/systems/state_space.hpp#L444) | function | LTI systems (SS / TF / ZPK / discretize) | Negative feedback: y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L924) | function | LTI systems (SS / TF / ZPK / discretize) | Unity (or weighted) negative feedback around G_loop, read G_out |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L226) | concept | Core, configuration & backend vocabulary | An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L210) | concept | Core, configuration & backend vocabulary | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| [`FilteredSignal`](inc/damp/estimation/state_variable_filter.hpp#L204) | block | Observers & estimators | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L331) | concept | Runtime controllers | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| [`finite_non_negative`](inc/damp/math/math.hpp#L575) | function | Scalar math, complex & frames | True if x is finite and non-negative (x ≥ 0) |
| [`finite_positive`](inc/damp/math/math.hpp#L565) | function | Scalar math, complex & frames | True if x is finite and strictly greater than zero |
| [`fir`](inc/damp/filters/fir.hpp#L424) | function | Filters & signal conditioning | Designs a low-pass or a high-pass FIR from its cutoff (+1 more overload) |
| [`fir1`](inc/damp/matlab.hpp#L239) | function | MATLAB®-style aliases (host) | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| [`FirBandSpec`](inc/damp/filters/fir.hpp#L83) | block | Filters & signal conditioning | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L76) | function | Simulation / SIL harness (host) | True when base tick tick is a firing instant for divisor |
| [`FirFilter`](inc/damp/filters/fir.hpp#L559) | block | Filters & signal conditioning | Runs a FIR filter, such as a low-pass with linear phase |
| [`FirResult`](inc/damp/filters/fir.hpp#L101) | block | Filters & signal conditioning | Holds the taps of a FIR filter, which FirFilter runs |
| [`FirSpec`](inc/damp/filters/fir.hpp#L68) | block | Filters & signal conditioning | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| [`first_order_plant_estimator`](inc/damp/estimation/parameter_estimation.hpp#L181) | function | Observers & estimators | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts |
| [`FirstOrderPlantEstimator`](inc/damp/estimation/parameter_estimation.hpp#L246) | block | Observers & estimators | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| [`FirstOrderPlantEstimatorConfig`](inc/damp/estimation/parameter_estimation.hpp#L95) | block | Observers & estimators | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator; Ts is passed separately |
| [`FirstOrderPlantEstimatorResult`](inc/damp/estimation/parameter_estimation.hpp#L106) | block | Observers & estimators | Design result for a first-order plant estimator: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L167) | block | Filters & signal conditioning | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| [`FirstOrderSectionResult`](inc/damp/filters/first_order_section.hpp#L64) | block | Filters & signal conditioning | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| [`FirType`](inc/damp/filters/fir.hpp#L29) | enum | Filters & signal conditioning | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| [`FirWindow`](inc/damp/filters/fir.hpp#L43) | enum | Filters & signal conditioning | Names the window that shapes the truncated impulse response of a FIR design |
| [`fit_friction`](inc/damp/estimation/friction_identification.hpp#L304) | function | Observers & estimators | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L288) | function | Simulation / SIL harness (host) | Fixed-step solve in one call |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L190) | block | Observers & estimators | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| [`FixedInputs`](inc/damp/design/trim.hpp#L84) | block | Design-time synthesis (not PWM-rate) | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| [`FixedStates`](inc/damp/design/trim.hpp#L51) | block | Design-time synthesis (not PWM-rate) | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L147) | block | Simulation / SIL harness (host) | Fixed-step ODE solver |
| [`floor`](inc/damp/math/math.hpp#L394) | function | Scalar math, complex & frames | Floor — largest integer ≤ x |
| [`flux_from_Kv`](inc/damp/motor/spm.hpp#L55) | function | Motor control pack (if present) | λ from Kᵥ via torque_constant_from_Kv |
| [`flux_from_torque_constant`](inc/damp/motor/spm.hpp#L37) | function | Motor control pack (if present) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| [`fmod`](inc/damp/math/math.hpp#L438) | function | Scalar math, complex & frames | Floating-point remainder, x − y·trunc(x/y) (sign of x), matching std::fmod's truncated-quotient convention |
| [`FOController`](inc/damp/motor/foc.hpp#L151) | block | Motor control pack (if present) | dq current regulator: PI + decoupling FF → clamped Vdq |
| [`FOPDT`](inc/damp/design/pid_design.hpp#L83) | block | Design-time synthesis (not PWM-rate) | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L52) | function | Linear algebra | Forward substitution for Lx = b |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L242) | block | Simulation / SIL harness (host) | Forward Euler integrator |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L522) | function | LTI systems (SS / TF / ZPK / discretize) | Fractional-delay all-pass filter of order N (Thiran): z⁻ᴰ for a real D = delay / Ts |
| [`FrequencyLimits`](inc/damp/filters/sogi.hpp#L469) | block | Filters & signal conditioning | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L37) | block | Frequency-domain analysis (host) | Single-point frequency response result |
| [`FrequencyResponseEstimator`](inc/damp/estimation/frequency_response.hpp#L158) | block | Observers & estimators | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| [`frf_s_or_z`](inc/damp/analysis/frequency.hpp#L1019) | function | Frequency-domain analysis (host) | FRF evaluation point: jω (continuous) or e^{jωTs} (discrete) |
| [`FrfFeatureKind`](inc/damp/estimation/frequency_response.hpp#L422) | enum | Observers & estimators | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| [`FrfFeatureResult`](inc/damp/estimation/frequency_response.hpp#L495) | block | Observers & estimators | The peaks and the valleys of a measured frequency response |
| [`FrfMargins`](inc/damp/estimation/frequency_response.hpp#L518) | block | Observers & estimators | The stability margins of a measured open loop |
| [`FrfPoint`](inc/damp/estimation/frequency_response.hpp#L39) | block | Observers & estimators | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| [`FrictionFitResult`](inc/damp/estimation/friction_identification.hpp#L33) | block | Observers & estimators | Result of a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| [`FrictionParams`](inc/damp/systems/friction.hpp#L51) | block | LTI systems (SS / TF / ZPK / discretize) | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L996) | function | Linear algebra | Full QR factorization via Householder reflections (real or complex T) |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L971) | block | Linear algebra | Result of a full (complete) QR factorization |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L296) | block | Runtime controllers | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| [`gain_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L211) | function | Frequency-domain analysis (host) | Find the gain margin using the unwrapped phase trajectory |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L327) | concept | Runtime controllers | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| [`gang_of_four`](inc/damp/analysis/sensitivity.hpp#L207) | function | Frequency-domain analysis (host) | Gang of four of a plant P and a controller C on the error, u = C(r − y) |
| [`gang_of_seven`](inc/damp/analysis/sensitivity.hpp#L150) | function | Frequency-domain analysis (host) | Gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y] |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L29) | block | Frequency-domain analysis (host) | Gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L45) | block | Frequency-domain analysis (host) | Gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path plus the reference responses |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L907) | function | Linear algebra | Generalized eigenvalues of the real pencil A − λB: the λ with det(A − λB) = 0 |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L63) | block | Linear algebra | Generalized eigenvalues of A − λB: the finite ones, and how many there are |
| [`geomspace`](inc/damp/analysis/linspace.hpp#L68) | function | Frequency-domain analysis (host) | Geometric sequence from start to end (endpoint values, not exponents) (+1 more overload) |
| [`GivenRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L675) | block | Observers & estimators | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L52) | block | Filters & signal conditioning | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| [`gram`](inc/damp/matlab.hpp#L1809) | function | MATLAB®-style aliases (host) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`gravity_nav`](inc/damp/estimation/ins_mechanization.hpp#L93) | function | Observers & estimators | Returns the gravity vector in the local level frame [m/s²] |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L323) | function | Embedded helpers (controls-adjacent utilities) | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| [`Handover`](inc/damp/controllers/state_feedback_types.hpp#L521) | block | Runtime controllers | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L543) | function | Design-time synthesis (not PWM-rate) | Computes the Hankel singular values of a stable model |
| [`hankelsv`](inc/damp/matlab.hpp#L405) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::hankel_singular_values |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L213) | block | Filters & signal conditioning | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L199) | block | Runtime controllers | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| [`hcat`](inc/damp/matrix/concat.hpp#L157) | function | Linear algebra | Horizontal concatenation (same row count) |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L456) | function | Observers & estimators | Computes the heading [rad] of a baseline between two antennas, from north toward east |
| [`Heun`](inc/damp/simulation/integrator.hpp#L879) | block | Simulation / SIL harness (host) | Heun's method (Improved Euler, RK2) integrator |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L553) | function | Filters & signal conditioning | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L765) | function | Filters & signal conditioning | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_sections`](inc/damp/filters/iir_design.hpp#L1211) | function | Filters & signal conditioning | Designs a Butterworth high-pass of order N as a cascade of sections, which BiquadCascade runs |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L1514) | function | Filters & signal conditioning | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`hinfnorm`](inc/damp/matlab.hpp#L1835) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L125) | block | Frequency-domain analysis (host) | H∞ norm of a stable system and the frequency of its peak |
| [`HoldsLimits`](inc/damp/concepts.hpp#L119) | concept | Core, configuration & backend vocabulary | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L424) | function | Embedded helpers (controls-adjacent utilities) | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L393) | block | Embedded helpers (controls-adjacent utilities) | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L104) | block | Simulation / SIL harness (host) | Action applied when an event fires (after Exact advance to the event time) |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L79) | block | Simulation / SIL harness (host) | Result of a piecewise-LTI hybrid simulation |
| [`hypot`](inc/damp/math/math.hpp#L75) | function | Scalar math, complex & frames | Euclidean distance hypot(x, y) = √(x² + y²), without overflow |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L280) | block | Embedded helpers (controls-adjacent utilities) | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| [`impedance`](inc/damp/analysis/frequency.hpp#L1090) | function | Frequency-domain analysis (host) | Compute impedance frequency response from a SISO impedance transfer function |
| [`impedance_from_admittance`](inc/damp/analysis/frequency.hpp#L1045) | function | Frequency-domain analysis (host) | Compute impedance frequency response from a SISO admittance system |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L915) | block | Frequency-domain analysis (host) | Result of impedance frequency response evaluation |
| [`impulse`](inc/damp/analysis/time_response.hpp#L198) | function | Frequency-domain analysis (host) | Impulse response of a (MIMO) state-space system (+1 more overload) |
| [`impulse`](inc/damp/estimation/excitation/impulse.hpp#L98) | function | Observers & estimators | Designs an impulse from its height and its width, at the sample period Ts |
| [`Impulse`](inc/damp/estimation/excitation/impulse.hpp#L132) | block | Observers & estimators | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| [`ImpulseConfig`](inc/damp/estimation/excitation/impulse.hpp#L33) | block | Observers & estimators | Sets an impulse's height and its width |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L876) | function | Simulation / SIL harness (host) | Plot an impulse response, one trace per input/output pair |
| [`ImpulseResult`](inc/damp/estimation/excitation/impulse.hpp#L53) | block | Observers & estimators | Design result for an impulse: its configuration, the samples the pulse lasts at Ts, and whether and why it failed. Impulse runs it |
| [`ImuSample`](inc/damp/estimation/ins_mechanization.hpp#L125) | block | Observers & estimators | Holds one IMU sample in the body frame |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L39) | function | Linear algebra | Infinity norm ‖A‖∞: maximum absolute row sum |
| [`initial`](inc/damp/analysis/time_response.hpp#L246) | function | Frequency-domain analysis (host) | Initial-condition (free) response of a (MIMO) state-space system |
| [`InitialEstimate`](inc/damp/design/options.hpp#L121) | block | Design-time synthesis (not PWM-rate) | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| [`InnerTicks`](inc/damp/design/close_loop.hpp#L98) | block | Design-time synthesis (not PWM-rate) | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L85) | block | Observers & estimators | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L584) | block | LTI systems (SS / TF / ZPK / discretize) | Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts) |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L125) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D) (+1 more overload) |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L423) | function | Observers & estimators | Predicts the position of an antenna or a marker at a lever arm in the body frame |
| [`ins_apply_correction`](inc/damp/estimation/ins_eskf.hpp#L409) | function | Observers & estimators | Adds the filter's correction to x and resets the error state |
| [`ins_error_jacobian`](inc/damp/estimation/ins_eskf.hpp#L302) | function | Observers & estimators | Computes the transition of the 15-state error over one IMU step, on its sparsity pattern |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L252) | function | Observers & estimators | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| [`ins_heading`](inc/damp/estimation/ins_eskf.hpp#L441) | function | Observers & estimators | Computes the horizontal heading [rad] of a body axis, from north toward east |
| [`ins_inject`](inc/damp/estimation/ins_eskf.hpp#L345) | function | Observers & estimators | Adds the error state δx to the nominal INS state (right-multiplicative q) |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L386) | function | Observers & estimators | Integrates one IMU sample into the nominal state and propagates the error covariance |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L549) | function | Observers & estimators | Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L594) | function | Observers & estimators | Corrects the state with an orientation reading, a body→nav quaternion |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L624) | function | Observers & estimators | Corrects the state with a pose reading: the position, then the orientation |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L643) | function | Observers & estimators | Corrects the state with a position, then a heading. A refused position stops the update |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L473) | function | Observers & estimators | Corrects the state with a position reading, y = p + R·ℓ with the lever arm ℓ |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L506) | function | Observers & estimators | Corrects the state with a velocity reading at the IMU's origin (no lever arm) |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L526) | function | Observers & estimators | Corrects the state with a velocity of zero, while the IMU is known to be at rest (ZUPT) |
| [`InsNavigator`](inc/damp/estimation/ins_eskf.hpp#L728) | block | Observers & estimators | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| [`InsNoise`](inc/damp/estimation/ins_eskf.hpp#L194) | block | Observers & estimators | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| [`InsState`](inc/damp/estimation/ins_mechanization.hpp#L139) | block | Observers & estimators | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L497) | function | Scalar math, complex & frames | Instantaneous active and reactive power from dq quantities (+1 more overload) |
| [`InstantaneousPower`](inc/damp/math/transforms.hpp#L458) | block | Scalar math, complex & frames | Instantaneous active and reactive power |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L468) | block | Runtime controllers | Adds integral action on y_ref − y, with its own cost, limits, and anti-windup (+1 more overload) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L528) | block | Runtime controllers | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L62) | block | Simulation / SIL harness (host) | Result of an integration step |
| [`InteriorPointSolver`](inc/damp/controllers/qp_solvers.hpp#L721) | block | Runtime controllers | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L67) | block | Embedded helpers (controls-adjacent utilities) | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the speed |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L40) | enum | Embedded helpers (controls-adjacent utilities) | Selects how Lut1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L285) | block | Runtime controllers | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to NT_max hard rows |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L41) | block | Design-time synthesis (not PWM-rate) | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| [`inverse`](inc/damp/matrix/solve.hpp#L500) | function | Linear algebra | Inverse A⁻¹ of a square matrix, by mat::solve(A, I) |
| [`inverse_clarke_transform`](inc/damp/math/transforms.hpp#L309) | function | Scalar math, complex & frames | Inverse Clarke transform (αβ → abc) |
| [`inverse_deadband`](inc/damp/toolbox/conditioning.hpp#L74) | function | Embedded helpers (controls-adjacent utilities) | Adds an offset to a command to overcome a physical dead zone, with separate offsets for negative and positive commands (+1 more overload) |
| [`inverse_deadband_sine`](inc/damp/toolbox/conditioning.hpp#L158) | function | Embedded helpers (controls-adjacent utilities) | Adds a sine-shaped boost to a command to overcome a dead zone, reaching full boost once the command's magnitude is at least the width |
| [`inverse_deadband_soft`](inc/damp/toolbox/conditioning.hpp#L134) | function | Embedded helpers (controls-adjacent utilities) | Adds a smooth boost to a command to overcome a dead zone, shaped by soft_sign (a tanh-like Coulomb boost) |
| [`inverse_lerp`](inc/damp/toolbox/scaling.hpp#L44) | function | Embedded helpers (controls-adjacent utilities) | Returns the fraction t such that `lerp(a, b, t) == x` |
| [`inverse_park_clarke_transform`](inc/damp/math/transforms.hpp#L424) | function | Scalar math, complex & frames | Fused inverse Park-Clarke transform (dq → abc) |
| [`inverse_park_transform`](inc/damp/math/transforms.hpp#L383) | function | Scalar math, complex & frames | Inverse Park transform (dq → αβ) |
| [`inverse_symmetrical_components`](inc/damp/math/transforms.hpp#L572) | function | Scalar math, complex & frames | Inverse symmetrical-component transform (012 → abc) |
| [`iq_from_torque`](inc/damp/motor/spm.hpp#L71) | function | Motor control pack (if present) | i_q = T_e / Kₜ for id = 0 |
| [`is_constant_evaluated`](inc/damp/backend.hpp#L157) | function | Core, configuration & backend vocabulary | True during constant evaluation; the builtin needs no header |
| [`is_controllable`](inc/damp/design/stability.hpp#L477) | function | Design-time synthesis (not PWM-rate) | Check if a system is controllable |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L336) | function | Embedded helpers (controls-adjacent utilities) | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | block | Linear algebra | True if T may be a Matrix element type |
| [`is_observable`](inc/damp/design/stability.hpp#L491) | function | Design-time synthesis (not PWM-rate) | Check if a system is observable |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L514) | function | Design-time synthesis (not PWM-rate) | Check if (A, B) of sys is a stabilizable pair, in the domain of sys |
| [`is_stable`](inc/damp/design/stability.hpp#L535) | function | Design-time synthesis (not PWM-rate) | Stability of a state-space model, in the domain of sys |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L126) | function | Linear algebra | True if A equals its transpose (real) or conjugate transpose (complex) |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L517) | function | Embedded helpers (controls-adjacent utilities) | Returns true if a channel reading may still be used, in span or saturated |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L331) | function | Embedded helpers (controls-adjacent utilities) | Returns true only for the in-span status |
| [`isfinite`](inc/damp/math/math.hpp#L552) | function | Scalar math, complex & frames | Finiteness test — false for NaN and ±∞ |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L342) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| [`isstable`](inc/damp/matlab.hpp#L1666) | function | MATLAB®-style aliases (host) | Stability predicate for a state-space model (+1 more overload) |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L66) | block | Design-time synthesis (not PWM-rate) | Sets the relative perturbation step for central-difference Jacobians in `design::linearize` and `design::trim`: hᵢ = ε·max(\|pᵢ\|, 1) |
| [`Jet`](inc/damp/trajectory/trajectory_types.hpp#L94) | block | Trajectory value types | Holds the position and its first N − 1 time derivatives of a scalar motion sample, d[k] = s⁽ᵏ⁾ |
| [`JordanBlock`](inc/damp/design/poles.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| [`JordanObjective`](inc/damp/design/poles.hpp#L107) | enum | Design-time synthesis (not PWM-rate) | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| [`JordanPoles`](inc/damp/design/poles.hpp#L152) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| [`joseph_ap_entry`](inc/damp/estimation/joseph.hpp#L42) | function | Observers & estimators | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| [`joseph_ap_read_columns`](inc/damp/estimation/joseph.hpp#L52) | function | Observers & estimators | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| [`joseph_gain`](inc/damp/estimation/joseph.hpp#L66) | function | Observers & estimators | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| [`joseph_row_residual`](inc/damp/estimation/joseph.hpp#L82) | function | Observers & estimators | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| [`joseph_update`](inc/damp/estimation/joseph.hpp#L112) | function | Observers & estimators | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| [`kalman`](inc/damp/estimation/kalman.hpp#L917) | function | Observers & estimators | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`KalmanFilter`](inc/damp/estimation/kalman_filter.hpp#L639) | block | Observers & estimators | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| [`KalmanNoise`](inc/damp/estimation/kalman_filter.hpp#L227) | block | Observers & estimators | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| [`kalmd`](inc/damp/matlab.hpp#L1135) | function | MATLAB®-style aliases (host) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L345) | function | Design-time synthesis (not PWM-rate) | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L121) | block | Runtime controllers | Specifies a lag compensator by its DC gain boost and how far below the crossover it sits |
| [`Latch`](inc/damp/toolbox/logic.hpp#L69) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by one input and cleared by another |
| [`Law`](inc/damp/controllers/law.hpp#L143) | block | Runtime controllers | Gives the runtime a design deploys as, from the design's result: `Law<kRes, float> law;` (+3 more overloads) |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L329) | block | Linear algebra | LDLᴴ factors with symmetric pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal with 1×1 and 2×2 blocks |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L643) | function | Linear algebra | Symmetric indefinite LDLᴴ with rook pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal (1×1 and 2×2) |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L336) | function | Linear algebra | Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite) |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L307) | function | Design-time synthesis (not PWM-rate) | Designs a lead compensator that adds phase boost at crossover, deployed at Ts |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L411) | function | Design-time synthesis (not PWM-rate) | Designs a lead and a lag in series at one crossover frequency, deployed at Ts |
| [`lead_lag_direct`](inc/damp/controllers/lead_lag.hpp#L442) | function | Design-time synthesis (not PWM-rate) | Builds a first-order lead or lag section from the gain, zero, and pole you have, deployed at Ts |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L506) | block | Runtime controllers | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L82) | block | Runtime controllers | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| [`LeadLagLimits`](inc/damp/controllers/lead_lag.hpp#L145) | block | Runtime controllers | Holds the limits of a lead-lag law: on its output and on the output's move |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L171) | block | Design-time synthesis (not PWM-rate) | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L129) | block | Runtime controllers | Specifies a lead and a lag in series at one crossover frequency |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L114) | block | Runtime controllers | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L32) | function | Embedded helpers (controls-adjacent utilities) | Interpolates linearly between a and b by the fraction t |
| [`lft`](inc/damp/systems/state_space.hpp#L558) | function | LTI systems (SS / TF / ZPK / discretize) | Lower linear fractional transformation: K closes the loop from P's last outputs to its last inputs |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L585) | function | Embedded helpers (controls-adjacent utilities) | Clamps in to [mn, mx] (the LIMIT selection function) |
| [`LimitCycle`](inc/damp/estimation/relay_autotune.hpp#L148) | block | Observers & estimators | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| [`linear_modulation_voltage`](inc/damp/motor/modulation.hpp#L125) | function | Motor control pack (if present) | Peak phase voltage at the linear SVPWM hexagon limit |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L165) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L381) | block | Design-time synthesis (not PWM-rate) | Result of nonlinear operating-point linearization: Jacobians A, B, C, D, operating point, drift ẋ = f(x_op, u_op), and status |
| [`linearize`](inc/damp/design/linearization.hpp#L681) | function | Design-time synthesis (not PWM-rate) | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| [`LinearizedModel`](inc/damp/design/plant_model.hpp#L51) | concept | Design-time synthesis (not PWM-rate) | A model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| [`linmod`](inc/damp/matlab.hpp#L643) | function | MATLAB®-style aliases (host) | MATLAB®-style nonlinear linearization about an operating point |
| [`linspace`](inc/damp/analysis/linspace.hpp#L36) | function | Frequency-domain analysis (host) | num evenly spaced values from start to end inclusive (+1 more overload) |
| [`locate_zero_crossing_exact`](inc/damp/simulation/hybrid.hpp#L338) | function | Simulation / SIL harness (host) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| [`log`](inc/damp/matrix/functions.hpp#L1029) | function | Linear algebra | Principal matrix logarithm via inverse scaling and squaring |
| [`log`](inc/damp/math/math.hpp#L275) | function | Scalar math, complex & frames | Natural logarithm |
| [`log10`](inc/damp/math/math.hpp#L457) | function | Scalar math, complex & frames | Base-10 logarithm, log10(x) = ln(x) / ln(10) |
| [`logm`](inc/damp/matlab.hpp#L760) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| [`LogPolicy`](inc/damp/simulation/hybrid.hpp#L58) | enum | Simulation / SIL harness (host) | How often to record samples along a hybrid trajectory |
| [`logspace`](inc/damp/matlab.hpp#L1528) | function | MATLAB®-style aliases (host) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| [`LogStride`](inc/damp/simulation/sampled_options.hpp#L34) | block | Simulation / SIL harness (host) | Records every n-th integration step of a sampled simulation, and the last of each control period |
| [`loop_at_a_time_disk_margin`](inc/damp/analysis/disk_margin.hpp#L197) | function | Frequency-domain analysis (host) | Loop-at-a-time disk margins of a square MIMO loop L under unity negative feedback |
| [`loop_metrics`](inc/damp/analysis/frequency.hpp#L485) | function | Frequency-domain analysis (host) | One-call loop analysis: compute L/S/T response and return compact metrics (+1 more overload) |
| [`loop_response`](inc/damp/analysis/frequency.hpp#L590) | function | Frequency-domain analysis (host) | Compute open-loop L, sensitivity S, complementary sensitivity T, and Nyquist data (+1 more overload) |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L55) | block | Frequency-domain analysis (host) | Loop-at-a-time disk margins of a square MIMO loop: one SISO disk margin per channel |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L420) | block | Frequency-domain analysis (host) | Open-loop and closed-loop frequency response package |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L204) | block | Design-time synthesis (not PWM-rate) | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L453) | block | Frequency-domain analysis (host) | Compact loop summary metrics for quick stability/robustness checks |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L164) | block | Linear algebra | Lower triangular view of a square matrix |
| [`lowpass`](inc/damp/filters/iir_design.hpp#L1274) | function | Filters & signal conditioning | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L189) | block | Filters & signal conditioning | Runs a low-pass of order N as one difference equation |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L459) | function | Filters & signal conditioning | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L641) | function | Filters & signal conditioning | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_sections`](inc/damp/filters/iir_design.hpp#L1151) | function | Filters & signal conditioning | Designs a Butterworth low-pass of order N as a cascade of sections, which BiquadCascade runs |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L63) | block | Filters & signal conditioning | Holds the coefficients of a low-pass of order N as one difference equation, which LowPass runs |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L1452) | function | Filters & signal conditioning | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`lqg`](inc/damp/matlab.hpp#L1255) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian regulator design |
| [`lqgreg`](inc/damp/matlab.hpp#L1283) | function | MATLAB®-style aliases (host) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`lqgtrack`](inc/damp/matlab.hpp#L1332) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1215) | function | MATLAB®-style aliases (host) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`lqr`](inc/damp/matlab.hpp#L1039) | function | MATLAB®-style aliases (host) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L47) | block | Design-time synthesis (not PWM-rate) | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| [`lqrd`](inc/damp/matlab.hpp#L1074) | function | MATLAB®-style aliases (host) | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`LQRResult`](inc/damp/design/riccati.hpp#L1595) | block | Design-time synthesis (not PWM-rate) | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| [`lqry`](inc/damp/matlab.hpp#L1161) | function | MATLAB®-style aliases (host) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`lsim`](inc/damp/analysis/time_response.hpp#L284) | function | Frequency-domain analysis (host) | Forced time response of a (MIMO) state-space system to an input signal (+1 more overload) |
| [`lsiminfo`](inc/damp/matlab.hpp#L1510) | function | MATLAB®-style aliases (host) | Transient characteristics of a signal: analysis::response_info |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L892) | function | Simulation / SIL harness (host) | Plot a forced (lsim) simulation, one trace per output |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L66) | block | Frequency-domain analysis (host) | Result of a single-trajectory simulation: time, output, and state history |
| [`lu_decomposition`](inc/damp/matrix/decomposition.hpp#L698) | function | Linear algebra | LU decomposition with partial pivoting |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L442) | function | Linear algebra | Solve AX = B via LU with partial pivoting |
| [`LuGre`](inc/damp/systems/friction.hpp#L170) | block | LTI systems (SS / TF / ZPK / discretize) | Runs the LuGre friction model, which covers presliding and breakaway as well as steady sliding |
| [`Lut1D`](inc/damp/toolbox/lookup.hpp#L107) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value from a table of increasing breakpoints in one dimension |
| [`Lut2D`](inc/damp/toolbox/lookup.hpp#L199) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| [`Lut3D`](inc/damp/toolbox/lookup.hpp#L272) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L61) | function | Embedded helpers (controls-adjacent utilities) | Returns the index of the interpolation segment that contains x |
| [`lyap`](inc/damp/design/lyapunov.hpp#L452) | function | Design-time synthesis (not PWM-rate) | Solve the continuous-time Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyap`](inc/damp/matlab.hpp#L1723) | function | MATLAB®-style aliases (host) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1743) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L500) | function | Design-time synthesis (not PWM-rate) | Cholesky factor of the continuous Lyapunov solution: A X + X Aᵀ + B Bᵀ = 0, X = RᵀR |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L282) | function | Observers & estimators | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L832) | block | Observers & estimators | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer by gradient descent |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L209) | block | Observers & estimators | Gives the gain β of a Madgwick filter directly |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L227) | block | Observers & estimators | Madgwick filter design: its gain β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L191) | block | Observers & estimators | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| [`mag2db`](inc/damp/math/math.hpp#L602) | function | Scalar math, complex & frames | Magnitude to decibels, 20·log10(mag) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L406) | function | Observers & estimators | Designs a Mahony filter from its proportional and integral gains |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L1001) | block | Observers & estimators | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L329) | block | Observers & estimators | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L348) | block | Observers & estimators | Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| [`make1DOF`](inc/damp/matlab.hpp#L357) | function | MATLAB®-style aliases (host) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L373) | function | MATLAB®-style aliases (host) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1577) | function | MATLAB®-style aliases (host) | Gain and phase margins of a SISO loop over a frequency grid |
| [`MarginResult`](inc/damp/matlab.hpp#L1556) | block | MATLAB®-style aliases (host) | Gain/phase margins and their crossover frequencies |
| [`margins_from_frf`](inc/damp/estimation/frequency_response.hpp#L876) | function | Observers & estimators | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| [`Matrix`](inc/damp/matrix/core.hpp#L479) | block | Linear algebra | Fixed-size, stack-allocated matrix for linear algebra operations |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | concept | Linear algebra | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | concept | Linear algebra | Concept for a MatrixLike type with specific dimensions |
| [`max`](inc/damp/backend.hpp#L346) | function | Core, configuration & backend vocabulary | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`max_iq`](inc/damp/motor/spm.hpp#L113) | function | Motor control pack (if present) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| [`max_torque_at_speed`](inc/damp/motor/spm.hpp#L169) | function | Motor control pack (if present) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L286) | function | Design-time synthesis (not PWM-rate) | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L404) | block | Design-time synthesis (not PWM-rate) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate ,        or the ambient temperature, read each tick |
| [`MeasuredOutputs`](inc/damp/design/close_loop.hpp#L76) | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}` |
| [`Measurement`](inc/damp/concepts.hpp#L322) | concept | Core, configuration & backend vocabulary | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementJacobian`](inc/damp/concepts.hpp#L335) | block | Core, configuration & backend vocabulary | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L210) | function | Observers & estimators | Integrates one raw IMU sample into the navigation state, less the state's biases |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L175) | function | Observers & estimators | Integrates one bias-corrected IMU sample into the navigation state (strapdown mechanization) |
| [`MedianFilter`](inc/damp/filters/median.hpp#L43) | block | Filters & signal conditioning | Removes spikes from a signal by taking the median of its last N samples |
| [`mhe`](inc/damp/estimation/mhe.hpp#L1337) | function | Observers & estimators | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| [`MHE`](inc/damp/estimation/mhe.hpp#L1518) | block | Observers & estimators | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| [`MHELimits`](inc/damp/estimation/mhe.hpp#L363) | block | Observers & estimators | Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model bounds on the disturbance estimate d̂, in d's units |
| [`MHEResult`](inc/damp/estimation/mhe.hpp#L419) | block | Observers & estimators | Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1133) | function | Frequency-domain analysis (host) | Middlebrook stability analysis of a cascaded source and load from their impedances |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L939) | block | Frequency-domain analysis (host) | Result of Middlebrook minor loop gain analysis |
| [`min`](inc/damp/backend.hpp#L340) | function | Core, configuration & backend vocabulary | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L88) | block | Design-time synthesis (not PWM-rate) | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| [`minmax`](inc/damp/backend.hpp#L452) | function | Core, configuration & backend vocabulary | Ordered {min, max} pair returned by value (+1 more overload) |
| [`minreal`](inc/damp/design/minreal.hpp#L324) | function | Design-time synthesis (not PWM-rate) | Removes the uncontrollable and unobservable modes of a model |
| [`minreal`](inc/damp/matlab.hpp#L387) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::minreal, with its default tolerance √ε |
| [`minreal_zpk`](inc/damp/systems/zpk.hpp#L846) | function | LTI systems (SS / TF / ZPK / discretize) | Cancels the matching pole-zero pairs of a zero-pole-gain model |
| [`mix`](inc/damp/systems/state_space.hpp#L806) | function | LTI systems (SS / TF / ZPK / discretize) | Fold plant outputs into one input: v = g u + Σ kᵢ yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L883) | function | LTI systems (SS / TF / ZPK / discretize) | Linear combination of outputs: y = Σ αⱼ yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L291) | function | LTI systems (SS / TF / ZPK / discretize) | Real modal canonical form: A block diagonal, one block per mode |
| [`ModeExtractorConfig`](inc/damp/estimation/frequency_response.hpp#L457) | block | Observers & estimators | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| [`ModeExtractorResult`](inc/damp/estimation/frequency_response.hpp#L472) | block | Observers & estimators | The peaks or the valleys of a measured frequency response, at most MaxModes of them |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L63) | enum | Design-time synthesis (not PWM-rate) | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| [`modred`](inc/damp/matlab.hpp#L428) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`modulation_duty_cycles`](inc/damp/motor/modulation.hpp#L404) | function | Motor control pack (if present) | Carrier-based VSI duty cycles from an αβ voltage command |
| [`modulation_index`](inc/damp/motor/modulation.hpp#L163) | function | Motor control pack (if present) | Modulation index relative to the linear SVPWM circle |
| [`modulation_zero_sequence`](inc/damp/motor/modulation.hpp#L328) | function | Motor control pack (if present) | Zero-sequence for any PwmScheme |
| [`Modulator`](inc/damp/motor/modulation.hpp#L501) | block | Motor control pack (if present) | Thin scheme-holding wrapper for FOC / deploy paths |
| [`motor_constant`](inc/damp/motor/spm.hpp#L63) | function | Motor control pack (if present) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L77) | block | Filters & signal conditioning | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| [`mpc`](inc/damp/controllers/mpc.hpp#L495) | function | Design-time synthesis (not PWM-rate) | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+1 more overload) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L888) | block | Runtime controllers | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L378) | block | Runtime controllers | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L119) | block | Runtime controllers | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L571) | block | Runtime controllers | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| [`MPCLimits`](inc/damp/controllers/mpc_types.hpp#L315) | block | Runtime controllers | Holds the limits an MPC takes at run time (MATLAB®'s online constraints), in physical units: on u, on Δu, on the outputs its `OutputLimits` lists, on the states its `StateLimits` lists, and on the disturbance estimate d̂ |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L643) | block | Design-time synthesis (not PWM-rate) | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| [`mstogi`](inc/damp/filters/sogi.hpp#L197) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L435) | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| [`multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L148) | function | Observers & estimators | Designs a multi-sine from its table of tones, at the sample period Ts |
| [`MultiSine`](inc/damp/estimation/excitation/multi_sine.hpp#L261) | block | Observers & estimators | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| [`MultiSineConfig`](inc/damp/estimation/excitation/multi_sine.hpp#L53) | block | Observers & estimators | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| [`MultiSineResult`](inc/damp/estimation/excitation/multi_sine.hpp#L96) | block | Observers & estimators | Design result for a multi-sine: its configuration, its period, and whether and why it failed. MultiSine runs it |
| [`MultiTurn`](inc/damp/math/turns.hpp#L180) | block | Scalar math, complex & frames | An angle over many turns as an int64 count of 2⁻³² turn: exact over ±2³¹ turns |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L603) | function | Embedded helpers (controls-adjacent utilities) | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| [`NavFrame`](inc/damp/estimation/ins_mechanization.hpp#L77) | enum | Observers & estimators | Selects the local level navigation frame: NED or ENU |
| [`nearbyint`](inc/damp/math/math.hpp#L422) | function | Scalar math, complex & frames | Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`) |
| [`ned_from_enu`](inc/damp/estimation/ins_mechanization.hpp#L106) | function | Observers & estimators | Converts an ENU vector to NED |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L878) | function | Filters & signal conditioning | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`nichols`](inc/damp/analysis/frequency.hpp#L723) | function | Frequency-domain analysis (host) | Build Nichols points from existing Bode data (+2 more overloads) |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L1085) | function | Simulation / SIL harness (host) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L694) | block | Frequency-domain analysis (host) | Single-point Nichols chart sample (open-loop phase vs magnitude) |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L706) | block | Frequency-domain analysis (host) | Nichols chart locus across a frequency sweep |
| [`NlmsFilter`](inc/damp/filters/fir.hpp#L714) | block | Filters & signal conditioning | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| [`NlmsSpec`](inc/damp/filters/fir.hpp#L665) | block | Filters & signal conditioning | Sets the length and the adaptation rate of an NlmsFilter |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L47) | block | Runtime controllers | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`noisy`](inc/damp/simulation/noise.hpp#L155) | function | Simulation / SIL harness (host) | An output map read with Gaussian noise of standard deviation sigma per reading |
| [`NoisyOutput`](inc/damp/simulation/noise.hpp#L105) | block | Simulation / SIL harness (host) | An output map whose readings carry Gaussian noise: what noisy returns |
| [`norm`](inc/damp/matlab.hpp#L1825) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L81) | function | Frequency-domain analysis (host) | H2 norm of a state-space system |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L343) | function | Frequency-domain analysis (host) | H∞ norm of a stable state-space system, sup σ̄(G) over the imaginary axis or the unit circle, and its frequency |
| [`notch`](inc/damp/filters/iir_design.hpp#L943) | function | Filters & signal conditioning | Designs the continuous notch, for an analysis in s (+1 more overload) |
| [`null`](inc/damp/matlab.hpp#L707) | function | MATLAB®-style aliases (host) | MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails |
| [`null_space`](inc/damp/matrix/svd.hpp#L706) | function | Linear algebra | Orthonormal basis for the null space {x : A·x = 0} via SVD |
| [`null_space_from_svd`](inc/damp/matrix/svd.hpp#L678) | function | Linear algebra | Orthonormal basis for the null space of a matrix from a precomputed SVD result of it: as null_space(A), for a caller that reads the same SVD for more (the pseudoinverse) |
| [`NullSpace`](inc/damp/matrix/svd.hpp#L658) | block | Linear algebra | Orthonormal basis for the null space (kernel) of a matrix |
| [`nyquist`](inc/damp/analysis/frequency.hpp#L502) | function | Frequency-domain analysis (host) | Compute Nyquist data for a SISO state-space system (+1 more overload) |
| [`nyquistplot`](inc/damp/simulation/plot_plotly.hpp#L964) | function | Simulation / SIL harness (host) | Plot a Nyquist locus with the -1 critical point marked |
| [`NyquistPoint`](inc/damp/analysis/frequency.hpp#L374) | block | Frequency-domain analysis (host) | Single-point Nyquist response data |
| [`NyquistResult`](inc/damp/analysis/frequency.hpp#L386) | block | Frequency-domain analysis (host) | Nyquist response data across a frequency sweep |
| [`observability_gramian`](inc/damp/design/stability.hpp#L440) | function | Design-time synthesis (not PWM-rate) | Continuous/discrete observability Gramian W_o |
| [`observability_matrix`](inc/damp/design/stability.hpp#L112) | function | Design-time synthesis (not PWM-rate) | Compute the observability matrix [C; CA; CA²; ...; CA^(N-1)] |
| [`observability_staircase`](inc/damp/systems/realization.hpp#L864) | function | LTI systems (SS / TF / ZPK / discretize) | Observability staircase form: the observable part split off by an orthogonal transform |
| [`observable_canonical_form`](inc/damp/systems/realization.hpp#L578) | function | LTI systems (SS / TF / ZPK / discretize) | Observable canonical form of a SISO model: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| [`observer`](inc/damp/estimation/observer.hpp#L468) | function | Observers & estimators | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L177) | block | Observers & estimators | Gives a filter's innovation gain M directly, in place of a noise or poles |
| [`ObserverJordanPoles`](inc/damp/estimation/observer.hpp#L113) | block | Observers & estimators | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L81) | block | Observers & estimators | Places a filter's error poles, in place of a KalmanNoise's Kalman gain |
| [`ObserverResult`](inc/damp/estimation/kalman_filter.hpp#L341) | block | Observers & estimators | A filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| [`obsv`](inc/damp/matlab.hpp#L455) | function | MATLAB®-style aliases (host) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L604) | function | MATLAB®-style aliases (host) | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform, and rank |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L146) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L47) | function | Design-time synthesis (not PWM-rate) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L105) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| [`one_norm`](inc/damp/matrix/functions.hpp#L68) | function | Linear algebra | One-norm ‖A‖₁: maximum absolute column sum |
| [`ones`](inc/damp/matlab.hpp#L671) | function | MATLAB®-style aliases (host) | N×N matrix of ones |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L78) | block | LTI systems (SS / TF / ZPK / discretize) | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| [`OperatingPointLimits`](inc/damp/controllers/esc.hpp#L134) | block | Runtime controllers | Bounds an extremum-seeking controller's operating point û |
| [`optional`](inc/damp/backend.hpp#L191) | block | Core, configuration & backend vocabulary | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| [`OptionOf`](inc/damp/design/options.hpp#L137) | concept | Design-time synthesis (not PWM-rate) | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| [`OrientationEstimate`](inc/damp/estimation/sensor_fusion.hpp#L114) | block | Observers & estimators | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L1163) | function | Design-time synthesis (not PWM-rate) | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L621) | block | LTI systems (SS / TF / ZPK / discretize) | Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ) |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L181) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I) (+1 more overload) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L1608) | block | Design-time synthesis (not PWM-rate) | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L389) | block | Design-time synthesis (not PWM-rate) | Holds the stable inverse of a discrete model over a preview of NP output samples |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L171) | block | Runtime controllers | Bounds the listed plant outputs over the whole prediction horizon, soft by default |
| [`pade`](inc/damp/matlab.hpp#L1695) | function | MATLAB®-style aliases (host) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L68) | function | Filters & signal conditioning | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L148) | function | Filters & signal conditioning | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L321) | function | Simulation / SIL harness (host) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L304) | function | Simulation / SIL harness (host) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L290) | function | Simulation / SIL harness (host) | Legend id for subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L280) | function | Simulation / SIL harness (host) | Horizontal domain for stacked multi-panel x-axes |
| [`Parallel`](inc/damp/design/pid_design.hpp#L120) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| [`parallel`](inc/damp/systems/state_space.hpp#L377) | function | LTI systems (SS / TF / ZPK / discretize) | Parallel connection (shared input, summed outputs) |
| [`parameter_drift_monitor`](inc/damp/estimation/parameter_estimation.hpp#L583) | function | Observers & estimators | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts |
| [`ParameterDriftMonitor`](inc/damp/estimation/parameter_estimation.hpp#L639) | block | Observers & estimators | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| [`ParameterDriftMonitorResult`](inc/damp/estimation/parameter_estimation.hpp#L463) | block | Observers & estimators | Design result for a residual drift monitor: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/estimation/parameter_estimation.hpp#L446) | block | Observers & estimators | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L273) | concept | Core, configuration & backend vocabulary | Online grey-box parameter estimator: physical parameters + gating |
| [`ParameterLimits`](inc/damp/estimation/rls.hpp#L96) | block | Observers & estimators | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update |
| [`park_transform`](inc/damp/math/transforms.hpp#L356) | function | Scalar math, complex & frames | Park transform (αβ → dq) |
| [`pattern_row_times_factor_column`](inc/damp/estimation/sqrt_covariance.hpp#L435) | function | Observers & estimators | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L29) | enum | Linear algebra | What an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L521) | block | Linear algebra | A matrix on a sparsity pattern: an entry the pattern knows has no storage, and in a product it has no term (a 0) or no multiply (a 1); the other entries are its values |
| [`PatternMeasurement`](inc/damp/concepts.hpp#L367) | concept | Core, configuration & backend vocabulary | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| [`peaking`](inc/damp/filters/iir_design.hpp#L1397) | function | Filters & signal conditioning | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs |
| [`perfect_row_scale`](inc/damp/estimation/sqrt_covariance.hpp#L698) | function | Observers & estimators | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| [`perfect_rows_end`](inc/damp/estimation/sqrt_covariance.hpp#L590) | function | Observers & estimators | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L180) | block | Embedded helpers (controls-adjacent utilities) | Fires once per elapsed period |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L1087) | function | Design-time synthesis (not PWM-rate) | Converts a damping ratio to the phase margin of the second-order loop that has it |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L169) | function | Frequency-domain analysis (host) | Find the phase margin using the unwrapped phase trajectory |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L52) | block | Embedded helpers (controls-adjacent utilities) | Counts whole periods from successive phase readings, without a hardware counter |
| [`pid`](inc/damp/design/pid_design.hpp#L749) | function | Design-time synthesis (not PWM-rate) | Tunes a PID by SIMC or AMIGO on a first-order-plus-dead-time model, deployed at Ts (+6 more overloads) |
| [`pid`](inc/damp/matlab.hpp#L302) | function | MATLAB®-style aliases (host) | MATLAB®-style parallel-form continuous PID constructor |
| [`PIDController`](inc/damp/controllers/pid.hpp#L747) | block | Runtime controllers | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L347) | block | Runtime controllers | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| [`PIDLimits`](inc/damp/controllers/pid.hpp#L306) | block | Runtime controllers | Holds the limits of a PID law: on its command, on the command's move, and on its integral term |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L38) | enum | Runtime controllers | Picks the terms a `PIDController` computes |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L495) | block | Design-time synthesis (not PWM-rate) | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| [`pidstd`](inc/damp/matlab.hpp#L325) | function | MATLAB®-style aliases (host) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L344) | function | MATLAB®-style aliases (host) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1383) | function | MATLAB®-style aliases (host) | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L93) | block | Simulation / SIL harness (host) | Plant: NModes continuous LTI pieces (same state/input/output dimensions) |
| [`pinv`](inc/damp/matlab.hpp#L694) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L1014) | function | MATLAB®-style aliases (host) | Robust multi-input pole placement (MATLAB®'s place) |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L235) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | concept | Design-time synthesis (not PWM-rate) | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`pll`](inc/damp/filters/pll.hpp#L371) | function | Filters & signal conditioning | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio |
| [`PLL`](inc/damp/filters/pll.hpp#L1094) | block | Filters & signal conditioning | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to |
| [`PLLResult`](inc/damp/filters/pll.hpp#L179) | block | Filters & signal conditioning | Design result for a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L58) | block | Filters & signal conditioning | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L560) | function | Simulation / SIL harness (host) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L629) | function | Simulation / SIL harness (host) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L460) | function | Simulation / SIL harness (host) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L764) | function | Simulation / SIL harness (host) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L696) | function | Simulation / SIL harness (host) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L125) | function | Simulation / SIL harness (host) | Walk up from dir until a directory named "plots" is found |
| [`pole`](inc/damp/matlab.hpp#L1540) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the open-loop poles of a system |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L52) | block | Frequency-domain analysis (host) | Natural frequency and damping ratio for each pole |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L226) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L64) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| [`poles`](inc/damp/analysis/poles.hpp#L40) | function | Frequency-domain analysis (host) | Compute open-loop poles (eigenvalues of A matrix) |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | block | Frequency-domain analysis (host) | Poles and zeros of a system, for pole-zero plotting |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L131) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a polynomial at x by Horner's method |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | function | Frequency-domain analysis (host) | Roots of a polynomial given highest power first (MATLAB® `roots`) |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L114) | function | LTI systems (SS / TF / ZPK / discretize) | Compute roots of a real polynomial given highest power first |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L92) | block | LTI systems (SS / TF / ZPK / discretize) | Roots of a real polynomial given highest power first |
| [`Pose`](inc/damp/kinematics/pose.hpp#L62) | block | Kinematics / pose | Rigid-body pose: a translation and an orientation (unit quaternion) |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L857) | function | Filters & signal conditioning | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`PositiveSequence`](inc/damp/filters/pll.hpp#L150) | block | Filters & signal conditioning | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| [`pow`](inc/damp/matrix/functions.hpp#L1132) | function | Linear algebra | Integer matrix power via binary exponentiation (+1 more overload) |
| [`pow`](inc/damp/math/math.hpp#L305) | function | Scalar math, complex & frames | Power function with a real exponent, base^exponent (+1 more overload) |
| [`pr`](inc/damp/controllers/pr.hpp#L437) | function | Design-time synthesis (not PWM-rate) | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts |
| [`prbs`](inc/damp/estimation/excitation/prbs.hpp#L187) | function | Observers & estimators | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| [`PRBS`](inc/damp/estimation/excitation/prbs.hpp#L214) | block | Observers & estimators | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| [`PRBSConfig`](inc/damp/estimation/excitation/prbs.hpp#L89) | block | Observers & estimators | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| [`PRBSResult`](inc/damp/estimation/excitation/prbs.hpp#L134) | block | Observers & estimators | Design result for a PRBS: its configuration, its length in chips, its period, and whether and why it failed. PRBS runs it |
| [`PRController`](inc/damp/controllers/pr.hpp#L536) | block | Runtime controllers | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| [`prescale`](inc/damp/matlab.hpp#L534) | function | MATLAB®-style aliases (host) | MATLAB® prescale: diagonal state scaling that balances A, B, and C |
| [`PRGains`](inc/damp/controllers/pr.hpp#L120) | block | Runtime controllers | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| [`PRLimits`](inc/damp/controllers/pr.hpp#L230) | block | Runtime controllers | Holds the limits of a PR law: on its command, on the command's move, and on its resonant terms |
| [`process_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L396) | function | Observers & estimators | A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update() |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L152) | function | Design-time synthesis (not PWM-rate) | Finds the command nearest a desired one that meets a set of linear inequalities |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L74) | function | Design-time synthesis (not PWM-rate) | Clamps each channel of a command into its interval of a `Bounds` box |
| [`PRResult`](inc/damp/controllers/pr.hpp#L257) | block | Design-time synthesis (not PWM-rate) | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L101) | block | Runtime controllers | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L649) | function | Linear algebra | Moore–Penrose pseudoinverse A⁺ via SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L604) | function | Linear algebra | Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A), for a caller that reads the same SVD for more (the rank, the null space) |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L186) | block | Embedded helpers (controls-adjacent utilities) | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| [`PwmScheme`](inc/damp/motor/modulation.hpp#L77) | enum | Motor control pack (if present) | Carrier-based three-phase VSI modulation scheme |
| [`pzmap`](inc/damp/analysis/poles.hpp#L169) | function | Frequency-domain analysis (host) | Pole-zero map of a SISO transfer function (MATLAB® `pzmap(tf)`) (+2 more overloads) |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L991) | function | Simulation / SIL harness (host) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`QPIterations`](inc/damp/design/qp_types.hpp#L235) | block | Design-time synthesis (not PWM-rate) | Caps the number of QP solver iterations per tick |
| [`QPResult`](inc/damp/design/qp_types.hpp#L105) | block | Design-time synthesis (not PWM-rate) | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| [`QPStatus`](inc/damp/design/qp_types.hpp#L58) | enum | Design-time synthesis (not PWM-rate) | Says how a QP solve ended, or that a tick had no solve to run (Refused) |
| [`qr_decompose`](inc/damp/matrix/decomposition.hpp#L900) | function | Linear algebra | Thin QR via Householder reflections |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L853) | block | Linear algebra | Thin QR factorization A = QR (Householder) |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L44) | enum | Embedded helpers (controls-adjacent utilities) | Selects how many edges of the A and B channels a decoder counts per cycle |
| [`quadprog`](inc/damp/matlab.hpp#L1764) | function | MATLAB®-style aliases (host) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1548) | function | Linear algebra | Symmetric congruence (quadratic) form  S = M X Mᵀ (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L720) | function | Linear algebra | S ← F S Fᵀ in place, for a symmetric S: every multiply the pattern can skip, skipped |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L72) | block | Embedded helpers (controls-adjacent utilities) | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| [`quantize`](inc/damp/simulation/quantize.hpp#L66) | function | Simulation / SIL harness (host) | ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`Quaternion`](inc/damp/math/geometry.hpp#L360) | block | Scalar math, complex & frames | Unit quaternion rotation (w, x, y, z) (Hamilton product) |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L119) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge on its input (the R_TRIG block) |
| [`rad2deg`](inc/damp/math/math.hpp#L627) | function | Scalar math, complex & frames | Radians to degrees, rad·180/π |
| [`ramp`](inc/damp/estimation/excitation/ramp.hpp#L107) | function | Observers & estimators | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| [`Ramp`](inc/damp/estimation/excitation/ramp.hpp#L132) | block | Observers & estimators | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| [`RampConfig`](inc/damp/estimation/excitation/ramp.hpp#L32) | block | Observers & estimators | Sets a ramp's target, its rate and how long the target is held |
| [`RampResult`](inc/damp/estimation/excitation/ramp.hpp#L65) | block | Observers & estimators | Design result for a ramp: its configuration, its period, and whether and why it failed. Ramp runs it |
| [`RandomSource`](inc/damp/simulation/noise.hpp#L46) | block | Simulation / SIL harness (host) | A seeded source of uniform and Gaussian numbers, the same stream on every toolchain |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L405) | block | Embedded helpers (controls-adjacent utilities) | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| [`rank`](inc/damp/design/stability.hpp#L455) | function | Design-time synthesis (not PWM-rate) | Numerical rank of a matrix (forwards to mat::rank) (+1 more overload) |
| [`rank`](inc/damp/matrix/functions.hpp#L235) | function | Linear algebra | Numerical rank: the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L589) | function | Linear algebra | Numerical rank from a precomputed SVD result |
| [`reading_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L638) | function | Observers & estimators | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| [`reading_noise_scale`](inc/damp/estimation/sqrt_covariance.hpp#L602) | function | Observers & estimators | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| [`reading_row_reach`](inc/damp/estimation/sqrt_covariance.hpp#L652) | function | Observers & estimators | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| [`reading_row_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L472) | function | Observers & estimators | Row M of C S into CS, its entries K |
| [`reading_rows_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L478) | function | Observers & estimators | Rows M of C S into CS |
| [`reading_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L559) | function | Observers & estimators | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| [`reading_variance`](inc/damp/estimation/kalman_filter.hpp#L79) | function | Observers & estimators | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| [`ReadingNoiseFactor`](inc/damp/estimation/sqrt_covariance.hpp#L622) | block | Observers & estimators | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| [`ReadingNoiseScale`](inc/damp/estimation/sqrt_covariance.hpp#L583) | block | Observers & estimators | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| [`ReadsLimits`](inc/damp/concepts.hpp#L108) | concept | Core, configuration & backend vocabulary | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| [`Recorder`](inc/damp/simulation/recorder.hpp#L47) | block | Simulation / SIL harness (host) | Records a tick's internal signals by name: a sampled simulation hands it to a tick that takes one |
| [`RecoveryBand`](inc/damp/analysis/run_metrics.hpp#L35) | block | Frequency-domain analysis (host) | The error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| [`RecursiveArrival`](inc/damp/estimation/mhe.hpp#L340) | block | Observers & estimators | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L191) | concept | Core, configuration & backend vocabulary | The recursive filter contract: KalmanFilter's surface |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L96) | block | Embedded helpers (controls-adjacent utilities) | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| [`reflect_rows_below`](inc/damp/estimation/sqrt_covariance.hpp#L242) | function | Observers & estimators | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| [`reg`](inc/damp/matlab.hpp#L815) | function | MATLAB®-style aliases (host) | Form the observer-based compensator y → u from a plant, K, and L |
| [`relay_test`](inc/damp/estimation/relay_autotune.hpp#L334) | function | Observers & estimators | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits |
| [`RelayAutotuneOutput`](inc/damp/estimation/relay_autotune.hpp#L375) | block | Observers & estimators | What one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| [`RelayAutotuner`](inc/damp/estimation/relay_autotune.hpp#L415) | block | Observers & estimators | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| [`RelayAutotuneStatus`](inc/damp/estimation/relay_autotune.hpp#L363) | enum | Observers & estimators | The state of a relay test |
| [`RelayLimits`](inc/damp/estimation/relay_autotune.hpp#L182) | block | Observers & estimators | The limits a relay test takes at run time: the box its command is clamped into |
| [`RelayTestResult`](inc/damp/estimation/relay_autotune.hpp#L196) | block | Observers & estimators | A relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/estimation/relay_autotune.hpp#L116) | block | Observers & estimators | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L273) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts |
| [`repetitive_binomial`](inc/damp/controllers/repetitive.hpp#L323) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts |
| [`RepetitiveConfig`](inc/damp/controllers/repetitive.hpp#L97) | block | Runtime controllers | Holds a repetitive controller's configuration: its period, its learning gain, its robustness filter, and its phase lead |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L390) | block | Runtime controllers | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L156) | block | Design-time synthesis (not PWM-rate) | Holds a repetitive controller's design: its configuration and its status |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L79) | block | Runtime controllers | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it |
| [`ReportsCommand`](inc/damp/concepts.hpp#L135) | concept | Core, configuration & backend vocabulary | A law that reports the command its last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L166) | concept | Core, configuration & backend vocabulary | An estimator that reports what its last measurement update did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L141) | concept | Core, configuration & backend vocabulary | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| [`resample`](inc/damp/systems/discretization.hpp#L411) | function | LTI systems (SS / TF / ZPK / discretize) | Resample a ZOH-discrete model to a new sample time |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L65) | function | Embedded helpers (controls-adjacent utilities) | Maps x linearly from the input range onto the output range |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L173) | concept | Core, configuration & backend vocabulary | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| [`ResonanceSpec`](inc/damp/filters/iir_design.hpp#L92) | block | Filters & signal conditioning | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| [`ResonantMode`](inc/damp/estimation/frequency_response.hpp#L433) | block | Observers & estimators | Holds one resonance or anti-resonance of a measured frequency response |
| [`response_info`](inc/damp/analysis/run_metrics.hpp#L179) | function | Frequency-domain analysis (host) | Transient characteristics of a run's channel over a window: its extremes and its settling to y_final (+1 more overload) |
| [`ResponseInfo`](inc/damp/analysis/time_response.hpp#L558) | block | Frequency-domain analysis (host) | Transient characteristics of an arbitrary response signal |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L114) | block | Design-time synthesis (not PWM-rate) | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L32) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge: returns true on the tick x goes from false to true |
| [`RK23`](inc/damp/simulation/integrator.hpp#L934) | block | Simulation / SIL harness (host) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1001) | block | Simulation / SIL harness (host) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L726) | block | Simulation / SIL harness (host) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`rlocus`](inc/damp/analysis/poles.hpp#L289) | function | Frequency-domain analysis (host) | Root locus of a SISO state-space plant over an explicit gain grid (+1 more overload) |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1183) | function | Simulation / SIL harness (host) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`rls`](inc/damp/estimation/rls.hpp#L345) | function | Observers & estimators | Designs a recursive least-squares estimator for NP parameters, updated every Ts |
| [`RLS`](inc/damp/estimation/rls.hpp#L461) | block | Observers & estimators | Runs a recursive least-squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| [`RLSGains`](inc/damp/estimation/rls.hpp#L67) | block | Observers & estimators | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| [`RLSLimits`](inc/damp/estimation/rls.hpp#L112) | block | Observers & estimators | Runtime limits of a recursive least-squares estimator: the projection box applied to θ |
| [`RLSResult`](inc/damp/estimation/rls.hpp#L185) | block | Observers & estimators | Recursive least-squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RLSState`](inc/damp/estimation/rls.hpp#L386) | block | Observers & estimators | An RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| [`RobustExactDifferentiator`](inc/damp/filters/differentiator.hpp#L226) | block | Filters & signal conditioning | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L230) | block | Frequency-domain analysis (host) | Root-locus data: closed-loop poles along a gain grid |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L148) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a rotary joint behind a gearbox |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L27) | block | Linear algebra | Row vector specialization of Matrix<1, N, T> |
| [`RowView`](inc/damp/matrix/views.hpp#L202) | block | Linear algebra | Non-owning row view of a matrix |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L91) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| [`runnable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L226) | function | Observers & estimators | Whether a filter runs on P (a P₀, a process, or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | concept | Linear algebra | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| [`samples`](inc/damp/simulation/sweep.hpp#L120) | function | Simulation / SIL harness (host) | Seeded samples of a table of tolerances: each parameter uniform between its ends, independent of the others |
| [`ScalarEstimate`](inc/damp/estimation/sensor_fusion.hpp#L103) | block | Observers & estimators | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| [`scale_by_pow2`](inc/damp/matrix/core.hpp#L443) | function | Linear algebra | Multiply x by 2^exp (+1 more overload) |
| [`scale_whitened_row`](inc/damp/estimation/sqrt_covariance.hpp#L738) | function | Observers & estimators | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L180) | function | Embedded helpers (controls-adjacent utilities) | Applies a center dead zone and rescales the remaining range back to full span |
| [`schroeder_multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L234) | function | Observers & estimators | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| [`second_order_sections`](inc/damp/filters/second_order_sections.hpp#L347) | function | Filters & signal conditioning | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L95) | block | Filters & signal conditioning | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| [`SecondOrderSpec`](inc/damp/filters/iir_design.hpp#L69) | block | Filters & signal conditioning | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L593) | function | Embedded helpers (controls-adjacent utilities) | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| [`select`](inc/damp/systems/state_space.hpp#L765) | function | LTI systems (SS / TF / ZPK / discretize) | SISO channel slice y_iy / u_iu |
| [`semidefinite_factor`](inc/damp/estimation/sqrt_covariance.hpp#L122) | function | Observers & estimators | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L515) | block | Scalar math, complex & frames | Symmetrical (sequence) components of a three-phase phasor set |
| [`series`](inc/damp/systems/state_space.hpp#L321) | function | LTI systems (SS / TF / ZPK / discretize) | Series connection: sys2 follows sys1 (u → sys1 → sys2 → y) |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L100) | block | Embedded helpers (controls-adjacent utilities) | Converts between one axis's joint units and its drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L224) | block | Embedded helpers (controls-adjacent utilities) | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L77) | block | Embedded helpers (controls-adjacent utilities) | Holds the position, velocity, and torque setpoints of one servo drive axis |
| [`SetpointWeights`](inc/damp/design/pid_design.hpp#L270) | block | Design-time synthesis (not PWM-rate) | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y) |
| [`SettlingBand`](inc/damp/analysis/time_response.hpp#L389) | block | Frequency-domain analysis (host) | The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| [`sgn`](inc/damp/math/math.hpp#L474) | function | Scalar math, complex & frames | Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0 |
| [`sigma`](inc/damp/analysis/frequency.hpp#L836) | function | Frequency-domain analysis (host) | Singular-value frequency response of a (possibly MIMO) state-space system (+1 more overload) |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1140) | function | Simulation / SIL harness (host) | Plot singular-value frequency response (log frequency, dB) |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L779) | block | Frequency-domain analysis (host) | Singular values of G(jω) at one frequency |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L793) | block | Frequency-domain analysis (host) | Singular-value frequency response over a grid |
| [`Signal`](inc/damp/simulation/recorder.hpp#L25) | block | Simulation / SIL harness (host) | A signal recorded from inside a tick: a value each time the tick wrote it |
| [`SignalNames`](inc/damp/simulation/recorder.hpp#L83) | block | Simulation / SIL harness (host) | The names of a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L354) | block | Embedded helpers (controls-adjacent utilities) | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalSource`](inc/damp/concepts.hpp#L258) | concept | Core, configuration & backend vocabulary | Self-clocked signal source: u = step(), finished when done() |
| [`SignalStatus`](inc/damp/toolbox/conditioning.hpp#L322) | enum | Embedded helpers (controls-adjacent utilities) | Names the band of an analog input: in span, saturated, or a wire fault |
| [`SIMC`](inc/damp/design/pid_design.hpp#L163) | block | Design-time synthesis (not PWM-rate) | Tunes a PID on an FOPDT model using Skogestad's SIMC rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)) |
| [`similarity_transform`](inc/damp/systems/realization.hpp#L380) | function | LTI systems (SS / TF / ZPK / discretize) | Change the state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| [`simulate`](inc/damp/simulation/simulate.hpp#L523) | function | Simulation / SIL harness (host) | Simulate a nonlinear plant with a controller in closed loop |
| [`simulate_cached_zoh`](inc/damp/simulation/cached_zoh.hpp#L177) | function | Simulation / SIL harness (host) | Simulate a continuous LTI plant with fixed ZOH step and held input (+1 more overload) |
| [`simulate_cached_zoh_multirate`](inc/damp/simulation/cached_zoh.hpp#L258) | function | Simulation / SIL harness (host) | Multi-rate ZOH: held control samples, dense plant samples for plotting |
| [`simulate_discrete`](inc/damp/simulation/simulate.hpp#L884) | function | Simulation / SIL harness (host) | Simulate a discrete-time system with a controller |
| [`simulate_discrete_nonlinear`](inc/damp/simulation/simulate.hpp#L833) | function | Simulation / SIL harness (host) | Simulate a discrete-time nonlinear plant with a controller |
| [`simulate_lti`](inc/damp/simulation/simulate.hpp#L708) | function | Simulation / SIL harness (host) | Simulate a continuous LTI system with a controller |
| [`simulate_lti_siso`](inc/damp/simulation/simulate.hpp#L774) | function | Simulation / SIL harness (host) | SIL: continuous SISO LTI plant under a sampled SISO controller with constant reference |
| [`simulate_multirate`](inc/damp/simulation/multirate.hpp#L119) | function | Simulation / SIL harness (host) | Multi-rate closed-loop simulation: one control step per base tick, which schedules its own laws |
| [`simulate_piecewise_lti`](inc/damp/simulation/hybrid.hpp#L185) | function | Simulation / SIL harness (host) | Simulate a piecewise-LTI plant with Exact integration between events |
| [`simulate_sampled`](inc/damp/simulation/simulate.hpp#L613) | function | Simulation / SIL harness (host) | Simulate a continuous plant under a discrete (sampled) controller — multi-rate |
| [`simulate_state_feedback`](inc/damp/simulation/simulate.hpp#L652) | function | Simulation / SIL harness (host) | Simulate a nonlinear plant with state-feedback controller |
| [`simulate_two_rate`](inc/damp/simulation/multirate.hpp#L214) | function | Simulation / SIL harness (host) | Two-rate cascade: outer reference law + inner plant-input law |
| [`simulate_two_rate_lti`](inc/damp/simulation/multirate.hpp#L241) | function | Simulation / SIL harness (host) | Two-rate cascade on a continuous LTI plant (A, B, C, D) |
| [`SimulationPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L340) | block | Simulation / SIL harness (host) | What plot_simulation names and draws beside the runs' own traces |
| [`SimulationResult`](inc/damp/simulation/simulate.hpp#L372) | block | Simulation / SIL harness (host) | Result of a closed-loop simulation |
| [`sin`](inc/damp/matrix/functions.hpp#L1335) | function | Linear algebra | Matrix sine via scaling and double-angle reconstruction |
| [`sin`](inc/damp/math/math.hpp#L181) | function | Scalar math, complex & frames | Sine |
| [`sincos`](inc/damp/matrix/functions.hpp#L1319) | function | Linear algebra | Compute sin(A) and cos(A) together via scaling and double-angle reconstruction |
| [`sincos`](inc/damp/math/math.hpp#L199) | function | Scalar math, complex & frames | Combined sine and cosine, {sin(x), cos(x)} |
| [`sincos_turns`](inc/damp/math/math.hpp#L225) | function | Scalar math, complex & frames | Sine and cosine of an angle in turns, {sin(2πt), cos(2πt)} (+1 more overload) |
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L66) | block | Embedded helpers (controls-adjacent utilities) | Holds the gain and offset trims of a sine and cosine channel pair |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L79) | block | Embedded helpers (controls-adjacent utilities) | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| [`SinglePhase`](inc/damp/filters/pll.hpp#L118) | block | Filters & signal conditioning | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L660) | block | Filters & signal conditioning | Locks to the phase and the frequency of a single-phase signal |
| [`singular_values`](inc/damp/matrix/svd.hpp#L538) | function | Linear algebra | Singular values of a matrix without forming the singular vectors U and V |
| [`SingularValuesResult`](inc/damp/matrix/svd.hpp#L72) | block | Linear algebra | Result of a values-only singular value computation |
| [`sinh`](inc/damp/matrix/functions.hpp#L1370) | function | Linear algebra | Matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`siso_ref`](inc/damp/simulation/simulate.hpp#L359) | function | Simulation / SIL harness (host) | Build a SisoReferenceAdapter for a SISO `step(r, y)` controller |
| [`SisoController`](inc/damp/concepts.hpp#L97) | concept | Core, configuration & backend vocabulary | Scalar output-feedback controller: u = step(r, y), fixed rate |
| [`SisoLaw`](inc/damp/concepts.hpp#L157) | concept | Core, configuration & backend vocabulary | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command, and says whether it runs |
| [`SisoReferenceAdapter`](inc/damp/simulation/simulate.hpp#L338) | block | Simulation / SIL harness (host) | Adapt a SISO `step(r, y)` controller for callables that want `u = f(y)` or `u = f(t, y)` (the older simulate contracts) |
| [`SisoTracking`](inc/damp/concepts.hpp#L131) | concept | Core, configuration & backend vocabulary | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| [`six_step_duty_cycles`](inc/damp/motor/modulation.hpp#L470) | function | Motor control pack (if present) | Classical six-step (full-wave) duty pattern from the αβ angle |
| [`six_step_fundamental_voltage`](inc/damp/motor/modulation.hpp#L144) | function | Motor control pack (if present) | Six-step (square-wave) fundamental peak phase voltage |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L215) | block | Embedded helpers (controls-adjacent utilities) | Limits how fast a value may follow its target |
| [`smc`](inc/damp/controllers/smc.hpp#L192) | function | Design-time synthesis (not PWM-rate) | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts |
| [`SMCController`](inc/damp/controllers/smc.hpp#L279) | block | Runtime controllers | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L49) | block | Runtime controllers | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| [`SMCLimits`](inc/damp/controllers/smc.hpp#L71) | block | Runtime controllers | Holds the limits of an SMC law: on its command and on the command's move |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L96) | block | Design-time synthesis (not PWM-rate) | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L338) | function | Design-time synthesis (not PWM-rate) | Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains (+1 more overload) |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L455) | block | Runtime controllers | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| [`smooth_sign`](inc/damp/math/math.hpp#L521) | function | Scalar math, complex & frames | Smoothed sign: an odd quintic through ±width, exactly ±1 outside it |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L101) | function | Embedded helpers (controls-adjacent utilities) | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| [`Softness`](inc/damp/design/state_limits.hpp#L58) | block | Design-time synthesis (not PWM-rate) | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| [`sogi`](inc/damp/filters/sogi.hpp#L109) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`SOGI`](inc/damp/filters/sogi.hpp#L402) | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets |
| [`sogi_fll`](inc/damp/filters/sogi.hpp#L620) | function | Filters & signal conditioning | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess |
| [`SOGIFLL`](inc/damp/filters/sogi.hpp#L672) | block | Filters & signal conditioning | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| [`SOGIFLLResult`](inc/damp/filters/sogi.hpp#L484) | block | Filters & signal conditioning | Design result for a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| [`SOGIFLLSpec`](inc/damp/filters/sogi.hpp#L446) | block | Filters & signal conditioning | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| [`SOGISpec`](inc/damp/filters/sogi.hpp#L68) | block | Filters & signal conditioning | Sets a generalized integrator's center frequency and damping gain |
| [`solve`](inc/damp/matrix/solve.hpp#L470) | function | Linear algebra | Solve AX = B — Cholesky when Hermitian, else LU (+2 more overloads) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L443) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program whose marked variables must be integers |
| [`solve_qp`](inc/damp/design/qp.hpp#L156) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program under inequality constraints (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L290) | function | Design-time synthesis (not PWM-rate) | Solves a convex quadratic program to a set tolerance by ADMM |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L365) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program by an interior-point method |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L88) | block | Simulation / SIL harness (host) | Result of an ODE solve operation |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L60) | block | Linear algebra | Which entries of an R × C matrix are exactly 0, exactly 1, or known only at run time |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L227) | function | Observers & estimators | Returns the specific force [m/s²] that an IMU at rest reads in a given orientation |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L395) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| [`SplitReal`](inc/damp/math/split_real.hpp#L47) | block | Scalar math, complex & frames | A real number split into an exact integer part and a floating-point remainder |
| [`sqrt`](inc/damp/matrix/functions.hpp#L983) | function | Linear algebra | Principal matrix square root by the real Schur method |
| [`sqrt`](inc/damp/math/complex.hpp#L338) | function | Scalar math, complex & frames | Compute complex square root (constexpr) (+1 more overload) |
| [`sqrt_add_noise`](inc/damp/estimation/sqrt_covariance.hpp#L552) | function | Observers & estimators | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| [`sqrt_measurement_update`](inc/damp/estimation/sqrt_covariance.hpp#L964) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+1 more overload) |
| [`sqrt_measurement_update_on_factor`](inc/damp/estimation/sqrt_covariance.hpp#L891) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S, and the factor L of its noise covariance |
| [`sqrt_time_update`](inc/damp/estimation/sqrt_covariance.hpp#L533) | function | Observers & estimators | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| [`sqrtm`](inc/damp/matlab.hpp#L747) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L59) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| [`ss`](inc/damp/matlab.hpp#L134) | function | MATLAB®-style aliases (host) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L584) | function | MATLAB®-style aliases (host) | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| [`ss2tf`](inc/damp/systems/zpk.hpp#L790) | function | LTI systems (SS / TF / ZPK / discretize) | MATLAB®-style alias for SISO to_transfer_function |
| [`ss2zpk`](inc/damp/matlab.hpp#L279) | function | MATLAB®-style aliases (host) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L752) | function | LTI systems (SS / TF / ZPK / discretize) | Static gain y = k u (no states) |
| [`ssbal`](inc/damp/matlab.hpp#L543) | function | MATLAB®-style aliases (host) | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| [`SsFeed`](inc/damp/systems/state_space.hpp#L741) | block | LTI systems (SS / TF / ZPK / discretize) | One term of a linear output mix: k · y_iy |
| [`stability_margin`](inc/damp/design/stability.hpp#L563) | function | Design-time synthesis (not PWM-rate) | Distance from the poles of sys to its domain's stability boundary |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L659) | block | LTI systems (SS / TF / ZPK / discretize) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`Standard`](inc/damp/design/pid_design.hpp#L139) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| [`start_factor`](inc/damp/estimation/sqrt_covariance.hpp#L203) | function | Observers & estimators | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L576) | function | Design-time synthesis (not PWM-rate) | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L326) | function | Design-time synthesis (not PWM-rate) | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| [`state_variable_filter`](inc/damp/estimation/state_variable_filter.hpp#L174) | function | Observers & estimators | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts |
| [`StateDerivative`](inc/damp/design/trim.hpp#L121) | block | Design-time synthesis (not PWM-rate) | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| [`StateEstimator`](inc/damp/concepts.hpp#L245) | concept | Core, configuration & backend vocabulary | State estimator: x̂ = step(y, u) — the fused per-tick form |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L195) | block | Runtime controllers | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L170) | block | Design-time synthesis (not PWM-rate) | Runtime limits for a state-feedback controller (command, command rate, integrators, outer-state demand, and disturbance estimate) in physical units |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L578) | block | Design-time synthesis (not PWM-rate) | A state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L1368) | block | Design-time synthesis (not PWM-rate) | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L137) | block | Design-time synthesis (not PWM-rate) | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateIndex`](inc/damp/analysis/run_metrics.hpp#L29) | block | Frequency-domain analysis (host) | State index of a run, in place of an output's index in the measures of a run |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L103) | block | Design-time synthesis (not PWM-rate) | Bounds the listed states over an MPC's horizon or an MHE's window, soft by default |
| [`StateScaling`](inc/damp/systems/realization.hpp#L43) | block | LTI systems (SS / TF / ZPK / discretize) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L158) | block | LTI systems (SS / TF / ZPK / discretize) | State-space representation for linear time-invariant systems (discrete or continuous) |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L60) | block | Design-time synthesis (not PWM-rate) | Holds a designed state-space model and the status of its design |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L647) | block | LTI systems (SS / TF / ZPK / discretize) | SISO state-space → ZPK conversion result with runtime zero count |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L129) | block | LTI systems (SS / TF / ZPK / discretize) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`StateVariableFilter`](inc/damp/estimation/state_variable_filter.hpp#L247) | block | Observers & estimators | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| [`StateVariableFilterResult`](inc/damp/estimation/state_variable_filter.hpp#L99) | block | Observers & estimators | State-variable filter design: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| [`StateVariableFilterSpec`](inc/damp/estimation/state_variable_filter.hpp#L78) | block | Observers & estimators | Sets a state-variable filter by the frequency of its triple pole |
| [`steady_state_vdq`](inc/damp/motor/spm.hpp#L79) | function | Motor control pack (if present) | Steady-state Vdq (rotor frame) |
| [`steady_state_voltage_magnitude`](inc/damp/motor/spm.hpp#L92) | function | Motor control pack (if present) | \|Vdq\| at a steady-state operating point |
| [`steer_map`](inc/damp/toolbox/io.hpp#L382) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L143) | function | Embedded helpers (controls-adjacent utilities) | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| [`step`](inc/damp/analysis/time_response.hpp#L164) | function | Frequency-domain analysis (host) | Step response of a (MIMO) state-space system (+1 more overload) |
| [`step`](inc/damp/estimation/excitation/step.hpp#L126) | function | Observers & estimators | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| [`Step`](inc/damp/estimation/excitation/step.hpp#L151) | block | Observers & estimators | Generates a single step of a command, held for a set time or until the plant's output settles |
| [`step_info`](inc/damp/analysis/run_metrics.hpp#L160) | function | Frequency-domain analysis (host) | Step-response characteristics of a run's channel over a window, the step at its start (+2 more overloads) |
| [`step_train`](inc/damp/estimation/excitation/step_train.hpp#L105) | function | Observers & estimators | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| [`StepConfig`](inc/damp/estimation/excitation/step.hpp#L39) | block | Observers & estimators | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L400) | block | Frequency-domain analysis (host) | Step-response characteristics of a single output signal |
| [`stepinfo`](inc/damp/matlab.hpp#L1452) | function | MATLAB®-style aliases (host) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| [`stepped_sine`](inc/damp/estimation/excitation/stepped_sine.hpp#L127) | function | Observers & estimators | Designs a stepped sine from its table of frequencies, its amplitude, and its cycles per frequency, at the sample period Ts |
| [`SteppedSine`](inc/damp/estimation/excitation/stepped_sine.hpp#L158) | block | Observers & estimators | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| [`SteppedSineConfig`](inc/damp/estimation/excitation/stepped_sine.hpp#L33) | block | Observers & estimators | Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs |
| [`SteppedSineResult`](inc/damp/estimation/excitation/stepped_sine.hpp#L76) | block | Observers & estimators | Design result for a stepped sine: its configuration, its period, and whether and why it failed. SteppedSine runs it |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L860) | function | Simulation / SIL harness (host) | Plot a step response, one trace per input/output pair |
| [`StepResult`](inc/damp/estimation/excitation/step.hpp#L78) | block | Observers & estimators | Design result for a step: its configuration, its period, and whether and why it failed. Step runs it |
| [`StepTrain`](inc/damp/estimation/excitation/step_train.hpp#L129) | block | Observers & estimators | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| [`StepTrainConfig`](inc/damp/estimation/excitation/step_train.hpp#L32) | block | Observers & estimators | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| [`StepTrainResult`](inc/damp/estimation/excitation/step_train.hpp#L65) | block | Observers & estimators | Design result for a step train: its configuration, its period, and whether and why it failed. StepTrain runs it |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L95) | block | Embedded helpers (controls-adjacent utilities) | Accumulates elapsed time and reports the total since the last reset |
| [`stribeck_force`](inc/damp/systems/friction.hpp#L109) | function | LTI systems (SS / TF / ZPK / discretize) | Steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| [`stribeck_level`](inc/damp/systems/friction.hpp#L94) | function | LTI systems (SS / TF / ZPK / discretize) | Stribeck level g(v) = Fc + (Fs − Fc)·e^{−(v/vs)²}: the sliding friction magnitude at speed v |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L216) | function | Design-time synthesis (not PWM-rate) | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L317) | block | Runtime controllers | Runs a super-twisting controller, a sliding mode with a continuous command |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L50) | block | Runtime controllers | Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| [`STSMCLimits`](inc/damp/controllers/stsmc.hpp#L92) | block | Runtime controllers | Holds the limits of a super-twisting law: on its command and on the command's move |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L115) | block | Design-time synthesis (not PWM-rate) | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L75) | block | Runtime controllers | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`subtract`](inc/damp/systems/state_space.hpp#L639) | function | LTI systems (SS / TF / ZPK / discretize) | Differencing connection: outputs y = y₁ − y₂ |
| [`subtract_earlier_rows`](inc/damp/estimation/sqrt_covariance.hpp#L721) | function | Observers & estimators | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L612) | function | Design-time synthesis (not PWM-rate) | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L465) | function | Frequency-domain analysis (host) | Summarize loop_response() results into one compact metrics struct |
| [`svd`](inc/damp/matrix/svd.hpp#L566) | function | Linear algebra | Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi) |
| [`svd`](inc/damp/matlab.hpp#L685) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the singular value decomposition |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L48) | block | Linear algebra | Result of a full singular value decomposition A = U·Σ·Vᴴ |
| [`svm_duty_cycles`](inc/damp/motor/modulation.hpp#L447) | function | Motor control pack (if present) | Space-vector PWM duty cycles from an αβ voltage command |
| [`SvmDuties`](inc/damp/motor/modulation.hpp#L101) | block | Motor control pack (if present) | Result of a duty-map: half-bridge duties plus an over-modulation flag |
| [`svpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L198) | function | Motor control pack (if present) | Min-max zero-sequence injection for space-vector PWM |
| [`Sweep`](inc/damp/simulation/sweep.hpp#L133) | block | Simulation / SIL harness (host) | The measures of each case of a sweep, named as the cases are |
| [`sweep`](inc/damp/simulation/sweep.hpp#L164) | function | Simulation / SIL harness (host) | Runs run on every case and keeps what it returns, named |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L335) | block | Runtime controllers | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| [`SwitchedLimits`](inc/damp/controllers/composition.hpp#L270) | block | Runtime controllers | Holds the limits of a `SwitchedController`, on its command and on the command's move |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L257) | enum | Runtime controllers | Names the law of a `SwitchedController` that drives the plant |
| [`symmetric_eigen`](inc/damp/matrix/eigen.hpp#L1637) | function | Linear algebra | Eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| [`symmetric_eigenvalues`](inc/damp/matrix/eigen.hpp#L1654) | function | Linear algebra | Eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| [`symmetric_product`](inc/damp/matrix/core.hpp#L1579) | function | Linear algebra | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L543) | function | Scalar math, complex & frames | Forward symmetrical-component (Fortescue) transform (abc → 012) |
| [`SymmetricEigenResult`](inc/damp/matrix/eigen.hpp#L1430) | block | Linear algebra | Eigenvalues and eigenvectors of a symmetric (Hermitian) matrix: A = V·diag(λ)·Vᴴ |
| [`SymmetricEigenvaluesResult`](inc/damp/matrix/eigen.hpp#L1452) | block | Linear algebra | Eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L297) | block | Simulation / SIL harness (host) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`tan`](inc/damp/math/math.hpp#L240) | function | Scalar math, complex & frames | Tangent |
| [`TargetPoint`](inc/damp/design/model_inverse.hpp#L1543) | block | Design-time synthesis (not PWM-rate) | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L234) | block | Runtime controllers | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| [`tf`](inc/damp/matlab.hpp#L98) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | function | MATLAB®-style aliases (host) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L493) | block | Embedded helpers (controls-adjacent utilities) | Toggles its output on each rising edge of its input (a T flip-flop) |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L197) | block | Embedded helpers (controls-adjacent utilities) | Converts the measured resistance of an NTC thermistor to a temperature |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L88) | function | Embedded helpers (controls-adjacent utilities) | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L42) | block | Embedded helpers (controls-adjacent utilities) | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| [`thipwm_zero_sequence`](inc/damp/motor/modulation.hpp#L227) | function | Motor control pack (if present) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| [`thiran`](inc/damp/matlab.hpp#L625) | function | MATLAB®-style aliases (host) | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| [`ThreePhase`](inc/damp/filters/pll.hpp#L95) | block | Filters & signal conditioning | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L774) | block | Filters & signal conditioning | Locks to the phase and the frequency of a balanced three-phase signal |
| [`TickJitter`](inc/damp/simulation/sampled_options.hpp#L49) | block | Simulation / SIL harness (host) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L133) | block | Embedded helpers (controls-adjacent utilities) | Expires once a duration of time has elapsed |
| [`Timeout`](inc/damp/estimation/relay_autotune.hpp#L170) | block | Observers & estimators | Sets the maximum duration a relay-feedback experiment may run before failing |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L51) | block | Frequency-domain analysis (host) | Multi-channel time-domain response sampled on a time grid |
| [`times_factor_column_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L456) | function | Observers & estimators | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| [`times_factor_columns_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L466) | function | Observers & estimators | Columns J of A S into S |
| [`times_factor_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L489) | function | Observers & estimators | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L696) | function | Linear algebra | A dense matrix times Hᵀ for a sparse H: A Hᵀ |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L178) | function | Filters & signal conditioning | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L243) | function | Simulation / SIL harness (host) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L218) | function | Simulation / SIL harness (host) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L760) | function | LTI systems (SS / TF / ZPK / discretize) | SISO state-space → transfer function, size NX+1 / NX+1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L447) | function | LTI systems (SS / TF / ZPK / discretize) | Convert a SISO transfer function to zero-pole-gain form (+1 more overload) |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L219) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L268) | block | Embedded helpers (controls-adjacent utilities) | Flips its output on each rising edge of the input (a T flip-flop) |
| [`Tolerance`](inc/damp/simulation/sweep.hpp#L56) | block | Simulation / SIL harness (host) | A parameter of a plant that varies about its nominal value, its ends relative to it |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L181) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| [`Tone`](inc/damp/estimation/excitation/multi_sine.hpp#L29) | block | Observers & estimators | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| [`torque`](inc/damp/motor/spm.hpp#L103) | function | Motor control pack (if present) | Electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| [`torque_constant_from_flux`](inc/damp/motor/spm.hpp#L29) | function | Motor control pack (if present) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| [`torque_constant_from_Kv`](inc/damp/motor/spm.hpp#L46) | function | Motor control pack (if present) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| [`torque_speed_envelope`](inc/damp/motor/spm.hpp#L200) | function | Motor control pack (if present) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| [`TorqueSpeedPoint`](inc/damp/motor/spm.hpp#L149) | block | Motor control pack (if present) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L255) | block | Embedded helpers (controls-adjacent utilities) | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |
| [`TrackedOutputs`](inc/damp/design/tracked_outputs.hpp#L54) | block | Design-time synthesis (not PWM-rate) | Gives a law a y_ref without integral action or a disturbance model, or picks which outputs y_ref covers (+1 more overload) |
| [`TrajectoryBoundary`](inc/damp/trajectory/trajectory_types.hpp#L179) | block | Trajectory value types | Holds the position and its time derivatives through jerk at one endpoint of a polynomial trajectory |
| [`TrajectoryLimits`](inc/damp/trajectory/trajectory_types.hpp#L44) | block | Trajectory value types | Holds the velocity, acceleration, deceleration, and jerk limits of a trapezoidal or S-curve motion profile |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L75) | block | Trajectory value types | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L132) | block | LTI systems (SS / TF / ZPK / discretize) | SISO polynomial transfer function G(s) = num(s)/den(s) |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L35) | block | Design-time synthesis (not PWM-rate) | Holds a designed transfer function and the status of its design |
| [`transform`](inc/damp/matrix/core.hpp#L1727) | function | Linear algebra | Apply f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform |
| [`Transform4`](inc/damp/math/geometry.hpp#L783) | block | Scalar math, complex & frames | 4×4 homogeneous transform (SE(3) interop / DH export) |
| [`Translation3`](inc/damp/kinematics/pose.hpp#L39) | block | Kinematics / pose | A 3-D translation — a thin Vec3 with domain-named conveniences |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L400) | function | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L57) | block | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model and their count |
| [`TransposeView`](inc/damp/matrix/views.hpp#L455) | block | Linear algebra | Non-owning transpose view of a matrix (zero-copy) |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L668) | block | Simulation / SIL harness (host) | Trapezoidal (Tustin) integrator |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L543) | block | Simulation / SIL harness (host) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`triangularize`](inc/damp/estimation/sqrt_covariance.hpp#L304) | function | Observers & estimators | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| [`trim`](inc/damp/design/trim.hpp#L793) | function | Design-time synthesis (not PWM-rate) | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| [`TrimResult`](inc/damp/design/trim.hpp#L139) | block | Design-time synthesis (not PWM-rate) | Result of `design::trim`: the operating point it reached, iteration count, and status |
| [`TurnPhase`](inc/damp/math/turns.hpp#L110) | block | Scalar math, complex & frames | An angle on one turn as a uint32 count of 2⁻³² turn, wrapping by overflow |
| [`TurnStep`](inc/damp/math/turns.hpp#L48) | block | Scalar math, complex & frames | An angle increment as an integer count of 2⁻³² turn, the step TurnPhase and MultiTurn take |
| [`two_norm`](inc/damp/matrix/functions.hpp#L105) | function | Linear algebra | Spectral norm ‖A‖₂ = σₘₐₓ(A) |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L106) | function | Embedded helpers (controls-adjacent utilities) | Builds the AffineCal that passes through two `(raw, engineering)` points |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L87) | block | Simulation / SIL harness (host) | Result of a two-rate cascade simulation |
| [`TwoSidedRows`](inc/damp/design/qp_types.hpp#L183) | block | Design-time synthesis (not PWM-rate) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| [`tzero`](inc/damp/matlab.hpp#L614) | function | MATLAB®-style aliases (host) | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L102) | block | Design-time synthesis (not PWM-rate) | Specifies a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the plant's static gain K |
| [`unbounded_bound`](inc/damp/design/qp_types.hpp#L92) | function | Design-time synthesis (not PWM-rate) | Returns the sentinel to write in a bound vector where a row has no limit |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L189) | block | Observers & estimators | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| [`UnscentedParams`](inc/damp/estimation/ukf.hpp#L61) | block | Observers & estimators | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| [`unwrap_phase_deg`](inc/damp/analysis/frequency.hpp#L127) | function | Frequency-domain analysis (host) | Unwrap phase data in degrees to avoid +/-180 discontinuities |
| [`UpdateStatus`](inc/damp/estimation/sqrt_covariance.hpp#L54) | enum | Observers & estimators | What an estimator's last update did, its last_status(): taken, or refused with the estimate (and a filter's covariance) unchanged |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L123) | block | Linear algebra | Upper triangular view of a square matrix |
| [`upsample`](inc/damp/systems/discretization.hpp#L471) | function | LTI systems (SS / TF / ZPK / discretize) | Upsample a discrete model by an integer factor: sys(z) → sys(zᴸ) at Ts / L |
| [`upsample`](inc/damp/matlab.hpp#L524) | function | MATLAB®-style aliases (host) | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| [`vcat`](inc/damp/matrix/concat.hpp#L180) | function | Linear algebra | Vertical concatenation (same column count) |
| [`voltage_circle_radius`](inc/damp/motor/foc.hpp#L101) | function | Motor control pack (if present) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |
| [`WarmStartActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L131) | block | Runtime controllers | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE` (+1 more overload) |
| [`whiten_reading`](inc/damp/estimation/sqrt_covariance.hpp#L770) | function | Observers & estimators | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| [`with_schroeder_phases`](inc/damp/estimation/excitation/multi_sine.hpp#L188) | function | Observers & estimators | Returns a multi-sine's configuration with the phase of each tone set by Schroeder's rule |
| [`wrap`](inc/damp/math/math.hpp#L660) | function | Scalar math, complex & frames | Wrap x into the half-open interval [min, max) (period max − min) |
| [`wrap_pi`](inc/damp/math/math.hpp#L704) | function | Scalar math, complex & frames | Wrap an angle to [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L722) | function | Scalar math, complex & frames | Wrap an angle to [0, 2π) |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L38) | function | Embedded helpers (controls-adjacent utilities) | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |
| [`write_csv`](inc/damp/simulation/trace_export.hpp#L149) | function | Simulation / SIL harness (host) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L152) | function | Simulation / SIL harness (host) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_npy`](inc/damp/simulation/trace_export.hpp#L181) | function | Simulation / SIL harness (host) | Writes a run as one (samples, signals) float64 array, its columns those of write_csv without their names |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L40) | function | Simulation / SIL harness (host) | Write a C-order float64 array as a .npy file |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L675) | block | Simulation / SIL harness (host) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L655) | block | Simulation / SIL harness (host) | One series for a planar (x, y) scatter / path plot |
| [`zero_sequence`](inc/damp/math/transforms.hpp#L251) | function | Scalar math, complex & frames | Zero-sequence (common-mode) scalar of a three-phase set |
| [`zp2sos`](inc/damp/matlab.hpp#L270) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| [`ZPK`](inc/damp/systems/zpk.hpp#L184) | block | LTI systems (SS / TF / ZPK / discretize) | Zero-pole-gain (ZPK) representation of a SISO LTI system |
| [`zpk`](inc/damp/matlab.hpp#L157) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | function | MATLAB®-style aliases (host) | MATLAB® short alias for ZPK::to_transfer_function |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L410) | block | LTI systems (SS / TF / ZPK / discretize) | Result of converting a transfer function to zero-pole-gain form |

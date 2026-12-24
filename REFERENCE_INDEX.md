# API Reference — Alphabetical Index

Auto-generated from `@brief` doc comments in `inc/damp/`. Regenerate with `python tools/gen_reference.py`. Grouped-by-domain view: [REFERENCE.md](REFERENCE.md).

| Name | Kind | Domain | Description |
| ---- | ---- | ------ | ----------- |
| [`abs`](inc/damp/math/complex.hpp#L384) | function | Scalar math, complex & frames | Returns the magnitude \|z\| of a complex number, without overflow in the squares of the parts (+1 more overload) |
| [`acker`](inc/damp/matlab.hpp#L1047) | function | MATLAB®-style aliases (host) | Single-input pole placement (MATLAB®'s acker) |
| [`acos`](inc/damp/math/math.hpp#L180) | function | Scalar math, complex & frames | Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1] |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L380) | block | Runtime controllers | Projects a controller's command onto linear limits, a safety filter before the actuator, and holds the last safe command when the projection fails |
| [`ActiveSetResult`](inc/damp/design/qp_types.hpp#L135) | block | Design-time synthesis (not PWM-rate) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L54) | block | Runtime controllers | Solves a tick's QP by the active set from the beginning, and keeps nothing between ticks |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L78) | block | Design-time synthesis (not PWM-rate) | Bounds the command u, per input |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L141) | block | Design-time synthesis (not PWM-rate) | Bounds how fast the command moves, its slew rate, per input, in the input's units per second |
| [`AdaptationGate`](inc/damp/estimation/parameter_estimation.hpp#L816) | block | Observers & estimators | Decides whether a new set of parameter estimates is safe to apply, from its confidence and its change |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L936) | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an adaptive step, in one call |
| [`AdaptiveLut1D`](inc/damp/toolbox/lookup.hpp#L454) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L534) | block | Embedded helpers (controls-adjacent utilities) | Updates the values of a 2-D lookup table online from measurements, with the grid fixed |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L389) | block | Simulation / SIL harness (host) | Sets an adaptive solve's tolerances and step limits |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L152) | concept | Simulation / SIL harness (host) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L455) | block | Simulation / SIL harness (host) | Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L65) | enum | Embedded helpers (controls-adjacent utilities) | Selects what AdaptiveLut1D and AdaptiveLut2D do with a sample outside the breakpoint span |
| [`AdmmSettings`](inc/damp/controllers/qp_solvers.hpp#L245) | block | Runtime controllers | Sets the penalty, the tolerances, and the relaxation of an ADMM solve (+1 more overload) |
| [`AdmmSolver`](inc/damp/controllers/qp_solvers.hpp#L352) | block | Runtime controllers | Solves a tick's QP by ADMM, the operator splitting of OSQP, to a set tolerance, starting from the last tick's solution (+1 more overload) |
| [`adrc`](inc/damp/controllers/adrc.hpp#L341) | function | Design-time synthesis (not PWM-rate) | Designs a linear ADRC law from controller and observer bandwidths and the plant gain, deployed at Ts (+1 more overload) |
| [`ADRCController`](inc/damp/controllers/adrc.hpp#L517) | block | Runtime controllers | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it |
| [`ADRCGains`](inc/damp/controllers/adrc.hpp#L67) | block | Runtime controllers | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀ |
| [`ADRCLimits`](inc/damp/controllers/adrc.hpp#L94) | block | Runtime controllers | Holds the limits of an ADRC law: on its command and on the command's move |
| [`ADRCResult`](inc/damp/controllers/adrc.hpp#L124) | block | Design-time synthesis (not PWM-rate) | Holds an ADRC design deployed at a sample period: the bandwidths, the PD gains, the ESO's matrices, the limits the law starts with, and Ts |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L96) | block | Embedded helpers (controls-adjacent utilities) | Converts a raw reading to an engineering value with `y = gain·x + offset` |
| [`align_orientation`](inc/damp/estimation/navigation.hpp#L197) | function | Observers & estimators | Returns the orientation of one accelerometer and one magnetometer reading, to start an attitude filter from (TRIAD) |
| [`all_of`](inc/damp/matrix/core.hpp#L1831) | function | Linear algebra | Returns whether `p` holds for every entry of `A`, as `std::all_of` does on a range |
| [`allmargin`](inc/damp/matlab.hpp#L1684) | function | MATLAB®-style aliases (host) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1663) | block | MATLAB®-style aliases (host) | All classical margins including delay margin (superset of margin) |
| [`allpass`](inc/damp/filters/iir_design.hpp#L1078) | function | Filters & signal conditioning | Designs the continuous second-order all-pass, for an analysis in s (+1 more overload) |
| [`AlphaBeta`](inc/damp/math/transforms.hpp#L192) | block | Scalar math, complex & frames | Holds a quantity's α and β components, on two stationary axes |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L175) | block | Design-time synthesis (not PWM-rate) | Tunes a robust PI (M_s ≈ 1.4) on an FOPDT model, or on a relay test's ultimate point and static gain, by Åström and Hägglund's rule |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L495) | enum | Embedded helpers (controls-adjacent utilities) | Names how two redundant analog channels relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L517) | block | Embedded helpers (controls-adjacent utilities) | Holds the value and the status that cross_check_analog returns |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L74) | block | Embedded helpers (controls-adjacent utilities) | Reads one analog sensor: checks the raw reading against its range and fault bands, then calibrates it to engineering units |
| [`AnalyticDynamics`](inc/damp/systems/model_concepts.hpp#L95) | concept | LTI systems (SS / TF / ZPK / discretize) | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/systems/model_concepts.hpp#L137) | concept | LTI systems (SS / TF / ZPK / discretize) | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L57) | block | Design-time synthesis (not PWM-rate) | Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them |
| [`any_of`](inc/damp/matrix/core.hpp#L1855) | function | Linear algebra | Returns whether `p` holds for some entry of `A`, as `std::any_of` does on a range |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L71) | function | Simulation / SIL harness (host) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`arange`](inc/damp/analysis/linspace.hpp#L115) | function | Frequency-domain analysis (host) | Returns the values from start up to stop, stop left out, step apart (+2 more overloads) |
| [`arg`](inc/damp/math/complex.hpp#L395) | function | Scalar math, complex & frames | Returns the angle of a complex number from the positive real axis, in [−π, π] rad |
| [`array_as`](inc/damp/backend.hpp#L483) | function | Core, configuration & backend vocabulary | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`asin`](inc/damp/math/math.hpp#L157) | function | Scalar math, complex & frames | Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1] |
| [`atan`](inc/damp/math/math.hpp#L141) | function | Scalar math, complex & frames | Returns the arctangent of x, in (−π/2, π/2) rad |
| [`atan2`](inc/damp/math/math.hpp#L129) | function | Scalar math, complex & frames | Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L152) | block | Observers & estimators | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L191) | block | Embedded helpers (controls-adjacent utilities) | Shapes a joystick or RC stick reading into a command |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L48) | block | Embedded helpers (controls-adjacent utilities) | Holds the position of a rotary or linear axis as an exact count together with its scale |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L127) | function | Linear algebra | Solves Lᴴx = b (Lᵀx = b for real T) by backward substitution on a lower factor L, without checking its diagonal |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L397) | block | Simulation / SIL harness (host) | Backward Euler integrator |
| [`balance_states`](inc/damp/systems/realization.hpp#L87) | function | LTI systems (SS / TF / ZPK / discretize) | Balances a model by a diagonal state scaling, so A, B, and C have comparable magnitudes |
| [`balanced_norm`](inc/damp/design/stability.hpp#L60) | function | Design-time synthesis (not PWM-rate) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L495) | function | Design-time synthesis (not PWM-rate) | Transforms a stable model to balanced coordinates, its states in order of their Hankel singular values |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L615) | function | Design-time synthesis (not PWM-rate) | Reduces a stable model to `NR` balanced states |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L79) | block | Design-time synthesis (not PWM-rate) | Holds a balanced realization: the model, its Hankel singular values, and the transform |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L105) | block | Design-time synthesis (not PWM-rate) | Holds a reduced-order model from balanced truncation or residualization, and its error bound |
| [`balreal`](inc/damp/matlab.hpp#L407) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L426) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L906) | function | Filters & signal conditioning | Designs the continuous second-order band-pass, for an analysis in s (+1 more overload) |
| [`bandwidth`](inc/damp/matlab.hpp#L1772) | function | MATLAB®-style aliases (host) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L456) | block | Simulation / SIL harness (host) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`BinomialFilter`](inc/damp/controllers/repetitive.hpp#L111) | block | Runtime controllers | Filters a repetitive controller's internal model with a zero-phase binomial FIR, which rolls its gain off at the high harmonics |
| [`Biquad`](inc/damp/filters/biquad.hpp#L365) | block | Filters & signal conditioning | Runs a second-order IIR section, such as a notch or a band-pass |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L615) | block | Filters & signal conditioning | Runs an IIR filter of any order as second-order sections in series |
| [`BiquadResult`](inc/damp/filters/biquad.hpp#L77) | block | Filters & signal conditioning | Holds the coefficients of a second-order section, which Biquad runs |
| [`bit_cast`](inc/damp/backend.hpp#L168) | function | Core, configuration & backend vocabulary | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L174) | function | Core, configuration & backend vocabulary | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L527) | block | Embedded helpers (controls-adjacent utilities) | Generates a square wave while enabled, with separate on and off times (the BLINK flasher) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L190) | function | Linear algebra | Places matrices along a diagonal, zeros elsewhere: `blkdiag(Q, R)` is [Q 0; 0 R] |
| [`Block`](inc/damp/matrix/block.hpp#L74) | block | Linear algebra | Reads and writes a Rows × Cols block of a matrix in place, made by `A.block<R, C>(i, j)` |
| [`bode`](inc/damp/analysis/frequency.hpp#L344) | function | Frequency-domain analysis (host) | Computes the Bode data of a SISO state-space model, continuous or discrete: its magnitude and phase over a grid (+2 more overloads) |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L961) | function | Simulation / SIL harness (host) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L947) | function | Simulation / SIL harness (host) | Plot magnitude and phase Bode subplots |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L100) | block | Frequency-domain analysis (host) | Holds a SISO model's Bode data, its magnitude and phase at each frequency, and reads its margins and bandwidth |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L100) | block | Embedded helpers (controls-adjacent utilities) | Limits each channel of a vector to a closed interval |
| [`BrysonWeights`](inc/damp/design/bryson_weights.hpp#L60) | block | Design-time synthesis (not PWM-rate) | Weights an LQ cost by the largest acceptable value of each state or output and of each input, by Bryson's rule (+3 more overloads) |
| [`Button`](inc/damp/toolbox/io.hpp#L257) | block | Embedded helpers (controls-adjacent utilities) | Debounces a momentary push-button and reports its press and release edges and a long press |
| [`c2d`](inc/damp/matlab.hpp#L489) | function | MATLAB®-style aliases (host) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`CachedZoh`](inc/damp/simulation/cached_zoh.hpp#L63) | block | Simulation / SIL harness (host) | Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them |
| [`canon`](inc/damp/matlab.hpp#L578) | function | MATLAB®-style aliases (host) | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| [`care`](inc/damp/design/riccati.hpp#L1416) | function | Design-time synthesis (not PWM-rate) | Solves the continuous algebraic Riccati equation (CARE) for its stabilizing solution X, without a gain |
| [`carlson_factor`](inc/damp/estimation/sqrt_covariance.hpp#L985) | function | Observers & estimators | Row m's Carlson rotation applied to the factor and the estimate: S ← S T, x̂ += P c̃ᵀ·gain |
| [`carlson_later_rows`](inc/damp/estimation/sqrt_covariance.hpp#L1000) | function | Observers & estimators | Row m's Carlson rotation applied to the rows of the reading after it, which move with the factor, and to their innovations |
| [`carlson_row`](inc/damp/estimation/sqrt_covariance.hpp#L956) | function | Observers & estimators | Carlson's coefficients for row m of CS into row, taken from the last column to the first (carlson_update()) |
| [`carlson_update`](inc/damp/estimation/sqrt_covariance.hpp#L1038) | function | Observers & estimators | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| [`CarlsonRow`](inc/damp/estimation/sqrt_covariance.hpp#L945) | block | Observers & estimators | Carlson's rotation for one row of a whitened reading (carlson_update()): its coefficients, where they end, and the row's innovation standard deviation |
| [`Cascade`](inc/damp/controllers/composition.hpp#L122) | block | Runtime controllers | Runs two SISO controllers in cascade: the outer one's command is the inner one's reference |
| [`Case`](inc/damp/simulation/sweep.hpp#L51) | block | Simulation / SIL harness (host) | Holds a value with a name: a plant of a sweep, its measures, or a run on a figure |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L360) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L242) | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set |
| [`cbf_relative_degree_2`](inc/damp/controllers/action_governor.hpp#L316) | function | Design-time synthesis (not PWM-rate) | Builds the inequality on the command that keeps a system in its safe set, from a barrier the command moves through its second derivative |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L192) | block | Runtime controllers | Holds one linear inequality A u ≤ b on the command, from a control barrier function |
| [`cbrt`](inc/damp/math/math.hpp#L116) | function | Scalar math, complex & frames | Returns the cube root ∛x, negative for a negative x |
| [`ceil`](inc/damp/math/math.hpp#L476) | function | Scalar math, complex & frames | Returns the smallest integer ≥ x |
| [`checked_status`](inc/damp/design/status.hpp#L149) | function | Design-time synthesis (not PWM-rate) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`chirp`](inc/damp/estimation/excitation/chirp.hpp#L143) | function | Observers & estimators | Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts |
| [`Chirp`](inc/damp/estimation/excitation/chirp.hpp#L169) | block | Observers & estimators | Generates a chirp, a sine whose frequency sweeps from one value to another over a set time |
| [`ChirpMode`](inc/damp/estimation/excitation/chirp.hpp#L24) | enum | Observers & estimators | Selects how a chirp's frequency moves from its start to its end |
| [`ChirpResult`](inc/damp/estimation/excitation/chirp.hpp#L83) | block | Observers & estimators | Holds the design of a chirp: its spec, its period, and whether and why it failed |
| [`ChirpSpec`](inc/damp/estimation/excitation/chirp.hpp#L40) | block | Observers & estimators | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L200) | function | Linear algebra | Factors a symmetric (Hermitian) positive definite A as L Lᴴ, with L lower triangular |
| [`cholesky_downdate`](inc/damp/estimation/sqrt_covariance.hpp#L1322) | function | Observers & estimators | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L372) | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) positive definite A, by Cholesky, A = L Lᴴ |
| [`clamp`](inc/damp/backend.hpp#L383) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L406) | function | Core, configuration & backend vocabulary | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| [`clamp_with_side`](inc/damp/backend.hpp#L439) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`Clamped`](inc/damp/backend.hpp#L412) | block | Core, configuration & backend vocabulary | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L392) | enum | Core, configuration & backend vocabulary | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo), or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L508) | function | Scalar math, complex & frames | Transforms three phase quantities abc into the dq frame, Clarke then Park (+2 more overloads) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L306) | function | Scalar math, complex & frames | Transforms three phase quantities abc into the stationary αβ frame (Clarke) |
| [`class`](inc/damp/design/qp_types.hpp#L59) | enum | Design-time synthesis (not PWM-rate) | Says how a QP solve ended, or that there was no solve (Refused) (+1 more overload) |
| [`class`](inc/damp/encoder/gate.hpp#L29) | enum | Embedded helpers (controls-adjacent utilities) | Says what an EncoderGate did with a reading (+2 more overloads) |
| [`class`](inc/damp/estimation/relay_autotune.hpp#L374) | enum | Observers & estimators | Names the state of a relay test (+1 more overload) |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L393) | function | Embedded helpers (controls-adjacent utilities) | Classifies x against the valid span and the wire-fault limits of range |
| [`close_loop`](inc/damp/design/close_loop.hpp#L749) | function | Design-time synthesis (not PWM-rate) | Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L650) | function | Design-time synthesis (not PWM-rate) | Computes the poles of a plant under state feedback u = −K·x, the eigenvalues of A − B·K |
| [`ClosedLoopModel`](inc/damp/design/close_loop.hpp#L187) | block | Design-time synthesis (not PWM-rate) | Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads |
| [`ColumnsFrom`](inc/damp/estimation/sqrt_covariance.hpp#L474) | block | Observers & estimators | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize<FactorShape::lower>() reads first at its step i, loaded there, so E is never copied whole |
| [`ColumnsInPlace`](inc/damp/estimation/sqrt_covariance.hpp#L460) | block | Observers & estimators | E as it is: triangularize() on an E whose every column is in place |
| [`ColVec`](inc/damp/matrix/colvec.hpp#L54) | block | Linear algebra | Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript |
| [`ColView`](inc/damp/matrix/views.hpp#L367) | block | Linear algebra | Reads and writes one column of a matrix in place, made by `A.col(j)` |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L37) | function | Filters & signal conditioning | Returns the MovingAverage window that removes a ripple and all its harmonics |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L144) | function | Embedded helpers (controls-adjacent utilities) | Combines a quadrature counter with the phase inside the period into an absolute position |
| [`command_info`](inc/damp/analysis/run_metrics.hpp#L261) | function | Frequency-domain analysis (host) | Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits |
| [`CommandInfo`](inc/damp/analysis/run_metrics.hpp#L53) | block | Frequency-domain analysis (host) | Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L84) | block | Design-time synthesis (not PWM-rate) | Holds a projected command, whether it was changed, and how the projection ended |
| [`companion_form`](inc/damp/systems/realization.hpp#L631) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to companion form, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L321) | function | Observers & estimators | Designs a complementary filter from its crossover time constant τ |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L672) | block | Observers & estimators | Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation (+1 more overload) |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L268) | block | Observers & estimators | Design result for a complementary filter: crossover time constant τ and status |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L179) | block | Observers & estimators | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading |
| [`complex`](inc/damp/math/complex.hpp#L54) | block | Scalar math, complex & frames | Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic |
| [`compute_eigenvalues`](inc/damp/matrix/eigen.hpp#L1442) | function | Linear algebra | Computes the eigenvalues of a real square matrix, and its Schur vectors |
| [`conj`](inc/damp/math/complex.hpp#L401) | function | Scalar math, complex & frames | Returns a real number as its own conjugate (+1 more overload) |
| [`constant_power_torque_limit`](inc/damp/motor/foc.hpp#L85) | function | Motor control pack (if present) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L195) | block | Embedded helpers (controls-adjacent utilities) | Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state |
| [`ConstMatrix`](inc/damp/matrix/const_matrix.hpp#L54) | block | Linear algebra | Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1 |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L447) | function | Design-time synthesis (not PWM-rate) | Computes the controllability Gramian W_c of a model, in its time domain |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L108) | function | Design-time synthesis (not PWM-rate) | Forms the controllability matrix [B, AB, A²B, …, Aⁿ⁻¹B] |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L832) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to controllability staircase form, its controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L533) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to controllable canonical form: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`Convention`](inc/damp/math/transforms.hpp#L80) | enum | Scalar math, complex & frames | Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant |
| [`ConvertsExactly`](inc/damp/matrix/matrix_traits.hpp#L77) | concept | Linear algebra | Matrix elements of type From convert to To without rounding: the same type, or a real into the complex of its own precision |
| [`copysign`](inc/damp/math/math.hpp#L600) | function | Scalar math, complex & frames | Returns the magnitude of mag with the sign of sgn_src |
| [`corners`](inc/damp/simulation/sweep.hpp#L102) | function | Simulation / SIL harness (host) | Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other |
| [`cos`](inc/damp/matrix/functions.hpp#L1410) | function | Linear algebra | Computes the matrix cosine cos(A) by scaling and the double-angle formula |
| [`cos`](inc/damp/math/math.hpp#L199) | function | Scalar math, complex & frames | Returns the cosine of an angle x in radians |
| [`cosh`](inc/damp/matrix/functions.hpp#L1448) | function | Linear algebra | Computes the matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`Counter`](inc/damp/toolbox/logic.hpp#L360) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up on one input and down on another |
| [`covariance_factor_or_identity`](inc/damp/estimation/sqrt_covariance.hpp#L300) | function | Observers & estimators | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| [`covariance_of_factor`](inc/damp/estimation/sqrt_covariance.hpp#L161) | function | Observers & estimators | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L573) | function | Embedded helpers (controls-adjacent utilities) | Compares two calibrated readings of redundant sensors and returns their agreed value, or why there is none |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L348) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges down from a preset and signals when the count reaches 0 (the CTD down-counter) |
| [`ctrb`](inc/damp/matlab.hpp#L450) | function | MATLAB®-style aliases (host) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L619) | function | MATLAB®-style aliases (host) | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform, and rank |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L310) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up from 0 and signals when the count reaches a preset (the CTU up-counter) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L387) | block | Embedded helpers (controls-adjacent utilities) | Counts rising edges up and down and signals at the preset and at 0 (the CTUD up-down counter) |
| [`current_loop_pi`](inc/damp/motor/foc.hpp#L66) | function | Motor control pack (if present) | The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, deployed at `Ts`: design::pid of the gains Kp = ω_c·L, Kᵢ = ω_c·R |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L387) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements) (+1 more overload) |
| [`CutoffSpec`](inc/damp/filters/iir_design.hpp#L52) | block | Filters & signal conditioning | Sets the cutoff of a first-order filter or a Butterworth filter |
| [`d2c`](inc/damp/matlab.hpp#L535) | function | MATLAB®-style aliases (host) | MATLAB® d2c: the continuous model a discrete one samples |
| [`d2d`](inc/damp/matlab.hpp#L522) | function | MATLAB®-style aliases (host) | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | function | Frequency-domain analysis (host) | Computes the natural frequency, damping ratio, and time constant of each pole of A |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L1373) | function | Design-time synthesis (not PWM-rate) | Converts a percent overshoot to the damping ratio of the second-order response that has it |
| [`dare`](inc/damp/design/riccati.hpp#L1324) | function | Design-time synthesis (not PWM-rate) | Solves the discrete algebraic Riccati equation (DARE) for its stabilizing solution X, without a gain |
| [`DareCost`](inc/damp/controllers/mpc_types.hpp#L234) | block | Runtime controllers | Ends an MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`DareMethod`](inc/damp/design/riccati.hpp#L1146) | enum | Design-time synthesis (not PWM-rate) | Selects the solver `dare()` uses |
| [`db2mag`](inc/damp/math/math.hpp#L682) | function | Scalar math, complex & frames | Converts decibels to a magnitude, 10^(db/20) |
| [`dcgain`](inc/damp/analysis/norms.hpp#L43) | function | Frequency-domain analysis (host) | Computes the steady-state gain of a model, its response to a constant input |
| [`DCM`](inc/damp/math/geometry.hpp#L128) | block | Scalar math, complex & frames | Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L64) | function | Embedded helpers (controls-adjacent utilities) | Applies a dead zone over `[lower, upper]`, as Simulink®'s Dead Zone block does (+1 more overload) |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L292) | block | Embedded helpers (controls-adjacent utilities) | Rejects contact bounce and brief glitches: the output adopts the input only after the input has differed from the output for the stable time |
| [`decltype`](inc/damp/backend.hpp#L499) | function | Core, configuration & backend vocabulary | Returns `x` in the scalar U, as `x.as<U>()` does on a matrix, a design's result, or a model, for a template |
| [`decltype`](inc/damp/matrix/core.hpp#L1877) | function | Linear algebra | Returns the R × C block at (r, c), as `m.block<R, C>(r, c)` does, for a template, where the member call needs `.template` (+5 more overloads) |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L117) | function | Embedded helpers (controls-adjacent utilities) | Decodes a sine and cosine pair into its phase and its amplitude |
| [`decoupling_feedforward`](inc/damp/motor/foc.hpp#L113) | function | Motor control pack (if present) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | function | Linear algebra | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`deg2rad`](inc/damp/math/math.hpp#L704) | function | Scalar math, complex & frames | Converts degrees to radians, deg·π/180 |
| [`Delay`](inc/damp/filters/delay.hpp#L58) | block | Filters & signal conditioning | Delays a signal by a whole number of samples |
| [`DelaySpec`](inc/damp/filters/pade.hpp#L33) | block | Filters & signal conditioning | Sets the time delay that a Padé approximation models |
| [`DemandLimit`](inc/damp/toolbox/bounds.hpp#L296) | block | Embedded helpers (controls-adjacent utilities) | Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade |
| [`DemandLimits`](inc/damp/toolbox/bounds.hpp#L358) | block | Embedded helpers (controls-adjacent utilities) | Nests several caps on what an LQ gain's terms ask of one state: each clamps the share of its own terms, and the clamped share feeds the cap around it |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L256) | block | Design-time synthesis (not PWM-rate) | Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s) |
| [`det`](inc/damp/matrix/functions.hpp#L201) | function | Linear algebra | Computes the determinant det(A) of a square matrix |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L439) | block | Embedded helpers (controls-adjacent utilities) | Captures a data bit on each rising edge of a clock and holds it (a D flip-flop) |
| [`diag`](inc/damp/matrix/concat.hpp#L96) | function | Linear algebra | Builds a square diagonal matrix from its diagonal entries, `diag(10.0, 0.1, 100.0)` (+4 more overloads) |
| [`Diagonal`](inc/damp/matrix/views.hpp#L43) | block | Linear algebra | Reads and writes the diagonal of a square matrix in place, made by `A.diagonal()` |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L330) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into left and right track commands, as a differential (tank) drive does |
| [`DirectQuadrature`](inc/damp/math/transforms.hpp#L111) | block | Scalar math, complex & frames | Holds a quantity's d and q components, on axes that turn with the rotor or the grid |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L187) | block | Simulation / SIL harness (host) | Discrete-time integrator (no integration, just one step) |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L554) | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the discrete Lyapunov solution, A X Aᵀ − X + B Bᵀ = 0 with X = RᵀR |
| [`DiscreteDynamics`](inc/damp/systems/model_concepts.hpp#L119) | concept | LTI systems (SS / TF / ZPK / discretize) | Discrete-time nonlinear dynamics xₖ₊₁ = f(xₖ, uₖ): a Dynamics whose member sample_time() gives the period of one step |
| [`DiscreteModel`](inc/damp/systems/dynamics.hpp#L255) | block | LTI systems (SS / TF / ZPK / discretize) | Marks a model as discrete, xₖ₊₁ = f(xₖ, uₖ), with the period of one step |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L70) | enum | LTI systems (SS / TF / ZPK / discretize) | Names the map from a continuous model to a discrete one: ZOH, Tustin, or forward Euler |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L93) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a discretized, resampled, or undiscretized model with its status, and reads like an optional |
| [`discretize`](inc/damp/systems/discretization.hpp#L412) | function | LTI systems (SS / TF / ZPK / discretize) | Discretizes a continuous model at a sample time, by ZOH (the default), Tustin, or forward Euler (+3 more overloads) |
| [`discretize_lqr_cost`](inc/damp/design/riccati.hpp#L1847) | function | Design-time synthesis (not PWM-rate) | Converts a continuous plant's LQ cost to the weights per step of its sampled form, at Ts |
| [`discretize_process_noise`](inc/damp/estimation/kalman.hpp#L221) | function | Observers & estimators | Computes the covariance that a continuous process noise adds to a sampled model over one period |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L157) | function | Frequency-domain analysis (host) | Computes the disk margin of a SISO loop L under negative feedback: the gain and phase it tolerates varying together |
| [`diskmargin`](inc/damp/matlab.hpp#L1701) | function | MATLAB®-style aliases (host) | Disk margin of a SISO loop (+1 more overload) |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L35) | block | Frequency-domain analysis (host) | Holds the disk margin of a SISO loop: the disk size α, and the gain and phase margins it guarantees together |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L178) | block | Design-time synthesis (not PWM-rate) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L660) | concept | Design-time synthesis (not PWM-rate) | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L676) | concept | Design-time synthesis (not PWM-rate) | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L470) | block | Embedded helpers (controls-adjacent utilities) | Passes a data bit through while enabled and holds it otherwise (a transparent D latch) |
| [`dlqr`](inc/damp/matlab.hpp#L1120) | function | MATLAB®-style aliases (host) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L512) | function | Design-time synthesis (not PWM-rate) | Solves the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`dlyap`](inc/damp/matlab.hpp#L1792) | function | MATLAB®-style aliases (host) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1812) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`dob`](inc/damp/estimation/dob.hpp#L656) | function | Observers & estimators | Designs the disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`DOB`](inc/damp/estimation/dob.hpp#L1063) | block | Observers & estimators | Runs a disturbance observer, which estimates the disturbance at the plant's input and subtracts it from your controller's command |
| [`DOBLimits`](inc/damp/estimation/dob.hpp#L104) | block | Observers & estimators | Runtime limits of a disturbance observer: the box it clamps d̂ into |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L424) | block | Observers & estimators | Design result for the disturbance observer, Ohnishi's Pₙ⁻¹·Q |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L316) | block | Observers & estimators | Sets the Q filter of a disturbance observer, as in `DOBSpec{.q_bandwidth = 200.0}` |
| [`Dominant`](inc/damp/toolbox/logic.hpp#L62) | enum | Embedded helpers (controls-adjacent utilities) | Names the input of a Latch that wins when both are true |
| [`DP45`](inc/damp/simulation/integrator.hpp#L832) | block | Simulation / SIL harness (host) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`dpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L267) | function | Motor control pack (if present) | DPWM zero-sequence for a chosen discontinuous scheme |
| [`DqCommand`](inc/damp/motor/foc.hpp#L127) | block | Motor control pack (if present) | Clamped dq voltage command from FOController::step |
| [`DrivenReferences`](inc/damp/design/close_loop.hpp#L54) | block | Design-time synthesis (not PWM-rate) | Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}` |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L303) | block | Embedded helpers (controls-adjacent utilities) | Holds the left and right commands of a two-track drive |
| [`DSOGIPLL`](inc/damp/filters/pll.hpp#L1004) | block | Filters & signal conditioning | Locks to the phase and the frequency of an unbalanced or distorted three-phase signal's positive sequence |
| [`duties_from_phase_voltages`](inc/damp/motor/modulation.hpp#L362) | function | Motor control pack (if present) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| [`Dynamics`](inc/damp/systems/model_concepts.hpp#L57) | concept | LTI systems (SS / TF / ZPK / discretize) | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/systems/model_concepts.hpp#L76) | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`ecef_from_geodetic`](inc/damp/estimation/navigation.hpp#L255) | function | Observers & estimators | Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84 |
| [`eig`](inc/damp/matlab.hpp#L758) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L82) | block | Linear algebra | Holds the eigenvalues of a real square matrix and its Schur vectors |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L700) | function | Design-time synthesis (not PWM-rate) | Eliminates the listed states of a model and keeps the others as they are |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L217) | function | Embedded helpers (controls-adjacent utilities) | Designs an encoder PLL's gains from its natural frequency, and certifies the loop stable at the period between readings |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L111) | block | Embedded helpers (controls-adjacent utilities) | Checks encoder readings before they reach the tracker, and drops the bad ones |
| [`EncoderGateConfig`](inc/damp/encoder/gate.hpp#L44) | block | Embedded helpers (controls-adjacent utilities) | Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L287) | block | Embedded helpers (controls-adjacent utilities) | Tracks an encoder's position and smoothed speed from absolute counts |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L79) | block | Embedded helpers (controls-adjacent utilities) | Design result for an encoder tracking loop: its natural frequency, its gains kₚ and kᵢ, its period, its starting state, whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L49) | block | Embedded helpers (controls-adjacent utilities) | Sets an encoder tracking loop by its natural frequency, critically damped |
| [`enu_from_geodetic`](inc/damp/estimation/navigation.hpp#L317) | function | Observers & estimators | Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding |
| [`enu_from_ned`](inc/damp/estimation/navigation.hpp#L99) | function | Observers & estimators | Converts a NED vector to ENU |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | function | Linear algebra | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`EqualizerSpec`](inc/damp/filters/iir_design.hpp#L137) | block | Filters & signal conditioning | Sets the frequency, the gain, and the quality factor of a peaking or shelving section |
| [`error_info`](inc/damp/analysis/run_metrics.hpp#L204) | function | Frequency-domain analysis (host) | Measures how far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| [`ErrorInfo`](inc/damp/analysis/run_metrics.hpp#L41) | block | Frequency-domain analysis (host) | Holds a response's error against a constant reference over a window, e = y − r |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L372) | block | Observers & estimators | Holds the transition F and the noise input G of one step of an error state |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L472) | block | Observers & estimators | Runs an error-state Kalman filter, which estimates the small error of a state you integrate yourself |
| [`ErrorStateKalmanFilterConfig`](inc/damp/estimation/eskf.hpp#L402) | block | Observers & estimators | Gives an ErrorStateKalmanFilter its process-noise density and its initial covariance |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L336) | block | Simulation / SIL harness (host) | Holds an adaptive solve's local-error tolerance, one number for every state or one per state |
| [`esc`](inc/damp/controllers/esc.hpp#L330) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller from its dither, adaptation gain, and filter corners, deployed at Ts |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L395) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking controller that maximizes a measured power by perturbing the operating point (a converter's duty cycle or reference voltage), deployed at Ts |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L156) | block | Runtime controllers | Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time |
| [`ESCLimits`](inc/damp/controllers/esc.hpp#L107) | block | Runtime controllers | Holds the limits of an extremum-seeking law: on the input it applies, û plus the dither, and on its operating point û |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L180) | block | Design-time synthesis (not PWM-rate) | Holds an extremum-seeking design: the gains, the direction and demodulation phase, the initial operating point, the limits, and the Ts the runtime starts from |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L81) | block | Runtime controllers | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L313) | function | Observers & estimators | Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L355) | function | Observers & estimators | Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L1731) | block | Observers & estimators | Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an IMU, with or without a magnetometer |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L385) | concept | Observers & estimators | Callable that returns one predict step's transition F, or F and G in an |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L187) | block | Observers & estimators | Error-state Kalman filter design: the process-noise density, the readings' covariance, the initial covariance, and whether and why it failed |
| [`eso`](inc/damp/estimation/eso.hpp#L384) | function | Observers & estimators | Designs an extended-state observer of a first- or second-order chain, every pole at −ωo, deployed at Ts (+1 more overload) |
| [`ESO`](inc/damp/estimation/eso.hpp#L567) | block | Observers & estimators | Runs an extended-state observer, which estimates a plant's output, its derivative and the lumped disturbance on it |
| [`ESOGains`](inc/damp/estimation/eso.hpp#L66) | block | Observers & estimators | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀ |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L89) | block | Observers & estimators | Extended-state observer design: the continuous gains β and the discrete ESO at Ts |
| [`estim`](inc/damp/matlab.hpp#L820) | function | MATLAB®-style aliases (host) | Form the state estimator from a plant and an estimator gain |
| [`Euler`](inc/damp/math/geometry.hpp#L271) | block | Scalar math, complex & frames | Holds the three angles of an intrinsic Euler sequence Order, by default `ZYX`: yaw, pitch, and roll |
| [`EulerOrder`](inc/damp/math/geometry.hpp#L96) | enum | Scalar math, complex & frames | Names the axes of an intrinsic Euler sequence, in the order of its three rotations |
| [`EulerXYZ`](inc/damp/math/geometry.hpp#L392) | block | Scalar math, complex & frames | Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX` |
| [`EulerZYX`](inc/damp/math/geometry.hpp#L388) | block | Scalar math, complex & frames | Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r} |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L322) | function | LTI systems (SS / TF / ZPK / discretize) | Evaluates a model's frequency response, G(s) or G(z), at one complex point |
| [`EventSimConfig`](inc/damp/simulation/hybrid.hpp#L73) | block | Simulation / SIL harness (host) | Sets what a piecewise-LTI run records and how many events it takes at most |
| [`Exact`](inc/damp/simulation/integrator.hpp#L221) | block | Simulation / SIL harness (host) | Exact integrator for LTI systems |
| [`exact_differentiator`](inc/damp/filters/differentiator.hpp#L186) | function | Filters & signal conditioning | Designs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L349) | function | Simulation / SIL harness (host) | Exact open-loop step of a single continuous LTI system |
| [`ExactDifferentiator`](inc/damp/filters/differentiator.hpp#L233) | block | Filters & signal conditioning | Runs an exact differentiator, which estimates a signal's derivative without differencing its noise |
| [`ExactDifferentiatorResult`](inc/damp/filters/differentiator.hpp#L84) | block | Filters & signal conditioning | Design result for an exact differentiator: its spec, its period, and whether and why it failed. ExactDifferentiator runs it |
| [`ExactDifferentiatorSpec`](inc/damp/filters/differentiator.hpp#L70) | block | Filters & signal conditioning | Sets an exact differentiator from a bound L on its signal's second derivative |
| [`exp`](inc/damp/math/math.hpp#L330) | function | Scalar math, complex & frames | Returns eˣ, saturated at the largest finite value where it would overflow |
| [`expm`](inc/damp/matrix/functions.hpp#L727) | function | Linear algebra | Computes the matrix exponential exp(A) by scaling and squaring |
| [`expm`](inc/damp/matlab.hpp#L770) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L220) | function | Embedded helpers (controls-adjacent utilities) | Applies the response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L173) | block | Observers & estimators | Runs an extended Kalman filter, which estimates the state of a nonlinear model by linearizing it at the estimate |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L249) | function | Simulation / SIL harness (host) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`extract_frf_features`](inc/damp/estimation/frequency_response.hpp#L955) | function | Observers & estimators | Finds at most MaxPeaks local maxima and MaxValleys local minima of \|G\| in the table |
| [`extract_modes`](inc/damp/estimation/frequency_response.hpp#L887) | function | Observers & estimators | Finds at most MaxModes local maxima of \|G\| in the table, the highest first |
| [`extract_valleys`](inc/damp/estimation/frequency_response.hpp#L926) | function | Observers & estimators | Finds at most MaxModes local minima of \|G\| in the table, the deepest first |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L53) | enum | Embedded helpers (controls-adjacent utilities) | Selects what a Lut1D, Lut2D, or Lut3D query beyond its breakpoints returns |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L464) | block | Runtime controllers | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L57) | enum | Runtime controllers | Selects whether an extremum-seeking law climbs to a maximum or descends to a minimum of the objective |
| [`eye`](inc/damp/matlab.hpp#L698) | function | MATLAB®-style aliases (host) | Create an identity matrix of size n x n |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L193) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge on its input (the F_TRIG block) |
| [`factorable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L328) | function | Observers & estimators | Whether P is a covariance a filter can factor: every entry finite, symmetric (symmetric_finite), and positive semidefinite |
| [`FactorRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L798) | block | Observers & estimators | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| [`FactorShape`](inc/damp/estimation/sqrt_covariance.hpp#L385) | enum | Observers & estimators | The shape of the factor a triangularization reads beside W: dense, or zero above its diagonal (lower triangular or trapezoidal) |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L156) | block | Embedded helpers (controls-adjacent utilities) | Detects a falling edge: returns true on the tick x goes from true to false |
| [`feedback`](inc/damp/systems/state_space.hpp#L480) | function | LTI systems (SS / TF / ZPK / discretize) | Closes a negative feedback loop around two models, y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L959) | function | LTI systems (SS / TF / ZPK / discretize) | Closes unity (or weighted) negative feedback around G_loop and reads the output of G_out |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L220) | concept | Core, configuration & backend vocabulary | An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L204) | concept | Core, configuration & backend vocabulary | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| [`FilteredSignal`](inc/damp/estimation/state_variable_filter.hpp#L204) | block | Observers & estimators | Holds one signal after a state-variable filter: its filtered value and first two derivatives |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L403) | concept | Runtime controllers | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| [`finite_non_negative`](inc/damp/math/math.hpp#L641) | function | Scalar math, complex & frames | Tests whether x is finite and at least 0 |
| [`finite_positive`](inc/damp/math/math.hpp#L631) | function | Scalar math, complex & frames | Tests whether x is finite and greater than 0 |
| [`fir`](inc/damp/filters/fir.hpp#L449) | function | Filters & signal conditioning | Designs a low-pass or a high-pass FIR from its cutoff (+1 more overload) |
| [`fir1`](inc/damp/matlab.hpp#L239) | function | MATLAB®-style aliases (host) | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| [`FirBandSpec`](inc/damp/filters/fir.hpp#L96) | block | Filters & signal conditioning | Sets the length, the band, and the window of a band-pass or band-stop FIR |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L81) | function | Simulation / SIL harness (host) | Returns whether a law that fires every divisor base ticks fires on base tick tick |
| [`FirFilter`](inc/damp/filters/fir.hpp#L585) | block | Filters & signal conditioning | Runs a FIR filter, such as a low-pass with linear phase |
| [`FirResult`](inc/damp/filters/fir.hpp#L114) | block | Filters & signal conditioning | Holds the taps of a FIR filter, which FirFilter runs |
| [`FirSpec`](inc/damp/filters/fir.hpp#L76) | block | Filters & signal conditioning | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR |
| [`first_order_plant_estimator`](inc/damp/estimation/parameter_estimation.hpp#L170) | function | Observers & estimators | Designs an online estimator of a first-order plant's gain K and time constant τ from (y, u) sampled every Ts |
| [`FirstOrderPlantEstimator`](inc/damp/estimation/parameter_estimation.hpp#L246) | block | Observers & estimators | Estimates a first-order plant's gain K and time constant τ online, from its output and input samples |
| [`FirstOrderPlantEstimatorResult`](inc/damp/estimation/parameter_estimation.hpp#L80) | block | Observers & estimators | Holds a first-order plant estimator's design: its RLS on y[k] = a·y[k−1] + b·u[k−1], its confidence scale, and whether and why it failed |
| [`FirstOrderPlantEstimatorSpec`](inc/damp/estimation/parameter_estimation.hpp#L69) | block | Observers & estimators | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L348) | block | Filters & signal conditioning | Runs a first-order IIR section, such as a high-pass (washout) or a low-pass |
| [`FirstOrderSectionResult`](inc/damp/filters/first_order_section.hpp#L161) | block | Filters & signal conditioning | Holds the coefficients of a first-order section, which FirstOrderSection runs |
| [`FirType`](inc/damp/filters/fir.hpp#L29) | enum | Filters & signal conditioning | Names the band a FIR design passes, for design::fir and matlab::fir1 |
| [`FirWindow`](inc/damp/filters/fir.hpp#L43) | enum | Filters & signal conditioning | Names the window that shapes the truncated impulse response of a FIR design |
| [`fit_fopdt`](inc/damp/estimation/fopdt_fit.hpp#L172) | function | Observers & estimators | Fits a first-order-plus-dead-time model to a recorded step test, the time, input, and output of each sample |
| [`fit_friction`](inc/damp/estimation/friction_identification.hpp#L307) | function | Observers & estimators | Fits Fc, Fs, vs, Fv, and an offset to the forces measured at a set of steady speeds |
| [`fit_row`](inc/damp/estimation/sqrt_covariance.hpp#L1088) | function | Observers & estimators | Row m's terms of the reading's InnovationFit: ν̃²/α₀ to the NIS, s/√α₀ to the reciprocal spread |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L321) | function | Simulation / SIL harness (host) | Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L302) | block | Observers & estimators | Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give |
| [`FixedInputs`](inc/damp/design/trim.hpp#L84) | block | Design-time synthesis (not PWM-rate) | Holds the listed inputs at their `OperatingPoint` values during a trim, as in `FixedInputs{0}` (+1 more overload) |
| [`FixedStates`](inc/damp/design/trim.hpp#L51) | block | Design-time synthesis (not PWM-rate) | Holds the listed states at their `OperatingPoint` values during a trim, as in `FixedStates{0, 2}` (+1 more overload) |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L173) | block | Simulation / SIL harness (host) | Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events |
| [`floor`](inc/damp/math/math.hpp#L464) | function | Scalar math, complex & frames | Returns the largest integer ≤ x |
| [`flux_from_Kv`](inc/damp/motor/spm.hpp#L55) | function | Motor control pack (if present) | λ from Kᵥ via torque_constant_from_Kv |
| [`flux_from_torque_constant`](inc/damp/motor/spm.hpp#L37) | function | Motor control pack (if present) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| [`fmod`](inc/damp/math/math.hpp#L507) | function | Scalar math, complex & frames | Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does |
| [`FOController`](inc/damp/motor/foc.hpp#L151) | block | Motor control pack (if present) | dq current regulator: PI + decoupling FF → clamped Vdq |
| [`FOPDT`](inc/damp/design/fopdt.hpp#L31) | block | Design-time synthesis (not PWM-rate) | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| [`FOPDTFitResult`](inc/damp/estimation/fopdt_fit.hpp#L33) | block | Observers & estimators | Holds an FOPDT fit: the model, the point the step started from, the residual, and whether and why the fit failed |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L90) | function | Linear algebra | Solves Lx = b by forward substitution, without checking L's diagonal |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L277) | block | Simulation / SIL harness (host) | Forward Euler integrator |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L764) | function | LTI systems (SS / TF / ZPK / discretize) | Approximates a delay of a fraction of a sample by an all-pass filter of order N (Thiran), z⁻ᴰ for D = delay / Ts |
| [`frequency_response_estimator`](inc/damp/estimation/frequency_response.hpp#L184) | function | Observers & estimators | Designs an estimator of a plant's frequency response at a stepped sine's frequencies, one after another, sampled every Ts (+1 more overload) |
| [`FrequencyLimits`](inc/damp/filters/sogi.hpp#L511) | block | Filters & signal conditioning | Bounds the frequency tracked by a SOGI-FLL or PLL, in Hz |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L79) | block | Frequency-domain analysis (host) | Holds a model's response at one frequency, its magnitude and phase |
| [`FrequencyResponseEstimator`](inc/damp/estimation/frequency_response.hpp#L395) | block | Observers & estimators | Measures a plant's frequency response at a table of frequencies, from its input and output samples |
| [`FrequencyResponseEstimatorResult`](inc/damp/estimation/frequency_response.hpp#L67) | block | Observers & estimators | Holds a frequency-response estimator's design: its frequencies, the samples of each point, its period, and whether and why it failed |
| [`FrfFeatureKind`](inc/damp/estimation/frequency_response.hpp#L535) | enum | Observers & estimators | Tells a peak of \|G\| (a resonance) from a valley (an anti-resonance) |
| [`FrfFeatureResult`](inc/damp/estimation/frequency_response.hpp#L610) | block | Observers & estimators | Holds the peaks and the valleys of a measured frequency response |
| [`FrfMargins`](inc/damp/estimation/frequency_response.hpp#L635) | block | Observers & estimators | Holds the stability margins of a measured open loop |
| [`FrfPoint`](inc/damp/estimation/frequency_response.hpp#L43) | block | Observers & estimators | Holds one measured point G(j2πf) of a frequency response: its magnitude, phase, and coherence |
| [`FrictionFitResult`](inc/damp/estimation/friction_identification.hpp#L33) | block | Observers & estimators | Holds a friction fit: the curve's parameters, the offset in the data, the residual, and whether and why the fit failed |
| [`FrictionParams`](inc/damp/systems/friction.hpp#L51) | block | LTI systems (SS / TF / ZPK / discretize) | Sets the parameters of a friction model, shared by stribeck_force and LuGre |
| [`FsalStep`](inc/damp/simulation/integrator.hpp#L78) | block | Simulation / SIL harness (host) | Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L1066) | function | Linear algebra | Factors A = QR with a square unitary Q, by Householder reflections |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L1029) | block | Linear algebra | Holds a full QR factorization A = QR: Q square and unitary, R upper triangular |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L380) | block | Runtime controllers | Gives the state-feedback gain K directly, in place of an LQ cost or poles |
| [`gain_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L289) | function | Frequency-domain analysis (host) | Returns the gain margin of Bode data at its critical phase crossover, the phase unwrapped |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L399) | concept | Runtime controllers | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| [`gang_of_four`](inc/damp/analysis/sensitivity.hpp#L206) | function | Frequency-domain analysis (host) | Forms the gang of four of a plant P and a controller C on the error, u = C(r − y): the sensitivity, its complement, and the load and noise responses |
| [`gang_of_seven`](inc/damp/analysis/sensitivity.hpp#L149) | function | Frequency-domain analysis (host) | Forms the gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y]: the gang of four and the responses to the reference |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L28) | block | Frequency-domain analysis (host) | Holds the gang of four of a loop u = C(r − y): S, T, PS, and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L44) | block | Frequency-domain analysis (host) | Holds the gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path and the reference responses |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L923) | function | Linear algebra | Computes the generalized eigenvalues of the real pencil A − λB, the λ with det(A − λB) = 0 |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L74) | block | Linear algebra | Holds the finite generalized eigenvalues of A − λB, and how many there are |
| [`Geodetic`](inc/damp/estimation/navigation.hpp#L230) | block | Observers & estimators | Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height |
| [`geomspace`](inc/damp/analysis/linspace.hpp#L68) | function | Frequency-domain analysis (host) | Returns num values spaced evenly on a log scale from start to end, both included: a frequency grid (+1 more overload) |
| [`GivenRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L807) | block | Observers & estimators | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L54) | block | Filters & signal conditioning | Measures a signal's amplitude and phase at one known frequency, over blocks of samples |
| [`gram`](inc/damp/matlab.hpp#L1868) | function | MATLAB®-style aliases (host) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`gravity_nav`](inc/damp/estimation/navigation.hpp#L76) | function | Observers & estimators | Returns the gravity vector in the navigation frame [m/s²] |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L351) | function | Embedded helpers (controls-adjacent utilities) | Passes each lever of a two-lever (H-pattern) drive to its own track, with no mixing |
| [`hadamard`](inc/damp/matrix/core.hpp#L1534) | function | Linear algebra | Multiplies two matrices or views of the same shape and precision entry by entry, the Hadamard product |
| [`Handover`](inc/damp/design/handover.hpp#L66) | block | Design-time synthesis (not PWM-rate) | Makes the return from track() bumpless: the command starts at the tracked input and fades to the law's own with time constant fade_time |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L542) | function | Design-time synthesis (not PWM-rate) | Computes the Hankel singular values of a stable model |
| [`hankelsv`](inc/damp/matlab.hpp#L416) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::hankel_singular_values |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L217) | block | Filters & signal conditioning | Measures a signal's fundamental and its harmonics, with their total harmonic distortion, over blocks of samples |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L208) | block | Runtime controllers | Adds a parallel resonator at each listed harmonic of ω₀, such as `Harmonics{1, 5, 7}` |
| [`hcat`](inc/damp/matrix/concat.hpp#L217) | function | Linear algebra | Places matrices with the same number of rows side by side: `hcat(A, B)` is [A B] |
| [`heading`](inc/damp/estimation/navigation.hpp#L156) | function | Observers & estimators | Returns the heading of a body axis [rad], from north toward east, in an orientation |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L446) | function | Observers & estimators | Computes the heading of a baseline between two antennas, from north toward east, for `update_heading` |
| [`Heun`](inc/damp/simulation/integrator.hpp#L968) | block | Simulation / SIL harness (host) | Heun's method (Improved Euler, RK2) integrator |
| [`highpass`](inc/damp/filters/iir_design.hpp#L1238) | function | Filters & signal conditioning | Designs a Butterworth high-pass of order N in sections, which BiquadCascade runs |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L631) | function | Filters & signal conditioning | Designs the continuous first-order high-pass, for an analysis in s (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L820) | function | Filters & signal conditioning | Designs the continuous second-order high-pass, for an analysis in s (+1 more overload) |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L1481) | function | Filters & signal conditioning | Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`hinfnorm`](inc/damp/matlab.hpp#L1891) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L125) | block | Frequency-domain analysis (host) | Holds the H∞ norm of a stable model, its peak gain over frequency, and the frequency of the peak |
| [`Holds`](inc/damp/holds.hpp#L30) | enum | Core, configuration & backend vocabulary | Lists the parts a runtime holds beyond its gains, each switched on by an option of its design; combine them with `\|` |
| [`HoldsLimits`](inc/damp/concepts.hpp#L113) | concept | Core, configuration & backend vocabulary | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L452) | function | Embedded helpers (controls-adjacent utilities) | Mixes a body-frame velocity command into the four wheel commands of a mecanum or omni drive |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L421) | block | Embedded helpers (controls-adjacent utilities) | Holds the four wheel commands of a mecanum or omni drive in the X configuration |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L112) | block | Simulation / SIL harness (host) | Gives the mode, the input, and the state a piecewise-LTI run takes from an event on |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L83) | block | Simulation / SIL harness (host) | Holds a piecewise-LTI run: a SimulationResult's times, states, outputs, and inputs, and the mode at each sample |
| [`hypot`](inc/damp/math/math.hpp#L100) | function | Scalar math, complex & frames | Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L301) | block | Embedded helpers (controls-adjacent utilities) | Compares a signal with separate on and off thresholds, so noise on a crossing does not chatter the output (a Schmitt trigger) |
| [`imag`](inc/damp/math/complex.hpp#L419) | function | Scalar math, complex & frames | Returns 0, the imaginary part of a real number (+1 more overload) |
| [`impedance`](inc/damp/analysis/frequency.hpp#L1084) | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO impedance model |
| [`impedance_from_admittance`](inc/damp/analysis/frequency.hpp#L1045) | function | Frequency-domain analysis (host) | Computes an impedance over a grid from a SISO admittance model, Z = 1/G |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L938) | block | Frequency-domain analysis (host) | Holds an impedance over a grid, complex and as magnitude and phase |
| [`impulse`](inc/damp/analysis/time_response.hpp#L229) | function | Frequency-domain analysis (host) | Computes the impulse response of a state-space model, an impulse on each input in turn (+1 more overload) |
| [`impulse`](inc/damp/estimation/excitation/impulse.hpp#L101) | function | Observers & estimators | Designs an impulse from its height and its width, at the sample period Ts |
| [`Impulse`](inc/damp/estimation/excitation/impulse.hpp#L135) | block | Observers & estimators | Generates an impulse, a rectangular pulse of a set height and width, then 0 |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L898) | function | Simulation / SIL harness (host) | Plot an impulse response, one trace per input/output pair |
| [`ImpulseResult`](inc/damp/estimation/excitation/impulse.hpp#L53) | block | Observers & estimators | Holds the design of an impulse: its spec, the samples the pulse lasts at Ts, and whether and why it failed |
| [`ImpulseSpec`](inc/damp/estimation/excitation/impulse.hpp#L33) | block | Observers & estimators | Sets an impulse's height and its width |
| [`ImuSample`](inc/damp/estimation/ins_mechanization.hpp#L60) | block | Observers & estimators | Holds one IMU sample in the body frame |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L65) | function | Linear algebra | Computes the infinity norm ‖A‖∞ of a square matrix, its largest absolute row sum |
| [`initial`](inc/damp/analysis/time_response.hpp#L278) | function | Frequency-domain analysis (host) | Computes the free response of a state-space model from a starting state, its input at zero |
| [`InitialCovariance`](inc/damp/estimation/kalman_filter.hpp#L367) | block | Observers & estimators | Starts the recursive Kalman filter from the error covariance given |
| [`InitialEstimate`](inc/damp/design/options.hpp#L141) | block | Design-time synthesis (not PWM-rate) | Starts a recursive estimator from the estimate given, one entry per state or parameter |
| [`InnerOutputs`](inc/damp/design/close_loop.hpp#L104) | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}` |
| [`InnerTicks`](inc/damp/design/inner_ticks.hpp#L47) | block | Design-time synthesis (not PWM-rate) | Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}` |
| [`innovation_dob`](inc/damp/estimation/dob.hpp#L282) | function | Observers & estimators | Designs an innovation DOB updated every Ts, tuned in physical units by a bandwidth and a leak time |
| [`innovation_whitener`](inc/damp/estimation/sqrt_covariance.hpp#L123) | function | Observers & estimators | The whitener W = L⁻¹ of a Kalman design's innovation covariance S = C P Cᵀ + H R Hᵀ = L Lᵀ, lower triangular: a reading's NIS is ‖W ν‖², with no division on the tick, and 1/√det S is the product of W's diagonal. Empty where S does not factor or W is not finite, which design::kalman refuses (`singular`), so a FixedGainObserver of a successful design has one |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L91) | block | Observers & estimators | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InnovationDOB`](inc/damp/estimation/dob.hpp#L822) | block | Observers & estimators | Runs an innovation DOB, which estimates a disturbance from the error of your model's prediction and subtracts it from the command |
| [`InnovationDOBResult`](inc/damp/estimation/dob.hpp#L119) | block | Observers & estimators | Innovation DOB design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and the status |
| [`InnovationDOBSpec`](inc/damp/estimation/dob.hpp#L70) | block | Observers & estimators | Tunes an innovation DOB in physical units, by its bandwidth and its leak time |
| [`InnovationFit`](inc/damp/estimation/sqrt_covariance.hpp#L100) | block | Observers & estimators | What a filter's last update made of its reading: the NIS, the product of the rows' innovation standard deviations, and the reading's size, for nis() and log_likelihood() |
| [`InnovationGate`](inc/damp/estimation/sqrt_covariance.hpp#L76) | block | Observers & estimators | Rejects a reading whose normalized innovation squared, νᵀ S⁻¹ ν with S = C P Cᵀ + R, passes a threshold |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L854) | block | LTI systems (SS / TF / ZPK / discretize) | Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input |
| [`InputDelayStates`](inc/damp/estimation/mhe_shape.hpp#L38) | enum | Observers & estimators | Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L147) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking (+1 more overload) |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L431) | function | Observers & estimators | Predicts the position of an antenna or a marker at a lever arm from the IMU |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L249) | function | Observers & estimators | Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L386) | function | Observers & estimators | Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L551) | function | Observers & estimators | Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L596) | function | Observers & estimators | Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L634) | function | Observers & estimators | Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L666) | function | Observers & estimators | Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L463) | function | Observers & estimators | Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L502) | function | Observers & estimators | Corrects a state with a velocity reading at the IMU, for a filter you hold yourself |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L528) | function | Observers & estimators | Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself |
| [`InsNavigator`](inc/damp/estimation/ins_eskf.hpp#L759) | block | Observers & estimators | Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's biases from an IMU and aiding readings |
| [`InsNoise`](inc/damp/estimation/ins_eskf.hpp#L175) | block | Observers & estimators | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty |
| [`InsState`](inc/damp/estimation/ins_mechanization.hpp#L74) | block | Observers & estimators | Holds a strapdown navigation state: orientation, velocity, position, and the IMU's biases |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L646) | function | Scalar math, complex & frames | Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory) (+1 more overload) |
| [`InstantaneousPower`](inc/damp/math/transforms.hpp#L599) | block | Scalar math, complex & frames | Holds the instantaneous active power p and reactive power q of a three-phase set |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L613) | block | Runtime controllers | Adds an integrator on each tracked output's error, with its own cost, limits, and anti-windup (+3 more overloads) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L708) | block | Runtime controllers | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L61) | block | Simulation / SIL harness (host) | Result of an integration step |
| [`InteriorPointSolver`](inc/damp/controllers/qp_solvers.hpp#L747) | block | Runtime controllers | Solves a tick's QP by an interior-point method, in about as many steps however many limits bind |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L70) | block | Embedded helpers (controls-adjacent utilities) | Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the last reading extrapolated by the speed |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L59) | enum | Embedded helpers (controls-adjacent utilities) | Selects how Lut1D interpolates between breakpoints (a 2-D table stays bilinear; SplineSurface gives a C¹ grid) |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L313) | block | Runtime controllers | Ends an MPC's horizon with the DARE terminal cost, and keeps the last state in that cost's maximal invariant set with up to `NT_max` hard rows |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L41) | block | Design-time synthesis (not PWM-rate) | Holds the polytope G x ≤ h that `design::maximal_invariant_set` computed, and its status |
| [`inverse`](inc/damp/matrix/solve.hpp#L587) | function | Linear algebra | Inverts a square matrix by solving AX = I |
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
| [`is_controllable`](inc/damp/design/stability.hpp#L508) | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, B) is controllable (+1 more overload) |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L357) | function | Embedded helpers (controls-adjacent utilities) | Returns true for a wire fault (FaultLow or FaultHigh), which is not a real reading |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | block | Linear algebra | True if T may be a Matrix element type |
| [`is_observable`](inc/damp/design/stability.hpp#L522) | function | Design-time synthesis (not PWM-rate) | Returns whether the pair (A, C) is observable (+1 more overload) |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L571) | function | Design-time synthesis (not PWM-rate) | Returns whether a model's pair (A, B) is stabilizable: every mode its input cannot reach is stable |
| [`is_stable`](inc/damp/design/stability.hpp#L592) | function | Design-time synthesis (not PWM-rate) | Returns whether a model is stable, in the time domain its Ts gives |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L163) | function | Linear algebra | Tests whether A equals its transpose (real) or its conjugate transpose (complex), to roundoff |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L538) | function | Embedded helpers (controls-adjacent utilities) | Returns true if a channel reading may still be used, in span or saturated |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L352) | function | Embedded helpers (controls-adjacent utilities) | Returns true only for the in-span status |
| [`isfinite`](inc/damp/math/math.hpp#L618) | function | Scalar math, complex & frames | Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L370) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a curvature command into left and right track commands, as the ISO-C single-stick travel control does |
| [`isstable`](inc/damp/matlab.hpp#L1725) | function | MATLAB®-style aliases (host) | Stability predicate for a state-space model (+1 more overload) |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L71) | block | Design-time synthesis (not PWM-rate) | Sets the relative step of the central differences that `design::linearize` and `design::trim` take for a Jacobian |
| [`JordanBlock`](inc/damp/design/poles.hpp#L97) | block | Design-time synthesis (not PWM-rate) | Specifies a closed-loop eigenvalue and the length of the Jordan chain placed at it |
| [`JordanObjective`](inc/damp/design/poles.hpp#L118) | enum | Design-time synthesis (not PWM-rate) | Sets what a placement with several inputs optimizes with its free eigenvectors (JordanPoles) |
| [`JordanPoles`](inc/damp/design/poles.hpp#L167) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective |
| [`joseph_ap_entry`](inc/damp/estimation/joseph.hpp#L42) | function | Observers & estimators | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| [`joseph_ap_read_columns`](inc/damp/estimation/joseph.hpp#L52) | function | Observers & estimators | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| [`joseph_gain`](inc/damp/estimation/joseph.hpp#L66) | function | Observers & estimators | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| [`joseph_row_residual`](inc/damp/estimation/joseph.hpp#L82) | function | Observers & estimators | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| [`joseph_update`](inc/damp/estimation/joseph.hpp#L112) | function | Observers & estimators | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| [`kalman`](inc/damp/estimation/kalman.hpp#L1093) | function | Observers & estimators | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`KalmanFilter`](inc/damp/estimation/kalman_filter.hpp#L951) | block | Observers & estimators | Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick |
| [`KalmanNoise`](inc/damp/estimation/kalman_filter.hpp#L296) | block | Observers & estimators | Gives an estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise covariance R, always a variance and never scaled by Ts |
| [`KalmanResult`](inc/damp/estimation/kalman_filter.hpp#L600) | block | Observers & estimators | The steady-state Kalman filter's design: ObserverResult of the Kalman kind, design::kalman's result (and design::observer's with a KalmanNoise) |
| [`kalmd`](inc/damp/matlab.hpp#L1197) | function | MATLAB®-style aliases (host) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`kron`](inc/damp/matrix/concat.hpp#L275) | function | Linear algebra | Returns the Kronecker product A ⊗ B: each entry of A times the whole of B, a block each |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L684) | function | Design-time synthesis (not PWM-rate) | Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts (+2 more overloads) |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L124) | block | Runtime controllers | Specifies a lag compensator by its crossover, its DC gain boost, and how far below the crossover it sits |
| [`Latch`](inc/damp/toolbox/logic.hpp#L173) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by one input and cleared by another |
| [`Law`](inc/damp/law.hpp#L149) | block | Core, configuration & backend vocabulary | Names the runtime a design deploys as: `Law<kRes, float> law;` (+3 more overloads) |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L368) | block | Linear algebra | Holds the factors of P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L683) | function | Linear algebra | Factors a symmetric (Hermitian) A, definite or not, as P·A·Pᵀ = L·D·Lᴴ, with D block diagonal in 1×1 and 2×2 blocks |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L406) | function | Linear algebra | Solves AX = B for a symmetric (Hermitian) A that need not be definite, by pivoted LDLᴴ |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L550) | function | Design-time synthesis (not PWM-rate) | Designs a lead compensator that adds phase boost at crossover, deployed at Ts (+2 more overloads) |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L843) | function | Design-time synthesis (not PWM-rate) | Designs a lead and a lag in series at one crossover frequency, deployed at Ts (+3 more overloads) |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L1021) | block | Runtime controllers | Runs a lead-lag compensator, first-order sections in series, on the tracking error |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L73) | block | Runtime controllers | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p) |
| [`LeadLagLimits`](inc/damp/controllers/lead_lag.hpp#L155) | block | Runtime controllers | Holds the limits of a lead-lag law: on its output and on the output's move |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L185) | block | Design-time synthesis (not PWM-rate) | Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L138) | block | Runtime controllers | Specifies a lead and a lag in series at one crossover frequency |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L110) | block | Runtime controllers | Specifies a lead compensator by its peak phase boost and target crossover frequency |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L51) | function | Embedded helpers (controls-adjacent utilities) | Interpolates linearly between a and b by the fraction t |
| [`lft`](inc/damp/systems/state_space.hpp#L585) | function | LTI systems (SS / TF / ZPK / discretize) | Closes K around the last outputs and inputs of P, the lower linear fractional transformation |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L584) | function | Embedded helpers (controls-adjacent utilities) | Clamps in to [mn, mx] (the LIMIT selection function) |
| [`LimitCycle`](inc/damp/estimation/relay_autotune.hpp#L148) | block | Observers & estimators | Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled |
| [`linear_modulation_voltage`](inc/damp/motor/modulation.hpp#L125) | function | Motor control pack (if present) | Peak phase voltage at the linear SVPWM hexagon limit |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L167) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a linear axis driven by a leadscrew or belt |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L392) | block | Design-time synthesis (not PWM-rate) | Result of nonlinear operating-point linearization: Jacobians A, B, C, D, operating point, drift ẋ = f(x_op, u_op), and status |
| [`linearize`](inc/damp/design/linearization.hpp#L718) | function | Design-time synthesis (not PWM-rate) | Linearizes a nonlinear `Dynamics` and `Measurement` model about an operating point to obtain continuous Jacobians A, B, C, and D (+1 more overload) |
| [`LinearizedModel`](inc/damp/design/plant_model.hpp#L51) | concept | Design-time synthesis (not PWM-rate) | A model linearized about a point: its StateSpace from to_state_space(), the point as operating_point (an OperatingPoint{.x, .u, .y}), whether the model rests there as at_rest(), and success and status, as design::linearize's LinearizationResult has them |
| [`linmod`](inc/damp/matlab.hpp#L668) | function | MATLAB®-style aliases (host) | MATLAB®-style nonlinear linearization about an operating point |
| [`linspace`](inc/damp/analysis/linspace.hpp#L36) | function | Frequency-domain analysis (host) | Returns num evenly spaced values from start to end, both included: a time grid (+1 more overload) |
| [`locate_zero_crossing_exact`](inc/damp/simulation/hybrid.hpp#L379) | function | Simulation / SIL harness (host) | Locate a state zero-crossing of g(x) on an Exact LTI segment |
| [`log`](inc/damp/matrix/functions.hpp#L1075) | function | Linear algebra | Computes the principal matrix logarithm, the X with exp(X) = A, by inverse scaling and squaring |
| [`log`](inc/damp/math/math.hpp#L348) | function | Scalar math, complex & frames | Returns the natural logarithm ln x, and 0 for x ≤ 0 |
| [`log10`](inc/damp/math/math.hpp#L526) | function | Scalar math, complex & frames | Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0 |
| [`logm`](inc/damp/matlab.hpp#L796) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix logarithm (mat::log) |
| [`LogPolicy`](inc/damp/simulation/hybrid.hpp#L64) | enum | Simulation / SIL harness (host) | Says how often a piecewise-LTI run records a sample |
| [`logspace`](inc/damp/matlab.hpp#L1587) | function | MATLAB®-style aliases (host) | n points from 10ᵃ to 10ᵇ, logarithmically spaced (decade exponents, as MATLAB®'s) |
| [`LogStride`](inc/damp/simulation/sampled_options.hpp#L51) | block | Simulation / SIL harness (host) | Records every n-th integration step of a sampled simulation, and the last of each control period |
| [`loop_at_a_time_disk_margin`](inc/damp/analysis/disk_margin.hpp#L196) | function | Frequency-domain analysis (host) | Computes the disk margin of each channel of a square MIMO loop L, broken one at a time with the others closed |
| [`loop_metrics`](inc/damp/analysis/frequency.hpp#L552) | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's margins, bandwidth, and peak sensitivity in one call (+1 more overload) |
| [`loop_response`](inc/damp/analysis/frequency.hpp#L647) | function | Frequency-domain analysis (host) | Computes a SISO state-space loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve (+1 more overload) |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L54) | block | Frequency-domain analysis (host) | Holds the loop-at-a-time disk margins of a square MIMO loop, one SISO disk margin per channel |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L479) | block | Frequency-domain analysis (host) | Holds a loop's open-loop L, sensitivity S, complementary sensitivity T, and Nyquist curve over a grid |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L207) | block | Design-time synthesis (not PWM-rate) | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L515) | block | Frequency-domain analysis (host) | Holds a loop's margins, closed-loop bandwidth, closest approach to −1, and peak sensitivity |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L189) | block | Linear algebra | Reads the lower triangle of a square matrix in place, made by `A.lower_triangle()`, for `mat::solve(L, B)` |
| [`lowpass`](inc/damp/filters/iir_design.hpp#L1282) | function | Filters & signal conditioning | Designs the continuous Butterworth low-pass of order N, for an analysis in s (+1 more overload) |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L158) | block | Filters & signal conditioning | Runs a Butterworth low-pass of order N, as second-order sections in series |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L543) | function | Filters & signal conditioning | Designs the continuous first-order low-pass, for an analysis in s (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L719) | function | Filters & signal conditioning | Designs the continuous second-order low-pass, for an analysis in s (+1 more overload) |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L67) | block | Filters & signal conditioning | Holds a Butterworth low-pass of order N as its second-order sections, which LowPass runs |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L1429) | function | Filters & signal conditioning | Designs a low shelf from its corner, its gain, and its Q, which `Biquad` runs |
| [`lqg`](inc/damp/matlab.hpp#L1311) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian regulator design |
| [`LQG`](inc/damp/controllers/lqg.hpp#L94) | block | Runtime controllers | Runs an LQG, an LQR on an estimator's estimate: the `StateFeedback` of a design with an estimator and no integrators |
| [`LQGI`](inc/damp/controllers/lqgi.hpp#L89) | block | Runtime controllers | Runs an LQGI, an LQI on an estimator's estimate: the `StateFeedback` of a design with an estimator and integrators |
| [`LQGIResult`](inc/damp/controllers/lqgi.hpp#L36) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQGI design with a `KalmanNoise`: the gain on [x; ξ], the Kalman filter, and the integral action |
| [`lqgreg`](inc/damp/matlab.hpp#L1339) | function | MATLAB®-style aliases (host) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`LQGResult`](inc/damp/controllers/lqg.hpp#L38) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQG design with a `KalmanNoise`: the gain and the steady-state Kalman filter |
| [`lqgtrack`](inc/damp/matlab.hpp#L1389) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1271) | function | MATLAB®-style aliases (host) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`LQI`](inc/damp/controllers/lqi.hpp#L89) | block | Runtime controllers | Runs an LQI on the measured state: the `StateFeedback` of a design with integrators and no estimator |
| [`LQIResult`](inc/damp/controllers/lqi.hpp#L38) | block | Design-time synthesis (not PWM-rate) | Names the result of an LQI design: the gain on [x; ξ], with the delay states of an input delay before ξ, and the integral action |
| [`lqr`](inc/damp/matlab.hpp#L1100) | function | MATLAB®-style aliases (host) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`LQR`](inc/damp/controllers/lqr.hpp#L74) | block | Runtime controllers | Runs an LQR on the measured state: the `StateFeedback` of a design with no integrators and no estimator |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L65) | block | Design-time synthesis (not PWM-rate) | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant |
| [`LQRCostResult`](inc/damp/design/riccati.hpp#L1703) | block | Design-time synthesis (not PWM-rate) | Holds the weights per step of a continuous LQ cost, and the status of the conversion |
| [`lqrd`](inc/damp/matlab.hpp#L1136) | function | MATLAB®-style aliases (host) | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`LQRResult`](inc/damp/design/riccati.hpp#L1635) | block | Design-time synthesis (not PWM-rate) | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr, and lqry return |
| [`lqry`](inc/damp/matlab.hpp#L1223) | function | MATLAB®-style aliases (host) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`LqShape`](inc/damp/controllers/lq_shape.hpp#L42) | block | Runtime controllers | Names the sizes of an LQ law and what it holds beyond its gains: the shape of a `design::StateFeedbackResult` and of the `StateFeedback` that runs it |
| [`lsim`](inc/damp/analysis/time_response.hpp#L318) | function | Frequency-domain analysis (host) | Computes the response of a state-space model to an input signal of your own, sampled on the grid (+1 more overload) |
| [`lsiminfo`](inc/damp/matlab.hpp#L1569) | function | MATLAB®-style aliases (host) | Transient characteristics of a signal: analysis::response_info |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L914) | function | Simulation / SIL harness (host) | Plot a forced (lsim) simulation, one trace per output |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L95) | block | Frequency-domain analysis (host) | Holds one response on a time grid: its outputs and its states |
| [`lu_decomposition`](inc/damp/matrix/decomposition.hpp#L748) | function | Linear algebra | Factors PA = LU with partial pivoting: L unit lower triangular, U upper triangular |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L517) | function | Linear algebra | Solves AX = B for a square A by LU with partial pivoting |
| [`LuGre`](inc/damp/systems/friction.hpp#L172) | block | LTI systems (SS / TF / ZPK / discretize) | Runs a dynamic friction model, with presliding and breakaway as well as steady sliding |
| [`Lut1D`](inc/damp/toolbox/lookup.hpp#L128) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value from a table of increasing breakpoints in one dimension |
| [`Lut2D`](inc/damp/toolbox/lookup.hpp#L222) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value bilinearly from a grid of breakpoints in two dimensions |
| [`Lut3D`](inc/damp/toolbox/lookup.hpp#L295) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a value trilinearly from a grid of breakpoints in three dimensions |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L80) | function | Embedded helpers (controls-adjacent utilities) | Returns the index of the interpolation segment that contains x |
| [`lyap`](inc/damp/design/lyapunov.hpp#L483) | function | Design-time synthesis (not PWM-rate) | Solves the continuous Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyap`](inc/damp/matlab.hpp#L1782) | function | MATLAB®-style aliases (host) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1802) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L535) | function | Design-time synthesis (not PWM-rate) | Computes the Cholesky factor R of the continuous Lyapunov solution, A X + X Aᵀ + B Bᵀ = 0 with X = RᵀR |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L447) | function | Observers & estimators | Designs a Madgwick filter from the gain β you choose (+1 more overload) |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L1039) | block | Observers & estimators | Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a magnetometer, or the first two alone, by gradient descent |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L362) | block | Observers & estimators | Gives the gain β of a Madgwick filter directly |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L380) | block | Observers & estimators | Madgwick filter design: its gain β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L344) | block | Observers & estimators | Sets a Madgwick filter's gain from its gyroscope's measurement error |
| [`mag2db`](inc/damp/math/math.hpp#L668) | function | Scalar math, complex & frames | Converts a magnitude to decibels, 20·log₁₀(mag) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L582) | function | Observers & estimators | Designs a Mahony filter from its proportional and integral gains |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L1281) | block | Observers & estimators | Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a gyroscope, an accelerometer, and a magnetometer, or the first two alone |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L496) | block | Observers & estimators | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L515) | block | Observers & estimators | Mahony filter design: its gains Kp and Ki, and whether and why it failed |
| [`make1DOF`](inc/damp/matlab.hpp#L357) | function | MATLAB®-style aliases (host) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L373) | function | MATLAB®-style aliases (host) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1636) | function | MATLAB®-style aliases (host) | Gain and phase margins of a SISO loop over a frequency grid |
| [`MarginResult`](inc/damp/matlab.hpp#L1615) | block | MATLAB®-style aliases (host) | Gain/phase margins and their crossover frequencies |
| [`margins_from_frf`](inc/damp/estimation/frequency_response.hpp#L1004) | function | Observers & estimators | Finds the gain crossover and the phase crossover of the table, and the margin at each |
| [`Matrix`](inc/damp/matrix/core.hpp#L519) | block | Linear algebra | Holds a fixed-size matrix on the stack, with its arithmetic, in constant expressions or at run time |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | concept | Linear algebra | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | concept | Linear algebra | Concept for a MatrixLike type with specific dimensions |
| [`max`](inc/damp/backend.hpp#L346) | function | Core, configuration & backend vocabulary | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`max_iq`](inc/damp/motor/spm.hpp#L113) | function | Motor control pack (if present) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| [`max_torque_at_speed`](inc/damp/motor/spm.hpp#L169) | function | Motor control pack (if present) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L287) | function | Design-time synthesis (not PWM-rate) | Computes the largest set of states from which x⁺ = A x stays inside G₀ x ≤ h₀ |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L516) | block | Design-time synthesis (not PWM-rate) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick |
| [`Measurement`](inc/damp/systems/model_concepts.hpp#L70) | concept | LTI systems (SS / TF / ZPK / discretize) | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementJacobian`](inc/damp/systems/model_concepts.hpp#L83) | block | LTI systems (SS / TF / ZPK / discretize) | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L141) | function | Observers & estimators | Integrates one IMU sample, as read, into a navigation state, less the state's biases |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L107) | function | Observers & estimators | Integrates one IMU sample, its biases already taken off, into a navigation state |
| [`MedianFilter`](inc/damp/filters/median.hpp#L43) | block | Filters & signal conditioning | Removes spikes from a signal by taking the median of its last N samples |
| [`mhe`](inc/damp/estimation/mhe.hpp#L272) | function | Observers & estimators | Designs a moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| [`MHE`](inc/damp/estimation/mhe.hpp#L448) | block | Observers & estimators | Runs a moving-horizon estimator, which fits the states over a window of samples to the readings and holds the estimate inside limits |
| [`MHELimits`](inc/damp/estimation/mhe_types.hpp#L336) | block | Observers & estimators | Runtime limits of a moving-horizon estimator: bounds on the states its StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model bounds on the disturbance estimate d̂, in d's units |
| [`MHEResult`](inc/damp/estimation/mhe_types.hpp#L386) | block | Observers & estimators | Moving-horizon estimator design: the window QP's data, which `design::mhe` forms and `damp::MHE` runs on |
| [`MheShape`](inc/damp/estimation/mhe_shape.hpp#L55) | block | Observers & estimators | Names the sizes of a moving-horizon estimator and what it holds beyond its window: the shape of a `design::MHEResult` and of the `MHE` that runs it |
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1121) | function | Frequency-domain analysis (host) | Tests a source and a load for stability together by Middlebrook's criterion, from their impedances |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L960) | block | Frequency-domain analysis (host) | Holds Middlebrook's test of a source and a load: the minor loop gain, its margins, and the two impedances |
| [`min`](inc/damp/backend.hpp#L340) | function | Core, configuration & backend vocabulary | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L90) | block | Design-time synthesis (not PWM-rate) | Holds a minimal realization: the reduced model, its order, and the number of states removed |
| [`MinimalZPKResult`](inc/damp/design/minreal.hpp#L164) | block | Design-time synthesis (not PWM-rate) | Holds a zero-pole-gain model with its matching pole-zero pairs cancelled, and the number of pairs |
| [`minmax`](inc/damp/backend.hpp#L452) | function | Core, configuration & backend vocabulary | Ordered {min, max} pair returned by value (+1 more overload) |
| [`minreal`](inc/damp/design/minreal.hpp#L442) | function | Design-time synthesis (not PWM-rate) | Removes the uncontrollable and unobservable modes of a model (+1 more overload) |
| [`minreal`](inc/damp/matlab.hpp#L387) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::minreal, with its default tolerance √ε (+1 more overload) |
| [`mix`](inc/damp/systems/state_space.hpp#L845) | function | LTI systems (SS / TF / ZPK / discretize) | Folds plant outputs into one input, v = g·u + Σ kᵢ·yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L918) | function | LTI systems (SS / TF / ZPK / discretize) | Combines a model's outputs into one, y = Σ αⱼ·yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L319) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to its real modal form: A block diagonal, one block per mode |
| [`ModeExtractorResult`](inc/damp/estimation/frequency_response.hpp#L587) | block | Observers & estimators | Holds the peaks or the valleys of a measured frequency response, at most MaxModes of them |
| [`ModeExtractorSpec`](inc/damp/estimation/frequency_response.hpp#L572) | block | Observers & estimators | Sets which peaks and valleys the extraction keeps from a measured frequency response |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L63) | enum | Design-time synthesis (not PWM-rate) | Selects how a reduction eliminates states: drop them, or hold them at their steady state |
| [`modred`](inc/damp/matlab.hpp#L439) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`modulation_duty_cycles`](inc/damp/motor/modulation.hpp#L404) | function | Motor control pack (if present) | Carrier-based VSI duty cycles from an αβ voltage command |
| [`modulation_index`](inc/damp/motor/modulation.hpp#L163) | function | Motor control pack (if present) | Modulation index relative to the linear SVPWM circle |
| [`modulation_zero_sequence`](inc/damp/motor/modulation.hpp#L328) | function | Motor control pack (if present) | Zero-sequence for any PwmScheme |
| [`Modulator`](inc/damp/motor/modulation.hpp#L501) | block | Motor control pack (if present) | Thin scheme-holding wrapper for FOC / deploy paths |
| [`motor_constant`](inc/damp/motor/spm.hpp#L63) | function | Motor control pack (if present) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L77) | block | Filters & signal conditioning | Averages the last N samples, which smooths a signal and removes a ripple with its harmonics |
| [`mpc`](inc/damp/controllers/mpc.hpp#L522) | function | Design-time synthesis (not PWM-rate) | Designs a constrained linear MPC on a discrete plant, its cost weights per prediction step (+1 more overload) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L952) | block | Runtime controllers | Runs a model-predictive controller on the measured state, or on an estimator's estimate of it |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L414) | block | Runtime controllers | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L139) | block | Runtime controllers | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L599) | block | Runtime controllers | Holds the horizons `suggest_mpc_horizon` suggests for an MPC |
| [`MPCLimits`](inc/damp/controllers/mpc_types.hpp#L349) | block | Runtime controllers | Holds the limits an MPC takes at run time (MATLAB®'s online constraints), in physical units: on u, on Δu, on the outputs its `OutputLimits` lists, on the states its `StateLimits` lists, and on the disturbance estimate d̂ |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L698) | block | Design-time synthesis (not PWM-rate) | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| [`MpcShape`](inc/damp/controllers/mpc_shape.hpp#L42) | block | Runtime controllers | Names the sizes of an MPC and what it holds beyond its QP: the shape of a `design::MPCResult`, of its QP (`design::MPCArtifacts`), and of the `MPC` that runs it |
| [`mstogi`](inc/damp/filters/sogi.hpp#L222) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L464) | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, the quadrature free of the input's DC offset |
| [`multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L164) | function | Observers & estimators | Designs a multi-sine from its table of tones, at the sample period Ts |
| [`MultiSine`](inc/damp/estimation/excitation/multi_sine.hpp#L274) | block | Observers & estimators | Generates a multi-sine, a sum of sines whose amplitudes, frequencies, and phases you choose |
| [`MultiSineResult`](inc/damp/estimation/excitation/multi_sine.hpp#L102) | block | Observers & estimators | Holds the design of a multi-sine: its spec, its period, and whether and why it failed |
| [`MultiSineSpec`](inc/damp/estimation/excitation/multi_sine.hpp#L57) | block | Observers & estimators | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each |
| [`MultiTurn`](inc/damp/math/turns.hpp#L238) | block | Scalar math, complex & frames | Holds an angle over many turns as an int64 count of 2⁻³² turn, exact over ±2³¹ turns |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L602) | function | Embedded helpers (controls-adjacent utilities) | Selects input k of N, counting from 0 (the MUX multiplexer function) |
| [`NavFrame`](inc/damp/estimation/navigation.hpp#L59) | enum | Observers & estimators | Selects the local level navigation frame: NED, the default, or ENU |
| [`nearbyint`](inc/damp/math/math.hpp#L492) | function | Scalar math, complex & frames | Rounds x to the nearest integer, ties to even |
| [`ned_from_enu`](inc/damp/estimation/navigation.hpp#L89) | function | Observers & estimators | Converts an ENU vector to NED |
| [`ned_from_geodetic`](inc/damp/estimation/navigation.hpp#L294) | function | Observers & estimators | Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L951) | function | Filters & signal conditioning | Computes the negative-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`nichols`](inc/damp/analysis/frequency.hpp#L754) | function | Frequency-domain analysis (host) | Builds the Nichols locus from Bode data already computed (+2 more overloads) |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L1129) | function | Simulation / SIL harness (host) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L725) | block | Frequency-domain analysis (host) | Holds a point of the Nichols chart: the open loop's phase and magnitude at one frequency |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L737) | block | Frequency-domain analysis (host) | Holds a loop's locus on the Nichols chart over a grid |
| [`NlmsFilter`](inc/damp/filters/fir.hpp#L746) | block | Filters & signal conditioning | Runs a FIR filter that learns its weights from a desired signal (normalized LMS) |
| [`NlmsSpec`](inc/damp/filters/fir.hpp#L695) | block | Filters & signal conditioning | Sets the length and the adaptation rate of an NlmsFilter |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L53) | block | Runtime controllers | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`NoGate`](inc/damp/estimation/sqrt_covariance.hpp#L150) | block | Observers & estimators | The tag for an update with no InnovationGate: what the update forms then costs nothing for one |
| [`noisy`](inc/damp/simulation/noise.hpp#L188) | function | Simulation / SIL harness (host) | Returns the output map read with Gaussian noise of standard deviation sigma on each reading |
| [`NoisyOutput`](inc/damp/simulation/noise.hpp#L134) | block | Simulation / SIL harness (host) | Reads an output map with Gaussian noise on each reading; `noisy` returns one |
| [`norm`](inc/damp/matlab.hpp#L1881) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L81) | function | Frequency-domain analysis (host) | Computes the H2 norm of a stable state-space model, the RMS of its output under white noise |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L417) | function | Frequency-domain analysis (host) | Computes the H∞ norm of a stable state-space model, the peak of its largest singular value over frequency, and where it peaks |
| [`notch`](inc/damp/filters/iir_design.hpp#L992) | function | Filters & signal conditioning | Designs the continuous notch, for an analysis in s (+1 more overload) |
| [`null`](inc/damp/matlab.hpp#L743) | function | MATLAB®-style aliases (host) | MATLAB® short alias for an orthonormal null-space basis: an optional, empty when the SVD fails |
| [`null_space`](inc/damp/matrix/svd.hpp#L762) | function | Linear algebra | Finds an orthonormal basis of the null space {x : A·x = 0} of a matrix, by the SVD |
| [`null_space_from_svd`](inc/damp/matrix/svd.hpp#L732) | function | Linear algebra | Finds an orthonormal basis of the null space of a matrix from its SVD, as `null_space(A)` does |
| [`NullSpace`](inc/damp/matrix/svd.hpp#L710) | block | Linear algebra | Holds an orthonormal basis of the null space (kernel) of a matrix: the last `dim` columns of `vectors` |
| [`nyquist`](inc/damp/analysis/frequency.hpp#L597) | function | Frequency-domain analysis (host) | Computes the Nyquist curve of a SISO state-space loop over a grid (+1 more overload) |
| [`nyquistplot`](inc/damp/simulation/plot_plotly.hpp#L991) | function | Simulation / SIL harness (host) | Plot a Nyquist locus with the -1 critical point marked |
| [`NyquistPoint`](inc/damp/analysis/frequency.hpp#L439) | block | Frequency-domain analysis (host) | Holds a loop's value at one frequency, a point of its Nyquist curve, and its distance to −1 |
| [`NyquistResult`](inc/damp/analysis/frequency.hpp#L451) | block | Frequency-domain analysis (host) | Holds a loop's Nyquist curve over a grid, and finds its closest approach to −1 |
| [`observability_gramian`](inc/damp/design/stability.hpp#L473) | function | Design-time synthesis (not PWM-rate) | Computes the observability Gramian W_o of a model, in its time domain |
| [`observability_matrix`](inc/damp/design/stability.hpp#L140) | function | Design-time synthesis (not PWM-rate) | Forms the observability matrix [C; CA; CA²; …; CAⁿ⁻¹] |
| [`observability_staircase`](inc/damp/systems/realization.hpp#L891) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a model to observability staircase form, its observable part split off by an orthogonal transform |
| [`observable_canonical_form`](inc/damp/systems/realization.hpp#L583) | function | LTI systems (SS / TF / ZPK / discretize) | Transforms a SISO model to observable canonical form: ones on A's subdiagonal, −α in its last column, C = eₙᵀ |
| [`observer`](inc/damp/estimation/observer.hpp#L495) | function | Observers & estimators | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L191) | block | Observers & estimators | Gives a filter's innovation gain M directly, in place of a noise or poles |
| [`ObserverJordanPoles`](inc/damp/estimation/observer.hpp#L121) | block | Observers & estimators | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective |
| [`ObserverLimits`](inc/damp/estimation/kalman_filter.hpp#L433) | block | Observers & estimators | Holds a filter's limits: the box its disturbance estimate d̂ is clamped into |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L89) | block | Observers & estimators | Places a filter's error poles, as a Luenberger observer's, in place of a KalmanNoise's Kalman gain |
| [`ObserverResult`](inc/damp/estimation/kalman_filter.hpp#L480) | block | Observers & estimators | A filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P |
| [`ObserverShape`](inc/damp/estimation/observer_shape.hpp#L42) | block | Observers & estimators | Names the sizes of a linear filter: the shape of a `design::ObserverResult` and of the `KalmanFilter` or `FixedGainObserver` that runs it |
| [`obsv`](inc/damp/matlab.hpp#L466) | function | MATLAB®-style aliases (host) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L629) | function | MATLAB®-style aliases (host) | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform, and rank |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L228) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal: the output goes true as soon as the input is true and stays true until the input has been false for the delay |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L70) | function | Design-time synthesis (not PWM-rate) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L197) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal: the output goes true once the input has been true for the delay, and false as soon as the input is false |
| [`one_norm`](inc/damp/matrix/functions.hpp#L95) | function | Linear algebra | Computes the one-norm ‖A‖₁ of a square matrix, its largest absolute column sum |
| [`ones`](inc/damp/matlab.hpp#L707) | function | MATLAB®-style aliases (host) | N×N matrix of ones |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L105) | block | LTI systems (SS / TF / ZPK / discretize) | Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about |
| [`OperatingPointLimits`](inc/damp/controllers/esc.hpp#L137) | block | Runtime controllers | Bounds an extremum-seeking controller's operating point û |
| [`optional`](inc/damp/backend.hpp#L191) | block | Core, configuration & backend vocabulary | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| [`OptionOf`](inc/damp/design/options.hpp#L157) | concept | Design-time synthesis (not PWM-rate) | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| [`OrientationEstimate`](inc/damp/estimation/sensor_fusion.hpp#L208) | block | Observers & estimators | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| [`OuterOutputs`](inc/damp/design/close_loop.hpp#L153) | block | Design-time synthesis (not PWM-rate) | Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}` |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L1276) | function | Design-time synthesis (not PWM-rate) | Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y over a preview of NP samples (+1 more overload) |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L913) | block | LTI systems (SS / TF / ZPK / discretize) | Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L236) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings (+1 more overload) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L1783) | block | Design-time synthesis (not PWM-rate) | Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L438) | block | Design-time synthesis (not PWM-rate) | Holds the stable inverse of a discrete model over a preview of NP output samples |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L194) | block | Runtime controllers | Constrains the listed plant outputs over an MPC's whole horizon, as soft constraints by default |
| [`OutputRun`](inc/damp/analysis/run_metrics.hpp#L66) | concept | Frequency-domain analysis (host) | Matches a run with a time vector and output vectors: a SimulationResult, an LsimResult, a hybrid, or a two-rate run |
| [`pade`](inc/damp/matlab.hpp#L1754) | function | MATLAB®-style aliases (host) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L72) | function | Filters & signal conditioning | Approximates a time delay by a first-order transfer function in s (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L152) | function | Filters & signal conditioning | Approximates a time delay by a second-order transfer function in s (+1 more overload) |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L340) | function | Simulation / SIL harness (host) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L323) | function | Simulation / SIL harness (host) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L309) | function | Simulation / SIL harness (host) | Legend id for subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L299) | function | Simulation / SIL harness (host) | Horizontal domain for stacked multi-panel x-axes |
| [`Parallel`](inc/damp/design/pid_design.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule |
| [`parallel`](inc/damp/systems/state_space.hpp#L413) | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in parallel: one input to both, their outputs summed (+1 more overload) |
| [`parameter_drift_monitor`](inc/damp/estimation/parameter_estimation.hpp#L601) | function | Observers & estimators | Designs a drift monitor on a model's residual, which compares a fast average of it with a slow one, updated every Ts |
| [`ParameterDriftMonitor`](inc/damp/estimation/parameter_estimation.hpp#L657) | block | Observers & estimators | Detects when a plant has moved away from its model, by comparing a fast average of the model's residual with a slow one |
| [`ParameterDriftMonitorResult`](inc/damp/estimation/parameter_estimation.hpp#L481) | block | Observers & estimators | Holds a residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, its warm-up sample count, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/estimation/parameter_estimation.hpp#L464) | block | Observers & estimators | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L267) | concept | Core, configuration & backend vocabulary | Online grey-box parameter estimator: physical parameters + gating |
| [`ParameterLimits`](inc/damp/estimation/rls.hpp#L98) | block | Observers & estimators | Projects a recursive least-squares parameter estimate θ into element-wise bounds after each update |
| [`park_transform`](inc/damp/math/transforms.hpp#L384) | function | Scalar math, complex & frames | Rotates αβ quantities into the dq frame at the electrical angle θ (Park) (+2 more overloads) |
| [`part_if`](inc/damp/controllers/pr.hpp#L465) | function | Design-time synthesis (not PWM-rate) | Designs a proportional-resonant controller from its gains and resonant frequency, deployed at Ts (+1 more overload) |
| [`pattern_row_times_factor_column`](inc/damp/estimation/sqrt_covariance.hpp#L567) | function | Observers & estimators | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L53) | enum | Linear algebra | Says what an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L751) | block | Linear algebra | Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1 |
| [`PatternMeasurement`](inc/damp/systems/model_concepts.hpp#L131) | concept | LTI systems (SS / TF / ZPK / discretize) | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| [`PController`](inc/damp/controllers/pid.hpp#L1738) | block | Runtime controllers | Names the proportional controller, a `PIDController` without an integral or a derivative |
| [`PDController`](inc/damp/controllers/pid.hpp#L1746) | block | Runtime controllers | Names the PD controller, a `PIDController` without an integral |
| [`peaking`](inc/damp/filters/iir_design.hpp#L1377) | function | Filters & signal conditioning | Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs |
| [`perfect_row_scale`](inc/damp/estimation/sqrt_covariance.hpp#L830) | function | Observers & estimators | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| [`perfect_rows_end`](inc/damp/estimation/sqrt_covariance.hpp#L722) | function | Observers & estimators | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L179) | block | Embedded helpers (controls-adjacent utilities) | Fires once per elapsed period |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L1419) | function | Design-time synthesis (not PWM-rate) | Converts a damping ratio to the phase margin of the second-order loop that has it |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L247) | function | Frequency-domain analysis (host) | Returns the phase margin of Bode data at its critical gain crossover, the phase unwrapped |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L50) | block | Embedded helpers (controls-adjacent utilities) | Counts whole periods from successive phase readings, without a hardware counter |
| [`PIController`](inc/damp/controllers/pid.hpp#L1742) | block | Runtime controllers | Names the PI controller, a `PIDController` without a derivative |
| [`pid`](inc/damp/design/pid_design.hpp#L1046) | function | Design-time synthesis (not PWM-rate) | Tunes a PID by `SIMC` or `AMIGO` on a first-order-plus-dead-time model, deployed at Ts (+6 more overloads) |
| [`pid`](inc/damp/matlab.hpp#L302) | function | MATLAB®-style aliases (host) | MATLAB®-style parallel-form continuous PID constructor |
| [`PIDController`](inc/damp/controllers/pid.hpp#L927) | block | Runtime controllers | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L465) | block | Runtime controllers | Holds a PID's continuous-time gains, its setpoint weights, its derivative filter, and its tracking time |
| [`PIDLimits`](inc/damp/controllers/pid.hpp#L424) | block | Runtime controllers | Holds the limits of a PID law: on its command, on the command's move, and on its integral term |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L81) | enum | Runtime controllers | Picks the terms a `PIDController` computes |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L619) | block | Design-time synthesis (not PWM-rate) | Holds a PID design deployed at a sample period: the continuous gains, the limits the law starts with, and Ts |
| [`pidstd`](inc/damp/matlab.hpp#L325) | function | MATLAB®-style aliases (host) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L344) | function | MATLAB®-style aliases (host) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1441) | function | MATLAB®-style aliases (host) | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L100) | block | Simulation / SIL harness (host) | Holds a switched plant's modes, each a continuous LTI model of the same sizes |
| [`pinv`](inc/damp/matlab.hpp#L730) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L1075) | function | MATLAB®-style aliases (host) | Robust multi-input pole placement (MATLAB®'s place) |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L305) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H (+1 more overload) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | concept | Design-time synthesis (not PWM-rate) | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`pll`](inc/damp/filters/pll.hpp#L409) | function | Filters & signal conditioning | Designs a phase-locked loop about a nominal frequency, its PI loop filter computed from the phase loop's natural frequency and damping ratio |
| [`PLL`](inc/damp/filters/pll.hpp#L1177) | block | Filters & signal conditioning | Runs the phase-locked loop of a `design::pll`, its type deduced from the input the design locks to |
| [`PLLResult`](inc/damp/filters/pll.hpp#L199) | block | Filters & signal conditioning | Design result for a phase-locked loop: its spec, its period, its frequency band, its loop filter's PI design, the input it locks to, and whether and why it failed |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L66) | block | Filters & signal conditioning | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L582) | function | Simulation / SIL harness (host) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L651) | function | Simulation / SIL harness (host) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L479) | function | Simulation / SIL harness (host) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs, and recorded signals (+2 more overloads) |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L786) | function | Simulation / SIL harness (host) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L718) | function | Simulation / SIL harness (host) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L125) | function | Simulation / SIL harness (host) | Walk up from dir until a directory named "plots" is found |
| [`pole`](inc/damp/matlab.hpp#L1599) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the open-loop poles of a system |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L51) | block | Frequency-domain analysis (host) | Holds a pole with its natural frequency, damping ratio, and time constant |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L229) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L69) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule |
| [`poles`](inc/damp/analysis/poles.hpp#L39) | function | Frequency-domain analysis (host) | Returns the poles of a state matrix, the eigenvalues of A |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | block | Frequency-domain analysis (host) | Holds the poles and zeros of a system, for a pole-zero plot |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L150) | function | Embedded helpers (controls-adjacent utilities) | Evaluates a polynomial at x by Horner's method |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | function | Frequency-domain analysis (host) | Returns the roots of a polynomial, its coefficients highest power first |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L111) | function | LTI systems (SS / TF / ZPK / discretize) | Finds the roots of a real polynomial, its coefficients highest power first |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L88) | block | LTI systems (SS / TF / ZPK / discretize) | Roots of a real polynomial given highest power first |
| [`Pose`](inc/damp/kinematics/pose.hpp#L62) | block | Kinematics / pose | Rigid-body pose: a translation and an orientation (unit quaternion) |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L930) | function | Filters & signal conditioning | Computes the positive-sequence part of an unbalanced αβ signal from the signal and its quadrature |
| [`PositiveSequence`](inc/damp/filters/pll.hpp#L170) | block | Filters & signal conditioning | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input |
| [`pow`](inc/damp/matrix/functions.hpp#L1179) | function | Linear algebra | Raises a square matrix to an integer power by repeated squaring (+1 more overload) |
| [`pow`](inc/damp/math/math.hpp#L377) | function | Scalar math, complex & frames | Returns base to a real power exponent, and 0 where that is not a real number (+1 more overload) |
| [`prbs`](inc/damp/estimation/excitation/prbs.hpp#L199) | function | Observers & estimators | Designs a PRBS from its level, its order, and its chip period, at the sample period Ts |
| [`PRBS`](inc/damp/estimation/excitation/prbs.hpp#L226) | block | Observers & estimators | Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern |
| [`PRBSResult`](inc/damp/estimation/excitation/prbs.hpp#L134) | block | Observers & estimators | Holds the design of a PRBS: its spec, its length in chips, its period, and whether and why it failed |
| [`PRBSSpec`](inc/damp/estimation/excitation/prbs.hpp#L89) | block | Observers & estimators | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed |
| [`PRController`](inc/damp/controllers/pr.hpp#L582) | block | Runtime controllers | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error |
| [`predict`](inc/damp/simulation/smoother.hpp#L386) | function | Simulation / SIL harness (host) | Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them |
| [`prescale`](inc/damp/matlab.hpp#L559) | function | MATLAB®-style aliases (host) | MATLAB® prescale: diagonal state scaling that balances A, B, and C |
| [`PRGains`](inc/damp/controllers/pr.hpp#L124) | block | Runtime controllers | Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time |
| [`PRLimits`](inc/damp/controllers/pr.hpp#L239) | block | Runtime controllers | Holds the limits of a PR law: on its command, on the command's move, and on its resonant terms |
| [`process_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L505) | function | Observers & estimators | process_noise_factor() into Gamma, for a setter: false, and Gamma unchanged, when G is not finite or Q is not positive semidefinite and finite. Q is factored once (+1 more overload) |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L146) | function | Design-time synthesis (not PWM-rate) | Projects a command onto linear inequalities: finds the nearest command that meets them |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L69) | function | Design-time synthesis (not PWM-rate) | Clamps each channel of a command into its interval of a `Bounds` box |
| [`PRResult`](inc/damp/controllers/pr.hpp#L270) | block | Design-time synthesis (not PWM-rate) | Holds a proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and Ts |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L105) | block | Runtime controllers | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L701) | function | Linear algebra | Computes the Moore–Penrose pseudoinverse A⁺ of a matrix of any shape, by the SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L648) | function | Linear algebra | Forms the Moore–Penrose pseudoinverse A⁺ from an SVD of A, as `pseudo_inverse(A)` does |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L259) | block | Embedded helpers (controls-adjacent utilities) | Emits an output pulse of fixed width on each rising edge of its input, ignoring edges during the pulse (not retriggerable) |
| [`PwmScheme`](inc/damp/motor/modulation.hpp#L77) | enum | Motor control pack (if present) | Carrier-based three-phase VSI modulation scheme |
| [`pzmap`](inc/damp/analysis/poles.hpp#L171) | function | Frequency-domain analysis (host) | Returns the poles and zeros of a SISO transfer function (+2 more overloads) |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L1030) | function | Simulation / SIL harness (host) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`QPIterations`](inc/damp/design/qp_types.hpp#L238) | block | Design-time synthesis (not PWM-rate) | Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time |
| [`QPResult`](inc/damp/design/qp_types.hpp#L106) | block | Design-time synthesis (not PWM-rate) | Holds the answer of a QP solve: the minimizer, the multipliers, the cost, and how it ended |
| [`qr_decompose`](inc/damp/matrix/decomposition.hpp#L959) | function | Linear algebra | Factors A = QR with a thin Q, by Householder reflections |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L906) | block | Linear algebra | Holds a thin QR factorization A = QR: Q with orthonormal columns, R upper triangular |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L75) | enum | Embedded helpers (controls-adjacent utilities) | Selects how many edges of the A and B channels a decoder counts per cycle |
| [`quadprog`](inc/damp/matlab.hpp#L1823) | function | MATLAB®-style aliases (host) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1622) | function | Linear algebra | Returns M X Mᵀ for a symmetric X, itself symmetric to the last bit (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L781) | function | Linear algebra | Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L103) | block | Embedded helpers (controls-adjacent utilities) | Decodes the A and B channels of an incremental encoder into a signed position, in software |
| [`quantize`](inc/damp/simulation/quantize.hpp#L64) | function | Simulation / SIL harness (host) | Returns the ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`Quaternion`](inc/damp/math/geometry.hpp#L407) | block | Scalar math, complex & frames | Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L161) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge on its input (the R_TRIG block) |
| [`rad2deg`](inc/damp/math/math.hpp#L693) | function | Scalar math, complex & frames | Converts radians to degrees, rad·180/π |
| [`ramp`](inc/damp/estimation/excitation/ramp.hpp#L110) | function | Observers & estimators | Designs a ramp from its target, its rate, and its hold time, at the sample period Ts |
| [`Ramp`](inc/damp/estimation/excitation/ramp.hpp#L135) | block | Observers & estimators | Generates a ramp, which moves a command from 0 to a target at a constant rate and holds it there |
| [`RampResult`](inc/damp/estimation/excitation/ramp.hpp#L65) | block | Observers & estimators | Holds the design of a ramp: its spec, its period, and whether and why it failed |
| [`RampSpec`](inc/damp/estimation/excitation/ramp.hpp#L32) | block | Observers & estimators | Sets a ramp's target, its rate, and how long the target is held |
| [`RandomSource`](inc/damp/simulation/noise.hpp#L75) | block | Simulation / SIL harness (host) | Draws seeded uniform and Gaussian numbers, the same stream on every toolchain |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L426) | block | Embedded helpers (controls-adjacent utilities) | Classifies an analog reading as valid, out of range, or a wire fault (NAMUR NE43 pattern) |
| [`rank`](inc/damp/design/stability.hpp#L487) | function | Design-time synthesis (not PWM-rate) | Returns the numerical rank of a matrix, as `mat::rank` does (+1 more overload) |
| [`rank`](inc/damp/matrix/functions.hpp#L264) | function | Linear algebra | Computes the numerical rank of a matrix, the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L631) | function | Linear algebra | Counts the singular values of an SVD above rel_tol·σₘₐₓ: the numerical rank |
| [`reading_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L770) | function | Observers & estimators | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| [`reading_noise_scale`](inc/damp/estimation/sqrt_covariance.hpp#L734) | function | Observers & estimators | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| [`reading_row_reach`](inc/damp/estimation/sqrt_covariance.hpp#L784) | function | Observers & estimators | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| [`reading_row_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L604) | function | Observers & estimators | Row M of C S into CS, its entries K |
| [`reading_rows_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L610) | function | Observers & estimators | Rows M of C S into CS |
| [`reading_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L691) | function | Observers & estimators | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| [`reading_variance`](inc/damp/estimation/kalman_filter.hpp#L126) | function | Observers & estimators | Computes the variance of one reading from its sensor's noise density, for the diagonal of KalmanNoise::R |
| [`ReadingNoiseFactor`](inc/damp/estimation/sqrt_covariance.hpp#L754) | block | Observers & estimators | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| [`ReadingNoiseScale`](inc/damp/estimation/sqrt_covariance.hpp#L715) | block | Observers & estimators | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| [`ReadsLimits`](inc/damp/concepts.hpp#L102) | concept | Core, configuration & backend vocabulary | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| [`real`](inc/damp/math/complex.hpp#L413) | function | Scalar math, complex & frames | Returns the real part |
| [`Recorder`](inc/damp/simulation/recorder.hpp#L81) | block | Simulation / SIL harness (host) | Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it |
| [`RecoveryBand`](inc/damp/analysis/run_metrics.hpp#L35) | block | Frequency-domain analysis (host) | Sets the error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| [`RecursiveArrival`](inc/damp/estimation/mhe_types.hpp#L308) | block | Observers & estimators | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L185) | concept | Core, configuration & backend vocabulary | The recursive filter contract: KalmanFilter's surface |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L124) | block | Embedded helpers (controls-adjacent utilities) | Reads two redundant analog sensors and cross-checks them, with the same slope or an opposite slope |
| [`ReferenceFrame`](inc/damp/estimation/sensor_fusion.hpp#L232) | block | Observers & estimators | Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU |
| [`reflect_rows_below`](inc/damp/estimation/sqrt_covariance.hpp#L357) | function | Observers & estimators | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| [`reg`](inc/damp/matlab.hpp#L851) | function | MATLAB®-style aliases (host) | Form the observer-based compensator y → u from a plant, K, and L |
| [`relay_test`](inc/damp/estimation/relay_autotune.hpp#L345) | function | Observers & estimators | Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits |
| [`RelayAutotuneOutput`](inc/damp/estimation/relay_autotune.hpp#L386) | block | Observers & estimators | Holds what one tick of a RelayAutotuner returns: the command to apply, and the result once there is one |
| [`RelayAutotuner`](inc/damp/estimation/relay_autotune.hpp#L448) | block | Observers & estimators | Runs a relay-feedback test, which measures a plant's ultimate gain and period from the limit cycle it drives |
| [`RelayLimits`](inc/damp/estimation/relay_autotune.hpp#L182) | block | Observers & estimators | Holds the limits a relay test takes at run time: the box its command is clamped into |
| [`RelayTestResult`](inc/damp/estimation/relay_autotune.hpp#L196) | block | Observers & estimators | Holds a relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/estimation/relay_autotune.hpp#L116) | block | Observers & estimators | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L333) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller, which rejects a periodic disturbance and all its harmonics, deployed at Ts |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L450) | block | Runtime controllers | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error |
| [`RepetitiveGains`](inc/damp/controllers/repetitive.hpp#L130) | block | Runtime controllers | Holds a repetitive controller's period, learning gain, robustness filter, and phase lead, which `RepetitiveController` retunes at run time |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L190) | block | Design-time synthesis (not PWM-rate) | Holds a repetitive controller's design: its gains, its sample period, and its status |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L79) | block | Runtime controllers | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead |
| [`ReportsCommand`](inc/damp/concepts.hpp#L129) | concept | Core, configuration & backend vocabulary | A law that reports the command its last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L160) | concept | Core, configuration & backend vocabulary | An estimator that reports what its last measurement update did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L135) | concept | Core, configuration & backend vocabulary | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| [`resample`](inc/damp/systems/discretization.hpp#L486) | function | LTI systems (SS / TF / ZPK / discretize) | Resamples a model discretized by ZOH at a new sample time (d2d) |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L84) | function | Embedded helpers (controls-adjacent utilities) | Maps x linearly from the input range onto the output range |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L167) | concept | Core, configuration & backend vocabulary | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| [`ResidualMeasurement`](inc/damp/systems/model_concepts.hpp#L157) | concept | LTI systems (SS / TF / ZPK / discretize) | A Measurement that forms its own innovation: h.residual(y, y_hat) → the reading's y less the predicted y_hat, as a ColVec<NY, T> |
| [`ResonanceSpec`](inc/damp/filters/iir_design.hpp#L111) | block | Filters & signal conditioning | Sets the center and the quality factor of a notch, a band-pass, or an all-pass |
| [`ResonantMode`](inc/damp/estimation/frequency_response.hpp#L546) | block | Observers & estimators | Holds one resonance or anti-resonance of a measured frequency response |
| [`response_info`](inc/damp/analysis/run_metrics.hpp#L179) | function | Frequency-domain analysis (host) | Measures a response in a run: a channel's extremes over a window, and its settling to y_final (+1 more overload) |
| [`ResponseInfo`](inc/damp/analysis/time_response.hpp#L615) | block | Frequency-domain analysis (host) | Holds the numbers of a response that settles: its extremes and its settling time |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L119) | block | Design-time synthesis (not PWM-rate) | Widens what a design accepts as rest: the drift \|ẋᵢ\| allowed per state, and the error allowed per output from 0 or from a trim's target |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L144) | block | Embedded helpers (controls-adjacent utilities) | Detects a rising edge: returns true on the tick x goes from false to true |
| [`RK23`](inc/damp/simulation/integrator.hpp#L1026) | block | Simulation / SIL harness (host) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1136) | block | Simulation / SIL harness (host) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L761) | block | Simulation / SIL harness (host) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`rlocus`](inc/damp/analysis/poles.hpp#L314) | function | Frequency-domain analysis (host) | Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid (+1 more overload) |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1227) | function | Simulation / SIL harness (host) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`rls`](inc/damp/estimation/rls.hpp#L348) | function | Observers & estimators | Designs a recursive least squares estimator for NP parameters, updated every Ts |
| [`RLS`](inc/damp/estimation/rls.hpp#L467) | block | Observers & estimators | Runs a recursive least squares estimator, which fits a linear regression's NP parameters to one sample at a time |
| [`RLSGains`](inc/damp/estimation/rls.hpp#L69) | block | Observers & estimators | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀ |
| [`RLSLimits`](inc/damp/estimation/rls.hpp#L114) | block | Observers & estimators | Runtime limits of a recursive least-squares estimator: the projection box applied to θ |
| [`RLSResult`](inc/damp/estimation/rls.hpp#L187) | block | Observers & estimators | Holds a recursive least squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RLSState`](inc/damp/estimation/rls.hpp#L389) | block | Observers & estimators | Holds an RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual, and gain |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L232) | block | Frequency-domain analysis (host) | Holds a root locus: the closed-loop poles at each gain of a grid |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L150) | function | Embedded helpers (controls-adjacent utilities) | Builds a ServoAxis for a rotary joint behind a gearbox |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L54) | block | Linear algebra | Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript |
| [`RowView`](inc/damp/matrix/views.hpp#L231) | block | Linear algebra | Reads and writes one row of a matrix in place, made by `A.row(i)` |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L137) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with reset dominant (the RS latch) |
| [`RunChannel`](inc/damp/analysis/run_metrics.hpp#L73) | concept | Frequency-domain analysis (host) | Matches a channel of a run: an output's index, or a StateIndex |
| [`runnable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L341) | function | Observers & estimators | Whether a filter runs on P (a P₀, a process, or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | concept | Linear algebra | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| [`samples`](inc/damp/simulation/sweep.hpp#L122) | function | Simulation / SIL harness (host) | Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others |
| [`ScalarEstimate`](inc/damp/estimation/sensor_fusion.hpp#L197) | block | Observers & estimators | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| [`scale_by_pow2`](inc/damp/matrix/core.hpp#L450) | function | Linear algebra | Multiply x by 2^exp (+1 more overload) |
| [`scale_whitened_row`](inc/damp/estimation/sqrt_covariance.hpp#L870) | function | Observers & estimators | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L201) | function | Embedded helpers (controls-adjacent utilities) | Applies a center dead zone and rescales the remaining range back to full span |
| [`schroeder_multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L247) | function | Observers & estimators | Designs a multi-sine from its table of tones with Schroeder's phases, at the sample period Ts |
| [`SE3`](inc/damp/math/geometry.hpp#L951) | block | Scalar math, complex & frames | Names `Transform4` by its group, SE(3) |
| [`second_order_sections`](inc/damp/filters/second_order_sections.hpp#L399) | function | Filters & signal conditioning | Factors a transfer function in z into sections, which BiquadCascade runs (+1 more overload) |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L141) | block | Filters & signal conditioning | Holds an IIR filter as a cascade of second-order sections, which BiquadCascade runs |
| [`SecondOrderSpec`](inc/damp/filters/iir_design.hpp#L69) | block | Filters & signal conditioning | Sets the cutoff and the quality factor of a second-order low-pass or high-pass |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L592) | function | Embedded helpers (controls-adjacent utilities) | Selects in1 if g is true, else in0 (the SEL binary selection function) |
| [`select`](inc/damp/systems/state_space.hpp#L787) | function | LTI systems (SS / TF / ZPK / discretize) | Takes the channel of a model from one input to one output, y_iy / u_iu |
| [`semidefinite_factor`](inc/damp/estimation/sqrt_covariance.hpp#L211) | function | Observers & estimators | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L684) | block | Scalar math, complex & frames | Holds the zero-, positive-, and negative-sequence phasors of a three-phase set |
| [`series`](inc/damp/systems/state_space.hpp#L357) | function | LTI systems (SS / TF / ZPK / discretize) | Connects two models in series, sys1 first: u → sys1 → sys2 → y (+1 more overload) |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L102) | block | Embedded helpers (controls-adjacent utilities) | Converts between one axis's joint units and its drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L228) | block | Embedded helpers (controls-adjacent utilities) | Maps a synchronized multi-axis TrajectoryState array to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L79) | block | Embedded helpers (controls-adjacent utilities) | Holds the position, velocity, and torque setpoints of one servo drive axis |
| [`set_block`](inc/damp/matrix/core.hpp#L1925) | function | Linear algebra | Writes `b` into a pattern matrix at (R, C), as `m.set_block<R, C>(b)` does, for a template |
| [`SetpointWeights`](inc/damp/design/pid_design.hpp#L275) | block | Design-time synthesis (not PWM-rate) | Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y) |
| [`SettlingBand`](inc/damp/analysis/time_response.hpp#L462) | block | Frequency-domain analysis (host) | The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| [`sgn`](inc/damp/math/math.hpp#L542) | function | Scalar math, complex & frames | Returns the sign of val as an int: −1, 0, or 1 |
| [`sigma`](inc/damp/analysis/frequency.hpp#L867) | function | Frequency-domain analysis (host) | Computes the singular values of a state-space model's response over a grid, MIMO or SISO (+1 more overload) |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1184) | function | Simulation / SIL harness (host) | Plot singular-value frequency response (log frequency, dB) |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L810) | block | Frequency-domain analysis (host) | Holds the singular values of G(jω) at one frequency |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L824) | block | Frequency-domain analysis (host) | Holds a model's singular values over a grid, and finds the peak of the largest |
| [`Signal`](inc/damp/simulation/recorder.hpp#L58) | block | Simulation / SIL harness (host) | Holds a signal recorded from inside a tick: a value each time the tick wrote it |
| [`SignalNames`](inc/damp/simulation/recorder.hpp#L117) | block | Simulation / SIL harness (host) | Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L375) | block | Embedded helpers (controls-adjacent utilities) | Holds the measuring span and the wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalSource`](inc/damp/concepts.hpp#L252) | concept | Core, configuration & backend vocabulary | Self-clocked signal source: u = step(), finished when done() |
| [`SIMC`](inc/damp/design/pid_design.hpp#L154) | block | Design-time synthesis (not PWM-rate) | Tunes a PID on an FOPDT model by Skogestad's internal-model rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)) |
| [`similarity_transform`](inc/damp/systems/realization.hpp#L385) | function | LTI systems (SS / TF / ZPK / discretize) | Changes a model's state basis to z = T·x: (T·A·T⁻¹, T·B, C·T⁻¹, D), and T·G for the noise input |
| [`simulate`](inc/damp/simulation/simulate.hpp#L561) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that acts at every solver step |
| [`simulate_cached_zoh`](inc/damp/simulation/cached_zoh.hpp#L176) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps (+1 more overload) |
| [`simulate_cached_zoh_multirate`](inc/damp/simulation/cached_zoh.hpp#L257) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step |
| [`simulate_discrete`](inc/damp/simulation/simulate.hpp#L924) | function | Simulation / SIL harness (host) | Simulates a discrete LTI plant under a law that acts once per step |
| [`simulate_discrete_nonlinear`](inc/damp/simulation/simulate.hpp#L873) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant that is discrete as written, x[k+1] = f(k, x[k], u[k]), under a law |
| [`simulate_lti`](inc/damp/simulation/simulate.hpp#L748) | function | Simulation / SIL harness (host) | Simulates a continuous LTI plant under a law that acts at every solver step |
| [`simulate_lti_siso`](inc/damp/simulation/simulate.hpp#L814) | function | Simulation / SIL harness (host) | Simulates a continuous SISO LTI plant under a SISO law that ticks every Ts, with a constant reference |
| [`simulate_multirate`](inc/damp/simulation/multirate.hpp#L122) | function | Simulation / SIL harness (host) | Simulates a continuous plant under one control step per base tick, which runs the laws that fire on it |
| [`simulate_piecewise_lti`](inc/damp/simulation/hybrid.hpp#L267) | function | Simulation / SIL harness (host) | Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them |
| [`simulate_sampled`](inc/damp/simulation/simulate.hpp#L653) | function | Simulation / SIL harness (host) | Simulates a continuous plant under a law that ticks every Ts, its command held between ticks |
| [`simulate_state_feedback`](inc/damp/simulation/simulate.hpp#L692) | function | Simulation / SIL harness (host) | Simulates a nonlinear plant under a continuous law that reads the whole state |
| [`simulate_two_rate`](inc/damp/simulation/multirate.hpp#L217) | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous plant: an outer law that gives the inner one its reference |
| [`simulate_two_rate_lti`](inc/damp/simulation/multirate.hpp#L244) | function | Simulation / SIL harness (host) | Simulates a cascade of two laws at two rates on a continuous LTI plant |
| [`SimulationPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L359) | block | Simulation / SIL harness (host) | What plot_simulation names and draws beside the runs' own traces |
| [`SimulationResult`](inc/damp/simulation/simulate.hpp#L405) | block | Simulation / SIL harness (host) | Holds a closed-loop simulation's run: its times, states, outputs, and inputs, and what each tick read and returned |
| [`sin`](inc/damp/matrix/functions.hpp#L1392) | function | Linear algebra | Computes the matrix sine sin(A) by scaling and the double-angle formulas |
| [`sin`](inc/damp/math/math.hpp#L212) | function | Scalar math, complex & frames | Returns the sine of an angle x in radians |
| [`sincos`](inc/damp/matrix/functions.hpp#L1374) | function | Linear algebra | Computes sin(A) and cos(A) together, for about the cost of one |
| [`SinCos`](inc/damp/math/math.hpp#L251) | block | Scalar math, complex & frames | Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos` |
| [`sincos`](inc/damp/math/math.hpp#L270) | function | Scalar math, complex & frames | Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call |
| [`sincos_turns`](inc/damp/math/math.hpp#L297) | function | Scalar math, complex & frames | Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos` (+1 more overload) |
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L70) | block | Embedded helpers (controls-adjacent utilities) | Holds the gain and offset trims of a sine and cosine channel pair |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L83) | block | Embedded helpers (controls-adjacent utilities) | Holds one decoded sine and cosine sample: the phase in the period and the signal's amplitude |
| [`SinglePhase`](inc/damp/filters/pll.hpp#L132) | block | Filters & signal conditioning | Locks a PLL to a single-phase input, with a quadrature generator that builds its second axis |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L727) | block | Filters & signal conditioning | Locks to the phase and the frequency of a single-phase signal |
| [`singular_values`](inc/damp/matrix/svd.hpp#L568) | function | Linear algebra | Computes the singular values of a matrix, without the singular vectors U and V |
| [`SingularValuesResult`](inc/damp/matrix/svd.hpp#L97) | block | Linear algebra | Holds the singular values of a matrix, without U and V |
| [`sinh`](inc/damp/matrix/functions.hpp#L1430) | function | Linear algebra | Computes the matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`SisoController`](inc/damp/concepts.hpp#L91) | concept | Core, configuration & backend vocabulary | Scalar output-feedback controller: u = step(r, y), fixed rate |
| [`SisoLaw`](inc/damp/concepts.hpp#L151) | concept | Core, configuration & backend vocabulary | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command, and says whether it runs |
| [`SisoTracking`](inc/damp/concepts.hpp#L125) | concept | Core, configuration & backend vocabulary | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| [`six_step_duty_cycles`](inc/damp/motor/modulation.hpp#L470) | function | Motor control pack (if present) | Classical six-step (full-wave) duty pattern from the αβ angle |
| [`six_step_fundamental_voltage`](inc/damp/motor/modulation.hpp#L144) | function | Motor control pack (if present) | Six-step (square-wave) fundamental peak phase voltage |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L236) | block | Embedded helpers (controls-adjacent utilities) | Limits how fast a value may follow its target |
| [`smc`](inc/damp/controllers/smc.hpp#L210) | function | Design-time synthesis (not PWM-rate) | Designs a first-order sliding-mode controller from the gains you choose, deployed at Ts |
| [`SMCController`](inc/damp/controllers/smc.hpp#L284) | block | Runtime controllers | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L51) | block | Runtime controllers | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ |
| [`SMCLimits`](inc/damp/controllers/smc.hpp#L73) | block | Runtime controllers | Holds the limits of an SMC law: on its command and on the command's move |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L98) | block | Design-time synthesis (not PWM-rate) | Holds a sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L421) | function | Design-time synthesis (not PWM-rate) | Designs a Smith predictor for a first-order plant with input dead time, its primary a SIMC PI on the delay-free model with τc = τ |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L494) | block | Runtime controllers | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L112) | block | Design-time synthesis (not PWM-rate) | Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay |
| [`smooth_sign`](inc/damp/math/math.hpp#L588) | function | Scalar math, complex & frames | Returns a smoothed sign of x: an odd quintic through ±width, exactly ±1 outside it |
| [`SmoothingResult`](inc/damp/simulation/smoother.hpp#L39) | block | Simulation / SIL harness (host) | Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them |
| [`SO3`](inc/damp/math/geometry.hpp#L966) | block | Scalar math, complex & frames | Names `DCM` by its group, SO(3) |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L122) | function | Embedded helpers (controls-adjacent utilities) | Returns a smooth sign of x, x / √(x²+ε²), in (−1, 1) |
| [`Softness`](inc/damp/design/state_limits.hpp#L58) | block | Design-time synthesis (not PWM-rate) | Sets how readily each end of an OutputLimits or a StateLimits gives way |
| [`sogi`](inc/damp/filters/sogi.hpp#L134) | function | Filters & signal conditioning | Designs the generator as a continuous-time state-space model (+1 more overload) |
| [`SOGI`](inc/damp/filters/sogi.hpp#L430) | block | Filters & signal conditioning | Generates a signal's in-phase and quadrature pair about one frequency, which each tick sets |
| [`sogi_fll`](inc/damp/filters/sogi.hpp#L667) | function | Filters & signal conditioning | Designs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone from a starting guess |
| [`SOGIFLL`](inc/damp/filters/sogi.hpp#L720) | block | Filters & signal conditioning | Runs a frequency-locked loop on a quadrature generator, which tracks and filters its input's dominant tone |
| [`SOGIFLLResult`](inc/damp/filters/sogi.hpp#L526) | block | Filters & signal conditioning | Design result for a SOGI-FLL: its spec, its period, its frequency limits, and whether and why it failed. SOGIFLL runs it |
| [`SOGIFLLSpec`](inc/damp/filters/sogi.hpp#L485) | block | Filters & signal conditioning | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks |
| [`SOGISpec`](inc/damp/filters/sogi.hpp#L93) | block | Filters & signal conditioning | Sets a generalized integrator's center frequency and damping gain |
| [`solve`](inc/damp/matrix/solve.hpp#L557) | function | Linear algebra | Solves AX = B for a square A, by Cholesky when A is symmetric (Hermitian) and by LU otherwise (+2 more overloads) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L450) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program whose marked variables must be integers |
| [`solve_qp`](inc/damp/design/qp.hpp#L158) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program under inequality constraints (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L295) | function | Design-time synthesis (not PWM-rate) | Solves a convex quadratic program to a set tolerance by ADMM |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L370) | function | Design-time synthesis (not PWM-rate) | Solves a quadratic program by an interior-point method |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L117) | block | Simulation / SIL harness (host) | Holds an ODE solve's times and states, and whether it reached the end of its span |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L86) | block | Linear algebra | Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L163) | function | Observers & estimators | Returns the specific force that an accelerometer at rest reads in an orientation |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L418) | block | Embedded helpers (controls-adjacent utilities) | Interpolates a smooth surface through a grid of values with a Catmull-Rom spline |
| [`SplitReal`](inc/damp/math/split_real.hpp#L61) | block | Scalar math, complex & frames | Holds a real number as an exact integer part and a floating-point remainder |
| [`sqrt`](inc/damp/matrix/functions.hpp#L1020) | function | Linear algebra | Computes the principal square root of a matrix, the X with X·X = A, by the real Schur method |
| [`sqrt`](inc/damp/math/complex.hpp#L359) | function | Scalar math, complex & frames | Returns the principal square root of z, the root whose real part is at least 0 (+1 more overload) |
| [`sqrt_add_noise`](inc/damp/estimation/sqrt_covariance.hpp#L684) | function | Observers & estimators | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| [`sqrt_measurement_update`](inc/damp/estimation/sqrt_covariance.hpp#L1252) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+2 more overloads) |
| [`sqrt_measurement_update_on_factor`](inc/damp/estimation/sqrt_covariance.hpp#L1118) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S, and the factor L of its noise covariance (+1 more overload) |
| [`sqrt_time_update`](inc/damp/estimation/sqrt_covariance.hpp#L665) | function | Observers & estimators | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| [`sqrtm`](inc/damp/matlab.hpp#L783) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L109) | block | Embedded helpers (controls-adjacent utilities) | Holds a bit that is set by S and cleared by R, with set dominant (the SR latch) |
| [`ss`](inc/damp/matlab.hpp#L134) | function | MATLAB®-style aliases (host) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L609) | function | MATLAB®-style aliases (host) | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| [`ss2tf`](inc/damp/systems/zpk.hpp#L830) | function | LTI systems (SS / TF / ZPK / discretize) | Converts a SISO state-space model to a transfer function, as `to_transfer_function` does |
| [`ss2zpk`](inc/damp/matlab.hpp#L279) | function | MATLAB®-style aliases (host) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L774) | function | LTI systems (SS / TF / ZPK / discretize) | Makes a static gain y = k·u, with no states |
| [`ssbal`](inc/damp/matlab.hpp#L568) | function | MATLAB®-style aliases (host) | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| [`SsFeed`](inc/damp/systems/state_space.hpp#L763) | block | LTI systems (SS / TF / ZPK / discretize) | Weighs one output in a mix, k · y_iy |
| [`stability_margin`](inc/damp/design/stability.hpp#L620) | function | Design-time synthesis (not PWM-rate) | Returns the distance from a model's poles to its stability boundary, positive inside |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L664) | block | LTI systems (SS / TF / ZPK / discretize) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`Standard`](inc/damp/design/pid_design.hpp#L126) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| [`start_factor`](inc/damp/estimation/sqrt_covariance.hpp#L318) | function | Observers & estimators | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L671) | function | Design-time synthesis (not PWM-rate) | Designs a state-feedback law in the plant's own time domain, its gain from an LQ cost, placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L373) | function | Design-time synthesis (not PWM-rate) | Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory (+1 more overload) |
| [`state_variable_filter`](inc/damp/estimation/state_variable_filter.hpp#L174) | function | Observers & estimators | Designs a third-order state-variable filter with its triple pole at a given frequency, deployed at Ts |
| [`StateDerivative`](inc/damp/design/trim.hpp#L121) | block | Design-time synthesis (not PWM-rate) | Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant drift, in place of rest (ẋ = 0) |
| [`StateEstimator`](inc/damp/concepts.hpp#L239) | concept | Core, configuration & backend vocabulary | State estimator: x̂ = step(y, u) — the fused per-tick form |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L215) | block | Runtime controllers | Runs a state-feedback law, `u = u − K·(x̂ − x )`, on the measured state or on an estimator's estimate of it |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L211) | block | Design-time synthesis (not PWM-rate) | Runtime limits for a state-feedback controller (command, command rate, integrators, outer-state demand, and disturbance estimate) in physical units |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L755) | block | Design-time synthesis (not PWM-rate) | Holds a state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L1512) | block | Design-time synthesis (not PWM-rate) | Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L158) | block | Design-time synthesis (not PWM-rate) | Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateIndex`](inc/damp/analysis/run_metrics.hpp#L29) | block | Frequency-domain analysis (host) | Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}` |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Constrains the listed states over an MPC's horizon or an MHE's window, as soft constraints by default |
| [`StateScaling`](inc/damp/systems/realization.hpp#L43) | block | LTI systems (SS / TF / ZPK / discretize) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L182) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a linear model ẋ = Ax + Bu, y = Cx + Du as its matrices, continuous (Ts = 0) or discrete |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L60) | block | Design-time synthesis (not PWM-rate) | Holds a designed state-space model and the status of its design |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L684) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L129) | block | LTI systems (SS / TF / ZPK / discretize) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`StateVariableFilter`](inc/damp/estimation/state_variable_filter.hpp#L247) | block | Observers & estimators | Runs a state-variable filter on several signals at once, for their filtered values and first two derivatives |
| [`StateVariableFilterResult`](inc/damp/estimation/state_variable_filter.hpp#L99) | block | Observers & estimators | State-variable filter design: the filter's discrete model at Ts, which every signal shares, and whether and why the design failed |
| [`StateVariableFilterSpec`](inc/damp/estimation/state_variable_filter.hpp#L78) | block | Observers & estimators | Sets a state-variable filter by the frequency of its triple pole |
| [`steady_state_vdq`](inc/damp/motor/spm.hpp#L79) | function | Motor control pack (if present) | Steady-state Vdq (rotor frame) |
| [`steady_state_voltage_magnitude`](inc/damp/motor/spm.hpp#L92) | function | Motor control pack (if present) | \|Vdq\| at a steady-state operating point |
| [`steer_map`](inc/damp/toolbox/io.hpp#L410) | function | Embedded helpers (controls-adjacent utilities) | Mixes a throttle and a turn command into track commands through a steering curve you supply |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L163) | function | Embedded helpers (controls-adjacent utilities) | Fits the Steinhart-Hart equation of an NTC thermistor to three calibration points |
| [`step`](inc/damp/analysis/time_response.hpp#L194) | function | Frequency-domain analysis (host) | Computes the step response of a state-space model, a unit step on each input in turn (+1 more overload) |
| [`step`](inc/damp/estimation/excitation/step.hpp#L132) | function | Observers & estimators | Designs a step from its level, its hold times, and its settling tolerance, at the sample period Ts |
| [`Step`](inc/damp/estimation/excitation/step.hpp#L157) | block | Observers & estimators | Generates a single step of a command, held for a set time or until the plant's output settles |
| [`step_info`](inc/damp/analysis/run_metrics.hpp#L160) | function | Frequency-domain analysis (host) | Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start (+2 more overloads) |
| [`step_train`](inc/damp/estimation/excitation/step_train.hpp#L108) | function | Observers & estimators | Designs a step train from its level, its hold time, and its number of cycles, at the sample period Ts |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L473) | block | Frequency-domain analysis (host) | Holds the numbers of a step response: rise time, overshoot, settling time, and peak |
| [`stepinfo`](inc/damp/matlab.hpp#L1510) | function | MATLAB®-style aliases (host) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| [`stepped_sine`](inc/damp/estimation/excitation/stepped_sine.hpp#L188) | function | Observers & estimators | Designs a stepped sine from its table of frequencies, its amplitude, and its periods per frequency, at the sample period Ts |
| [`SteppedSine`](inc/damp/estimation/excitation/stepped_sine.hpp#L222) | block | Observers & estimators | Generates a stepped sine, which runs a sine at one frequency after another from a table |
| [`SteppedSineResult`](inc/damp/estimation/excitation/stepped_sine.hpp#L131) | block | Observers & estimators | Holds the design of a stepped sine: its spec, the samples it runs at each frequency, its period, and whether and why it failed |
| [`SteppedSineSpec`](inc/damp/estimation/excitation/stepped_sine.hpp#L41) | block | Observers & estimators | Sets a stepped sine's table of frequencies, its amplitude, and how many periods of each it runs |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L882) | function | Simulation / SIL harness (host) | Plot a step response, one trace per input/output pair |
| [`StepResult`](inc/damp/estimation/excitation/step.hpp#L78) | block | Observers & estimators | Holds the design of a step: its spec, its period, and whether and why it failed |
| [`StepSpec`](inc/damp/estimation/excitation/step.hpp#L39) | block | Observers & estimators | Sets a step's level, how long it is held, and when the plant's output counts as settled |
| [`StepTrain`](inc/damp/estimation/excitation/step_train.hpp#L132) | block | Observers & estimators | Generates a step train, which alternates a command between two opposite levels for a set number of cycles |
| [`StepTrainResult`](inc/damp/estimation/excitation/step_train.hpp#L65) | block | Observers & estimators | Holds the design of a step train: its spec, its period, and whether and why it failed |
| [`StepTrainSpec`](inc/damp/estimation/excitation/step_train.hpp#L32) | block | Observers & estimators | Sets a step train's two levels, how long each is held, and how many cycles it runs |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L94) | block | Embedded helpers (controls-adjacent utilities) | Accumulates elapsed time and reports the total since the last reset |
| [`stribeck_force`](inc/damp/systems/friction.hpp#L109) | function | LTI systems (SS / TF / ZPK / discretize) | Steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| [`stribeck_level`](inc/damp/systems/friction.hpp#L94) | function | LTI systems (SS / TF / ZPK / discretize) | Returns the Stribeck level g(v) = Fc + (Fs − Fc)·exp(−(v/vs)²), the sliding friction's magnitude at speed v |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L232) | function | Design-time synthesis (not PWM-rate) | Designs a super-twisting controller from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L334) | block | Runtime controllers | Runs a super-twisting controller, a sliding mode with a continuous command |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L53) | block | Runtime controllers | Specifies a super-twisting controller's gains k₁ and k₂, plant input gain b₀, surface slope λ, linear gain k_lin, and smoothed-sign half-width φ |
| [`STSMCLimits`](inc/damp/controllers/stsmc.hpp#L101) | block | Runtime controllers | Holds the limits of a super-twisting law: on its command and on the command's move |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L124) | block | Design-time synthesis (not PWM-rate) | Holds a super-twisting design deployed at a sample period: the gains, the limits the law starts with, and Ts |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L83) | block | Runtime controllers | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`subtract`](inc/damp/systems/state_space.hpp#L661) | function | LTI systems (SS / TF / ZPK / discretize) | Subtracts one model's output from another's, one input to both: y = y₁ − y₂ (+1 more overload) |
| [`subtract_earlier_rows`](inc/damp/estimation/sqrt_covariance.hpp#L853) | function | Observers & estimators | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L640) | function | Design-time synthesis (not PWM-rate) | Suggests an MPC's horizons from the settling time you want of the closed loop (+1 more overload) |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L529) | function | Frequency-domain analysis (host) | Reads a loop's margins, bandwidth, and peak sensitivity off a loop_response() result |
| [`svd`](inc/damp/matrix/svd.hpp#L604) | function | Linear algebra | Computes the full singular value decomposition A = U·Σ·Vᴴ, by one-sided Jacobi |
| [`svd`](inc/damp/matlab.hpp#L721) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the singular value decomposition |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L73) | block | Linear algebra | Holds a full singular value decomposition A = U·Σ·Vᴴ |
| [`svm_duty_cycles`](inc/damp/motor/modulation.hpp#L447) | function | Motor control pack (if present) | Space-vector PWM duty cycles from an αβ voltage command |
| [`SvmDuties`](inc/damp/motor/modulation.hpp#L101) | block | Motor control pack (if present) | Result of a duty-map: half-bridge duties plus an over-modulation flag |
| [`svpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L198) | function | Motor control pack (if present) | Min-max zero-sequence injection for space-vector PWM |
| [`Sweep`](inc/damp/simulation/sweep.hpp#L135) | block | Simulation / SIL harness (host) | Holds the measures of each case of a sweep, named as the cases are |
| [`sweep`](inc/damp/simulation/sweep.hpp#L166) | function | Simulation / SIL harness (host) | Runs run on every case and keeps what it returns, named |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L463) | block | Runtime controllers | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump |
| [`SwitchedLimits`](inc/damp/controllers/composition.hpp#L394) | block | Runtime controllers | Holds the limits of a `SwitchedController`, on its command and on the command's move |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L381) | enum | Runtime controllers | Names the law of a `SwitchedController` that drives the plant |
| [`symmetric_eigen`](inc/damp/matrix/eigen.hpp#L1694) | function | Linear algebra | Computes the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| [`symmetric_eigenvalues`](inc/damp/matrix/eigen.hpp#L1712) | function | Linear algebra | Computes the eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| [`symmetric_finite`](inc/damp/estimation/sqrt_covariance.hpp#L271) | function | Observers & estimators | Whether every entry of P is finite and P is symmetric to the rounding of the computation that produced it: what a P₀ must be past its lower triangle, which semidefinite_factor() reads alone |
| [`symmetric_product`](inc/damp/matrix/core.hpp#L1653) | function | Linear algebra | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L711) | function | Scalar math, complex & frames | Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue) |
| [`SymmetricEigenResult`](inc/damp/matrix/eigen.hpp#L1484) | block | Linear algebra | Holds the eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix, A = V·diag(λ)·Vᴴ |
| [`SymmetricEigenvaluesResult`](inc/damp/matrix/eigen.hpp#L1506) | block | Linear algebra | Holds the eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L332) | block | Simulation / SIL harness (host) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`tan`](inc/damp/math/math.hpp#L313) | function | Scalar math, complex & frames | Returns the tangent of an angle x in radians |
| [`TargetPoint`](inc/damp/design/model_inverse.hpp#L1713) | block | Design-time synthesis (not PWM-rate) | Holds one point of a reference trajectory, a state and the input at it, as `OutputInverse::step` returns it |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L262) | block | Runtime controllers | Ends an MPC's horizon with a plain output weight on the last step, and no cost past it |
| [`tf`](inc/damp/matlab.hpp#L98) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | function | MATLAB®-style aliases (host) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L495) | block | Embedded helpers (controls-adjacent utilities) | Toggles its output on each rising edge of its input (a T flip-flop) |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L218) | block | Embedded helpers (controls-adjacent utilities) | Converts the measured resistance of an NTC thermistor to a temperature |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L103) | function | Embedded helpers (controls-adjacent utilities) | Fits the Beta model of an NTC thermistor from one calibration point and the material constant β |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L52) | block | Embedded helpers (controls-adjacent utilities) | Holds the Steinhart-Hart coefficients of an NTC thermistor and whether the fit succeeded |
| [`thipwm_zero_sequence`](inc/damp/motor/modulation.hpp#L227) | function | Motor control pack (if present) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| [`thiran`](inc/damp/matlab.hpp#L650) | function | MATLAB®-style aliases (host) | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| [`ThreePhase`](inc/damp/filters/pll.hpp#L103) | block | Filters & signal conditioning | Locks a PLL to a balanced three-phase input, given as the phases [a, b, c] |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L848) | block | Filters & signal conditioning | Locks to the phase and the frequency of a balanced three-phase signal |
| [`TickJitter`](inc/damp/simulation/sampled_options.hpp#L82) | block | Simulation / SIL harness (host) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| [`TimeDomain`](inc/damp/design/stability.hpp#L53) | enum | Design-time synthesis (not PWM-rate) | The time domain of a model or an equation, which sets its stability boundary: the imaginary axis, or the unit circle |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L132) | block | Embedded helpers (controls-adjacent utilities) | Expires once a duration of time has elapsed |
| [`Timeout`](inc/damp/estimation/relay_autotune.hpp#L170) | block | Observers & estimators | Sets the maximum duration a relay-feedback experiment may run before failing |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L80) | block | Frequency-domain analysis (host) | Holds a MIMO model's response on a time grid, one input at a time |
| [`times`](inc/damp/matlab.hpp#L687) | function | MATLAB®-style aliases (host) | MATLAB® spelling of the entry-wise product, damp::hadamard |
| [`times_factor_column_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L588) | function | Observers & estimators | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| [`times_factor_columns_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L598) | function | Observers & estimators | Columns J of A S into S |
| [`times_factor_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L621) | function | Observers & estimators | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L755) | function | Linear algebra | Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L217) | function | Filters & signal conditioning | Converts a model with one state to the coefficients of a first-order section (+4 more overloads) |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L262) | function | Simulation / SIL harness (host) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L237) | function | Simulation / SIL harness (host) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L800) | function | LTI systems (SS / TF / ZPK / discretize) | Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L466) | function | LTI systems (SS / TF / ZPK / discretize) | Factors a SISO transfer function into its zeros, poles, and gain (+1 more overload) |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L250) | block | Embedded helpers (controls-adjacent utilities) | Delays the falling edge of a signal by a preset time (the TOF off-delay timer) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L329) | block | Embedded helpers (controls-adjacent utilities) | Flips its output on each rising edge of the input (a T flip-flop) |
| [`Tolerance`](inc/damp/simulation/sweep.hpp#L58) | block | Simulation / SIL harness (host) | Varies a parameter of a plant about its nominal value, its ends relative to it |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L221) | block | Embedded helpers (controls-adjacent utilities) | Delays the rising edge of a signal by a preset time (the TON on-delay timer) |
| [`Tone`](inc/damp/estimation/excitation/multi_sine.hpp#L29) | block | Observers & estimators | Sets the amplitude, frequency, and phase of one sine in a multi-sine |
| [`torque`](inc/damp/motor/spm.hpp#L103) | function | Motor control pack (if present) | Electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| [`torque_constant_from_flux`](inc/damp/motor/spm.hpp#L29) | function | Motor control pack (if present) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| [`torque_constant_from_Kv`](inc/damp/motor/spm.hpp#L46) | function | Motor control pack (if present) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| [`torque_speed_envelope`](inc/damp/motor/spm.hpp#L200) | function | Motor control pack (if present) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| [`TorqueSpeedPoint`](inc/damp/motor/spm.hpp#L149) | block | Motor control pack (if present) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L279) | block | Embedded helpers (controls-adjacent utilities) | Generates a pulse of a preset duration on a rising edge of its input (the TP pulse timer) |
| [`TrackedOutputs`](inc/damp/design/tracked_outputs.hpp#L76) | block | Design-time synthesis (not PWM-rate) | Gives a law a y_ref without integral action or a disturbance model, or picks which outputs y_ref covers (+1 more overload) |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L36) | block | Trajectory value types | Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L154) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO transfer function, num(s)/den(s) or num(z)/den(z), as its two polynomials |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L35) | block | Design-time synthesis (not PWM-rate) | Holds a designed transfer function and the status of its design |
| [`transform`](inc/damp/matrix/core.hpp#L1807) | function | Linear algebra | Applies `f` to every entry, B(i, j) = f(A(i, j)), as `std::transform` does to a range |
| [`Transform4`](inc/damp/math/geometry.hpp#L841) | block | Scalar math, complex & frames | Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix |
| [`Translation3`](inc/damp/kinematics/pose.hpp#L39) | block | Kinematics / pose | A 3-D translation — a thin Vec3 with domain-named conveniences |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L445) | function | LTI systems (SS / TF / ZPK / discretize) | Finds the finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L56) | block | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model and their count |
| [`TransposeView`](inc/damp/matrix/views.hpp#L495) | block | Linear algebra | Reads and writes a matrix as its transpose, in place with no copy, made by `A.t()` |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L703) | block | Simulation / SIL harness (host) | Trapezoidal (Tustin) integrator |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L578) | block | Simulation / SIL harness (host) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`triangularize`](inc/damp/estimation/sqrt_covariance.hpp#L425) | function | Observers & estimators | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| [`trim`](inc/damp/design/trim.hpp#L850) | function | Design-time synthesis (not PWM-rate) | Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a given `StateDerivative`) while holding fixed states, fixed inputs, and output targets (+1 more overload) |
| [`TrimResult`](inc/damp/design/trim.hpp#L139) | block | Design-time synthesis (not PWM-rate) | Result of `design::trim`: the operating point it reached, iteration count, and status |
| [`TurnPhase`](inc/damp/math/turns.hpp#L150) | block | Scalar math, complex & frames | Holds an angle on one turn as a uint32 count of 2⁻³² turn, which wraps by overflow |
| [`TurnStep`](inc/damp/math/turns.hpp#L74) | block | Scalar math, complex & frames | Holds an angle increment as an integer count of 2⁻³² turn, the step `TurnPhase` and `MultiTurn` take |
| [`two_norm`](inc/damp/matrix/functions.hpp#L131) | function | Linear algebra | Computes the spectral norm ‖A‖₂ = σₘₐₓ(A) of a square matrix, its largest gain |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L125) | function | Embedded helpers (controls-adjacent utilities) | Builds the AffineCal that passes through two `(raw, engineering)` points |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L91) | block | Simulation / SIL harness (host) | Holds a two-rate run: a SimulationResult, its ticks the base ticks, and the outer law's reference at each sample |
| [`TwoSidedRows`](inc/damp/design/qp_types.hpp#L184) | block | Design-time synthesis (not PWM-rate) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| [`tzero`](inc/damp/matlab.hpp#L639) | function | MATLAB®-style aliases (host) | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Specifies a relay test's ultimate point, the gain `.Ku` and the period `.Tu` at which the loop oscillates, and the plant's static gain `.K` |
| [`unbounded_bound`](inc/damp/design/qp_types.hpp#L93) | function | Design-time synthesis (not PWM-rate) | Returns the sentinel to write in a bound vector where a row has no limit |
| [`undiscretize`](inc/damp/systems/discretization.hpp#L659) | function | LTI systems (SS / TF / ZPK / discretize) | Converts a discrete model back to the continuous one it samples |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L226) | block | Observers & estimators | Runs an unscented Kalman filter, which estimates the state of a nonlinear model from sigma points, without a Jacobian |
| [`UnscentedParams`](inc/damp/estimation/ukf.hpp#L63) | block | Observers & estimators | Sets where an UnscentedKalmanFilter's sigma points lie, and how they are weighted |
| [`unwrap_phase_deg`](inc/damp/analysis/frequency.hpp#L168) | function | Frequency-domain analysis (host) | Unwraps phase samples in degrees, removing the jumps of 360° at ±180° |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L143) | block | Linear algebra | Reads the upper triangle of a square matrix in place, made by `A.upper_triangle()`, for `mat::solve(U, B)` |
| [`upsample`](inc/damp/systems/discretization.hpp#L713) | function | LTI systems (SS / TF / ZPK / discretize) | Upsamples a discrete model by a whole factor L, sys(z) → sys(zᴸ) at Ts / L |
| [`upsample`](inc/damp/matlab.hpp#L549) | function | MATLAB®-style aliases (host) | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| [`vcat`](inc/damp/matrix/concat.hpp#L242) | function | Linear algebra | Stacks matrices with the same number of columns, the first on top: `vcat(A, B)` is [A; B] |
| [`voltage_circle_radius`](inc/damp/motor/foc.hpp#L101) | function | Motor control pack (if present) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |
| [`WarmStartActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L128) | block | Runtime controllers | Solves a tick's QP by the active set, starting from the last tick's: the default of `MPC` and `MHE` (+1 more overload) |
| [`whiten_reading`](inc/damp/estimation/sqrt_covariance.hpp#L903) | function | Observers & estimators | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| [`with_schroeder_phases`](inc/damp/estimation/excitation/multi_sine.hpp#L204) | function | Observers & estimators | Returns a multi-sine's spec with the phase of each tone set by Schroeder's rule |
| [`wrap`](inc/damp/math/math.hpp#L726) | function | Scalar math, complex & frames | Folds x into the half-open interval [min, max), whose width max − min is the period |
| [`wrap_pi`](inc/damp/math/math.hpp#L770) | function | Scalar math, complex & frames | Folds an angle into [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L788) | function | Scalar math, complex & frames | Folds an angle into [0, 2π) |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L69) | function | Embedded helpers (controls-adjacent utilities) | Computes the signed difference between two readings of an unsigned counter, correct when the counter wraps between them |
| [`write_csv`](inc/damp/simulation/trace_export.hpp#L155) | function | Simulation / SIL harness (host) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L195) | function | Simulation / SIL harness (host) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_npy`](inc/damp/simulation/trace_export.hpp#L187) | function | Simulation / SIL harness (host) | Writes a run as one float64 array of a row per sample and a column per signal, write_csv's columns without their names |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L37) | function | Simulation / SIL harness (host) | Writes a float64 array, in C order, as a .npy file |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L697) | block | Simulation / SIL harness (host) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L677) | block | Simulation / SIL harness (host) | One series for a planar (x, y) scatter / path plot |
| [`zero_sequence`](inc/damp/math/transforms.hpp#L279) | function | Scalar math, complex & frames | Returns the zero-sequence (common-mode) part of a three-phase set |
| [`zp2sos`](inc/damp/matlab.hpp#L270) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| [`ZPK`](inc/damp/systems/zpk.hpp#L193) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ) |
| [`zpk`](inc/damp/matlab.hpp#L157) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | function | MATLAB®-style aliases (host) | MATLAB® short alias for ZPK::to_transfer_function |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L429) | block | LTI systems (SS / TF / ZPK / discretize) | Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged |

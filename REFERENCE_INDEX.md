# API Reference — Alphabetical Index

Auto-generated from `@brief` doc comments in `inc/damp/`. Regenerate with `python tools/gen_reference.py`. Grouped-by-domain view: [REFERENCE.md](REFERENCE.md).

| Name | Kind | Domain | Description |
| ---- | ---- | ------ | ----------- |
| [`abs`](inc/damp/math/complex.hpp#L363) | function | Scalar math, complex & frames | Compute magnitude (absolute value) of a complex number (+1 more overload) |
| [`acker`](inc/damp/matlab.hpp#L986) | function | MATLAB®-style aliases (host) | Single-input pole placement (MATLAB®'s acker) |
| [`acos`](inc/damp/math/math.hpp#L149) | function | Scalar math, complex & frames | Arccosine ∈ [0, π]. Input is clamped to [−1, 1] in both paths |
| [`ActionGovernor`](inc/damp/controllers/action_governor.hpp#L237) | block | Runtime controllers | Runtime action governor — QP projection of u_des onto A u ≤ b |
| [`ActiveSetResult`](inc/damp/design/qp_types.hpp#L122) | block | Design-time synthesis (not PWM-rate) | Result of an active-set QP solve that hands back its active set, not a multiplier per row |
| [`ActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L44) | block | Runtime controllers | Solves a tick's QP by the Goldfarb–Idnani active set, as solve_qp() does: H factored on each call, nothing kept between calls |
| [`ActuatorLimits`](inc/damp/design/actuator_limits.hpp#L58) | block | Design-time synthesis (not PWM-rate) | Bounds the command u, per input |
| [`ActuatorRateLimits`](inc/damp/design/actuator_limits.hpp#L103) | block | Design-time synthesis (not PWM-rate) | Bounds how fast the command moves, per input, in the input's units per second |
| [`AdaptationGate`](inc/damp/estimation/parameter_estimation.hpp#L777) | block | Observers & estimators | Gated-adaptation policy: decide whether a parameter update is safe to apply |
| [`adaptive_solve`](inc/damp/simulation/solver.hpp#L836) | function | Simulation / SIL harness (host) | Adaptive-step solve in one call |
| [`AdaptiveLut1D`](inc/damp/toolbox/lookup.hpp#L427) | block | Embedded helpers (controls-adjacent utilities) | Adaptive 1-D lookup: fixed breakpoints, online-updated cell values |
| [`AdaptiveLut2D`](inc/damp/toolbox/lookup.hpp#L500) | block | Embedded helpers (controls-adjacent utilities) | Adaptive 2-D lookup: fixed grid, online-updated cells (nearest grid node) |
| [`AdaptiveOptions`](inc/damp/simulation/solver.hpp#L357) | block | Simulation / SIL harness (host) | Options for adaptive-step ODE integration |
| [`AdaptiveStepIntegrator`](inc/damp/simulation/integrator.hpp#L134) | concept | Simulation / SIL harness (host) | Integrator that reports a genuine embedded local-error estimate |
| [`AdaptiveStepSolver`](inc/damp/simulation/solver.hpp#L412) | block | Simulation / SIL harness (host) | Adaptive-step ODE solver (+1 more overload) |
| [`AdaptOutOfRange`](inc/damp/toolbox/lookup.hpp#L47) | enum | Embedded helpers (controls-adjacent utilities) | How AdaptiveLut1D / AdaptiveLut2D treat samples outside the breakpoint span |
| [`AdmmSettings`](inc/damp/controllers/qp_solvers.hpp#L203) | block | Runtime controllers | Tuning parameters for the ADMM QP solver (+1 more overload) |
| [`AdmmSolver`](inc/damp/controllers/qp_solvers.hpp#L304) | block | Runtime controllers | Solves a tick's QP by ADMM (OSQP-style): warm-started, with iterations of a fixed cost (+1 more overload) |
| [`adrc`](inc/damp/controllers/adrc.hpp#L308) | function | Design-time synthesis (not PWM-rate) | Designs a linear ADRC law from its controller and observer bandwidths and the plant's gain, deployed at Ts |
| [`adrc_gain_set`](inc/damp/controllers/detail/adrc_gains.hpp#L54) | function | Design-time synthesis (not PWM-rate) | The gain set of a design r (an ADRCResult, or another law's set), in the scalar T; its 1/b₀ is 0 where the law cannot divide by b₀ (adrc_inverse_gain) |
| [`adrc_inverse_gain`](inc/damp/controllers/detail/adrc_gains.hpp#L28) | function | Design-time synthesis (not PWM-rate) | 1/b₀, the factor the tick scales the control law by, formed where b₀ is set; nullopt for a b₀ the law cannot divide by: zero, not finite, or subnormal (invertible()) |
| [`ADRCController`](inc/damp/controllers/adrc.hpp#L632) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar |
| [`ADRCGains`](inc/damp/controllers/adrc.hpp#L55) | block | Runtime controllers | Tunes a linear ADRC law by its controller bandwidth ωc, its observer bandwidth ωo and the plant's gain b₀ |
| [`ADRCGainSet`](inc/damp/controllers/detail/adrc_gains.hpp#L40) | block | Runtime controllers | An ADRCController's gains, its fixed sample period and its PD gains: the members an ADRCController holds, or the constants of a `constexpr` design's Law<kRes, T> |
| [`ADRCLimits`](inc/damp/controllers/adrc.hpp#L76) | block | Runtime controllers | The limits of an ADRC law: on its command and on the command's move |
| [`ADRCResult`](inc/damp/controllers/adrc.hpp#L104) | block | Design-time synthesis (not PWM-rate) | Active Disturbance Rejection Control design result |
| [`AffineCal`](inc/damp/toolbox/scaling.hpp#L82) | block | Embedded helpers (controls-adjacent utilities) | Affine sensor calibration `y = gain·x + offset` |
| [`alias`](inc/damp/controllers/adrc.hpp#L380) | function | Design-time synthesis (not PWM-rate) | Active Disturbance Rejection Control (ADRC) |
| [`all_of`](inc/damp/matrix/core.hpp#L1751) | function | Linear algebra | Whether p holds for every entry of `A`: the matrix counterpart of std::all_of |
| [`all_pole_tf`](inc/damp/design/detail/pid_rules.hpp#L957) | function | Design-time synthesis (not PWM-rate) | The all-pole transfer function b₀/den(s) of a SISO state-space plant |
| [`allmargin`](inc/damp/matlab.hpp#L1625) | function | MATLAB®-style aliases (host) | Gain, phase, and delay margins of a SISO loop over a frequency grid |
| [`AllMarginResult`](inc/damp/matlab.hpp#L1604) | block | MATLAB®-style aliases (host) | All classical margins including delay margin (superset of margin) |
| [`allpass`](inc/damp/filters/iir_design.hpp#L773) | function | Filters & signal conditioning | Second-order all-pass filter design (continuous-time) (+1 more overload) |
| [`AllPoleTF`](inc/damp/design/detail/pid_rules.hpp#L942) | block | Design-time synthesis (not PWM-rate) | A SISO plant as the all-pole transfer function b₀/den(s), or why it is not one |
| [`AlphaBeta`](inc/damp/math/transforms.hpp#L164) | block | Scalar math, complex & frames | Alpha-beta (stationary-frame) component pair |
| [`AMIGO`](inc/damp/design/pid_design.hpp#L171) | block | Design-time synthesis (not PWM-rate) | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's AMIGO rule, on an FOPDT or on a relay test's ultimate point and static gain |
| [`amigo_from_ultimate`](inc/damp/design/detail/pid_rules.hpp#L166) | function | Design-time synthesis (not PWM-rate) | The AMIGO PI from a relay test's ultimate point (K_u, T_u) and the static gain K |
| [`amigo_pi`](inc/damp/design/detail/pid_rules.hpp#L133) | function | Design-time synthesis (not PWM-rate) | The AMIGO PI on the FOPDT model K·e^{−Ls}/(τs + 1) |
| [`AnalogCrossMode`](inc/damp/toolbox/conditioning.hpp#L467) | enum | Embedded helpers (controls-adjacent utilities) | How two redundant analog channels should relate in engineering units |
| [`AnalogCrossResult`](inc/damp/toolbox/conditioning.hpp#L489) | block | Embedded helpers (controls-adjacent utilities) | Output of cross_check_analog |
| [`AnalogCrossStatus`](inc/damp/toolbox/conditioning.hpp#L475) | enum | Embedded helpers (controls-adjacent utilities) | Result of comparing two redundant analog channels |
| [`AnalogInput`](inc/damp/toolbox/io.hpp#L47) | block | Embedded helpers (controls-adjacent utilities) | A single analog input: range/fault check on the raw reading, then affine calibration to engineering units |
| [`AnalyticDynamics`](inc/damp/concepts.hpp#L347) | concept | Core, configuration & backend vocabulary | Dynamics that provide their own Jacobians: f.jacobian(x, u) → DynamicsJacobian |
| [`AnalyticMeasurement`](inc/damp/concepts.hpp#L373) | concept | Core, configuration & backend vocabulary | A Measurement that provides its own Jacobians: h.jacobian(x, u) → MeasurementJacobian |
| [`AntiWindup`](inc/damp/design/anti_windup.hpp#L55) | block | Design-time synthesis (not PWM-rate) | Sets how fast a PID's or PR's internal states unwind after the command is clamped, and limits those states |
| [`any_of`](inc/damp/matrix/core.hpp#L1775) | function | Linear algebra | Whether p holds for some entry of `A`: the matrix counterpart of std::any_of |
| [`apply_wet_plotly_shell`](inc/damp/simulation/plot_plotly.hpp#L71) | function | Simulation / SIL harness (host) | Apply damp's full-window HTML shell to plotlypp-generated markup |
| [`arange`](inc/damp/analysis/linspace.hpp#L115) | function | Frequency-domain analysis (host) | Half-open arithmetic range [start, stop) with step step (+2 more overloads) |
| [`arg`](inc/damp/math/complex.hpp#L374) | function | Scalar math, complex & frames | Compute argument (phase angle) of a complex number |
| [`array_as`](inc/damp/backend.hpp#L483) | function | Core, configuration & backend vocabulary | Element-wise static_cast of a damp::array to scalar type U (precision rebind) |
| [`asin`](inc/damp/math/math.hpp#L130) | function | Scalar math, complex & frames | Arcsine ∈ [−π/2, π/2]. Input is clamped to [−1, 1] in both paths so behavior matches at compile and run time (std::asin would return NaN for \|x\| > 1) |
| [`atan`](inc/damp/math/math.hpp#L116) | function | Scalar math, complex & frames | Single-argument arctangent ∈ (−π/2, π/2) |
| [`atan2`](inc/damp/math/math.hpp#L104) | function | Scalar math, complex & frames | Two-argument arctangent, atan2(y, x) ∈ [−π, π] |
| [`AttitudeNoise`](inc/damp/estimation/eskf.hpp#L116) | block | Observers & estimators | The sensor noise and the initial uncertainty of an attitude ESKF (design::eskf_imu, design::eskf_marg), each field named with its units |
| [`AxisInput`](inc/damp/toolbox/io.hpp#L148) | block | Embedded helpers (controls-adjacent utilities) | Operator-axis conditioning chain (joystick / RC stick → command) |
| [`AxisPosition`](inc/damp/encoder/axis_position.hpp#L46) | block | Embedded helpers (controls-adjacent utilities) | The position of an axis, rotary or linear: an exact count carrying its own scale |
| [`backward_substitute_transpose`](inc/damp/matrix/solve.hpp#L80) | function | Linear algebra | Backward substitution for Lᴴx = b (Lᵀx = b for real T) |
| [`BackwardEuler`](inc/damp/simulation/integrator.hpp#L362) | block | Simulation / SIL harness (host) | Backward Euler integrator |
| [`balance_states`](inc/damp/systems/realization.hpp#L87) | function | LTI systems (SS / TF / ZPK / discretize) | Balance a model by a diagonal state scaling, so A, B and C have comparable magnitudes |
| [`balanced_norm`](inc/damp/design/stability.hpp#L37) | function | Design-time synthesis (not PWM-rate) | ‖D⁻¹·A_cl·D‖_F, D the scaling of mat::detail::balance_exponents: the scale of the roundoff of A_cl's poles, in no unit of the states' |
| [`balanced_realization`](inc/damp/design/model_reduction.hpp#L474) | function | Design-time synthesis (not PWM-rate) | Balanced realization via the square-root (Moore / Laub) method |
| [`balanced_reduction`](inc/damp/design/model_reduction.hpp#L551) | function | Design-time synthesis (not PWM-rate) | Balanced reduction to NR states, by truncation or DC-matched residualization |
| [`BalancedRealizationResult`](inc/damp/design/model_reduction.hpp#L79) | block | Design-time synthesis (not PWM-rate) | Balanced realization result (Moore square-root method) |
| [`BalancedReductionResult`](inc/damp/design/model_reduction.hpp#L105) | block | Design-time synthesis (not PWM-rate) | Reduced-order model from balanced truncation or residualization |
| [`balreal`](inc/damp/matlab.hpp#L396) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_realization |
| [`balred`](inc/damp/matlab.hpp#L415) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::balanced_reduction to NR states |
| [`bandpass`](inc/damp/filters/iir_design.hpp#L661) | function | Filters & signal conditioning | Second-order band-pass filter design (continuous-time) (+1 more overload) |
| [`bandwidth`](inc/damp/matlab.hpp#L1713) | function | MATLAB®-style aliases (host) | -3 dB bandwidth of a SISO system over a frequency grid |
| [`BDF2`](inc/damp/simulation/integrator.hpp#L421) | block | Simulation / SIL harness (host) | Backward Differentiation Formula 2 (BDF2) integrator |
| [`binomial`](inc/damp/design/detail/binomial.hpp#L20) | function | Design-time synthesis (not PWM-rate) | Binomial coefficient C(n, k), exact while it fits the mantissa of T |
| [`binomial_tap`](inc/damp/design/detail/repetitive_rules.hpp#L38) | function | Design-time synthesis (not PWM-rate) | Tap i of the unity-DC-gain binomial filter of half-width `M`: C(2M, M + i)/4^M (i = 0 the center) |
| [`Biquad`](inc/damp/filters/biquad.hpp#L213) | block | Filters & signal conditioning | Second-order IIR (biquad) section runtime (+1 more overload) |
| [`BiquadCascade`](inc/damp/filters/biquad.hpp#L368) | block | Filters & signal conditioning | Cascade of second-order sections (SOS) for higher-order IIR filters (+1 more overload) |
| [`BiquadResult`](inc/damp/filters/biquad.hpp#L33) | block | Filters & signal conditioning | DSP coefficients for second-order IIR filter |
| [`bit_cast`](inc/damp/backend.hpp#L168) | function | Core, configuration & backend vocabulary | Reinterpret the bits of from as To, usable in constant evaluation (etl::bit_cast is not, without the STL) |
| [`bit_width`](inc/damp/backend.hpp#L174) | function | Core, configuration & backend vocabulary | Bits needed to represent value, as int like std::bit_width (etl::bit_width returns T) |
| [`BLINK`](inc/damp/toolbox/iec61131.hpp#L539) | block | Embedded helpers (controls-adjacent utilities) | BLINK (free-running square-wave / flasher) |
| [`blkdiag`](inc/damp/matrix/concat.hpp#L133) | function | Linear algebra | Block-diagonal assembly of MatrixLike arguments |
| [`Block`](inc/damp/matrix/block.hpp#L37) | block | Linear algebra | Block view (non-owning) into a parent matrix |
| [`bode`](inc/damp/analysis/frequency.hpp#L267) | function | Frequency-domain analysis (host) | Compute Bode plot data for a SISO state-space system (+2 more overloads) |
| [`bodemag`](inc/damp/simulation/plot_plotly.hpp#L939) | function | Simulation / SIL harness (host) | Plot a magnitude-only Bode diagram (log frequency, dB magnitude) |
| [`bodeplot`](inc/damp/simulation/plot_plotly.hpp#L925) | function | Simulation / SIL harness (host) | Plot magnitude and phase Bode subplots |
| [`BodeResult`](inc/damp/analysis/frequency.hpp#L59) | block | Frequency-domain analysis (host) | Bode plot data for a SISO system |
| [`boundary_layer_of`](inc/damp/controllers/detail/sliding_mode.hpp#L35) | function | Design-time synthesis (not PWM-rate) | The boundary layer of thickness phi (finite, ≥ 0) with its 1/φ, or nullopt for a φ > 0 too small to invert (subnormal: invertible()): the layer both sliding-mode laws' gain sets hold |
| [`Bounds`](inc/damp/toolbox/bounds.hpp#L89) | block | Embedded helpers (controls-adjacent utilities) | A per-channel closed-interval box constraint |
| [`Button`](inc/damp/toolbox/io.hpp#L196) | block | Embedded helpers (controls-adjacent utilities) | Debounced momentary push-button with edge and long-press detection |
| [`c2d`](inc/damp/matlab.hpp#L478) | function | MATLAB®-style aliases (host) | MATLAB® interface function c2d to discretize a continuous-time state-space system (+2 more overloads) |
| [`CachedZoh`](inc/damp/simulation/cached_zoh.hpp#L62) | block | Simulation / SIL harness (host) | Cached discrete ZOH maps Ad, Bd for step size h |
| [`canon`](inc/damp/matlab.hpp#L553) | function | MATLAB®-style aliases (host) | MATLAB® canon(sys) / canon(sys, 'modal'): real modal canonical form and its transform (+1 more overload) |
| [`canonical_phase_margin`](inc/damp/analysis/frequency.hpp#L150) | function | Frequency-domain analysis (host) | Normalize phase margin to (-180, 180] |
| [`care`](inc/damp/design/riccati.hpp#L1376) | function | Design-time synthesis (not PWM-rate) | Solve the Continuous-time Algebraic Riccati Equation (CARE): a math tool, X and no gain |
| [`carlson_update`](inc/damp/estimation/sqrt_covariance.hpp#L820) | function | Observers & estimators | Carlson's triangular update for row m of a whitened reading: S ← S T with T Tᵀ = I − f fᵀ/α, f = Sᵀc̃ᵀ the row of CS and α = 1 + fᵀf |
| [`Cascade`](inc/damp/controllers/composition.hpp#L88) | block | Runtime controllers | Series cascade of two SISO controllers: outer → inner reference |
| [`Case`](inc/damp/simulation/sweep.hpp#L49) | block | Simulation / SIL harness (host) | A value with a name: a plant of a sweep, its measures, or a run on a figure |
| [`catmull_1d`](inc/damp/toolbox/lookup.hpp#L339) | function | Embedded helpers (controls-adjacent utilities) | 1-D non-uniform Catmull-Rom (cubic Hermite) evaluation |
| [`cbf_relative_degree_1`](inc/damp/controllers/action_governor.hpp#L203) | function | Design-time synthesis (not PWM-rate) | Build a relative-degree-1 CBF inequality row |
| [`CBFConstraint`](inc/damp/controllers/action_governor.hpp#L187) | block | Runtime controllers | One affine row from a relative-degree-1 CBF condition |
| [`cbrt`](inc/damp/math/math.hpp#L91) | function | Scalar math, complex & frames | Cube root (preserves sign for negative x) |
| [`ceil`](inc/damp/math/math.hpp#L406) | function | Scalar math, complex & frames | Ceiling — smallest integer ≥ x |
| [`check_siso_options`](inc/damp/design/detail/siso_actuator_limits.hpp#L38) | function | Design-time synthesis (not PWM-rate) | The compile-time check of a one-input law's options against the ones its design takes, `Options`: of its kinds, one of each, and an ActuatorLimits or an ActuatorRateLimits with one entry at each end |
| [`checked_status`](inc/damp/design/status.hpp#L92) | function | Design-time synthesis (not PWM-rate) | The status of a design whose checks are its sample time and its parameters: invalid_sample_time when the sample time fails, else invalid_parameter when a parameter does, else ok |
| [`chirp`](inc/damp/estimation/excitation/chirp.hpp#L119) | function | Observers & estimators | Build a chirp design payload from a configuration |
| [`Chirp`](inc/damp/estimation/excitation/chirp.hpp#L140) | block | Observers & estimators | Linear or logarithmic chirp runtime generator (+1 more overload) |
| [`ChirpConfig`](inc/damp/estimation/excitation/chirp.hpp#L40) | block | Observers & estimators | Configuration for a sine chirp excitation |
| [`ChirpMode`](inc/damp/estimation/excitation/chirp.hpp#L26) | enum | Observers & estimators | Chirp sweep law |
| [`ChirpResult`](inc/damp/estimation/excitation/chirp.hpp#L89) | block | Observers & estimators | Chirp design payload |
| [`cholesky`](inc/damp/matrix/decomposition.hpp#L170) | function | Linear algebra | Cholesky decomposition for positive-definite matrices |
| [`cholesky_downdate`](inc/damp/estimation/sqrt_covariance.hpp#L1009) | function | Observers & estimators | Rank-one downdate of a factor: S ← the lower-triangular factor of S Sᵀ − v vᵀ, refused when that is not positive definite along every column v moves |
| [`cholesky_solve`](inc/damp/matrix/solve.hpp#L315) | function | Linear algebra | Solve AX = B via Cholesky (A = LLᴴ) |
| [`clamp`](inc/damp/backend.hpp#L383) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi], by value: min(max(lo, x), hi) |
| [`clamp_side`](inc/damp/backend.hpp#L406) | function | Core, configuration & backend vocabulary | The side clamps took x to, read off what they made of it, `v`: upper where v is below x (it came down to an upper end), lower where above, none where they are equal (v is x itself where nothing bound). One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three, whichever the comparison gave |
| [`clamp_with_side`](inc/damp/backend.hpp#L439) | function | Core, configuration & backend vocabulary | x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to |
| [`Clamped`](inc/damp/backend.hpp#L412) | block | Core, configuration & backend vocabulary | A value clamped to an interval and the end it was clamped to (damp::clamp_with_side) |
| [`ClampSide`](inc/damp/backend.hpp#L392) | enum | Core, configuration & backend vocabulary | The end of an interval a clamp took a value to (damp::clamp_with_side): none, the lower end (the value came up to lo) or the upper end (it came down to hi). Its value is the side's sign: lower −1, upper +1 |
| [`clarke_park_transform`](inc/damp/math/transforms.hpp#L405) | function | Scalar math, complex & frames | Fused Clarke-Park transform (abc → dq) |
| [`clarke_transform`](inc/damp/math/transforms.hpp#L278) | function | Scalar math, complex & frames | Clarke transform (abc → αβ) |
| [`classical_dob`](inc/damp/estimation/dob.hpp#L617) | function | Observers & estimators | Designs the classical disturbance observer of a continuous nominal plant sampled at Ts, with a Q filter of NQ first-order sections (+1 more overload) |
| [`ClassicalDOB`](inc/damp/estimation/dob.hpp#L940) | block | Observers & estimators | Classical Pn^-1·Q disturbance observer runtime (bolt-on compensator), from design::classical_dob (+1 more overload) |
| [`ClassicalDOBResult`](inc/damp/estimation/dob.hpp#L392) | block | Observers & estimators | Design result for the classical Pn^-1·Q disturbance observer |
| [`ClassicalDOBSpec`](inc/damp/estimation/dob.hpp#L286) | block | Observers & estimators | Sets the Q filter of a classical disturbance observer, as in `ClassicalDOBSpec{.q_bandwidth = 200.0}` (+1 more overload) |
| [`classify_range`](inc/damp/toolbox/conditioning.hpp#L369) | function | Embedded helpers (controls-adjacent utilities) | Classify x against the valid span and the wire-fault limits of range |
| [`close_loop`](inc/damp/design/close_loop.hpp#L459) | function | Design-time synthesis (not PWM-rate) | Closes a designed inner law on its plant, as the plant of an outer loop's design |
| [`closed_loop_poles`](inc/damp/design/stability.hpp#L601) | function | Design-time synthesis (not PWM-rate) | Compute closed-loop poles (eigenvalues) with state feedback |
| [`closed_loop_stable`](inc/damp/design/detail/pid_rules.hpp#L494) | function | Design-time synthesis (not PWM-rate) | Closed-loop certificate: den_P·den_C + num_P·num_C is Hurwitz for C_fb = Kp + Kᵢ/s + Kd s/(1 + Tf s) |
| [`closed_on`](inc/damp/systems/detail/law_block.hpp#L135) | function | LTI systems (SS / TF / ZPK / discretize) | The law block law closed on the plant x⁺ = A x + B u, which it reads as z = S x: from its references r to x, the states [x; the law's] |
| [`ClosedLoopModel`](inc/damp/design/close_loop.hpp#L119) | block | Design-time synthesis (not PWM-rate) | A closed inner loop as the plant of an outer design: a discrete model from the inner references the outer command drives to the outputs the outer law reads |
| [`ColumnsFrom`](inc/damp/estimation/sqrt_covariance.hpp#L353) | block | Observers & estimators | Column i of a lower-trapezoidal E, its rows i…, from Γ: what triangularize<true>() reads first at its step i, loaded there, so E is never copied whole |
| [`ColumnsInPlace`](inc/damp/estimation/sqrt_covariance.hpp#L339) | block | Observers & estimators | E as it is: triangularize() on an E whose every column is in place |
| [`ColVec`](inc/damp/matrix/colvec.hpp#L28) | block | Linear algebra | Concrete Column vector specialization of Matrix<N, 1, T> |
| [`ColView`](inc/damp/matrix/views.hpp#L331) | block | Linear algebra | Non-owning column view of a matrix |
| [`comb_notch_window`](inc/damp/filters/moving_average.hpp#L35) | function | Filters & signal conditioning | Window length for a moving-average comb that notches f_notch and all its harmonics: N = round(1 / (f_notch·Ts)) |
| [`combine_quadrature`](inc/damp/encoder/sincos.hpp#L119) | function | Embedded helpers (controls-adjacent utilities) | Absolute position from a quadrature edge counter and the fine phase |
| [`command_info`](inc/damp/analysis/run_metrics.hpp#L260) | function | Frequency-domain analysis (host) | What the actuator sees of a run's command over a window: its peak, travel, reversals and time on its limits |
| [`commanded_model`](inc/damp/systems/detail/law_block.hpp#L73) | function | LTI systems (SS / TF / ZPK / discretize) | A filter's model sys on the plant's NU inputs: itself, or without the measured disturbance's columns of B and D after them |
| [`CommandInfo`](inc/damp/analysis/run_metrics.hpp#L53) | block | Frequency-domain analysis (host) | What an actuator sees of a command over a window |
| [`CommandProjectionResult`](inc/damp/controllers/action_governor.hpp#L91) | block | Design-time synthesis (not PWM-rate) | Result of an affine command projection |
| [`companion_form`](inc/damp/systems/realization.hpp#L626) | function | LTI systems (SS / TF / ZPK / discretize) | Companion form of a SISO model, MATLAB®'s canon(sys, 'companion'): B = e₁, −α in A's last column |
| [`complementary`](inc/damp/estimation/sensor_fusion.hpp#L167) | function | Observers & estimators | Designs a complementary filter from its crossover time constant |
| [`ComplementaryFilter`](inc/damp/estimation/sensor_fusion.hpp#L625) | function | Observers & estimators | Deduce the orientation filter from its design, keeping the result's scalar (+3 more overloads) |
| [`ComplementaryResult`](inc/damp/estimation/sensor_fusion.hpp#L134) | block | Observers & estimators | A complementary filter's design: its crossover τ, and whether and why it failed |
| [`ComplementarySpec`](inc/damp/estimation/sensor_fusion.hpp#L83) | block | Observers & estimators | Sets a complementary filter's crossover: the time constant τ where the rate hands over to the reading |
| [`complex`](inc/damp/math/complex.hpp#L38) | block | Scalar math, complex & frames | Constexpr complex number class for compile-time computations |
| [`compute_eigenvalues`](inc/damp/matrix/eigen.hpp#L1388) | function | Linear algebra | Compute the eigenvalues (and Schur vectors) of a real square matrix |
| [`constant_power_torque_limit`](inc/damp/motor/foc.hpp#L85) | function | Motor control pack (if present) | Constant-power torque ceiling Tₘₐₓ = P_rated / \|ω\| |
| [`ConstantInertiaFeedforward`](inc/damp/toolbox/actuator.hpp#L200) | block | Embedded helpers (controls-adjacent utilities) | Per-axis decoupled torque feedforward: `τ = J·a + b·v + τ_c·sign(v) + g` |
| [`ConstMatrix`](inc/damp/matrix/const_matrix.hpp#L93) | block | Linear algebra | A matrix that is a constant of its type: no storage, and a product with a vector that has no term for an entry that is exactly 0 |
| [`continuous_filter_usable`](inc/damp/estimation/detail/continuous_noise.hpp#L34) | function | Observers & estimators | Whether a filter on a continuous model runs: a Ts finite and positive and a process-noise density that factors. Otherwise it does not compile when constant-evaluated, the error naming invalid_sample_time or bad_weights |
| [`continuous_lpf_exact_step`](inc/damp/filters/lowpass.hpp#L38) | function | Filters & signal conditioning | Exact step of continuous first-order LPF ẏ = −ω_c (y − u) |
| [`controllability_gramian`](inc/damp/design/stability.hpp#L412) | function | Design-time synthesis (not PWM-rate) | Continuous/discrete controllability Gramian W_c |
| [`controllability_matrix`](inc/damp/design/stability.hpp#L82) | function | Design-time synthesis (not PWM-rate) | Compute the controllability matrix [B, AB, A²B, ..., A^(N-1)B] |
| [`controllability_staircase`](inc/damp/systems/realization.hpp#L805) | function | LTI systems (SS / TF / ZPK / discretize) | Controllability staircase form: the controllable part split off by an orthogonal transform |
| [`controllable_canonical_form`](inc/damp/systems/realization.hpp#L528) | function | LTI systems (SS / TF / ZPK / discretize) | Controllable canonical form of a SISO model: ones on A's superdiagonal, −α in its last row, B = eₙ |
| [`Convention`](inc/damp/math/transforms.hpp#L68) | enum | Scalar math, complex & frames | Scaling convention for the Clarke/Park family |
| [`ConvertsExactly`](inc/damp/matrix/matrix_traits.hpp#L77) | concept | Linear algebra | Matrix elements of type From convert to To without rounding: the same type, or a real into the complex of its own precision |
| [`copysign`](inc/damp/math/math.hpp#L533) | function | Scalar math, complex & frames | Copy sign — magnitude of mag with the sign of sgn_src |
| [`corners`](inc/damp/simulation/sweep.hpp#L100) | function | Simulation / SIL harness (host) | The 2ⁿ corner plants of a table of n tolerances: every parameter at one end or the other |
| [`correct_estimate`](inc/damp/estimation/detail/estimate.hpp#L221) | function | Observers & estimators | Run a filter's measurement update written as a callable, correct(x̂), on the one stored value of xhat that EstimateFence hands it, and return what it returns |
| [`cos`](inc/damp/matrix/functions.hpp#L1352) | function | Linear algebra | Matrix cosine via scaling and double-angle reconstruction |
| [`cos`](inc/damp/math/math.hpp#L168) | function | Scalar math, complex & frames | Cosine |
| [`cosh`](inc/damp/matrix/functions.hpp#L1386) | function | Linear algebra | Matrix hyperbolic cosine cosh(A) = (exp(A) + exp(−A))/2 |
| [`Counter`](inc/damp/toolbox/logic.hpp#L272) | block | Embedded helpers (controls-adjacent utilities) | Edge-counting up/down counter: increments on each rising edge of up, decrements on each rising edge of down. Returns the running count, saturating at the limits of T (no wrap / signed overflow) |
| [`covariance_factor_or_identity`](inc/damp/estimation/sqrt_covariance.hpp#L185) | function | Observers & estimators | The factor a filter starts from: of P when it is a covariance; otherwise refused under constant evaluation, and the identity at run time |
| [`covariance_of_factor`](inc/damp/estimation/sqrt_covariance.hpp#L72) | function | Observers & estimators | The covariance P = S Sᵀ of a lower-triangular factor S, exactly symmetric |
| [`cross_check_analog`](inc/damp/toolbox/conditioning.hpp#L543) | function | Embedded helpers (controls-adjacent utilities) | Cross-check two calibrated analog readings for redundant sensors |
| [`CTD`](inc/damp/toolbox/iec61131.hpp#L351) | block | Embedded helpers (controls-adjacent utilities) | CTD Counter (Count Down) |
| [`ctrb`](inc/damp/matlab.hpp#L439) | function | MATLAB®-style aliases (host) | MATLAB® short alias for controllability_matrix (+1 more overload) |
| [`ctrbf`](inc/damp/matlab.hpp#L594) | function | MATLAB®-style aliases (host) | MATLAB® ctrbf(A, B, C): controllability staircase form, its orthogonal transform and rank |
| [`CTU`](inc/damp/toolbox/iec61131.hpp#L311) | block | Embedded helpers (controls-adjacent utilities) | CTU Counter (Count Up) |
| [`CTUD`](inc/damp/toolbox/iec61131.hpp#L391) | block | Embedded helpers (controls-adjacent utilities) | CTUD Counter (Count Up Down) |
| [`current_estimator`](inc/damp/systems/detail/law_block.hpp#L49) | function | LTI systems (SS / TF / ZPK / discretize) | A current estimator as a block from [u; y] to x̂(k\|k) |
| [`current_loop_pi`](inc/damp/motor/foc.hpp#L66) | function | Motor control pack (if present) | The PI of an R–L current loop 1/(L s + R) at the bandwidth ω_c, deployed at `Ts`: design::pid of the gains Kp = ω_c·L, Kᵢ = ω_c·R |
| [`CustomDisturbance`](inc/damp/design/disturbance.hpp#L315) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured input or offset the way you give it, a random-walk state entering the state through B_d and the readings through C_d (+10 more overloads) |
| [`CutoffSpec`](inc/damp/filters/iir_design.hpp#L49) | block | Filters & signal conditioning | Sets the cutoff of a first-order or a Butterworth design, whose Q follows from its order (+1 more overload) |
| [`d2d`](inc/damp/matlab.hpp#L511) | function | MATLAB®-style aliases (host) | MATLAB® d2d: resample a ZOH-discrete model to a new sample time |
| [`damp`](inc/damp/analysis/poles.hpp#L70) | function | Frequency-domain analysis (host) | Compute natural frequency and damping for each pole |
| [`damping_ratio_from_overshoot_percent`](inc/damp/design/pid_design.hpp#L997) | function | Design-time synthesis (not PWM-rate) | Map percent overshoot target to equivalent damping ratio |
| [`dare`](inc/damp/design/riccati.hpp#L1292) | function | Design-time synthesis (not PWM-rate) | Solve the Discrete Algebraic Riccati Equation (DARE): a math tool, X and no gain |
| [`DareCost`](inc/damp/controllers/mpc_types.hpp#L205) | block | Runtime controllers | Ends the MPC's horizon with the cost-to-go of its own Δu stage cost, from a DARE (the default) |
| [`DareMethod`](inc/damp/design/riccati.hpp#L1117) | enum | Design-time synthesis (not PWM-rate) | DARE solver selection for dare() |
| [`db2mag`](inc/damp/math/math.hpp#L616) | function | Scalar math, complex & frames | Decibels to magnitude, 10^(db/20) |
| [`dcgain`](inc/damp/analysis/norms.hpp#L42) | function | Frequency-domain analysis (host) | Compute DC gain of a continuous-time system |
| [`DCM`](inc/damp/math/geometry.hpp#L83) | block | Scalar math, complex & frames | Rotation matrix, active body→parent (SO(3) wrapper over Mat3) |
| [`deadband`](inc/damp/toolbox/conditioning.hpp#L47) | function | Embedded helpers (controls-adjacent utilities) | Dead zone over `[lower, upper]`, matching Simulink®'s Dead Zone block (+1 more overload) |
| [`Debounce`](inc/damp/toolbox/logic.hpp#L211) | block | Embedded helpers (controls-adjacent utilities) | Debounce: the output adopts in only after in differs from the current output continuously for stable_time. Rejects contact bounce and brief glitches. (Not an IEC block — the one everyone hand-rolls.) |
| [`decode_sincos`](inc/damp/encoder/sincos.hpp#L91) | function | Embedded helpers (controls-adjacent utilities) | Trim a (sin, cos) pair and decode its phase |
| [`decoupling_feedforward`](inc/damp/motor/foc.hpp#L113) | function | Motor control pack (if present) | Decoupling + back-EMF feedforward at R = 0 (reference currents) |
| [`default_tol`](inc/damp/matrix/matrix_traits.hpp#L122) | function | Linear algebra | Type-appropriate default tolerance for floating-point comparisons. float  ~7 decimal digits  → 1e-6 double ~15 decimal digits → 1e-12 |
| [`deg2rad`](inc/damp/math/math.hpp#L638) | function | Scalar math, complex & frames | Degrees to radians, deg·π/180 |
| [`Delay`](inc/damp/filters/delay.hpp#L32) | block | Filters & signal conditioning | Discrete-time delay buffer |
| [`DelaySpec`](inc/damp/filters/pade.hpp#L29) | block | Filters & signal conditioning | Sets the delay a Padé approximation models (+1 more overload) |
| [`DelaySplit`](inc/damp/systems/detail/delay_split.hpp#L24) | block | LTI systems (SS / TF / ZPK / discretize) | A delay written as d·Ts + τ |
| [`DemandLimit`](inc/damp/toolbox/bounds.hpp#L275) | block | Embedded helpers (controls-adjacent utilities) | Caps what a state-feedback law's outer terms ask of one of its states, as an outer loop's limit does in a cascade |
| [`DerivativeFilter`](inc/damp/design/pid_design.hpp#L237) | block | Design-time synthesis (not PWM-rate) | Filters a PID's derivative term with a first-order lag, K_d s/(1 + T_f s) |
| [`DesignStatus`](inc/damp/design/status.hpp#L34) | enum | Design-time synthesis (not PWM-rate) | Why a design failed, one value per cause class (not per code branch) |
| [`det`](inc/damp/matrix/functions.hpp#L173) | function | Linear algebra | Matrix determinant det(A) |
| [`DFF`](inc/damp/toolbox/iec61131.hpp#L448) | block | Embedded helpers (controls-adjacent utilities) | D Flip-Flop (edge-triggered data latch) |
| [`diag`](inc/damp/matrix/concat.hpp#L53) | function | Linear algebra | Square diagonal matrix from scalars: diag(10.0, 0.1, 100.0, 10.0) (+4 more overloads) |
| [`Diagonal`](inc/damp/matrix/views.hpp#L30) | block | Linear algebra | Diagonal view of a square matrix |
| [`differential_drive`](inc/damp/toolbox/io.hpp#L263) | function | Embedded helpers (controls-adjacent utilities) | Differential (tank) drive mixer: throttle + turn → left/right |
| [`DirectQuadrature`](inc/damp/math/transforms.hpp#L83) | block | Scalar math, complex & frames | Direct-quadrature (rotor-frame) component pair |
| [`Discrete`](inc/damp/simulation/integrator.hpp#L152) | block | Simulation / SIL harness (host) | Discrete-time integrator (no integration, just one step) |
| [`discrete_lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L518) | function | Design-time synthesis (not PWM-rate) | Cholesky factor of the discrete Lyapunov solution: A X Aᵀ − X + B Bᵀ = 0, X = RᵀR |
| [`DiscretizationMethod`](inc/damp/systems/discretization.hpp#L33) | enum | LTI systems (SS / TF / ZPK / discretize) | Discretization methods for continuous-time state-space systems |
| [`DiscretizationResult`](inc/damp/systems/discretization.hpp#L56) | block | LTI systems (SS / TF / ZPK / discretize) | A discretized or resampled model with its success / status, read like an optional |
| [`discretize`](inc/damp/systems/discretization.hpp#L340) | function | LTI systems (SS / TF / ZPK / discretize) | Discretize a continuous-time state-space system (+3 more overloads) |
| [`discretize_lqr_cost`](inc/damp/design/riccati.hpp#L1689) | function | Design-time synthesis (not PWM-rate) | Discretize a continuous LQR cost integral over one sample (Van Loan) |
| [`discretize_process_noise`](inc/damp/estimation/kalman.hpp#L173) | function | Observers & estimators | Discretize continuous process noise over one sample (Van Loan) |
| [`disk_margin`](inc/damp/analysis/disk_margin.hpp#L158) | function | Frequency-domain analysis (host) | Disk margin of a SISO loop L under unity negative feedback |
| [`diskmargin`](inc/damp/matlab.hpp#L1642) | function | MATLAB®-style aliases (host) | Disk margin of a SISO loop (+1 more overload) |
| [`DiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L36) | block | Frequency-domain analysis (host) | Disk margin of a SISO loop: the disk size α and the gain and phase margins it guarantees |
| [`DisturbanceLimits`](inc/damp/design/actuator_limits.hpp#L134) | block | Design-time synthesis (not PWM-rate) | Bounds the disturbance estimate d̂, per disturbance state, in d's units |
| [`DisturbanceModel`](inc/damp/design/disturbance.hpp#L553) | concept | Design-time synthesis (not PWM-rate) | A disturbance model with states: InputDisturbance, OutputDisturbance, PlantDisturbance or CustomDisturbance (every one but Absent) |
| [`DisturbanceModelFor`](inc/damp/design/disturbance.hpp#L569) | concept | Design-time synthesis (not PWM-rate) | A disturbance model on a plant of NX states and NY outputs in T: a CustomDisturbance of those sizes and scalar, or one that takes the plant's own |
| [`DLATCH`](inc/damp/toolbox/iec61131.hpp#L479) | block | Embedded helpers (controls-adjacent utilities) | D Latch (level-sensitive / transparent latch) |
| [`dlqe`](inc/damp/matlab.hpp#L1111) | function | MATLAB®-style aliases (host) | Discrete linear-quadratic estimator from matrices (MATLAB®'s dlqe) |
| [`dlqr`](inc/damp/matlab.hpp#L1059) | function | MATLAB®-style aliases (host) | Discrete-time Linear-Quadratic Regulator design (MATLAB®'s dlqr) |
| [`dlyap`](inc/damp/design/lyapunov.hpp#L478) | function | Design-time synthesis (not PWM-rate) | Solve the discrete-time Lyapunov (Stein) equation A X Aᵀ − X + Q = 0 |
| [`dlyap`](inc/damp/matlab.hpp#L1733) | function | MATLAB®-style aliases (host) | MATLAB® alias for the discrete Lyapunov solve AXAᵀ−X+Q=0 |
| [`dlyapchol`](inc/damp/matlab.hpp#L1753) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the discrete Lyapunov solution (X = RᵀR) |
| [`dob`](inc/damp/estimation/dob.hpp#L252) | function | Observers & estimators | Designs a first-order disturbance observer updated every Ts, tuned in physical units by a bandwidth and a leak time |
| [`DOB`](inc/damp/estimation/dob.hpp#L762) | block | Observers & estimators | Lightweight SISO disturbance observer runtime, from design::dob (+1 more overload) |
| [`DOBLimits`](inc/damp/estimation/dob.hpp#L95) | block | Observers & estimators | The limits a disturbance observer takes at run time: the box it clamps d̂ into |
| [`DOBResult`](inc/damp/estimation/dob.hpp#L110) | block | Observers & estimators | A first-order disturbance observer's design: its tuning, the per-sample innovation weight and leak it runs at Ts, its deadband and limits, and whether and why it failed |
| [`DOBSpec`](inc/damp/estimation/dob.hpp#L62) | block | Observers & estimators | Tunes a first-order disturbance observer in physical units; design::dob takes it, and DOB::gains and set_gains read and write it |
| [`DOBState`](inc/damp/estimation/dob.hpp#L734) | block | Observers & estimators | What a DOB holds between ticks: the estimate, the last innovation, and whether it has run |
| [`DP45`](inc/damp/simulation/integrator.hpp#L796) | block | Simulation / SIL harness (host) | Dormand-Prince 5(4) adaptive integrator — the ode45 pair |
| [`dpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L267) | function | Motor control pack (if present) | DPWM zero-sequence for a chosen discontinuous scheme |
| [`DqCommand`](inc/damp/motor/foc.hpp#L127) | block | Motor control pack (if present) | Clamped dq voltage command from FOController::step |
| [`DrivenReferences`](inc/damp/design/close_loop.hpp#L48) | block | Design-time synthesis (not PWM-rate) | Names the references of the inner loop that the outer command drives, as in `DrivenReferences{0}` (+2 more overloads) |
| [`DrivePair`](inc/damp/toolbox/io.hpp#L235) | block | Embedded helpers (controls-adjacent utilities) | Left/right actuator pair (differential/arcade drive output) |
| [`DSOGIPLL`](inc/damp/filters/pll.hpp#L886) | block | Filters & signal conditioning | Dual-SOGI three-phase positive-sequence PLL (DSOGI-PLL) |
| [`duties_from_phase_voltages`](inc/damp/motor/modulation.hpp#L362) | function | Motor control pack (if present) | Map phase voltages + zero-sequence to clamped half-bridge duties |
| [`Dynamics`](inc/damp/concepts.hpp#L309) | concept | Core, configuration & backend vocabulary | Continuous-time nonlinear dynamics ẋ = f(x, u): a callable returning ẋ as a ColVec<NX, T> |
| [`DynamicsJacobian`](inc/damp/concepts.hpp#L328) | block | Core, configuration & backend vocabulary | Analytic Jacobians of a Dynamics model at (x, u), returned by its jacobian(x, u) |
| [`eig`](inc/damp/matlab.hpp#L722) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the eigenvalues of a square matrix |
| [`EigenResult`](inc/damp/matrix/eigen.hpp#L45) | block | Linear algebra | Eigenvalue computation result |
| [`eliminate_states`](inc/damp/design/model_reduction.hpp#L623) | function | Design-time synthesis (not PWM-rate) | Eliminate the listed states, by DC-matched residualization or truncation |
| [`encoder_tracker`](inc/damp/encoder/tracker.hpp#L198) | function | Embedded helpers (controls-adjacent utilities) | Designs an encoder PLL's gains from its bandwidth and certifies them at the period between readings |
| [`EncoderGate`](inc/damp/encoder/gate.hpp#L113) | block | Embedded helpers (controls-adjacent utilities) | Validates encoder readings before they reach the tracker |
| [`EncoderGateConfig`](inc/damp/encoder/gate.hpp#L43) | block | Embedded helpers (controls-adjacent utilities) | Configuration for EncoderGate. Positions in counts, as the tracker's |
| [`EncoderTracker`](inc/damp/encoder/tracker.hpp#L264) | block | Embedded helpers (controls-adjacent utilities) | Encoder position (exact) and speed (smoothed) from absolute counts, from design::encoder_tracker (+1 more overload) |
| [`EncoderTrackerResult`](inc/damp/encoder/tracker.hpp#L73) | block | Embedded helpers (controls-adjacent utilities) | An encoder tracker's design: its loop, the gains it runs, its starting state and whether it interpolates position, and whether and why it failed |
| [`EncoderTrackerSpec`](inc/damp/encoder/tracker.hpp#L45) | block | Embedded helpers (controls-adjacent utilities) | Sets an encoder tracker's loop; design::encoder_tracker takes it, and EncoderTracker::gains and set_gains read and write it |
| [`EncoderVerdict`](inc/damp/encoder/gate.hpp#L31) | enum | Embedded helpers (controls-adjacent utilities) | What EncoderGate made of a reading |
| [`entries_finite`](inc/damp/estimation/detail/estimate.hpp#L294) | function | Observers & estimators | Whether every entry of v is finite (damp::isfinite's test on the bits, so it holds under -ffast-math), with one branch for the whole vector |
| [`enu_from_ned`](inc/damp/estimation/ins_mechanization.hpp#L116) | function | Observers & estimators | Map a NED vector into ENU (axis permute) |
| [`eps`](inc/damp/matrix/matrix_traits.hpp#L112) | function | Linear algebra | Machine epsilon of T's real scalar (MATLAB® eps). Scale it by problem size and magnitude to build a relative tolerance |
| [`EqualizerSpec`](inc/damp/filters/iir_design.hpp#L104) | block | Filters & signal conditioning | Sets a peaking or shelving section: where it acts, by how much and how sharply (+3 more overloads) |
| [`error_info`](inc/damp/analysis/run_metrics.hpp#L204) | function | Frequency-domain analysis (host) | How far a run's channel strays from r over a window, and when it is back: a disturbance's rejection |
| [`error_law`](inc/damp/systems/detail/law_block.hpp#L26) | function | LTI systems (SS / TF / ZPK / discretize) | A law on the error e = r − y as a block from [r; y]: the block on_error, its input's column taken for r and negated for y |
| [`ErrorInfo`](inc/damp/analysis/run_metrics.hpp#L41) | block | Frequency-domain analysis (host) | A response's error against a constant reference over a window, e = y − r |
| [`ErrorStateJacobian`](inc/damp/estimation/eskf.hpp#L307) | block | Observers & estimators | ESKF prediction Jacobians F and G (nominal state updated outside), for a G that is not I |
| [`ErrorStateKalmanFilter`](inc/damp/estimation/eskf.hpp#L390) | block | Observers & estimators | Runtime error-state KF: tracks δx and P, not the full nominal state (+1 more overload) |
| [`ErrorStateKalmanFilterConfig`](inc/damp/estimation/eskf.hpp#L338) | block | Observers & estimators | Configuration of an ErrorStateKalmanFilter: the process-noise density and the initial covariance |
| [`ErrorTolerance`](inc/damp/simulation/solver.hpp#L304) | block | Simulation / SIL harness (host) | Scalar-or-vector local-error tolerance for adaptive ODE control |
| [`esc`](inc/damp/controllers/esc.hpp#L293) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking law from its dither, gain and filter corners, deployed at Ts |
| [`esc_gain_set`](inc/damp/controllers/detail/esc_gains.hpp#L107) | function | Design-time synthesis (not PWM-rate) | The gain set of the gains g (dither_amplitude, dither_omega, gain, hp_omega, lp_omega) with the direction, demodulation phase and initial point of a design, at the period Ts |
| [`esc_lpf_alpha`](inc/damp/controllers/detail/esc_gains.hpp#L25) | function | Design-time synthesis (not PWM-rate) | First-order discrete low-pass coefficient ω_cT_s/(1 + ω_cT_s) for the corner wc [rad/s] at Ts; 1 (pass-through) for ω_c = 0 |
| [`esc_mppt`](inc/damp/controllers/esc.hpp#L345) | function | Design-time synthesis (not PWM-rate) | Designs an extremum-seeking law that maximizes a measured power by perturbing the operating point (a converter's duty or reference voltage), deployed at Ts |
| [`esc_structure`](inc/damp/controllers/detail/esc_gains.hpp#L49) | function | Design-time synthesis (not PWM-rate) | The structure of the `constexpr` extremum-seeking design `r`: the limits it bounds, its low-pass where its corner is not 0, checked |
| [`ESCGains`](inc/damp/controllers/esc.hpp#L150) | block | Runtime controllers | The gains of an extremum-seeking law: its dither, its adaptation gain and its filter corners, what the result holds and the runtime retunes (ExtremumSeekingController::gains, ExtremumSeekingController::set_gains) |
| [`ESCGainSet`](inc/damp/controllers/detail/esc_gains.hpp#L66) | block | Runtime controllers | An ExtremumSeekingController's gains, its fixed sample period and what it ticks on at it: the members an ExtremumSeekingController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantESCGains) |
| [`ESCLimits`](inc/damp/controllers/esc.hpp#L101) | block | Runtime controllers | The limits of an extremum-seeking law: on the input it applies, û + dither, and on its operating point û |
| [`ESCResult`](inc/damp/controllers/esc.hpp#L174) | block | Design-time synthesis (not PWM-rate) | Extremum-seeking design result: the gains, the direction and demodulation phase, the initial operating point, the limits and T_s the runtime starts from |
| [`ESCSpec`](inc/damp/controllers/esc.hpp#L77) | block | Runtime controllers | Sets an extremum-seeking law's dither, gain and filter corners; Ts is passed beside it |
| [`ESCStructure`](inc/damp/controllers/detail/esc_gains.hpp#L41) | block | Runtime controllers | What an extremum-seeking law holds: the limits it clamps into and the gradient's low-pass |
| [`eskf_imu`](inc/damp/estimation/eskf.hpp#L264) | function | Observers & estimators | Design Q_c, R, P₀ for a 6-state IMU attitude ESKF (gyro + accel) |
| [`eskf_marg`](inc/damp/estimation/eskf.hpp#L291) | function | Observers & estimators | Design Q_c, R, P₀ for a 6-state MARG attitude ESKF (gyro + accel + mag) |
| [`ESKFOrientationFilter`](inc/damp/estimation/sensor_fusion.hpp#L1168) | block | Observers & estimators | Turnkey 6-state attitude ESKF: owns q, b_g, and the error filter |
| [`ESKFPredictFn`](inc/damp/estimation/eskf.hpp#L320) | concept | Observers & estimators | Callable that returns one predict step's transition F, or F and G in an |
| [`ESKFResult`](inc/damp/estimation/eskf.hpp#L145) | block | Observers & estimators | Design payload for an ESKF: the process-noise density Q_c, R, P₀, success and status |
| [`eso`](inc/damp/estimation/eso.hpp#L254) | function | Observers & estimators | Designs an extended-state observer of a first- or second-order chain, every pole at −ω_o, deployed at Ts |
| [`ESO`](inc/damp/estimation/eso.hpp#L362) | block | Observers & estimators | Extended-state observer (ESO) (+1 more overload) |
| [`ESOGains`](inc/damp/estimation/eso.hpp#L59) | block | Observers & estimators | Tunes an extended-state observer by its bandwidth ω_o and the plant's gain b₀ |
| [`ESOResult`](inc/damp/estimation/eso.hpp#L74) | block | Observers & estimators | Extended-state observer design: continuous β and the discrete ESO at T_s |
| [`estim`](inc/damp/matlab.hpp#L784) | function | MATLAB®-style aliases (host) | Form the state estimator from a plant and an estimator gain |
| [`EstimateFence`](inc/damp/estimation/detail/estimate.hpp#L147) | block | Observers & estimators | The fence of a filter's measurement update, as a guard: built before the update forms its innovation from x̂, it hands the update one stored value of x̂ (estimate()), which the innovation and the correction both read |
| [`estimator_law`](inc/damp/systems/detail/law_block.hpp#L88) | function | LTI systems (SS / TF / ZPK / discretize) | The law u = G·x̂ + F·r + H·u_prev on the estimate of filter (current_estimator), as a block from [r; y] to u: the filter's state, then u_prev where the law reads it (NP = NU; 0: none) |
| [`Euler`](inc/damp/math/geometry.hpp#L224) | block | Scalar math, complex & frames | Intrinsic Euler angles for sequence Order (default ZYX aerospace YPR) |
| [`EulerOrder`](inc/damp/math/geometry.hpp#L52) | enum | Scalar math, complex & frames | Intrinsic Euler angle sequence (axis order of successive principal rotations) |
| [`eval_frf`](inc/damp/systems/state_space.hpp#L286) | function | LTI systems (SS / TF / ZPK / discretize) | Evaluate frequency response of a state-space system |
| [`EventSimConfig`](inc/damp/simulation/hybrid.hpp#L67) | block | Simulation / SIL harness (host) | Configuration for event-driven hybrid / multi-rate style runs |
| [`Exact`](inc/damp/simulation/integrator.hpp#L186) | block | Simulation / SIL harness (host) | Exact integrator for LTI systems |
| [`exact_differentiator`](inc/damp/filters/differentiator.hpp#L180) | function | Filters & signal conditioning | Designs an exact differentiator, which gives a signal's derivative without differencing its noise |
| [`exact_lti_step`](inc/damp/simulation/hybrid.hpp#L308) | function | Simulation / SIL harness (host) | Exact open-loop step of a single continuous LTI system |
| [`ExactDifferentiatorResult`](inc/damp/filters/differentiator.hpp#L84) | block | Filters & signal conditioning | An exact differentiator's design: its spec, its period, and whether and why it failed. RobustExactDifferentiator runs it |
| [`ExactDifferentiatorSpec`](inc/damp/filters/differentiator.hpp#L70) | block | Filters & signal conditioning | Sets an exact differentiator from a bound on its signal's second derivative |
| [`exp`](inc/damp/math/math.hpp#L257) | function | Scalar math, complex & frames | Exponential function |
| [`expm`](inc/damp/matrix/functions.hpp#L697) | function | Linear algebra | Matrix exponential by scaling and squaring (Al-Mohy & Higham 2009) |
| [`expm`](inc/damp/matlab.hpp#L734) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the matrix exponential (mat::expm) |
| [`expo`](inc/damp/toolbox/conditioning.hpp#L202) | function | Embedded helpers (controls-adjacent utilities) | Exponential response curve `y = (1−k)·x + k·x³` (RC "expo") |
| [`ExtendedKalmanFilter`](inc/damp/estimation/ekf.hpp#L141) | block | Observers & estimators | Extended Kalman filter: continuous nonlinear dynamics, sampled measurements (+3 more overloads) |
| [`extract_channel`](inc/damp/simulation/plot_plotly.hpp#L230) | function | Simulation / SIL harness (host) | Extract the i-th element from each vector entry into a std::vector<double> |
| [`extract_frf_features`](inc/damp/estimation/frequency_response.hpp#L772) | function | Observers & estimators | Extract peaks and valleys in one pass over the FRF table |
| [`extract_modes`](inc/damp/estimation/frequency_response.hpp#L747) | function | Observers & estimators | Extract resonant peaks (local \|G\| maxima) from an FRF table |
| [`extract_valleys`](inc/damp/estimation/frequency_response.hpp#L761) | function | Observers & estimators | Extract anti-resonance valleys (local \|G\| minima) from an FRF table |
| [`Extrapolation`](inc/damp/toolbox/lookup.hpp#L35) | enum | Embedded helpers (controls-adjacent utilities) | Out-of-range behaviour for a Lut1D / Lut2D / Lut3D query beyond its breakpoints |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L782) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar |
| [`ExtremumSeekingController`](inc/damp/controllers/esc.hpp#L407) | block | Runtime controllers | Extremum-seeking controller runtime (model-free online optimizer) |
| [`ExtremumType`](inc/damp/controllers/esc.hpp#L55) | enum | Runtime controllers | Whether ESC climbs to a maximum or descends to a minimum of the objective |
| [`eye`](inc/damp/matlab.hpp#L662) | function | MATLAB®-style aliases (host) | Create an identity matrix of size n x n |
| [`F_TRIG`](inc/damp/toolbox/iec61131.hpp#L151) | block | Embedded helpers (controls-adjacent utilities) | F_TRIG (Falling Edge Trigger) |
| [`factorable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L213) | function | Observers & estimators | Whether P is a covariance a filter can factor: positive semidefinite and finite, as semidefinite_factor() takes it |
| [`factorial`](inc/damp/trajectory/trajectory_types.hpp#L204) | function | Trajectory value types | k! (exact for modest k in float/double; used up through nonic BVP / jets) |
| [`FactorRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L666) | block | Observers & estimators | reading_row_reach() of a C and a factor S, row by row: what a perfect row's test reads, as a function object |
| [`falling_factorial`](inc/damp/trajectory/trajectory_types.hpp#L217) | function | Trajectory value types | Falling factorial i·(i−1)···(i−k+1) = i! / (i−k)! — the k-th derivative coefficient of tⁱ. Zero when i < k |
| [`FallingEdge`](inc/damp/toolbox/logic.hpp#L47) | block | Embedded helpers (controls-adjacent utilities) | Falling-edge detector: true on the tick x goes true → false |
| [`feedback`](inc/damp/systems/state_space.hpp#L444) | function | LTI systems (SS / TF / ZPK / discretize) | Negative feedback: y = sys1(u − sys2(y)) (+1 more overload) |
| [`feedback_read`](inc/damp/systems/state_space.hpp#L924) | function | LTI systems (SS / TF / ZPK / discretize) | Unity (or weighted) negative feedback around G_loop, read G_out |
| [`FeedbackLaw`](inc/damp/concepts.hpp#L226) | concept | Core, configuration & backend vocabulary | An LQ or MPC law that holds outputs at y_ref: control(y_ref), step(y_ref, m), and track(u, y_ref, m) in place of step while another source drives the plant (u the input applied) |
| [`FeedbackRuntime`](inc/damp/concepts.hpp#L210) | concept | Core, configuration & backend vocabulary | Shared lifecycle of an LQ or MPC runtime: measurement, time update, applied input |
| [`fence_in_register`](inc/damp/estimation/detail/estimate.hpp#L51) | function | Observers & estimators | An empty asm that takes v in a floating-point register and hands it back: no instruction (fences_in_register() says where) |
| [`fences_in_register`](inc/damp/estimation/detail/estimate.hpp#L29) | function | Observers & estimators | Whether EstimateFence fences V in floating-point registers on this target (under Clang): a float or double, or a vector of them, where the scalar has such a register |
| [`FilteredSignal`](inc/damp/estimation/state_variable_filter.hpp#L158) | block | Observers & estimators | One signal after the state-variable filter: its filtered value and first two derivatives |
| [`FilterSpec`](inc/damp/controllers/state_feedback_types.hpp#L330) | concept | Runtime controllers | The spec of a law's filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, an ObserverGain for one given |
| [`finite_non_negative`](inc/damp/math/math.hpp#L575) | function | Scalar math, complex & frames | True if x is finite and non-negative (x ≥ 0) |
| [`finite_positive`](inc/damp/math/math.hpp#L565) | function | Scalar math, complex & frames | True if x is finite and strictly greater than zero |
| [`fir`](inc/damp/filters/fir.hpp#L403) | function | Filters & signal conditioning | Window-method FIR design from a cutoff in Hz and the sample time (+1 more overload) |
| [`fir1`](inc/damp/matlab.hpp#L239) | function | MATLAB®-style aliases (host) | MATLAB®'s fir1(n, Wn): a window-method FIR of order n, n + 1 taps, at the cutoff (+1 more overload) |
| [`FirBandSpec`](inc/damp/filters/fir.hpp#L77) | block | Filters & signal conditioning | Sets a band-pass or band-stop FIR: its length, its band and its window |
| [`fires_at`](inc/damp/simulation/multirate.hpp#L76) | function | Simulation / SIL harness (host) | True when base tick tick is a firing instant for divisor |
| [`FirFilter`](inc/damp/filters/fir.hpp#L505) | block | Filters & signal conditioning | Direct-form FIR filter runtime (tapped delay line + dot product) (+1 more overload) |
| [`FirResult`](inc/damp/filters/fir.hpp#L95) | block | Filters & signal conditioning | Window-method FIR design result |
| [`FirSpec`](inc/damp/filters/fir.hpp#L65) | block | Filters & signal conditioning | Sets a low-pass or high-pass FIR: its length, its cutoff and its window |
| [`first_order_plant_estimator`](inc/damp/estimation/parameter_estimation.hpp#L178) | function | Observers & estimators | Designs an online estimator of a first-order plant's gain K and time constant τ from y and u sampled every Ts |
| [`FirstOrderPlantEstimator`](inc/damp/estimation/parameter_estimation.hpp#L241) | block | Observers & estimators | Online estimator for a first-order plant's gain and time constant, from design::first_order_plant_estimator (+1 more overload) |
| [`FirstOrderPlantEstimatorConfig`](inc/damp/estimation/parameter_estimation.hpp#L95) | block | Observers & estimators | Tunes a first-order plant estimator by its RLS's memory and prior, and the covariance trace its confidence() reads against; Ts is passed beside it |
| [`FirstOrderPlantEstimatorResult`](inc/damp/estimation/parameter_estimation.hpp#L106) | block | Observers & estimators | A first-order plant estimator's design: the RLS it runs on the regression y_k = a·y_{k−1} + b·u_{k−1}, its confidence scale, and whether and why it failed |
| [`FirstOrderSection`](inc/damp/filters/first_order_section.hpp#L153) | block | Filters & signal conditioning | First-order IIR section runtime, Direct Form I (+1 more overload) |
| [`FirstOrderSectionResult`](inc/damp/filters/first_order_section.hpp#L57) | block | Filters & signal conditioning | DSP coefficients for first-order IIR filter |
| [`FirType`](inc/damp/filters/fir.hpp#L41) | enum | Filters & signal conditioning | Ideal frequency-selective response for design::fir (and matlab::fir1) |
| [`FirWindow`](inc/damp/filters/fir.hpp#L53) | enum | Filters & signal conditioning | Window applied to the ideal truncated impulse response |
| [`fit_at_crossover`](inc/damp/design/detail/pid_rules.hpp#L414) | function | Design-time synthesis (not PWM-rate) | fit_to_response at spec.wc with every gain of sign σ = ±1 |
| [`fit_certified`](inc/damp/design/detail/pid_rules.hpp#L577) | function | Design-time synthesis (not PWM-rate) | The loop-shaping fit on sys (loop_shape, loop_shape_sampled), the gains of sign first tried before the other, each kept when stable certifies its closed loop |
| [`fit_friction`](inc/damp/estimation/friction_identification.hpp#L293) | function | Observers & estimators | Fit the steady friction curve F(v) = (Fc + (Fs − Fc)·e^{−(v/vs)²})·sign(v) + Fv·v + offset |
| [`fit_to_response`](inc/damp/design/detail/pid_rules.hpp#L357) | function | Design-time synthesis (not PWM-rate) | The law of spec with C(jω) = e^{j(−π + PM)}/P(jω), from the plant's response P at ω = spec.wc |
| [`fixed_solve`](inc/damp/simulation/solver.hpp#L288) | function | Simulation / SIL harness (host) | Fixed-step solve in one call |
| [`FixedGainObserver`](inc/damp/estimation/fixed_gain_observer.hpp#L202) | block | Observers & estimators | The fixed-gain state observer: the innovation gain M held, the current form, and the optional disturbance anchor (+3 more overloads) |
| [`FixedInputs`](inc/damp/design/trim.hpp#L82) | block | Design-time synthesis (not PWM-rate) | Holds the listed inputs at the point's values during a trim, as in `FixedInputs{0}` (+3 more overloads) |
| [`FixedStates`](inc/damp/design/trim.hpp#L50) | block | Design-time synthesis (not PWM-rate) | Holds the listed states at the point's values during a trim, as in `FixedStates{0, 2}` (+3 more overloads) |
| [`FixedStepSolver`](inc/damp/simulation/solver.hpp#L147) | block | Simulation / SIL harness (host) | Fixed-step ODE solver (+1 more overload) |
| [`floor`](inc/damp/math/math.hpp#L394) | function | Scalar math, complex & frames | Floor — largest integer ≤ x |
| [`flux_from_Kv`](inc/damp/motor/spm.hpp#L55) | function | Motor control pack (if present) | λ from Kᵥ via torque_constant_from_Kv |
| [`flux_from_torque_constant`](inc/damp/motor/spm.hpp#L37) | function | Motor control pack (if present) | λ from datasheet Kₜ (amplitude / peak-per-phase convention) |
| [`fmod`](inc/damp/math/math.hpp#L438) | function | Scalar math, complex & frames | Floating-point remainder, x − y·trunc(x/y) (sign of x), matching std::fmod's truncated-quotient convention |
| [`FOController`](inc/damp/motor/foc.hpp#L151) | block | Motor control pack (if present) | dq current regulator: PI + decoupling FF → clamped Vdq |
| [`FOPDT`](inc/damp/design/pid_design.hpp#L81) | block | Design-time synthesis (not PWM-rate) | Models a plant as first order plus dead time, K·e^{−Ls}/(τs + 1), which a step test fits and SIMC and AMIGO tune |
| [`formed`](inc/damp/estimation/detail/estimate.hpp#L246) | function | Observers & estimators | v as it stands, formed before anything that follows reads it: a difference of two large numbers (a reference less its value at an operating point), which fast-math would otherwise regroup with the small term next to it |
| [`forward_substitute`](inc/damp/matrix/solve.hpp#L52) | function | Linear algebra | Forward substitution for Lx = b |
| [`ForwardEuler`](inc/damp/simulation/integrator.hpp#L242) | block | Simulation / SIL harness (host) | Forward Euler integrator |
| [`fractional_delay`](inc/damp/systems/discretization.hpp#L522) | function | LTI systems (SS / TF / ZPK / discretize) | Fractional-delay all-pass filter of order N (Thiran): z⁻ᴰ for a real D = delay / Ts |
| [`FrequencyLimits`](inc/damp/filters/sogi.hpp#L421) | block | Filters & signal conditioning | Bounds the frequency a SOGI-FLL or a PLL tracks, in Hz |
| [`FrequencyPoint`](inc/damp/analysis/frequency.hpp#L37) | block | Frequency-domain analysis (host) | Single-point frequency response result |
| [`FrequencyResponseEstimator`](inc/damp/estimation/frequency_response.hpp#L161) | block | Observers & estimators | Lock-in FRF estimator over a fixed table of NFreq bins |
| [`frf_s_or_z`](inc/damp/analysis/frequency.hpp#L1019) | function | Frequency-domain analysis (host) | FRF evaluation point: jω (continuous) or e^{jωTs} (discrete) |
| [`FrfFeatureKind`](inc/damp/estimation/frequency_response.hpp#L430) | enum | Observers & estimators | Peak (resonance) or valley (anti-resonance) on an FRF magnitude curve |
| [`FrfFeatureResult`](inc/damp/estimation/frequency_response.hpp#L500) | block | Observers & estimators | Combined peak + valley reduction of an FRF table |
| [`FrfMargins`](inc/damp/estimation/frequency_response.hpp#L525) | block | Observers & estimators | Open-loop margins read from a discrete FRF table (on-target) |
| [`FrfPoint`](inc/damp/estimation/frequency_response.hpp#L56) | block | Observers & estimators | One measured frequency-response point (on-target FRF table entry) |
| [`FrictionFitResult`](inc/damp/estimation/friction_identification.hpp#L44) | block | Observers & estimators | Result of fit_friction |
| [`FrictionParams`](inc/damp/systems/friction.hpp#L47) | block | LTI systems (SS / TF / ZPK / discretize) | Friction parameters shared by stribeck_force and LuGre |
| [`full_qr`](inc/damp/matrix/decomposition.hpp#L996) | function | Linear algebra | Full QR factorization via Householder reflections (real or complex T) |
| [`FullQR`](inc/damp/matrix/decomposition.hpp#L971) | block | Linear algebra | Result of a full (complete) QR factorization |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L306) | function | Design-time synthesis (not PWM-rate) | Gain{.K = K}: the size and the scalar from K (+1 more overload) |
| [`Gain`](inc/damp/controllers/state_feedback_types.hpp#L295) | block | Runtime controllers | Gives the law's gain K directly, in place of an LQ cost or poles |
| [`gain_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L211) | function | Frequency-domain analysis (host) | Find the gain margin using the unwrapped phase trajectory |
| [`GainSpec`](inc/damp/controllers/state_feedback_types.hpp#L326) | concept | Runtime controllers | The spec of a law's gain: LQRCost for the LQ gain, Poles for a placed one, a Gain for one given. The spec is an argument, never an option |
| [`gang_of_four`](inc/damp/analysis/sensitivity.hpp#L207) | function | Frequency-domain analysis (host) | Gang of four of a plant P and a controller C on the error, u = C(r − y) |
| [`gang_of_seven`](inc/damp/analysis/sensitivity.hpp#L150) | function | Frequency-domain analysis (host) | Gang of seven of a plant and a two-degree-of-freedom controller u = K[r; y] |
| [`GangOfFourResult`](inc/damp/analysis/sensitivity.hpp#L29) | block | Frequency-domain analysis (host) | Gang of four of a loop u = C(r − y): S, T, PS and CS, each a state-space model on the closed loop's states |
| [`GangOfSevenResult`](inc/damp/analysis/sensitivity.hpp#L45) | block | Frequency-domain analysis (host) | Gang of seven of a two-degree-of-freedom loop u = K[r; y]: the gang of four of its feedback path plus the reference responses |
| [`generalized_eigenvalues`](inc/damp/matrix/generalized_eigen.hpp#L907) | function | Linear algebra | Generalized eigenvalues of the real pencil A − λB: the λ with det(A − λB) = 0 |
| [`GeneralizedEigenResult`](inc/damp/matrix/generalized_eigen.hpp#L63) | block | Linear algebra | Generalized eigenvalues of A − λB: the finite ones, and how many there are |
| [`geomspace`](inc/damp/analysis/linspace.hpp#L68) | function | Frequency-domain analysis (host) | Geometric sequence from start to end (endpoint values, not exponents) (+1 more overload) |
| [`GivenRowReach`](inc/damp/estimation/sqrt_covariance.hpp#L675) | block | Observers & estimators | Row sizes given as a vector, reach[m]: the UnscentedKalmanFilter's, from its sigma points |
| [`Goertzel`](inc/damp/filters/spectral.hpp#L53) | block | Filters & signal conditioning | Generalized Goertzel single-bin DFT — amplitude/phase at one frequency |
| [`gram`](inc/damp/matlab.hpp#L1809) | function | MATLAB®-style aliases (host) | MATLAB® alias for the controllability/observability Gramian of a system |
| [`gravity_nav`](inc/damp/estimation/ins_mechanization.hpp#L93) | function | Observers & estimators | Gravity vector in the local-level frame [m/s²] |
| [`h_pattern`](inc/damp/toolbox/io.hpp#L286) | function | Embedded helpers (controls-adjacent utilities) | H-pattern (dual-lever / tank) drive: one lever per track, no mixing |
| [`half_step_noise_factor`](inc/damp/estimation/detail/continuous_noise.hpp#L51) | function | Observers & estimators | Γ with Γ Γᵀ = (Ts/2)·Q_c, lower triangular: the factor of half a step's process noise, which the time update of a filter on a continuous model adds before and after the transition |
| [`Handover`](inc/damp/controllers/state_feedback_types.hpp#L502) | block | Runtime controllers | Makes the return from track() bumpless, starting the command at the input tracked and fading it to the law's own with the time constant fade_time |
| [`hankel_singular_values`](inc/damp/design/model_reduction.hpp#L504) | function | Design-time synthesis (not PWM-rate) | Hankel singular values of a stable state-space system |
| [`hankelsv`](inc/damp/matlab.hpp#L405) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::hankel_singular_values |
| [`HarmonicAnalyzer`](inc/damp/filters/spectral.hpp#L205) | block | Filters & signal conditioning | Harmonic analyzer — a Goertzel bank over a fundamental and K−1 harmonics |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L206) | function | Design-time synthesis (not PWM-rate) | Harmonics{1, 5, 7}: N from the orders, as Poles{…} takes its count (+1 more overload) |
| [`Harmonics`](inc/damp/controllers/pr.hpp#L196) | block | Runtime controllers | Adds a resonator at each listed harmonic of ω₀, as in `Harmonics{1, 5, 7}` |
| [`hcat`](inc/damp/matrix/concat.hpp#L157) | function | Linear algebra | Horizontal concatenation (same row count) |
| [`heading_from_baseline_nav`](inc/damp/estimation/ins_eskf.hpp#L431) | function | Observers & estimators | Heading [rad] from a nav-frame baseline vector (dual-antenna difference) |
| [`Heun`](inc/damp/simulation/integrator.hpp#L879) | block | Simulation / SIL harness (host) | Heun's method (Improved Euler, RK2) integrator |
| [`HiddenModes`](inc/damp/design/detail/shown_modes.hpp#L92) | enum | Design-time synthesis (not PWM-rate) | What a loop's certificate takes of a mode the law's reading does not show |
| [`highpass_1st`](inc/damp/filters/iir_design.hpp#L454) | function | Filters & signal conditioning | First-order high-pass filter design (continuous-time) (+1 more overload) |
| [`highpass_2nd`](inc/damp/filters/iir_design.hpp#L603) | function | Filters & signal conditioning | Second-order high-pass filter design (continuous-time) (+1 more overload) |
| [`highpass_sections`](inc/damp/filters/iir_design.hpp#L894) | function | Filters & signal conditioning | Nth-order Butterworth high-pass at cutoff fc as second-order sections, any order |
| [`highshelf`](inc/damp/filters/iir_design.hpp#L1092) | function | Filters & signal conditioning | High-shelf EQ filter: boost or cut everything above fc |
| [`hinfnorm`](inc/damp/matlab.hpp#L1835) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H∞ system norm [ninf, fpeak] = hinfnorm(sys, tol) |
| [`HinfNormResult`](inc/damp/analysis/norms.hpp#L125) | block | Frequency-domain analysis (host) | H∞ norm of a stable system and the frequency of its peak |
| [`holds_what_it_reads`](inc/damp/design/detail/shown_modes.hpp#L103) | function | Design-time synthesis (not PWM-rate) | Whether the discrete law law, reading z = S x, holds the plant x⁺ = A x + B u: every eigenvalue of the closed loop inside the unit circle, or of the loop on the modes z shows where the others are ones Hidden takes |
| [`HoldsLimits`](inc/damp/concepts.hpp#L119) | concept | Core, configuration & backend vocabulary | A law whose run-time limits are read with limits() and set with set_limits(lim) |
| [`holonomic_drive`](inc/damp/toolbox/io.hpp#L387) | function | Embedded helpers (controls-adjacent utilities) | Four-wheel holonomic drive mixer (mecanum / omni) |
| [`HolonomicOutput`](inc/damp/toolbox/io.hpp#L356) | block | Embedded helpers (controls-adjacent utilities) | Four-wheel actuator set (mecanum/holonomic drive output), X-config |
| [`hurwitz`](inc/damp/design/detail/pid_rules.hpp#L438) | function | Design-time synthesis (not PWM-rate) | Routh–Hurwitz: every root of c[0] sⁿ + … + c[n] in the open left half plane |
| [`HybridEventAction`](inc/damp/simulation/hybrid.hpp#L104) | block | Simulation / SIL harness (host) | Action applied when an event fires (after Exact advance to the event time) |
| [`HybridSimulationResult`](inc/damp/simulation/hybrid.hpp#L79) | block | Simulation / SIL harness (host) | Result of a piecewise-LTI hybrid simulation |
| [`hypot`](inc/damp/math/math.hpp#L75) | function | Scalar math, complex & frames | Euclidean distance hypot(x, y) = √(x² + y²), without overflow |
| [`Hysteresis`](inc/damp/toolbox/conditioning.hpp#L284) | block | Embedded helpers (controls-adjacent utilities) | Hysteresis comparator (Schmitt trigger): bool output with separate on/off thresholds to reject chatter |
| [`impedance`](inc/damp/analysis/frequency.hpp#L1090) | function | Frequency-domain analysis (host) | Compute impedance frequency response from a SISO impedance transfer function |
| [`impedance_from_admittance`](inc/damp/analysis/frequency.hpp#L1045) | function | Frequency-domain analysis (host) | Compute impedance frequency response from a SISO admittance system |
| [`ImpedanceResult`](inc/damp/analysis/frequency.hpp#L915) | block | Frequency-domain analysis (host) | Result of impedance frequency response evaluation |
| [`impulse`](inc/damp/analysis/time_response.hpp#L198) | function | Frequency-domain analysis (host) | Impulse response of a (MIMO) state-space system (+1 more overload) |
| [`impulse`](inc/damp/estimation/excitation/impulse.hpp#L84) | function | Observers & estimators | Build an impulse design: the pulse's width in whole samples at Ts |
| [`Impulse`](inc/damp/estimation/excitation/impulse.hpp#L112) | block | Observers & estimators | Rectangular impulse (finite-width Dirac stand-in) |
| [`ImpulseConfig`](inc/damp/estimation/excitation/impulse.hpp#L33) | block | Observers & estimators | Configuration for a one-shot rectangular impulse (Dirac stand-in) |
| [`impulseplot`](inc/damp/simulation/plot_plotly.hpp#L876) | function | Simulation / SIL harness (host) | Plot an impulse response, one trace per input/output pair |
| [`ImpulseResult`](inc/damp/estimation/excitation/impulse.hpp#L53) | block | Observers & estimators | Impulse design payload: the configuration, the samples the pulse lasts at Ts, and whether and why the design failed |
| [`ImuSample`](inc/damp/estimation/ins_mechanization.hpp#L125) | block | Observers & estimators | IMU sample in the body frame |
| [`infinity_norm`](inc/damp/matrix/functions.hpp#L39) | function | Linear algebra | Infinity norm ‖A‖∞: maximum absolute row sum |
| [`initial`](inc/damp/analysis/time_response.hpp#L246) | function | Frequency-domain analysis (host) | Initial-condition (free) response of a (MIMO) state-space system |
| [`InitialEstimate`](inc/damp/design/options.hpp#L121) | block | Design-time synthesis (not PWM-rate) | Starts a recursive estimator from the estimate given, one entry per state or parameter (+2 more overloads) |
| [`InnerTicks`](inc/damp/design/close_loop.hpp#L96) | block | Design-time synthesis (not PWM-rate) | Runs the outer loop once every so many ticks of the inner loop, as in `InnerTicks{10}` |
| [`InnovationDeadband`](inc/damp/estimation/dob.hpp#L83) | block | Observers & estimators | Makes a disturbance observer ignore an innovation smaller than the threshold |
| [`InputDelay`](inc/damp/systems/discretization.hpp#L582) | block | LTI systems (SS / TF / ZPK / discretize) | Models a delay of θ seconds between a command and the plant receiving it, in up to N delay states (0 ≤ θ ≤ N·Ts) (+1 more overload) |
| [`InputDisturbance`](inc/damp/design/disturbance.hpp#L122) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured load or actuator bias on each input, a random-walk state that adds to u (B_d = B, C_d = D) (+5 more overloads) |
| [`ins_aid_position`](inc/damp/estimation/ins_eskf.hpp#L398) | function | Observers & estimators | Predicted antenna / marker position with body lever-arm |
| [`ins_apply_correction`](inc/damp/estimation/ins_eskf.hpp#L384) | function | Observers & estimators | Inject filter correction into x and reset the error state |
| [`ins_error_jacobian`](inc/damp/estimation/ins_eskf.hpp#L277) | function | Observers & estimators | Discrete error-state transition for one IMU step, on its sparsity pattern |
| [`ins_eskf`](inc/damp/estimation/ins_eskf.hpp#L227) | function | Observers & estimators | Build Q_c / R / P0 for a 15-state INS ESKF from the IMU's noise densities |
| [`ins_heading`](inc/damp/estimation/ins_eskf.hpp#L416) | function | Observers & estimators | Horizontal heading [rad] of a body axis expressed in the nav frame |
| [`ins_inject`](inc/damp/estimation/ins_eskf.hpp#L320) | function | Observers & estimators | Inject δx into the nominal INS state (right-multiplicative q) |
| [`ins_predict`](inc/damp/estimation/ins_eskf.hpp#L361) | function | Observers & estimators | Mechanize nominal state and propagate the error covariance |
| [`ins_update_heading`](inc/damp/estimation/ins_eskf.hpp#L524) | function | Observers & estimators | Sparse dual-antenna / yaw heading update (scalar) |
| [`ins_update_orientation`](inc/damp/estimation/ins_eskf.hpp#L569) | function | Observers & estimators | Sparse orientation update from a measured body→nav quaternion |
| [`ins_update_pose`](inc/damp/estimation/ins_eskf.hpp#L598) | function | Observers & estimators | Generic pose alias: position then orientation (two sparse updates) |
| [`ins_update_pose_heading`](inc/damp/estimation/ins_eskf.hpp#L617) | function | Observers & estimators | Pose alias: position + dual-antenna heading (two sparse updates) |
| [`ins_update_position`](inc/damp/estimation/ins_eskf.hpp#L448) | function | Observers & estimators | Sparse position update: y = p + Rℓ |
| [`ins_update_velocity`](inc/damp/estimation/ins_eskf.hpp#L481) | function | Observers & estimators | Sparse velocity update: y = v at the IMU origin (no lever-arm) |
| [`ins_update_zupt`](inc/damp/estimation/ins_eskf.hpp#L501) | function | Observers & estimators | Zero-velocity update (ZUPT): velocity measurement of zero |
| [`InsNavigator`](inc/damp/estimation/ins_eskf.hpp#L658) | block | Observers & estimators | Runtime strapdown navigator: nominal InsState + 15-state ESKF (+2 more overloads) |
| [`InsNoise`](inc/damp/estimation/ins_eskf.hpp#L194) | block | Observers & estimators | The IMU noise, the aiding position's noise and the initial uncertainty of a 15-state INS ESKF (design::ins_eskf), each field named with its units |
| [`InsState`](inc/damp/estimation/ins_mechanization.hpp#L139) | block | Observers & estimators | Nominal strapdown navigation state (external to the ESKF error state) |
| [`instantaneous_power`](inc/damp/math/transforms.hpp#L497) | function | Scalar math, complex & frames | Instantaneous active and reactive power from dq quantities (+1 more overload) |
| [`InstantaneousPower`](inc/damp/math/transforms.hpp#L458) | block | Scalar math, complex & frames | Instantaneous active and reactive power |
| [`IntegralAction`](inc/damp/controllers/state_feedback_types.hpp#L453) | block | Runtime controllers | Adds integrators on y_ref − y, with their own cost and limits (+1 more overload) |
| [`IntegralDesign`](inc/damp/controllers/state_feedback_types.hpp#L509) | block | Runtime controllers | The integral action of a design: the integrated outputs, their maps of the state and the input, the per-sample step, and the maps the anti-windup moves the integrators through |
| [`IntegrationResult`](inc/damp/simulation/integrator.hpp#L62) | block | Simulation / SIL harness (host) | Result of an integration step |
| [`InteriorPointSolver`](inc/damp/controllers/qp_solvers.hpp#L657) | block | Runtime controllers | Solves a tick's QP by the interior-point method |
| [`InterpolatePosition`](inc/damp/encoder/tracker.hpp#L64) | block | Embedded helpers (controls-adjacent utilities) | Makes an encoder tracker's position() the loop's sub-count estimate, not the last reading extrapolated by the speed |
| [`Interpolation`](inc/damp/toolbox/lookup.hpp#L41) | enum | Embedded helpers (controls-adjacent utilities) | In-range interpolant for Lut1D (2-D stays bilinear; use SplineSurface for C¹ grids) |
| [`InvariantSet`](inc/damp/controllers/mpc_types.hpp#L283) | block | Runtime controllers | Ends the MPC's horizon with the DARE terminal cost and its terminal law's maximal invariant set as hard rows, in room for NT_max of them |
| [`InvariantSetResult`](inc/damp/design/invariant_set.hpp#L40) | block | Design-time synthesis (not PWM-rate) | Maximal positively invariant polytope G e ≤ h of x⁺ = A x |
| [`inverse`](inc/damp/matrix/solve.hpp#L500) | function | Linear algebra | Inverse A⁻¹ of a square matrix, by mat::solve(A, I) |
| [`inverse_clarke_transform`](inc/damp/math/transforms.hpp#L309) | function | Scalar math, complex & frames | Inverse Clarke transform (αβ → abc) |
| [`inverse_deadband`](inc/damp/toolbox/conditioning.hpp#L79) | function | Embedded helpers (controls-adjacent utilities) | Inverse dead zone: add an offset to overcome a physical dead zone (valve overlap, static friction, motor stiction), with independent negative/positive offsets (+1 more overload) |
| [`inverse_deadband_sine`](inc/damp/toolbox/conditioning.hpp#L162) | function | Embedded helpers (controls-adjacent utilities) | Sine-shaped inverse dead zone (full boost once \|x\|≥w) |
| [`inverse_deadband_soft`](inc/damp/toolbox/conditioning.hpp#L138) | function | Embedded helpers (controls-adjacent utilities) | Smooth inverse dead zone via soft-sign (tanh-like Coulomb boost) |
| [`inverse_lerp`](inc/damp/toolbox/scaling.hpp#L47) | function | Embedded helpers (controls-adjacent utilities) | Inverse of lerp: the fraction t such that `lerp(a, b, t) == x` |
| [`inverse_park_clarke_transform`](inc/damp/math/transforms.hpp#L424) | function | Scalar math, complex & frames | Fused inverse Park-Clarke transform (dq → abc) |
| [`inverse_park_transform`](inc/damp/math/transforms.hpp#L383) | function | Scalar math, complex & frames | Inverse Park transform (dq → αβ) |
| [`inverse_symmetrical_components`](inc/damp/math/transforms.hpp#L572) | function | Scalar math, complex & frames | Inverse symmetrical-component transform (012 → abc) |
| [`iq_from_torque`](inc/damp/motor/spm.hpp#L71) | function | Motor control pack (if present) | i_q = T_e / Kₜ for id = 0 |
| [`is_constant_evaluated`](inc/damp/backend.hpp#L157) | function | Core, configuration & backend vocabulary | True during constant evaluation; the builtin needs no header |
| [`is_controllable`](inc/damp/design/stability.hpp#L477) | function | Design-time synthesis (not PWM-rate) | Check if a system is controllable |
| [`is_fault`](inc/damp/toolbox/conditioning.hpp#L334) | function | Embedded helpers (controls-adjacent utilities) | True for a wire fault (FaultLow/FaultHigh) — i.e. not a real reading at all |
| [`is_matrix_element`](inc/damp/matrix/matrix_traits.hpp#L39) | block | Linear algebra | True if T may be a Matrix element type |
| [`is_observable`](inc/damp/design/stability.hpp#L491) | function | Design-time synthesis (not PWM-rate) | Check if a system is observable |
| [`is_stabilizable`](inc/damp/design/stability.hpp#L514) | function | Design-time synthesis (not PWM-rate) | Check if (A, B) of sys is a stabilizable pair, in the domain of sys |
| [`is_stable`](inc/damp/design/stability.hpp#L535) | function | Design-time synthesis (not PWM-rate) | Stability of a state-space model, in the domain of sys |
| [`is_symmetric_or_hermitian`](inc/damp/matrix/decomposition.hpp#L126) | function | Linear algebra | True if A equals its transpose (real) or conjugate transpose (complex) |
| [`is_usable`](inc/damp/toolbox/conditioning.hpp#L508) | function | Embedded helpers (controls-adjacent utilities) | True when a channel reading may still be used (in-span or saturated) |
| [`is_valid`](inc/damp/toolbox/conditioning.hpp#L329) | function | Embedded helpers (controls-adjacent utilities) | True only for the in-span status |
| [`isfinite`](inc/damp/math/math.hpp#L552) | function | Scalar math, complex & frames | Finiteness test — false for NaN and ±∞ |
| [`iso_c_drive`](inc/damp/toolbox/io.hpp#L305) | function | Embedded helpers (controls-adjacent utilities) | ISO-C (single-stick, coordinated / curvature) drive |
| [`isstable`](inc/damp/matlab.hpp#L1666) | function | MATLAB®-style aliases (host) | Stability predicate for a state-space model (+1 more overload) |
| [`JacobianStep`](inc/damp/design/linearization.hpp#L66) | block | Design-time synthesis (not PWM-rate) | Sets the relative step of the central-difference Jacobians of a linearization or a trim, hᵢ = ε·max(\|pᵢ\|, 1) |
| [`Jet`](inc/damp/trajectory/trajectory_types.hpp#L98) | block | Trajectory value types | Truncated jet of a scalar motion sample: d[k] = s⁽ᵏ⁾ |
| [`JordanBlock`](inc/damp/design/poles.hpp#L86) | block | Design-time synthesis (not PWM-rate) | Gives a closed-loop pole and the length of the Jordan chain placed at it (+1 more overload) |
| [`JordanObjective`](inc/damp/design/poles.hpp#L103) | enum | Design-time synthesis (not PWM-rate) | What a placement with several inputs spends its free eigenvectors on (JordanPoles) |
| [`JordanPoles`](inc/damp/design/poles.hpp#L143) | block | Design-time synthesis (not PWM-rate) | Places the closed loop's poles with a chosen Jordan structure, and spends the freedom of several inputs on a chosen objective (+1 more overload) |
| [`joseph_ap_entry`](inc/damp/estimation/joseph.hpp#L42) | function | Observers & estimators | Entry (i, l) of A P with A = I − K H: P(i, l) − Σₘ K(i, m) (H P)(m, l) |
| [`joseph_ap_read_columns`](inc/damp/estimation/joseph.hpp#L52) | function | Observers & estimators | Row i of A P past its diagonal, in the columns H reads (the I-th of them each): the only ones the result reads there |
| [`joseph_gain`](inc/damp/estimation/joseph.hpp#L66) | function | Observers & estimators | K = (S⁻¹ H P)ᵀ from S and H P by Cholesky on its pivots' reciprocals, into `K`: false if S is not positive definite, K then unchanged |
| [`joseph_row_residual`](inc/damp/estimation/joseph.hpp#L82) | function | Observers & estimators | d(m) = (K R)(i, m) − row m of H times row i of A P, for each reading M |
| [`joseph_update`](inc/damp/estimation/joseph.hpp#L112) | function | Observers & estimators | P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ with K = P Hᵀ S⁻¹ and S = H P Hᵀ + R, for an H whose zeros and ones are known at compile time (+1 more overload) |
| [`kalman`](inc/damp/estimation/kalman.hpp#L901) | function | Observers & estimators | Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R (+1 more overload) |
| [`KalmanFilter`](inc/damp/estimation/kalman_filter.hpp#L640) | block | Observers & estimators | The recursive Kalman filter: the covariance propagates each tick as its triangular factor, and the gain is formed from it (+4 more overloads) |
| [`KalmanNoise`](inc/damp/estimation/kalman_filter.hpp#L222) | block | Observers & estimators | Gives the estimator's process-noise covariance Q (a density on a continuous plant) and each reading's noise variance R, never a density and never scaled by Ts (+4 more overloads) |
| [`kalmd`](inc/damp/matlab.hpp#L1135) | function | MATLAB®-style aliases (host) | Discrete Kalman estimator for a continuous plant and continuous noise (MATLAB®'s kalmd) |
| [`lag`](inc/damp/controllers/lead_lag.hpp#L341) | function | Design-time synthesis (not PWM-rate) | Designs a lag section that raises the DC gain below a crossover, deployed at Ts |
| [`lag_section`](inc/damp/design/detail/lead_lag_rules.hpp#L65) | function | Design-time synthesis (not PWM-rate) | The lag section that raises the DC gain by dc_gain_boost, a factor margin_factor below wc |
| [`LagSpec`](inc/damp/controllers/lead_lag.hpp#L121) | block | Runtime controllers | Sets a lag by the DC gain it adds and how far below the crossover it sits |
| [`Latch`](inc/damp/toolbox/logic.hpp#L65) | block | Embedded helpers (controls-adjacent utilities) | Set/reset latch. @tparam SetDominant which input wins when both are asserted (default: set-dominant, e.g. a trip overriding a clear) |
| [`Law`](inc/damp/controllers/law.hpp#L153) | block | Runtime controllers | The runtime a design result deploys as, named by the result: `Law<kRes, float> law;` (+3 more overloads) |
| [`LDLT`](inc/damp/matrix/decomposition.hpp#L329) | block | Linear algebra | LDLᴴ factors with symmetric pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal with 1×1 and 2×2 blocks |
| [`ldlt`](inc/damp/matrix/decomposition.hpp#L643) | function | Linear algebra | Symmetric indefinite LDLᴴ with rook pivoting: P·A·Pᵀ = L·D·Lᴴ, D block diagonal (1×1 and 2×2) |
| [`ldlt_solve`](inc/damp/matrix/solve.hpp#L336) | function | Linear algebra | Solve AX = B via pivoted LDLᴴ (P·A·Pᵀ = L·D·Lᴴ, symmetric indefinite) |
| [`lead`](inc/damp/controllers/lead_lag.hpp#L305) | function | Design-time synthesis (not PWM-rate) | Designs a lead section that adds phase at a crossover, deployed at Ts |
| [`lead_lag`](inc/damp/controllers/lead_lag.hpp#L399) | function | Design-time synthesis (not PWM-rate) | Designs a lead and a lag in series at one crossover, deployed at Ts |
| [`lead_lag_coefficients`](inc/damp/controllers/detail/lead_lag_stage.hpp#L43) | function | Design-time synthesis (not PWM-rate) | Tustin coefficients of C(s) = K(s + z)/(s + p) at the period Ts |
| [`lead_lag_direct`](inc/damp/controllers/lead_lag.hpp#L429) | function | Design-time synthesis (not PWM-rate) | Builds a section from the zero, pole and gain you already have, deployed at Ts |
| [`lead_lag_gain_set`](inc/damp/controllers/detail/lead_lag_stage.hpp#L138) | function | Design-time synthesis (not PWM-rate) | The gain set of the sections g (each with a K, z and p) at the period Ts, or nullopt when Ts is not finite and positive, a K is not finite, a z or p is not finite and positive, or a coefficient overflows |
| [`lead_lag_section_ok`](inc/damp/controllers/detail/lead_lag_stage.hpp#L54) | function | Design-time synthesis (not PWM-rate) | Whether a section K(s + z)/(s + p) is in its domain: K finite, z and p finite and positive |
| [`lead_section`](inc/damp/design/detail/lead_lag_rules.hpp#L43) | function | Design-time synthesis (not PWM-rate) | The lead section with its maximum phase advance phi_max [rad] at wc [rad/s] and unit gain there |
| [`LeadLagCoefficients`](inc/damp/controllers/detail/lead_lag_stage.hpp#L24) | block | Runtime controllers | The coefficients of a first-order section u[n] = b₀e[n] + b₁e[n−1] − a₁u[n−1] |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L698) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar and sections |
| [`LeadLagController`](inc/damp/controllers/lead_lag.hpp#L478) | block | Runtime controllers | Discrete lead-lag compensator: NS first-order sections in series, each K(s + z)/(s + p) by Tustin at the design's T_s, the gains and limits settable at run time |
| [`LeadLagGains`](inc/damp/controllers/lead_lag.hpp#L82) | block | Runtime controllers | Gives one section of a lead-lag law its gain, zero and pole, C(s) = K(s + z)/(s + p) |
| [`LeadLagGainSet`](inc/damp/controllers/detail/lead_lag_stage.hpp#L125) | block | Runtime controllers | A LeadLagController's sections, its fixed sample period and the coefficients at it: the members a LeadLagController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantLeadLagGains) |
| [`LeadLagLimits`](inc/damp/controllers/lead_lag.hpp#L145) | block | Runtime controllers | The limits of a lead-lag law: on its output and on the output's move |
| [`LeadLagResult`](inc/damp/controllers/lead_lag.hpp#L171) | block | Design-time synthesis (not PWM-rate) | A lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and T_s |
| [`LeadLagSection`](inc/damp/controllers/detail/lead_lag_stage.hpp#L112) | block | Runtime controllers | One section of a lead-lag law, K(s + z)/(s + p), and its Tustin coefficients at the law's T_s |
| [`LeadLagSpec`](inc/damp/controllers/lead_lag.hpp#L129) | block | Runtime controllers | Sets a lead and a lag at the same crossover |
| [`LeadLagStage`](inc/damp/controllers/detail/lead_lag_stage.hpp#L68) | block | Runtime controllers | The memory of a first-order section of LeadLagController, run on its coefficients: u[n] = b₀e[n] + b₁e[n−1] − a₁u[n−1] |
| [`LeadSpec`](inc/damp/controllers/lead_lag.hpp#L114) | block | Runtime controllers | Sets a lead by the phase it adds and where it adds it |
| [`lerp`](inc/damp/toolbox/scaling.hpp#L34) | function | Embedded helpers (controls-adjacent utilities) | Linear interpolation between a and b by fraction t |
| [`lft`](inc/damp/systems/state_space.hpp#L558) | function | LTI systems (SS / TF / ZPK / discretize) | Lower linear fractional transformation: K closes the loop from P's last outputs to its last inputs |
| [`LIMIT`](inc/damp/toolbox/iec61131.hpp#L590) | function | Embedded helpers (controls-adjacent utilities) | LIMIT (IEC 61131-3 selection function): clamp in to [mn, mx] |
| [`LimitCycle`](inc/damp/estimation/relay_autotune.hpp#L146) | block | Observers & estimators | Sets the half-periods a relay test discards and averages, and the spread at which it calls the cycle settled |
| [`linear_modulation_voltage`](inc/damp/motor/modulation.hpp#L125) | function | Motor control pack (if present) | Peak phase voltage at the linear SVPWM hexagon limit |
| [`linear_screw`](inc/damp/toolbox/actuator.hpp#L169) | function | Embedded helpers (controls-adjacent utilities) | Build a ServoAxis for a linear axis driven by a leadscrew/belt |
| [`LinearizationResult`](inc/damp/design/linearization.hpp#L384) | block | Design-time synthesis (not PWM-rate) | Result of nonlinear operating-point linearization |
| [`linearize`](inc/damp/design/linearization.hpp#L670) | function | Design-time synthesis (not PWM-rate) | Linearizes a Dynamics and Measurement model about an operating point (+1 more overload) |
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
| [`loop_shape`](inc/damp/design/detail/pid_rules.hpp#L631) | function | Design-time synthesis (not PWM-rate) | The loop-shaping law on a continuous SISO plant: the crossover and phase margin of spec, certified |
| [`loop_shape_sampled`](inc/damp/design/detail/pid_rules.hpp#L660) | function | Design-time synthesis (not PWM-rate) | The loop-shaping law on a discrete SISO plant: loop_shape with the sampled law, at the plant's period |
| [`loop_shape_ultimate`](inc/damp/design/detail/pid_rules.hpp#L702) | function | Design-time synthesis (not PWM-rate) | The loop-shaping law at a relay test's ultimate point: P(jω_u) = −1/K_u at ω_u = 2π/T_u |
| [`LoopDiskMarginResult`](inc/damp/analysis/disk_margin.hpp#L55) | block | Frequency-domain analysis (host) | Loop-at-a-time disk margins of a square MIMO loop: one SISO disk margin per channel |
| [`LoopResponseResult`](inc/damp/analysis/frequency.hpp#L420) | block | Frequency-domain analysis (host) | Open-loop and closed-loop frequency response package |
| [`LoopShape`](inc/damp/design/pid_design.hpp#L193) | block | Design-time synthesis (not PWM-rate) | Shapes the loop C·P to cross the unit circle at ωc with the phase margin given |
| [`LoopSpec`](inc/damp/design/detail/pid_rules.hpp#L186) | block | Design-time synthesis (not PWM-rate) | What a LoopShape asks of the loop, with the options it reads: the derivative filter and the setpoint weights |
| [`LoopSummary`](inc/damp/analysis/frequency.hpp#L453) | block | Frequency-domain analysis (host) | Compact loop summary metrics for quick stability/robustness checks |
| [`LowerTriangle`](inc/damp/matrix/views.hpp#L164) | block | Linear algebra | Lower triangular view of a square matrix |
| [`lowpass`](inc/damp/filters/iir_design.hpp#L942) | function | Filters & signal conditioning | Nth-order Butterworth low-pass filter design (continuous-time) (+1 more overload) |
| [`LowPass`](inc/damp/filters/lowpass.hpp#L154) | block | Filters & signal conditioning | Nth-order low-pass filter (direct form I) (+1 more overload) |
| [`lowpass_1st`](inc/damp/filters/iir_design.hpp#L391) | function | Filters & signal conditioning | First-order low-pass filter design (continuous-time) (+1 more overload) |
| [`lowpass_2nd`](inc/damp/filters/iir_design.hpp#L513) | function | Filters & signal conditioning | Second-order low-pass filter design (continuous-time) (+1 more overload) |
| [`lowpass_sections`](inc/damp/filters/iir_design.hpp#L857) | function | Filters & signal conditioning | Nth-order Butterworth low-pass at cutoff fc as second-order sections, any order |
| [`LowPassResult`](inc/damp/filters/lowpass.hpp#L57) | block | Filters & signal conditioning | Direct-form coefficients of an Nth-order low-pass, with success / status |
| [`lowshelf`](inc/damp/filters/iir_design.hpp#L1054) | function | Filters & signal conditioning | Low-shelf EQ filter: boost or cut everything below fc |
| [`lqg`](inc/damp/matlab.hpp#L1255) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian regulator design |
| [`lqgreg`](inc/damp/matlab.hpp#L1283) | function | MATLAB®-style aliases (host) | Combine separate Kalman filter and LQR designs into an LQG controller (+1 more overload) |
| [`lqgtrack`](inc/damp/matlab.hpp#L1332) | function | MATLAB®-style aliases (host) | Linear-Quadratic-Gaussian design with integral action for tracking (+2 more overloads) |
| [`lqi`](inc/damp/matlab.hpp#L1215) | function | MATLAB®-style aliases (host) | Linear-Quadratic Integral design for tracking (+2 more overloads) |
| [`lqr`](inc/damp/matlab.hpp#L1039) | function | MATLAB®-style aliases (host) | Continuous-time LQR design (MATLAB®'s lqr) |
| [`LQRCost`](inc/damp/design/lqr_cost.hpp#L46) | block | Design-time synthesis (not PWM-rate) | Weighs what an LQ design penalizes and by how much, ∫ xᵀQx + uᵀRu + 2xᵀNu (+14 more overloads) |
| [`lqrd`](inc/damp/matlab.hpp#L1074) | function | MATLAB®-style aliases (host) | Sampled-data LQR from a continuous plant: ZOH dynamics + Van Loan cost (MATLAB®'s lqrd) (+1 more overload) |
| [`LQRResult`](inc/damp/design/riccati.hpp#L1595) | block | Design-time synthesis (not PWM-rate) | The bare LQR gain [K, S, e]: what matlab::lqr, dlqr and lqry return |
| [`lqry`](inc/damp/matlab.hpp#L1161) | function | MATLAB®-style aliases (host) | Output-weighted continuous LQR (state cost Q = Cᵀ Q_y C) (+1 more overload) |
| [`lsim`](inc/damp/analysis/time_response.hpp#L284) | function | Frequency-domain analysis (host) | Forced time response of a (MIMO) state-space system to an input signal (+1 more overload) |
| [`lsiminfo`](inc/damp/matlab.hpp#L1510) | function | MATLAB®-style aliases (host) | Transient characteristics of a signal: analysis::response_info |
| [`lsimplot`](inc/damp/simulation/plot_plotly.hpp#L892) | function | Simulation / SIL harness (host) | Plot a forced (lsim) simulation, one trace per output |
| [`LsimResult`](inc/damp/analysis/time_response.hpp#L66) | block | Frequency-domain analysis (host) | Result of a single-trajectory simulation: time, output, and state history |
| [`lu_decomposition`](inc/damp/matrix/decomposition.hpp#L698) | function | Linear algebra | LU decomposition with partial pivoting |
| [`lu_solve`](inc/damp/matrix/solve.hpp#L442) | function | Linear algebra | Solve AX = B via LU with partial pivoting |
| [`LuGre`](inc/damp/systems/friction.hpp#L149) | block | LTI systems (SS / TF / ZPK / discretize) | LuGre dynamic friction model |
| [`Lut1D`](inc/damp/toolbox/lookup.hpp#L108) | block | Embedded helpers (controls-adjacent utilities) | 1-D interpolating lookup table over monotonic breakpoints |
| [`Lut2D`](inc/damp/toolbox/lookup.hpp#L200) | block | Embedded helpers (controls-adjacent utilities) | 2-D bilinear interpolating lookup table over a regular grid |
| [`Lut3D`](inc/damp/toolbox/lookup.hpp#L274) | block | Embedded helpers (controls-adjacent utilities) | 3-D trilinear interpolating lookup table over a regular grid |
| [`lut_segment`](inc/damp/toolbox/lookup.hpp#L62) | function | Embedded helpers (controls-adjacent utilities) | Index of the interpolation segment containing x |
| [`lyap`](inc/damp/design/lyapunov.hpp#L452) | function | Design-time synthesis (not PWM-rate) | Solve the continuous-time Lyapunov equation A X + X Aᵀ + Q = 0 |
| [`lyap`](inc/damp/matlab.hpp#L1723) | function | MATLAB®-style aliases (host) | MATLAB® alias for the continuous Lyapunov solve AX+XAᵀ+Q=0 |
| [`lyapchol`](inc/damp/matlab.hpp#L1743) | function | MATLAB®-style aliases (host) | MATLAB® alias for the Cholesky factor of the continuous Lyapunov solution (X = RᵀR) |
| [`lyapunov_cholesky`](inc/damp/design/lyapunov.hpp#L500) | function | Design-time synthesis (not PWM-rate) | Cholesky factor of the continuous Lyapunov solution: A X + X Aᵀ + B Bᵀ = 0, X = RᵀR |
| [`madgwick`](inc/damp/estimation/sensor_fusion.hpp#L238) | function | Observers & estimators | Madgwick's β you have, checked: `design::madgwick({.beta = 0.1})` (+1 more overload) |
| [`MadgwickFilter`](inc/damp/estimation/sensor_fusion.hpp#L699) | block | Observers & estimators | Madgwick gradient-descent AHRS filter (+1 more overload) |
| [`MadgwickGains`](inc/damp/estimation/sensor_fusion.hpp#L196) | block | Observers & estimators | A Madgwick filter's gain β you have: `design::madgwick({.beta = 0.1})` |
| [`MadgwickResult`](inc/damp/estimation/sensor_fusion.hpp#L214) | block | Observers & estimators | A Madgwick filter's design: its β, and whether and why it failed |
| [`MadgwickSpec`](inc/damp/estimation/sensor_fusion.hpp#L185) | block | Observers & estimators | A Madgwick filter from its gyroscope's error: β = √(3/4)·ω̃_β |
| [`mag2db`](inc/damp/math/math.hpp#L602) | function | Scalar math, complex & frames | Magnitude to decibels, 20·log10(mag) |
| [`mahony`](inc/damp/estimation/sensor_fusion.hpp#L319) | function | Observers & estimators | Check a Mahony filter's gains: `design::mahony({.Kp = 1.0, .Ki = 0.1})` |
| [`MahonyFilter`](inc/damp/estimation/sensor_fusion.hpp#L838) | block | Observers & estimators | Mahony nonlinear complementary filter with PI correction (+1 more overload) |
| [`MahonyGains`](inc/damp/estimation/sensor_fusion.hpp#L272) | block | Observers & estimators | A Mahony filter's PI gains on the orientation error: `design::mahony({.Kp = 1.0, .Ki = 0.1})` |
| [`MahonyResult`](inc/damp/estimation/sensor_fusion.hpp#L291) | block | Observers & estimators | A Mahony filter's design: its Kp and Ki, and whether and why it failed |
| [`make1DOF`](inc/damp/matlab.hpp#L357) | function | MATLAB®-style aliases (host) | Force 1-DOF setpoint weights on a PID design result (b=c=1) |
| [`make2DOF`](inc/damp/matlab.hpp#L373) | function | MATLAB®-style aliases (host) | Apply 2-DOF setpoint weights on a PID design result |
| [`margin`](inc/damp/matlab.hpp#L1577) | function | MATLAB®-style aliases (host) | Gain and phase margins of a SISO loop over a frequency grid |
| [`MarginResult`](inc/damp/matlab.hpp#L1556) | block | MATLAB®-style aliases (host) | Gain/phase margins and their crossover frequencies |
| [`margins_from_frf`](inc/damp/estimation/frequency_response.hpp#L804) | function | Observers & estimators | Gain / phase margins from a fixed on-target FRF table |
| [`Matrix`](inc/damp/matrix/core.hpp#L479) | block | Linear algebra | Fixed-size, stack-allocated matrix for linear algebra operations (+1 more overload) |
| [`MatrixLike`](inc/damp/matrix/matrix_traits.hpp#L95) | concept | Linear algebra | Concept for any type that provides 2D matrix-like element access |
| [`MatrixLikeOf`](inc/damp/matrix/matrix_traits.hpp#L105) | concept | Linear algebra | Concept for a MatrixLike type with specific dimensions |
| [`max`](inc/damp/backend.hpp#L346) | function | Core, configuration & backend vocabulary | The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`max_iq`](inc/damp/motor/spm.hpp#L113) | function | Motor control pack (if present) | Max positive i_q for an SPM (i_d = 0) at electrical speed |
| [`max_torque_at_speed`](inc/damp/motor/spm.hpp#L169) | function | Motor control pack (if present) | SPM max-torque point at a mechanical speed (i_d = 0 only) |
| [`maximal_invariant_set`](inc/damp/design/invariant_set.hpp#L253) | function | Design-time synthesis (not PWM-rate) | Maximal positively invariant set of x⁺ = A x under G₀ x ≤ h₀ |
| [`MeasuredDisturbance`](inc/damp/design/disturbance.hpp#L409) | block | Design-time synthesis (not PWM-rate) | Feeds forward an input you measure but don't command, such as a load torque, a feed rate or the ambient temperature, read each tick (+2 more overloads) |
| [`MeasuredOutputs`](inc/damp/design/close_loop.hpp#L74) | block | Design-time synthesis (not PWM-rate) | Names the plant outputs that the outer law reads, as in `MeasuredOutputs{1}` (+2 more overloads) |
| [`Measurement`](inc/damp/concepts.hpp#L322) | concept | Core, configuration & backend vocabulary | Nonlinear measurement y = h(x, u): a callable returning y as a ColVec<NY, T> |
| [`MeasurementJacobian`](inc/damp/concepts.hpp#L335) | block | Core, configuration & backend vocabulary | Analytic Jacobians of a Measurement model at (x, u), returned by its jacobian(x, u) |
| [`mechanize_step`](inc/damp/estimation/ins_mechanization.hpp#L210) | function | Observers & estimators | One dead-reckoning step from a raw IMU sample (subtracts the state's biases) |
| [`mechanize_step_from_corrected`](inc/damp/estimation/ins_mechanization.hpp#L175) | function | Observers & estimators | One dead-reckoning step from an IMU sample (strapdown mechanization) |
| [`MedianFilter`](inc/damp/filters/median.hpp#L36) | block | Filters & signal conditioning | Sliding-window median filter — nonlinear spike/outlier rejection |
| [`mhe`](inc/damp/estimation/mhe.hpp#L1335) | function | Observers & estimators | Designs the moving-horizon estimator on a discrete plant, a window QP over the last NH + 1 states with Q per step (+1 more overload) |
| [`MHE`](inc/damp/estimation/mhe.hpp#L1498) | block | Observers & estimators | Runtime moving-horizon estimator (fixed per-tick iteration budget) (+2 more overloads) |
| [`MHELimits`](inc/damp/estimation/mhe.hpp#L357) | block | Observers & estimators | The limits an MHE takes at run time: the bounds on the states its design's StateLimits lists, in physical units and in the order of StateLimits::states, and with a disturbance model the bounds on the disturbance estimate d̂, in d's units. One left out is unbounded, and a field the estimator does not have is empty |
| [`MHEResult`](inc/damp/estimation/mhe.hpp#L412) | block | Observers & estimators | Window QP data produced by mhe(), consumed by damp::MHE |
| [`middlebrook`](inc/damp/analysis/frequency.hpp#L1133) | function | Frequency-domain analysis (host) | Middlebrook stability analysis of a cascaded source and load from their impedances |
| [`MiddlebrookResult`](inc/damp/analysis/frequency.hpp#L939) | block | Frequency-domain analysis (host) | Result of Middlebrook minor loop gain analysis |
| [`min`](inc/damp/backend.hpp#L340) | function | Core, configuration & backend vocabulary | The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math (+1 more overload) |
| [`MinimalRealizationResult`](inc/damp/design/minreal.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Minimal realization result |
| [`minmax`](inc/damp/backend.hpp#L452) | function | Core, configuration & backend vocabulary | Ordered {min, max} pair returned by value (+1 more overload) |
| [`minreal`](inc/damp/design/minreal.hpp#L305) | function | Design-time synthesis (not PWM-rate) | Minimal realization — cancel uncontrollable and unobservable modes |
| [`minreal`](inc/damp/matlab.hpp#L387) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::minreal, with its default tolerance √ε |
| [`minreal_zpk`](inc/damp/systems/zpk.hpp#L809) | function | LTI systems (SS / TF / ZPK / discretize) | Cancel matching pole-zero pairs on a ZPK model |
| [`mix`](inc/damp/systems/state_space.hpp#L806) | function | LTI systems (SS / TF / ZPK / discretize) | Fold plant outputs into one input: v = g u + Σ kᵢ yᵢ (+1 more overload) |
| [`mix_outputs`](inc/damp/systems/state_space.hpp#L883) | function | LTI systems (SS / TF / ZPK / discretize) | Linear combination of outputs: y = Σ αⱼ yⱼ |
| [`modal_form`](inc/damp/systems/realization.hpp#L291) | function | LTI systems (SS / TF / ZPK / discretize) | Real modal canonical form: A block diagonal, one block per mode |
| [`ModeExtractorConfig`](inc/damp/estimation/frequency_response.hpp#L461) | block | Observers & estimators | Configuration for FRF peak / valley extraction |
| [`ModeExtractorResult`](inc/damp/estimation/frequency_response.hpp#L478) | block | Observers & estimators | Result of reducing an FRF table to at most MaxModes peaks (resonances) |
| [`ModelReductionMethod`](inc/damp/design/model_reduction.hpp#L63) | enum | Design-time synthesis (not PWM-rate) | How balanced_reduction and eliminate_states eliminate states |
| [`modred`](inc/damp/matlab.hpp#L428) | function | MATLAB®-style aliases (host) | MATLAB® short alias for design::eliminate_states (0-based indices) |
| [`modulation_duty_cycles`](inc/damp/motor/modulation.hpp#L404) | function | Motor control pack (if present) | Carrier-based VSI duty cycles from an αβ voltage command |
| [`modulation_index`](inc/damp/motor/modulation.hpp#L163) | function | Motor control pack (if present) | Modulation index relative to the linear SVPWM circle |
| [`modulation_zero_sequence`](inc/damp/motor/modulation.hpp#L328) | function | Motor control pack (if present) | Zero-sequence for any PwmScheme |
| [`Modulator`](inc/damp/motor/modulation.hpp#L501) | block | Motor control pack (if present) | Thin scheme-holding wrapper for FOC / deploy paths |
| [`motor_constant`](inc/damp/motor/spm.hpp#L63) | function | Motor control pack (if present) | Motor constant Kₘ = Kₜ / √R [Nm/√W] |
| [`MovingAverage`](inc/damp/filters/moving_average.hpp#L71) | block | Filters & signal conditioning | Moving-average (boxcar) filter — also a DC-preserving harmonic-notch comb |
| [`mpc`](inc/damp/controllers/mpc.hpp#L491) | function | Design-time synthesis (not PWM-rate) | Designs a constrained linear MPC on a discrete plant, its QP the condensed Δu QP and its weights per prediction step (+1 more overload) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L892) | function | Design-time synthesis (not PWM-rate) | MPC law{res}: every size of design::mpc's result, its scalar and its filter: on the measured state, or through its filter's FixedGainObserver (on [x; d] with a disturbance model); with a MeasuredDisturbance the QP and the target have NDQ = ND̂ + ND disturbance channels (+1 more overload) |
| [`MPC`](inc/damp/controllers/mpc.hpp#L788) | block | Runtime controllers | Constrained linear MPC (design::mpc): on the measured state, or on the outputs through a filter (a Kalman gain, placed or given), offset-free when it estimates a disturbance |
| [`MPCArtifacts`](inc/damp/controllers/mpc_types.hpp#L375) | block | Runtime controllers | Condensed-QP data produced by mpc() (MPCResult::mpc), consumed by damp::MPC |
| [`MPCCost`](inc/damp/controllers/mpc_types.hpp#L119) | block | Runtime controllers | Weighs an MPC's output error, each move and the input's distance from its target, and prices the soft limits' slack |
| [`MPCHorizonSuggestion`](inc/damp/controllers/mpc.hpp#L566) | block | Runtime controllers | Advisory NP/NC horizon values from suggest_mpc_horizon() |
| [`MPCLimits`](inc/damp/controllers/mpc_types.hpp#L312) | block | Runtime controllers | The limits an MPC takes at run time (MATLAB®'s online constraints): u, Δu, the outputs its design's OutputLimits lists, the states its StateLimits lists and the disturbance estimate d̂, in physical units. A field left out is unbounded, and one the law does not have is empty |
| [`MPCResult`](inc/damp/controllers/mpc_types.hpp#L644) | block | Design-time synthesis (not PWM-rate) | An MPC design: the condensed QP, the estimator when there is one, the steady-state target the runtime poses the QP about, and the limits the law starts with; consumed by damp::MPC |
| [`mstogi`](inc/damp/filters/sogi.hpp#L177) | function | Filters & signal conditioning | Mixed Second/Third-Order Generalized Integrator (MSTOGI) (+1 more overload) |
| [`MSTOGI`](inc/damp/filters/sogi.hpp#L385) | block | Filters & signal conditioning | Runtime MSTOGI with exact resonator and forward-Euler washout |
| [`multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L138) | function | Observers & estimators | Build a multi-sine design payload from a configuration |
| [`MultiSine`](inc/damp/estimation/excitation/multi_sine.hpp#L213) | block | Observers & estimators | Sum-of-tones multi-sine runtime generator (+1 more overload) |
| [`MultiSineConfig`](inc/damp/estimation/excitation/multi_sine.hpp#L58) | block | Observers & estimators | Configuration for fixed-component multi-sine excitation |
| [`MultiSineResult`](inc/damp/estimation/excitation/multi_sine.hpp#L106) | block | Observers & estimators | Multi-sine design payload |
| [`MultiTurn`](inc/damp/math/turns.hpp#L180) | block | Scalar math, complex & frames | An angle over many turns as an int64 count of 2⁻³² turn: exact over ±2³¹ turns |
| [`MUX`](inc/damp/toolbox/iec61131.hpp#L609) | function | Embedded helpers (controls-adjacent utilities) | MUX (IEC 61131-3 multiplexer): select input k of N (0-based) |
| [`NavFrame`](inc/damp/estimation/ins_mechanization.hpp#L77) | enum | Observers & estimators | Local-level navigation frame for strapdown mechanization |
| [`nearbyint`](inc/damp/math/math.hpp#L422) | function | Scalar math, complex & frames | Round to nearest integer; ties to even (IEEE default / `FE_TONEAREST`) |
| [`nearest_samples`](inc/damp/systems/detail/delay_split.hpp#L66) | function | LTI systems (SS / TF / ZPK / discretize) | A time of seconds as the nearest whole number of periods of sampling_time, a half period rounded up |
| [`ned_from_enu`](inc/damp/estimation/ins_mechanization.hpp#L106) | function | Observers & estimators | Map an ENU vector into NED (axis permute) |
| [`negative_sequence_ab`](inc/damp/filters/pll.hpp#L845) | function | Filters & signal conditioning | Instantaneous negative-sequence αβ from a quadrature signal pair |
| [`nichols`](inc/damp/analysis/frequency.hpp#L723) | function | Frequency-domain analysis (host) | Build Nichols points from existing Bode data (+2 more overloads) |
| [`nicholsplot`](inc/damp/simulation/plot_plotly.hpp#L1085) | function | Simulation / SIL harness (host) | Plot a Nichols chart (open-loop phase vs magnitude) with M-circle grid |
| [`NicholsPoint`](inc/damp/analysis/frequency.hpp#L694) | block | Frequency-domain analysis (host) | Single-point Nichols chart sample (open-loop phase vs magnitude) |
| [`NicholsResult`](inc/damp/analysis/frequency.hpp#L706) | block | Frequency-domain analysis (host) | Nichols chart locus across a frequency sweep |
| [`NlmsFilter`](inc/damp/filters/fir.hpp#L637) | block | Filters & signal conditioning | Normalized LMS adaptive FIR filter |
| [`NlmsSpec`](inc/damp/filters/fir.hpp#L606) | block | Filters & signal conditioning | Sets a normalized LMS filter: how many weights it learns and how fast |
| [`NoEstimator`](inc/damp/controllers/state_feedback_types.hpp#L47) | block | Runtime controllers | The estimator of a law that measures its state: none, an empty type, so a `[[no_unique_address]]` member of it takes no storage |
| [`noisy`](inc/damp/simulation/noise.hpp#L155) | function | Simulation / SIL harness (host) | An output map read with Gaussian noise of standard deviation sigma per reading |
| [`NoisyOutput`](inc/damp/simulation/noise.hpp#L105) | block | Simulation / SIL harness (host) | An output map whose readings carry Gaussian noise: what noisy returns |
| [`nonfinite_carries`](inc/damp/estimation/detail/estimate.hpp#L279) | function | Observers & estimators | nonfinite_carry of entries I of v, or-ed: the top bit set where one is NaN or ±Inf |
| [`nonfinite_carry`](inc/damp/estimation/detail/estimate.hpp#L269) | function | Observers & estimators | The bits of x that carry into its top bit where x is NaN or ±Inf: its exponent, plus one exponent step (opaque, as isfinite's) |
| [`norm`](inc/damp/matlab.hpp#L1825) | function | MATLAB®-style aliases (host) | MATLAB® alias for the H2 system norm norm(sys,2) |
| [`norm_h2`](inc/damp/analysis/norms.hpp#L81) | function | Frequency-domain analysis (host) | H2 norm of a state-space system |
| [`norm_hinf`](inc/damp/analysis/norms.hpp#L343) | function | Frequency-domain analysis (host) | H∞ norm of a stable state-space system, sup σ̄(G) over the imaginary axis or the unit circle, and its frequency |
| [`notch`](inc/damp/filters/iir_design.hpp#L717) | function | Filters & signal conditioning | Second-order band-reject (notch) filter design (continuous-time) (+1 more overload) |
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
| [`observer`](inc/damp/estimation/observer.hpp#L469) | function | Observers & estimators | Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given (+1 more overload) |
| [`ObserverGain`](inc/damp/estimation/observer.hpp#L176) | block | Observers & estimators | Gives a filter's innovation gain M directly, in place of a noise or poles (+2 more overloads) |
| [`ObserverJordanPoles`](inc/damp/estimation/observer.hpp#L115) | block | Observers & estimators | Places a filter's error poles with a chosen Jordan structure, and spends the freedom of several readings on a chosen objective (+1 more overload) |
| [`ObserverPoles`](inc/damp/estimation/observer.hpp#L84) | block | Observers & estimators | Places a filter's error poles, in place of a KalmanNoise's Kalman gain (+1 more overload) |
| [`ObserverResult`](inc/damp/estimation/kalman_filter.hpp#L338) | block | Observers & estimators | A filter design: its model, the innovation gain M and the predictor gain L = A M, the error poles, and for a Kalman gain the noise and the steady-state covariance |
| [`obsv`](inc/damp/matlab.hpp#L455) | function | MATLAB®-style aliases (host) | MATLAB® short alias for observability_matrix (+1 more overload) |
| [`obsvf`](inc/damp/matlab.hpp#L604) | function | MATLAB®-style aliases (host) | MATLAB® obsvf(A, B, C): observability staircase form, its orthogonal transform and rank |
| [`OffDelayTimer`](inc/damp/toolbox/logic.hpp#L135) | block | Embedded helpers (controls-adjacent utilities) | Off-delay timer: output goes true immediately when in is true and stays true until in has been false continuously for delay |
| [`on_boundary_band`](inc/damp/design/stability.hpp#L47) | function | Design-time synthesis (not PWM-rate) | The distance inside the stability boundary (1 − \|λ\|, or −Re λ) within which a pole of a loop of NX states whose balanced norm is bal_norm is on the boundary to within the roundoff of computing it: n·ε·max(1, ‖D⁻¹·A_cl·D‖_F) discrete, n·ε·‖D⁻¹·A_cl·D‖_F continuous |
| [`OnDelayTimer`](inc/damp/toolbox/logic.hpp#L99) | block | Embedded helpers (controls-adjacent utilities) | On-delay timer: output goes true once in has been held true continuously for delay; drops immediately when in goes false |
| [`one_minus_z`](inc/damp/design/detail/pid_rules.hpp#L825) | function | Design-time synthesis (not PWM-rate) | 1 − z for z = e^{s·Ts}, without the cancellation of 1 − e^{σ} near z = 1: (1 − e^{σ}) + 2e^{σ}sin²(ω/2) − j·e^{σ}sin ω, σ + jω = s·Ts |
| [`one_norm`](inc/damp/matrix/functions.hpp#L68) | function | Linear algebra | One-norm ‖A‖₁: maximum absolute column sum |
| [`ones`](inc/damp/matlab.hpp#L671) | function | MATLAB®-style aliases (host) | N×N matrix of ones |
| [`OperatingPoint`](inc/damp/systems/operating_point.hpp#L83) | block | LTI systems (SS / TF / ZPK / discretize) | Gives the state x, input u and output y a model is linearized or trimmed about, or that a design's deviation model is about (+14 more overloads) |
| [`OperatingPointLimits`](inc/damp/controllers/esc.hpp#L130) | block | Runtime controllers | Bounds an extremum-seeking law's operating point û |
| [`optional`](inc/damp/backend.hpp#L191) | block | Core, configuration & backend vocabulary | The optional of a toolchain with no C++ standard headers (ETL_NO_STL) |
| [`OptionOf`](inc/damp/design/options.hpp#L137) | concept | Design-time synthesis (not PWM-rate) | An option of the kind `Kind`: a type that names it, `using option_kind = Kind;` |
| [`OrientationEstimate`](inc/damp/estimation/sensor_fusion.hpp#L112) | block | Observers & estimators | Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope |
| [`output_inverse`](inc/damp/design/model_inverse.hpp#L1153) | function | Design-time synthesis (not PWM-rate) | Designs the stable inverse of a discrete model, the state and input that follow a reference y on the controlled outputs over a preview of NP samples (+1 more overload) |
| [`OutputDelay`](inc/damp/systems/discretization.hpp#L620) | block | LTI systems (SS / TF / ZPK / discretize) | Models a measurement delay of θ seconds in up to N delay states (0 ≤ θ ≤ N·Ts), so the reading at sample k is y(t_k − θ) (+1 more overload) |
| [`OutputDisturbance`](inc/damp/design/disturbance.hpp#L181) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured offset on each reading, a random-walk state that adds to y (B_d = 0, C_d = I) (+5 more overloads) |
| [`OutputInverse`](inc/damp/design/model_inverse.hpp#L1519) | block | Design-time synthesis (not PWM-rate) | The stable inverse at run time: the reference point (x , u ) from the output reference over the preview, seven matrix–vector products and the zero dynamics' state (+1 more overload) |
| [`OutputInverseResult`](inc/damp/design/model_inverse.hpp#L384) | block | Design-time synthesis (not PWM-rate) | The stable inverse of a discrete model over a preview of NP output samples |
| [`OutputLimits`](inc/damp/controllers/mpc_types.hpp#L172) | block | Runtime controllers | Bounds the listed outputs over the whole prediction horizon, soft by default |
| [`pade`](inc/damp/matlab.hpp#L1695) | function | MATLAB®-style aliases (host) | Padé approximation of order N (1 or 2) of the pure delay e^{−sT} |
| [`pade_delay_1st`](inc/damp/filters/pade.hpp#L48) | function | Filters & signal conditioning | First-order Pade approximation of time delay (+1 more overload) |
| [`pade_delay_2nd`](inc/damp/filters/pade.hpp#L102) | function | Filters & signal conditioning | Second-order Pade approximation of time delay (+1 more overload) |
| [`panel_color`](inc/damp/simulation/plot_plotly.hpp#L321) | function | Simulation / SIL harness (host) | Plotly default colorway entry for index i within a single subplot |
| [`panel_legend`](inc/damp/simulation/plot_plotly.hpp#L304) | function | Simulation / SIL harness (host) | Per-panel legend box just right of a stacked subplot band |
| [`panel_legend_id`](inc/damp/simulation/plot_plotly.hpp#L290) | function | Simulation / SIL harness (host) | Legend id for subplot row (1-based): "legend", "legend2", … |
| [`panel_x_domain`](inc/damp/simulation/plot_plotly.hpp#L280) | function | Simulation / SIL harness (host) | Horizontal domain for stacked multi-panel x-axes |
| [`Parallel`](inc/damp/design/pid_design.hpp#L117) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in the parallel form Kp + Kᵢ/s + K_d s, in place of a model and a rule |
| [`parallel`](inc/damp/systems/state_space.hpp#L377) | function | LTI systems (SS / TF / ZPK / discretize) | Parallel connection (shared input, summed outputs) |
| [`parameter_drift_monitor`](inc/damp/estimation/parameter_estimation.hpp#L584) | function | Observers & estimators | Designs a drift monitor on a model's residual, its two averages tuned by time constants in seconds at the period Ts |
| [`ParameterDriftMonitor`](inc/damp/estimation/parameter_estimation.hpp#L637) | block | Observers & estimators | Residual-based drift detector, from design::parameter_drift_monitor: has the plant moved away from the model? (+1 more overload) |
| [`ParameterDriftMonitorResult`](inc/damp/estimation/parameter_estimation.hpp#L464) | block | Observers & estimators | A residual drift monitor's design: its tuning, the per-sample weights of its two averages at Ts, the samples before it may fire, and whether and why it failed |
| [`ParameterDriftMonitorSpec`](inc/damp/estimation/parameter_estimation.hpp#L447) | block | Observers & estimators | Tunes a residual drift monitor by the time constants of its two averages and the score at which it flags drift |
| [`ParameterEstimator`](inc/damp/concepts.hpp#L273) | concept | Core, configuration & backend vocabulary | Online grey-box parameter estimator: physical parameters + gating |
| [`ParameterLimits`](inc/damp/estimation/rls.hpp#L92) | block | Observers & estimators | Projects a recursive least-squares estimate θ into a box after each update, per parameter |
| [`park_transform`](inc/damp/math/transforms.hpp#L356) | function | Scalar math, complex & frames | Park transform (αβ → dq) |
| [`pattern_row_times_factor_column`](inc/damp/estimation/sqrt_covariance.hpp#L435) | function | Observers & estimators | Row R of F times column J of the lower-triangular `S`: a term for each nonzero of the row at or below the diagonal of that column, and nothing else (+1 more overload) |
| [`PatternEntry`](inc/damp/matrix/pattern_matrix.hpp#L29) | enum | Linear algebra | What an entry of a sparsity pattern is known to be at compile time |
| [`PatternMatrix`](inc/damp/matrix/pattern_matrix.hpp#L521) | block | Linear algebra | A matrix on a sparsity pattern: an entry the pattern knows has no storage, and in a product it has no term (a 0) or no multiply (a 1); the other entries are its values |
| [`PatternMeasurement`](inc/damp/concepts.hpp#L367) | concept | Core, configuration & backend vocabulary | A Measurement whose jacobian(x, u) returns C = ∂h/∂x as an NY × NX PatternMatrix: zeros and ones known at compile time, the other entries computed at (x, u) |
| [`peaking`](inc/damp/filters/iir_design.hpp#L1023) | function | Filters & signal conditioning | Peaking (bell) EQ filter: boost or cut a band around f0 |
| [`perfect_row_scale`](inc/damp/estimation/sqrt_covariance.hpp#L698) | function | Observers & estimators | The scale of row m of a reading that has no noise of its own: 1/√(eps·‖f‖²), its noise taken at the rounding of its own prior variance ‖f‖² = c̃ P c̃ᵀ |
| [`perfect_rows_end`](inc/damp/estimation/sqrt_covariance.hpp#L590) | function | Observers & estimators | One past the last zero on the diagonal of a noise factor `L`: ReadingNoiseScale::perfect_end |
| [`period_usable`](inc/damp/estimation/detail/estimate.hpp#L324) | function | Observers & estimators | Whether a filter or an estimator can run over a measured period dt [s]: finite and not negative |
| [`Periodic`](inc/damp/toolbox/timing.hpp#L177) | block | Embedded helpers (controls-adjacent utilities) | Periodic trigger — fires once per elapsed period |
| [`phase_margin_from_damping_ratio`](inc/damp/design/pid_design.hpp#L1027) | function | Design-time synthesis (not PWM-rate) | Approximate phase margin from damping ratio |
| [`phase_margin_unwrapped`](inc/damp/analysis/frequency.hpp#L169) | function | Frequency-domain analysis (host) | Find the phase margin using the unwrapped phase trajectory |
| [`PhaseUnwrapper`](inc/damp/encoder/unwrap.hpp#L45) | block | Embedded helpers (controls-adjacent utilities) | Counts whole periods from successive fine phases (no hardware counter) |
| [`pid`](inc/damp/design/pid_design.hpp#L731) | function | Design-time synthesis (not PWM-rate) | Tunes a PID by SIMC or AMIGO on a first-order-plus-dead-time model, deployed at Ts (+6 more overloads) |
| [`pid`](inc/damp/matlab.hpp#L302) | function | MATLAB®-style aliases (host) | MATLAB®-style parallel-form continuous PID constructor |
| [`pid_factors`](inc/damp/design/detail/pid_rules.hpp#L231) | function | Design-time synthesis (not PWM-rate) | The factors at ω > 0 of the continuous law (Ts = 0), or of the runtime's at z = e^{jωT_s}: its backward-Euler integral is h = T_s/2 − j(T_s/2)cot(ωT_s/2), and its derivative 1/(h + T_f) |
| [`pid_invalid`](inc/damp/design/detail/pid_rules.hpp#L54) | function | Design-time synthesis (not PWM-rate) | Refused because a model or rule number is outside its domain (K = 0, L < 0, τ ≤ 0, …) |
| [`pid_response`](inc/damp/design/detail/pid_rules.hpp#L247) | function | Design-time synthesis (not PWM-rate) | The law's response at ω > 0 with the setpoint weights b and c (1 and 1: the feedback channel), continuous or sampled at Ts |
| [`PIDController`](inc/damp/controllers/pid.hpp#L1288) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping its scalar: PIDController pid{res} is a PID; through an alias the mode comes from the alias: PIController pi{res}; |
| [`PIDController`](inc/damp/controllers/pid.hpp#L738) | block | Runtime controllers | 2-DOF PID runtime: fixed-rate step(r, y), measured-period step(r, y, dt), gains and limits settable at run time |
| [`PIDFactors`](inc/damp/design/detail/pid_rules.hpp#L221) | block | Design-time synthesis (not PWM-rate) | What the integral and the filtered derivative of a PID are at jω, per unit of Kᵢ and K_d |
| [`PIDGains`](inc/damp/controllers/pid.hpp#L347) | block | Runtime controllers | 2-DOF continuous-time PID gains, setpoint weights, derivative filter and tracking time |
| [`PIDLimits`](inc/damp/controllers/pid.hpp#L307) | block | Runtime controllers | The limits of a PID law: on its command, on the command's move and on its integral term |
| [`PIDMode`](inc/damp/controllers/pid.hpp#L40) | enum | Runtime controllers | Compile-time selection of the PID control-law structure |
| [`PIDResult`](inc/damp/controllers/pid.hpp#L494) | block | Design-time synthesis (not PWM-rate) | A PID design deployed at a sample period: the continuous gains, the limits the law starts with, and T_s |
| [`pidstd`](inc/damp/matlab.hpp#L325) | function | MATLAB®-style aliases (host) | Standard-form continuous PID constructor (1-DOF) |
| [`pidstd2`](inc/damp/matlab.hpp#L344) | function | MATLAB®-style aliases (host) | Standard-form continuous 2-DOF PID constructor |
| [`pidtune`](inc/damp/matlab.hpp#L1383) | function | MATLAB®-style aliases (host) | Plant-aware PID tune at crossover ωc (MATLAB® pidtune spelling): a 60° PID, the continuous gains |
| [`PIDTuning`](inc/damp/design/detail/pid_rules.hpp#L40) | block | Design-time synthesis (not PWM-rate) | A rule's continuous gains, or why it has none (zero gains) |
| [`PiecewiseLTI`](inc/damp/simulation/hybrid.hpp#L93) | block | Simulation / SIL harness (host) | Plant: NModes continuous LTI pieces (same state/input/output dimensions) |
| [`pinv`](inc/damp/matlab.hpp#L694) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the Moore–Penrose pseudoinverse: an optional, empty when the SVD fails |
| [`place`](inc/damp/matlab.hpp#L1014) | function | MATLAB®-style aliases (host) | Robust multi-input pole placement (MATLAB®'s place) |
| [`place_sampled`](inc/damp/design/detail/pid_rules.hpp#L835) | function | Design-time synthesis (not PWM-rate) | sampled_placement's gains on the sampled plant G(z) = b/(z − a) itself, given as 1 − a and b |
| [`PlaceResult`](inc/damp/design/pole_placement.hpp#L89) | block | Design-time synthesis (not PWM-rate) | Pole-placement design result: the gain K, the achieved closed-loop poles e, and Ts |
| [`plant_response`](inc/damp/design/detail/pid_rules.hpp#L258) | function | Design-time synthesis (not PWM-rate) | The plant's response at ω, or nullopt where there is none: P(jω) of a continuous plant, at z = e^{jωT_s} of a discrete one. A discrete reading is taken before the tick's command, so its feedthrough is of the command before: C(zI − A)⁻¹B + D z⁻¹ |
| [`PlantDisturbance`](inc/damp/design/disturbance.hpp#L242) | block | Design-time synthesis (not PWM-rate) | Models an unmeasured force through the plant's own disturbance channel, a random-walk state entering through B_d = G and C_d = H (+5 more overloads) |
| [`PlantModel`](inc/damp/design/plant_model.hpp#L64) | concept | Design-time synthesis (not PWM-rate) | The plant of a design on a linear model: a StateSpace, whose point is given as an OperatingPoint option (zero without one), or a LinearizedModel, which carries its own |
| [`pll`](inc/damp/filters/pll.hpp#L368) | function | Filters & signal conditioning | Designs a phase-locked loop about a nominal frequency, its loop filter's PI from the phase loop's natural frequency and damping |
| [`PLL`](inc/damp/filters/pll.hpp#L1013) | block | Filters & signal conditioning | The PLL of a design's input, deduced from it: `PLL pll{design::pll(…).as<float>()};` is a ThreePhasePLL, a SinglePhasePLL or a DSOGIPLL, on members (+1 more overload) |
| [`PLLResult`](inc/damp/filters/pll.hpp#L178) | block | Filters & signal conditioning | A PLL's design: its spec, its band, the loop filter's PI design, and whether and why it failed |
| [`PLLSpec`](inc/damp/filters/pll.hpp#L56) | block | Filters & signal conditioning | Sets a PLL: the frequency it starts at and its phase loop's bandwidth and damping (+3 more overloads) |
| [`plot_bode`](inc/damp/simulation/plot_plotly.hpp#L560) | function | Simulation / SIL harness (host) | Plot Bode magnitude and phase as subplots |
| [`plot_line`](inc/damp/simulation/plot_plotly.hpp#L629) | function | Simulation / SIL harness (host) | Simple line plot of time vs value |
| [`plot_simulation`](inc/damp/simulation/plot_plotly.hpp#L460) | function | Simulation / SIL harness (host) | Plot simulation runs, overlaid, with subplots for states, outputs, inputs and recorded signals (+2 more overloads) |
| [`plot_step`](inc/damp/simulation/plot_plotly.hpp#L764) | function | Simulation / SIL harness (host) | Plot step response data |
| [`plot_xy`](inc/damp/simulation/plot_plotly.hpp#L696) | function | Simulation / SIL harness (host) | Multi-series planar scatter (true 2-D path / locus) (+1 more overload) |
| [`plots_root_for`](inc/damp/simulation/plot_plotly.hpp#L125) | function | Simulation / SIL harness (host) | Walk up from dir until a directory named "plots" is found |
| [`pole`](inc/damp/matlab.hpp#L1540) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the open-loop poles of a system |
| [`pole_pair_pi`](inc/damp/design/detail/pid_rules.hpp#L738) | function | Design-time synthesis (not PWM-rate) | The PI that places the closed-loop pair s² + 2ζω s + ω² of a first-order plant b₀/(a₁ s + a₀) |
| [`pole_placement_pid`](inc/damp/design/detail/pid_rules.hpp#L781) | function | Design-time synthesis (not PWM-rate) | The PD or PID that places the closed-loop poles of a second-order plant b₀/(a₂ s² + a₁ s + a₀) |
| [`PoleInfo`](inc/damp/analysis/poles.hpp#L52) | block | Frequency-domain analysis (host) | Natural frequency and damping ratio for each pole |
| [`PolePlacement`](inc/damp/design/pid_design.hpp#L213) | block | Design-time synthesis (not PWM-rate) | Places the closed-loop poles of a first- or second-order plant in closed form, the pair s² + 2ζω s + ω² and the integrator's at −ωᵢ |
| [`Poles`](inc/damp/design/poles.hpp#L62) | block | Design-time synthesis (not PWM-rate) | Places the closed loop's poles, in place of an LQ cost or a tuning rule (+1 more overload) |
| [`poles`](inc/damp/analysis/poles.hpp#L40) | function | Frequency-domain analysis (host) | Compute open-loop poles (eigenvalues of A matrix) |
| [`PoleZeroMap`](inc/damp/analysis/poles.hpp#L98) | block | Frequency-domain analysis (host) | Poles and zeros of a system, for pole-zero plotting |
| [`poly_horner`](inc/damp/toolbox/scaling.hpp#L137) | function | Embedded helpers (controls-adjacent utilities) | Evaluate a polynomial at x by Horner's method |
| [`poly_roots`](inc/damp/analysis/poles.hpp#L146) | function | Frequency-domain analysis (host) | Roots of a polynomial given highest power first (MATLAB® `roots`) |
| [`poly_roots`](inc/damp/systems/zpk.hpp#L113) | function | LTI systems (SS / TF / ZPK / discretize) | Compute roots of a real polynomial given highest power first |
| [`PolyRootsResult`](inc/damp/systems/zpk.hpp#L92) | block | LTI systems (SS / TF / ZPK / discretize) | Roots of a real polynomial given highest power first |
| [`Pose`](inc/damp/kinematics/pose.hpp#L62) | block | Kinematics / pose | Rigid-body pose: a translation and an orientation (unit quaternion) |
| [`positive_sequence_ab`](inc/damp/filters/pll.hpp#L824) | function | Filters & signal conditioning | Instantaneous positive-sequence αβ from a quadrature signal pair |
| [`PositiveSequence`](inc/damp/filters/pll.hpp#L150) | block | Filters & signal conditioning | Locks a PLL to the positive sequence of an unbalanced or distorted three-phase input (+2 more overloads) |
| [`pow`](inc/damp/matrix/functions.hpp#L1132) | function | Linear algebra | Integer matrix power via binary exponentiation (+1 more overload) |
| [`pow`](inc/damp/math/math.hpp#L305) | function | Scalar math, complex & frames | Power function with a real exponent, base^exponent (+1 more overload) |
| [`pr`](inc/damp/controllers/pr.hpp#L432) | function | Design-time synthesis (not PWM-rate) | Designs a proportional-resonant law from its gains and resonance, deployed at Ts |
| [`pr_bank_coefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L228) | function | Design-time synthesis (not PWM-rate) | The coefficients of every resonator of a PR bank: the h-th harmonic's resonant term, Kᵢ/h at h·ω₀, for each order h of orders, at the period Ts |
| [`pr_coefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L86) | function | Design-time synthesis (not PWM-rate) | The coefficients of the resonant term R(s) of gain Ki at w0 with bandwidth wc, sampled at Ts, each a ratio of positive terms |
| [`pr_gain_set`](inc/damp/controllers/detail/pr_resonator.hpp#L296) | function | Design-time synthesis (not PWM-rate) | The gain set of Kp, Kᵢ, ω₀, ω_c and the tracking time at the period Ts for the harmonics orders, or nullopt as pr_bank_coefficients refuses them, or for a tracking time other than 0 where Tracking leaves it out |
| [`pr_prewarped_w0`](inc/damp/controllers/detail/pr_resonator.hpp#L31) | function | Design-time synthesis (not PWM-rate) | Pre-warped resonant frequency (2/Ts)·tan(ω₀Ts/2) that PRController discretizes at |
| [`pr_resonance_ok`](inc/damp/controllers/detail/pr_resonator.hpp#L102) | function | Design-time synthesis (not PWM-rate) | Whether a resonance at w [rad/s] can be placed at `Ts`: finite, positive and below Nyquist π/Ts (the bilinear map folds one at or above it onto another frequency) |
| [`pr_tan_half_angle`](inc/damp/controllers/detail/pr_resonator.hpp#L47) | function | Design-time synthesis (not PWM-rate) | β = tan(ω₀Ts/2): the pre-warped resonant frequency of pr_prewarped_w0 over the Tustin factor 2/Ts |
| [`prbs`](inc/damp/estimation/excitation/prbs.hpp#L170) | function | Observers & estimators | Build a PRBS design payload from a configuration |
| [`PRBS`](inc/damp/estimation/excitation/prbs.hpp#L191) | block | Observers & estimators | Maximal-length PRBS runtime generator (+1 more overload) |
| [`PRBSConfig`](inc/damp/estimation/excitation/prbs.hpp#L89) | block | Observers & estimators | Configuration for maximal-length pseudo-random binary excitation |
| [`PRBSResult`](inc/damp/estimation/excitation/prbs.hpp#L139) | block | Observers & estimators | PRBS design payload |
| [`PRCoefficients`](inc/damp/controllers/detail/pr_resonator.hpp#L54) | block | Runtime controllers | The coefficients of a PRResonator: b̄₀, c₂ = 1 − ā₂ and κ = 1 + ā₁ + ā₂ |
| [`PRController`](inc/damp/controllers/pr.hpp#L865) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar and resonators |
| [`PRController`](inc/damp/controllers/pr.hpp#L522) | block | Runtime controllers | Proportional-resonant runtime: Kp·e plus NH resonant terms, its gains, frequency and limits settable at run time |
| [`prescale`](inc/damp/matlab.hpp#L534) | function | MATLAB®-style aliases (host) | MATLAB® prescale: diagonal state scaling that balances A, B and C |
| [`PRGains`](inc/damp/controllers/pr.hpp#L120) | block | Runtime controllers | The gains, frequency and tracking time of a proportional-resonant law: what the result holds and the runtime retunes (PRController::gains, PRController::set_gains) |
| [`PRGainSet`](inc/damp/controllers/detail/pr_resonator.hpp#L275) | block | Runtime controllers | A PRController's gains, harmonics, fixed sample period and the coefficients at it: the members a PRController holds, or the constants of a `constexpr` design's Law<kRes, T> (ConstantPRGains) |
| [`PRLimits`](inc/damp/controllers/pr.hpp#L226) | block | Runtime controllers | The limits of a PR law: on its command, on the command's move and on its resonant terms |
| [`process_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L396) | function | Observers & estimators | A factor Γ of the process noise on the state, Γ Γᵀ = G Q Gᵀ, for sqrt_time_update() |
| [`project_affine`](inc/damp/controllers/action_governor.hpp#L133) | function | Design-time synthesis (not PWM-rate) | Project u_des onto the polyhedron A u ≤ b (Euclidean) |
| [`project_box`](inc/damp/controllers/action_governor.hpp#L76) | function | Design-time synthesis (not PWM-rate) | Euclidean projection of u onto a Bounds box |
| [`PRResonator`](inc/damp/controllers/detail/pr_resonator.hpp#L154) | block | Runtime controllers | Resonant section of PRController, run on its output y and the output's increment d |
| [`PRResult`](inc/damp/controllers/pr.hpp#L253) | block | Design-time synthesis (not PWM-rate) | A proportional-resonant design deployed at a sample period: the gains, the harmonics it resonates at, the limits the law starts with, and T_s |
| [`PRSpec`](inc/damp/controllers/pr.hpp#L101) | block | Runtime controllers | Sets a proportional-resonant law's proportional gain, resonant gain, resonance and bandwidth |
| [`PRTracking`](inc/damp/controllers/detail/pr_resonator.hpp#L257) | block | Runtime controllers | A PR law's back-calculation: its tracking time and the share of a clamp's excess it unwinds a tick |
| [`pseudo_inverse`](inc/damp/matrix/svd.hpp#L649) | function | Linear algebra | Moore–Penrose pseudoinverse A⁺ via SVD |
| [`pseudo_inverse_from_svd`](inc/damp/matrix/svd.hpp#L604) | function | Linear algebra | Moore–Penrose pseudoinverse A⁺ from a precomputed SVD result of A: as pseudo_inverse(A), for a caller that reads the same SVD for more (the rank, the null space) |
| [`PulseTimer`](inc/damp/toolbox/logic.hpp#L170) | block | Embedded helpers (controls-adjacent utilities) | Pulse timer (non-retriggerable): a rising edge of in emits a fixed |
| [`PwmScheme`](inc/damp/motor/modulation.hpp#L77) | enum | Motor control pack (if present) | Carrier-based three-phase VSI modulation scheme |
| [`pzmap`](inc/damp/analysis/poles.hpp#L169) | function | Frequency-domain analysis (host) | Pole-zero map of a SISO transfer function (MATLAB® `pzmap(tf)`) (+2 more overloads) |
| [`pzplot`](inc/damp/simulation/plot_plotly.hpp#L991) | function | Simulation / SIL harness (host) | Plot a pole-zero map on the complex plane (poles as ×, zeros as ○) |
| [`QPIterations`](inc/damp/design/qp_types.hpp#L217) | block | Design-time synthesis (not PWM-rate) | Caps the QP's iterations per tick |
| [`QPResult`](inc/damp/design/qp_types.hpp#L94) | block | Design-time synthesis (not PWM-rate) | Result of a dense QP solve |
| [`QPStatus`](inc/damp/design/qp_types.hpp#L60) | enum | Design-time synthesis (not PWM-rate) | Termination status of a QP solve, or Refused for a tick a runtime could not solve on |
| [`qr_decompose`](inc/damp/matrix/decomposition.hpp#L900) | function | Linear algebra | Thin QR via Householder reflections |
| [`QRDecomposition`](inc/damp/matrix/decomposition.hpp#L853) | block | Linear algebra | Thin QR factorization A = QR (Householder) |
| [`QuadMode`](inc/damp/encoder/quadrature.hpp#L45) | enum | Embedded helpers (controls-adjacent utilities) | Quadrature decode resolution (edges counted per A/B cycle) |
| [`quadprog`](inc/damp/matlab.hpp#L1764) | function | MATLAB®-style aliases (host) | MATLAB® alias for the dense inequality-constrained QP solve (+1 more overload) |
| [`quadratic_form`](inc/damp/matrix/core.hpp#L1548) | function | Linear algebra | Symmetric congruence (quadratic) form  S = M X Mᵀ (+1 more overload) |
| [`quadratic_form_in_place`](inc/damp/matrix/pattern_matrix.hpp#L720) | function | Linear algebra | S ← F S Fᵀ in place, for a symmetric S: every multiply the pattern can skip, skipped |
| [`QuadratureDecoder`](inc/damp/encoder/quadrature.hpp#L77) | block | Embedded helpers (controls-adjacent utilities) | Software A/B quadrature decoder with optional index |
| [`quantize`](inc/damp/simulation/quantize.hpp#L66) | function | Simulation / SIL harness (host) | ADC reading of x: x rounded to the nearest multiple of lsb, then clamped to [lo, hi] |
| [`Quaternion`](inc/damp/math/geometry.hpp#L360) | block | Scalar math, complex & frames | Unit quaternion rotation (w, x, y, z) (Hamilton product) |
| [`R_TRIG`](inc/damp/toolbox/iec61131.hpp#L116) | block | Embedded helpers (controls-adjacent utilities) | R_TRIG (Rising Edge Trigger) |
| [`rad2deg`](inc/damp/math/math.hpp#L627) | function | Scalar math, complex & frames | Radians to degrees, rad·180/π |
| [`raise_loop_for_tracking`](inc/damp/design/detail/pid_rules.hpp#L523) | function | Design-time synthesis (not PWM-rate) | Raise the loop crossover so T −3 dB matches the 1-DOF target |
| [`ramp`](inc/damp/estimation/excitation/ramp.hpp#L100) | function | Observers & estimators | Build a ramp design payload from a configuration |
| [`Ramp`](inc/damp/estimation/excitation/ramp.hpp#L117) | block | Observers & estimators | Rate-limited ramp runtime generator (+1 more overload) |
| [`RampConfig`](inc/damp/estimation/excitation/ramp.hpp#L33) | block | Observers & estimators | Configuration for a slew-rate-limited ramp excitation |
| [`RampResult`](inc/damp/estimation/excitation/ramp.hpp#L71) | block | Observers & estimators | Ramp design payload |
| [`RandomSource`](inc/damp/simulation/noise.hpp#L46) | block | Simulation / SIL harness (host) | A seeded source of uniform and Gaussian numbers, the same stream on every toolchain |
| [`RangeMonitor`](inc/damp/toolbox/conditioning.hpp#L403) | block | Embedded helpers (controls-adjacent utilities) | Analog-input range/fault monitor (NAMUR NE43 pattern) |
| [`rank`](inc/damp/design/stability.hpp#L455) | function | Design-time synthesis (not PWM-rate) | Numerical rank of a matrix (forwards to mat::rank) (+1 more overload) |
| [`rank`](inc/damp/matrix/functions.hpp#L235) | function | Linear algebra | Numerical rank: the number of singular values above rel_tol·σₘₐₓ |
| [`rank_from_svd`](inc/damp/matrix/svd.hpp#L589) | function | Linear algebra | Numerical rank from a precomputed SVD result |
| [`reading_noise_factor`](inc/damp/estimation/sqrt_covariance.hpp#L638) | function | Observers & estimators | The factor of a reading's noise covariance R (positive semidefinite; only its lower triangle is read), or an invalid one when R is indefinite or not finite |
| [`reading_noise_scale`](inc/damp/estimation/sqrt_covariance.hpp#L602) | function | Observers & estimators | The scale of a noise factor L (lower triangular, a non-negative diagonal): ReadingNoiseScale |
| [`reading_row_reach`](inc/damp/estimation/sqrt_covariance.hpp#L652) | function | Observers & estimators | The size of the terms row m of C S is summed from, ‖\|C_m\|·\|S\|‖: what a perfect row's ‖f‖ is measured against, so that "zero" is the rounding of those terms and not a literal |
| [`reading_row_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L472) | function | Observers & estimators | Row M of C S into CS, its entries K |
| [`reading_rows_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L478) | function | Observers & estimators | Rows M of C S into CS |
| [`reading_times_factor`](inc/damp/estimation/sqrt_covariance.hpp#L559) | function | Observers & estimators | CS = C S for a lower-triangular S and a dense C (+1 more overload) |
| [`reading_variance`](inc/damp/estimation/kalman_filter.hpp#L79) | function | Observers & estimators | The variance of one reading from its sensor's noise density: σ² = asd²·B, a diagonal entry of KalmanNoise::R |
| [`ReadingNoiseFactor`](inc/damp/estimation/sqrt_covariance.hpp#L622) | block | Observers & estimators | A reading's noise covariance R factored for sqrt_measurement_update(): R = L Lᵀ, the reciprocals of L's pivots, and whether R is a covariance at all |
| [`ReadingNoiseScale`](inc/damp/estimation/sqrt_covariance.hpp#L583) | block | Observers & estimators | What whiten_reading() reads of a reading's noise factor L besides L: the reciprocal of each pivot and where the perfect rows end, taken once where L is set and not on every update |
| [`ReadsLimits`](inc/damp/concepts.hpp#L108) | concept | Core, configuration & backend vocabulary | A law whose limits are read with limits(): every law's, a `constexpr` design's Law<kRes, T>'s too, whose limits are constants of the type |
| [`Recorder`](inc/damp/simulation/recorder.hpp#L47) | block | Simulation / SIL harness (host) | Records a tick's internal signals by name: a sampled simulation hands it to a tick that takes one |
| [`RecoveryBand`](inc/damp/analysis/run_metrics.hpp#L35) | block | Frequency-domain analysis (host) | The error a response counts as recovered within, in error_info: `{.error = 0.5}` |
| [`RecursiveArrival`](inc/damp/estimation/mhe.hpp#L334) | block | Observers & estimators | Propagates a moving-horizon estimator's arrival weight each tick with a Kalman covariance step, in place of the steady-state P∞⁻¹ |
| [`RecursiveEstimator`](inc/damp/concepts.hpp#L191) | concept | Core, configuration & backend vocabulary | The recursive filter contract: KalmanFilter's surface |
| [`RedundantAnalogPair`](inc/damp/toolbox/io.hpp#L91) | block | Embedded helpers (controls-adjacent utilities) | Dual-channel analog input with same-slope or opposite-slope cross-check |
| [`reflect_rows_below`](inc/damp/estimation/sqrt_covariance.hpp#L242) | function | Observers & estimators | Apply row i's reflection of triangularize() to the rows below it: row k ← row k − s·v, with column i's sign turned when flip |
| [`reg`](inc/damp/matlab.hpp#L815) | function | MATLAB®-style aliases (host) | Form the observer-based compensator y → u from a plant, K and L |
| [`relay_test`](inc/damp/estimation/relay_autotune.hpp#L329) | function | Observers & estimators | Sets up a relay-feedback test, checking its relay, its operating point, the limit cycle it measures and the command's box |
| [`RelayAutotuneOutput`](inc/damp/estimation/relay_autotune.hpp#L376) | block | Observers & estimators | Per-tick output of RelayAutotuner::step |
| [`RelayAutotuner`](inc/damp/estimation/relay_autotune.hpp#L395) | block | Observers & estimators | Runtime relay-feedback autotuner (+1 more overload) |
| [`RelayAutotuneStatus`](inc/damp/estimation/relay_autotune.hpp#L360) | enum | Observers & estimators | Lifecycle state of a RelayAutotuner |
| [`RelayLimits`](inc/damp/estimation/relay_autotune.hpp#L179) | block | Observers & estimators | The limits a relay test takes at run time: the box its command is clamped into |
| [`RelayTestResult`](inc/damp/estimation/relay_autotune.hpp#L193) | block | Observers & estimators | A relay test's design: the relay, the experiment around it, and whether and why it failed |
| [`RelayTestSpec`](inc/damp/estimation/relay_autotune.hpp#L115) | block | Observers & estimators | Sets the relay of a relay-feedback test |
| [`repetitive`](inc/damp/controllers/repetitive.hpp#L270) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller with a scalar robustness filter Q = q, deployed at Ts |
| [`repetitive_binomial`](inc/damp/controllers/repetitive.hpp#L316) | function | Design-time synthesis (not PWM-rate) | Designs a plug-in repetitive controller with a binomial zero-phase FIR robustness filter, deployed at Ts |
| [`repetitive_period`](inc/damp/design/detail/repetitive_rules.hpp#L25) | function | Design-time synthesis (not PWM-rate) | N = round(2π/(ω₀·Ts)), the samples per period of a fundamental w0 [rad/s] at Ts [s], or 0 (an invalid period) when either is not finite and positive or the ratio overflows |
| [`RepetitiveConfig`](inc/damp/controllers/repetitive.hpp#L97) | block | Runtime controllers | Repetitive-controller tuning + period (with optional zero-phase FIR Q) |
| [`RepetitiveController`](inc/damp/controllers/repetitive.hpp#L363) | block | Runtime controllers | Plug-in repetitive controller runtime (fixed-size internal model) |
| [`RepetitiveGainSet`](inc/damp/controllers/detail/repetitive_gains.hpp#L23) | block | Runtime controllers | A RepetitiveController's tuning as a member: the configuration it was built from |
| [`RepetitiveResult`](inc/damp/controllers/repetitive.hpp#L157) | block | Design-time synthesis (not PWM-rate) | Design result for the repetitive controller |
| [`RepetitiveSpec`](inc/damp/controllers/repetitive.hpp#L79) | block | Runtime controllers | Sets a repetitive controller's fundamental, learning gain, robustness filter DC gain and phase lead; Ts is passed beside it |
| [`ReportsCommand`](inc/damp/concepts.hpp#L135) | concept | Core, configuration & backend vocabulary | A law that reports the command its last tick returned: last_command() |
| [`ReportsUpdateStatus`](inc/damp/concepts.hpp#L166) | concept | Core, configuration & backend vocabulary | An estimator that reports what its last measurement update did: last_status() |
| [`ReportsValidity`](inc/damp/concepts.hpp#L141) | concept | Core, configuration & backend vocabulary | A law that says whether it runs: valid() is false when it was built from a design it refuses |
| [`resample`](inc/damp/systems/discretization.hpp#L411) | function | LTI systems (SS / TF / ZPK / discretize) | Resample a ZOH-discrete model to a new sample time |
| [`rescale`](inc/damp/toolbox/scaling.hpp#L68) | function | Embedded helpers (controls-adjacent utilities) | Affine map of x from the input range to the output range |
| [`ResetsEstimate`](inc/damp/concepts.hpp#L173) | concept | Core, configuration & backend vocabulary | An estimator restarted from an estimate and its covariance: reset(x0, P0), the covariance checked as at construction (valid() false until one that is a covariance) |
| [`ResonanceSpec`](inc/damp/filters/iir_design.hpp#L85) | block | Filters & signal conditioning | Sets the center and quality factor of a notch, a band-pass or an all-pass (+2 more overloads) |
| [`ResonantMode`](inc/damp/estimation/frequency_response.hpp#L441) | block | Observers & estimators | One extracted FRF extremum (peak or valley) |
| [`response_info`](inc/damp/analysis/run_metrics.hpp#L179) | function | Frequency-domain analysis (host) | Transient characteristics of a run's channel over a window: its extremes and its settling to y_final (+1 more overload) |
| [`ResponseInfo`](inc/damp/analysis/time_response.hpp#L558) | block | Frequency-domain analysis (host) | Transient characteristics of an arbitrary response signal |
| [`RestTolerance`](inc/damp/design/linearization.hpp#L113) | block | Design-time synthesis (not PWM-rate) | Accepts a drift ẋ within the tolerance given as rest, per state, and an output within its tolerance of 0 or of a trim's target, per output (+6 more overloads) |
| [`ring_back`](inc/damp/filters/detail/ring.hpp#L30) | function | Filters & signal conditioning | The slot j samples before newest in a ring of last + 1 slots (newest ≤ last, j ≤ last + 1) |
| [`ring_next`](inc/damp/filters/detail/ring.hpp#L25) | function | Filters & signal conditioning | The slot after i in a ring of last + 1 slots (i ≤ last) |
| [`RisingEdge`](inc/damp/toolbox/logic.hpp#L33) | block | Embedded helpers (controls-adjacent utilities) | Rising-edge detector: true on the tick x goes false → true |
| [`RK23`](inc/damp/simulation/integrator.hpp#L934) | block | Simulation / SIL harness (host) | Bogacki-Shampine 2(3) adaptive integrator |
| [`RK3`](inc/damp/simulation/integrator.hpp#L1001) | block | Simulation / SIL harness (host) | Classical 3rd-order Runge-Kutta (RK3) integrator |
| [`RK4`](inc/damp/simulation/integrator.hpp#L726) | block | Simulation / SIL harness (host) | Classical 4th-order Runge-Kutta (RK4) integrator |
| [`rlocus`](inc/damp/analysis/poles.hpp#L289) | function | Frequency-domain analysis (host) | Root locus of a SISO state-space plant over an explicit gain grid (+1 more overload) |
| [`rlocusplot`](inc/damp/simulation/plot_plotly.hpp#L1183) | function | Simulation / SIL harness (host) | Plot a root locus (closed-loop poles vs gain) on the complex plane |
| [`rls`](inc/damp/estimation/rls.hpp#L337) | function | Observers & estimators | Designs a recursive least-squares estimator of NP parameters, updated every Ts |
| [`RLS`](inc/damp/estimation/rls.hpp#L438) | block | Observers & estimators | Recursive least-squares runtime (NP parameters), from design::rls (+1 more overload) |
| [`RLSGains`](inc/damp/estimation/rls.hpp#L66) | block | Observers & estimators | Tunes a recursive least-squares estimator by its memory τ and its prior covariance p₀ |
| [`RLSLimits`](inc/damp/estimation/rls.hpp#L107) | block | Observers & estimators | The limits an RLS takes at run time: the box it projects its estimate into |
| [`RLSResult`](inc/damp/estimation/rls.hpp#L180) | block | Observers & estimators | Recursive least-squares design for NP parameters: its tuning, the forgetting factor at its period, the estimate it starts from, its box, and whether and why it failed |
| [`RLSState`](inc/damp/estimation/rls.hpp#L378) | block | Observers & estimators | An RLS runtime's state: the estimate, its covariance, and the last update's prediction, residual and gain |
| [`RobustExactDifferentiator`](inc/damp/filters/differentiator.hpp#L212) | block | Filters & signal conditioning | First-order robust exact differentiator (super-twisting differentiator) (+1 more overload) |
| [`RootLocusResult`](inc/damp/analysis/poles.hpp#L230) | block | Frequency-domain analysis (host) | Root-locus data: closed-loop poles along a gain grid |
| [`rotary_gearbox`](inc/damp/toolbox/actuator.hpp#L152) | function | Embedded helpers (controls-adjacent utilities) | Build a ServoAxis for a rotary joint behind a gearbox |
| [`RowVec`](inc/damp/matrix/rowvec.hpp#L27) | block | Linear algebra | Row vector specialization of Matrix<1, N, T> |
| [`RowView`](inc/damp/matrix/views.hpp#L202) | block | Linear algebra | Non-owning row view of a matrix |
| [`RS`](inc/damp/toolbox/iec61131.hpp#L89) | block | Embedded helpers (controls-adjacent utilities) | RS Latch (Reset-Set Latch) |
| [`runnable_covariance`](inc/damp/estimation/sqrt_covariance.hpp#L226) | function | Observers & estimators | Whether a filter runs on P (a P₀, a process or a reading noise): factorable_covariance, refused with bad_weights when it is not and the filter is constant-evaluated |
| [`SamePrecision`](inc/damp/matrix/matrix_traits.hpp#L84) | concept | Linear algebra | Two matrix element types mix in one operator without rounding: equal, or a real and the complex of its own precision |
| [`sampled_placement`](inc/damp/design/detail/pid_rules.hpp#L924) | function | Design-time synthesis (not PWM-rate) | The PI (two poles) or PID (three) that places s-plane poles on a first-order plant sampled at Ts |
| [`samples`](inc/damp/simulation/sweep.hpp#L120) | function | Simulation / SIL harness (host) | Seeded samples of a table of tolerances: each parameter uniform between its ends, independent of the others |
| [`scalar_of`](inc/damp/design/detail/config.hpp#L64) | block | Design-time synthesis (not PWM-rate) | The scalar of a weight's value; double left out (+2 more overloads) |
| [`ScalarEstimate`](inc/damp/estimation/sensor_fusion.hpp#L101) | block | Observers & estimators | Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope |
| [`scale_by_pow2`](inc/damp/matrix/core.hpp#L443) | function | Linear algebra | Multiply x by 2^exp (+1 more overload) |
| [`scale_whitened_row`](inc/damp/estimation/sqrt_covariance.hpp#L738) | function | Observers & estimators | Row m scaled to unit noise by scale, ν(m) = v·scale: false if its 1 + ‖f‖² is not finite |
| [`scaled_deadband`](inc/damp/toolbox/conditioning.hpp#L183) | function | Embedded helpers (controls-adjacent utilities) | Center dead zone that rescales the surviving range back to full span |
| [`schroeder_multi_sine`](inc/damp/estimation/excitation/multi_sine.hpp#L193) | function | Observers & estimators | Build a multi-sine design payload with Schroeder phases applied |
| [`search_limit`](inc/damp/design/detail/pid_rules.hpp#L271) | function | Design-time synthesis (not PWM-rate) | The highest crossover or bandwidth a search on sys may try: just below Nyquist on a discrete plant, unbounded (the scalar's largest) on a continuous one |
| [`second_order_sections`](inc/damp/filters/second_order_sections.hpp#L340) | function | Filters & signal conditioning | Factor a discrete transfer function in z into second-order sections, for BiquadCascade (+1 more overload) |
| [`SecondOrderSectionsResult`](inc/damp/filters/biquad.hpp#L88) | block | Filters & signal conditioning | An IIR filter as a cascade of second-order sections: the result BiquadCascade runs |
| [`SecondOrderSpec`](inc/damp/filters/iir_design.hpp#L63) | block | Filters & signal conditioning | Sets a second-order low-pass's or high-pass's cutoff and quality factor (+2 more overloads) |
| [`SEL`](inc/damp/toolbox/iec61131.hpp#L598) | function | Embedded helpers (controls-adjacent utilities) | SEL (IEC 61131-3 binary selection): g ? in1 : in0 |
| [`select`](inc/damp/systems/state_space.hpp#L765) | function | LTI systems (SS / TF / ZPK / discretize) | SISO channel slice y_iy / u_iu |
| [`semidefinite_factor`](inc/damp/estimation/sqrt_covariance.hpp#L122) | function | Observers & estimators | The lower-triangular factor S of a positive semidefinite P, P = S Sᵀ, with a zero column where a pivot vanishes (+1 more overload) |
| [`SequenceComponents`](inc/damp/math/transforms.hpp#L515) | block | Scalar math, complex & frames | Symmetrical (sequence) components of a three-phase phasor set |
| [`series`](inc/damp/systems/state_space.hpp#L321) | function | LTI systems (SS / TF / ZPK / discretize) | Series connection: sys2 follows sys1 (u → sys1 → sys2 → y) |
| [`ServoAxis`](inc/damp/toolbox/actuator.hpp#L106) | block | Embedded helpers (controls-adjacent utilities) | One servoactuator transmission: SI joint unit ⟷ drive (motor) units |
| [`ServoBank`](inc/damp/toolbox/actuator.hpp#L232) | block | Embedded helpers (controls-adjacent utilities) | A bank of ServoAxis transmissions: maps a synchronized multi-axis TrajectoryState array straight to drive commands in one call |
| [`ServoCommand`](inc/damp/toolbox/actuator.hpp#L83) | block | Embedded helpers (controls-adjacent utilities) | A drive-native servoactuator setpoint: position, velocity, torque |
| [`SetpointWeights`](inc/damp/design/pid_design.hpp#L255) | block | Design-time synthesis (not PWM-rate) | Weighs the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d d/dt(c·r − y) |
| [`SettlingBand`](inc/damp/analysis/time_response.hpp#L389) | block | Frequency-domain analysis (host) | The band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}` |
| [`sgn`](inc/damp/math/math.hpp#L474) | function | Scalar math, complex & frames | Sign function — −1 if val < 0, 1 if val > 0, 0 if val == 0 |
| [`shown_modes`](inc/damp/design/detail/shown_modes.hpp#L64) | function | Design-time synthesis (not PWM-rate) | The plant sys split into the modes its y shows and the ones it does not, those put at the real pole hidden_pole in ShownModes::shown |
| [`ShownModes`](inc/damp/design/detail/shown_modes.hpp#L27) | block | Design-time synthesis (not PWM-rate) | A plant split by what its reading y = C x shows (shown_modes) |
| [`sigma`](inc/damp/analysis/frequency.hpp#L836) | function | Frequency-domain analysis (host) | Singular-value frequency response of a (possibly MIMO) state-space system (+1 more overload) |
| [`sigmaplot`](inc/damp/simulation/plot_plotly.hpp#L1140) | function | Simulation / SIL harness (host) | Plot singular-value frequency response (log frequency, dB) |
| [`SigmaPoint`](inc/damp/analysis/frequency.hpp#L779) | block | Frequency-domain analysis (host) | Singular values of G(jω) at one frequency |
| [`SigmaResult`](inc/damp/analysis/frequency.hpp#L793) | block | Frequency-domain analysis (host) | Singular-value frequency response over a grid |
| [`Signal`](inc/damp/simulation/recorder.hpp#L25) | block | Simulation / SIL harness (host) | A signal recorded from inside a tick: a value each time the tick wrote it |
| [`SignalNames`](inc/damp/simulation/recorder.hpp#L83) | block | Simulation / SIL harness (host) | The names of a run's states, outputs and inputs, for a CSV's header and a figure's legend |
| [`SignalRange`](inc/damp/toolbox/conditioning.hpp#L352) | block | Embedded helpers (controls-adjacent utilities) | The measuring span and wire-fault limits of an analog input (NAMUR NE43 pattern) |
| [`SignalSource`](inc/damp/concepts.hpp#L258) | concept | Core, configuration & backend vocabulary | Self-clocked signal source: u = step(), finished when done() |
| [`SignalStatus`](inc/damp/toolbox/conditioning.hpp#L320) | enum | Embedded helpers (controls-adjacent utilities) | Classification of an analog input against its valid/fault bands |
| [`SIMC`](inc/damp/design/pid_design.hpp#L159) | block | Design-time synthesis (not PWM-rate) | Tunes a PID on an FOPDT by Skogestad's SIMC rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)) |
| [`simc_gains`](inc/damp/design/detail/pid_rules.hpp#L88) | function | Design-time synthesis (not PWM-rate) | SIMC gains on the FOPDT model K·e^{−Ls}/(τs + 1) |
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
| [`SinCosCalibration`](inc/damp/encoder/sincos.hpp#L65) | block | Embedded helpers (controls-adjacent utilities) | Per-channel gain/offset trims for the sin/cos front end (hardware calibration) |
| [`SinCosSample`](inc/damp/encoder/sincos.hpp#L77) | block | Embedded helpers (controls-adjacent utilities) | One decoded sin/cos sample: the fine phase and the signal amplitude |
| [`SinglePhase`](inc/damp/filters/pll.hpp#L116) | block | Filters & signal conditioning | Locks a PLL to a single-phase input (+2 more overloads) |
| [`SinglePhasePLL`](inc/damp/filters/pll.hpp#L657) | block | Filters & signal conditioning | Single-Phase PLL |
| [`singular_values`](inc/damp/matrix/svd.hpp#L538) | function | Linear algebra | Singular values of a matrix without forming the singular vectors U and V |
| [`SingularValuesResult`](inc/damp/matrix/svd.hpp#L72) | block | Linear algebra | Result of a values-only singular value computation |
| [`sinh`](inc/damp/matrix/functions.hpp#L1370) | function | Linear algebra | Matrix hyperbolic sine sinh(A) = (exp(A) − exp(−A))/2 |
| [`siso_actuator_limits_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L70) | function | Design-time synthesis (not PWM-rate) | The ActuatorLimits among opts on the law's one command, in its scalar T (none: unbounded) |
| [`siso_actuator_rate_limits_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L76) | function | Design-time synthesis (not PWM-rate) | The ActuatorRateLimits among opts on the law's one command's move per period, in its scalar T (none: unbounded) |
| [`siso_box_of`](inc/damp/design/detail/siso_actuator_limits.hpp#L57) | function | Design-time synthesis (not PWM-rate) | The box of the option of the kind Kind among opts on the law's one command, in its scalar T (none, or one on more inputs, which check_siso_options refuses: unbounded, with no second message) |
| [`siso_ref`](inc/damp/simulation/simulate.hpp#L359) | function | Simulation / SIL harness (host) | Build a SisoReferenceAdapter for a SISO `step(r, y)` controller |
| [`SisoController`](inc/damp/concepts.hpp#L97) | concept | Core, configuration & backend vocabulary | Scalar output-feedback controller: u = step(r, y), fixed rate |
| [`SisoLaw`](inc/damp/concepts.hpp#L157) | concept | Core, configuration & backend vocabulary | The whole SISO runtime contract: a SisoController that reads its limits, tracks, reports its command and says whether it runs |
| [`SisoReferenceAdapter`](inc/damp/simulation/simulate.hpp#L338) | block | Simulation / SIL harness (host) | Adapt a SISO `step(r, y)` controller for callables that want `u = f(y)` or `u = f(t, y)` (the older simulate contracts) |
| [`SisoTracking`](inc/damp/concepts.hpp#L131) | concept | Core, configuration & backend vocabulary | A SISO law that hands over without a bump: track(u, r, y) in place of step(r, y) while another source drives the plant, u the input it applies |
| [`six_step_duty_cycles`](inc/damp/motor/modulation.hpp#L470) | function | Motor control pack (if present) | Classical six-step (full-wave) duty pattern from the αβ angle |
| [`six_step_fundamental_voltage`](inc/damp/motor/modulation.hpp#L144) | function | Motor control pack (if present) | Six-step (square-wave) fundamental peak phase voltage |
| [`SlewLimiter`](inc/damp/toolbox/conditioning.hpp#L220) | block | Embedded helpers (controls-adjacent utilities) | Slew-rate limiter: bound how fast the output may follow the target |
| [`smc`](inc/damp/controllers/smc.hpp#L182) | function | Design-time synthesis (not PWM-rate) | Designs a first-order sliding-mode law from the gains you pick, deployed at Ts |
| [`smc_gain_set`](inc/damp/controllers/detail/sliding_mode.hpp#L81) | function | Design-time synthesis (not PWM-rate) | The gain set of λ, k, b₀, φ at the period Ts, or nullopt when a gain is outside its domain (λ, k finite and positive, b₀ finite and non-zero, < 0 for a reverse-acting plant, φ finite and ≥ 0), φ ≠ 0 where Layer leaves the boundary layer out, Ts is not finite and positive, a coefficient (k/b₀, 1/T_s) overflows, or a φ > 0 is too small to invert |
| [`SMCBoundaryLayer`](inc/damp/controllers/detail/sliding_mode.hpp#L25) | block | Runtime controllers | A sliding-mode law's boundary layer: its thickness φ and 1/φ, formed where φ is set (SMC's sat(s/φ), STSMC's smoothed sign) |
| [`SMCController`](inc/damp/controllers/smc.hpp#L480) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar |
| [`SMCController`](inc/damp/controllers/smc.hpp#L288) | block | Runtime controllers | First-order sliding-mode controller (SMC) for a SISO plant |
| [`SMCGains`](inc/damp/controllers/smc.hpp#L48) | block | Runtime controllers | Gives a first-order sliding-mode law its surface slope λ, its switching gain k, the plant's input gain b₀ and its boundary layer φ |
| [`SMCGainSet`](inc/damp/controllers/detail/sliding_mode.hpp#L61) | block | Runtime controllers | An SMCController's gains, its fixed sample period and the coefficients at it: the members an SMCController holds, or the constants of a `constexpr` design's Law<kRes, T> |
| [`SMCLimits`](inc/damp/controllers/smc.hpp#L70) | block | Runtime controllers | The limits of an SMC law: on its command and on the command's move |
| [`SMCResult`](inc/damp/controllers/smc.hpp#L95) | block | Design-time synthesis (not PWM-rate) | A sliding-mode design deployed at a sample period: the gains, the limits the law starts with, and T_s |
| [`smith_model`](inc/damp/controllers/detail/smith_model.hpp#L98) | function | Design-time synthesis (not PWM-rate) | The model of a plant of gain K and time constant tau sampled at Ts, its input |
| [`smith_predictor`](inc/damp/controllers/smith_predictor.hpp#L333) | function | Design-time synthesis (not PWM-rate) | Designs a Smith predictor for a first-order plant whose input arrives late, its primary a PID on the delay-free model from a rule or from gains you have (+1 more overload) |
| [`SmithModel`](inc/damp/controllers/detail/smith_model.hpp#L81) | block | Runtime controllers | The first-order model K/(τs + 1) under ZOH at T_s, with an input delay θ = d·T_s + τ_f (0 ≤ τ_f < T_s): the delay-free model x⁺ = a x + b u, and the delayed one x⁺ = a x + b_fresh u_{k−d} + b_stale u_{k−d−1} |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L694) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design: its delay states and scalar, a PIController primary (+1 more overload) |
| [`SmithPredictor`](inc/damp/controllers/smith_predictor.hpp#L431) | block | Runtime controllers | Smith predictor runtime: a SISO primary law + a first-order model run delay-free and delayed |
| [`SmithPredictorResult`](inc/damp/controllers/smith_predictor.hpp#L107) | block | Design-time synthesis (not PWM-rate) | Smith predictor design result: the primary PID at Ts, the first-order model and the input delay it is sampled with |
| [`smooth_sign`](inc/damp/math/math.hpp#L521) | function | Scalar math, complex & frames | Smoothed sign: an odd quintic through ±width, exactly ±1 outside it |
| [`soft_sign`](inc/damp/toolbox/conditioning.hpp#L105) | function | Embedded helpers (controls-adjacent utilities) | Smooth unit direction x / √(x²+ε²) ∈ (−1,1) |
| [`Softness`](inc/damp/design/state_limits.hpp#L56) | block | Design-time synthesis (not PWM-rate) | How readily the ends of an OutputLimits or a StateLimits give, the lower ones and the upper ones |
| [`sogi`](inc/damp/filters/sogi.hpp#L93) | function | Filters & signal conditioning | Second-Order Generalized Integrator (SOGI) design (+1 more overload) |
| [`SOGI`](inc/damp/filters/sogi.hpp#L362) | block | Filters & signal conditioning | Runtime SOGI quadrature-signal generator (live-frequency resonator) |
| [`sogi_fll`](inc/damp/filters/sogi.hpp#L567) | function | Filters & signal conditioning | Designs a frequency-locked loop on a quadrature generator, which tracks the dominant tone of its input from a starting guess |
| [`SOGIFLL`](inc/damp/filters/sogi.hpp#L628) | block | Filters & signal conditioning | SOGI with a Frequency-Locked Loop — self-tuning single-tone tracker (+1 more overload) |
| [`SOGIFLLResult`](inc/damp/filters/sogi.hpp#L436) | block | Filters & signal conditioning | A SOGI-FLL's design: its spec, its period, its band, and whether and why it failed. SOGIFLL runs it |
| [`SOGIFLLSpec`](inc/damp/filters/sogi.hpp#L397) | block | Filters & signal conditioning | Sets a SOGI-FLL: the frequency it starts at, its resonator's damping gain and how fast it locks |
| [`SOGISpec`](inc/damp/filters/sogi.hpp#L64) | block | Filters & signal conditioning | Sets a generalized integrator's center frequency and damping gain (+2 more overloads) |
| [`solve`](inc/damp/matrix/solve.hpp#L470) | function | Linear algebra | Solve AX = B — Cholesky when Hermitian, else LU (+2 more overloads) |
| [`solve_miqp`](inc/damp/design/qp.hpp#L299) | function | Design-time synthesis (not PWM-rate) | Mixed-integer QP by branch and bound over the active-set relaxation |
| [`solve_qp`](inc/damp/design/qp.hpp#L123) | function | Design-time synthesis (not PWM-rate) | Solve a strictly convex inequality-constrained QP (dual active-set) (+1 more overload) |
| [`solve_qp_admm`](inc/damp/design/qp.hpp#L205) | function | Design-time synthesis (not PWM-rate) | One-shot ADMM QP solve (cold start) |
| [`solve_qp_interior_point`](inc/damp/design/qp.hpp#L249) | function | Design-time synthesis (not PWM-rate) | Interior-point QP solver (primal-dual path following) |
| [`SolveResult`](inc/damp/simulation/solver.hpp#L88) | block | Simulation / SIL harness (host) | Result of an ODE solve operation |
| [`SparsityPattern`](inc/damp/matrix/pattern_matrix.hpp#L60) | block | Linear algebra | Which entries of an R × C matrix are exactly 0, exactly 1, or known only at run time |
| [`specific_force_at_rest`](inc/damp/estimation/ins_mechanization.hpp#L227) | function | Observers & estimators | Specific force [m/s²] a stationary IMU measures for the given orientation |
| [`SplineSurface`](inc/damp/toolbox/lookup.hpp#L393) | block | Embedded helpers (controls-adjacent utilities) | 2-D interpolating surface with smooth (Catmull-Rom spline) blending |
| [`split_delay`](inc/damp/systems/detail/delay_split.hpp#L36) | function | LTI systems (SS / TF / ZPK / discretize) | A delay of seconds as whole periods and a remainder, the remainder snapped to 0 or Ts within 16·eps·max(θ, Ts) |
| [`SplitReal`](inc/damp/math/split_real.hpp#L47) | block | Scalar math, complex & frames | A real number split into an exact integer part and a floating-point remainder |
| [`sqrt`](inc/damp/matrix/functions.hpp#L983) | function | Linear algebra | Principal matrix square root by the real Schur method |
| [`sqrt`](inc/damp/math/complex.hpp#L338) | function | Scalar math, complex & frames | Compute complex square root (constexpr) (+1 more overload) |
| [`sqrt_add_noise`](inc/damp/estimation/sqrt_covariance.hpp#L552) | function | Observers & estimators | S ← the lower-triangular factor of S Sᵀ + Γ Γᵀ, for a lower-triangular S and Γ: the time update with A = I, [S, Γ] triangularized in place with no product |
| [`sqrt_measurement_update`](inc/damp/estimation/sqrt_covariance.hpp#L964) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading of innovation ν, output matrix C and noise covariance R = L Lᵀ (+1 more overload) |
| [`sqrt_measurement_update_on_factor`](inc/damp/estimation/sqrt_covariance.hpp#L891) | function | Observers & estimators | Measurement update of the factor and the estimate with a reading already on the factor: its innovation ν, CS = C S and the factor L of its noise covariance |
| [`sqrt_time_update`](inc/damp/estimation/sqrt_covariance.hpp#L533) | function | Observers & estimators | Time update of the factor: S ← the lower-triangular factor of A S Sᵀ Aᵀ + Γ Γᵀ |
| [`sqrtm`](inc/damp/matlab.hpp#L747) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the principal matrix square root (mat::sqrt) |
| [`square_matrix`](inc/damp/design/detail/config.hpp#L90) | function | Design-time synthesis (not PWM-rate) | A weight's value as an N × N Matrix in T (its size checked by the caller), or fallback when it was left out |
| [`SquareWeight`](inc/damp/design/detail/config.hpp#L86) | concept | Design-time synthesis (not PWM-rate) | A weight's value that is an N × N matrix: a square Matrix of that size, or a floating-point scalar for N = 1 |
| [`SR`](inc/damp/toolbox/iec61131.hpp#L61) | block | Embedded helpers (controls-adjacent utilities) | SR Latch (Set-dominant Set-Reset Latch) |
| [`ss`](inc/damp/matlab.hpp#L134) | function | MATLAB®-style aliases (host) | MATLAB®-style state-space model constructor |
| [`ss2ss`](inc/damp/matlab.hpp#L584) | function | MATLAB®-style aliases (host) | MATLAB® ss2ss(sys, T): the model in the state z = T·x |
| [`ss2tf`](inc/damp/systems/zpk.hpp#L788) | function | LTI systems (SS / TF / ZPK / discretize) | MATLAB®-style alias for SISO to_transfer_function |
| [`ss2zpk`](inc/damp/matlab.hpp#L279) | function | MATLAB®-style aliases (host) | MATLAB® short alias for SISO to_zpk (state space → zero-pole-gain) |
| [`ss_gain`](inc/damp/systems/state_space.hpp#L752) | function | LTI systems (SS / TF / ZPK / discretize) | Static gain y = k u (no states) |
| [`ssbal`](inc/damp/matlab.hpp#L543) | function | MATLAB®-style aliases (host) | MATLAB® ssbal: diagonal state balancing of [A B; C 0] |
| [`SsFeed`](inc/damp/systems/state_space.hpp#L741) | block | LTI systems (SS / TF / ZPK / discretize) | One term of a linear output mix: k · y_iy |
| [`stability_margin`](inc/damp/design/stability.hpp#L563) | function | Design-time synthesis (not PWM-rate) | Distance from the poles of sys to its domain's stability boundary |
| [`StaircaseFormResult`](inc/damp/systems/realization.hpp#L659) | block | LTI systems (SS / TF / ZPK / discretize) | A model in staircase coordinates, the orthogonal transform that took it there, and its rank |
| [`Standard`](inc/damp/design/pid_design.hpp#L136) | block | Design-time synthesis (not PWM-rate) | Gives a PID the gains you already have, in the standard (ISA) form Kp(1 + 1/(Tᵢ s) + T_d s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d |
| [`start_factor`](inc/damp/estimation/sqrt_covariance.hpp#L203) | function | Observers & estimators | Start a filter's factor from `P0`: S its factor and true when P₀ is a covariance; otherwise S the identity and false at run time, refused under constant evaluation |
| [`state_feedback`](inc/damp/controllers/state_feedback.hpp#L569) | function | Design-time synthesis (not PWM-rate) | Designs the state-feedback law in the plant's own time domain, its gain from a cost (the DARE gain on a discrete plant, the CARE gain on a continuous one, for analysis), placed at poles, or given (+1 more overload) |
| [`state_feedforward`](inc/damp/design/model_inverse.hpp#L323) | function | Design-time synthesis (not PWM-rate) | Designs the plant-inversion feedforward of a discrete model, the input that moves x⁺ = A·x + B·u along a state reference (+1 more overload) |
| [`state_variable_filter`](inc/damp/estimation/state_variable_filter.hpp#L128) | function | Observers & estimators | Design the filter F(s) = ω³/(s + ω)³, ω = 2π·corner, sampled at Ts |
| [`StateDerivative`](inc/damp/design/trim.hpp#L118) | block | Design-time synthesis (not PWM-rate) | Gives the ẋ a trim solves for, such as a steady climb or a constant drift, in place of rest (+2 more overloads) |
| [`StateEstimator`](inc/damp/concepts.hpp#L245) | concept | Core, configuration & backend vocabulary | State estimator: x̂ = step(y, u) — the fused per-tick form |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L244) | function | Design-time synthesis (not PWM-rate) | StateFeedback law{res}: the sizes, scalar, filter and target of design::state_feedback's result (+5 more overloads) |
| [`StateFeedback`](inc/damp/controllers/state_feedback_runtime.hpp#L159) | block | Runtime controllers | The runtime of every LQ design, u = u − K·(x̂ − x ) on the measured state or a filter's estimate: LQR, LQI, LQG and LQGI name its kinds |
| [`StateFeedbackLimits`](inc/damp/design/actuator_limits.hpp#L159) | block | Design-time synthesis (not PWM-rate) | The limits an LQ law takes at run time: u, its move, the integrators ξ, what the outer terms ask of a state and the disturbance estimate d̂, in physical units. A field left out is unbounded (the demand limit off), and one the law does not have is empty |
| [`StateFeedbackResult`](inc/damp/controllers/state_feedback_types.hpp#L559) | block | Design-time synthesis (not PWM-rate) | A state-feedback design: the gain, and the parts the law's options add |
| [`StateFeedforward`](inc/damp/design/model_inverse.hpp#L1332) | block | Design-time synthesis (not PWM-rate) | The plant-inversion feedforward at run time: u = B⁺·(x ₖ₊₁ − x ₖ) − B⁺(A − I)·x ₖ, two matrix–vector products (+1 more overload) |
| [`StateFeedforwardResult`](inc/damp/design/model_inverse.hpp#L136) | block | Design-time synthesis (not PWM-rate) | The plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u from a state reference |
| [`StateIndex`](inc/damp/analysis/run_metrics.hpp#L29) | block | Frequency-domain analysis (host) | State index of a run, in place of an output's index in the measures of a run |
| [`StateLimits`](inc/damp/design/state_limits.hpp#L104) | block | Design-time synthesis (not PWM-rate) | Bounds the listed states, soft by default |
| [`StateScaling`](inc/damp/systems/realization.hpp#L43) | block | LTI systems (SS / TF / ZPK / discretize) | A model in balanced state coordinates, and the diagonal scaling that took it there |
| [`StateSpace`](inc/damp/systems/state_space.hpp#L158) | block | LTI systems (SS / TF / ZPK / discretize) | State-space representation for linear time-invariant systems (discrete or continuous) (+16 more overloads) |
| [`StateSpaceResult`](inc/damp/design/model_result.hpp#L59) | block | Design-time synthesis (not PWM-rate) | A designed state-space model with its success / status |
| [`StateSpaceZPKResult`](inc/damp/systems/zpk.hpp#L646) | block | LTI systems (SS / TF / ZPK / discretize) | SISO state-space → ZPK conversion result with runtime zero count |
| [`StateTransformResult`](inc/damp/systems/realization.hpp#L129) | block | LTI systems (SS / TF / ZPK / discretize) | A model in new state coordinates z = transform·x, and the transform that took it there |
| [`StateVariableFilter`](inc/damp/estimation/state_variable_filter.hpp#L180) | block | Observers & estimators | State-variable filter over NS signals: filtered values and derivatives, no differentiation, from design::state_variable_filter |
| [`StateVariableFilterResult`](inc/damp/estimation/state_variable_filter.hpp#L93) | block | Observers & estimators | Discretized state-variable filter (shared by every channel) |
| [`StateVariableFilterSpec`](inc/damp/estimation/state_variable_filter.hpp#L73) | block | Observers & estimators | Sets a state-variable filter's corner, as in `design::state_variable_filter({.corner = 20.0}, kTs)` (+1 more overload) |
| [`steady_state_vdq`](inc/damp/motor/spm.hpp#L79) | function | Motor control pack (if present) | Steady-state Vdq (rotor frame) |
| [`steady_state_voltage_magnitude`](inc/damp/motor/spm.hpp#L92) | function | Motor control pack (if present) | \|Vdq\| at a steady-state operating point |
| [`SteadyStateTarget`](inc/damp/controllers/detail/steady_state_target.hpp#L286) | function | Design-time synthesis (not PWM-rate) | Deduce the target from its design, keeping the result's scalar |
| [`SteadyStateTarget`](inc/damp/controllers/detail/steady_state_target.hpp#L109) | block | Runtime controllers | The steady-state target at run time: (x_t, u_t) from the reference and the estimated disturbance, two matrix–vector products, and the re-anchoring of a FixedGainObserver on it |
| [`SteadyStateTargetResult`](inc/damp/controllers/detail/steady_state_target.hpp#L44) | block | Design-time synthesis (not PWM-rate) | The steady-state target's maps: the steady state and input [x_t; u_t], per unit disturbance and per unit reference |
| [`SteadyTargetPoint`](inc/damp/controllers/detail/steady_state_target.hpp#L94) | block | Runtime controllers | A steady state (x_t, u_t) returned by SteadyStateTarget |
| [`steer_map`](inc/damp/toolbox/io.hpp#L345) | function | Embedded helpers (controls-adjacent utilities) | Curve-driven steering map — arbitrary `(throttle, turn)` geometry |
| [`steinhart_hart`](inc/damp/toolbox/thermistor.hpp#L128) | function | Embedded helpers (controls-adjacent utilities) | Fit the Steinhart-Hart coefficients from three calibration points |
| [`step`](inc/damp/analysis/time_response.hpp#L164) | function | Frequency-domain analysis (host) | Step response of a (MIMO) state-space system (+1 more overload) |
| [`step`](inc/damp/estimation/excitation/step.hpp#L97) | function | Observers & estimators | Build a single-step design payload |
| [`Step`](inc/damp/estimation/excitation/step.hpp#L115) | block | Observers & estimators | Single step with optional \|dy/dt\| settle detection (+1 more overload) |
| [`step_info`](inc/damp/analysis/run_metrics.hpp#L160) | function | Frequency-domain analysis (host) | Step-response characteristics of a run's channel over a window, the step at its start (+2 more overloads) |
| [`step_train`](inc/damp/estimation/excitation/step_train.hpp#L99) | function | Observers & estimators | Build a step-train design payload from a configuration |
| [`StepConfig`](inc/damp/estimation/excitation/step.hpp#L36) | block | Observers & estimators | Configuration for a single step with optional settle detection |
| [`StepInfo`](inc/damp/analysis/time_response.hpp#L400) | block | Frequency-domain analysis (host) | Step-response characteristics of a single output signal |
| [`stepinfo`](inc/damp/matlab.hpp#L1452) | function | MATLAB®-style aliases (host) | Step-response characteristics of a signal, by MATLAB®'s definitions (+1 more overload) |
| [`stepped_sine`](inc/damp/estimation/excitation/stepped_sine.hpp#L111) | function | Observers & estimators | Build a stepped-sine design payload from a configuration |
| [`SteppedSine`](inc/damp/estimation/excitation/stepped_sine.hpp#L137) | block | Observers & estimators | Stepped-sine excitation — one pure tone at a time across a frequency table (+1 more overload) |
| [`SteppedSineConfig`](inc/damp/estimation/excitation/stepped_sine.hpp#L34) | block | Observers & estimators | Configuration for single-tone stepped-sine excitation |
| [`SteppedSineResult`](inc/damp/estimation/excitation/stepped_sine.hpp#L80) | block | Observers & estimators | Stepped-sine design payload |
| [`stepplot`](inc/damp/simulation/plot_plotly.hpp#L860) | function | Simulation / SIL harness (host) | Plot a step response, one trace per input/output pair |
| [`StepResult`](inc/damp/estimation/excitation/step.hpp#L74) | block | Observers & estimators | Single-step design payload |
| [`StepTrain`](inc/damp/estimation/excitation/step_train.hpp#L116) | block | Observers & estimators | Alternating +/- step train runtime generator (+1 more overload) |
| [`StepTrainConfig`](inc/damp/estimation/excitation/step_train.hpp#L32) | block | Observers & estimators | Configuration for alternating +/- step excitation |
| [`StepTrainResult`](inc/damp/estimation/excitation/step_train.hpp#L70) | block | Observers & estimators | Step-train design payload |
| [`Stopwatch`](inc/damp/toolbox/timing.hpp#L98) | block | Embedded helpers (controls-adjacent utilities) | Free-running elapsed-time accumulator |
| [`stribeck_force`](inc/damp/systems/friction.hpp#L105) | function | LTI systems (SS / TF / ZPK / discretize) | Steady sliding friction at speed v: g(v)·sign(v) + Fv·v |
| [`stribeck_level`](inc/damp/systems/friction.hpp#L90) | function | LTI systems (SS / TF / ZPK / discretize) | Stribeck level g(v) = Fc + (Fs − Fc)·e^{−(v/vs)²}: the sliding friction magnitude at speed v |
| [`stsmc`](inc/damp/controllers/stsmc.hpp#L214) | function | Design-time synthesis (not PWM-rate) | Designs a super-twisting law from a bound on the matched disturbance's rate, deployed at Ts (+1 more overload) |
| [`stsmc_gain_set`](inc/damp/controllers/detail/sliding_mode.hpp#L130) | function | Design-time synthesis (not PWM-rate) | The gain set of k₁, k₂, λ, k_lin, φ at the period Ts, or nullopt when a gain is outside its domain (k₁, k₂ finite and positive; λ, k_lin, φ finite and ≥ 0), a k_lin or a φ ≠ 0 where Linear or Smoothed leaves it out, Ts is not finite and positive, 1/T_s overflows, or a φ > 0 is too small to invert (boundary_layer_of) |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L594) | function | Design-time synthesis (not PWM-rate) | Deduce the runtime from its design, keeping the result's scalar |
| [`STSMCController`](inc/damp/controllers/stsmc.hpp#L310) | block | Runtime controllers | Super-twisting controller (second-order sliding mode) |
| [`STSMCGains`](inc/damp/controllers/stsmc.hpp#L50) | block | Runtime controllers | Gives a super-twisting law its gains k₁ and k₂, the (r, y) form's surface slope λ, the generalized algorithm's linear gain and the smoothed sign's half-width |
| [`STSMCGainSet`](inc/damp/controllers/detail/sliding_mode.hpp#L109) | block | Runtime controllers | An STSMCController's gains, its fixed sample period and the coefficients at it: the members an STSMCController holds, or the constants of a `constexpr` design's Law<kRes, T> |
| [`STSMCLimits`](inc/damp/controllers/stsmc.hpp#L92) | block | Runtime controllers | The limits of a super-twisting law: on its command and on the command's move |
| [`STSMCResult`](inc/damp/controllers/stsmc.hpp#L115) | block | Design-time synthesis (not PWM-rate) | A super-twisting design deployed at a sample period: the gains, the limits the law starts with, and T_s |
| [`STSMCSpec`](inc/damp/controllers/stsmc.hpp#L75) | block | Runtime controllers | Designs a super-twisting law from the bound L on the matched disturbance's rate, \|ḋ\| ≤ L |
| [`subtract`](inc/damp/systems/state_space.hpp#L639) | function | LTI systems (SS / TF / ZPK / discretize) | Differencing connection: outputs y = y₁ − y₂ |
| [`subtract_earlier_rows`](inc/damp/estimation/sqrt_covariance.hpp#L721) | function | Observers & estimators | Row m of CS and of ν less the rows before it through L: the returned ν(m) − Σ L(m, j) ν(j), and CS(m, ·) − Σ L(m, j) CS(j, ·) in place |
| [`suggest_mpc_horizon`](inc/damp/controllers/mpc.hpp#L590) | function | Design-time synthesis (not PWM-rate) | Suggest MPC horizons from an explicit settling-time target (+1 more overload) |
| [`summarize_loop_response`](inc/damp/analysis/frequency.hpp#L465) | function | Frequency-domain analysis (host) | Summarize loop_response() results into one compact metrics struct |
| [`svd`](inc/damp/matrix/svd.hpp#L566) | function | Linear algebra | Full singular value decomposition A = U·Σ·Vᴴ (one-sided Jacobi) |
| [`svd`](inc/damp/matlab.hpp#L685) | function | MATLAB®-style aliases (host) | MATLAB® short alias for the singular value decomposition |
| [`SVDResult`](inc/damp/matrix/svd.hpp#L48) | block | Linear algebra | Result of a full singular value decomposition A = U·Σ·Vᴴ |
| [`svm_duty_cycles`](inc/damp/motor/modulation.hpp#L447) | function | Motor control pack (if present) | Space-vector PWM duty cycles from an αβ voltage command |
| [`SvmDuties`](inc/damp/motor/modulation.hpp#L101) | block | Motor control pack (if present) | Result of a duty-map: half-bridge duties plus an over-modulation flag |
| [`svpwm_zero_sequence`](inc/damp/motor/modulation.hpp#L198) | function | Motor control pack (if present) | Min-max zero-sequence injection for space-vector PWM |
| [`Sweep`](inc/damp/simulation/sweep.hpp#L133) | block | Simulation / SIL harness (host) | The measures of each case of a sweep, named as the cases are |
| [`sweep`](inc/damp/simulation/sweep.hpp#L164) | function | Simulation / SIL harness (host) | Runs run on every case and keeps what it returns, named |
| [`SwitchedController`](inc/damp/controllers/composition.hpp#L299) | block | Runtime controllers | Switch between normal, experiment, and backup SISO laws |
| [`SwitchedLimits`](inc/damp/controllers/composition.hpp#L251) | block | Runtime controllers | The limits of a SwitchedController: on the command, which every law it holds drives, and on its move |
| [`SwitchMode`](inc/damp/controllers/composition.hpp#L238) | enum | Runtime controllers | Which path owns the plant command |
| [`symmetric_eigen`](inc/damp/matrix/eigen.hpp#L1637) | function | Linear algebra | Eigenvalues and orthonormal eigenvectors of a symmetric (Hermitian) matrix |
| [`symmetric_eigenvalues`](inc/damp/matrix/eigen.hpp#L1654) | function | Linear algebra | Eigenvalues of a symmetric (Hermitian) matrix, ascending, without the eigenvectors |
| [`symmetric_product`](inc/damp/matrix/core.hpp#L1579) | function | Linear algebra | A·B where the product is known to be symmetric: its lower triangle, mirrored |
| [`symmetrical_components`](inc/damp/math/transforms.hpp#L543) | function | Scalar math, complex & frames | Forward symmetrical-component (Fortescue) transform (abc → 012) |
| [`SymmetricEigenResult`](inc/damp/matrix/eigen.hpp#L1430) | block | Linear algebra | Eigenvalues and eigenvectors of a symmetric (Hermitian) matrix: A = V·diag(λ)·Vᴴ |
| [`SymmetricEigenvaluesResult`](inc/damp/matrix/eigen.hpp#L1452) | block | Linear algebra | Eigenvalues of a symmetric (Hermitian) matrix, without the eigenvectors |
| [`SymplecticEuler`](inc/damp/simulation/integrator.hpp#L297) | block | Simulation / SIL harness (host) | Semi-implicit (symplectic) Euler for mechanical systems |
| [`tan`](inc/damp/math/math.hpp#L240) | function | Scalar math, complex & frames | Tangent |
| [`TargetPoint`](inc/damp/design/model_inverse.hpp#L1487) | block | Design-time synthesis (not PWM-rate) | A state and the input at it: a point of a reference trajectory returned by OutputInverse::step() |
| [`TargetPointStores`](inc/damp/controllers/detail/steady_state_target.hpp#L76) | block | Runtime controllers | The stores of a target's offset and of its y_ref at the operating point, from the target's store parameter S: the two S names (S::Offset and S::Reference, a `constexpr` design's constants of the type), else S itself for the offset and a column member for y_ref (+1 more overload) |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L245) | function | Design-time synthesis (not PWM-rate) | TerminalCost{.Qy = q}: the weight's type is its value's |
| [`TerminalCost`](inc/damp/controllers/mpc_types.hpp#L233) | block | Runtime controllers | Ends the MPC's horizon with the plain finite-horizon cost, the last step's output weighed by Qy and nothing past it |
| [`tf`](inc/damp/matlab.hpp#L98) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function constructor (+1 more overload) |
| [`tf2sos`](inc/damp/matlab.hpp#L195) | function | MATLAB®-style aliases (host) | MATLAB®-style transfer function → second-order sections, from MATLAB®'s z⁻¹ vectors (+1 more overload) |
| [`tf2zpk`](inc/damp/matlab.hpp#L170) | function | MATLAB®-style aliases (host) | MATLAB® short alias for to_zpk (transfer function → zero-pole-gain) |
| [`TFF`](inc/damp/toolbox/iec61131.hpp#L504) | block | Embedded helpers (controls-adjacent utilities) | T Flip-Flop (toggle on rising edge) |
| [`Thermistor`](inc/damp/toolbox/thermistor.hpp#L183) | block | Embedded helpers (controls-adjacent utilities) | NTC thermistor linearization (resistance → temperature) |
| [`thermistor_beta`](inc/damp/toolbox/thermistor.hpp#L82) | function | Embedded helpers (controls-adjacent utilities) | Fit NTC coefficients from the Beta-parameter model |
| [`ThermistorResult`](inc/damp/toolbox/thermistor.hpp#L43) | block | Embedded helpers (controls-adjacent utilities) | Fitted NTC coefficients in Steinhart-Hart form |
| [`thipwm_zero_sequence`](inc/damp/motor/modulation.hpp#L227) | function | Motor control pack (if present) | Third-harmonic injection (THIPWM) zero-sequence — 1/6 of fundamental |
| [`thiran`](inc/damp/matlab.hpp#L625) | function | MATLAB®-style aliases (host) | MATLAB® thiran: fractional-delay all-pass of order N for a delay tau at Ts |
| [`ThreePhase`](inc/damp/filters/pll.hpp#L93) | block | Filters & signal conditioning | Locks a PLL to a balanced three-phase input, as the phases [a, b, c] |
| [`ThreePhasePLL`](inc/damp/filters/pll.hpp#L741) | block | Filters & signal conditioning | Synchronous-reference-frame (SRF) PLL for balanced three-phase input |
| [`TickJitter`](inc/damp/simulation/sampled_options.hpp#L49) | block | Simulation / SIL harness (host) | Fires each tick of a sampled simulation late, by a seeded random time up to a peak |
| [`Timeout`](inc/damp/toolbox/timing.hpp#L133) | block | Embedded helpers (controls-adjacent utilities) | One-shot timeout |
| [`Timeout`](inc/damp/estimation/relay_autotune.hpp#L167) | block | Observers & estimators | Sets how long an experiment may run before it fails |
| [`TimeResponse`](inc/damp/analysis/time_response.hpp#L51) | block | Frequency-domain analysis (host) | Multi-channel time-domain response sampled on a time grid |
| [`times_factor_column_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L456) | function | Observers & estimators | Column J of A S into S, its rows `I`: the column computed whole first, since every row reads it |
| [`times_factor_columns_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L466) | function | Observers & estimators | Columns J of A S into S |
| [`times_factor_in_place`](inc/damp/estimation/sqrt_covariance.hpp#L489) | function | Observers & estimators | S ← A S in place for a lower-triangular S: column j of the product reads column j of S only, so one column of scratch is all it takes (+1 more overload) |
| [`times_transpose`](inc/damp/matrix/pattern_matrix.hpp#L696) | function | Linear algebra | A dense matrix times Hᵀ for a sparse H: A Hᵀ |
| [`to_coeffs`](inc/damp/filters/iir_design.hpp#L135) | function | Filters & signal conditioning | Convert StateSpace system to first-order DSP coefficients (+4 more overloads) |
| [`to_double_vector`](inc/damp/simulation/plot_plotly.hpp#L243) | function | Simulation / SIL harness (host) | Convert std::vector\<T\> to std::vector<double> |
| [`to_std_vector`](inc/damp/simulation/plot_plotly.hpp#L218) | function | Simulation / SIL harness (host) | Convert a ColVec<N,T> to std::vector<double> for plotlypp |
| [`to_transfer_function`](inc/damp/systems/zpk.hpp#L758) | function | LTI systems (SS / TF / ZPK / discretize) | SISO state-space → transfer function, size NX+1 / NX+1 |
| [`to_zpk`](inc/damp/systems/zpk.hpp#L446) | function | LTI systems (SS / TF / ZPK / discretize) | Convert a SISO transfer function to zero-pole-gain form (+1 more overload) |
| [`TOF`](inc/damp/toolbox/iec61131.hpp#L221) | block | Embedded helpers (controls-adjacent utilities) | TOF Timer (Timer Off Delay) |
| [`Toggle`](inc/damp/toolbox/logic.hpp#L243) | block | Embedded helpers (controls-adjacent utilities) | Toggle (T flip-flop): output flips on each rising edge of in |
| [`Tolerance`](inc/damp/simulation/sweep.hpp#L56) | block | Simulation / SIL harness (host) | A parameter of a plant that varies about its nominal value, its ends relative to it |
| [`TON`](inc/damp/toolbox/iec61131.hpp#L181) | block | Embedded helpers (controls-adjacent utilities) | TON Timer (Timer On Delay) |
| [`Tone`](inc/damp/estimation/excitation/multi_sine.hpp#L29) | block | Observers & estimators | One sinusoidal component in a multi-sine excitation |
| [`torque`](inc/damp/motor/spm.hpp#L103) | function | Motor control pack (if present) | Electromagnetic torque of an SPM (i_d = 0): T_e = Kₜ i_q |
| [`torque_constant_from_flux`](inc/damp/motor/spm.hpp#L29) | function | Motor control pack (if present) | Kₜ = 1½ p λ [Nm/A] (amplitude-invariant) |
| [`torque_constant_from_Kv`](inc/damp/motor/spm.hpp#L46) | function | Motor control pack (if present) | Kₜ from hobby Kᵥ [RPM/V] (peak line-to-line / bus-volt sense) |
| [`torque_speed_envelope`](inc/damp/motor/spm.hpp#L200) | function | Motor control pack (if present) | Fixed table of SPM torque–speed envelope samples (host / LUT bake) |
| [`TorqueSpeedPoint`](inc/damp/motor/spm.hpp#L149) | block | Motor control pack (if present) | One sample of the SPM torque–speed envelope (MTPA i_d=0 branch) |
| [`TP`](inc/damp/toolbox/iec61131.hpp#L259) | block | Embedded helpers (controls-adjacent utilities) | TP Timer (Timer Pulse) |
| [`TrackedOutputs`](inc/damp/design/tracked_outputs.hpp#L46) | block | Design-time synthesis (not PWM-rate) | Lists the outputs a law holds at y_ref through its steady-state target, whichever way it takes their offset out (+3 more overloads) |
| [`tracking_bandwidth`](inc/damp/design/detail/pid_rules.hpp#L299) | function | Design-time synthesis (not PWM-rate) | The −3 dB bandwidth of T_yr, by bisection on a log grid about w_hint, or nullopt if it has none there |
| [`tracking_mag`](inc/damp/design/detail/pid_rules.hpp#L278) | function | Design-time synthesis (not PWM-rate) | \|T_yr(jω)\|, T_yr = C_ff P/(1 + C_fb P), or nullopt where P is missing or a closed-loop pole sits on jω |
| [`TrajectoryBoundary`](inc/damp/trajectory/trajectory_types.hpp#L176) | block | Trajectory value types | Boundary conditions at one endpoint of a polynomial trajectory: a position and its time derivatives through jerk |
| [`TrajectoryLimits`](inc/damp/trajectory/trajectory_types.hpp#L48) | block | Trajectory value types | Asymmetric kinematic limits for a trapezoidal or S-curve motion profile |
| [`TrajectoryState`](inc/damp/trajectory/trajectory_types.hpp#L79) | block | Trajectory value types | A point on a motion profile: commanded position, velocity, acceleration |
| [`TransferFunction`](inc/damp/systems/transfer_function.hpp#L132) | block | LTI systems (SS / TF / ZPK / discretize) | SISO polynomial transfer function G(s) = num(s)/den(s) |
| [`TransferFunctionResult`](inc/damp/design/model_result.hpp#L35) | block | Design-time synthesis (not PWM-rate) | A designed transfer function with its success / status |
| [`transform`](inc/damp/matrix/core.hpp#L1727) | function | Linear algebra | Apply f to every entry, B(i, j) = f(A(i, j)): the matrix counterpart of std::transform |
| [`Transform4`](inc/damp/math/geometry.hpp#L783) | block | Scalar math, complex & frames | 4×4 homogeneous transform (SE(3) interop / DH export) |
| [`Translation3`](inc/damp/kinematics/pose.hpp#L39) | block | Kinematics / pose | A 3-D translation — a thin Vec3 with domain-named conveniences |
| [`transmission_zeros`](inc/damp/systems/zeros.hpp#L400) | function | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model with any number of inputs and outputs |
| [`TransmissionZerosResult`](inc/damp/systems/zeros.hpp#L57) | block | LTI systems (SS / TF / ZPK / discretize) | The finite invariant zeros of a state-space model and their count |
| [`TransposeView`](inc/damp/matrix/views.hpp#L455) | block | Linear algebra | Non-owning transpose view of a matrix (zero-copy) |
| [`Trapezoidal`](inc/damp/simulation/integrator.hpp#L668) | block | Simulation / SIL harness (host) | Trapezoidal (Tustin) integrator |
| [`TRBDF2`](inc/damp/simulation/integrator.hpp#L543) | block | Simulation / SIL harness (host) | TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme) |
| [`triangularize`](inc/damp/estimation/sqrt_covariance.hpp#L304) | function | Observers & estimators | [W E] Θ = [S 0] for an orthogonal Θ: W becomes the lower-triangular S with S Sᵀ = W Wᵀ + E Eᵀ, by Householder reflections, in place (+1 more overload) |
| [`trim`](inc/damp/design/trim.hpp#L778) | function | Design-time synthesis (not PWM-rate) | Finds an operating point of a nonlinear model, the x and u where ẋ = f(x, u) is 0, holding the given states and inputs and the given outputs at their targets (+1 more overload) |
| [`TrimResult`](inc/damp/design/trim.hpp#L136) | block | Design-time synthesis (not PWM-rate) | A trim's result: the point it found, how many steps it took, and whether it is one |
| [`tuned`](inc/damp/design/detail/pid_rules.hpp#L48) | function | Design-time synthesis (not PWM-rate) | A rule's gains, accepted |
| [`TurnPhase`](inc/damp/math/turns.hpp#L110) | block | Scalar math, complex & frames | An angle on one turn as a uint32 count of 2⁻³² turn, wrapping by overflow |
| [`TurnStep`](inc/damp/math/turns.hpp#L48) | block | Scalar math, complex & frames | An angle increment as an integer count of 2⁻³² turn, the step TurnPhase and MultiTurn take |
| [`two_norm`](inc/damp/matrix/functions.hpp#L105) | function | Linear algebra | Spectral norm ‖A‖₂ = σₘₐₓ(A) |
| [`two_point_cal`](inc/damp/toolbox/scaling.hpp#L111) | function | Embedded helpers (controls-adjacent utilities) | Fit an AffineCal through two `(raw, engineering)` points |
| [`TwoRateSimulationResult`](inc/damp/simulation/multirate.hpp#L87) | block | Simulation / SIL harness (host) | Result of a two-rate cascade simulation |
| [`TwoSidedRows`](inc/damp/design/qp_types.hpp#L171) | block | Design-time synthesis (not PWM-rate) | The constraint rows of a QP with two-sided limits, l ≤ A·z ≤ u, each side with its own softness on the last variable |
| [`tzero`](inc/damp/matlab.hpp#L614) | function | MATLAB®-style aliases (host) | MATLAB® tzero(sys): the finite invariant zeros of a model with any number of inputs and outputs |
| [`Ultimate`](inc/damp/design/pid_design.hpp#L100) | block | Design-time synthesis (not PWM-rate) | Gives a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the static gain K |
| [`unbounded_bound`](inc/damp/design/qp_types.hpp#L79) | function | Design-time synthesis (not PWM-rate) | Sentinel bound treated as "no constraint" on that row |
| [`UnscentedKalmanFilter`](inc/damp/estimation/ukf.hpp#L185) | block | Observers & estimators | Unscented (sigma-point) Kalman Filter: continuous nonlinear dynamics, sampled measurements (+4 more overloads) |
| [`UnscentedParams`](inc/damp/estimation/ukf.hpp#L67) | block | Observers & estimators | Tuning parameters for the scaled unscented transform |
| [`Unset`](inc/damp/design/detail/config.hpp#L31) | block | Design-time synthesis (not PWM-rate) | A config field left out: that feature is off, or the weight takes its default |
| [`unwrap_phase_deg`](inc/damp/analysis/frequency.hpp#L127) | function | Frequency-domain analysis (host) | Unwrap phase data in degrees to avoid +/-180 discontinuities |
| [`UpdateStatus`](inc/damp/estimation/sqrt_covariance.hpp#L54) | enum | Observers & estimators | What an estimator's last update did, its last_status(): taken, or refused with the estimate (and a filter's covariance) unchanged |
| [`UpperTriangle`](inc/damp/matrix/views.hpp#L123) | block | Linear algebra | Upper triangular view of a square matrix |
| [`upsample`](inc/damp/systems/discretization.hpp#L471) | function | LTI systems (SS / TF / ZPK / discretize) | Upsample a discrete model by an integer factor: sys(z) → sys(zᴸ) at Ts / L |
| [`upsample`](inc/damp/matlab.hpp#L524) | function | MATLAB®-style aliases (host) | MATLAB® upsample: sys(z) → sys(zᴸ) at Ts / L |
| [`valid_loop_spec`](inc/damp/design/detail/pid_rules.hpp#L198) | function | Design-time synthesis (not PWM-rate) | The spec's scalar domain: 0 < PM < 180°, Tf ≥ 0, b and c finite (ωc is the caller's to check) |
| [`valid_static_gain`](inc/damp/design/detail/pid_rules.hpp#L60) | function | Design-time synthesis (not PWM-rate) | A static gain K that is finite and nonzero (either sign) |
| [`vcat`](inc/damp/matrix/concat.hpp#L180) | function | Linear algebra | Vertical concatenation (same column count) |
| [`voltage_circle_radius`](inc/damp/motor/foc.hpp#L101) | function | Motor control pack (if present) | SVPWM voltage-circle radius Vₘₐₓ = m · Vdc / √3 |
| [`WarmStartActiveSetSolver`](inc/damp/controllers/qp_solvers.hpp#L89) | block | Runtime controllers | Solves a tick's QP by the Goldfarb–Idnani active set from the last tick's: the default of damp::MPC and damp::MHE (+1 more overload) |
| [`weight_size`](inc/damp/design/detail/config.hpp#L52) | function | Design-time synthesis (not PWM-rate) | The size a weight's value gives: its rows for a Matrix, 1 for a scalar, 0 left out |
| [`weights_move_tracking`](inc/damp/design/detail/pid_rules.hpp#L205) | function | Design-time synthesis (not PWM-rate) | Whether the setpoint weights change the tracking map T_yr, so the crossover is raised for it |
| [`whiten_reading`](inc/damp/estimation/sqrt_covariance.hpp#L770) | function | Observers & estimators | Whiten a reading in place with the factor L of its noise: each row of CS and of ν less the rows before it through L, then scaled to unit noise |
| [`with_schroeder_phases`](inc/damp/estimation/excitation/multi_sine.hpp#L170) | function | Observers & estimators | Assign Schroeder low-crest-factor phases to a multi-sine tone table |
| [`wrap`](inc/damp/math/math.hpp#L660) | function | Scalar math, complex & frames | Wrap x into the half-open interval [min, max) (period max − min) |
| [`wrap_pi`](inc/damp/math/math.hpp#L704) | function | Scalar math, complex & frames | Wrap an angle to [−π, π) |
| [`wrap_two_pi`](inc/damp/math/math.hpp#L722) | function | Scalar math, complex & frames | Wrap an angle to [0, 2π) |
| [`wrapped_delta`](inc/damp/encoder/quadrature.hpp#L39) | function | Embedded helpers (controls-adjacent utilities) | Signed difference between two unsigned counter readings, wrap-safe |
| [`write_csv`](inc/damp/simulation/trace_export.hpp#L149) | function | Simulation / SIL harness (host) | Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample |
| [`write_html`](inc/damp/simulation/plot_plotly.hpp#L152) | function | Simulation / SIL harness (host) | Write a plotlypp figure to HTML with damp's shell (prefer over writeHtml) |
| [`write_npy`](inc/damp/simulation/trace_export.hpp#L181) | function | Simulation / SIL harness (host) | Writes a run as one (samples, signals) float64 array, its columns those of write_csv without their names |
| [`write_npy_f64`](inc/damp/simulation/npy_export.hpp#L40) | function | Simulation / SIL harness (host) | Write a C-order float64 array as a .npy file |
| [`XyPlotOpts`](inc/damp/simulation/plot_plotly.hpp#L675) | block | Simulation / SIL harness (host) | Optional axis framing for plot_xy |
| [`XySeries`](inc/damp/simulation/plot_plotly.hpp#L655) | block | Simulation / SIL harness (host) | One series for a planar (x, y) scatter / path plot |
| [`zero_sequence`](inc/damp/math/transforms.hpp#L251) | function | Scalar math, complex & frames | Zero-sequence (common-mode) scalar of a three-phase set |
| [`ZeroPoleGain`](inc/damp/design/detail/lead_lag_rules.hpp#L21) | block | Design-time synthesis (not PWM-rate) | A section K(s + z)/(s + p), or none (ok false) when the spec is out of its domain |
| [`zp2sos`](inc/damp/matlab.hpp#L270) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain → second-order sections, H(z) = k·Π(z − zᵢ)/Π(z − pⱼ), at a Ts of 1 as tf2sos |
| [`ZPK`](inc/damp/systems/zpk.hpp#L183) | block | LTI systems (SS / TF / ZPK / discretize) | Zero-pole-gain (ZPK) representation of a SISO LTI system |
| [`zpk`](inc/damp/matlab.hpp#L157) | function | MATLAB®-style aliases (host) | MATLAB®-style zero-pole-gain model constructor |
| [`zpk2tf`](inc/damp/matlab.hpp#L179) | function | MATLAB®-style aliases (host) | MATLAB® short alias for ZPK::to_transfer_function |
| [`ZPKResult`](inc/damp/systems/zpk.hpp#L410) | block | LTI systems (SS / TF / ZPK / discretize) | Result of converting a transfer function to zero-pole-gain form |

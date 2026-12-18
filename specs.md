# Specs

Design specifications grouped by category: the positional argument after the plant (and Ts) that defines the cost, poles, gain, tuning rule, or controller parameters.

## LQ and MPC specs

LQR and MPC cost weights, closed-loop pole placement, and user-supplied feedback gains.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `LQRCost` | Weights the states, the inputs, and their cross term in an LQ cost: ∫ (xᵀQx + uᵀRu + 2xᵀNu) dt, or its sum per step on a discrete plant. | `state_feedback` |
| `Poles` | Places the closed-loop poles, in place of an LQ cost or a PID tuning rule. | `pid`, `state_feedback` |
| `JordanPoles` | Places the closed-loop poles in a Jordan structure you give, and optimizes the free eigenvectors of several inputs for a chosen objective. | `state_feedback` |
| `Gain` | Gives the state-feedback gain K directly, in place of an LQ cost or poles. | `state_feedback` |
| `MPCCost` | Weights an MPC's output error, its moves, and each input's distance from its target, and sets the penalty on the soft limits' slack. | `mpc` |

## PID rules, gains and models

PID tuning rules, parallel and standard (ISA) gain forms, and plant models used for tuning.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `SIMC` | Tunes a PID on an `FOPDT` model using Skogestad's `SIMC` rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)). | `pid`, `smith_predictor` |
| `AMIGO` | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's `AMIGO` rule, on an `FOPDT` or on a relay test's ultimate point and static gain. | `pid` |
| `LoopShape` | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin. | `pid` |
| `PolePlacement` | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ. | `pid` |
| `Parallel` | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule. | `pid`, `smith_predictor` |
| `Standard` | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d. | `pid`, `smith_predictor` |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and `SIMC` and `AMIGO` tune. | `pid`, `smith_predictor` |
| `Ultimate` | Specifies a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the plant's static gain K. | `pid` |

## Single-loop specs

Tuning specs and gain structs for PR, lead-lag, sliding-mode, ADRC, repetitive, and extremum-seeking controllers.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `PRSpec` | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth. | `pr` |
| `LeadLagSpec` | Specifies a lead and a lag in series at one crossover frequency. | `lead_lag` |
| `LeadSpec` | Specifies a lead compensator by its peak phase boost and target crossover frequency. | `lead` |
| `LagSpec` | Specifies a lag compensator by its DC gain boost and how far below the crossover it sits. | `lag` |
| `LeadLagGains` | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p). | `lead_lag_direct` |
| `SMCGains` | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ. | `smc` |
| `STSMCSpec` | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L. | `stsmc` |
| `STSMCGains` | Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain `k_lin`, and smoothed-sign half-width φ. | `stsmc` |
| `ADRCGains` | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀. | `adrc` |
| `RepetitiveSpec` | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it. | `repetitive`, `repetitive_binomial` |
| `ESCSpec` | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it. | `esc`, `esc_mppt` |

## Estimator specs

Tuning specs for extended-state and disturbance observers, encoder tracking, and the state-variable filter.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `ESOGains` | Tunes an extended-state observer by its bandwidth ωo and the plant's gain b₀. | `eso` |
| `DOBSpec` | Tunes a first-order disturbance observer in physical units, by its bandwidth and its leak time. | `dob` |
| `ClassicalDOBSpec` | Sets the Q filter of a classical disturbance observer, as in `ClassicalDOBSpec{.q_bandwidth = 200.0}`. | `classical_dob` |
| `EncoderTrackerSpec` | Sets an encoder tracking loop by its bandwidth. | `encoder_tracker` |
| `StateVariableFilterSpec` | Sets a state-variable filter by the frequency of its triple pole. | `state_variable_filter` |

## Attitude and navigation specs

Gains of the complementary, Madgwick, and Mahony filters, and sensor noise for the error-state Kalman filters.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `ComplementarySpec` | Sets a complementary filter's crossover by its time constant τ, where the rate hands over to the reading. | `complementary` |
| `MadgwickSpec` | Sets a Madgwick filter's gain from its gyroscope's measurement error. | `madgwick` |
| `MadgwickGains` | Gives the gain β of a Madgwick filter directly. | `madgwick` |
| `MahonyGains` | Sets the proportional and integral gains of a Mahony filter, which act on the orientation error. | `mahony` |
| `AttitudeNoise` | Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its initial uncertainty. | `eskf_imu`, `eskf_marg` |
| `InsNoise` | Gives an inertial navigator the noise of its IMU and of a position reading, and its initial uncertainty. | `ins_eskf` |

## Filter specs

Cutoffs, centers, quality factors, and gains in Hz and dB, and the delay a Padé model approximates.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `CutoffSpec` | Sets the cutoff of a first-order filter or a Butterworth filter. | `highpass_1st`, `highpass_sections`, `lowpass`, `lowpass_1st`, `lowpass_sections` |
| `SecondOrderSpec` | Sets the cutoff and the quality factor of a second-order low-pass or high-pass. | `highpass_2nd`, `lowpass_2nd` |
| `ResonanceSpec` | Sets the center and the quality factor of a notch, a band-pass, or an all-pass. | `allpass`, `bandpass`, `notch` |
| `EqualizerSpec` | Sets the frequency, the gain, and the quality factor of a peaking or shelving section. | `highshelf`, `lowshelf`, `peaking` |
| `FirSpec` | Sets the length, the cutoff, and the window of a low-pass or high-pass FIR. | `fir` |
| `FirBandSpec` | Sets the length, the band, and the window of a band-pass or band-stop FIR. | `fir` |
| `DelaySpec` | Sets the time delay that a Padé approximation models. | `pade_delay_1st`, `pade_delay_2nd` |

## PLL and differentiator specs

Settings for PLLs, the SOGI, and its FLL, and the exact differentiator.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `PLLSpec` | Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio. | `pll` |
| `SOGIFLLSpec` | Sets a SOGI-FLL's starting frequency, its resonator's damping gain, and how fast it locks. | `sogi_fll` |
| `SOGISpec` | Sets a generalized integrator's center frequency and damping gain. | `mstogi`, `sogi` |
| `ExactDifferentiatorSpec` | Sets an exact differentiator from a bound L on its signal's second derivative. | `exact_differentiator` |

## Identification specs

Settings for RLS, first-order plant identification, drift monitoring, relay-feedback tests, and the search for resonances.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `RLSGains` | Specifies a recursive least-squares estimator's memory time constant τ and initial covariance scale p₀. | `rls` |
| `FirstOrderPlantEstimatorConfig` | Specifies the RLS memory, prior covariance, and confidence scaling for a first-order plant estimator; Ts is passed separately. | `first_order_plant_estimator` |
| `ParameterDriftMonitorSpec` | Specifies the fast and slow averaging time constants and alarm threshold for a residual drift monitor. | `parameter_drift_monitor` |
| `RelayTestSpec` | Specifies the relay amplitudes and hysteresis for a relay-feedback experiment. | `relay_test` |
| `ModeExtractorConfig` | Sets which peaks and valleys the extraction keeps from a measured frequency response. | `extract_frf_features`, `extract_modes`, `extract_valleys` |

## Test signal specs

Amplitudes, frequencies, and durations of the test signals.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `StepConfig` | Sets a step's level, how long it is held, and when the plant's output counts as settled. | `step` |
| `StepTrainConfig` | Sets a step train's two levels, how long each is held, and how many cycles it runs. | `step_train` |
| `RampConfig` | Sets a ramp's target, its rate and how long the target is held. | `ramp` |
| `ImpulseConfig` | Sets an impulse's height and its width. | `impulse` |
| `ChirpConfig` | Sets a chirp's amplitude, the two frequencies it sweeps between, its duration, and its sweep law. | `chirp` |
| `PRBSConfig` | Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed. | `prbs` |
| `MultiSineConfig` | Sets the tones of a multi-sine: the amplitude, frequency, and phase of each. | `multi_sine`, `schroeder_multi_sine`, `with_schroeder_phases` |
| `SteppedSineConfig` | Sets a stepped sine's table of frequencies, its amplitude, and how many cycles of each it runs. | `stepped_sine` |

## QP solver settings

Penalty, tolerances, and iteration cap of the ADMM solver.

| Spec | What it is | Taken by |
| --- | --- | --- |
| `AdmmSettings` | Sets the penalty, the tolerances, and the relaxation of an ADMM solve. | `solve_qp_admm` |

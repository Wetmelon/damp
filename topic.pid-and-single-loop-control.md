# PID and single-loop control

PID and PR controllers, lead-lag compensators, sliding mode, ADRC, Smith predictors, repetitive control, and extremum-seeking control.

## Designs

| Design | What it does |
| --- | --- |
| `pid` | Designs a PID controller from what you know of the plant, or from gains you already have, deployed at `Ts`. |
| `pr` | Designs a proportional-resonant (PR) controller, the AC counterpart of a PI. |
| `lead_lag` | Designs a lead-lag compensator for classical loop shaping: first-order sections in series, $C(s) = \prod K_i(s + z_i)/(s + p_i)$. |
| `lead` | Designs a first-order lead compensator $C(s) = K(s + z)/(s + p)$ with $z < p$. |
| `lag` | Designs a first-order lag compensator $C(s) = K(s + z)/(s + p)$ with $z > p$. |
| `smc` | Designs a first-order sliding-mode controller for a SISO plant $\ddot y = f + b_0 u$. |
| `stsmc` | Designs a super-twisting controller, a second-order sliding mode, for a sliding variable of relative degree 1, $\dot s = u + d$. |
| `adrc` | Designs a linear active disturbance rejection controller (ADRC) for a first- or second-order plant $y^{(n)} = f + b_0 u$. |
| `smith_predictor` | Designs a Smith predictor, the dead-time compensator for a single loop whose delay spans many samples. |
| `repetitive` | Designs a plug-in repetitive controller, which rejects a periodic reference or disturbance and all its harmonics with one delay loop. |
| `esc` | Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map J(u). |

## Runtimes

| Runtime | What it does |
| --- | --- |
| `PIDController` | Runs a PID controller with two degrees of freedom, or the P, the PI, or the PD within it. |
| `PRController` | Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error. |
| `LeadLagController` | Runs a lead-lag compensator, first-order sections in series, on the tracking error. |
| `SMCController` | Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there. |
| `STSMCController` | Runs a super-twisting controller, a sliding mode with a continuous command. |
| `ADRCController` | Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it. |
| `SmithPredictor` | Runs a Smith predictor: a primary controller on the plant's output with the dead time taken out of the feedback. |
| `RepetitiveController` | Runs a repetitive controller beside a base controller, and learns the correction that cancels a periodic error. |
| `ExtremumSeekingController` | Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model. |
| `Cascade` | Runs two SISO controllers in cascade: the outer one's command is the inner one's reference. |
| `SwitchedController` | Switches one command between three SISO controllers, a normal one, an experiment, and a backup, without a bump. |

## More functions

| Function | What it does |
| --- | --- |
| `lead_lag_direct` | Builds one first-order section $C(s) = K(s + z)/(s + p)$ as given: a lead when $z < p$, a lag when $z > p$. |
| `repetitive_binomial` | Designs a repetitive controller whose robustness filter is a zero-phase binomial filter of half-width `M`. |
| `esc_mppt` | Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. |
| `damping_ratio_from_overshoot_percent` | Converts the overshoot you allow in a step response to a damping ratio, for a rule that takes one, such as `design::PolePlacement`. |
| `phase_margin_from_damping_ratio` | Converts the damping ratio you want of the closed loop to a phase margin, for a rule that takes one, such as `design::LoopShape`. |

## Options

| Option | What it does |
| --- | --- |
| `OperatingPointLimits` |  |
| `SetpointWeights` |  |
| `DerivativeFilter` |  |
| `AntiWindup` |  |
| `Harmonics` |  |

## Specs

| Spec | What it does |
| --- | --- |
| `SIMC` | Tunes a PID on an `FOPDT` model using Skogestad's `SIMC` rule, Kp = τ/(K(τc + L)) and Tᵢ = min(τ, 4(τc + L)). |
| `AMIGO` | Tunes a robust PI (M_s ≈ 1.4) by Åström and Hägglund's `AMIGO` rule, on an `FOPDT` or on a relay test's ultimate point and static gain. |
| `LoopShape` | Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin. |
| `PolePlacement` | Places the closed-loop poles of a first- or second-order plant in closed form: a pair s² + 2ζω·s + ω² and, with ωᵢ > 0, the integrator's pole at −ωᵢ. |
| `Parallel` | Gives a PID the gains you already have, in parallel form Kp + Kᵢ/s + K_d·s, in place of a model and a rule. |
| `Standard` | Gives a PID the gains you already have, in standard (ISA) form Kp(1 + 1/(Tᵢ·s) + T_d·s), so Kᵢ = Kp/Tᵢ and K_d = Kp·T_d. |
| `FOPDT` | Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and `SIMC` and `AMIGO` tune. |
| `Ultimate` | Specifies a relay test's ultimate point, the gain K_u and period T_u at which the loop oscillates, and the plant's static gain K. |
| `PRSpec` | Sets a proportional-resonant controller's proportional gain, resonant gain, resonant frequency, and bandwidth. |
| `LeadLagSpec` | Specifies a lead and a lag in series at one crossover frequency. |
| `LeadSpec` | Specifies a lead compensator by its peak phase boost and target crossover frequency. |
| `LagSpec` | Specifies a lag compensator by its DC gain boost and how far below the crossover it sits. |
| `LeadLagGains` | Specifies one first-order lead-lag section by its gain, zero, and pole: C(s) = K(s + z)/(s + p). |
| `SMCGains` | Specifies a first-order sliding-mode controller's surface slope λ, switching gain k, plant input gain b₀, and boundary-layer thickness φ. |
| `STSMCSpec` | Specifies a super-twisting controller by the bound L on the matched disturbance's rate, \|ḋ\| ≤ L. |
| `STSMCGains` | Specifies a super-twisting controller's gains k₁ and k₂, surface slope λ, linear gain `k_lin`, and smoothed-sign half-width φ. |
| `ADRCGains` | Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀. |
| `RepetitiveSpec` | Specifies a repetitive controller's fundamental frequency, learning gain, robustness filter DC gain, and phase lead; Ts is passed beside it. |
| `ESCSpec` | Specifies an extremum-seeking controller's dither, adaptation gain, and filter corner frequencies; Ts is passed beside it. |

These are the ones only this topic's designs take. The rest are under options and specs.
